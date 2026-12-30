//! Release-facing CLI smoke tests.

use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};
use std::time::{SystemTime, UNIX_EPOCH};

mod temp_support;
#[cfg(target_os = "linux")]
use temp_support::empty_home;
use temp_support::TempPath;

/// The files `<base>.<extension>` of a database that `makeblastdb` wrote, removed when dropped
/// (kept when the test panics).
struct DatabaseFiles(PathBuf);

impl Drop for DatabaseFiles {
    fn drop(&mut self) {
        if std::thread::panicking() {
            return;
        }
        // No `unwrap` in a `Drop`: a directory that cannot be read leaves its files.
        let (Some(name), Some(parent)) = (self.0.file_name(), self.0.parent()) else {
            return;
        };
        let prefix = format!("{}.", name.to_string_lossy());
        if let Ok(entries) = fs::read_dir(parent) {
            for entry in entries.flatten() {
                if entry.file_name().to_string_lossy().starts_with(&prefix) {
                    let _ = fs::remove_file(entry.path());
                }
            }
        }
    }
}

fn temp_path(stem: &str, extension: &str) -> PathBuf {
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("system time before Unix epoch")
        .as_nanos();
    std::env::temp_dir().join(format!(
        "losat_cli_{stem}_{}_{}.{}",
        std::process::id(),
        nanos,
        extension
    ))
}

fn losat_binary() -> PathBuf {
    if let Some(path) = option_env!("CARGO_BIN_EXE_losat") {
        return PathBuf::from(path);
    }

    let mut path = std::env::current_exe().expect("current test executable");
    path.pop();
    if path.file_name().is_some_and(|name| name == "deps") {
        path.pop();
    }
    path.push(format!("losat{}", std::env::consts::EXE_SUFFIX));
    path
}

/// The binary with no `LOSAT_*` variable that chooses a code path. `LOSAT_BLASTX_WORKER_LOG`
/// stays: a binary built with the `blastx-worker-probe` feature (`cargo test --all-features`, as
/// in CI) needs that file name as soon as a search has more than one thread, and it selects
/// nothing.
fn clean_losat_command() -> Command {
    let mut command = Command::new(losat_binary());
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    command
}

fn run_losat(args: &[&str]) -> Output {
    clean_losat_command()
        .args(args)
        .output()
        .expect("run LOSAT")
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastn_args.cpp:48-53
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastp_args.cpp:47-52
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/tblastx_args.cpp:47-52
#[test]
fn cli_help_and_version_are_available_without_inputs() {
    for args in [
        vec!["--help"],
        vec!["blastn", "-help"],
        vec!["tblastx", "-help"],
        vec!["blastp", "-help"],
    ] {
        let output = run_losat(&args);
        assert!(
            output.status.success(),
            "{args:?} failed: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert!(
            output.stderr.is_empty(),
            "{args:?} should not write help to stderr: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert!(
            String::from_utf8_lossy(&output.stdout).contains("USAGE\n"),
            "{args:?} help should open with NCBI's USAGE heading"
        );
    }

    let output = run_losat(&["--version"]);
    assert!(
        output.status.success(),
        "--version failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(
        String::from_utf8_lossy(&output.stdout).trim(),
        format!("losat {}", env!("CARGO_PKG_VERSION"))
    );
    assert!(
        output.stderr.is_empty(),
        "--version should not write stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
}

// No NCBI counterpart: LOSAT_STARTUP_TRACE is a LOSAT diagnostic variable; it does not change any
// value NCBI computes.
// CI's `--all-features` run checks the feature side of this test (the trace line, no notice); a
// default `cargo test` checks the other (the notice line, no trace). `ci_fast_regressions.py`
// checks the notice on the default release binary.
#[test]
fn startup_trace_needs_the_diagnostics_feature() {
    let plain = clean_losat_command()
        .arg("--version")
        .output()
        .expect("run LOSAT");
    let traced = clean_losat_command()
        .arg("--version")
        .env("LOSAT_STARTUP_TRACE", "1")
        .output()
        .expect("run LOSAT");
    assert!(plain.status.success() && traced.status.success());
    assert_eq!(plain.stdout, traced.stdout);
    assert!(
        plain.stderr.is_empty(),
        "--version should not write stderr: {}",
        String::from_utf8_lossy(&plain.stderr)
    );
    let expected = if cfg!(feature = "diagnostics") {
        "[startup] enter main\n"
    } else {
        "LOSAT_STARTUP_TRACE is ignored: this losat was built without the diagnostics feature \
         (docs/agents/diagnostics.md, \"Diagnostic build\")\n"
    };
    assert_eq!(String::from_utf8_lossy(&traced.stderr), expected);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3631-3639
// NCBI's handlers read the subjects and open the query before the options are checked, so a
// missing file is reported first; LOSAT's rejection of an option that NCBI runs comes where
// NCBI checks the options. The option here is `-evalue DBL_MAX` with composition-based statistics
// (`protein_options_check::check_evalue_limit`), which BLASTP refuses where the search starts.
#[test]
fn unsupported_blastp_option_fails_after_ncbis_file_checks() {
    let missing_query = temp_path("missing_query", "faa");
    let missing_subject = temp_path("missing_subject", "faa");
    let output = clean_losat_command()
        .args(["blastp", "-query"])
        .arg(&missing_query)
        .arg("-subject")
        .arg(&missing_subject)
        .args(["-evalue", "1.7976931348623157e308"])
        .output()
        .expect("run unsupported blastp");
    assert!(!output.status.success(), "a missing subject should fail");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        !stderr.contains("not supported by LOSAT's BLASTP"),
        "the subject is read before the options are checked: {stderr}"
    );

    let query = temp_path("dblmax_query", "faa");
    let subject = temp_path("dblmax_subject", "faa");
    // Test protein: the first residues of E. coli AsnA (RefSeq NP_418200.1).
    std::fs::write(&query, ">q\nMKTAYIAKQRQISFVKSHFSRQ\n").unwrap();
    std::fs::write(&subject, ">s\nMKTAYIAKQRQISFVKSHFSRQ\n").unwrap();
    let output = clean_losat_command()
        .args(["blastp", "-query"])
        .arg(&query)
        .arg("-subject")
        .arg(&subject)
        .args(["-evalue", "1.7976931348623157e308"])
        .output()
        .expect("run unsupported blastp");
    // The same run without `-use_sw_tback`, whose report starts with the same prolog.
    let searched = clean_losat_command()
        .args(["blastp", "-query"])
        .arg(&query)
        .arg("-subject")
        .arg(&subject)
        .args(["-comp_based_stats", "0"])
        .output()
        .expect("run blastp without -use_sw_tback");
    let _ = std::fs::remove_file(&query);
    let _ = std::fs::remove_file(&subject);
    assert!(searched.status.success(), "blastp without -use_sw_tback");
    assert!(!output.status.success(), "unsupported blastp should fail");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("an -evalue of DBL_MAX")
            && stderr.contains("not supported by LOSAT's BLASTP"),
        "unsupported error should name program, option, and reason: {stderr}"
    );
    // The refusal comes where NCBI starts the search, after the outfmt 0 prolog that BLASTP writes
    // before its first batch (line RG item T4b-f): exactly the prolog of the run without the
    // option (its bytes before the first query's report), and no report.
    let prolog = prolog_of(&searched.stdout);
    assert!(
        prolog.starts_with(concat!("BLASTP (LOSAT ", env!("CARGO_PKG_VERSION"), ")\n").as_bytes()),
        "the run without the option starts with the prolog: {}",
        String::from_utf8_lossy(&searched.stdout)
    );
    assert!(
        output.stdout == prolog,
        "only the prolog is written: {}",
        String::from_utf8_lossy(&output.stdout)
    );
}

/// The outfmt 0 prolog of a report: its bytes before the line feeds that open the first query's
/// report (`\n\nQuery=`).
fn prolog_of(report: &[u8]) -> &[u8] {
    let start = report
        .windows(b"\n\nQuery=".len())
        .position(|window| window == b"\n\nQuery=")
        .expect("a report with a query");
    &report[..start]
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2073-2074 (cited at
// `blastp::blast_engine::redo_run::sw_ungapped_refusal`)
// NCBI BLAST+ 2.17.0's `blastp -ungapped -comp_based_stats 0 -use_sw_tback` reads the gapped
// Karlin blocks that an ungapped search does not have and crashes at the traceback of each query
// batch it searches (line NP, items O4b and O4b2-2): LOSAT refuses there, with the text that
// BLASTX and TBLASTN refuse it with, not before the search (NCBI crashes at the redo's set-up,
// before any match is redone). A query without a valid context (only `X`) is not searched, and its run
// is the run without `-use_sw_tback`. The NCBI bytes are the fixture rows `db.ung.sw.*`.
#[test]
fn blastp_ungapped_smith_waterman_traceback_is_refused_at_a_searched_batch() {
    let query = temp_path("ungapped_swtback_query", "faa");
    let invalid = temp_path("ungapped_swtback_invalid", "faa");
    let subject = temp_path("ungapped_swtback_subject", "faa");
    std::fs::write(&query, ">q\nMKTAYIAKQRQISFVKSHFSRQ\n").unwrap();
    std::fs::write(&invalid, ">x\nXXXXXXXXXXXXXXXXXXXXXX\n").unwrap();
    std::fs::write(&subject, ">s\nMKTAYIAKQRQISFVKSHFSRQ\n").unwrap();
    let run = |query: &PathBuf, sw: bool| {
        let mut command = clean_losat_command();
        command
            .args(["blastp", "-query"])
            .arg(query)
            .arg("-subject")
            .arg(&subject)
            .args(["-ungapped", "-comp_based_stats", "0", "-outfmt", "6"]);
        if sw {
            command.arg("-use_sw_tback");
        }
        command.output().expect("run blastp -ungapped")
    };
    let refused = run(&query, true);
    let invalid_sw = run(&invalid, true);
    let invalid_plain = run(&invalid, false);
    let _ = std::fs::remove_file(&query);
    let _ = std::fs::remove_file(&invalid);
    let _ = std::fs::remove_file(&subject);
    assert_eq!(
        refused.status.code(),
        Some(1),
        "the searched batch is refused"
    );
    let stderr = String::from_utf8_lossy(&refused.stderr);
    assert!(
        stderr.contains(
            "-use_sw_tback with -ungapped, on which NCBI BLAST+ 2.17.0's blastp crashes at every query batch it searches, is not supported by LOSAT's BLASTP"
        ),
        "the refusal names both options and NCBI's crash: {stderr}"
    );
    assert!(
        !stderr.contains("without composition-based statistics"),
        "NCBI crashes before any match is redone: {stderr}"
    );
    assert!(refused.stdout.is_empty(), "nothing is written: {stderr}");
    assert!(
        invalid_sw.status.success(),
        "a run without a searched batch ends"
    );
    assert_eq!(invalid_sw.stdout, invalid_plain.stdout);
    assert_eq!(invalid_sw.stderr, invalid_plain.stderr);
    assert!(
        String::from_utf8_lossy(&invalid_sw.stderr).contains("Karlin-Altschul"),
        "the query's warning: {}",
        String::from_utf8_lossy(&invalid_sw.stderr)
    );
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:1285-1294
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1541-1547
// A `-subject` search whose shown hits hold an ungapped HSP of length 0 at the subject's first
// letter (`-ungapped -window_size 0` with a low `-threshold`): the official NCBI BLAST+ 2.17.0
// binary throws its Seq-loc mapper's exception before any query's report and exits 255, with
// nothing on stdout for outfmt 6. LOSAT ends the same way, its message being NCBI's in LOSAT's
// words (`losat::wording`). The inputs are case `edge_l0166/qs0` of line NP's item O4b.
#[test]
fn blastp_ungapped_length_zero_hsp_at_subject_start_ends_with_ncbi_exception() {
    let query = temp_path("ungapped_len0_qs0_query", "faa");
    let subject = temp_path("ungapped_len0_qs0_subject", "faa");
    std::fs::write(
        &query,
        ">q1\nNNYYFHDQPAKTWDMITVPYRPVIRQYEFCFLETFCAQWWAASFSGSHEYFIRCNKFWVP\nHTVFVADAGGSMRWCLEAWLNDSKNLECVEGDMETSDGF\n",
    )
    .unwrap();
    std::fs::write(
        &subject,
        ">s1\nTLFYTYTTNWAVREVYEGEKANDINDQPATYRSVNSFCQLDGSTNFARNLMCHMTEFWCC\nYKKTSQRKEVGQQNLQVMCGPPVVKIDIWYNTEGCMIWCNFCPNPMRNCLHMHYNVSNFS\nTCLDVVKERDELPQ\n",
    )
    .unwrap();
    let root = "/home/coremake/release_build/build/PrepareRelease_Linux64-Alma_JSID_01_170042_130.14.18.128_9008__PrepareRelease_Linux64-Alma_1751374548/c++/compilers/unix/../..";
    let expected = losat::wording::losat_text(&format!(
        "Error: NCBI C++ Exception:\n    T0 \"{root}/src/objects/seq/seq_align_mapper_base.cpp\", line 1292: Error: (CAnnotMapperException::eBadAlignment) Mapped alignment contains gaps and can not be converted to dense-diag.\n\n"
    ))
    .into_owned();
    let mut outputs = Vec::new();
    for threads in ["1", "4"] {
        let output = clean_losat_command()
            .args(["blastp", "-query"])
            .arg(&query)
            .arg("-subject")
            .arg(&subject)
            .args([
                "-window_size",
                "0",
                "-word_size",
                "3",
                "-threshold",
                "1",
                "-matrix",
                "BLOSUM62",
                "-evalue",
                "1e5",
                "-seg",
                "no",
                "-ungapped",
                "-comp_based_stats",
                "0",
                "-outfmt",
                "6",
                "-num_threads",
                threads,
            ])
            .output()
            .expect("run blastp -ungapped -window_size 0");
        outputs.push((threads, output));
    }
    let _ = std::fs::remove_file(&query);
    let _ = std::fs::remove_file(&subject);
    for (threads, output) in outputs {
        assert_eq!(
            output.status.code(),
            Some(255),
            "threads {threads}: {output:?}"
        );
        assert!(output.stdout.is_empty(), "threads {threads}: {output:?}");
        if threads == "1" {
            assert_eq!(String::from_utf8_lossy(&output.stderr), expected);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1630-1637,1855-1860
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:459-463
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:1403-1437
// The search above with `-parse_deflines` and a subject that the scope finds weakly as the query
// (`gb|KCW1|` for `gb|KCW1.1|`): NCBI remaps every `-subject` pair, also without `-subject_loc`
// or with an interval from the first letter, and its mapper keeps this pair at the searched
// coordinates, so the HSP of length 0 at the subject's first letter throws nothing (line WUX
// items D-59-3, D-59-11; review 7 Medium-1). The official NCBI BLAST+ 2.17.0 binary exits 0 with
// the same 701 rows (fixture `bp.len0.kept.6.out`) with no `-subject_loc`, with `1-134`, and
// with one letter put before the subject and `2-135`; a subject that the remap moves (`lcl|other`)
// still throws (exit 255, nothing on stdout).
#[test]
fn blastp_ungapped_length_zero_hsp_of_a_kept_pair_at_subject_start_throws_nothing() {
    let rows = std::fs::read(
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/outfmt0/bp.len0.kept.6.out"),
    )
    .expect("read NCBI's rows");
    let query = temp_path("ungapped_len0_kept_query", "faa");
    std::fs::write(
        &query,
        ">gb|KCW1.1| q\nNNYYFHDQPAKTWDMITVPYRPVIRQYEFCFLETFCAQWWAASFSGSHEYFIRCNKFWVP\nHTVFVADAGGSMRWCLEAWLNDSKNLECVEGDMETSDGF\n",
    )
    .unwrap();
    let letters = "TLFYTYTTNWAVREVYEGEKANDINDQPATYRSVNSFCQLDGSTNFARNLMCHMTEFWCC\nYKKTSQRKEVGQQNLQVMCGPPVVKIDIWYNTEGCMIWCNFCPNPMRNCLHMHYNVSNFS\nTCLDVVKERDELPQ\n";
    let subject = |stem: &str, header: &str, lead: &str| {
        let path = temp_path(stem, "faa");
        std::fs::write(&path, format!(">{header} s\n{lead}{letters}")).unwrap();
        path
    };
    let kept = subject("ungapped_len0_kept_subject", "gb|KCW1|", "");
    let kept_m = subject("ungapped_len0_kept_m_subject", "gb|KCW1|", "M");
    let other_m = subject("ungapped_len0_other_m_subject", "lcl|other", "M");
    let run = |subject: &PathBuf, location: Option<&str>, threads: &str| {
        let mut command = clean_losat_command();
        command
            .args(["blastp", "-query"])
            .arg(&query)
            .arg("-subject")
            .arg(subject)
            .args([
                "-window_size",
                "0",
                "-word_size",
                "3",
                "-threshold",
                "1",
                "-matrix",
                "BLOSUM62",
                "-evalue",
                "1e5",
                "-seg",
                "no",
                "-ungapped",
                "-comp_based_stats",
                "0",
                "-parse_deflines",
                "-outfmt",
                "6",
                "-num_threads",
                threads,
            ]);
        if let Some(location) = location {
            command.args(["-subject_loc", location]);
        }
        command
            .output()
            .expect("run blastp -ungapped -parse_deflines")
    };
    let outputs = [
        ("no -subject_loc", run(&kept, None, "1")),
        ("no -subject_loc, 4 threads", run(&kept, None, "4")),
        ("1-134", run(&kept, Some("1-134"), "1")),
        ("2-135 past a letter", run(&kept_m, Some("2-135"), "1")),
    ];
    let moved = run(&other_m, Some("2-135"), "1");
    for path in [&query, &kept, &kept_m, &other_m] {
        let _ = std::fs::remove_file(path);
    }
    for (case, output) in outputs {
        assert_eq!(output.status.code(), Some(0), "{case}: {output:?}");
        assert!(output.stderr.is_empty(), "{case}: {output:?}");
        assert!(output.stdout == rows, "{case}: the rows differ from NCBI's");
    }
    assert_eq!(moved.status.code(), Some(255), "{moved:?}");
    assert!(moved.stdout.is_empty(), "{moved:?}");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:242-246
#[test]
fn missing_input_file_reports_ncbi_error() {
    let missing_query = temp_path("missing_query", "fa");
    let missing_subject = temp_path("missing_subject", "fa");
    let output = clean_losat_command()
        .args(["blastn", "-outfmt", "6", "-query"])
        .arg(&missing_query)
        .arg("-subject")
        .arg(&missing_subject)
        .output()
        .expect("run blastn with missing input");

    assert!(!output.status.success(), "missing input should fail");
    let stderr = String::from_utf8_lossy(&output.stderr);
    // NCBI opens the subject first (c++/src/algo/blast/blastinput/blastn_args.cpp:63-70), with NCBI's message
    // (ncbiargs.cpp:615-619).
    assert_eq!(output.status.code(), Some(1));
    assert_eq!(
        stderr,
        format!(
            "Command line argument error: Argument \"subject\". File is not accessible:  `{}'\n",
            missing_subject.display()
        ),
        "missing input error should be NCBI's: {stderr}"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:751-758
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:181-184
// A comment line before the first defline is skipped; a first data line that does not
// look like sequence data stops BLASTN with NCBI's reader error.
#[test]
fn malformed_fasta_reports_parse_error() {
    let query = temp_path("malformed_query", "fa");
    let subject = temp_path("valid_subject", "fa");
    fs::write(&query, "!a comment line\n@@@@ACGT\n").expect("write malformed FASTA");
    fs::write(&subject, ">s\nACGTACGTACGT\n").expect("write subject FASTA");

    let output = clean_losat_command()
        .args(["blastn", "-outfmt", "6", "-query"])
        .arg(&query)
        .arg("-subject")
        .arg(&subject)
        .output()
        .expect("run blastn with malformed FASTA");

    let _ = fs::remove_file(&query);
    let _ = fs::remove_file(&subject);

    assert_eq!(output.status.code(), Some(1), "malformed FASTA should fail");
    // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
    assert_eq!(
        String::from_utf8_lossy(&output.stderr),
        losat::wording::losat_text("LOSAT query error: CFastaReader: Near line 2, there's a line that doesn't look like plausible data, but it's not marked as defline or comment.\n")
    );
}

/// Gzip members of `members`, each with bgzip's extra field, concatenated as `bgzip` and
/// `cat a.gz b.gz` write them.
fn gzip_members(members: &[&[u8]]) -> Vec<u8> {
    use std::io::Write;
    let mut bytes = Vec::new();
    for member in members {
        let mut encoder = flate2::GzBuilder::new()
            .extra(b"BC\x02\x00\x00\x00".to_vec())
            .write(&mut bytes, flate2::Compression::default());
        encoder.write_all(member).unwrap();
        encoder.finish().unwrap();
    }
    bytes
}

/// Bzip2 streams, concatenated as pbzip2 and `cat` write them.
fn bzip2_streams(streams: &[&[u8]]) -> Vec<u8> {
    use std::io::Write;
    let mut bytes = Vec::new();
    for stream in streams {
        let mut encoder = bzip2::write::BzEncoder::new(&mut bytes, bzip2::Compression::default());
        encoder.write_all(stream).unwrap();
        encoder.finish().unwrap();
    }
    bytes
}

/// Zstd frames of raw blocks (LOSAT only decodes zstd), each after a skippable frame as pzstd
/// writes one, concatenated.
fn zstd_frames(frames: &[&[u8]]) -> Vec<u8> {
    let mut bytes = Vec::new();
    for frame in frames {
        bytes.extend_from_slice(&0x184D_2A50u32.to_le_bytes());
        bytes.extend_from_slice(&4u32.to_le_bytes());
        bytes.extend_from_slice(b"skip");
        bytes.extend_from_slice(&0xFD2F_B528u32.to_le_bytes());
        bytes.push(0x80 | 0x20);
        bytes.extend_from_slice(&(frame.len() as u32).to_le_bytes());
        let mut blocks = frame.chunks(128 * 1024).peekable();
        if blocks.peek().is_none() {
            bytes.extend_from_slice(&[1, 0, 0]);
        }
        while let Some(block) = blocks.next() {
            let last = u32::from(blocks.peek().is_none());
            let header = last | ((block.len() as u32) << 3);
            bytes.extend_from_slice(&header.to_le_bytes()[..3]);
            bytes.extend_from_slice(block);
        }
    }
    bytes
}

/// The three compressions LOSAT reads by name: a suffix (upper or lower case, as the name rule
/// ignores case), the format's name, and an encoder of concatenated parts.
const COMPRESSIONS: [(&str, &str, &str, fn(&[&[u8]]) -> Vec<u8>); 3] = [
    (".gz", ".GZ", "gzip", gzip_members),
    (".bz2", ".Bz2", "bzip2", bzip2_streams),
    (".zst", ".ZST", "zstd", zstd_frames),
];

const GZ_QUERY: &str = ">q1 first\nACGTTGCAAGGCTTAACCGTATGCGATCCTAGGATCCAATGGTACCTTAGCAGTCGATCGACGTTGCAAGGCTTAACCGTATGCG\n>q2 second\nGGCATGCATGCATTTAGGCCAAGTACGATCGATCGACGTTGCAAGGCTTAACCGTATGCGATCCTAGGATCCAATGG\n";
const GZ_SUBJECT: &str = ">s1 the subject\nTTTTACGTTGCAAGGCTTAACCGTATGCGATCCTAGGATCCAATGGTACCTTAGCAGTCGATCGACGTTGCAAGGCTTAACCGTATGCGAAAAGGCATGCATGCATTTAGGCCAAGTACGATCGATCGACGTTGCAAGGCTTAACCGTATGCGATCCTAGGATCCAATGGCCCC\n";

fn blastn_output(query: &std::path::Path, subject: &std::path::Path, outfmt: &str) -> Output {
    clean_losat_command()
        .args(["blastn", "-outfmt", outfmt, "-query"])
        .arg(query)
        .arg("-subject")
        .arg(subject)
        .output()
        .expect("run blastn")
}

// No NCBI counterpart (line GZ, DECISIONS 1, 3 and 8; `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES`
// exception 8): a `-query` or `-subject` named `.gz`, `.bz2` or `.zst` reads as the plain file,
// in any case of the suffix; the name the user gave is the one the reports show.
#[test]
fn compressed_query_and_subject_read_as_the_plain_files() {
    let query = temp_path("plain_query", "fa");
    let subject = temp_path("plain_subject", "fa");
    fs::write(&query, GZ_QUERY).unwrap();
    fs::write(&subject, GZ_SUBJECT).unwrap();
    let plain = blastn_output(&query, &subject, "6");
    let plain_7 = blastn_output(&query, &subject, "7");
    assert_eq!(
        plain.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&plain.stderr)
    );
    assert!(!plain.stdout.is_empty(), "the plain run has rows");
    let plain_7 = String::from_utf8_lossy(&plain_7.stdout).into_owned();
    let input_line = |text: &str, path: &std::path::Path| {
        let line = format!(
            "# Database: User specified sequence set (Input: {})",
            path.display()
        );
        assert!(text.contains(&line), "{text}");
        text.replace(
            &line,
            "# Database: User specified sequence set (Input: SUBJECT)",
        )
    };
    let plain_7 = input_line(&plain_7, &subject);
    for (suffix, upper, format, encode) in COMPRESSIONS {
        let query_c = temp_path("compressed_query", &format!("fa{suffix}"));
        let subject_c = temp_path("compressed_subject", &format!("fna{upper}"));
        fs::write(&query_c, encode(&[GZ_QUERY.as_bytes()])).unwrap();
        fs::write(&subject_c, encode(&[GZ_SUBJECT.as_bytes()])).unwrap();
        let inflated = blastn_output(&query_c, &subject_c, "6");
        let inflated_7 = blastn_output(&query_c, &subject_c, "7");
        let _ = fs::remove_file(&query_c);
        let _ = fs::remove_file(&subject_c);
        assert_eq!(
            inflated.status.code(),
            Some(0),
            "{format}: {}",
            String::from_utf8_lossy(&inflated.stderr)
        );
        assert_eq!(inflated.stdout, plain.stdout, "{format}");
        assert_eq!(inflated.stderr, plain.stderr, "{format}");
        let inflated_7 = String::from_utf8_lossy(&inflated_7.stdout).into_owned();
        assert_eq!(input_line(&inflated_7, &subject_c), plain_7, "{format}");
        // A gzip trailer is not checked, as makeblastdb does not check it
        // (`makeblastdb_reads_compressed_inputs_as_makeblastdb_does`): a wrong CRC-32 reads as
        // the intact file.
        if format == "gzip" {
            let mut bytes = encode(&[GZ_QUERY.as_bytes()]);
            let crc_at = bytes.len() - 8;
            bytes[crc_at] ^= 0xff;
            let badcrc = temp_path("compressed_query_badcrc", &format!("fa{suffix}"));
            fs::write(&badcrc, bytes).unwrap();
            let read = blastn_output(&badcrc, &subject, "6");
            let _ = fs::remove_file(&badcrc);
            assert_eq!(read.status.code(), Some(0), "{format}: bad CRC");
            assert_eq!(read.stdout, plain.stdout, "{format}: bad CRC");
            assert_eq!(read.stderr, plain.stderr, "{format}: bad CRC");
        }
    }
    let _ = fs::remove_file(&query);
    let _ = fs::remove_file(&subject);
}

// No NCBI counterpart (line GZ, DECISIONS 4 and 9): the members, streams and frames of a
// concatenated file (bgzip's blocks with their extra field and empty end block, pbzip2's
// streams, pzstd's skippable and data frames) are all read; a reader error inside the inflated
// file keeps the line number of the plain file.
#[test]
fn concatenated_parts_are_read_whole_with_the_plain_line_numbers() {
    let subject = temp_path("parts_subject", "fa");
    fs::write(&subject, GZ_SUBJECT).unwrap();
    let (first, second) = GZ_QUERY.split_at(GZ_QUERY.find(">q2").unwrap());
    for (suffix, _, format, encode) in COMPRESSIONS {
        let query_c = temp_path("parts_query", &format!("fa{suffix}"));
        fs::write(
            &query_c,
            encode(&[first.as_bytes(), second.as_bytes(), b""]),
        )
        .unwrap();
        let both = blastn_output(&query_c, &subject, "6");
        let bad_c = temp_path("parts_bad", &format!("fa{suffix}"));
        fs::write(&bad_c, encode(&[b"!a comment line\n", b"@@@@ACGT\n"])).unwrap();
        let bad = blastn_output(&bad_c, &subject, "6");
        let _ = fs::remove_file(&query_c);
        let _ = fs::remove_file(&bad_c);
        assert_eq!(
            both.status.code(),
            Some(0),
            "{format}: {}",
            String::from_utf8_lossy(&both.stderr)
        );
        let rows = String::from_utf8_lossy(&both.stdout).into_owned();
        assert!(
            rows.lines().any(|row| row.starts_with("q1\t")),
            "{format}: {rows}"
        );
        assert!(
            rows.lines().any(|row| row.starts_with("q2\t")),
            "{format}: {rows}"
        );
        assert_eq!(bad.status.code(), Some(1), "{format}");
        // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
        assert_eq!(
            String::from_utf8_lossy(&bad.stderr),
            losat::wording::losat_text("LOSAT query error: CFastaReader: Near line 2, there's a line that doesn't look like plausible data, but it's not marked as defline or comment.\n"),
            "{format}"
        );
    }
    let _ = fs::remove_file(&subject);
}

// No NCBI counterpart (line GZ, DECISIONS 5): a compressed name whose bytes are not that format
// (for `.gz`: that makeblastdb's decompressor fails on) is refused before the search, with exit
// status 1, and `-` is read as it comes (never inflated).
#[test]
fn a_compressed_name_without_that_data_is_refused_before_the_search() {
    let subject = temp_path("text_subject", "fa");
    fs::write(&subject, GZ_SUBJECT).unwrap();
    for (suffix, _, format, _) in COMPRESSIONS {
        let query_c = temp_path("text_query", &format!("fa{suffix}"));
        fs::write(&query_c, GZ_QUERY).unwrap();
        let refused = blastn_output(&query_c, &subject, "6");
        let _ = fs::remove_file(&query_c);
        assert_eq!(refused.status.code(), Some(1), "{format}");
        assert_eq!(refused.stdout, b"", "{format}");
        let stderr = String::from_utf8_lossy(&refused.stderr).into_owned();
        assert!(stderr.starts_with("Error: -query: '"), "{format}: {stderr}");
        assert!(
            stderr.contains(&format!("' is named {suffix} but is not {format} data (")),
            "{format}: {stderr}"
        );
        assert!(
            stderr.trim_end().ends_with(&format!(
                "); LOSAT reads a file named {suffix} through {format}"
            )),
            "{format}: {stderr}"
        );
    }
    let _ = fs::remove_file(&subject);
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1037-1050 (an `-in` name that
// ends in `.gz`, `.bz2` or `.zst`, in any case, is read through a decompressing stream; the title
// defaults to the name as given). The database built from the inflated file is the one built
// from the plain file. Concatenated streams and frames are all read (makeblastdb reads only the
// first bzip2 stream or zstd frame: `PD-LOSAT-NCBI-DEFECTS`, line GZ DECISIONS 9); text under a
// compressed name stops the build by name (DECISIONS 5).
#[test]
fn makeblastdb_reads_compressed_inputs_as_makeblastdb_does() {
    let dir = temp_path("makedb_compressed", "dir");
    fs::create_dir_all(&dir).unwrap();
    let plain = dir.join("s.fna");
    let query = dir.join("q.fna");
    fs::write(&plain, GZ_SUBJECT).unwrap();
    fs::write(&query, GZ_QUERY).unwrap();
    let build = |input: &std::path::Path, out: &str| {
        clean_losat_command()
            .current_dir(&dir)
            .args(["makeblastdb", "-dbtype", "nucl", "-in"])
            .arg(input.file_name().unwrap())
            .args(["-out", out])
            .output()
            .expect("run makeblastdb")
    };
    let search = |db: &str| {
        clean_losat_command()
            .current_dir(&dir)
            .args(["blastn", "-outfmt", "6", "-query", "q.fna", "-db", db])
            .output()
            .expect("run blastn -db")
    };
    let from_plain = build(&plain, "db_plain");
    assert_eq!(
        from_plain.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&from_plain.stderr)
    );
    let plain_rows = search("db_plain");
    assert_eq!(
        plain_rows.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&plain_rows.stderr)
    );
    assert!(!plain_rows.stdout.is_empty());
    let (first, second) = GZ_SUBJECT.split_at(GZ_SUBJECT.find("AAAAGGCATG").unwrap() + 4);
    for (suffix, upper, format, encode) in COMPRESSIONS {
        let name = format!("s.fna{upper}");
        let compressed = dir.join(&name);
        fs::write(&compressed, encode(&[GZ_SUBJECT.as_bytes()])).unwrap();
        let out = format!("db{suffix}");
        let from_compressed = build(&compressed, &out);
        assert_eq!(
            from_compressed.status.code(),
            Some(0),
            "{format}: {}",
            String::from_utf8_lossy(&from_compressed.stderr)
        );
        assert_eq!(from_compressed.stderr, from_plain.stderr, "{format}");
        let log = String::from_utf8_lossy(&from_compressed.stdout).into_owned();
        assert!(
            log.contains(&format!("New DB title:  {name}\n")),
            "{format}: {log}"
        );
        assert!(log.contains("added 1 sequences in"), "{format}: {log}");
        for extension in ["nsq", "nhr"] {
            assert_eq!(
                fs::read(dir.join(format!("{out}.{extension}"))).unwrap(),
                fs::read(dir.join(format!("db_plain.{extension}"))).unwrap(),
                "{format}: {extension}"
            );
        }
        let rows = search(&out);
        assert_eq!(rows.stdout, plain_rows.stdout, "{format}");

        // Two parts (a record split over them) read as one input: "added 1 sequences".
        let parts = dir.join(format!("parts.fna{suffix}"));
        fs::write(&parts, encode(&[first.as_bytes(), second.as_bytes()])).unwrap();
        let from_parts = build(&parts, &format!("db_parts{suffix}"));
        assert_eq!(
            from_parts.status.code(),
            Some(0),
            "{format}: {}",
            String::from_utf8_lossy(&from_parts.stderr)
        );
        assert_eq!(
            fs::read(dir.join(format!("db_parts{suffix}.nsq"))).unwrap(),
            fs::read(dir.join("db_plain.nsq")).unwrap(),
            "{format}: the parts"
        );

        let text = dir.join(format!("text.fna{suffix}"));
        fs::write(&text, GZ_SUBJECT).unwrap();
        let refused = build(&text, &format!("db_text{suffix}"));
        assert_eq!(refused.status.code(), Some(1), "{format}");
        let stderr = String::from_utf8_lossy(&refused.stderr).into_owned();
        assert!(
            stderr.contains(&format!("losat makeblastdb: -in: 'text.fna{suffix}' is named {suffix} but is not {format} data (")),
            "{format}: {stderr}"
        );
        assert!(
            !dir.join(format!("db_text{suffix}.nsq")).exists(),
            "{format}: the failed build leaves no files"
        );

        // NCBI reference (598d8ae6): c++/src/util/compress/api/zlib.cpp:1513-1526
        // makeblastdb skips a gzip member's trailer without checking it: a wrong CRC-32, or a
        // trailer cut short, builds the database of the intact file (makeblastdb 2.17.0,
        // 2026-11-08: exit 0, "added 1 sequences", no message).
        if format == "gzip" {
            let intact = encode(&[GZ_SUBJECT.as_bytes()]);
            let mut badcrc = intact.clone();
            let crc_at = intact.len() - 8;
            badcrc[crc_at] ^= 0xff;
            let cut = intact[..intact.len() - 4].to_vec();
            for (case, bytes) in [("badcrc", badcrc), ("cut4", cut)] {
                let input = dir.join(format!("{case}.fna.gz"));
                fs::write(&input, bytes).unwrap();
                let out = format!("db_{case}");
                let built = build(&input, &out);
                assert_eq!(
                    built.status.code(),
                    Some(0),
                    "{case}: {}",
                    String::from_utf8_lossy(&built.stderr)
                );
                assert_eq!(built.stderr, from_plain.stderr, "{case}");
                for extension in ["nsq", "nhr"] {
                    assert_eq!(
                        fs::read(dir.join(format!("{out}.{extension}"))).unwrap(),
                        fs::read(dir.join(format!("db_plain.{extension}"))).unwrap(),
                        "{case}: {extension}"
                    );
                }
            }
        }
    }
    let _ = fs::remove_dir_all(&dir);
}

// NCBI reference (598d8ae6): c++/include/util/compress/zstd.hpp:693-697
// NCBI reference (598d8ae6): c++/src/util/compress/api/zstd.cpp:937-941
// makeblastdb gives libzstd the file's first 16 KiB and room for 16 KiB of output; a first frame
// that declares its content size, at most that room, and ends within those bytes is read in one
// pass whatever window it declares (makeblastdb 2.17.0, probe of 2026-12-22, line RL4 item
// zstd-single-pass-window: a window of 256 MiB, exit 0, "added 1 sequences"). LOSAT reads it so
// (`blastinput::compressed`, `ZSTD_ONE_PASS_LIMIT`): the database is the plain file's.
#[test]
fn makeblastdb_reads_a_large_window_zstd_frame_in_one_pass_as_makeblastdb_does() {
    let dir = temp_path("makedb_zstd_one_pass", "dir");
    fs::create_dir_all(&dir).unwrap();
    let content = GZ_SUBJECT.as_bytes();
    let size = u32::try_from(content.len()).unwrap();
    // The magic number; a Frame_Header_Descriptor of a 4-byte Frame_Content_Size, without the
    // Single_Segment_Flag; the Window_Descriptor of window log 28 (256 MiB, over the 128 MiB that
    // libzstd allows a frame it does not read in one pass); the content size; one raw block, the
    // last; no checksum.
    let mut frame = 0xFD2F_B528u32.to_le_bytes().to_vec();
    frame.extend_from_slice(&[0x80, 18 << 3]);
    frame.extend_from_slice(&size.to_le_bytes());
    frame.extend_from_slice(&(1 | (size << 3)).to_le_bytes()[..3]);
    frame.extend_from_slice(content);
    fs::write(dir.join("a.fna"), content).unwrap();
    fs::write(dir.join("a.fna.zst"), &frame).unwrap();
    let build = |input: &str, out: &str| {
        clean_losat_command()
            .current_dir(&dir)
            .args(["makeblastdb", "-dbtype", "nucl", "-in", input, "-out", out])
            .output()
            .expect("run makeblastdb")
    };
    let from_plain = build("a.fna", "db_plain");
    let from_zst = build("a.fna.zst", "db_zst");
    for (name, run) in [("plain", &from_plain), ("zst", &from_zst)] {
        assert_eq!(
            run.status.code(),
            Some(0),
            "{name}: {}",
            String::from_utf8_lossy(&run.stderr)
        );
    }
    assert_eq!(from_zst.stderr, from_plain.stderr);
    let log = String::from_utf8_lossy(&from_zst.stdout).into_owned();
    assert!(log.contains("New DB title:  a.fna.zst\n"), "{log}");
    assert!(log.contains("added 1 sequences in"), "{log}");
    for extension in ["nsq", "nhr"] {
        assert_eq!(
            fs::read(dir.join(format!("db_zst.{extension}"))).unwrap(),
            fs::read(dir.join(format!("db_plain.{extension}"))).unwrap(),
            "{extension}"
        );
    }
    let _ = fs::remove_dir_all(&dir);
}

// NCBI reference (598d8ae6): c++/src/util/compress/api/zstd.cpp:937-967, 1000-1016
// NCBI reference (598d8ae6): c++/src/util/compress/api/streambuf.cpp:377-441
// makeblastdb ends a zstd file's data at the end of the file, wherever it falls: from a file cut
// short inside a frame's blocks it builds the database of the bytes libzstd gave out before the
// end (exit 0), and from one cut inside the first frame's header nothing ("No sequences added",
// exit 1). makeblastdb 2.17.0, probes of 2026-12-23 (line RL4, item zstd-cut-first-frame), frames
// of window log 20: two raw blocks cut 20 bytes into the second one's content give 125 bytes, the
// second record cut short; an RLE block of 30,000 bytes that ends the file gives the 16,384 bytes
// of one call's room; 6 bytes of the frame's header give nothing. LOSAT reads them so
// (`blastinput::compressed`, `StreamCalls`): the database is that of the plain bytes given.
#[test]
fn makeblastdb_reads_a_zstd_file_cut_short_as_makeblastdb_does() {
    let dir = temp_path("makedb_zstd_cut", "dir");
    fs::create_dir_all(&dir).unwrap();
    // A block's 3-byte header: Last_Block, Block_Type (0 raw, 1 RLE), Block_Size.
    let block = |kind: u32, size: usize, last: bool| {
        let size = u32::try_from(size).unwrap();
        (u32::from(last) | (kind << 1) | (size << 3)).to_le_bytes()[..3].to_vec()
    };
    // The magic number; a Frame_Header_Descriptor of no content size and no checksum; the
    // Window_Descriptor of window log 20.
    let header = [&0xFD2F_B528u32.to_le_bytes()[..], &[0x00, 0x50]].concat();
    let record = |name: &str| {
        let mut text = format!(">{name}\n").into_bytes();
        text.extend(b"ACGT".iter().cycle().take(100));
        text.push(b'\n');
        text
    };
    let (a1, a2) = (record("a1"), record("a2"));
    let raw = [
        &header[..],
        &block(0, a1.len(), false),
        &a1,
        &block(0, a2.len(), true),
        &a2,
    ]
    .concat();
    let raw_text = [&a1[..], &a2].concat();
    let rle = [
        &header[..],
        &block(0, 4, false),
        b">s1\n",
        &block(1, 30_000, false),
        b"A",
        &block(0, 1, true),
        b"\n",
    ]
    .concat();
    let rle_text = [&b">s1\n"[..], &[b'A'; 30_000], b"\n"].concat();
    let build = |input: &str, out: &str| {
        clean_losat_command()
            .current_dir(&dir)
            .args(["makeblastdb", "-dbtype", "nucl", "-in", input, "-out", out])
            .output()
            .expect("run makeblastdb")
    };
    // The file cut short, the bytes of it that makeblastdb read, the sequences it added.
    for (name, cut, given, added) in [
        ("raw", &raw[..137], &raw_text[..125], 2),
        ("rle", &rle[..17], &rle_text[..16_384], 1),
    ] {
        fs::write(dir.join(format!("{name}.fna")), given).unwrap();
        fs::write(dir.join(format!("{name}.fna.zst")), cut).unwrap();
        let from_plain = build(&format!("{name}.fna"), &format!("db_{name}_plain"));
        let from_zst = build(&format!("{name}.fna.zst"), &format!("db_{name}_zst"));
        for (arm, run) in [("plain", &from_plain), ("zst", &from_zst)] {
            assert_eq!(
                run.status.code(),
                Some(0),
                "{name} {arm}: {}",
                String::from_utf8_lossy(&run.stderr)
            );
        }
        assert_eq!(from_zst.stderr, from_plain.stderr, "{name}");
        let log = String::from_utf8_lossy(&from_zst.stdout).into_owned();
        assert!(
            log.contains(&format!("added {added} sequences in")),
            "{name}: {log}"
        );
        for extension in ["nsq", "nhr"] {
            assert_eq!(
                fs::read(dir.join(format!("db_{name}_zst.{extension}"))).unwrap(),
                fs::read(dir.join(format!("db_{name}_plain.{extension}"))).unwrap(),
                "{name}: {extension}"
            );
        }
    }
    // The frame's header cut after 6 bytes: makeblastdb's stderr (its error in LOSAT's words)
    // and exit status.
    fs::write(dir.join("header.fna.zst"), &raw[..6]).unwrap();
    let from_header = build("header.fna.zst", "db_header");
    assert_eq!(from_header.status.code(), Some(1));
    assert_eq!(
        String::from_utf8_lossy(&from_header.stderr),
        "Warning: [makeblastdb] \nInput file header.fna.zst does NOT appear to be FASTA \
         (processing anyway).\nAdvise validating database with 'blastdbcheck -dbtype \
         [prot|nucl] -db ${DBNAME}'\n\nLOSAT database creation error: No sequences added\n"
    );
    let _ = fs::remove_dir_all(&dir);
}

// NCBI reference (598d8ae6): c++/src/util/compress/api/bzip2.cpp:770-841, 858-872
// NCBI reference (598d8ae6): c++/src/util/compress/api/streambuf.cpp:377-441
// makeblastdb ends a `.bz2` file's data at the end of the file, wherever it falls: from a file
// cut short it builds the database of the bytes libbzip2 gave out before the end (exit 0), and
// from one cut inside the stream's header nothing ("No sequences added", exit 1). makeblastdb
// 2.17.0, probes of 2026-12-23 (line RL4, item compressed-cut-gz-bz2) on
// `tests/compressed/cut_blocks.fa.bz2` (blocks whose last symbols lie in its bytes 2031, 4023,
// 5968, 8068, 10033, ..., 19782): cut after the byte 2031, 16,384 bytes (one call's room); after
// 4023, 98,299; inside block 5, blocks 1-4 (392,614); inside the stream's trailer, all; and
// `one_block.fa.bz2` cut after its block's last byte, all of it. LOSAT reads them so
// (`blastinput::compressed`, `Bzip2Streams`): the database is that of the plain bytes given.
// LOSAT reads a later stream from its own start as makeblastdb reads that stream alone
// (`PD-LOSAT-NCBI-DEFECTS`, exception 7; makeblastdb stops at the first stream's end): `cut_blocks`
// cut after its byte 2031 gives the same 16,384 bytes after the whole `one_block`.
#[test]
fn makeblastdb_reads_a_bzip2_file_cut_short_as_makeblastdb_does() {
    let dir = temp_path("makedb_bzip2_cut", "dir");
    fs::create_dir_all(&dir).unwrap();
    let fixtures = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/compressed");
    let blocks = fs::read(fixtures.join("cut_blocks.fa.bz2")).unwrap();
    let one = fs::read(fixtures.join("one_block.fa.bz2")).unwrap();
    let plain = |compressed: &[u8]| {
        let mut plain = Vec::new();
        std::io::Read::read_to_end(&mut bzip2::read::BzDecoder::new(compressed), &mut plain)
            .unwrap();
        plain
    };
    let (blocks_plain, one_plain) = (plain(&blocks), plain(&one));
    let later = [&one[..], &blocks[..2032]].concat();
    let later_plain = [&one_plain[..], &blocks_plain[..16_384]].concat();
    let build = |input: &str, out: &str| {
        clean_losat_command()
            .current_dir(&dir)
            .args(["makeblastdb", "-dbtype", "nucl", "-in", input, "-out", out])
            .output()
            .expect("run makeblastdb")
    };
    // The file cut short, the bytes of it that makeblastdb read, the sequences it added.
    for (name, cut, given, added) in [
        ("block1", &blocks[..2_032], &blocks_plain[..16_384], 1),
        ("block2", &blocks[..4_024], &blocks_plain[..98_299], 3),
        ("inside5", &blocks[..9_050], &blocks_plain[..392_614], 10),
        ("trailer", &blocks[..19_784], &blocks_plain[..], 24),
        ("one", &one[..2_409], &one_plain[..], 2),
        ("later", &later[..], &later_plain[..], 3),
    ] {
        fs::write(dir.join(format!("{name}.fna")), given).unwrap();
        fs::write(dir.join(format!("{name}.fna.bz2")), cut).unwrap();
        let from_plain = build(&format!("{name}.fna"), &format!("db_{name}_plain"));
        let from_bz2 = build(&format!("{name}.fna.bz2"), &format!("db_{name}_bz2"));
        for (arm, run) in [("plain", &from_plain), ("bz2", &from_bz2)] {
            assert_eq!(
                run.status.code(),
                Some(0),
                "{name} {arm}: {}",
                String::from_utf8_lossy(&run.stderr)
            );
        }
        assert_eq!(from_bz2.stderr, from_plain.stderr, "{name}");
        let log = String::from_utf8_lossy(&from_bz2.stdout).into_owned();
        assert!(
            log.contains(&format!("added {added} sequences in")),
            "{name}: {log}"
        );
        for extension in ["nsq", "nhr"] {
            assert_eq!(
                fs::read(dir.join(format!("db_{name}_bz2.{extension}"))).unwrap(),
                fs::read(dir.join(format!("db_{name}_plain.{extension}"))).unwrap(),
                "{name}: {extension}"
            );
        }
    }
    // The stream's header cut after 4 bytes ("BZh1"): makeblastdb's stderr (its error in
    // LOSAT's words) and exit status.
    fs::write(dir.join("header.fna.bz2"), &blocks[..4]).unwrap();
    let from_header = build("header.fna.bz2", "db_header");
    assert_eq!(from_header.status.code(), Some(1));
    assert_eq!(
        String::from_utf8_lossy(&from_header.stderr),
        "Warning: [makeblastdb] \nInput file header.fna.bz2 does NOT appear to be FASTA \
         (processing anyway).\nAdvise validating database with 'blastdbcheck -dbtype \
         [prot|nucl] -db ${DBNAME}'\n\nLOSAT database creation error: No sequences added\n"
    );
    let _ = fs::remove_dir_all(&dir);
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:792-836
// NCBI reference (598d8ae6): c++/src/util/compress/api/streambuf.cpp:377-441
// NCBI reference (598d8ae6): c++/src/util/format_guess.cpp:650-657
// The test of the format reads makeblastdb's calls of the decompressor (16 KiB of the file, 16 KiB
// of output) until it has its 8,096 bytes. A call that fails throws out of `istream::read`, which
// then gives no byte, whatever the calls before it gave: the file "does NOT appear to be FASTA".
// A fault that only a later call meets gives no such warning. Both fail the build. makeblastdb
// 2.17.0, 2026-12-27 (line RL4, item compressed-cut-gz-bz2), exit status 6 in all; LOSAT's refusal
// has its own words and exit status 1.
#[test]
fn makeblastdb_reads_damaged_compressed_data_in_the_format_test_as_makeblastdb_does() {
    let dir = temp_path("makedb_compressed_damaged", "dir");
    fs::create_dir_all(&dir).unwrap();
    let fixtures = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/compressed");
    let flipped = |fixture: &str, at: usize| {
        let mut bytes = fs::read(fixtures.join(fixture)).unwrap();
        bytes[at] ^= 0x10;
        bytes
    };
    let mut state = 11_u32;
    let mut fasta = |len: usize| {
        let mut text = b">r\n".to_vec();
        while text.len() < len {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            text.push(match text.len() % 61 {
                0 => b'\n',
                _ => b"ACGTRYSWKMBDHVN"[(state >> 16) as usize % 15],
            });
        }
        text
    };
    // A block of 5,000 bytes, which the first call gives, then one of 90,000 bytes, which lies
    // across the file's 16 KiB reads, damaged after the first of them.
    let mut second_read = Vec::new();
    let mut encoder = bzip2::write::BzEncoder::new(&mut second_read, bzip2::Compression::new(1));
    std::io::Write::write_all(&mut encoder, &fasta(5_000)).unwrap();
    std::io::Write::flush(&mut encoder).unwrap();
    std::io::Write::write_all(&mut encoder, &fasta(90_000)).unwrap();
    encoder.finish().unwrap();
    assert!(second_read.len() > 40_000, "{}", second_read.len());
    second_read[20_000..20_040].fill(0);
    // A gzip member of 16,000 bytes in fewer than 4 KiB, which makeblastdb inflates at the end of
    // the file, going on in the same read after the bytes that it gives: cut short in its last 2
    // bytes of data, and whole before a block of the invalid type 3.
    let small = gzip_members(&[&fasta(4_000).repeat(4)]);
    assert!(small.len() < 4_000, "{}", small.len());
    let small_cut = small[..small.len() - 10].to_vec();
    let small_tail = [&small[..], &[0x07], &[0xff; 40]].concat();
    // A gzip member of one stored block, then a block of the invalid type 3.
    let mut stored = |len: u16| {
        let mut bytes = b"\x1f\x8b\x08\0\0\0\0\0\0\x03\0".to_vec();
        bytes.extend(len.to_le_bytes());
        bytes.extend((!len).to_le_bytes());
        bytes.extend(fasta(usize::from(len)));
        bytes.push(0x07);
        bytes.extend([0xff; 40]);
        bytes
    };
    for (name, bytes, warned) in [
        // The first block's CRC, met after its 8,415 bytes.
        ("crc.fa.bz2", flipped("one_block.fa.bz2", 11), true),
        // The first block's magic number.
        ("magic.fa.bz2", flipped("cut_blocks.fa.bz2", 5), true),
        // The first block's CRC, met after its 98,146 bytes.
        ("long.fa.bz2", flipped("cut_blocks.fa.bz2", 11), false),
        ("second.fa.bz2", second_read, true),
        ("stored12000.fa.gz", stored(12_000), true),
        ("stored20000.fa.gz", stored(20_000), false),
        ("small_cut.fa.gz", small_cut, true),
        ("small_tail.fa.gz", small_tail, true),
    ] {
        fs::write(dir.join(name), bytes).unwrap();
        let run = clean_losat_command()
            .current_dir(&dir)
            .args(["makeblastdb", "-dbtype", "nucl", "-in", name])
            .output()
            .expect("run makeblastdb");
        let stderr = String::from_utf8_lossy(&run.stderr).into_owned();
        assert_eq!(run.status.code(), Some(1), "{name}: {stderr}");
        assert_eq!(
            stderr.contains(&format!("Input file {name} does NOT appear to be FASTA")),
            warned,
            "{name}: {stderr}"
        );
        let (suffix, format) = if name.ends_with(".gz") {
            (".gz", "gzip")
        } else {
            (".bz2", "bzip2")
        };
        assert!(
            stderr.contains(&format!(
                "'{name}' is named {suffix} but is not {format} data"
            )),
            "{name}: {stderr}"
        );
    }
    let _ = fs::remove_dir_all(&dir);
}

// LOSAT: the build goes on from what the format test inflated of the first file and opens each
// later one again (`writedb::makeblastdb::verify_input_files`): each file is read whole, once,
// also one named twice.
#[test]
fn makeblastdb_reads_several_compressed_files_as_the_plain_ones() {
    let dir = temp_path("makedb_compressed_several", "dir");
    fs::create_dir_all(&dir).unwrap();
    let fixtures = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/compressed");
    for name in ["one_block", "cut_blocks"] {
        let compressed = fs::read(fixtures.join(format!("{name}.fa.bz2"))).unwrap();
        let mut plain = Vec::new();
        std::io::Read::read_to_end(
            &mut bzip2::read::BzDecoder::new(&compressed[..]),
            &mut plain,
        )
        .unwrap();
        fs::write(dir.join(format!("{name}.fa.bz2")), compressed).unwrap();
        fs::write(dir.join(format!("{name}.fa")), plain).unwrap();
    }
    let build = |input: &str, out: &str| {
        let run = clean_losat_command()
            .current_dir(&dir)
            .args(["makeblastdb", "-dbtype", "nucl", "-title", "t"])
            .args(["-in", input, "-out", out])
            .output()
            .expect("run makeblastdb");
        assert_eq!(
            run.status.code(),
            Some(0),
            "{input}: {}",
            String::from_utf8_lossy(&run.stderr)
        );
        (
            run.stderr,
            ["nsq", "nhr"].map(|suffix| fs::read(dir.join(format!("{out}.{suffix}"))).unwrap()),
        )
    };
    assert!(
        build(
            "cut_blocks.fa.bz2 one_block.fa.bz2 cut_blocks.fa.bz2",
            "db_bz2"
        ) == build("cut_blocks.fa one_block.fa cut_blocks.fa", "db_plain")
    );
    let _ = fs::remove_dir_all(&dir);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:140-152
// NCBI reads the queries one batch at a time: a reader error in a later batch comes after
// the reports of the batches before, without the epilog (oracle BI b_q_b2_bad_7), and in
// the first batch before any report.
#[test]
fn a_reader_error_in_a_later_query_batch_follows_the_earlier_reports() {
    let query = temp_path("later_batch_query", "fa");
    let subject = temp_path("later_batch_subject", "fa");
    let sequence = "ACGTTGCAAGGCTTAACCGTATGCGATCCTAGGATCCAATGGTACCTTAGCAGTCGATCG".repeat(5);
    let mut lines = String::from(">q1\n");
    for chunk in sequence.as_bytes().chunks(60) {
        lines.push_str(std::str::from_utf8(chunk).unwrap());
        lines.push('\n');
    }
    lines.push_str(">q2\n@@@@\n");
    fs::write(&query, &lines).expect("write query FASTA");
    fs::write(&subject, format!(">s1\n{sequence}\n")).expect("write subject FASTA");
    let run = |batch_size: Option<&str>| {
        let mut command = clean_losat_command();
        command.args(["blastn", "-outfmt", "7", "-query"]);
        command.arg(&query).arg("-subject").arg(&subject);
        match batch_size {
            Some(size) => command.env("BATCH_SIZE", size),
            None => command.env_remove("BATCH_SIZE"),
        };
        command.output().expect("run blastn")
    };
    let later = run(Some("300"));
    let first = run(None);
    let _ = fs::remove_file(&query);
    let _ = fs::remove_file(&subject);
    // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
    let error = losat::wording::losat_text("LOSAT query error: CFastaReader: Near line 8, there's a line that doesn't look like plausible data, but it's not marked as defline or comment.\n");
    for output in [&later, &first] {
        assert_eq!(output.status.code(), Some(1));
        assert_eq!(String::from_utf8_lossy(&output.stderr), error);
    }
    let report = String::from_utf8_lossy(&later.stdout);
    assert!(
        report.starts_with(concat!(
            "# BLASTN (LOSAT ",
            env!("CARGO_PKG_VERSION"),
            ")\n# Query: q1\n"
        )) && !report.contains("# BLAST processed"),
        "{report}"
    );
    assert!(first.stdout.is_empty(), "{:?}", first.stdout);
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:252-255
// BLASTP's pairwise formats, outfmt 0 and the query-anchored 1 to 4, write through one formatter
// stream, which throws on a failed write: NCBI BLAST+ 2.17.0 (`blastp -query of1/qa.fa -subject
// of1/sp.fa -num_threads 1`, line RG T3a review 2 D4) exits with status 6 and that message for each
// of them, to `-out /dev/full` and to a standard output on `/dev/full`.
#[cfg(target_os = "linux")]
#[test]
fn a_failed_write_of_a_blastp_pairwise_format_exits_as_ncbi() {
    let of1 = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/of1");
    let (query, subject) = (of1.join("qa.fa"), of1.join("sp.fa"));
    for outfmt in ["0", "1", "2", "3", "4"] {
        for to_out in [true, false] {
            let mut command = clean_losat_command();
            command.args(["blastp", "-outfmt", outfmt, "-query"]);
            command.arg(&query).arg("-subject").arg(&subject);
            if to_out {
                command.args(["-out", "/dev/full"]);
            } else {
                command.stdout(
                    fs::OpenOptions::new()
                        .write(true)
                        .open("/dev/full")
                        .expect("open /dev/full"),
                );
            }
            let output = command.output().expect("run blastp");
            assert_eq!(
                (
                    output.status.code(),
                    String::from_utf8_lossy(&output.stderr).into_owned()
                ),
                (Some(6), "BLAST failed to write output\n".to_string()),
                "outfmt {outfmt}, -out {to_out}"
            );
        }
    }
}

/// A report device whose writes fail (`on_failing_device`).
#[cfg(target_os = "linux")]
#[derive(Clone, Copy, Debug)]
enum FailingDevice {
    /// `-out /dev/full`.
    OutFull,
    /// Standard output on `/dev/full`.
    StdoutFull,
    /// Standard output on a pipe whose reader closed it before the start.
    StdoutClosed,
}

/// `command` writing its report on `device`.
#[cfg(target_os = "linux")]
fn on_failing_device(command: &mut Command, device: FailingDevice) {
    match device {
        FailingDevice::OutFull => {
            command.args(["-out", "/dev/full"]);
        }
        FailingDevice::StdoutFull => {
            command.stdout(
                fs::OpenOptions::new()
                    .write(true)
                    .open("/dev/full")
                    .expect("open /dev/full"),
            );
        }
        FailingDevice::StdoutClosed => {
            command.stdout(crate::closed_pipe::closed_pipe());
        }
    }
}

/// The end of a run whose write of the report failed where NCBI's exit status is 0: LOSAT's run
/// ends with "BLAST failed to write output", exit status 6 (Owner decision RGCUT-1, 2026-12-04,
/// Q-RGCUT=A: a run that failed always ends non-zero), and nothing panics.
#[cfg(target_os = "linux")]
fn assert_failed_write_ends_with_6(output: &Output, context: &str) {
    // A size limit refuses an instrumented build's profile too: its lines are not compared.
    let stderr = crate::llvm_profile::without_profile_errors(&output.stderr);
    let stderr = String::from_utf8_lossy(&stderr);
    assert_eq!(output.status.code(), Some(6), "{context}: {stderr}");
    assert!(
        stderr.ends_with("BLAST failed to write output\n"),
        "{context}: {stderr}"
    );
    assert_eq!(
        stderr.matches("BLAST failed to write output").count(),
        1,
        "{context}: {stderr}"
    );
    assert!(!stderr.contains("panicked"), "{context}: {stderr}");
}

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:313-316
// NCBI reference (598d8ae6): c++/include/algo/blast/format/blast_format.hpp:415
// A SAM report (outfmt 17) is written by `~CSAM_Formatter` after `~CBlastFormat` reset the stream's
// exceptions: NCBI BLAST+ 2.17.0 does not report its failed write and exits 0 (rows
// db.device.bn.outfull.17, db.device.bn.stdoutfull.17 and db.device.bn.stdoutclosed.17 of
// tests/db_search_manifest/blastn.device.tsv, bn_17_out_full of tests/blast_formatter/streams.tsv);
// LOSAT's search and blast_formatter end with exit status 6 on each failing device (RGCUT-1).
#[cfg(target_os = "linux")]
#[test]
fn a_failed_write_of_a_sam_report_ends_with_exit_status_6() {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/blast_formatter/in");
    for device in [
        FailingDevice::OutFull,
        FailingDevice::StdoutFull,
        FailingDevice::StdoutClosed,
    ] {
        let mut search = clean_losat_command();
        search.args(["blastn", "-outfmt", "17", "-query"]);
        search
            .arg(dir.join("q.fa"))
            .arg("-subject")
            .arg(dir.join("s.fa"));
        search.current_dir(env!("CARGO_TARGET_TMPDIR"));
        on_failing_device(&mut search, device);
        let output = search.output().expect("run blastn");
        assert_failed_write_ends_with_6(&output, &format!("blastn {device:?}"));
        let mut formatter = clean_losat_command();
        formatter.args(["blast_formatter", "-outfmt", "17", "-archive"]);
        formatter.arg(dir.join("bn.asn"));
        formatter.current_dir(env!("CARGO_TARGET_TMPDIR"));
        on_failing_device(&mut formatter, device);
        let output = formatter.output().expect("run blast_formatter");
        assert_failed_write_ends_with_6(&output, &format!("blast_formatter {device:?}"));
    }
}

// A SAM report in a file one byte short of its size (RLIMIT_FSIZE, SIGXFSZ ignored): the write
// of its last bytes fails after `~CBlastFormat`; NCBI exits 0, LOSAT 6 (RGCUT-1).
#[cfg(target_os = "linux")]
#[test]
fn a_sam_report_one_byte_over_the_file_size_limit_ends_with_exit_status_6() {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/blast_formatter/in");
    let search = |out: &std::path::Path| {
        let mut command = clean_losat_command();
        command.args(["blastn", "-outfmt", "17", "-query"]);
        command
            .arg(dir.join("q.fa"))
            .arg("-subject")
            .arg(dir.join("s.fa"));
        command.arg("-out").arg(out);
        command
    };
    let whole = TempPath::new(temp_path("sam_fsize_whole", "sam"));
    let output = search(&whole).output().expect("run blastn");
    assert_eq!(output.status.code(), Some(0), "{output:?}");
    let size = fs::metadata(&*whole).expect("the whole report").len();
    assert!(size > 1, "{size}");
    let short = TempPath::new(temp_path("sam_fsize_short", "sam"));
    let plain = search(&short);
    let mut command = Command::new("sh");
    command
        .arg("-c")
        .arg(r#"trap '' XFSZ; l=$1; shift; exec prlimit --fsize="$l" -- "$@""#)
        .arg("sh")
        .arg((size - 1).to_string())
        .arg(plain.get_program())
        .args(plain.get_args());
    for (variable, value) in plain.get_envs() {
        match value {
            Some(value) => command.env(variable, value),
            None => command.env_remove(variable),
        };
    }
    let output = command.output().expect("run blastn under the size limit");
    assert_failed_write_ends_with_6(&output, &format!("fsize {}", size - 1));
}

// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:317-324
// An ASN.1 archive (outfmt 11) to `-out /dev/full` that the stream's buffer holds to the end: the
// object stream's destructor posts 802.4 at its flush and NCBI's run goes on with a bad stream to
// its end, exit status 0 (as blast_formatter's row bn_11_fsize_out_1000 of
// tests/blast_formatter/streams.tsv); LOSAT's ends after the post with "BLAST failed to write
// output", exit status 6 (RGCUT-1).
#[cfg(target_os = "linux")]
#[test]
fn a_failed_archive_write_ends_with_exit_status_6_after_its_post() {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/blast_formatter/in");
    let mut command = clean_losat_command();
    command.args(["blastn", "-outfmt", "11", "-query"]);
    command
        .arg(dir.join("q.fa"))
        .arg("-subject")
        .arg(dir.join("s.fa"));
    command.current_dir(env!("CARGO_TARGET_TMPDIR"));
    on_failing_device(&mut command, FailingDevice::OutFull);
    let output = command.output().expect("run blastn");
    assert_failed_write_ends_with_6(&output, "blastn -outfmt 11");
    let stderr = String::from_utf8_lossy(&output.stderr);
    let post = stderr
        .find("(802.4)")
        .expect("the post of the failed write");
    assert!(
        post < stderr.find("BLAST failed to write output").unwrap(),
        "{stderr}"
    );
}

// A failed write of the masking and database tools' output that is no closed pipe (`/dev/full`)
// leaves NCBI's stream bad, the later writes dropped, and NCBI BLAST+ 2.17.0's tools end with exit
// status 0 and no text (dustmasker, segmasker, windowmasker, blastdbcmd, convert2blastmask, ws
// 2026-12-04, line RG-T `T/rgt10/f2f3/result_dev.txt`). LOSAT's run goes on as NCBI's and ends
// with "BLAST failed to write output", exit status 6 (line RG's RGCUT-1, Owner 2026-12-04
// Q-RGCUT=A: a failed run never ends with exit status 0), to `-out /dev/full` to a standard
// output on `/dev/full` and to a standard output whose pipe the reader closed first (Owner
// 2026-12-04 16:38 Q-RGT-PIPE=A).
#[cfg(target_os = "linux")]
#[test]
fn a_failed_write_of_a_tool_s_output_ends_with_status_6() {
    let tests = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests");
    let path = |name: &str| tests.join(name).to_string_lossy().into_owned();
    let runs: [Vec<String>; 8] = [
        vec![
            "dustmasker".into(),
            "-in".into(),
            path("dustmasker/in/basic.fa"),
        ],
        vec![
            "dustmasker".into(),
            "-in".into(),
            path("dustmasker/in/basic.fa"),
            "-outfmt".into(),
            "fasta".into(),
        ],
        vec![
            "segmasker".into(),
            "-in".into(),
            path("segmasker/in/basic.fa"),
        ],
        vec![
            "windowmasker".into(),
            "-mk_counts".into(),
            "-in".into(),
            path("winmask/fasta/dm2L_3k.fa"),
        ],
        vec![
            "windowmasker".into(),
            "-ustat".into(),
            path("winmask/counts/dm2L_u9.binary"),
            "-in".into(),
            path("winmask/fasta/dm2L_3k.fa"),
        ],
        vec![
            "blastdbcmd".into(),
            "-db".into(),
            path("blastdbcmd/db/d4"),
            "-entry".into(),
            "all".into(),
        ],
        vec![
            "blastdbcmd".into(),
            "-db".into(),
            path("blastdbcmd/db/d4"),
            "-info".into(),
        ],
        vec![
            "convert2blastmask".into(),
            "-in".into(),
            path("convert2blastmask/in/lc.fa"),
            "-masking_algorithm".into(),
            "dust".into(),
            "-masking_options".into(),
            "o".into(),
            "-outfmt".into(),
            "interval".into(),
        ],
    ];
    for words in &runs {
        for device in [
            FailingDevice::OutFull,
            FailingDevice::StdoutFull,
            FailingDevice::StdoutClosed,
        ] {
            let mut command = clean_losat_command();
            command.args(words);
            on_failing_device(&mut command, device);
            let output = command.output().expect("run losat");
            assert_failed_write_ends_with_6(&output, &format!("{words:?}, {device:?}"));
        }
    }
}

// A file that blastdb_aliastool writes by its name (`-seqid_file_out`) and a tool's `-logfile`
// (its posts): NCBI BLAST+ 2.17.0 drops a failed write of each (exit status 0, line RG-T
// `T/rgt10/f2f3/result_dev2.txt`); LOSAT ends the run with "BLAST failed to write output", exit
// status 6 (RGCUT-1, Owner 2026-12-04 Q-RGCUT=A). (`-gi_file_out` on a full device ends with the
// error "/dev/full not written", exit status 2, before this rule.)
#[cfg(target_os = "linux")]
#[test]
fn a_failed_write_of_a_tool_s_file_or_log_ends_with_status_6() {
    let input =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/blastdb_aliastool/in");
    let path = |name: &str| input.join(name).to_string_lossy().into_owned();
    let gi_out = TempPath::keep_on_failure(temp_path("gi_file_out", "bgl"));
    let gi_out_name = gi_out.to_string_lossy().into_owned();
    let runs: [(&str, Vec<String>); 2] = [
        (
            "-seqid_file_out /dev/full",
            vec![
                "-seqid_file_in".into(),
                path("ids.txt"),
                "-seqid_file_out".into(),
                "/dev/full".into(),
            ],
        ),
        (
            "-logfile /dev/full",
            vec![
                "-gi_file_in".into(),
                path("gi_ok.txt"),
                "-gi_file_out".into(),
                gi_out_name,
                "-logfile".into(),
                "/dev/full".into(),
            ],
        ),
    ];
    for (case, words) in &runs {
        let output = clean_losat_command()
            .arg("blastdb_aliastool")
            .args(words)
            .output()
            .expect("run blastdb_aliastool");
        assert_failed_write_ends_with_6(&output, case);
    }
    // The standard output as the list's or the info's place (`-seqid_file_info`, and
    // `-seqid_file_out /dev/stdout`): a write that fails on `/dev/full` and a pipe the reader closed
    // first end the run the same way (Q-RGT-PIPE=A, 2026-12-04 16:38); to a writable standard
    // output each ends 0.
    let on_stdout: [(&str, Vec<String>, Vec<FailingDevice>); 2] = [
        (
            "-seqid_file_info",
            vec!["-seqid_file_info".into(), path("ids.bsl")],
            vec![FailingDevice::StdoutFull, FailingDevice::StdoutClosed],
        ),
        (
            "-seqid_file_out /dev/stdout",
            vec![
                "-seqid_file_in".into(),
                path("ids.txt"),
                "-seqid_file_out".into(),
                "/dev/stdout".into(),
            ],
            vec![FailingDevice::StdoutClosed],
        ),
    ];
    for (case, words, devices) in &on_stdout {
        let control = clean_losat_command()
            .arg("blastdb_aliastool")
            .args(words)
            .output()
            .expect("run blastdb_aliastool");
        assert_eq!(
            control.status.code(),
            Some(0),
            "{case} control: {}",
            String::from_utf8_lossy(&control.stderr)
        );
        for device in devices {
            let mut command = clean_losat_command();
            command.arg("blastdb_aliastool").args(words);
            on_failing_device(&mut command, *device);
            let output = command.output().expect("run blastdb_aliastool");
            assert_failed_write_ends_with_6(&output, &format!("{case}, {device:?}"));
        }
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:972-977 (cited at `ncbi_version::print`:
// NCBI writes the version to `cout` and never checks the write)
// The texts that a program prints in place of its run (`-version`, `-version-full`, `-help`,
// `-help-full`, `-h`, `-xmlhelp`), the top level's help and version and the names that
// `--install-shims` made, on a standard output that fails: a full device (`/dev/full`), or a pipe
// whose reader closed it before the start. NCBI BLAST+ 2.17.0's programs end with exit status 0
// and no text on the full device, and by SIGPIPE or with exit status 0 at the closed pipe (line
// RG-T item W2f probe, 2026-12-05). LOSAT ends each with "BLAST failed to write output", exit
// status 6, as a search ends at a failed write of its report (line RG's RGCUT-1, Owner 2026-12-04
// Q-RGCUT=A: a failed run never ends with exit status 0; Owner 2026-12-04 Q-RGT-PIPE=A: a closed
// pipe too). `cleanup-blastdb-volumes.py` ends as NCBI's Python script ends (exit status 120).
#[cfg(target_os = "linux")]
#[test]
fn a_version_or_help_that_cannot_be_written_ends_with_status_6() {
    const PROGRAMS: [&str; 21] = [
        "blastn",
        "blastp",
        "blastx",
        "tblastn",
        "tblastx",
        "psiblast",
        "deltablast",
        "rpsblast",
        "rpstblastn",
        "makeblastdb",
        "blastdbcmd",
        "dustmasker",
        "segmasker",
        "windowmasker",
        "convert2blastmask",
        "makembindex",
        "makeprofiledb",
        "rpsbproc",
        "blastdb_aliastool",
        "blastdbcheck",
        "blast_formatter",
    ];
    const WORDS: [&str; 6] = [
        "-version",
        "-version-full",
        "-help",
        "-help-full",
        "-h",
        "-xmlhelp",
    ];
    let shims = temp_support::unique_dir("shims");
    let mut runs: Vec<Vec<String>> = PROGRAMS
        .iter()
        .flat_map(|program| WORDS.map(|word| vec![program.to_string(), word.to_string()]))
        .collect();
    for word in ["--help", "-help", "-h", "--version"] {
        runs.push(vec![word.to_string()]);
    }
    runs.push(vec![
        "--install-shims".to_string(),
        shims.to_string_lossy().into_owned(),
    ]);
    for words in &runs {
        for device in [FailingDevice::StdoutFull, FailingDevice::StdoutClosed] {
            let mut command = clean_losat_command();
            command.args(words);
            on_failing_device(&mut command, device);
            let output = command.output().expect("run losat");
            assert_failed_write_ends_with_6(&output, &format!("{words:?}, {device:?}"));
        }
    }
    // The shims are made before their names are written.
    assert!(shims.join("blastn").exists());
}

// blastdbcheck's report, on the standard output or in the file of `-logfile`: a failed write of it
// (`/dev/full`) and a standard output whose pipe the reader closed first end the run with "BLAST
// failed to write output", exit status 6 (RGCUT-1, Owner 2026-12-04 Q-RGCUT=A, and Q-RGT-PIPE=A,
// 2026-12-04 16:38); before, both ended with exit status 0. The same run to a file is the control.
#[cfg(target_os = "linux")]
#[test]
fn a_failed_write_of_blastdbcheck_s_report_ends_with_status_6() {
    let fixtures = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures");
    let work = TempPath::keep_on_failure(temp_path("blastdbcheck_report", "d"));
    fs::create_dir_all(work.path()).expect("make the work directory");
    for name in ["taxdb.bti", "taxdb.btd"] {
        fs::copy(
            fixtures.join("blastdbcheck/files/tax/good").join(name),
            work.path().join(name),
        )
        .expect("copy the taxonomy database");
    }
    let database = fixtures.join("blastdb_aliastool/in/p5");
    let run = |words: &[&str], device: Option<FailingDevice>| {
        let mut command = clean_losat_command();
        command.current_dir(work.path());
        empty_home(&mut command, work.path());
        command
            .env("NCBI_CONFIG_PATH", work.path())
            .env_remove("BLASTDB")
            .args(["blastdbcheck", "-db"])
            .arg(&database)
            .args(words);
        if let Some(device) = device {
            on_failing_device(&mut command, device);
        }
        command.output().expect("run blastdbcheck")
    };
    let control_log = work.path().join("control.log");
    let control = run(&["-logfile", &control_log.to_string_lossy()], None);
    assert_eq!(control.status.code(), Some(0), "{control:?}");
    assert!(control.stderr.is_empty(), "{control:?}");
    assert!(
        fs::metadata(&control_log).is_ok_and(|log| log.len() > 0),
        "the control's log"
    );
    let control = run(&[], None);
    assert_eq!(control.status.code(), Some(0), "{control:?}");
    assert!(!control.stdout.is_empty(), "{control:?}");
    for (case, device) in [
        ("standard output /dev/full", FailingDevice::StdoutFull),
        ("closed standard output", FailingDevice::StdoutClosed),
    ] {
        assert_failed_write_ends_with_6(&run(&[], Some(device)), case);
    }
    let logfile = run(&["-logfile", "/dev/full"], None);
    assert_failed_write_ends_with_6(&logfile, "-logfile /dev/full");
}

// blast_formatter's `-logfile` (its posts, here the warning of `-max_target_seqs 1`): a failed write
// of it and a `-logfile` whose pipe the reader closed first end the run with "BLAST failed to
// write output", exit status 6 (RGCUT-1, Owner 2026-12-04 Q-RGCUT=A; later than exception 5's
// Q-T8b-N2=A of 2026-11-28); before, both ended with exit status 0. A log in a file is the
// control, and a run that posts nothing to a failing log ends with 0 as before.
#[cfg(target_os = "linux")]
#[test]
fn a_failed_write_of_blast_formatter_s_logfile_ends_with_status_6() {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/blast_formatter/in");
    let report = TempPath::new(temp_path("bf_logfile_report", "asn"));
    let log = TempPath::new(temp_path("bf_logfile_control", "log"));
    let run = |words: &[&str], logfile: &str, closed_stdout: bool| {
        let mut command = clean_losat_command();
        command
            .args(["blast_formatter", "-outfmt", "11", "-archive"])
            .arg(dir.join("bn.asn"))
            .arg("-out")
            .arg(report.path())
            .args(words)
            .args(["-logfile", logfile])
            .current_dir(env!("CARGO_TARGET_TMPDIR"));
        if closed_stdout {
            command.stdout(crate::closed_pipe::closed_pipe());
        }
        command.output().expect("run blast_formatter")
    };
    let warning = ["-max_target_seqs", "1"];
    let control = run(&warning, &log.to_string_lossy(), false);
    assert_eq!(control.status.code(), Some(0), "{control:?}");
    assert!(
        fs::read_to_string(&*log).is_ok_and(|text| text.contains("recommended")),
        "the control's log holds the warning"
    );
    let full = run(&warning, "/dev/full", false);
    assert_failed_write_ends_with_6(&full, "-logfile /dev/full");
    let closed = run(&warning, "/dev/stdout", true);
    assert_failed_write_ends_with_6(&closed, "-logfile on a closed standard output");
    let quiet = run(&[], "/dev/full", false);
    assert_eq!(quiet.status.code(), Some(0), "no post: {quiet:?}");
    assert!(quiet.stderr.is_empty(), "no post: {quiet:?}");
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6683-6697
// A search's own `-logfile` (its posts: the configuration load's post of a malformed `.ncbirc` in
// every search program, and the warning of `-max_target_seqs 1` where the run's messages go to
// the file: tblastx, rpsblast and rpstblastn): a failed write of it and a `-logfile` whose pipe
// the reader closed first end the run with "BLAST failed to write output", exit status 6, on the
// terminal's standard error (RGCUT-1, Owner 2026-12-04 Q-RGCUT=A; a closed pipe, Q-RGT-PIPE=A;
// line RG-T item W2i), where NCBI BLAST+ 2.17.0 ends with exit status 0 (a closed pipe: SIGPIPE);
// before, LOSAT's ended with 0. A log in a file is the control, a run that posts nothing to a
// failing log ends with 0 as before, and a dry run (blastp's, makeblastdb's) ends as a run.
#[cfg(target_os = "linux")]
#[test]
fn a_failed_write_of_a_search_s_logfile_ends_with_status_6() {
    let tests = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests");
    let (fasta, delta) = (tests.join("fasta/outfmt11"), tests.join("db_search/delta"));
    let word = |word: &str| match (word.strip_prefix("F/"), word.strip_prefix("D/")) {
        (Some(name), _) => fasta.join(name),
        (_, Some(name)) => delta.join(name),
        _ => PathBuf::from(word),
    };
    let config = TempPath::new(temp_path("search_logfile_rc", "d"));
    fs::create_dir_all(config.join("malformed")).expect("make the configuration dirs");
    fs::create_dir_all(config.join("plain")).expect("make the configuration dirs");
    fs::write(
        config
            .join("malformed")
            .join(temp_support::SYSTEM_WIDE_REGISTRY),
        "[BLAST]\ngarbage\n",
    )
    .expect("write the registry file");
    let out = TempPath::new(temp_path("search_logfile_out", "tsv"));
    let log = TempPath::new(temp_path("search_logfile_control", "log"));
    // `words`: the program, its inputs and options, then `-out` and `out`; `rc`: the malformed
    // `.ncbirc`, else none.
    let run = |words: &str, out: &std::path::Path, rc: bool, logfile: &str, closed: bool| {
        let home = config.join(if rc { "malformed" } else { "plain" });
        let mut command = clean_losat_command();
        command
            .args(words.split(' ').map(word))
            .arg("-out")
            .arg(out)
            .args(["-logfile", logfile]);
        empty_home(&mut command, &home);
        command
            .env("NCBI_CONFIG_PATH", &home)
            .env_remove("BLASTDB")
            .current_dir(env!("CARGO_TARGET_TMPDIR"));
        if closed {
            let (reader, writer) = std::io::pipe().expect("make a pipe");
            drop(reader);
            command.stdout(writer);
        }
        command.output().expect("run LOSAT")
    };
    let searches = [
        (
            "blastn -query F/arch_tbx_q.fna -subject F/arch_tbx_s.fna",
            false,
        ),
        (
            "blastp -query F/arch_bp_q.faa -subject F/arch_bp_s.faa",
            false,
        ),
        (
            "blastx -query F/arch_bx_q.fna -subject F/arch_bx_s.faa",
            false,
        ),
        (
            "tblastn -query F/arch_tbn_q.faa -subject F/arch_tbn_s.fna",
            false,
        ),
        (
            "tblastx -query F/arch_tbx_q.fna -subject F/arch_tbx_s.fna",
            true,
        ),
        (
            "psiblast -query F/arch_bp_q.faa -subject F/arch_bp_s.faa",
            false,
        ),
        (
            "deltablast -query D/q_serpin.faa -db D/dbs -rpsdb D/deltatest",
            false,
        ),
        ("rpsblast -query D/q_serpin.faa -db D/deltatest", true),
        ("rpstblastn -query F/arch_tbx_q.fna -db D/deltatest", true),
    ];
    for (inputs, warning_to_log) in searches {
        let words = format!("{inputs} -outfmt 6");
        // Each program's control starts with an empty log (the run appends to it), so that the
        // log holds this program's post.
        fs::write(&*log, "").expect("empty the control's log");
        let control = run(&words, &out, true, &log.to_string_lossy(), false);
        assert_eq!(control.status.code(), Some(0), "{inputs}: {control:?}");
        assert!(control.stderr.is_empty(), "{inputs}: {control:?}");
        assert!(
            fs::metadata(&*log).is_ok_and(|log| log.len() > 0),
            "{inputs}: the control's log holds the load's post"
        );
        let full = run(&words, &out, true, "/dev/full", false);
        assert_failed_write_ends_with_6(&full, &format!("{inputs} .ncbirc -logfile /dev/full"));
        let closed = run(&words, &out, true, "/dev/stdout", true);
        assert_failed_write_ends_with_6(&closed, &format!("{inputs} .ncbirc closed -logfile"));
        let quiet = run(&words, &out, false, "/dev/full", false);
        assert_eq!(quiet.status.code(), Some(0), "{inputs} no post: {quiet:?}");
        assert!(quiet.stderr.is_empty(), "{inputs} no post: {quiet:?}");
        if warning_to_log {
            let warned = format!("{words} -max_target_seqs 1");
            let full = run(&warned, &out, false, "/dev/full", false);
            assert_failed_write_ends_with_6(&full, &format!("{inputs} warning -logfile /dev/full"));
            let closed = run(&warned, &out, false, "/dev/stdout", true);
            assert_failed_write_ends_with_6(&closed, &format!("{inputs} warning closed -logfile"));
        }
    }
    let db = TempPath::new(temp_path("search_logfile_db", "db"));
    for (dry_run, out) in [
        (
            "blastp -query F/arch_bp_q.faa -subject F/arch_bp_s.faa -dryrun",
            &out,
        ),
        ("makeblastdb -in F/arch_bp_s.faa -dbtype prot -dryrun", &db),
    ] {
        let full = run(dry_run, out, true, "/dev/full", false);
        assert_failed_write_ends_with_6(&full, &format!("{dry_run} -logfile /dev/full"));
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:242-247
// A search that ends without a post (`NativeError::silent_end`, the status 0 of `CATCH_ALL`:
// psiblast's `-in_pssm` file that ends after its header) after a post to its `-logfile` (the
// configuration load's post of a malformed `.ncbirc`): a failed write of the log ends it as it
// ends a run that ends well (`cli::log_end`): "BLAST failed to write output", exit status 6
// (RGCUT-1, Owner 2026-12-04 Q-RGCUT=A; line RG-T item W2i), as the library ends it (`api::run`);
// before, LOSAT's command line ended with 0. A log in a file is the control (exit status 0, the
// post in the file), and the run that posts nothing to a failing log ends with 0 as before.
#[cfg(target_os = "linux")]
#[test]
fn a_failed_write_of_a_search_s_logfile_ends_a_silent_end_with_status_6() {
    let tests = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests");
    let whole = fs::read(tests.join("fixtures/pssm/ps9_ber_base.asnb")).expect("read the PSSM");
    let cut = TempPath::new(temp_path("search_logfile_cut", "asnb"));
    fs::write(&*cut, &whole[..whole.len() - 1]).expect("write the PSSM without its last byte");
    let config = TempPath::new(temp_path("search_logfile_silent", "d"));
    fs::create_dir_all(config.join("malformed")).expect("make the configuration dirs");
    fs::create_dir_all(config.join("plain")).expect("make the configuration dirs");
    fs::write(
        config
            .join("malformed")
            .join(temp_support::SYSTEM_WIDE_REGISTRY),
        "[BLAST]\ngarbage\n",
    )
    .expect("write the registry file");
    let out = TempPath::new(temp_path("search_logfile_silent_out", "tsv"));
    let log = TempPath::new(temp_path("search_logfile_silent_control", "log"));
    let run = |rc: bool, logfile: &std::path::Path| {
        let home = config.join(if rc { "malformed" } else { "plain" });
        let mut command = clean_losat_command();
        empty_home(&mut command, &home);
        command
            .arg("psiblast")
            .arg("-in_pssm")
            .arg(&*cut)
            .arg("-subject")
            .arg(tests.join("fasta/outfmt11/arch_bp_s.faa"))
            .args(["-outfmt", "6", "-out"])
            .arg(&*out)
            .arg("-logfile")
            .arg(logfile)
            .env("NCBI_CONFIG_PATH", &home)
            .env_remove("BLASTDB")
            .current_dir(env!("CARGO_TARGET_TMPDIR"))
            .output()
            .expect("run LOSAT")
    };
    let control = run(true, &log);
    assert_eq!(control.status.code(), Some(0), "{control:?}");
    assert!(control.stderr.is_empty(), "{control:?}");
    let posted = fs::read_to_string(&*log).expect("read the control's log");
    assert!(posted.contains("garbage"), "the load's post: {posted:?}");
    let full = run(true, std::path::Path::new("/dev/full"));
    assert_failed_write_ends_with_6(&full, "psiblast cut -in_pssm .ncbirc -logfile /dev/full");
    let quiet = run(false, std::path::Path::new("/dev/full"));
    assert_eq!(quiet.status.code(), Some(0), "no post: {quiet:?}");
    assert!(quiet.stderr.is_empty(), "no post: {quiet:?}");
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6695-6696
// A search whose standard output is on `/dev/full`, after a warning (`-max_target_seqs 1`):
// with standard error on `/dev/full` too, `cerr` is bad before the report fails, and a bad
// `cerr`'s post flushes no tie, so the failure ends as on a file (NCBI BLAST+ 2.17.0 blastn,
// line RG item T8b, `T/t8b/tools/search_cerr.py`: exit status 0 for outfmt 8, 9, 11 and 12, 6
// for outfmt 15 and 16; LOSAT ends with exit status 6 in each, Owner decision RGCUT-1,
// 2026-12-04, Q-RGCUT=A: a run that failed always ends non-zero); with a standard error that
// takes the warning the post's tie throws (`std::terminate`, SIGABRT) in each of them.
#[cfg(target_os = "linux")]
#[test]
fn a_failed_standard_output_after_a_failed_standard_error_ends_non_zero() {
    use std::os::unix::process::ExitStatusExt;
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/blast_formatter/in");
    let full = || {
        fs::OpenOptions::new()
            .write(true)
            .open("/dev/full")
            .expect("open /dev/full")
    };
    for outfmt in ["8", "9", "11", "12", "15", "16"] {
        for bad_stderr in [true, false] {
            let mut command = clean_losat_command();
            command.args([
                "blastn",
                "-outfmt",
                outfmt,
                "-max_target_seqs",
                "1",
                "-query",
            ]);
            command
                .arg(dir.join("q.fa"))
                .arg("-subject")
                .arg(dir.join("s.fa"));
            command
                .current_dir(env!("CARGO_TARGET_TMPDIR"))
                .stdout(full());
            if bad_stderr {
                command.stderr(full());
            }
            let output = command.output().expect("run blastn");
            let got = (output.status.code(), output.status.signal());
            let want = if bad_stderr {
                (Some(6), None)
            } else {
                (None, Some(6))
            };
            assert_eq!(
                got, want,
                "outfmt {outfmt}, standard error failed {bad_stderr}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1931
// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:317-324
// The alignments of outfmt 0 and 3 on a standard output that fails at the flush at their end (a
// file at its size limit, 600 bytes, SIGXFSZ ignored), after a warning (`-max_target_seqs 1`):
// `out2`'s destructor posts 802.4. With standard error on `/dev/full`, `cerr` failed at the warning
// and its post flushes no tie: the post is dropped and the next insertion ends the run at
// `CATCH_ALL`, exit status 6; with a standard error that takes the warning, the post's tie throws
// (`std::terminate`, SIGABRT). NCBI BLAST+ 2.17.0 blastn on these inputs, limits 101 to 1,201 bytes
// (outfmt 0) and 101 to 901 (outfmt 3), line RG item T8b fix round 1 (review S1,
// `T/t8b/tools/s1_sweep.py`).
#[cfg(target_os = "linux")]
#[test]
fn the_alignments_last_flush_after_a_failed_standard_error_ends_as_ncbi() {
    use std::os::unix::process::ExitStatusExt;
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/blast_formatter/in");
    let full = || {
        fs::OpenOptions::new()
            .write(true)
            .open("/dev/full")
            .expect("open /dev/full")
    };
    for outfmt in ["0", "3"] {
        for bad_stderr in [true, false] {
            let out = temp_path(&format!("alignments_flush_{outfmt}"), "out");
            let err = temp_path(&format!("alignments_flush_{outfmt}"), "err");
            let plain = clean_losat_command();
            let mut command = Command::new("sh");
            command
                .arg("-c")
                .arg(r#"trap '' XFSZ; exec prlimit --fsize=600 -- "$@""#)
                .arg("sh")
                .arg(plain.get_program())
                .args([
                    "blastn",
                    "-outfmt",
                    outfmt,
                    "-max_target_seqs",
                    "1",
                    "-query",
                ])
                .arg(dir.join("q.fa"))
                .arg("-subject")
                .arg(dir.join("s.fa"))
                .stdin(std::process::Stdio::null())
                .stdout(fs::File::create(&out).expect("create the standard output file"));
            for (variable, value) in plain.get_envs() {
                match value {
                    Some(value) => command.env(variable, value),
                    None => command.env_remove(variable),
                };
            }
            if bad_stderr {
                command.stderr(full());
            } else {
                command.stderr(fs::File::create(&err).expect("create the standard error file"));
            }
            let status = command.status().expect("run blastn");
            let written = fs::metadata(&out).map(|meta| meta.len());
            let _ = fs::remove_file(&out);
            let _ = fs::remove_file(&err);
            let got = (status.code(), status.signal());
            let want = if bad_stderr {
                (Some(6), None)
            } else {
                (None, Some(6))
            };
            assert_eq!(
                got, want,
                "outfmt {outfmt}, standard error failed {bad_stderr}"
            );
            assert_eq!(written.ok(), Some(600), "outfmt {outfmt}");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3265-3274
#[test]
fn normal_tblastx_run_keeps_stderr_clean_without_debug_env() {
    let query = temp_path("tblastx_query", "fa");
    let subject = temp_path("tblastx_subject", "fa");
    let out = temp_path("tblastx_out", "txt");
    fs::write(&query, ">q\nATGATGATGATGATGATGATGATGATGATG\n").expect("write query FASTA");
    fs::write(&subject, ">s\nATGATGATGATGATGATGATGATGATGATG\n").expect("write subject FASTA");

    let output = clean_losat_command()
        .args(["tblastx", "-query"])
        .arg(&query)
        .arg("-subject")
        .arg(&subject)
        .args(["-seg", "no", "-outfmt", "6", "-num_threads", "1", "-out"])
        .arg(&out)
        .output()
        .expect("run tblastx");

    let output_text = fs::read_to_string(&out).unwrap_or_default();
    let _ = fs::remove_file(&query);
    let _ = fs::remove_file(&subject);
    let _ = fs::remove_file(&out);

    assert!(
        output.status.success(),
        "tblastx smoke failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(
        output.stderr.is_empty(),
        "normal tblastx run should keep stderr clean: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(
        !output_text.is_empty(),
        "tblastx smoke input should produce at least one hit"
    );
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:972-977
// NCBI reads `-version` before any other argument: anywhere before `--`, in the value place
// of another option, and next to arguments that are invalid.
#[test]
fn ncbi_version_is_two_lines_for_every_program() {
    let package = format!(
        " Package: LOSAT {}, output compatible with blast 2.17.0\n",
        env!("CARGO_PKG_VERSION")
    );
    for (name, printed) in [
        ("blastn", "blastn"),
        ("blastp", "blastp"),
        ("blastx", "blastx"),
        ("tblastn", "tblastn"),
        ("tblastx", "tblastx"),
        ("psiblast", "psiblast"),
        ("makeblastdb", "makeblastdb"),
    ] {
        let expected = format!(
            "{printed}: 2.17.0+ compatible (LOSAT {})\n{package}",
            env!("CARGO_PKG_VERSION")
        );
        for words in [
            vec![name, "-version"],
            vec![name, "-out", "-version"],
            vec![name, "-no_such_option", "-version"],
            vec![name, "-evalue", "x", "-version", "-bogus"],
        ] {
            let output = run_losat(&words);
            assert!(output.status.success(), "{words:?}: {:?}", output.status);
            assert_eq!(
                String::from_utf8_lossy(&output.stdout),
                expected,
                "{words:?}"
            );
            assert!(output.stderr.is_empty(), "{words:?}");
        }
        // After `--` the word is a positional argument, which no program has.
        let output = run_losat(&[name, "--", "-version"]);
        assert!(!output.status.success(), "{name} -- -version");
    }
    // The top level's `--version` (`cli::top_level`).
    let output = run_losat(&["--version"]);
    assert_eq!(
        String::from_utf8_lossy(&output.stdout).trim(),
        format!("losat {}", env!("CARGO_PKG_VERSION"))
    );
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:76-77
#[test]
fn short_help_h_succeeds_for_every_program() {
    for name in [
        "blastn",
        "blastp",
        "blastx",
        "tblastn",
        "tblastx",
        "psiblast",
        "makeblastdb",
    ] {
        let words = vec![name, "-h"];
        let output = run_losat(&words);
        assert!(output.status.success(), "{words:?}: {:?}", output.status);
        assert!(output.stderr.is_empty(), "{words:?}");
        let text = String::from_utf8_lossy(&output.stdout);
        assert!(text.starts_with("USAGE\n"), "{words:?}: {text}");
        assert!(text.contains("\nDESCRIPTION\n"), "{words:?}: {text}");
        assert!(!text.contains("error:"), "{words:?}: {text}");
    }
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:217-219
// `losat makeblastdb` writes the database; its old name `makedb` is an unknown command.
#[test]
fn makeblastdb_writes_a_database_and_makedb_is_unknown() {
    let input = temp_path("mkdb_in", "faa");
    fs::write(
        &input,
        ">a first\nMKTAYIAKQRQISFVKSHFSRQ\n>b second\nLEERLGLIEVQAPILSRVGDGTQDN\n",
    )
    .unwrap();
    let base = temp_path("makeblastdb", "db");
    let _database = DatabaseFiles(base.clone());
    let (input_text, base_text) = (input.to_str().unwrap(), base.to_str().unwrap());
    let output = run_losat(&[
        "makeblastdb",
        "-in",
        input_text,
        "-dbtype",
        "prot",
        "-out",
        base_text,
    ]);
    assert!(output.status.success(), "{:?}", output);
    for extension in ["phr", "psq", "pin"] {
        let path = format!("{base_text}.{extension}");
        assert!(!fs::read(&path).unwrap().is_empty(), ".{extension}");
        fs::remove_file(path).unwrap();
    }
    // `makedb` is not a command, with or without a valid command line.
    for words in [
        vec![
            "makedb", "-in", input_text, "-dbtype", "prot", "-out", base_text,
        ],
        vec!["makedb", "-help"],
        vec!["makedb", "-version"],
    ] {
        let output = run_losat(&words);
        assert!(!output.status.success(), "{words:?}");
        assert!(output.stdout.is_empty(), "{words:?}");
        assert!(
            !std::path::Path::new(&format!("{base_text}.psq")).exists(),
            "{words:?}"
        );
    }
    fs::remove_file(&input).unwrap();
    // `-help` works, and the top level lists makeblastdb and not makedb.
    let output = run_losat(&["makeblastdb", "-help"]);
    assert!(output.status.success());
    assert!(
        String::from_utf8_lossy(&output.stdout).contains("\n -dbtype <String, `nucl', `prot'>\n")
    );
    let top = String::from_utf8_lossy(&run_losat(&["-help"]).stdout).into_owned();
    assert!(
        top.contains("makeblastdb") && !top.contains("makedb"),
        "{top}"
    );
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1203-1209
// `-parse_seqids`, `-hash_index` and `-taxid_map` on the command line: the id files of version 5
// (`.pos`, `.pog`, the hash index) and of version 4 (`.psi`/`.psd`), the argument rules (exit
// status 2 from LOSAT's parser), a version 5 input makeblastdb aborts on (exit status 1), and
// `[BLAST] MAX_SEQID_LENGTH` refused with `-parse_seqids` (makedb-v5 DECISIONS 12). The bytes are
// checked against makeblastdb in `writedb::tests::parse_seqids_databases_are_makeblastdb_s`.
#[test]
fn makeblastdb_parse_seqids_hash_index_and_taxid_map() {
    let input = temp_path("mkdb_parse_in", "faa");
    fs::write(
        &input,
        ">ref|NP_000001.1| first\nMKTAYIAKQRQISFVKSHFSRQ\n>lcl|second b\nLEERLGLIEVQAPILSRVGDGTQDN\n",
    )
    .unwrap();
    let map = temp_path("mkdb_parse_map", "txt");
    fs::write(&map, "NP_000001.1 9606\nsecond 10090\n").unwrap();
    let base = temp_path("mkdb_parse", "db");
    let _database = DatabaseFiles(base.clone());
    let (input_text, map_text, base_text) = (
        input.to_str().unwrap(),
        map.to_str().unwrap(),
        base.to_str().unwrap(),
    );
    let remove = |extensions: &[&str]| {
        for extension in extensions {
            let _ = fs::remove_file(format!("{base_text}.{extension}"));
        }
    };
    const V5: [&str; 12] = [
        "pdb", "phd", "phi", "phr", "pin", "pjs", "pog", "pos", "pot", "psq", "ptf", "pto",
    ];
    let output = run_losat(&[
        "makeblastdb",
        "-in",
        input_text,
        "-dbtype",
        "prot",
        "-out",
        base_text,
        "-parse_seqids",
        "-hash_index",
        "-taxid_map",
        map_text,
    ]);
    assert!(output.status.success(), "{output:?}");
    for extension in V5 {
        let path = format!("{base_text}.{extension}");
        assert!(!fs::read(&path).unwrap().is_empty(), ".{extension}");
    }
    let metadata = fs::read_to_string(format!("{base_text}.pjs")).unwrap();
    assert!(metadata.contains("\"number-of-taxids\": 2"), "{metadata}");
    remove(&V5);
    let output = run_losat(&[
        "makeblastdb",
        "-in",
        input_text,
        "-dbtype",
        "prot",
        "-out",
        base_text,
        "-parse_seqids",
        "-blastdb_version",
        "4",
    ]);
    assert!(output.status.success(), "{output:?}");
    for extension in ["psi", "psd", "pog"] {
        assert!(
            std::path::Path::new(&format!("{base_text}.{extension}")).exists(),
            ".{extension}"
        );
    }
    remove(&["phr", "pin", "pjs", "pog", "psd", "psi", "psq"]);
    // `-taxid_map` requires `-parse_seqids` and excludes `-taxid`: NCBI's argument reader, exit 1.
    for words in [
        vec!["-taxid_map", map_text],
        vec!["-parse_seqids", "-taxid_map", map_text, "-taxid", "1"],
    ] {
        let mut argv = vec![
            "makeblastdb",
            "-in",
            input_text,
            "-dbtype",
            "prot",
            "-out",
            base_text,
        ];
        argv.extend(words.iter().copied());
        let output = run_losat(&argv);
        assert_eq!(output.status.code(), Some(1), "{words:?}: {output:?}");
        assert!(!std::path::Path::new(&format!("{base_text}.psq")).exists());
    }
    // A GI-only sequence between sequences with other ids: makeblastdb 2.17.0 aborts on version 5.
    fs::write(
        &input,
        ">ref|NP_1.1| a\nMKTAYIAKQR\n>gi|42 b\nMKTAYIAKQR\n>ref|NP_2.1| c\nMKTAYIAKQR\n",
    )
    .unwrap();
    let output = run_losat(&[
        "makeblastdb",
        "-in",
        input_text,
        "-dbtype",
        "prot",
        "-out",
        base_text,
        "-parse_seqids",
    ]);
    assert_eq!(output.status.code(), Some(1), "{output:?}");
    assert!(String::from_utf8_lossy(&output.stderr).starts_with(
        "LOSAT database creation error: Input id list not in ascending oid order: the sequence gi|42 (OID 1)"
    ));
    assert!(!std::path::Path::new(&format!("{base_text}.psq")).exists());
    remove(&V5);
    // `[BLAST] MAX_SEQID_LENGTH` is refused with `-parse_seqids` only.
    let refused = clean_losat_command()
        .env("NCBI_CONFIG__BLAST__MAX_SEQID_LENGTH", "100")
        .args([
            "makeblastdb",
            "-in",
            input_text,
            "-dbtype",
            "prot",
            "-out",
            base_text,
            "-parse_seqids",
            "-blastdb_version",
            "4",
        ])
        .output()
        .unwrap();
    assert!(!refused.status.success(), "{refused:?}");
    assert!(
        String::from_utf8_lossy(&refused.stderr).contains("[BLAST] MAX_SEQID_LENGTH (100)"),
        "{refused:?}"
    );
    assert!(!std::path::Path::new(&format!("{base_text}.psq")).exists());
    let accepted = clean_losat_command()
        .env("NCBI_CONFIG__BLAST__MAX_SEQID_LENGTH", "100")
        .args([
            "makeblastdb",
            "-in",
            input_text,
            "-dbtype",
            "prot",
            "-out",
            base_text,
        ])
        .output()
        .unwrap();
    assert!(accepted.status.success(), "{accepted:?}");
    remove(&V5);
    // A value makeblastdb ignores (StringToUInt cannot convert it, or 0) is accepted with
    // -parse_seqids (review B N4; makeblastdb 2.17.0: pr2/fix/n4probe).
    for ignored in ["abc", "0", ""] {
        let accepted = clean_losat_command()
            .env("NCBI_CONFIG__BLAST__MAX_SEQID_LENGTH", ignored)
            .args([
                "makeblastdb",
                "-in",
                input_text,
                "-dbtype",
                "prot",
                "-out",
                base_text,
                "-parse_seqids",
                "-blastdb_version",
                "4",
            ])
            .output()
            .unwrap();
        assert!(accepted.status.success(), "{ignored:?}: {accepted:?}");
        remove(&V5);
    }
    // `-taxid_map -` reads the map from the standard input (CArg_InputFile maps `-` to cin;
    // review B S1).
    fs::write(
        &input,
        ">ref|NP_000001.1| first\nMKTAYIAKQRQISFVKSHFSRQ\n>lcl|second b\nLEERLGLIEVQAPILSRVGDGTQDN\n",
    )
    .unwrap();
    let mut child = clean_losat_command()
        .args([
            "makeblastdb",
            "-in",
            input_text,
            "-dbtype",
            "prot",
            "-out",
            base_text,
            "-parse_seqids",
            "-taxid_map",
            "-",
        ])
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    {
        use std::io::Write as _;
        let mut stdin = child.stdin.take().unwrap();
        stdin
            .write_all(b"NP_000001.1 9606\nsecond 10090\n")
            .unwrap();
    }
    let output = child.wait_with_output().unwrap();
    assert!(output.status.success(), "{output:?}");
    let metadata = fs::read_to_string(format!("{base_text}.pjs")).unwrap();
    assert!(metadata.contains("\"number-of-taxids\": 2"), "{metadata}");
    remove(&V5);
    // `-taxid_map ""`: "File is not accessible" without a name part (s_ArgExptMsg; review B
    // N1), exit status 1. A directory is read as an empty map (a read error ends the reading;
    // review B S2).
    let output = run_losat(&[
        "makeblastdb",
        "-in",
        input_text,
        "-dbtype",
        "prot",
        "-out",
        base_text,
        "-parse_seqids",
        "-taxid_map",
        "",
    ]);
    assert_eq!(output.status.code(), Some(1), "{output:?}");
    assert_eq!(
        String::from_utf8_lossy(&output.stderr),
        "Command line argument error: Argument \"taxid_map\". File is not accessible\n"
    );
    remove(&V5);
    #[cfg(target_os = "linux")]
    {
        let directory = std::env::temp_dir();
        let output = run_losat(&[
            "makeblastdb",
            "-in",
            input_text,
            "-dbtype",
            "prot",
            "-out",
            base_text,
            "-parse_seqids",
            "-taxid_map",
            directory.to_str().unwrap(),
        ]);
        assert!(output.status.success(), "{output:?}");
        assert!(output.stderr.is_empty(), "{output:?}");
        let metadata = fs::read_to_string(format!("{base_text}.pjs")).unwrap();
        assert!(!metadata.contains("number-of-taxids"), "{metadata}");
        remove(&V5);
    }
    fs::remove_file(&input).unwrap();
    fs::remove_file(&map).unwrap();
}

const MT_PROTEIN: &str = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV";
const MT_NUCLEOTIDE: &str = "ATGAAAACCGCCTATATTGCCAAACAGCGTCAGATTAGCTTTGTGAAAAGCCATTTTAGCCGTCAGCTGGAAGAACGTCTGGGCCTGATTGAAGTGCAGGCCCCGATTCTGAGCCGTGTGGGCGATGGCACCCAGGATAACCTGAGCGGCGCCGAAAAAGCCGTGCAGGTGAAAGTGAAAGCCCTGCCGGATGCCCAGTTTGAAGTGGTG";

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3176-3181
// `-mt_mode` has no effect on LOSAT's output (CLI DECISIONS 5).
#[test]
fn mt_mode_does_not_change_the_output() {
    let protein = temp_path("mt_protein", "faa");
    let nucleotide = temp_path("mt_nucleotide", "fna");
    fs::write(&protein, format!(">p\n{MT_PROTEIN}\n")).unwrap();
    fs::write(&nucleotide, format!(">n\n{MT_NUCLEOTIDE}\n")).unwrap();
    let (protein, nucleotide) = (protein.to_str().unwrap(), nucleotide.to_str().unwrap());
    // The worker logs of the runs: removed at the end of the test, kept when it panics.
    let logs = std::cell::RefCell::new(Vec::new());
    for (program, query, subject) in [
        ("blastn", nucleotide, nucleotide),
        ("blastp", protein, protein),
        ("blastx", nucleotide, protein),
        ("tblastn", protein, nucleotide),
    ] {
        let base = [
            program, "-query", query, "-subject", subject, "-outfmt", "6",
        ];
        let run = |words: &[&str]| {
            let mut command = clean_losat_command();
            // A build with the diagnostics feature needs this log for two or more threads.
            if cfg!(feature = "diagnostics") {
                let log = TempPath::keep_on_failure(temp_path("mt_worker", "log"));
                command.env("LOSAT_BLASTX_WORKER_LOG", &log);
                logs.borrow_mut().push(log);
            }
            command.args(words).output().expect("run LOSAT")
        };
        let plain = run(&base);
        assert!(plain.status.success(), "{program}: {:?}", plain);
        assert!(!plain.stdout.is_empty(), "{program}");
        for mode in ["0", "1", "2"] {
            let mut words = base.to_vec();
            words.extend(["-mt_mode", mode, "-num_threads", "2"]);
            let output = run(&words);
            assert!(output.status.success(), "{program} {mode}: {:?}", output);
            assert_eq!(output.stdout, plain.stdout, "{program} -mt_mode {mode}");
        }
        // Out of range, and without `-num_threads`: argument errors.
        for extra in [
            &["-mt_mode", "3", "-num_threads", "2"][..],
            &["-mt_mode", "-1", "-num_threads", "2"],
            &["-mt_mode", "1"],
        ] {
            let mut words = base.to_vec();
            words.extend(extra);
            let output = run(&words);
            assert!(!output.status.success(), "{program} {extra:?}");
            assert!(output.stdout.is_empty(), "{program} {extra:?}");
        }
    }
    // NCBI's tblastx and psiblast have no -mt_mode.
    for program in ["tblastx", "psiblast"] {
        let output = run_losat(&[
            program,
            "-query",
            protein,
            "-subject",
            protein,
            "-mt_mode",
            "1",
            "-num_threads",
            "2",
        ]);
        assert!(!output.status.success(), "{program}");
    }
    fs::remove_file(protein).unwrap();
    fs::remove_file(nucleotide).unwrap();
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3381-3397
// NCBI BLAST+ 2.17.0 (the official Linux x64 build, 2026-11-11, line LIB P-S3): `-use_index
// true` changes nothing with `-subject` or another task; a megablast search of a database
// without an index writes this warning and the output of the search without `-use_index`;
// with an index (makembindex) NCBI searches with it, which LOSAT refuses.
#[test]
fn use_index_true_runs_as_ncbi_and_an_indexed_database_is_refused() {
    let dir = temp_path("use_index", "dir");
    fs::create_dir_all(&dir).unwrap();
    fs::write(dir.join("q.fna"), format!(">n\n{MT_NUCLEOTIDE}\n")).unwrap();
    let run = |words: &[&str]| {
        clean_losat_command()
            .current_dir(&dir)
            .args(words)
            .output()
            .expect("run LOSAT")
    };
    let made = run(&[
        "makeblastdb",
        "-dbtype",
        "nucl",
        "-in",
        "q.fna",
        "-out",
        "db/plain",
    ]);
    assert!(made.status.success(), "{made:?}");
    let subject = [
        "blastn", "-query", "q.fna", "-subject", "q.fna", "-outfmt", "6",
    ];
    let plain = run(&subject);
    assert!(plain.status.success() && !plain.stdout.is_empty());
    for value in [
        "false", "FALSE", "f", "no", "0", "true", "t", "1", "yes", "on",
    ] {
        let output = run(&[&subject[..], &["-use_index", value]].concat());
        assert!(output.status.success(), "-use_index {value}: {output:?}");
        assert_eq!(output.stdout, plain.stdout, "-use_index {value}");
        assert!(output.stderr.is_empty(), "-use_index {value}");
    }
    let refused = run(&[&subject[..], &["-use_index", "maybe"]].concat());
    assert_eq!(refused.status.code(), Some(1));
    // A task other than megablast ignores it.
    let blastn = [
        "blastn", "-query", "q.fna", "-db", "db/plain", "-outfmt", "6", "-task", "blastn",
    ];
    let plain_blastn = run(&blastn);
    let output = run(&[&blastn[..], &["-use_index", "true"]].concat());
    assert!(
        output.status.success() && output.stderr.is_empty(),
        "{output:?}"
    );
    assert_eq!(output.stdout, plain_blastn.stdout);
    // Megablast without an index: NCBI's warning, then the search without the index.
    let root = "/home/coremake/release_build/build/PrepareRelease_Linux64-Alma_JSID_01_170042_130.14.18.128_9008__PrepareRelease_Linux64-Alma_1751374548/c++/compilers/unix/../..";
    // NCBI's text in LOSAT's words (`losat::wording`, AGENTS.md rule 8).
    let warning = losat::wording::losat_text(&format!(
        "Warning: (1.1) [blastn] NCBI C++ Exception:\n    T0 \"{root}/src/algo/blast/api/blast_dbindex.cpp\", line 795: Error: (CDbIndex_Exception::bad index creation option) BLAST::ncbi::blast::CIndexedDb_New::CIndexedDb_New() - no database volume has an index\n\nNCBI C++ Exception:\n    T0 \"{root}/src/algo/blast/api/blast_dbindex.cpp\", line 1026: Error: (CDbIndex_Exception::bad index creation option) BLAST::ncbi::blast::CIndexedDb_Old::CIndexedDb_Old() - no index file specified or index 'db/plain*' not found.\n Database index will not be used.\n"
    ))
    .into_owned();
    let megablast = [
        "blastn", "-query", "q.fna", "-db", "db/plain", "-outfmt", "6",
    ];
    let plain_megablast = run(&megablast);
    assert!(plain_megablast.status.success() && !plain_megablast.stdout.is_empty());
    let output = run(&[&megablast[..], &["-use_index", "true"]].concat());
    assert!(output.status.success(), "{output:?}");
    assert_eq!(output.stdout, plain_megablast.stdout);
    assert_eq!(String::from_utf8_lossy(&output.stderr), warning);
    // The archive records the name and the warning (NCBI's `SetUseIndex` and diagnostics).
    let archive = run(&[
        "blastn",
        "-query",
        "q.fna",
        "-db",
        "db/plain",
        "-outfmt",
        "11",
        "-use_index",
        "true",
    ]);
    assert!(archive.status.success(), "{archive:?}");
    let text = String::from_utf8_lossy(&archive.stdout);
    assert!(
        text.contains("name \"ForceMbIndex\",\n          value boolean FALSE\n        },\n        {\n          name \"MbIndexName\",\n          value string \"db/plain\"\n        },\n        {\n          name \"HitlistSize\""),
        "{text}"
    );
    // One message (NCBI saves one diagnostic), its white space cleaned; the text encoding
    // breaks long lines.
    let message = format!(
        "message \"{}\"",
        warning
            .split_whitespace()
            .collect::<Vec<_>>()
            .join(" ")
            .replace('"', "\"\"")
    );
    assert!(text.replace('\n', "").contains(&message), "{text}");
    // A megablast search with a template looks for no index (setup_factory.cpp:440-446): the
    // one-line warning, also with an index on disk.
    fs::write(dir.join("db/plain.shd"), b"").unwrap();
    let template_args = [
        "-template_type",
        "coding",
        "-template_length",
        "16",
        "-word_size",
        "11",
    ];
    let output = run(&[&megablast[..], &["-use_index", "true"], &template_args].concat());
    assert!(output.status.success(), "{output:?}");
    assert_eq!(
        String::from_utf8_lossy(&output.stderr),
        "Warning: (1.1) [blastn] Database indexing is not available for discontiguous searches. Database index will not be used.\n"
    );
    let without = run(&[&megablast[..], &template_args].concat());
    assert_eq!(output.stdout, without.stdout);
    fs::remove_file(dir.join("db/plain.shd")).unwrap();
    // A super header that NCBI does not read (not 16 bytes) is no index: the same warning
    // (`GetIndexSuperHeader` throws, posted at the level Info).
    fs::write(dir.join("db/plain.shd"), b"").unwrap();
    let output = run(&[&megablast[..], &["-use_index", "true"]].concat());
    assert!(output.status.success(), "{output:?}");
    assert_eq!(output.stdout, plain_megablast.stdout);
    assert_eq!(String::from_utf8_lossy(&output.stderr), warning);
    fs::remove_file(dir.join("db/plain.shd")).unwrap();
    // An empty old-style index volume of the database's name: NCBI's loader finds it and
    // crashes reading its header, which LOSAT refuses.
    for file in ["db/plain.00.idx", "db/plain.42.idx"] {
        fs::write(dir.join(file), b"").unwrap();
        let output = run(&[&megablast[..], &["-use_index", "true"]].concat());
        let error = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(1), "{file}: {error}");
        assert!(output.stdout.is_empty(), "{file}");
        assert!(
            error.contains("-use_index true with an empty MegaBLAST index volume (")
                && error.contains(file)
                && error.contains("is not supported by LOSAT's BLASTN"),
            "{file}: {error}"
        );
        // NCBI does not look for it without `-use_index true`.
        let output = run(&megablast);
        assert_eq!(output.stdout, plain_megablast.stdout, "{file}");
        fs::remove_file(dir.join(file)).unwrap();
    }
    fs::remove_dir_all(&dir).unwrap();
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastx_args.cpp:87-88,106-107
// NCBI BLAST+ 2.17.0 (line LIB P-S3): BLASTX's error of `-seg` comes from the filtering handler,
// before the query options handler (`-query_loc`) and the formatting handler (its warning of an
// ignored `-num_descriptions`).
#[test]
fn blastx_seg_error_comes_from_the_filtering_handler() {
    let dir = temp_path("blastx_seg", "dir");
    fs::create_dir_all(&dir).unwrap();
    fs::write(dir.join("q.fna"), format!(">n\n{MT_NUCLEOTIDE}\n")).unwrap();
    fs::write(
        dir.join("s.faa"),
        ">p\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV\n",
    )
    .unwrap();
    let error = "LOSAT query/options error: Invalid number of arguments to filtering option\nPlease refer to the LOSAT user manual.\n";
    for extra in [&["-num_descriptions", "5"][..], &["-query_loc", "5-1"], &[]] {
        let output = clean_losat_command()
            .current_dir(&dir)
            .args([
                "blastx", "-query", "q.fna", "-subject", "s.faa", "-outfmt", "6", "-seg", "12 2.2",
            ])
            .args(extra)
            .output()
            .expect("run LOSAT");
        assert_eq!(output.status.code(), Some(1), "{extra:?} {output:?}");
        assert!(output.stdout.is_empty(), "{extra:?}");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(stderr.contains("Please refer to the LOSAT user manual."));
        assert!(!stderr.contains("Please refer to the BLAST+ user manual."));
        assert_eq!(stderr, error, "{extra:?}");
    }
    fs::remove_dir_all(&dir).unwrap();
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:460-469
// NCBI BLAST+ 2.17.0 (swebok-improve-20261105/sw8/nfix/probe/cli): a real argument takes
// glibc's hexadecimal numbers and NCBI's mantissa with a final `e` (`blastn -evalue`, BLAST XML's
// `Parameters_expect`); `-threshold`'s constraint reads its value without the final `e` (an
// error), `-seg` takes hexadecimal cuts, and a PSSM with vertical tabs in a comment is text
// ASN.1 (psiblast searches it as without them: the frozen `ps.subj.inpssm.tk.6`).
#[test]
fn real_arguments_and_pssm_spaces_read_as_ncbis() {
    let dir = temp_path("ncbi_reals", "dir");
    fs::create_dir_all(&dir).unwrap();
    fs::write(
        dir.join("q.fa"),
        ">q1\nACGTACGTTAGCTAGCTAGGATCGATCGATGCTAGCTAGCTAGCATCGATCGATCGTAGCTAGCTAGCTAGC\n",
    )
    .unwrap();
    fs::write(
        dir.join("s.fa"),
        ">s1\nTTTTACGTACGTTAGCTAGCTAGGATCGATCGATGCTAGCTAGCTAGCATCGATCGATCGTAGCTAGCTAGCTAGCAAAA\n",
    )
    .unwrap();
    fs::write(
        dir.join("pq.faa"),
        ">p1 test protein\nMKVLAAGIVALLLAAQQQQQQQQQQQQQQQQPPPPPPPPGSGSGSGSGSGSAEDKLMNVWYRTSHCFIPKLEDGHKLMNRSTVWY\n",
    )
    .unwrap();
    fs::write(
        dir.join("ps.faa"),
        ">s1 subject protein\nMKVLAAGIVALLLAAQQQQQQQQQAQQQQQPPPPPPPPGSGSGSGSGAGSAEDKLMNVWYRTSHCFIPKLEDGHKLMNRSTVWYAAAA\n",
    )
    .unwrap();
    let run = |args: &[&str]| {
        clean_losat_command()
            .current_dir(&dir)
            .args(args)
            .output()
            .expect("run LOSAT")
    };
    let blastn = [
        "blastn", "-query", "q.fa", "-subject", "s.fa", "-outfmt", "5",
    ];
    for (value, expect) in [
        ("0x10", "16"),
        ("0x1p-3", "0.125"),
        ("1e", "1"),
        ("12345678901234567890e", "1.23456789012346e+19"),
        ("0.0000000000000001e", "1e-16"),
        ("-nan(1)", "NaN"),
    ] {
        let output = run(&[&blastn[..], &["-evalue", value]].concat());
        assert_eq!(output.status.code(), Some(0), "{value}: {output:?}");
        let xml = String::from_utf8(output.stdout).unwrap();
        assert!(
            xml.contains(&format!("<Parameters_expect>{expect}</Parameters_expect>")),
            "{value}: {xml}"
        );
    }
    for value in ["1x", "1e+", "2,5", "inf", "nan(5)"] {
        let output = run(&[&blastn[..], &["-evalue", value]].concat());
        assert_eq!(output.status.code(), Some(1), "{value}: {output:?}");
        assert!(
            String::from_utf8_lossy(&output.stderr).contains("Argument cannot be converted"),
            "{value}: {output:?}"
        );
    }
    let blastp = [
        "blastp", "-query", "pq.faa", "-subject", "ps.faa", "-outfmt", "6",
    ];
    let threshold_16 = run(&[&blastp[..], &["-threshold", "16"]].concat());
    assert_eq!(threshold_16.status.code(), Some(0), "{threshold_16:?}");
    let threshold_hex = run(&[&blastp[..], &["-threshold", "0x10"]].concat());
    assert_eq!(threshold_hex.stdout, threshold_16.stdout);
    for value in ["1e", "12345678901234567890e"] {
        let output = run(&[&blastp[..], &["-threshold", value]].concat());
        assert_eq!(output.status.code(), Some(1), "{value}: {output:?}");
        assert!(
            String::from_utf8_lossy(&output.stderr).contains("Illegal value"),
            "{value}: {output:?}"
        );
    }
    let seg_decimal = run(&[&blastp[..], &["-seg", "12 2.25 2.5"]].concat());
    let seg_hex = run(&[&blastp[..], &["-seg", "12 0x1.2p1 0x1.4p1"]].concat());
    assert_eq!(seg_decimal.status.code(), Some(0), "{seg_decimal:?}");
    assert_eq!(seg_hex.status.code(), Some(0), "{seg_hex:?}");
    assert!(!seg_hex.stdout.is_empty());
    assert_eq!(seg_hex.stdout, seg_decimal.stdout);
    // A comment line of 3,000 vertical tabs after the first line.
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut pssm = Vec::new();
    std::io::Read::read_to_end(
        &mut flate2::read::GzDecoder::new(
            fs::read(root.join("tests/fixtures/pssm/ps4_tk_paja.asn.gz"))
                .unwrap()
                .as_slice(),
        ),
        &mut pssm,
    )
    .unwrap();
    let first_line = pssm.iter().position(|&byte| byte == b'\n').unwrap() + 1;
    let mut with_tabs = pssm[..first_line].to_vec();
    with_tabs.extend_from_slice(b"-- ");
    with_tabs.extend(std::iter::repeat_n(0x0b, 3000));
    with_tabs.push(b'\n');
    with_tabs.extend_from_slice(&pssm[first_line..]);
    fs::write(dir.join("vt.asn"), with_tabs).unwrap();
    let subject = root.join("tests/fasta/PajaWSV.faa");
    let output = run(&[
        "psiblast",
        "-in_pssm",
        "vt.asn",
        "-subject",
        subject.to_str().unwrap(),
        "-comp_based_stats",
        "0",
        "-outfmt",
        "6",
    ]);
    assert_eq!(output.status.code(), Some(0), "{output:?}");
    assert_eq!(
        output.stdout,
        fs::read(root.join("tests/fixtures/outfmt0/ps.subj.inpssm.tk.6.out")).unwrap()
    );
    fs::remove_dir_all(&dir).unwrap();
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_filter.c:1147-1154
// NCBI BLAST+ 2.17.0 (swebok-improve-20261105/sw8/nfix/probe/seg2): a `-seg` locut or hicut
// that is NaN keeps SEG's default (`-nan > 0.0` is false), an infinite locut makes every window
// low in complexity (no hit), and the filter string prints the values as glibc's `%1.1f`.
#[test]
fn seg_cuts_that_are_not_finite_search_as_ncbis() {
    let dir = temp_path("seg_not_finite", "dir");
    fs::create_dir_all(&dir).unwrap();
    fs::write(
        dir.join("pq.faa"),
        ">p1 test protein\nMKVLAAGIVALLLAAQQQQQQQQQQQQQQQQPPPPPPPPGSGSGSGSGSGSAEDKLMNVWYRTSHCFIPKLEDGHKLMNRSTVWY\n",
    )
    .unwrap();
    fs::write(
        dir.join("ps.faa"),
        ">s1 subject protein\nMKVLAAGIVALLLAAQQQQQQQQQAQQQQQPPPPPPPPGSGSGSGSGAGSAEDKLMNVWYRTSHCFIPKLEDGHKLMNRSTVWYAAAA\n",
    )
    .unwrap();
    let blastp = |seg: &str, outfmt: &str| {
        clean_losat_command()
            .current_dir(&dir)
            .args(["blastp", "-query", "pq.faa", "-subject", "ps.faa"])
            .args(["-seg", seg, "-outfmt", outfmt])
            .output()
            .expect("run LOSAT")
    };
    let default_rows = "p1\ts1\t100.000\t33\t0\t0\t53\t85\t52\t84\t1.70e-25\t77.0\n";
    for (seg, rows) in [
        ("12 2.2 2.5", default_rows),
        ("12 2.2 -nan", default_rows),
        ("12 +nan(1) 2.5", default_rows),
        ("12 -inf 2.5", default_rows),
        ("12 2.2 +inf", default_rows),
        ("12 +inf 2.5", ""),
        ("12 1e400 2.5", ""),
    ] {
        let output = blastp(seg, "6");
        assert_eq!(output.status.code(), Some(0), "{seg}: {output:?}");
        assert_eq!(String::from_utf8_lossy(&output.stdout), rows, "{seg}");
    }
    for (seg, filter) in [
        ("12 +inf 2.5", "S 12 inf 2.5;"),
        ("12 2.2 -nan", "S 12 2.2 -nan;"),
        ("12 +nan(1) 2.5", "S 12 nan 2.5;"),
        ("12 -inf 2.5", "S 12 -inf 2.5;"),
    ] {
        let output = blastp(seg, "5");
        assert_eq!(output.status.code(), Some(0), "{seg}: {output:?}");
        assert!(
            String::from_utf8_lossy(&output.stdout)
                .contains(&format!("<Parameters_filter>{filter}</Parameters_filter>")),
            "{seg}"
        );
    }
    // TBLASTN prints the options too, not the SEG parameters made of them (it printed
    // `S 12 inf inf;`, `S 12 3.0 3.0;` and `L;` for the others): NCBI BLAST+ 2.17.0 `tblastn
    // -outfmt 5`, also in the `filter` of outfmt 14 and 16.
    fs::write(
        dir.join("ns.fna"),
        ">ns1 back-translated subject\nATGAAAGTGCTGGCTGCTGGCATTGTGGCTCTGCTGCTGGCTGCTCAGCAGCAGCAGCAGCAGCAGCAGCAG\n",
    )
    .unwrap();
    for (seg, filter) in [
        ("12 +inf 2.5", "S 12 inf 2.5;"),
        ("12 -nan -nan", "S 12 -nan -nan;"),
        ("12 -inf 2.5", "S 12 -inf 2.5;"),
        ("12 3 2.5", "S 12 3.0 2.5;"),
        ("12 0 2.5", "S 12 0.0 2.5;"),
    ] {
        let output = clean_losat_command()
            .current_dir(&dir)
            .args(["tblastn", "-query", "pq.faa", "-subject", "ns.fna"])
            .args(["-seg", seg, "-outfmt", "5"])
            .output()
            .expect("run LOSAT");
        assert_eq!(output.status.code(), Some(0), "{seg}: {output:?}");
        assert!(
            String::from_utf8_lossy(&output.stdout)
                .contains(&format!("<Parameters_filter>{filter}</Parameters_filter>")),
            "tblastn {seg}"
        );
    }
    fs::remove_dir_all(&dir).unwrap();
}
