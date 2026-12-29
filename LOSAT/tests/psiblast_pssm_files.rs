//! psiblast's and deltablast's PSSM files. NCBI
//! writes a query's `-out_pssm` file after its report (`SavePssmToFile`), so a run that fails before its
//! reports are out leaves every PSSM file as it was, and a file that cannot be written ends the run
//! after that query's report with NCBI's serial-stream post and status 0, LOSAT's then with `BLAST
//! failed to write output`, status 6 (Owner decisions RGCUT-1, 2026-12-04, Q-RGCUT=A, and
//! 「失敗時は exit 6 に直す」, 2026-12-05, Q-WQA3=A). LOSAT saves each file at
//! the same point among the report's writes (`algorithm::psiblast::pssm_save`), so a PSSM file that is
//! also a report stream gets NCBI's bytes. Most runs need Linux's `/dev/full` (every write fails with
//! ENOSPC) or its `/dev/stdout`; the PSSM that goes into the run's own pipe is tested on every Unix.
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:319-321

use std::path::{Path, PathBuf};
use std::process::Command;
#[cfg(target_os = "linux")]
use std::process::Output;

mod temp_support;
use temp_support::{empty_home, unique_dir, TempFile, TempPath};

const BIN: &str = env!("CARGO_BIN_EXE_losat");

/// One `losat psiblast -db tests/db_search/paja -query tests/fasta/psiblast/<query>
/// -save_pssm_after_last_round <args>` from `LOSAT/`, with `HOME` the empty directory `home` and
/// without the variables that change a search (`LOSAT_BLASTX_WORKER_LOG` stays: an
/// `--all-features` binary writes its probe there).
#[cfg(target_os = "linux")]
fn psiblast(query: &str, args: &[&str], home: &Path) -> Output {
    let mut command = losat_psiblast(home);
    command
        .args(["-db", "tests/db_search/paja"])
        .args(["-query", &format!("tests/fasta/psiblast/{query}")])
        .args(["-num_threads", "1", "-save_pssm_after_last_round"])
        .args(args);
    command.output().expect("run LOSAT CLI")
}

/// `losat psiblast` from `LOSAT/`, with `HOME` the directory `home` and without the variables that
/// change a search.
fn losat_psiblast(home: &Path) -> Command {
    losat("psiblast", home)
}

/// `losat <program>` from `LOSAT/`, with `HOME` the directory `home` and without the variables that
/// change a search.
fn losat(program: &str, home: &Path) -> Command {
    let mut command = Command::new(BIN);
    command.current_dir(env!("CARGO_MANIFEST_DIR")).arg(program);
    for (name, _) in std::env::vars() {
        if name.starts_with("LOSAT_X_")
            || name == "LOSAT_TIMING"
            || name.starts_with("NCBI")
            || name.starts_with("BLAST")
            || matches!(
                name.as_str(),
                "BATCH_SIZE" | "BL2SEQ_LEGACY" | "CHUNK_SIZE" | "PRE_FETCH_SEQS_LIMIT"
            )
        {
            command.env_remove(name);
        }
    }
    empty_home(&mut command, home);
    command
}

/// An empty directory of the test's own for the PSSM files, and one for HOME: the two are in a
/// directory that is removed (with the files) when the first value, which the test keeps to its
/// end, is dropped.
fn scratch(tag: &str) -> (TempPath, PathBuf, PathBuf) {
    let base = unique_dir(&format!("losat_psiblast_pssm_{tag}"));
    let (files, home) = (base.join("files"), base.join("home"));
    std::fs::create_dir_all(&files).unwrap();
    std::fs::create_dir_all(&home).unwrap();
    (base, files, home)
}

#[cfg(target_os = "linux")]
fn names(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().into_string().unwrap())
        .collect();
    names.sort();
    names
}

fn path(path: &Path) -> &str {
    path.to_str().unwrap()
}

// NCBI 2.17.0 (the review of PS3, `pre_full`, `full2`): `-out /dev/full` fails with status 6 and
// "BLAST failed to write output" before `SavePssmToFile`; no PSSM file is made and an existing
// one keeps its bytes.
#[cfg(target_os = "linux")]
#[test]
fn a_report_write_error_leaves_the_pssm_files_as_they_were() {
    let (_base, dir, home) = scratch("full");
    let file = dir.join("p.asn");
    let failed = |args: &[&str]| {
        let output = psiblast("two.faa", args, &home);
        assert_eq!(output.status.code(), Some(6), "{args:?}");
        assert!(
            String::from_utf8_lossy(&output.stderr).contains("BLAST failed to write output"),
            "{args:?}"
        );
    };
    failed(&["-out_pssm", path(&file), "-out", "/dev/full"]);
    failed(&[
        "-out_pssm",
        path(&file),
        "-save_each_pssm",
        "-out_ascii_pssm",
        path(&dir.join("p.txt")),
        "-out",
        "/dev/full",
    ]);
    assert!(names(&dir).is_empty());
    let previous = b"previous file\n";
    for name in ["p.asn", "p.asn.1"] {
        std::fs::write(dir.join(name), previous).unwrap();
    }
    failed(&["-out_pssm", path(&file), "-out", "/dev/full"]);
    failed(&[
        "-out_pssm",
        path(&file),
        "-save_each_pssm",
        "-out",
        "/dev/full",
    ]);
    assert_eq!(names(&dir), ["p.asn", "p.asn.1"]);
    for name in ["p.asn", "p.asn.1"] {
        assert_eq!(std::fs::read(dir.join(name)).unwrap(), previous, "{name}");
    }
    // The same run with a report that can be written replaces them.
    let output = psiblast(
        "two.faa",
        &["-out_pssm", path(&file), "-outfmt", "6"],
        &home,
    );
    assert_eq!(output.status.code(), Some(0));
    assert!(std::fs::read(&file)
        .unwrap()
        .starts_with(b"PssmWithParameters ::= {"));
    assert_eq!(names(&dir), ["p.asn", "p.asn.1"]);
}

/// NCBI 2.17.0's post for a PSSM file whose serial stream could not write its first `bytes` bytes,
/// in LOSAT's words.
#[cfg(target_os = "linux")]
fn write_fault(program: &str, bytes: usize) -> Vec<u8> {
    losat::wording::losat_output_bytes(
        format!(
            "Error: (802.5) [{program}] CObjectOStream: error at byte {bytes}: stack is empty: write fault\n"
        )
        .as_bytes(),
    )
    .into_owned()
}

/// LOSAT's standard error where NCBI's run ends at the post of a PSSM file's failed write
/// (`write_fault`) with status 0: the post, then `BLAST failed to write output` (status 6).
#[cfg(target_os = "linux")]
fn write_failure(program: &str, bytes: usize) -> Vec<u8> {
    [
        write_fault(program, bytes).as_slice(),
        b"BLAST failed to write output\n",
    ]
    .concat()
}

// NCBI 2.17.0 (row db.ps.asn.nodir.7 has the same
// stdout): an -out_pssm file that cannot be written ends the run after the first query's report,
// without the epilog, with NCBI's serial-stream post and status 0; LOSAT's then with `BLAST failed
// to write output`, status 6.
#[cfg(target_os = "linux")]
#[test]
fn an_unwritable_pssm_file_stops_after_the_querys_report() {
    let (_base, dir, home) = scratch("devfull");
    let output = psiblast(
        "two.faa",
        &["-out_pssm", "/dev/full", "-outfmt", "7"],
        &home,
    );
    assert_eq!(output.status.code(), Some(6));
    assert_eq!(output.stdout, ncbi_out("db.ps.asn.nodir.7"));
    assert_eq!(output.stderr, write_failure("psiblast", 12105));
    assert!(names(&dir).is_empty());
}

/// NCBI 2.17.0's frozen standard output of the `-db` row `row_id` (tests/fixtures/db_search), in
/// LOSAT's words.
#[cfg(target_os = "linux")]
fn ncbi_out(row_id: &str) -> Vec<u8> {
    losat::wording::losat_output_bytes(
        &std::fs::read(
            Path::new(env!("CARGO_MANIFEST_DIR"))
                .join(format!("tests/fixtures/db_search/{row_id}.out")),
        )
        .unwrap(),
    )
    .into_owned()
}

/// Whether this process runs as root (`/proc/self/status`), which can make files in `/dev`.
#[cfg(target_os = "linux")]
fn running_as_root() -> bool {
    std::fs::read_to_string("/proc/self/status")
        .unwrap()
        .lines()
        .find_map(|line| line.strip_prefix("Uid:"))
        .and_then(|ids| ids.split_whitespace().nth(1))
        == Some("0")
}

// NCBI 2.17.0 (probe n7 of P-D48h, line WQA D48, 2026-12-05; the standard output of row
// db.ps.asn.nodir.7): an -out_pssm file in a directory that does not exist cannot be opened; NCBI's
// serial stream posts its write fault at its first flush (byte 4089) and the run ends after the
// first query's report, without the epilog, with status 0; LOSAT's then with `BLAST failed to
// write output`, status 6, and no file. The row's frozen post says byte 4093: the fixture runner
// adds `-out_ascii_pssm` to the row, and NCBI's PSSM then holds its diagnostics, a longer document
// whose first flush is at 4093 (probe n7a).
#[cfg(target_os = "linux")]
#[test]
fn a_pssm_file_in_a_missing_directory_ends_with_the_write_failure() {
    let (_base, dir, home) = scratch("nodir");
    let missing = dir.join("nodir").join("p.asn");
    let output = psiblast(
        "two.faa",
        &["-out_pssm", path(&missing), "-outfmt", "7"],
        &home,
    );
    assert_eq!(
        output.status.code(),
        Some(6),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, ncbi_out("db.ps.asn.nodir.7"));
    assert_eq!(output.stderr, write_failure("psiblast", 4089));
    assert!(names(&dir).is_empty());
}

/// LOSAT's standard error where NCBI's run ends with status 0 at the post of a PSSM file's write
/// that fails inside the hex of the query's letters, at line `line` of the PSSM's ASN.1 text with
/// the byte block's place in the object: the post in LOSAT's words, then `BLAST failed to write
/// output` (status 6).
#[cfg(target_os = "linux")]
fn letters_write_failure(line: usize) -> Vec<u8> {
    let post = format!(
        "Error: (802.5) [psiblast] CObjectOStream: error at line {line}: \
         PssmWithParameters.pssm.query.seq.inst.seq-data.ncbistdaa: write fault\n"
    );
    [
        losat::wording::losat_output_bytes(post.as_bytes()).as_ref(),
        b"BLAST failed to write output\n",
    ]
    .concat()
}

// NCBI 2.17.0 (probe polx of P-D48h, line WQA D48, 2026-12-05, and polw of I-D48i on ws,
// 2026-12-06; the standard output of row db.ps.pssm.pol.6): the hex of pol.faa's 2,351 letters
// runs past byte 4,096 of the PSSM's ASN.1 text, so the first write of the object stream's buffer
// to an -out_pssm file that cannot be opened is inside that byte block. NCBI posts it at its line
// (65: one more than the line breaks before it) with the byte block's place, not at its byte, and
// the run ends after the query's report with status 0; LOSAT's then with `BLAST failed to write
// output`, status 6.
#[cfg(target_os = "linux")]
#[test]
fn a_pssm_file_that_cannot_be_opened_fails_inside_the_querys_letters_at_ncbis_line() {
    let (_base, dir, home) = scratch("letters");
    let missing = dir.join("nodir").join("p.asn");
    let output = psiblast(
        "pol.faa",
        &["-out_pssm", path(&missing), "-outfmt", "6"],
        &home,
    );
    assert_eq!(
        output.status.code(),
        Some(6),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, ncbi_out("db.ps.pssm.pol.6"));
    assert_eq!(output.stderr, letters_write_failure(65));
    assert!(names(&dir).is_empty());
}

/// NCBI 2.17.0's standard output of psiblast's search of WSSV.faa's YP_009220597.1 in paja
/// (`-outfmt 6`; probes vfile, vfull and vnodir of I-D48i on ws, 2026-12-06: the same bytes with
/// each -out_pssm).
#[cfg(target_os = "linux")]
const CAPSID_OUT: &str = "\
YP_009220597.1\tBDT63580.1\t54.458\t6203\t2525\t102\t13\t6074\t14\t6057\t0.0\t6361
YP_009220597.1\tBDT63516.1\t25.455\t55\t41\t0\t2692\t2746\t893\t947\t0.94\t28.5
YP_009220597.1\tBDT63544.1\t37.209\t43\t24\t1\t5854\t5896\t86\t125\t1.9\t26.9
YP_009220597.1\tBDT63572.1\t29.412\t51\t27\t1\t2687\t2737\t44\t85\t3.3\t25.8
YP_009220597.1\tBDT63523.1\t27.778\t54\t35\t1\t1760\t1813\t615\t664\t9.4\t25.4
";

// NCBI 2.17.0 (probes vfile, vfull and vnodir of I-D48i on ws, 2026-12-06): the query is
// WSSV.faa's YP_009220597.1, whose 6,077 letters make a hex from byte 354 to byte 12,675 of the
// PSSM's ASN.1 text. An -out_pssm /dev/full opens, and its file's buffer first writes to the
// device (and fails) inside that hex: NCBI posts line 167 with the byte block's place; a file
// that cannot be opened fails at the first write of the object stream's buffer, line 65. Each
// run ends after the query's report with status 0; LOSAT's then with `BLAST failed to write
// output`, status 6. A file that can be written ends the run well.
#[cfg(target_os = "linux")]
#[test]
fn a_pssm_file_on_a_full_device_fails_inside_the_querys_letters_at_ncbis_line() {
    let (_base, dir, home) = scratch("letters_full");
    let fasta =
        std::fs::read_to_string(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/WSSV.faa"))
            .unwrap();
    let start = fasta.find(">YP_009220597.1 ").unwrap();
    let end = fasta[start + 1..]
        .find('>')
        .map_or(fasta.len(), |at| start + 1 + at);
    let query = home.join("capsid.faa");
    std::fs::write(&query, &fasta[start..end]).unwrap();
    let run = |target: &str| {
        losat_psiblast(&home)
            .args(["-db", "tests/db_search/paja"])
            .args(["-query", path(&query)])
            .args(["-num_threads", "1", "-save_pssm_after_last_round"])
            .args(["-outfmt", "6", "-out_pssm", target])
            .output()
            .expect("run LOSAT CLI")
    };
    let written = run(path(&dir.join("p.asn")));
    assert_eq!(written.status.code(), Some(0));
    assert_eq!(written.stdout, CAPSID_OUT.as_bytes());
    let missing = dir.join("nodir").join("p.asn");
    for (target, line) in [("/dev/full", 167), (path(&missing), 65)] {
        let output = run(target);
        assert_eq!(
            output.status.code(),
            Some(6),
            "{target}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(output.stdout, CAPSID_OUT.as_bytes(), "{target}");
        assert_eq!(output.stderr, letters_write_failure(line), "{target}");
    }
    assert_eq!(names(&dir), ["p.asn"]);
}

// NCBI 2.17.0 (probes e1 and e2 of P-D48h, line WQA D48, 2026-12-05: this command with
// `nodir/f.asn` and with `/dev/stdout`): -save_each_pssm saves round N's PSSM as `<name>.N`, and
// `/dev/stdout.1` cannot be made (EACCES), as `nodir/f.asn.1` (ENOENT). The run ends at the first
// save, after round 1's report (the standard output of row db.ps.it.nodir.6, the same first
// query and round), with the post of a write fault at byte 4089, status 0; LOSAT's then with
// `BLAST failed to write output`, status 6. Root can make `/dev/stdout.1`: that target is skipped
// there. Row db.ps.it.nodir.6's frozen post says byte 4093 because the fixture runner adds
// `-out_ascii_pssm` to it (see `a_pssm_file_in_a_missing_directory_ends_with_the_write_failure`).
#[cfg(target_os = "linux")]
#[test]
fn a_rounds_pssm_file_that_cannot_be_made_ends_with_the_write_failure() {
    let (_base, dir, home) = scratch("each");
    let missing = dir.join("nodir").join("f.asn");
    let mut targets = vec![path(&missing).to_owned()];
    if !running_as_root() {
        targets.push("/dev/stdout".to_owned());
    }
    for target in &targets {
        let output = losat_psiblast(&home)
            .args(["-db", "tests/db_search/paja"])
            .args(["-query", "tests/fasta/psiblast/two.faa"])
            .args(["-num_threads", "1", "-num_iterations", "3"])
            .args([
                "-save_each_pssm",
                "-outfmt",
                "6",
                "-out_pssm",
                target.as_str(),
            ])
            .output()
            .expect("run LOSAT CLI");
        assert_eq!(
            output.status.code(),
            Some(6),
            "{target}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(output.stdout, ncbi_out("db.ps.it.nodir.6"), "{target}");
        assert_eq!(output.stderr, write_failure("psiblast", 4089), "{target}");
    }
    assert!(names(&dir).is_empty());
}

// NCBI 2.17.0 (probes d1, d2 and d3 of P-D48h, line WQA D48, 2026-12-05: this command with
// `nodir/p.asn`, with `/dev/stdout` and with `-out_pssm /dev/full`): deltablast saves its first
// PSSM before round 1, so a `<name>.1` that cannot be made ends the run before any report, with
// the post of a write fault at byte 4094, status 0; LOSAT's then with `BLAST failed to write
// output`, status 6. An -out_pssm /dev/full opens and fails at the first flush that reaches the
// device (byte 12118): the run ends there the same way, before any report.
#[cfg(target_os = "linux")]
#[test]
fn a_deltablast_pssm_file_that_cannot_be_written_ends_with_the_write_failure() {
    let (_base, dir, home) = scratch("delta_fail");
    let run = |args: &[&str]| {
        losat("deltablast", &home)
            .args(["-query", "tests/db_search/delta/q_serpin.faa"])
            .args(["-db", "tests/db_search/delta/dbs"])
            .args(["-rpsdb", "tests/db_search/delta/deltatest"])
            .args(["-num_threads", "1", "-outfmt", "7"])
            .args(args)
            .output()
            .expect("run LOSAT CLI")
    };
    let missing = dir.join("nodir").join("p.asn");
    let mut targets = vec![path(&missing).to_owned()];
    if !running_as_root() {
        targets.push("/dev/stdout".to_owned());
    }
    for target in &targets {
        let output = run(&[
            "-num_iterations",
            "3",
            "-save_each_pssm",
            "-out_pssm",
            target.as_str(),
        ]);
        assert_eq!(
            output.status.code(),
            Some(6),
            "{target}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(output.stdout, b"", "{target}");
        assert_eq!(output.stderr, write_failure("deltablast", 4094), "{target}");
    }
    let full = run(&["-out_pssm", "/dev/full"]);
    assert_eq!(
        full.status.code(),
        Some(6),
        "{}",
        String::from_utf8_lossy(&full.stderr)
    );
    assert_eq!(full.stdout, b"");
    assert_eq!(full.stderr, write_failure("deltablast", 12118));
    assert!(names(&dir).is_empty());
}

/// `under` with `over` written from offset `at`, as a file that two descriptors write.
#[cfg(target_os = "linux")]
fn overlay(under: &[u8], over: &[u8], at: usize) -> Vec<u8> {
    let mut bytes = under.to_vec();
    if bytes.len() < at + over.len() {
        bytes.resize(at + over.len(), 0);
    }
    bytes[at..at + over.len()].copy_from_slice(over);
    bytes
}

// NCBI 2.17.0 (q1b_gi.faa against
// q1_subj_ids.faa, one round, -outfmt 0): a PSSM file that is also
// a report stream gets the PSSM where NCBI saves it. -out_pssm: after the query's report, before
// the epilog (its `Lambda` line), where the report so far has reached the stream; the file opens
// with O_TRUNC, so a standard output that is a pipe gets report, PSSM, epilog, and one that is a
// regular file gets the PSSM from offset 0 and the epilog at the report's own offset; with `-out R
// -out_pssm R` the save removes R first and makes it anew, so R is the PSSM alone. -out_ascii_pssm:
// the file's 8 KiB buffer holds the 6,005-byte text until the run's end, after the report's last
// write.
#[cfg(target_os = "linux")]
#[test]
fn a_pssm_file_that_is_a_report_stream_gets_the_pssm_where_ncbi_saves_it() {
    let (_base, dir, home) = scratch("alias");
    let dev_stdout_is_link = std::fs::symlink_metadata("/dev/stdout")
        .is_ok_and(|metadata| metadata.file_type().is_symlink());
    let run = |args: &[&str], stdout: Option<&Path>| {
        let mut command = losat_psiblast(&home);
        command
            .args(["-query", "tests/fasta/psiblast/q1b_gi.faa"])
            .args(["-subject", "tests/fasta/psiblast/q1_subj_ids.faa"])
            .args(["-num_threads", "1", "-save_pssm_after_last_round"])
            .args(["-outfmt", "0"])
            .args(args);
        if let Some(file) = stdout {
            command.stdout(std::fs::File::create(file).unwrap());
        }
        let output = command.output().expect("run LOSAT CLI");
        assert_eq!(
            output.status.code(),
            Some(0),
            "{args:?}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert!(output.stderr.is_empty(), "{args:?}");
        match stdout {
            Some(file) => std::fs::read(file).unwrap(),
            None => output.stdout,
        }
    };
    let (asn_file, ascii_file) = (dir.join("p.asn"), dir.join("p.txt"));
    let report = run(&["-out_pssm", path(&asn_file)], None);
    assert_eq!(run(&["-out_ascii_pssm", path(&ascii_file)], None), report);
    let asn = std::fs::read(&asn_file).unwrap();
    let ascii = std::fs::read(&ascii_file).unwrap();
    assert_eq!(ascii.len(), 6005);
    let epilog = report
        .windows(14)
        .position(|window| window == b"\nLambda      K")
        .expect("the epilog")
        + 1;
    let stdout = dir.join("stdout");
    for (args, pipe, file) in [
        (
            ["-out_pssm", "/dev/stdout"],
            [&report[..epilog], &asn, &report[epilog..]].concat(),
            overlay(&asn, &report[epilog..], epilog),
        ),
        (
            ["-out_ascii_pssm", "/dev/stdout"],
            [&report[..], &ascii].concat(),
            overlay(&report, &ascii, 0),
        ),
    ] {
        assert!(run(&args, None) == pipe, "{args:?}: a pipe");
        assert!(run(&args, Some(&stdout)) == file, "{args:?}: a file");
    }
    // The system's own name of the standard output (/dev/stdout above, a symbolic link) is not
    // removed, also where the run may remove it (as root): the PSSM goes through it into the
    // standard output's file (PD-LOSAT-NCBI-DEFECTS #2262, Owner 2026-12-23 Q-ROOT-STDOUT=A). Any
    // other name is removed and made anew, as NCBI does: a user's own link to /proc/self/fd/1, and
    // a link to the standard output's file itself.
    let is_link = |name: &Path| {
        std::fs::symlink_metadata(name).is_ok_and(|metadata| metadata.file_type().is_symlink())
    };
    let (own_stdout, file_link) = (dir.join("own_stdout"), dir.join("file_link"));
    std::os::unix::fs::symlink("/proc/self/fd/1", &own_stdout).unwrap();
    std::os::unix::fs::symlink(&stdout, &file_link).unwrap();
    for name in [&own_stdout, &file_link] {
        assert!(run(&["-out_pssm", path(name)], Some(&stdout)) == report);
        assert!(!is_link(name), "{name:?}");
        assert!(std::fs::read(name).unwrap() == asn, "{name:?}");
    }
    assert!(is_link(Path::new("/dev/stdout")) == dev_stdout_is_link);
    let same = dir.join("r");
    let output = run(&["-out_pssm", path(&same), "-out", path(&same)], None);
    assert!(output.is_empty());
    assert!(std::fs::read(&same).unwrap() == asn);
}

// NCBI 2.17.0: `-out_pssm /dev/stdout` with the standard output a pipe writes the PSSM into that pipe
// (Linux). macOS gives the name another device and inode than the pipe's own
// (`algorithm::psiblast::pssm::descriptor_metadata`), and LOSAT refused it there as a named pipe. The
// report goes to a file, so the pipe holds the PSSM alone.
#[cfg(unix)]
#[test]
fn a_pssm_file_that_names_the_runs_own_pipe_goes_into_it() {
    let (_base, dir, home) = scratch("own_pipe");
    let report = dir.join("report");
    let run = |pssm: &str| {
        let output = losat_psiblast(&home)
            .args(["-query", "tests/fasta/psiblast/q1b_gi.faa"])
            .args(["-subject", "tests/fasta/psiblast/q1_subj_ids.faa"])
            .args(["-num_threads", "1", "-save_pssm_after_last_round"])
            .args(["-outfmt", "6", "-out", path(&report)])
            .args(["-out_pssm", pssm])
            .output()
            .expect("run LOSAT CLI");
        let error = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(0), "{pssm}: {error}");
        assert!(error.is_empty(), "{pssm}: {error}");
        (output.stdout, std::fs::read(&report).unwrap())
    };
    let file = dir.join("p.asn");
    let (stdout, table) = run(path(&file));
    assert!(stdout.is_empty());
    let pssm = std::fs::read(&file).unwrap();
    assert!(!pssm.is_empty() && !table.is_empty());
    for name in ["/dev/stdout", "/dev/fd/1"] {
        assert!(run(name) == (pssm.clone(), table.clone()), "{name}");
    }
}

// NCBI 2.17.0 (the same run with -outfmt 5, -out_pssm or
// -out_ascii_pssm /dev/stdout, strace): NCBI saves the PSSM after the query's XML report, before
// the epilog writes `m_SerialXmlEnd` and a newline (blast_format.cpp:2242), when the report's first 8,192
// bytes have reached the stream; the rest of the report with the XML's end follows at the epilog.
// The ASCII PSSM's buffer holds its 6,005 bytes until the run's end.
#[cfg(target_os = "linux")]
#[test]
fn an_xml_report_gets_the_pssm_before_its_end() {
    let (_base, dir, home) = scratch("xml");
    let run = |args: &[&str], stdout: Option<&Path>| {
        let mut command = losat_psiblast(&home);
        command
            .args(["-query", "tests/fasta/psiblast/q1b_gi.faa"])
            .args(["-subject", "tests/fasta/psiblast/q1_subj_ids.faa"])
            .args(["-num_threads", "1", "-save_pssm_after_last_round"])
            .args(["-outfmt", "5"])
            .args(args);
        if let Some(file) = stdout {
            command.stdout(std::fs::File::create(file).unwrap());
        }
        let output = command.output().expect("run LOSAT CLI");
        assert_eq!(output.status.code(), Some(0), "{args:?}");
        assert!(output.stderr.is_empty(), "{args:?}");
        stdout.map_or(output.stdout, |file| std::fs::read(file).unwrap())
    };
    let (asn_file, ascii_file) = (dir.join("p.asn"), dir.join("p.txt"));
    let report = run(&["-out_pssm", path(&asn_file)], None);
    assert_eq!(run(&["-out_ascii_pssm", path(&ascii_file)], None), report);
    let asn = std::fs::read(&asn_file).unwrap();
    let ascii = std::fs::read(&ascii_file).unwrap();
    let end = report
        .windows(26)
        .position(|window| window == b"\n</BlastOutput_iterations>")
        .expect("the XML's end");
    assert!(8192 < end, "{end}");
    let stdout = dir.join("stdout");
    let asn_args = ["-out_pssm", "/dev/stdout"];
    let pipe = [&report[..8192], &asn, &report[8192..]].concat();
    assert!(run(&asn_args, None) == pipe, "-out_pssm: a pipe");
    let file = overlay(&asn, &report[8192..], 8192);
    assert!(run(&asn_args, Some(&stdout)) == file, "-out_pssm: a file");
    // The file opens (O_TRUNC) after the first 8,192 bytes: they are a hole under the PSSM.
    let ascii_args = ["-out_ascii_pssm", "/dev/stdout"];
    let file = overlay(&overlay(&[], &report[8192..], 8192), &ascii, 0);
    assert!(
        run(&ascii_args, Some(&stdout)) == file,
        "-out_ascii_pssm: a file"
    );
}

/// The `Iteration`s of an XML report, each without its number, and what follows the last.
#[cfg(target_os = "linux")]
fn iterations(report: &str) -> (Vec<&str>, &str) {
    let (rest, end) = report.rsplit_once("</Iteration>\n").unwrap();
    let texts = rest.split("</Iteration>\n");
    let texts = texts.map(|text| text.split_once("</Iteration_iter-num>\n").unwrap().1);
    (texts.collect(), end)
}

// PD-LOSAT-NCBI-DEFECTS exception #PRNUM: the second query has 1,025 letters and the first has
// reported it. NCBI 2.17.0 ends after its first round with `BLAST engine error: Cannot get sequence
// data`, exit status 3; LOSAT writes both rounds, as NCBI does with the two queries in the other
// order (row db.xmllong.ps.1025.ab.5).
#[cfg(target_os = "linux")]
#[test]
fn an_xml_report_goes_on_where_ncbi_cannot_read_a_long_query() {
    let (_base, _files, home) = scratch("long_query");
    let other_order = String::from_utf8(ncbi_out("db.xmllong.ps.1025.ab.5")).unwrap();
    let (ncbi, ncbi_end) = iterations(&other_order);
    for threads in ["1", "4"] {
        let output = losat_psiblast(&home)
            .args(["-db", "tests/db_search/psi_xml_long/p1025"])
            .args(["-query", "tests/db_search/psi_xml_long/p1025_ba.faa"])
            .args(["-parse_deflines", "-num_iterations", "2"])
            .args(["-outfmt", "5", "-num_threads", threads])
            .output()
            .expect("run LOSAT CLI");
        assert_eq!(output.status.code(), Some(0), "{threads}");
        assert!(output.stderr.is_empty(), "{threads}");
        let report = String::from_utf8(output.stdout).unwrap();
        let (own, end) = iterations(&report);
        assert_eq!(own, [ncbi[2], ncbi[3], ncbi[0], ncbi[1]], "{threads}");
        assert_eq!(end, ncbi_end, "{threads}");
    }
}

// NCBI 2.17.0: in iterative XML2 and JSON (-outfmt 13..16), CBlastFormat holds each query's
// report until the next query or PrintEpilog (blast_format.cpp:2204-2235, 2363-2395), while
// SavePssmToFile runs at the end of each query's rounds (psiblast_app.cpp:319-321, 562), before
// PrintEpilog. For -outfmt 15 and 16 on a pipe the PSSM therefore lands before the held report
// (the short prolog stays in cout's 4 KiB buffer), and on a file the held report overwrites the
// start of the PSSM at offset 0. For -outfmt 13 and 14 with -out rep -out_pssm rep, GetStream
// unlinks rep before opening it for the PSSM, so rep holds the PSSM while the master file goes to
// the unlinked descriptor and rep_1.{json,xml} holds the report.
#[cfg(target_os = "linux")]
#[test]
fn an_xml2_or_json_report_gets_the_pssm_before_its_held_report() {
    let (_base, dir, home) = scratch("xml2_json");
    let run = |fmt: &str, args: &[&str], stdout: Option<&Path>| {
        let mut command = losat_psiblast(&home);
        command
            .args(["-db", "tests/db_search/delta/dbs"])
            .args(["-query", "tests/db_search/delta/q_serpin.faa"])
            .args(["-num_threads", "1", "-num_iterations", "1"])
            .args(["-save_pssm_after_last_round", "-outfmt", fmt])
            .args(args);
        if let Some(file) = stdout {
            command.stdout(std::fs::File::create(file).unwrap());
        }
        let output = command.output().expect("run LOSAT CLI");
        assert_eq!(
            output.status.code(),
            Some(0),
            "outfmt {fmt} {args:?}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert!(output.stderr.is_empty(), "outfmt {fmt} {args:?}");
        stdout.map_or(output.stdout, |file| std::fs::read(file).unwrap())
    };
    for fmt in ["15", "16"] {
        let asn_file = dir.join(format!("p_{fmt}.asn"));
        let report = run(fmt, &["-out_pssm", path(&asn_file)], None);
        let asn = std::fs::read(&asn_file).unwrap();
        let stdout = dir.join(format!("stdout_{fmt}"));
        let pipe = [&asn[..], &report[..]].concat();
        assert!(
            run(fmt, &["-out_pssm", "/dev/stdout"], None) == pipe,
            "outfmt {fmt} pipe"
        );
        let file = overlay(&asn, &report, 0);
        assert!(
            run(fmt, &["-out_pssm", "/dev/stdout"], Some(&stdout)) == file,
            "outfmt {fmt} file"
        );
        // Multi-round (-num_iterations 2): PrintProlog buffers the short opening bytes without
        // flushing, so round 1's PSSM also lands before the held XML2/JSON report.
        let run2 = |extra: &[&str], out: Option<&Path>| {
            let mut command = losat_psiblast(&home);
            command
                .args(["-db", "tests/db_search/delta/dbs"])
                .args(["-query", "tests/db_search/delta/q_serpin.faa"])
                .args(["-num_threads", "1", "-num_iterations", "2", "-outfmt", fmt])
                .args(extra);
            if let Some(f) = out {
                command.stdout(std::fs::File::create(f).unwrap());
            }
            let output = command.output().expect("run LOSAT CLI");
            assert_eq!(output.status.code(), Some(0), "2r outfmt {fmt} {extra:?}");
            assert!(output.stderr.is_empty(), "2r outfmt {fmt} {extra:?}");
            out.map_or(output.stdout, |f| std::fs::read(f).unwrap())
        };
        let asn2_file = dir.join(format!("p2_{fmt}.asn"));
        let report2 = run2(&["-out_pssm", path(&asn2_file)], None);
        let asn2 = std::fs::read(&asn2_file).unwrap();
        let pipe2 = [&asn2[..], &report2[..]].concat();
        assert!(
            run2(&["-out_pssm", "/dev/stdout"], None) == pipe2,
            "2r outfmt {fmt} pipe"
        );
    }
    for (fmt, ext) in [("13", "json"), ("14", "xml")] {
        let rep = dir.join(format!("rep_{fmt}"));
        let ref_asn = dir.join(format!("ref_{fmt}.asn"));
        let ref_rep = dir.join(format!("ref_{fmt}"));
        let _ = run(
            fmt,
            &["-out", path(&ref_rep), "-out_pssm", path(&ref_asn)],
            None,
        );
        let expected_asn = std::fs::read(&ref_asn).unwrap();
        let expected_sub = std::fs::read(dir.join(format!("ref_{fmt}_1.{ext}"))).unwrap();
        let out = run(fmt, &["-out", path(&rep), "-out_pssm", path(&rep)], None);
        assert!(out.is_empty(), "outfmt {fmt} stdout");
        assert!(
            std::fs::read(&rep).unwrap() == expected_asn,
            "outfmt {fmt} rep holds PSSM"
        );
        assert!(
            std::fs::read(dir.join(format!("rep_{fmt}_1.{ext}"))).unwrap() == expected_sub,
            "outfmt {fmt} subreport"
        );
    }
}

// NCBI 2.17.0: deltablast saves the PSSM of its
// domain search before its search, when the version statement has reached the standard output. A
// pipe gets the version statement, the PSSM, then the rest of the report; the ASCII PSSM's 8 KiB
// buffer writes its first 32,773 bytes there and the last 607 after the report.
#[cfg(target_os = "linux")]
#[test]
fn deltablast_saves_a_pssm_into_the_standard_output_where_ncbi_does() {
    let (_base, dir, home) = scratch("delta_stdout");
    let run = |args: &[&str]| {
        let output = losat("deltablast", &home)
            .args(["-query", "tests/db_search/delta/q_serpin.faa"])
            .args(["-db", "tests/db_search/delta/dbs"])
            .args(["-rpsdb", "tests/db_search/delta/deltatest"])
            .args(args)
            .output()
            .expect("run LOSAT CLI");
        assert_eq!(
            output.status.code(),
            Some(0),
            "{args:?}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        output.stdout
    };
    let (asn_file, ascii_file) = (dir.join("p.asn"), dir.join("p.txt"));
    let report = run(&["-out_pssm", path(&asn_file)]);
    assert_eq!(run(&["-out_ascii_pssm", path(&ascii_file)]), report);
    let asn = std::fs::read(&asn_file).unwrap();
    let ascii = std::fs::read(&ascii_file).unwrap();
    assert_eq!(ascii.len(), 32773 + 607);
    let version = report
        .windows(3)
        .position(|window| window == b"\n\n\n")
        .expect("the version statement")
        + 3;
    assert!(
        run(&["-out_pssm", "/dev/stdout"])
            == [&report[..version], &asn, &report[version..]].concat()
    );
    assert!(
        run(&["-out_ascii_pssm", "/dev/stdout"])
            == [
                &report[..version],
                &ascii[..32773],
                &report[version..],
                &ascii[32773..]
            ]
            .concat()
    );
}

// NCBI 2.17.0 (q1b_gi.faa and a second record that the reader refuses,
// -out_ascii_pssm /dev/stderr): the ASCII PSSM's stream ends with NCBI's application object, after
// `Run`'s post of the second query's error (exit status 1), so standard error gets the post, then
// the first query's PSSM.
#[cfg(target_os = "linux")]
#[test]
fn the_ascii_pssm_comes_after_the_runs_error_post() {
    let (_base, dir, home) = scratch("ascii_after_post");
    let (query, report) = (dir.join("q.faa"), dir.join("report"));
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut fasta = std::fs::read(manifest.join("tests/fasta/psiblast/q1b_gi.faa")).unwrap();
    fasta.extend_from_slice(b">q2 bad\n1234567890\n");
    std::fs::write(&query, fasta).unwrap();
    let run = |ascii: &str| {
        let output = losat_psiblast(&home)
            .args(["-query", path(&query)])
            .args(["-subject", "tests/fasta/psiblast/q1_subj_ids.faa"])
            .args(["-num_threads", "1", "-save_pssm_after_last_round"])
            .args(["-outfmt", "6", "-out", path(&report)])
            .args(["-out_ascii_pssm", ascii])
            .output()
            .expect("run LOSAT CLI");
        assert_eq!(output.status.code(), Some(1), "{ascii}");
        output.stderr
    };
    let ascii_file = dir.join("p.txt");
    let post = run(path(&ascii_file));
    // NCBI's reader error in LOSAT's words (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12).
    assert!(
        post.starts_with(&losat::wording::losat_bytes(
            b"LOSAT query error: CFastaReader: Near line 4, "
        )),
        "{}",
        String::from_utf8_lossy(&post)
    );
    let ascii = std::fs::read(&ascii_file).unwrap();
    assert_eq!(ascii.len(), 6005);
    assert!(run("/dev/stderr") == [&post[..], &ascii].concat());
}

// NCBI 2.17.0 (the review of PS4a, S3; probes s3.file.6, s3.stdin.6, s3.stdin.trunc and
// s3.stdin.empty of `PS/tmp/fix4a`): `-in_pssm -` reads the PSSM from the standard input, as
// `CArg_InputFile` reads `-` (ncbiargs.cpp:717-721); the search gives the bytes of the run that names
// the file, and NCBI's errors name the file `-`.
#[test]
fn in_pssm_dash_reads_the_standard_input() {
    let (_base, _, home) = scratch("stdin");
    let pssm =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/db_search/db.ps.asn.rnd.6.asn");
    let run = |in_pssm: &str, stdin: std::process::Stdio| {
        let mut command = losat_psiblast(&home);
        command
            .args(["-in_pssm", in_pssm, "-db", "tests/db_search/paja"])
            .args(["-comp_based_stats", "0", "-evalue", "1000", "-outfmt", "6"])
            .args(["-num_threads", "1"])
            .stdin(stdin);
        command.output().expect("run LOSAT CLI")
    };
    let named = run(path(&pssm), std::process::Stdio::null());
    let piped = run("-", std::fs::File::open(&pssm).unwrap().into());
    assert_eq!(named.status.code(), Some(0));
    assert!(!named.stdout.is_empty());
    assert_eq!(
        (piped.status.code(), &piped.stdout, &piped.stderr),
        (named.status.code(), &named.stdout, &named.stderr)
    );
    let truncated = std::fs::read(&pssm).unwrap();
    let half = TempFile::new("losat_psiblast_pssm_stdin_cut", "cut.asn");
    std::fs::write(&half, &truncated[..truncated.len() / 2]).unwrap();
    let cut = run("-", std::fs::File::open(&half).unwrap().into());
    drop(half);
    assert_eq!(cut.status.code(), Some(1));
    assert_eq!(
        cut.stderr,
        b"LOSAT query/options error: Unrecognized format for PSSM in - (must be PssmWithParameters)\nPlease refer to the LOSAT user manual.\n"
    );
    let empty = run("-", std::process::Stdio::null());
    assert_eq!(empty.status.code(), Some(1));
    assert_eq!(
        empty.stderr,
        b"LOSAT query/options error: Unsupported format for PSSM\nPlease refer to the LOSAT user manual.\n"
    );
}

// Line PS, PS5a (DECISIONS 15; NCBI 2.17.0 step-1 cases f.bad.asn, f.bad.ascii; C1, C2): with more
// rounds the PSSM files are written between the rounds, the first at the start of round 2, after
// round 1's report. An `-out_pssm` file that cannot be written ends the run there with NCBI's
// serial-stream post, without round 2 and the epilog (NCBI: status 0; LOSAT: then `BLAST failed to
// write output`, status 6); an `-out_ascii_pssm` file that cannot be opened gets nothing, as NCBI's
// `ofstream`, and the run goes on to its end, which is then LOSAT's write failure (NCBI: status 0;
// Owner decisions RGCUT-1, 2026-12-04, and Q-WQA3=A, 2026-12-05).
#[cfg(target_os = "linux")]
#[test]
fn an_unwritable_pssm_file_stops_the_rounds_after_the_round_before() {
    let (_base, dir, home) = scratch("rounds");
    let run = |iterations: &str, args: &[&str]| {
        let mut command = losat_psiblast(&home);
        command
            .args(["-db", "tests/db_search/paja"])
            .args(["-query", "tests/fasta/psiblast/tk.faa"])
            .args([
                "-num_threads",
                "1",
                "-num_iterations",
                iterations,
                "-outfmt",
                "6",
            ])
            .args(args);
        command.output().expect("run LOSAT CLI")
    };
    let rounds = |args: &[&str]| run("3", args);
    let one_round = run("1", &[]);
    assert_eq!(one_round.status.code(), Some(0));
    let stopped = rounds(&["-out_pssm", "/dev/full"]);
    assert_eq!(stopped.status.code(), Some(6));
    assert_eq!(stopped.stdout, one_round.stdout);
    assert_eq!(stopped.stderr, write_failure("psiblast", 12105));
    let missing = dir.join("nodir").join("f.txt");
    let failed = rounds(&["-out_ascii_pssm", path(&missing)]);
    assert_eq!(failed.status.code(), Some(6));
    assert!(failed.stdout.ends_with(b"\nSearch has CONVERGED!\n"));
    assert_eq!(failed.stdout, rounds(&[]).stdout);
    assert!(failed.stderr.ends_with(b"BLAST failed to write output\n"));
    assert!(names(&dir).is_empty());
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:246-248 (cited at
// `algorithm::psiblast::in_pssm_files`): with `-in_pssm` the first `SavePssmToFile` writes the
// input PSSM before round 1, after the prolog (NCBI 2.17.0, `-in_pssm tk.asn -num_iterations 2
// -out_pssm nodir/f.asn -outfmt 0`, and with /dev/full: the prolog, then its serial-stream post,
// status 0). LOSAT writes the same prolog and post, then `BLAST failed to write output`, status 6;
// an `-out_ascii_pssm` file that cannot be opened gets nothing, and the run ends after its reports
// with LOSAT's write failure (NCBI: status 0; Owner decisions RGCUT-1, 2026-12-04, and Q-WQA3=A,
// 2026-12-05).
#[cfg(target_os = "linux")]
#[test]
fn an_unwritable_pssm_file_of_in_pssm_stops_before_round_1() {
    let (_base, dir, home) = scratch("in_pssm_rounds");
    let run = |outfmt: &str, args: &[&str]| {
        let mut command = losat_psiblast(&home);
        command
            .args(["-db", "tests/db_search/paja"])
            .args(["-in_pssm", "tests/fixtures/db_search/db.ps.asn.rnd.6.asn"])
            .args([
                "-num_threads",
                "1",
                "-num_iterations",
                "2",
                "-outfmt",
                outfmt,
            ])
            .args(args);
        command.output().expect("run LOSAT CLI")
    };
    let full = run("0", &[]);
    assert_eq!(full.status.code(), Some(0));
    let stopped = run("0", &["-out_pssm", "/dev/full"]);
    assert_eq!(stopped.status.code(), Some(6));
    let prolog_end = full
        .stdout
        .windows(6)
        .position(|window| window == b"Query=")
        .expect("a Query= line");
    let prolog = full.stdout[..prolog_end]
        .split(|&byte| byte == b'\n')
        .take_while(|line| !line.starts_with(b"Results from round"))
        .map(|line| line.len() + 1)
        .sum::<usize>();
    assert_eq!(stopped.stdout, full.stdout[..prolog]);
    assert_eq!(stopped.stderr, write_failure("psiblast", 12125));
    let tabular = run("6", &["-out_pssm", "/dev/full"]);
    assert_eq!(tabular.status.code(), Some(6));
    assert!(tabular.stdout.is_empty());
    assert_eq!(tabular.stderr, write_failure("psiblast", 12125));
    let missing = dir.join("nodir").join("f.txt");
    let failed = run("6", &["-out_ascii_pssm", path(&missing)]);
    assert_eq!(failed.status.code(), Some(6));
    assert_eq!(failed.stdout, run("6", &[]).stdout);
    assert!(failed.stderr.ends_with(b"BLAST failed to write output\n"));
    // The same with `/dev/full`, the report in XML2 and the search strategy on standard output
    // with it (the form of a row that the strategy fixtures held with NCBI's status 0).
    let strategy = [
        "-out_ascii_pssm",
        "/dev/full",
        "-export_search_strategy",
        "-",
    ];
    let failed = run("20", &strategy);
    assert_eq!(failed.status.code(), Some(6));
    assert_eq!(failed.stdout, run("20", &strategy[2..]).stdout);
    assert!(failed.stderr.ends_with(b"BLAST failed to write output\n"));
    assert!(names(&dir).is_empty());
}

// A PSSM that stops the run (here an `-out_pssm` file of the second query that cannot be opened, a
// folder: NCBI's post of the object stream's first write, then `BLAST failed to write output`,
// status 6) ends it with its own error, after the files of the queries before it, also where one
// of their `-out_ascii_pssm` files cannot be written: the run's own error is kept and written
// once, as a stop error comes first in the rounds. NCBI 2.17.0 (line WQA D48, 2026-12-05, these
// two commands): status 0, the same standard output, and the post at byte 4090, or 4088 with
// `-out_ascii_pssm`, which makes NCBI's PSSM hold its diagnostics (a different text).
#[cfg(target_os = "linux")]
#[test]
fn a_pssm_stop_keeps_its_error_after_a_failed_ascii_pssm_file() {
    let (_base, dir, home) = scratch("stop_ascii");
    std::fs::create_dir(dir.join("p.2")).unwrap();
    let out_pssm = dir.join("p");
    let run = |args: &[&str]| {
        let common = [
            "-save_each_pssm",
            "-outfmt",
            "6",
            "-out_pssm",
            path(&out_pssm),
        ];
        psiblast("two.faa", &[&common[..], args].concat(), &home)
    };
    let stopped = run(&[]);
    assert_eq!(stopped.status.code(), Some(6));
    assert_eq!(stopped.stderr, write_failure("psiblast", 4090));
    let missing = dir.join("nodir").join("a");
    let failed = run(&["-out_ascii_pssm", path(&missing)]);
    assert_eq!(failed.status.code(), Some(6));
    assert_eq!(failed.stdout, stopped.stdout);
    assert_eq!(failed.stderr, write_failure("psiblast", 4088));
    assert_eq!(names(&dir), ["p.1", "p.2"]);
}

// Owner decision RGCUT-1 (2026-12-04): a failed run ends with a status other than 0. NCBI writes
// an `-out_ascii_pssm` file through an `ofstream` that it never checks, so a file that cannot be
// written (`/dev/full`) or opened (a missing folder) gets nothing and NCBI's run ends with status
// 0 (NCBI 2.17.0, `-num_iterations 2 -out_ascii_pssm /dev/full`). LOSAT writes the same reports,
// then ends with its write failure (`BLAST failed to write output`, status 6), with the rounds'
// files (`rounds::RoundFiles`) and with the file of one round (`-save_pssm_after_last_round`,
// `pssm::PssmFiles::end`).
#[cfg(target_os = "linux")]
#[test]
fn a_failed_write_of_the_ascii_pssm_file_ends_with_the_write_failure() {
    let (_base, dir, home) = scratch("ascii_failure");
    let rounds = |args: &[&str]| {
        let mut command = losat_psiblast(&home);
        command
            .args(["-db", "tests/db_search/paja"])
            .args(["-query", "tests/fasta/psiblast/tk.faa"])
            .args(["-num_threads", "1", "-num_iterations", "2", "-outfmt", "7"])
            .args(args);
        command.output().expect("run LOSAT CLI")
    };
    let one_round = |args: &[&str]| psiblast("two.faa", &[args, &["-outfmt", "7"]].concat(), &home);
    let (written_file, missing) = (dir.join("p.txt"), dir.join("nodir").join("f.txt"));
    for (label, run) in [
        ("rounds", &rounds as &dyn Fn(&[&str]) -> Output),
        ("one round", &one_round),
    ] {
        let written = run(&["-out_ascii_pssm", path(&written_file)]);
        assert_eq!(written.status.code(), Some(0), "{label}");
        assert!(
            std::fs::metadata(&written_file).unwrap().len() > 0,
            "{label}"
        );
        std::fs::remove_file(&written_file).unwrap();
        for target in ["/dev/full", path(&missing)] {
            let failed = run(&["-out_ascii_pssm", target]);
            assert_eq!(failed.status.code(), Some(6), "{label} {target}");
            assert_eq!(failed.stdout, written.stdout, "{label} {target}");
            assert_eq!(
                failed.stderr,
                [written.stderr.as_slice(), b"BLAST failed to write output\n"].concat(),
                "{label} {target}"
            );
        }
        // The same with the reports in an `-out` file: the file has every report.
        let out = dir.join("out.txt");
        let failed = run(&["-out_ascii_pssm", "/dev/full", "-out", path(&out)]);
        assert_eq!(failed.status.code(), Some(6), "{label} -out");
        assert!(failed.stdout.is_empty(), "{label} -out");
        assert_eq!(std::fs::read(&out).unwrap(), written.stdout, "{label} -out");
        assert_eq!(
            failed.stderr,
            [written.stderr.as_slice(), b"BLAST failed to write output\n"].concat(),
            "{label} -out"
        );
        std::fs::remove_file(&out).unwrap();
    }
    assert!(names(&dir).is_empty());
}

// The same for deltablast (Owner decision RGCUT-1, 2026-12-04, and 「失敗時は exit 6 に直す」,
// 2026-12-05, Q-WQA3=A). Row db.dl.none.l2.6's query has no alignments in round 1, so its one
// ASCII PSSM is the domain search's: 2,986 bytes (NCBI 2.17.0's frozen `db.dl.none.l2.6.pssm`),
// which the stream's buffer holds to the run's end. On `/dev/full` the only write that fails is
// then the stream's deletion by the application object, after the run's report and posts
// (`pssm::PssmVersions::end`); a file in a missing folder fails at its open. NCBI 2.17.0 (line
// WQA D48, 2026-12-05, this command with `/dev/full` and with a missing folder): status 0, no post.
#[cfg(target_os = "linux")]
#[test]
fn a_failed_write_of_deltablasts_ascii_pssm_file_ends_with_the_write_failure() {
    let (_base, dir, home) = scratch("delta_ascii_failure");
    let run = |args: &[&str]| {
        losat("deltablast", &home)
            .args(["-query", "tests/db_search/delta/q_none.faa"])
            .args(["-db", "tests/db_search/delta/dbs"])
            .args(["-rpsdb", "tests/db_search/delta/deltatest"])
            .args(["-num_threads", "1", "-num_iterations", "2"])
            .args(["-save_pssm_after_last_round", "-outfmt", "6"])
            .args(args)
            .output()
            .expect("run LOSAT CLI")
    };
    let (written_file, missing) = (dir.join("p.txt"), dir.join("nodir").join("f.txt"));
    let written = run(&["-out_ascii_pssm", path(&written_file)]);
    assert_eq!(
        written.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&written.stderr)
    );
    assert_eq!(std::fs::metadata(&written_file).unwrap().len(), 2986);
    std::fs::remove_file(&written_file).unwrap();
    for target in ["/dev/full", path(&missing)] {
        let failed = run(&["-out_ascii_pssm", target]);
        assert_eq!(failed.status.code(), Some(6), "{target}");
        assert_eq!(failed.stdout, written.stdout, "{target}");
        assert_eq!(
            failed.stderr,
            [written.stderr.as_slice(), b"BLAST failed to write output\n"].concat(),
            "{target}"
        );
    }
    assert!(names(&dir).is_empty());
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:123-129
// psiblast's preliminary search of a valid query reads a database whose sequence file is
// missing: the reader's error reaches the application (no `CLocalBlast` catch), after the prolog,
// exit 2, with the file's absolute path (NCBI 2.17.0 from `LOSAT/` with this relative `-db`;
// probe `y.g.ps.tk.nopsq.0` of the PS5c review; line PS DECISIONS 31). The path depends on the
// checkout, so this is a test here rather than a frozen row (Unix paths).
#[cfg(unix)]
#[test]
fn a_missing_sequence_file_is_the_readers_database_error() {
    let (_base, _, home) = scratch("nopsq");
    let output = losat_psiblast(&home)
        .args(["-query", "tests/fasta/psiblast/tk.faa"])
        .args(["-db", "tests/db_search/arch_sprot_nopsq"])
        .args(["-outfmt", "0", "-num_threads", "1"])
        .output()
        .expect("run LOSAT CLI");
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert_eq!(output.status.code(), Some(2), "{stdout}");
    let psq = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/arch_sprot_nopsq.psq");
    assert_eq!(
        String::from_utf8_lossy(&output.stderr),
        format!(
            "LOSAT database error: Error: File ({}) not found.\n",
            psq.display()
        )
    );
    assert!(
        stdout.starts_with(concat!("PSIBLAST (LOSAT ", env!("CARGO_PKG_VERSION"), ")"))
            && stdout
                .ends_with("Database: arch_sprot\n           2 sequences; 279 total letters\n\n"),
        "{stdout}"
    );
}

// NCBI 2.17.0 (line RG item X7-1r, probe x71r ps.ox.save; rows db.x7.ps.ox.i1.save and
// db.x7.ps.o.i1.save): one round with -save_pssm_after_last_round saves each query's PSSM after
// its report. With qo, then qx, whose database copy lcl|Query_2 NCBI's scope finds as that query,
// LOSAT writes both reports and saves each query's PSSM in turn, as NCBI does: the file keeps the
// last, qx's, made from the found query's letters (line PS item PS-FQB; LOSAT refused qx's PSSM
// before).
#[test]
fn one_round_saves_the_pssm_of_the_query_before_a_found_query() {
    let (_base, dir, home) = scratch("x7r_ox");
    let file = dir.join("ox.pssm");
    let output = losat_psiblast(&home)
        .args([
            "-db",
            "tests/db_search/x7r/r4pexact2",
            "-query",
            "tests/db_search/x7r/r4qox.fa",
            "-num_iterations",
            "1",
            "-save_pssm_after_last_round",
            "-out_ascii_pssm",
            path(&file),
            "-outfmt",
            "6 qseqid sseqid evalue",
            "-num_threads",
            "1",
        ])
        .output()
        .unwrap();
    let frozen = |name: &str| {
        std::fs::read(
            Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/db_search")
                .join(name),
        )
        .unwrap()
    };
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(0), "{stderr}");
    assert_eq!(
        output.stdout,
        losat::wording::losat_output_bytes(&frozen("db.x7.ps.ox.i1.save.out")).into_owned()
    );
    assert_eq!(
        std::fs::read(&file).unwrap(),
        frozen("db.x7.ps.ox.i1.save.pssm")
    );
}

// NCBI 2.17.0 (line RG item X7-1r, probe x71r ps.xo.save; row db.x7.ps.xo.i1.save): with the
// found query first (qx, whose database copy lcl|Query_1 NCBI's scope finds as that query), then
// qo, LOSAT writes both reports and saves each query's PSSM in turn, qx's from the found query's
// letters, as NCBI does: the file keeps the last, qo's (line PS item PS-FQB; LOSAT refused qx's
// PSSM before and made no file).
#[test]
fn one_round_saves_the_pssms_where_the_first_query_is_found() {
    let (_base, dir, home) = scratch("x7r_xo");
    let file = dir.join("xo.pssm");
    let output = losat_psiblast(&home)
        .args([
            "-db",
            "tests/db_search/x7r/r3pexact",
            "-query",
            "tests/db_search/x7r/r4qxo.fa",
            "-num_iterations",
            "1",
            "-save_pssm_after_last_round",
            "-out_ascii_pssm",
            path(&file),
            "-outfmt",
            "6 qseqid sseqid evalue",
            "-num_threads",
            "1",
        ])
        .output()
        .unwrap();
    let frozen = std::fs::read(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/db_search/db.x7.ps.xo.i1.save.out"),
    )
    .unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(0), "{stderr}");
    assert_eq!(
        output.stdout,
        losat::wording::losat_output_bytes(&frozen).into_owned()
    );
    assert_eq!(
        std::fs::read(&file).unwrap(),
        std::fs::read(
            Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/db_search/db.x7.ps.xo.i1.save.pssm"),
        )
        .unwrap()
    );
}

/// The 2,023-byte PSSM of row db.ps15b.dlpost.last (`-in_pssm` of `ps9_xml_bin_dl_ctrl.asnb`,
/// two rounds, `-save_pssm_after_last_round`) into `-out_pssm` `target`, with `args`.
#[cfg(target_os = "linux")]
fn dlpost_last(target: &str, args: &[&str], home: &Path) -> Output {
    losat_psiblast(home)
        .args(["-db", "tests/db_search/paja"])
        .args(["-in_pssm", "tests/fixtures/pssm/ps9_xml_bin_dl_ctrl.asnb"])
        .args(["-save_pssm_after_last_round", "-evalue", "1e-200"])
        .args([
            "-num_iterations",
            "2",
            "-num_threads",
            "1",
            "-out_pssm",
            target,
        ])
        .args(args)
        .output()
        .expect("run LOSAT CLI")
}

/// NCBI 2.17.0's frozen standard error of the `-db` row `row_id` (tests/fixtures/db_search), as
/// NCBI wrote it.
#[cfg(target_os = "linux")]
fn ncbi_err(row_id: &str) -> Vec<u8> {
    std::fs::read(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join(format!("tests/fixtures/db_search/{row_id}.err")),
    )
    .unwrap()
}

// NCBI 2.17.0 (probe s.full of I-D48r, line WQA D48, 2026-12-06: row db.ps15b.dlpost.last's run
// with `-out_pssm /dev/full`; the same posts with `-outfmt 6`): a PSSM text that the file's buffer
// holds whole fails only at its object stream's `Close`. NCBI posts its chain of four errors at
// each of the run's two saves (round 1's of the input PSSM, before the search's warning, and the
// last round's) and the run goes on to its report's end with status 0; LOSAT's run goes on as
// NCBI's and ends after it with `BLAST failed to write output`, status 6 (Owner 「失敗時は exit 6
// に直す」, 2026-12-05, Q-WQA3=A).
#[cfg(target_os = "linux")]
#[test]
fn a_pssm_file_that_fails_only_at_its_close_gets_ncbis_posts_and_the_run_goes_on() {
    let (_base, _dir, home) = scratch("close");
    let err = ncbi_err("db.ps15b.dlpost.last");
    let chain: &[u8] = b"Error: (802.5) [psiblast] CObjectOStream: error at byte 2023: stack is empty: cannot close output stream
Error: (CIOException::eFlush) [psiblast] COStreamBuffer::Flush: failed
Error: (CSerialException::eIoError) [psiblast] byte 2023: cannot close output stream
Error: (802.4) [psiblast] Cannot close serializing output stream (CSerialException::eIoError) byte 2023: cannot close output stream
";
    let at = err
        .windows(b"Warning:".len())
        .position(|bytes| bytes == b"Warning:")
        .unwrap();
    let ncbi = [&err[..at], chain, &err[at..], chain].concat();
    let mut want = temp_support::expected_losat_bytes(ncbi);
    want.extend_from_slice(b"BLAST failed to write output\n");
    let output = dlpost_last("/dev/full", &[], &home);
    assert_eq!(
        output.status.code(),
        Some(6),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, ncbi_out("db.ps15b.dlpost.last"));
    assert_eq!(output.stderr, want);
    let tabular = dlpost_last("/dev/full", &["-outfmt", "6"], &home);
    assert_eq!(tabular.status.code(), Some(6));
    assert!(tabular.stdout.is_empty());
    assert_eq!(tabular.stderr, want);
}

// NCBI 2.17.0 (probes n.file, n.full, n.nodir of I-D48r, line WQA D48, 2026-12-06; row
// db.ptr.ps.b_descr_elem_null.asn): `-in_pssm` with an element stated as NULL in the query. NCBI's
// object stream throws at the element as round 1 writes the input PSSM's file; the flush of its
// throw is inside a handler that catches every exception and its `Close` does not throw again, so a
// file that fails there (`/dev/full`, a missing directory) changes nothing: the run ends with the
// throw's posts and status 255 alike, without a write fault.
#[cfg(target_os = "linux")]
#[test]
fn a_pssm_file_that_fails_at_ncbis_throw_ends_with_the_throw_alone() {
    let (_base, dir, home) = scratch("thrown");
    let want = temp_support::expected_losat_bytes(ncbi_err("db.ptr.ps.b_descr_elem_null.asn"));
    let (file, missing) = (dir.join("f.asn"), dir.join("nodir").join("p.asn"));
    for target in [path(&file), "/dev/full", path(&missing)] {
        let output = losat_psiblast(&home)
            .args(["-db", "tests/db_search/paja"])
            .args(["-in_pssm", "tests/fixtures/pssm/d3b_b_descr_elem_null.asnb"])
            .args(["-comp_based_stats", "0", "-evalue", "1000", "-outfmt", "6"])
            .args(["-num_threads", "1", "-out_pssm", target])
            .output()
            .expect("run LOSAT CLI");
        assert_eq!(
            output.status.code(),
            Some(255),
            "{target}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert!(output.stdout.is_empty(), "{target}");
        assert_eq!(output.stderr, want, "{target}");
    }
    assert_eq!(names(&dir), ["f.asn"]);
}

/// The file `name` of NCBI 2.17.0's frozen bytes (tests/fixtures/db_search), as NCBI wrote it.
#[cfg(target_os = "linux")]
fn ncbi_file(name: &str) -> Vec<u8> {
    std::fs::read(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/db_search")
            .join(name),
    )
    .unwrap()
}

/// `losat <program> -db tests/db_search/paja -in_pssm tests/fixtures/pssm/ps9_xml_dl_ovf.xml
/// -num_threads 1 <args>`: the XML PSSM whose delayed member's read fails (an INTEGER past Int4;
/// rows `db.xml.ps.dl_ovf.*`).
#[cfg(target_os = "linux")]
fn dl_ovf(args: &[&str], home: &Path) -> Output {
    losat_psiblast(home)
        .args(["-db", "tests/db_search/paja"])
        .args(["-in_pssm", "tests/fixtures/pssm/ps9_xml_dl_ovf.xml"])
        .args(["-num_threads", "1"])
        .args(args)
        .output()
        .expect("run LOSAT CLI")
}

// NCBI 2.17.0 (probes D.file, D.full, D.nodir, D.full11 of review r2, line WQA D48, 2026-12-06):
// `-out_pssm` of the XML PSSM whose delayed member's read fails. NCBI's object stream reads the
// member as round 1 writes the input PSSM's file and throws there; the throw unwinds the stream,
// whose `Close` flushes the 282 bytes before the member. A file that takes them keeps them; one
// that fails there gets the flush's posts (`/dev/full`: the chain of four errors, a missing
// folder: the write fault) before the exception's, and the run ends with status 255 alike
// (`-outfmt 11`: the error archive after the prolog). The file rows' standard error is that of
// row `db.xml.ps.dl_ovf.outpssm` (`-outfmt 6`), their standard output the prolog of row
// `db.xml.ps.dl_ovf.strat`: the same bytes.
#[cfg(target_os = "linux")]
#[test]
fn a_pssm_file_unwound_by_a_failed_read_gets_its_close_posts_before_the_exception() {
    let (_base, dir, home) = scratch("unwound");
    let (file, missing) = (dir.join("f.asn"), dir.join("nodir").join("p.asn"));
    let rows: [(&str, &[&str], &str, &str); 4] = [
        (
            path(&file),
            &[],
            "db.xml.ps.dl_ovf.strat",
            "db.xml.ps.dl_ovf.outpssm",
        ),
        (
            "/dev/full",
            &[],
            "db.xml.ps.dl_ovf.strat",
            "db.xml.ps.dl_ovf.outpssm.full",
        ),
        (
            path(&missing),
            &[],
            "db.xml.ps.dl_ovf.strat",
            "db.xml.ps.dl_ovf.outpssm.nodir",
        ),
        (
            "/dev/full",
            &["-outfmt", "11"],
            "db.xml.ps.dl_ovf.outpssm.full11",
            "db.xml.ps.dl_ovf.outpssm.full",
        ),
    ];
    for (target, args, out, err) in rows {
        let rounds = [
            "-comp_based_stats",
            "0",
            "-num_iterations",
            "1",
            "-out_pssm",
            target,
        ];
        let output = dl_ovf(&[&rounds[..], args].concat(), &home);
        assert_eq!(
            output.status.code(),
            Some(255),
            "{target} {args:?}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(output.stdout, ncbi_out(out), "{target} {args:?}");
        assert_eq!(
            output.stderr,
            temp_support::expected_losat_bytes(ncbi_err(err)),
            "{target} {args:?}"
        );
    }
    assert_eq!(
        std::fs::read(&file).unwrap(),
        ncbi_file("db.xml.ps.dl_ovf.outpssm.asn")
    );
    assert_eq!(names(&dir), ["f.asn"]);
}

// NCBI 2.17.0 (probes p.file, p.full of I-D48s2, p.full11 of I-D48t2, p.dang of I-D48u, line WQA
// D48, 2026-12-06): `-export_search_strategy` of the same PSSM. NCBI's object stream throws in the
// request's member (`SaveSearchStrategy`, psiblast_app.cpp:340) and its `Close` flushes the 420
// bytes before it (`/dev/full`: the chain of four errors); the run ends with the exception, status
// 255, before the rounds: no PSSM file is opened (`CAutoOutputFileReset::GetStream` in
// `SavePssmToFile`, blast_input_aux.cpp:50-66), so an `-out_pssm` that LOSAT refuses in a run that
// searches (a symbolic link to no file) stays as it was. Row p.file is row
// `db.xml.ps.dl_ovf.strat`; p.dang has its bytes.
#[cfg(target_os = "linux")]
#[test]
fn a_strategy_request_unwound_by_a_failed_read_ends_the_run_before_the_pssm_files() {
    let (_base, dir, home) = scratch("strat_unwound");
    let (file, again, link) = (dir.join("s.asn"), dir.join("s2.asn"), dir.join("dang"));
    std::os::unix::fs::symlink("nowhere/p.asn", &link).unwrap();
    let rows: [(&str, &[&str], &str, &str); 4] = [
        (
            path(&file),
            &[],
            "db.xml.ps.dl_ovf.strat",
            "db.xml.ps.dl_ovf.strat",
        ),
        (
            "/dev/full",
            &[],
            "db.xml.ps.dl_ovf.strat",
            "db.xml.ps.dl_ovf.strat.full",
        ),
        (
            "/dev/full",
            &["-outfmt", "11"],
            "db.xml.ps.dl_ovf.strat.full11",
            "db.xml.ps.dl_ovf.strat.full",
        ),
        (
            path(&again),
            &["-out_pssm", path(&link)],
            "db.xml.ps.dl_ovf.strat",
            "db.xml.ps.dl_ovf.strat",
        ),
    ];
    for (target, args, out, err) in rows {
        let output = dl_ovf(
            &[&["-export_search_strategy", target][..], args].concat(),
            &home,
        );
        assert_eq!(
            output.status.code(),
            Some(255),
            "{target} {args:?}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(output.stdout, ncbi_out(out), "{target} {args:?}");
        assert_eq!(
            output.stderr,
            temp_support::expected_losat_bytes(ncbi_err(err)),
            "{target} {args:?}"
        );
    }
    let request = ncbi_file("db.xml.ps.dl_ovf.strat.asn");
    assert_eq!(std::fs::read(&file).unwrap(), request);
    assert_eq!(std::fs::read(&again).unwrap(), request);
    assert_eq!(
        std::fs::read_link(&link).unwrap(),
        PathBuf::from("nowhere/p.asn")
    );
    assert_eq!(names(&dir), ["dang", "s.asn", "s2.asn"]);
}

// NCBI 2.17.0 (probes u2.a.s, u2.l.s, u2.m2.s, u2.m2.s11, u2.m2.s11n of I-D48u2, line WQA D48,
// 2026-12-06): `-export_search_strategy` of that PSSM with a round file or a round's archive that
// LOSAT refuses in a run that reaches round 1: `-out_ascii_pssm` of a PSSM whose
// informationContent comes without weightedResFreqsPerPos (`ps9_xml_dl_ovf_info.xml`) or whose
// query has the letter 0x1C, which NCBIstdaa lacks (`ps9_xml_dl_ovf_undef.xml`); `-out_pssm` and
// `-outfmt 11` of a PSSM of frequency ratios only (all 0: the engine takes the matrix's scores)
// without params.rpsdbparams (`ps9_xml_dl_ovf_ratios.xml`). NCBI 2.17.0 (probes u2.m.s, u2.m.s11
// of I-D48u2): the same with frequency ratios from which NCBI's PSSM engine makes no scaled scores
// (`ps9_xml_dl_ovf_unscaled.xml`), which LOSAT refuses where NCBI computes the scores, after the
// request (`StopError::Refused`). The request throws before round 1 and before the scores
// (`PsiSearch::writes_round_files`, `PsiSearch::searches`): every row has the bytes of row
// `db.xml.ps.dl_ovf.strat` (status 255, the request's 420 bytes, no round file), with `-outfmt 11`
// NCBI's error archive of tblastn's row `db.xml.tbn.dl_ovf.strat.file11` (the same bytes: the
// archive holds only the exception).
#[cfg(target_os = "linux")]
#[test]
fn a_strategy_request_that_throws_writes_no_round_file_that_losat_refuses_to_write_back() {
    let (_base, dir, home) = scratch("strat_no_round_files");
    let (file, ascii, asn) = (dir.join("s.asn"), dir.join("a.txt"), dir.join("p.asn"));
    let rows: [(&str, &[&str], Vec<u8>); 7] = [
        (
            "ps9_xml_dl_ovf_info.xml",
            &["-out_ascii_pssm", path(&ascii)],
            ncbi_out("db.xml.ps.dl_ovf.strat"),
        ),
        (
            "ps9_xml_dl_ovf_undef.xml",
            &["-out_ascii_pssm", path(&ascii)],
            ncbi_out("db.xml.ps.dl_ovf.strat"),
        ),
        (
            "ps9_xml_dl_ovf_ratios.xml",
            &["-out_pssm", path(&asn)],
            ncbi_out("db.xml.ps.dl_ovf.strat"),
        ),
        (
            "ps9_xml_dl_ovf_ratios.xml",
            &["-out_pssm", path(&asn), "-outfmt", "11"],
            temp_support::expected_losat_bytes(ncbi_file("db.xml.tbn.dl_ovf.strat.file11.out")),
        ),
        (
            "ps9_xml_dl_ovf_ratios.xml",
            &["-outfmt", "11"],
            temp_support::expected_losat_bytes(ncbi_file("db.xml.tbn.dl_ovf.strat.file11.out")),
        ),
        (
            "ps9_xml_dl_ovf_unscaled.xml",
            &["-out_pssm", path(&asn)],
            ncbi_out("db.xml.ps.dl_ovf.strat"),
        ),
        (
            "ps9_xml_dl_ovf_unscaled.xml",
            &["-out_pssm", path(&asn), "-outfmt", "11"],
            temp_support::expected_losat_bytes(ncbi_file("db.xml.tbn.dl_ovf.strat.file11.out")),
        ),
    ];
    for (pssm, args, out) in rows {
        std::fs::remove_file(&file).ok();
        let output = losat_psiblast(&home)
            .args(["-db", "tests/db_search/paja"])
            .arg("-in_pssm")
            .arg(Path::new("tests/fixtures/pssm").join(pssm))
            .args(["-num_threads", "1", "-export_search_strategy", path(&file)])
            .args(args)
            .output()
            .expect("run LOSAT CLI");
        assert_eq!(
            output.status.code(),
            Some(255),
            "{pssm} {args:?}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(output.stdout, out, "{pssm} {args:?}");
        assert_eq!(
            output.stderr,
            temp_support::expected_losat_bytes(ncbi_err("db.xml.ps.dl_ovf.strat")),
            "{pssm} {args:?}"
        );
        assert_eq!(
            std::fs::read(&file).unwrap(),
            ncbi_file("db.xml.ps.dl_ovf.strat.asn"),
            "{pssm} {args:?}"
        );
        assert_eq!(names(&dir), ["s.asn"], "{pssm} {args:?}");
    }
}

// NCBI 2.17.0 (probe mok.s of I-D48v, line WQA D48, 2026-12-07; capped at 60 s): the PSSM of
// `a_strategy_request_that_throws_writes_no_round_file_that_losat_refuses_to_write_back`'s rows
// `ps9_xml_dl_ovf_unscaled.xml` without the overflow (`ps9_xml_dl_id7_unscaled.xml`): NCBI writes
// the whole request, then does not finish (its PSSM engine makes no scaled scores of the
// frequency ratios). LOSAT writes NCBI's request (`db.xml.ps.dl_id7_unscaled.strat.asn`), then
// refuses the PSSM where NCBI computes the scores (`StopError::Refused`), after the outfmt 0
// prolog (the prolog of row `db.xml.ps.dl_ovf.strat`), status 1.
#[cfg(target_os = "linux")]
#[test]
fn a_pssm_without_scaled_scores_is_refused_after_the_request_ncbi_writes() {
    let (_base, dir, home) = scratch("strat_unscaled");
    let file = dir.join("s.asn");
    let output = losat_psiblast(&home)
        .args(["-db", "tests/db_search/paja"])
        .args([
            "-in_pssm",
            "tests/fixtures/pssm/ps9_xml_dl_id7_unscaled.xml",
        ])
        .args(["-num_threads", "1", "-export_search_strategy", path(&file)])
        .output()
        .expect("run LOSAT CLI");
    assert_eq!(
        output.status.code(),
        Some(1),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, ncbi_out("db.xml.ps.dl_ovf.strat"));
    assert_eq!(
        String::from_utf8_lossy(&output.stderr),
        "Error: a PSSM of frequency ratios from which NCBI's PSSM engine makes no scaled scores (NCBI BLAST+ 2.17.0 does not finish or stops with an error) is not supported by LOSAT's PSIBLAST\n"
    );
    assert_eq!(
        std::fs::read(&file).unwrap(),
        ncbi_file("db.xml.ps.dl_id7_unscaled.strat.asn")
    );
    assert_eq!(names(&dir), ["s.asn"]);
}

// NCBI 2.17.0 (probe B.full11 of I-D48u, line WQA D48, 2026-12-06: the row of
// `a_pssm_file_that_fails_only_at_its_close_gets_ncbis_posts_and_the_run_goes_on` with `-outfmt
// 11`, run from `LOSAT/` with the test's paths, which the archive's request holds): the archive
// holds each post of the two chains as one message. LOSAT's run ends as the command line's, with
// `BLAST failed to write output` after NCBI's posts and as the archive's last message, status 6
// (Owner 「失敗時は exit 6 に直す」, 2026-12-05, Q-WQA3=A).
#[cfg(target_os = "linux")]
#[test]
fn a_pssm_file_that_fails_only_at_its_close_puts_ncbis_posts_in_the_archive() {
    let (_base, _dir, home) = scratch("close11");
    let output = dlpost_last("/dev/full", &["-outfmt", "11"], &home);
    assert_eq!(
        output.status.code(),
        Some(6),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let archive = ncbi_out("db.ps15b.dlpost.last.full11");
    let end: &[u8] = b"    }\n  }\n}\n";
    assert!(archive.ends_with(end));
    let want = [
        &archive[..archive.len() - end.len()],
        b"    },\n    {\n      code 2,\n      message \"BLAST failed to write output\"\n    }\n  }\n}\n",
    ]
    .concat();
    assert_eq!(output.stdout, want);
    let mut want = temp_support::expected_losat_bytes(ncbi_err("db.ps15b.dlpost.last.full11"));
    want.extend_from_slice(b"BLAST failed to write output\n");
    assert_eq!(output.stderr, want);
}

// NCBI 2.17.0 (probes L.file, L.full, L.nodir, L.sfile, L.sfull of review r2, line WQA D48,
// 2026-12-06): `-in_pssm` of a PSSM whose query has a 12,000-letter title before an element stated
// as NULL. NCBI's object stream writes its buffer out before it reaches the element: a file that
// fails there (`/dev/full` at byte 12,128; a folder that is missing at byte 4,096, where the file
// is first written) gets the write fault, and NCBI's run ends without the element's exception,
// status 0 (LOSAT's: then `BLAST failed to write output`, status 6, RGCUT-1); a file that takes
// the bytes gets them up to the element and the run ends with the exception, status 255. The
// `-out_pssm` and `-export_search_strategy` files alike.
#[cfg(target_os = "linux")]
#[test]
fn a_pssm_text_that_fails_before_its_null_element_ends_with_the_write_fault() {
    use std::io::Read;
    let (base, dir, home) = scratch("long_null");
    let pssm = base.join("d3b_descr_long_title_null.asn");
    let mut text = Vec::new();
    flate2::read::GzDecoder::new(
        std::fs::File::open(
            Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/pssm/d3b_descr_long_title_null.asn.gz"),
        )
        .unwrap(),
    )
    .read_to_end(&mut text)
    .unwrap();
    std::fs::write(&pssm, text).unwrap();
    let (file, missing, strategy) = (
        dir.join("f.asn"),
        dir.join("nodir").join("p.asn"),
        dir.join("s.asn"),
    );
    let rows = [
        ("-out_pssm", path(&file), "file", 255),
        ("-out_pssm", "/dev/full", "full", 6),
        ("-out_pssm", path(&missing), "nodir", 6),
        ("-export_search_strategy", path(&strategy), "strat", 255),
        ("-export_search_strategy", "/dev/full", "full", 6),
    ];
    for (option, target, row, rc) in rows {
        let output = losat_psiblast(&home)
            .args(["-db", "tests/db_search/paja", "-in_pssm", path(&pssm)])
            .args(["-comp_based_stats", "0", "-evalue", "1000", "-outfmt", "6"])
            .args(["-num_threads", "1", option, target])
            .output()
            .expect("run LOSAT CLI");
        assert_eq!(
            output.status.code(),
            Some(rc),
            "{option} {target}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert!(output.stdout.is_empty(), "{option} {target}");
        let mut want = temp_support::expected_losat_bytes(ncbi_err(&format!(
            "db.ptr.ps.descr_long_title_null.{row}"
        )));
        if rc == 6 {
            want.extend_from_slice(b"BLAST failed to write output\n");
        }
        assert_eq!(output.stderr, want, "{option} {target}");
    }
    assert_eq!(
        std::fs::read(&file).unwrap(),
        ncbi_file("db.ptr.ps.descr_long_title_null.file.asn")
    );
    assert_eq!(
        std::fs::read(&strategy).unwrap(),
        ncbi_file("db.ptr.ps.descr_long_title_null.strat.asn")
    );
    assert_eq!(names(&dir), ["f.asn", "s.asn"]);
}

/// The XML PSSM `tests/fixtures/pssm/<base>` with each `(from, to)` of `edits` made (each `from`
/// once in it), written into `dir` as `name`: the inputs of the probes of B-D48b2 (line WQA D48,
/// 2026-12-07; `fix-d48/probe-d48b2/mkin.sh` makes the same bytes).
#[cfg(target_os = "linux")]
fn pssm_variant(dir: &Path, name: &str, base: &str, edits: &[(&str, &str)]) -> PathBuf {
    let mut text = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/pssm")
            .join(base),
    )
    .unwrap();
    for (from, to) in edits {
        assert_eq!(text.matches(from).count(), 1, "{base}: {from}");
        text = text.replace(from, to);
    }
    std::fs::create_dir_all(dir).unwrap();
    let file = dir.join(name);
    std::fs::write(&file, text).unwrap();
    file
}

/// One score of 40000 (outside BLAST_SCORE_MIN..BLAST_SCORE_MAX), a query Seq-inst of repr
/// `virtual`, a query Seq-inst of length 0, a GenBank query Seq-id without an accession or a name,
/// a query without its title whose annotations hold a `prot` feature (`om/` x02's), a nucleotide
/// query (mol `dna`), its Seq-data in iupacna, and no Seq-data: the edits of the B-D48b2 probes;
/// a Seq-inst of repr `seg` or `other`, a query of mol `other`, its Seq-data in ncbi2na, ncbi4na,
/// ncbi8na, ncbipna, ncbi8aa, ncbipaa or gap, and the Person-id of `ps9_xml_dl_base.xml` (a
/// string, which NCBI's request writes whole): the edits of the probes of I-D48w6a and I-D48w6a2
/// (`fix-d48/probe-d48w6a/probe-w6a.sh` and `fix-d48/probe-d48w6a2/probe-w6a2.sh` make the same
/// bytes).
#[cfg(target_os = "linux")]
mod b2 {
    pub const SCORE_40000: (&str, &str) = (
        "<PssmFinalData_scores_E>6</PssmFinalData_scores_E>",
        "<PssmFinalData_scores_E>40000</PssmFinalData_scores_E>",
    );
    pub const VIRTUAL: (&str, &str) = (
        "<Seq-inst_repr value=\"raw\"/>",
        "<Seq-inst_repr value=\"virtual\"/>",
    );
    pub const LENGTH_0: (&str, &str) = (
        "<Seq-inst_length>1</Seq-inst_length>",
        "<Seq-inst_length>0</Seq-inst_length>",
    );
    pub const GENBANK_EMPTY: (&str, &str) = (
        "<Seq-id_local>\n                    <Object-id>\n                      <Object-id_str>Query_1</Object-id_str>\n                    </Object-id>\n                  </Seq-id_local>",
        "<Seq-id_genbank><Textseq-id/></Seq-id_genbank>",
    );
    pub const NO_TITLE: (&str, &str) = (
        "\n                  <Seqdesc>\n                    <Seqdesc_title>rnd random</Seqdesc_title>\n                  </Seqdesc>",
        "",
    );
    pub const PROT_FEATURE: (&str, &str) = (
        "</Bioseq_inst>",
        "</Bioseq_inst>\n              <Bioseq_annot><Seq-annot><Seq-annot_data><Seq-annot_data_ftable><Seq-feat><Seq-feat_data><SeqFeatData><SeqFeatData_prot><Prot-ref><Prot-ref_name><Prot-ref_name_E>myprot</Prot-ref_name_E></Prot-ref_name></Prot-ref></SeqFeatData_prot></SeqFeatData></Seq-feat_data><Seq-feat_location><Seq-loc><Seq-loc_whole><Seq-id><Seq-id_local><Object-id><Object-id_str>Query_1</Object-id_str></Object-id></Seq-id_local></Seq-id></Seq-loc_whole></Seq-loc></Seq-feat_location></Seq-feat></Seq-annot_data_ftable></Seq-annot_data></Seq-annot></Bioseq_annot>",
    );
    pub const DNA: (&str, &str) = (
        "<Seq-inst_mol value=\"aa\"/>",
        "<Seq-inst_mol value=\"dna\"/>",
    );
    pub const IUPACNA: (&str, &str) = (
        "<Seq-data_ncbistdaa>\n                        <NCBIstdaa>0C</NCBIstdaa>\n                      </Seq-data_ncbistdaa>",
        "<Seq-data_iupacna>\n                        <IUPACna>A</IUPACna>\n                      </Seq-data_iupacna>",
    );
    pub const NO_DATA: (&str, &str) = (
        "                  <Seq-inst_seq-data>\n                    <Seq-data>\n                      <Seq-data_ncbistdaa>\n                        <NCBIstdaa>0C</NCBIstdaa>\n                      </Seq-data_ncbistdaa>\n                    </Seq-data>\n                  </Seq-inst_seq-data>\n",
        "",
    );
    pub const SEG: (&str, &str) = (
        "<Seq-inst_repr value=\"raw\"/>",
        "<Seq-inst_repr value=\"seg\"/>",
    );
    pub const REPR_OTHER: (&str, &str) = (
        "<Seq-inst_repr value=\"raw\"/>",
        "<Seq-inst_repr value=\"other\"/>",
    );
    pub const MOL_OTHER: (&str, &str) = (
        "<Seq-inst_mol value=\"aa\"/>",
        "<Seq-inst_mol value=\"other\"/>",
    );
    pub const NCBI2NA: (&str, &str) = (
        "<Seq-data_ncbistdaa>\n                        <NCBIstdaa>0C</NCBIstdaa>\n                      </Seq-data_ncbistdaa>",
        "<Seq-data_ncbi2na>\n                        <NCBI2na>00</NCBI2na>\n                      </Seq-data_ncbi2na>",
    );
    pub const NCBI4NA: (&str, &str) = (
        "<Seq-data_ncbistdaa>\n                        <NCBIstdaa>0C</NCBIstdaa>\n                      </Seq-data_ncbistdaa>",
        "<Seq-data_ncbi4na>\n                        <NCBI4na>10</NCBI4na>\n                      </Seq-data_ncbi4na>",
    );
    pub const NCBI8NA: (&str, &str) = (
        "<Seq-data_ncbistdaa>\n                        <NCBIstdaa>0C</NCBIstdaa>\n                      </Seq-data_ncbistdaa>",
        "<Seq-data_ncbi8na>\n                        <NCBI8na>01</NCBI8na>\n                      </Seq-data_ncbi8na>",
    );
    pub const NCBIPNA: (&str, &str) = (
        "<Seq-data_ncbistdaa>\n                        <NCBIstdaa>0C</NCBIstdaa>\n                      </Seq-data_ncbistdaa>",
        "<Seq-data_ncbipna>\n                        <NCBIpna>00000000000000000000000000000000000000000000000000000000000000</NCBIpna>\n                      </Seq-data_ncbipna>",
    );
    pub const NCBI8AA: (&str, &str) = (
        "<Seq-data_ncbistdaa>\n                        <NCBIstdaa>0C</NCBIstdaa>\n                      </Seq-data_ncbistdaa>",
        "<Seq-data_ncbi8aa>\n                        <NCBI8aa>0C</NCBI8aa>\n                      </Seq-data_ncbi8aa>",
    );
    pub const NCBIPAA: (&str, &str) = (
        "<Seq-data_ncbistdaa>\n                        <NCBIstdaa>0C</NCBIstdaa>\n                      </Seq-data_ncbistdaa>",
        "<Seq-data_ncbipaa>\n                        <NCBIpaa>000000000000000000000000000000000000000000000000000000000000</NCBIpaa>\n                      </Seq-data_ncbipaa>",
    );
    pub const GAP: (&str, &str) = (
        concat!("                      ", "<Seq-data_ncbistdaa>\n                        <NCBIstdaa>0C</NCBIstdaa>\n                      </Seq-data_ncbistdaa>"),
        "<Seq-data_gap><Seq-gap><Seq-gap_type value=\"unknown\"/></Seq-gap></Seq-data_gap>",
    );
    pub const PERSON_STR: (&str, &str) = (
        "<Person-id_dbtag><Dbtag><Dbtag_db>x</Dbtag_db><Dbtag_tag><Object-id><Object-id_id>99999999999</Object-id_id></Object-id></Dbtag_tag></Dbtag></Person-id_dbtag>",
        "<Person-id_str>x</Person-id_str>",
    );
}

// NCBI 2.17.0 (probes a.T, b13.T, b14.R, b10.T, d22.T of B-D48b2, line WQA D48, 2026-12-07; review
// r3 rows (a), (b), (d)): `-export_search_strategy s.asn -out_pssm p.asn -out_ascii_pssm a.txt` of
// the PSSM whose request NCBI's stream throws in (`ps9_xml_dl_ovf.xml`, `ps9_xml_dl_ovf_ratios.xml`)
// with a value that NCBI's query set-up stops at (a Seq-inst of repr `virtual`) or that LOSAT
// refuses after the request or after round 1's files (a score outside
// BLAST_SCORE_MIN..BLAST_SCORE_MAX, a Seq-inst length 0 of a PSSM of frequency ratios only, a
// GenBank Seq-id without an accession or a name) or in the
// XML report (a query without a title whose annotations hold a feature, `-outfmt 5`): the request
// throws first and the run ends with NCBI's exception, status 255, after the prolog (none for
// `-outfmt 5`) and the request's bytes before the throw, with no round file.
#[cfg(target_os = "linux")]
#[test]
fn a_refused_query_value_ends_with_ncbis_exception_where_the_request_throws() {
    let (base, dir, home) = scratch("b2_throws");
    let inputs = base.join("in");
    let (file, asn, ascii) = (dir.join("s.asn"), dir.join("p.asn"), dir.join("a.txt"));
    let prolog = ncbi_out("db.xml.ps.dl_ovf.strat");
    type Row<'a> = (
        &'a str,
        &'a str,
        &'a [(&'a str, &'a str)],
        &'a [&'a str],
        &'a [u8],
        &'a str,
    );
    let rows: [Row<'_>; 5] = [
        (
            "s40.xml",
            "ps9_xml_dl_ovf.xml",
            &[b2::SCORE_40000],
            &[],
            &prolog,
            "db.xml.ps.dl_ovf.strat.asn",
        ),
        (
            "virtual.xml",
            "ps9_xml_dl_ovf.xml",
            &[b2::VIRTUAL],
            &[],
            &prolog,
            "db.xml.ps.dl_ovf.strat.asn",
        ),
        (
            "length0.xml",
            "ps9_xml_dl_ovf_ratios.xml",
            &[b2::LENGTH_0],
            &[],
            &prolog,
            "db.xml.ps.dl_ovf.strat.asn",
        ),
        (
            "gb.xml",
            "ps9_xml_dl_ovf.xml",
            &[b2::GENBANK_EMPTY],
            &[],
            &prolog,
            "db.xml.ps.b2_gb.strat.asn",
        ),
        (
            "annot.xml",
            "ps9_xml_dl_ovf.xml",
            &[b2::NO_TITLE, b2::PROT_FEATURE],
            &["-outfmt", "5"],
            b"",
            "db.xml.ps.b2_annot.strat.asn",
        ),
    ];
    for (name, pssm, edits, args, out, request) in rows {
        let input = pssm_variant(&inputs, name, pssm, edits);
        std::fs::remove_file(&file).ok();
        let output = losat_psiblast(&home)
            .args(["-db", "tests/db_search/paja", "-in_pssm", path(&input)])
            .args(["-num_threads", "1", "-export_search_strategy", path(&file)])
            .args(["-out_pssm", path(&asn), "-out_ascii_pssm", path(&ascii)])
            .args(args)
            .output()
            .expect("run LOSAT CLI");
        assert_eq!(
            output.status.code(),
            Some(255),
            "{name}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(output.stdout, out, "{name}");
        assert_eq!(
            output.stderr,
            temp_support::expected_losat_bytes(ncbi_err("db.xml.ps.dl_ovf.strat")),
            "{name}"
        );
        assert_eq!(std::fs::read(&file).unwrap(), ncbi_file(request), "{name}");
        assert_eq!(names(&dir), ["s.asn"], "{name}");
    }
}

// NCBI 2.17.0 (probes m1.na.asn, m1.nodata.asn, m1.std.asn, m1.std.ascii of B-D48b2, line WQA D48,
// 2026-12-07; review r3 M1, row (f)): a nucleotide query (Seq-inst mol `dna`) of a PSSM with
// scores, its Seq-data in ncbistdaa, in iupacna or absent. `CPsiBlastImpl` reads no query value of
// a PSSM with scores (psiblast_impl.cpp:59-68), so NCBI writes the request and round 1's
// `-out_pssm` (and `-out_ascii_pssm`, whose letters ncbistdaa gives), then its query set-up stops
// the run with the engine error, status 3 (blast_setup_cxx.cpp:485-652).
#[cfg(target_os = "linux")]
#[test]
fn a_nucleotide_pssm_query_writes_round_1s_files_before_ncbis_set_up_error() {
    let (base, dir, home) = scratch("b2_dna");
    let inputs = base.join("in");
    let (file, asn, ascii) = (dir.join("s.asn"), dir.join("p.asn"), dir.join("a.txt"));
    let rows: [(&str, &[(&str, &str)], bool); 4] = [
        ("na", &[b2::DNA, b2::IUPACNA], false),
        ("nodata", &[b2::DNA, b2::NO_DATA], false),
        ("std", &[b2::DNA], false),
        ("std", &[b2::DNA], true),
    ];
    for (name, edits, with_ascii) in rows {
        let input = pssm_variant(
            &inputs,
            &format!("{name}.xml"),
            "ps9_xml_dl_base.xml",
            edits,
        );
        for stale in [&file, &asn, &ascii] {
            std::fs::remove_file(stale).ok();
        }
        let mut command = losat_psiblast(&home);
        command
            .args(["-db", "tests/db_search/paja", "-in_pssm", path(&input)])
            .args(["-num_threads", "1", "-export_search_strategy", path(&file)])
            .args(["-out_pssm", path(&asn)]);
        if with_ascii {
            command.args(["-out_ascii_pssm", path(&ascii)]);
        }
        let output = command.output().expect("run LOSAT CLI");
        assert_eq!(
            output.status.code(),
            Some(3),
            "{name} {with_ascii}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(output.stdout, ncbi_out("db.xml.ps.dl_ovf.strat"), "{name}");
        assert_eq!(
            output.stderr,
            temp_support::expected_losat_bytes(ncbi_file("db.xml.ps.b2_m1.err")),
            "{name} {with_ascii}"
        );
        assert_eq!(
            std::fs::read(&file).unwrap(),
            ncbi_file(&format!("db.xml.ps.b2_m1_{name}.strat.asn")),
            "{name} {with_ascii}"
        );
        assert_eq!(
            std::fs::read(&asn).unwrap(),
            ncbi_file(&format!("db.xml.ps.b2_m1_{name}.outpssm.asn")),
            "{name} {with_ascii}"
        );
        if with_ascii {
            assert_eq!(
                std::fs::read(&ascii).unwrap(),
                ncbi_file("db.xml.ps.b2_base.outascii.txt")
            );
            assert_eq!(names(&dir), ["a.txt", "p.asn", "s.asn"]);
        } else {
            assert_eq!(names(&dir), ["p.asn", "s.asn"], "{name}");
        }
    }
}

// NCBI 2.17.0 (probes w5.virtual.asn, w5.virtual.ascii, m1.virtual.asn, m1.virtual.ascii and
// w5.na.asn of B-D48b2, rows w.* of I-D48w6a and I-D48w6a2, line WQA D48, 2026-12-07; DECISIONS 157
// (a)): the query set-up's errors of a PSSM with scores (`ps9_xml_dl_base.xml`), in NCBI's order
// (bioseq_extract_data_priv.cpp:78-126, 310-328, 419-447): a Seq-inst `repr` other than `raw`
// (virtual, seg, other; before the molecule of a `dna` query), then a Seq-inst without Seq-data,
// then letters in a nucleotide coding (iupacna, ncbi2na, ncbi4na; mol `aa` or `other`) or in a
// coding that NCBI's query source does not convert (ncbi8na, ncbipna, ncbi8aa, ncbipaa, gap; its
// message names NCBI's C++ constructor: LOSAT's words name the query's Seq-data). `CPsiBlastImpl`
// reads no query value of a PSSM with scores, so NCBI writes the request and round 1's
// `-out_pssm` (and `-out_ascii_pssm`, whose letters ncbistdaa gives, or ncbi8aa's codes: probe
// wa.8aa of I-D48w6b1), then its query set-up stops the run with the engine error, status 3.
#[cfg(target_os = "linux")]
#[test]
fn ncbis_query_set_up_error_comes_after_round_1s_files_of_a_pssm_with_scores() {
    let (base, dir, home) = scratch("w6a_scores");
    let inputs = base.join("in");
    let (file, asn, ascii) = (dir.join("s.asn"), dir.join("p.asn"), dir.join("a.txt"));
    // The row, its edits, NCBI's standard error, NCBI's request and round 1's PSSM when frozen,
    // and `-out_ascii_pssm`.
    type Row = (
        &'static str,
        &'static [(&'static str, &'static str)],
        &'static str,
        Option<&'static str>,
        bool,
    );
    let rows: [Row; 17] = [
        (
            "w5_virtual",
            &[b2::VIRTUAL],
            "b2_virtual",
            Some("b2_w5_virtual"),
            false,
        ),
        (
            "w5_virtual",
            &[b2::VIRTUAL],
            "b2_virtual",
            Some("b2_w5_virtual"),
            true,
        ),
        (
            "m1_virtual",
            &[b2::DNA, b2::VIRTUAL],
            "b2_virtual",
            Some("b2_m1_virtual"),
            false,
        ),
        (
            "m1_virtual",
            &[b2::DNA, b2::VIRTUAL],
            "b2_virtual",
            Some("b2_m1_virtual"),
            true,
        ),
        ("seg", &[b2::SEG], "w6a_seg", None, false),
        ("rother", &[b2::REPR_OTHER], "w6a_rother", None, false),
        ("nodata", &[b2::NO_DATA], "w6a_nodata", None, false),
        (
            "w5_na",
            &[b2::IUPACNA],
            "b2_conversion",
            Some("b2_w5_na"),
            false,
        ),
        ("n2na", &[b2::NCBI2NA], "b2_conversion", None, false),
        ("n4na", &[b2::NCBI4NA], "b2_conversion", None, false),
        (
            "molother_na",
            &[b2::MOL_OTHER, b2::IUPACNA],
            "b2_conversion",
            None,
            false,
        ),
        ("8na", &[b2::NCBI8NA], "w6a2_8na", None, false),
        ("pna", &[b2::NCBIPNA], "w6a2_pna", None, false),
        ("8aa", &[b2::NCBI8AA], "w6a2_8aa", None, false),
        ("8aa", &[b2::NCBI8AA], "w6a2_8aa", Some("w6b1_8aa"), true),
        ("paa", &[b2::NCBIPAA], "w6a2_paa", None, false),
        ("gap", &[b2::GAP], "w6a2_gap", None, false),
    ];
    for (name, edits, err, frozen, with_ascii) in rows {
        let input = pssm_variant(
            &inputs,
            &format!("{name}.xml"),
            "ps9_xml_dl_base.xml",
            edits,
        );
        for stale in [&file, &asn, &ascii] {
            std::fs::remove_file(stale).ok();
        }
        let mut command = losat_psiblast(&home);
        command
            .args(["-db", "tests/db_search/paja", "-in_pssm", path(&input)])
            .args(["-num_threads", "1", "-export_search_strategy", path(&file)])
            .args(["-out_pssm", path(&asn)]);
        if with_ascii {
            command.args(["-out_ascii_pssm", path(&ascii)]);
        }
        let output = command.output().expect("run LOSAT CLI");
        assert_eq!(
            output.status.code(),
            Some(3),
            "{name} {with_ascii}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(output.stdout, ncbi_out("db.xml.ps.dl_ovf.strat"), "{name}");
        assert_eq!(
            output.stderr,
            temp_support::expected_losat_bytes(ncbi_file(&format!("db.xml.ps.{err}.err"))),
            "{name} {with_ascii}"
        );
        if let Some(frozen) = frozen {
            assert_eq!(
                std::fs::read(&file).unwrap(),
                ncbi_file(&format!("db.xml.ps.{frozen}.strat.asn")),
                "{name} {with_ascii}"
            );
            assert_eq!(
                std::fs::read(&asn).unwrap(),
                ncbi_file(&format!("db.xml.ps.{frozen}.outpssm.asn")),
                "{name} {with_ascii}"
            );
        }
        if with_ascii {
            assert_eq!(
                std::fs::read(&ascii).unwrap(),
                ncbi_file("db.xml.ps.b2_base.outascii.txt"),
                "{name}"
            );
            assert_eq!(names(&dir), ["a.txt", "p.asn", "s.asn"], "{name}");
        } else {
            assert_eq!(names(&dir), ["p.asn", "s.asn"], "{name}");
        }
    }
}

// NCBI 2.17.0 (probes r.virtual, r.na and r.nodata of I-D48w6a and r.8aa of I-D48w6a2, line WQA
// D48, 2026-12-07; DECISIONS 157 (a)): the same set-up errors of a PSSM of frequency ratios only
// (`ps9_xml_dl_ovf_ratios.xml` with a Person-id that NCBI's request writes whole), whose PSSM
// engine sets the query up before round 1 (`CPsiBlastImpl`'s constructor:
// `PsiBlastComputePssmScores` -> `MakeLocalQueryData`): NCBI writes the request alone, no round
// file, and ends with the engine error, status 3.
#[cfg(target_os = "linux")]
#[test]
fn ncbis_query_set_up_error_ends_a_pssm_of_frequency_ratios_before_round_1s_files() {
    let (base, dir, home) = scratch("w6a_ratios");
    let inputs = base.join("in");
    let (file, asn, ascii) = (dir.join("s.asn"), dir.join("p.asn"), dir.join("a.txt"));
    let rows: [(&str, (&str, &str), &str); 4] = [
        ("virtual", b2::VIRTUAL, "b2_virtual"),
        ("na", b2::IUPACNA, "b2_conversion"),
        ("nodata", b2::NO_DATA, "w6a_nodata"),
        ("8aa", b2::NCBI8AA, "w6a2_8aa"),
    ];
    for (name, edit, err) in rows {
        let input = pssm_variant(
            &inputs,
            &format!("rw_{name}.xml"),
            "ps9_xml_dl_ovf_ratios.xml",
            &[b2::PERSON_STR, edit],
        );
        std::fs::remove_file(&file).ok();
        let output = losat_psiblast(&home)
            .args(["-db", "tests/db_search/paja", "-in_pssm", path(&input)])
            .args(["-num_threads", "1", "-export_search_strategy", path(&file)])
            .args(["-out_pssm", path(&asn), "-out_ascii_pssm", path(&ascii)])
            .output()
            .expect("run LOSAT CLI");
        assert_eq!(
            output.status.code(),
            Some(3),
            "{name}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(output.stdout, ncbi_out("db.xml.ps.dl_ovf.strat"), "{name}");
        assert_eq!(
            output.stderr,
            temp_support::expected_losat_bytes(ncbi_file(&format!("db.xml.ps.{err}.err"))),
            "{name}"
        );
        assert_eq!(names(&dir), ["s.asn"], "{name}");
    }
}

// NCBI 2.17.0 (probes a.W, b10.W, g.pfull, g.afull of B-D48b2, line WQA D48, 2026-12-07; review r3
// rows (a), (b), (g)): the twins of the first two rows of
// `a_refused_query_value_ends_with_ncbis_exception_where_the_request_throws` whose request NCBI
// writes whole (`ps9_xml_dl_base.xml`, one score 40000 or a GenBank Seq-id without an accession or
// a name). NCBI writes the request and round 1's `-out_pssm` and `-out_ascii_pssm`, then searches
// (status 0; the Seq-id: "Failed to resolve SeqId: gb||" at the report, status 255); LOSAT writes
// the same files and ends with its refusal there, status 1. A `-out_pssm` on `/dev/full` fails at
// its `Close` only: NCBI's chain of four posts comes first, then NCBI's search, LOSAT's refusal;
// an `-out_ascii_pssm` on `/dev/full` posts nothing in either run.
#[cfg(target_os = "linux")]
#[test]
fn a_refused_score_or_id_comes_after_round_1s_files_and_their_posts() {
    let (base, dir, home) = scratch("b2_twins");
    let inputs = base.join("in");
    let (file, asn, ascii) = (dir.join("s.asn"), dir.join("p.asn"), dir.join("a.txt"));
    let s40 = pssm_variant(
        &inputs,
        "s40.xml",
        "ps9_xml_dl_base.xml",
        &[b2::SCORE_40000],
    );
    let gb = pssm_variant(
        &inputs,
        "gb.xml",
        "ps9_xml_dl_base.xml",
        &[b2::GENBANK_EMPTY],
    );
    let score = "Error: a PSSM score of 40000, outside BLAST_SCORE_MIN..BLAST_SCORE_MAX (-32768..32767, one letter's score range in NCBI BLAST+), is not supported by LOSAT's PSIBLAST\n";
    let id = "Error: a PSSM query whose Seq-id has neither an accession nor a name (NCBI's run then depends on the database and the report: a database error, 'Failed to resolve SeqId' or the query 'Unknown') is not supported by LOSAT's PSIBLAST\n";
    let posts = ncbi_file("db.xml.ps.b2_s40.pfull.err");
    let chain = &posts[..posts.windows(9).position(|w| w == b"Warning: ").unwrap()];
    let close_posts = [
        temp_support::expected_losat_bytes(chain.to_vec()),
        score.as_bytes().to_vec(),
    ]
    .concat();
    type Row<'a> = (&'a Path, &'a str, &'a str, Vec<u8>, &'a str, &'a [&'a str]);
    let rows: [Row<'_>; 4] = [
        (
            &s40,
            path(&asn),
            path(&ascii),
            score.into(),
            "b2_s40",
            &["a.txt", "p.asn", "s.asn"],
        ),
        (
            &gb,
            path(&asn),
            path(&ascii),
            id.into(),
            "b2_gb_twin",
            &["a.txt", "p.asn", "s.asn"],
        ),
        (
            &s40,
            "/dev/full",
            path(&ascii),
            close_posts,
            "b2_s40",
            &["a.txt", "s.asn"],
        ),
        (
            &s40,
            path(&asn),
            "/dev/full",
            score.into(),
            "b2_s40",
            &["p.asn", "s.asn"],
        ),
    ];
    for (input, out_pssm, out_ascii, err, request, files) in rows {
        for stale in [&file, &asn, &ascii] {
            std::fs::remove_file(stale).ok();
        }
        let output = losat_psiblast(&home)
            .args(["-db", "tests/db_search/paja", "-in_pssm", path(input)])
            .args(["-num_threads", "1", "-export_search_strategy", path(&file)])
            .args(["-out_pssm", out_pssm, "-out_ascii_pssm", out_ascii])
            .output()
            .expect("run LOSAT CLI");
        let row = format!("{} {out_pssm} {out_ascii}", path(input));
        assert_eq!(
            output.status.code(),
            Some(1),
            "{row}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(output.stdout, ncbi_out("db.xml.ps.dl_ovf.strat"), "{row}");
        assert_eq!(
            String::from_utf8_lossy(&output.stderr),
            String::from_utf8_lossy(&err),
            "{row}"
        );
        assert_eq!(
            std::fs::read(&file).unwrap(),
            ncbi_file(&format!("db.xml.ps.{request}.strat.asn")),
            "{row}"
        );
        if out_pssm != "/dev/full" {
            assert_eq!(
                std::fs::read(&asn).unwrap(),
                ncbi_file(&format!("db.xml.ps.{request}.outpssm.asn")),
                "{row}"
            );
        }
        if out_ascii != "/dev/full" {
            let ascii_file = if request == "b2_s40" {
                "db.xml.ps.b2_s40.outascii.txt"
            } else {
                "db.xml.ps.b2_base.outascii.txt"
            };
            assert_eq!(
                std::fs::read(&ascii).unwrap(),
                ncbi_file(ascii_file),
                "{row}"
            );
        }
        assert_eq!(names(&dir), files, "{row}");
    }
}

// NCBI 2.17.0 (probe d22.W of B-D48b2, line WQA D48, 2026-12-07; DECISIONS 153, row 22; its
// standard output frozen again on 2026-12-13): the twin of the `annot.xml` row of
// `a_refused_query_value_ends_with_ncbis_exception_where_the_request_throws` whose request NCBI
// writes whole (`ps9_xml_dl_base.xml` without the query's title, a `prot` feature in its
// annotations; -outfmt 5). NCBI writes the request and round 1's `-out_pssm` and
// `-out_ascii_pssm`, then searches and names the query after the feature in its XML report
// (`myprot`, status 0); LOSAT writes the same files and the same report, the query's definition
// being the title of its whole Bioseq (`in_pssm::query_source`).
#[cfg(target_os = "linux")]
#[test]
fn a_query_definition_named_after_its_feature_comes_after_round_1s_files() {
    let (base, dir, home) = scratch("b2_annot_twin");
    let (file, asn, ascii) = (dir.join("s.asn"), dir.join("p.asn"), dir.join("a.txt"));
    let input = pssm_variant(
        &base.join("in"),
        "annot.xml",
        "ps9_xml_dl_base.xml",
        &[b2::NO_TITLE, b2::PROT_FEATURE],
    );
    let output = losat_psiblast(&home)
        .args(["-db", "tests/db_search/paja", "-in_pssm", path(&input)])
        .args(["-num_threads", "1", "-export_search_strategy", path(&file)])
        .args(["-out_pssm", path(&asn), "-out_ascii_pssm", path(&ascii)])
        .args(["-outfmt", "5"])
        .output()
        .expect("run LOSAT CLI");
    assert_eq!(
        output.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(
        output.stdout,
        temp_support::expected_losat_bytes(ncbi_file("db.xml.ps.b2_annot_twin.out"))
    );
    assert_eq!(String::from_utf8_lossy(&output.stderr), "");
    assert_eq!(
        std::fs::read(&file).unwrap(),
        ncbi_file("db.xml.ps.b2_annot_twin.strat.asn")
    );
    assert_eq!(
        std::fs::read(&asn).unwrap(),
        ncbi_file("db.xml.ps.b2_annot_twin.outpssm.asn")
    );
    assert_eq!(
        std::fs::read(&ascii).unwrap(),
        ncbi_file("db.xml.ps.b2_base.outascii.txt")
    );
    assert_eq!(names(&dir), ["a.txt", "p.asn", "s.asn"]);
}

// NCBI 2.17.0 (probes e.gim and e.ord of B-D48b2, line WQA D48, 2026-12-07; DECISIONS 157 (c)):
// `-in_msa` with the master sequence of `ps6_b_db_0.aln` named `gim|12345` or `gnl|BL_ORD_ID|3`.
// NCBI writes the prolog, the request and round 1's `-out_pssm` and `-out_ascii_pssm`, then fails
// at the report ("Failed to resolve SeqId: gim|12345", status 255) or searches (status 0); LOSAT
// writes the same files and ends with its refusal of the Seq-id there, status 1, as for the query
// of an `-in_pssm` PSSM (it refused the alignment at its read before).
#[cfg(target_os = "linux")]
#[test]
fn a_refused_master_id_of_in_msa_comes_after_round_1s_files() {
    let (base, dir, home) = scratch("b2_in_msa_ids");
    let (file, asn, ascii) = (dir.join("s.asn"), dir.join("p.asn"), dir.join("a.txt"));
    let alignment = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/msa/ps6_b_db_0.aln"),
    )
    .unwrap();
    for (row, id, refusal) in [
        (
            "b2_gim",
            "gim|12345",
            "is a Geninfo import id, which NCBI BLAST+ cannot resolve",
        ),
        ("b2_ord", "gnl|BL_ORD_ID|3", "names a database ordinal"),
    ] {
        let input = base.join(format!("{row}.aln"));
        let named = alignment.replace("q1      TMAG", &format!("{id} TMAG"));
        assert_ne!(named, alignment);
        std::fs::write(&input, named).unwrap();
        for stale in [&file, &asn, &ascii] {
            std::fs::remove_file(stale).ok();
        }
        let output = losat_psiblast(&home)
            .args(["-db", "tests/db_search/paja", "-in_msa", path(&input)])
            .args(["-num_threads", "1", "-export_search_strategy", path(&file)])
            .args(["-out_pssm", path(&asn), "-out_ascii_pssm", path(&ascii)])
            .output()
            .expect("run LOSAT CLI");
        assert_eq!(
            output.status.code(),
            Some(1),
            "{row}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(output.stdout, ncbi_out("db.xml.ps.dl_ovf.strat"), "{row}");
        assert_eq!(
            String::from_utf8_lossy(&output.stderr),
            format!(
                "Error: the query Seq-id {id} of the alignment's master sequence {refusal}; this is not supported by LOSAT's PSIBLAST\n"
            ),
            "{row}"
        );
        assert_eq!(
            std::fs::read(&file).unwrap(),
            ncbi_file(&format!("db.ps.inmsa.{row}.strat.asn")),
            "{row}"
        );
        assert_eq!(
            std::fs::read(&asn).unwrap(),
            ncbi_file(&format!("db.ps.inmsa.{row}.outpssm.asn")),
            "{row}"
        );
        assert_eq!(
            std::fs::read(&ascii).unwrap(),
            ncbi_file("db.ps.inmsa.b.strategy.pssm"),
            "{row}"
        );
        assert_eq!(names(&dir), ["a.txt", "p.asn", "s.asn"], "{row}");
    }
}

// NCBI 2.17.0 (probe h3 of B-D48b2, line WQA D48, 2026-12-07; review r3 L3, DECISIONS 157 (d)):
// `-export_search_strategy -` with the report on standard output, of `ps9_xml_dl_ovf.xml` whose
// title holds the byte 0x7F, with standard output and standard error in one file (`2>&1`; the
// frozen file is NCBI's). NCBI's object stream posts its `803.7` for the byte as it writes the
// title, while the request's bytes sit in its buffer; the failed read of the delayed member
// unwinds the stream, whose `Close` flushes the 420 bytes; then the exception, status 255. The
// post comes between the prolog and the request (LOSAT wrote the request before the post).
#[cfg(target_os = "linux")]
#[test]
fn a_thrown_requests_post_comes_before_its_bytes_on_the_reports_standard_output() {
    let (base, _dir, home) = scratch("h3_7f");
    let input = base.join("h3_7f.xml");
    let pssm = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/pssm/ps9_xml_dl_ovf.xml"),
    )
    .unwrap();
    let titled = pssm.replace("rnd random", "rnd\u{7f}random");
    assert_ne!(titled, pssm);
    std::fs::write(&input, titled).unwrap();
    let merged = base.join("o");
    let out = std::fs::File::create(&merged).unwrap();
    let status = losat_psiblast(&home)
        .args(["-db", "tests/db_search/paja", "-in_pssm", path(&input)])
        .args(["-num_threads", "1", "-export_search_strategy", "-"])
        .stdin(std::process::Stdio::null())
        .stdout(out.try_clone().unwrap())
        .stderr(out)
        .status()
        .expect("run LOSAT CLI");
    assert_eq!(status.code(), Some(255));
    assert_eq!(
        String::from_utf8_lossy(&std::fs::read(&merged).unwrap()),
        String::from_utf8_lossy(&ncbi_out("db.xml.ps.h3_7f.strat.merged"))
    );
}
