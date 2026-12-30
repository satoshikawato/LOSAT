//! blastdbcmd as a tool of LOSAT Web (line WPUB item S14, 2026-12-21): the letters of a database's
//! sequences by their number in it, which LOSAT Web asks for a hit of a `-db` search, against the
//! library's run of the same words on the disk (`library`); its files (`-out`, `-logfile`), its
//! refusals and its check.

use super::*;

/// The library's run of blastdbcmd with `words` (after the name) on the disk: whether it ended
/// with status 0, its standard output and its standard error.
fn library(words: &[&str]) -> (bool, Vec<u8>, Vec<u8>) {
    let (mut stdout, mut stderr) = (Vec::new(), Vec::new());
    let ended = losat::api::run_blastdbcmd(words, &mut io::empty(), &mut stdout, &mut stderr);
    (ended.is_ok(), stdout, stderr)
}

/// The tool run of blastdbcmd with `words` (after the name): its status, its standard output and
/// error, and its files on stream 12.
#[allow(clippy::type_complexity)]
fn tool_run(words: &[&str]) -> (i32, Vec<u8>, Vec<u8>, Vec<(Vec<u8>, Vec<u8>)>) {
    emitted();
    run(&[&["blastdbcmd"][..], words].concat()).unwrap();
    let calls = emitted();
    let (stream, response) = calls.last().unwrap();
    assert_eq!(*stream, STREAM_RESPONSE, "{words:?}");
    let status = std::str::from_utf8(response)
        .unwrap()
        .strip_prefix("{\"status\":")
        .and_then(|rest| rest.strip_suffix('}'))
        .unwrap()
        .parse()
        .unwrap();
    (
        status,
        joined(&calls, STREAM_PRINTED),
        joined(&calls, STREAM_DIAGNOSTICS),
        files(&frames(&calls)),
    )
}

/// The tool run of `words` ends with `status` and writes what the library's run writes, and no
/// file; its standard output.
fn as_the_library(label: &str, words: &[&str], status: i32) -> String {
    let (ended_well, stdout, stderr) = library(words);
    let (got_status, got_out, got_err, got_files) = tool_run(words);
    let text = |bytes: &[u8]| String::from_utf8_lossy(bytes).into_owned();
    assert_eq!(text(&got_out), text(&stdout), "{label}: standard output");
    assert_eq!(text(&got_err), text(&stderr), "{label}: standard error");
    assert_eq!(got_out, stdout, "{label}: the bytes");
    assert_eq!(got_status, status, "{label}: {}", text(&got_err));
    assert_eq!(ended_well, status == 0, "{label}: the library's end");
    assert!(got_files.is_empty(), "{label}: no files");
    text(&got_out)
}

/// The letters of the other strand of the nucleotide `letters` (IUPAC's), in its own direction.
fn other_strand(letters: &str) -> String {
    let (these, others) = ("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN");
    letters
        .chars()
        .rev()
        .map(|letter| others.as_bytes()[these.find(letter).unwrap()] as char)
        .collect()
}

/// A database of version `version` of six nucleotide sequences in several volumes, made in
/// `folder`: its name.
fn volumes(folder: &std::path::Path, version: &str) -> String {
    let name = folder.join(format!("ns{version}"));
    let name = name.to_str().unwrap().to_string();
    let input = fixture("dropin_corpus/ns.fna");
    let (mut stdout, mut stderr) = (Vec::new(), Vec::new());
    let words = ["-in", &input, "-dbtype", "nucl", "-max_file_sz", "4000"];
    let words = [&words[..], &["-blastdb_version", version, "-out", &name]].concat();
    losat::api::run_makeblastdb(&words, &mut io::empty(), &mut stdout, &mut stderr).unwrap();
    assert!(
        std::path::Path::new(&format!("{name}.01.nsq")).exists(),
        "more than one volume"
    );
    name
}

/// The databases of the tests by number: a protein alias over two volumes, one over three, two
/// names in one `-db` (protein, nucleotide), and nucleotide databases of version 4 and 5 that
/// makeblastdb wrote in several volumes (in `folder`): a label, the type, the `-db` value, the
/// number of sequences and the version.
fn databases(folder: &std::path::Path) -> Vec<(&'static str, &'static str, String, usize, u8)> {
    let two = |a: &str, b: &str| {
        let folder = fixture("db_search");
        format!("{folder}/{a} {folder}/{b}")
    };
    vec![
        (
            "an alias over two volumes",
            "prot",
            fixture("db_search/tm_2vol"),
            4,
            4,
        ),
        (
            "an alias over three volumes",
            "prot",
            fixture("blastdbcmd/db/dv4"),
            300,
            4,
        ),
        (
            "two protein names",
            "prot",
            two("tm_2vol_a", "tm_2vol_b"),
            4,
            4,
        ),
        ("two nucleotide names", "nucl", two("nz_n", "nz_nc"), 8, 4),
        (
            "the two in the other order",
            "nucl",
            two("nz_nc", "nz_n"),
            8,
            4,
        ),
        (
            "the volumes of makeblastdb, version 4",
            "nucl",
            volumes(folder, "4"),
            6,
            4,
        ),
        (
            "the volumes of makeblastdb, version 5",
            "nucl",
            volumes(folder, "5"),
            6,
            5,
        ),
    ]
}

/// The whole sequences of the database `db`, in the order of their numbers, as the library and the
/// tool run write them (`-entry all`); their numbers are 0 to `count` - 1.
fn sequences(label: &str, dbtype: &str, db: &str, count: usize) -> Vec<String> {
    let all = |outfmt: &str| {
        let words = [
            "-db", db, "-dbtype", dbtype, "-entry", "all", "-outfmt", outfmt,
        ];
        let text = as_the_library(label, &words, 0);
        text.lines().map(str::to_string).collect::<Vec<_>>()
    };
    let numbers: Vec<String> = (0..count).map(|number| number.to_string()).collect();
    assert_eq!(all("%o"), numbers, "{label}");
    let sequences = all("%s");
    assert_eq!(sequences.len(), count, "{label}");
    sequences
}

/// The ranges of a sequence of `length` letters that the tests ask for: one inside it, its first
/// letter, its last letters, all of it.
fn ranges(length: usize) -> [(usize, usize); 4] {
    [(3, length / 2), (1, 1), (length - 4, length), (1, length)]
}

/// The letters of one sequence by its number, in every form of a database: an alias file of the
/// `-db` names whose `FIRST_OID` and `LAST_OID` are both the number plus 1 holds that sequence
/// alone, and `-entry all` with `-range` and `-strand` writes its letters (NCBI BLAST+ 2.17.0,
/// probed 2026-12-21 on databases of version 4 and 5, with and without `-parse_seqids`, of one and
/// of three volumes, two names, and an alias): the tool run writes what the library writes, the
/// letters of a range are those of the whole sequence at its places, and of `minus` the other
/// strand's.
#[test]
fn a_blastdbcmd_run_reads_the_letters_of_one_sequence_by_its_number() {
    let folder = folder("bdc-one");
    for (label, dbtype, db, count, _) in databases(&folder) {
        let sequences = sequences(label, dbtype, &db, count);
        // Every sequence of a small database, every 43rd of the 300 (of each of its volumes).
        for number in (0..count).step_by(if count > 100 { 43 } else { 1 }) {
            let letters = &sequences[number];
            let label = format!("{label}, the sequence {number}");
            let one = folder.join(format!("one.{}al", &dbtype[..1]));
            let bound = number + 1;
            std::fs::write(
                &one,
                format!("TITLE one\nDBLIST {db}\nFIRST_OID {bound}\nLAST_OID {bound}\n"),
            )
            .unwrap();
            let one = one.with_extension("");
            let one = one.to_str().unwrap();
            for (from, to) in ranges(letters.len()) {
                let piece = &letters[from - 1..to];
                let range = format!("{from}-{to}");
                let words = |strand, outfmt| {
                    let words = ["-db", one, "-dbtype", dbtype, "-entry", "all"];
                    let more = ["-range", &range, "-strand", strand, "-outfmt", outfmt];
                    as_the_library(&label, &[words, more].concat(), 0)
                };
                assert_eq!(words("plus", "%s"), format!("{piece}\n"), "{label}");
                words("plus", "%f");
                if dbtype == "nucl" {
                    let other = other_strand(piece);
                    assert_eq!(words("minus", "%s"), format!("{other}\n"), "{label}");
                    words("minus", "%f");
                }
            }
        }
    }
    let _ = std::fs::remove_dir_all(&folder);
}

/// The sequences of a batch file whose lines are `gnl|BL_ORD_ID|<n>`, a range and a strand, in
/// `-outfmt %s` and `%f`: the tool run writes what the library writes, which is NCBI's (BLAST+
/// 2.17.0, probed 2026-12-21; the rows D11 and F27 of `LOSAT/tests/blastdbcmd_retrieve.rs`): the
/// letters of a database of version 4, but for the number 0, whose tag NCBI reads as a text: the
/// run ends with that error and writes no sequence of the batch; nothing of a database of version
/// 5, where no such id is found.
#[test]
fn a_blastdbcmd_batch_of_numbers_reads_a_version_4_database() {
    let folder = folder("bdc-batch");
    let batch = folder.join("batch.txt");
    let batch_name = batch.to_str().unwrap();
    for (label, dbtype, db, count, version) in databases(&folder) {
        let by_number = |lines: &str, outfmt: &str, status: i32| {
            std::fs::write(&batch, lines).unwrap();
            let words = ["-db", &db, "-dbtype", dbtype, "-entry_batch", batch_name];
            as_the_library(
                &format!("{label}, {outfmt} of {lines}"),
                &[&words[..], &["-outfmt", outfmt]].concat(),
                status,
            )
        };
        let sequences = sequences(label, dbtype, &db, count);
        let (mut lines, mut wanted) = (String::new(), Vec::new());
        for (number, letters) in sequences.iter().enumerate().skip(1) {
            lines += &format!("gnl|BL_ORD_ID|{number}\n");
            wanted.push(letters.to_string());
            for (from, to) in ranges(letters.len()) {
                let piece = &letters[from - 1..to];
                lines += &format!("gnl|BL_ORD_ID|{number} {from}-{to} plus\n");
                wanted.push(piece.to_string());
                if dbtype == "nucl" {
                    lines += &format!("gnl|BL_ORD_ID|{number} {from}-{to} minus\n");
                    wanted.push(other_strand(piece));
                }
            }
        }
        if version == 5 {
            assert_eq!(by_number(&lines, "%s", 1), "", "{label}");
            continue;
        }
        let pieces = by_number(&lines, "%s", 0);
        assert_eq!(pieces.lines().collect::<Vec<_>>(), wanted, "{label}");
        by_number(&lines, "%f", 0);
        let nothing = by_number("gnl|BL_ORD_ID|1\ngnl|BL_ORD_ID|0 1-5 plus\n", "%s", 1);
        assert_eq!(nothing, "", "{label}: a batch with the number 0");
    }
    let _ = std::fs::remove_dir_all(&folder);
}

/// The files of a blastdbcmd run come on stream 12 with the bytes that the library writes to them
/// on the disk, the file of `-logfile` first: the sequences, `-info`, `-metadata` (its own
/// stream), `-list`, and a run whose error goes to the log; and one file for both options.
#[test]
fn a_blastdbcmd_run_writes_the_command_line_s_files() {
    let folder = folder("bdc-files");
    let db = fixture("db_search/nz_n");
    let listed = fixture("db_search");
    for (words, status) in [
        (&["-db", &db, "-entry", "all", "-out", "f.fa"][..], 0),
        (&["-db", &db, "-info", "-out", "f.txt", "-logfile", "l"], 0),
        (&["-db", &db, "-metadata", "-out", "f.json"], 0),
        (&["-list", &listed, "-out", "f.txt"], 0),
        (
            &[
                "-db",
                &db,
                "-entry",
                "sI_nz_n,no",
                "-out",
                "f",
                "-logfile",
                "l",
            ],
            1,
        ),
        (
            &[
                "-db",
                &db,
                "-entry",
                "sI_nz_n,no",
                "-out",
                "f",
                "-logfile",
                "f",
            ],
            1,
        ),
    ] {
        let mut names = Vec::new();
        let mut on_disk: Vec<String> = Vec::new();
        for (at, &word) in words.iter().enumerate() {
            if at > 0 && matches!(words[at - 1], "-out" | "-logfile") {
                on_disk.push(folder.join(word).to_str().unwrap().to_string());
                if !names.contains(&word) {
                    names.insert(0, word);
                }
            } else {
                on_disk.push(word.to_string());
            }
        }
        let on_disk: Vec<&str> = on_disk.iter().map(String::as_str).collect();
        let (ended_well, stdout, stderr) = library(&on_disk);
        let wanted: Vec<(Vec<u8>, Vec<u8>)> = names
            .iter()
            .map(|name| {
                let path = folder.join(name);
                let bytes = std::fs::read(&path).unwrap();
                std::fs::remove_file(&path).unwrap();
                (name.as_bytes().to_vec(), bytes)
            })
            .collect();
        assert!(!wanted.last().unwrap().1.is_empty(), "{words:?}");
        let (got_status, got_out, got_err, got_files) = tool_run(words);
        assert_eq!((got_out, got_err), (stdout, stderr), "{words:?}");
        assert_eq!(got_status, status, "{words:?}");
        assert_eq!(ended_well, status == 0, "{words:?}");
        assert!(got_files == wanted, "{words:?}: the files");
    }
    let _ = std::fs::remove_dir_all(&folder);
}

/// LOSAT Web makes a run's files on the host, so a file of `-out` or `-logfile` that the command
/// line's run makes and then reads is refused before the run writes anything, by the run and by
/// the check: a missing batch file (`-entry_batch`, `-ipg_batch`, `-taxidlist`), a file of a missing
/// database, and an index that `-list` would find; and a file of the run's directory, as the other
/// tools refuse it. Names that the run does not read pass.
#[test]
fn a_blastdbcmd_run_refuses_a_file_of_its_own_that_it_reads() {
    let db = fixture("db_search/nz_n");
    for words in [
        &["-db", &db, "-entry_batch", "bdc.txt"][..],
        &["-db", &db, "-entry_batch", "./bdc.txt"],
        &["-db", &db, "-ipg_batch", "bdc.txt"],
        &["-db", &db, "-taxidlist", "bdc.txt"],
        &["-db", "bdc", "-dbtype", "prot", "-info"],
        &["-db", "bdc", "-entry", "all"],
        &["-list", "."],
    ] {
        let file = match words {
            [_, "bdc", ..] | ["-list", ..] => "bdc.pin",
            _ => "bdc.txt",
        };
        for (option, kind) in [("-out", "an output"), ("-logfile", "a -logfile")] {
            let refused = [words, &[option, file]].concat();
            let error = validate(&[&["blastdbcmd"][..], &refused].concat()).unwrap_err();
            assert!(
                error.starts_with(&format!("Error: {kind} file '{file}' that is "))
                    && error.ends_with(" is not supported by LOSAT's BLASTDBCMD"),
                "{refused:?}: {error}"
            );
            let (status, stdout, stderr, files) = tool_run(&refused);
            assert_eq!(
                String::from_utf8_lossy(&stderr),
                format!("{error}\n"),
                "{refused:?}"
            );
            assert_eq!((status, stdout, files), (1, vec![], vec![]), "{refused:?}");
            // The same run with a name that it does not read.
            let passed = [&["blastdbcmd"][..], words, &[option, "bdc-other"]].concat();
            assert_eq!(validate(&passed), Ok(()), "{passed:?}");
        }
    }
    for option in ["-out", "-logfile"] {
        let words = ["-db", &db, "-info", option, "Cargo.toml"];
        let error = validate(&[&["blastdbcmd"][..], &words].concat()).unwrap_err();
        assert!(
            error.contains(" file 'Cargo.toml' that is a file of the run's directory"),
            "{error}"
        );
        let (status, stdout, stderr, files) = tool_run(&words);
        assert_eq!(String::from_utf8_lossy(&stderr), format!("{error}\n"));
        assert_eq!((status, stdout, files), (1, vec![], vec![]));
    }
    assert!(!std::path::Path::new("bdc.txt").exists());
    assert!(!std::path::Path::new("bdc.pin").exists());
}

/// The check of blastdbcmd's argv: the errors that the command line's reader gives, with its
/// standard error; words whose error the run finds after it has opened `-out` pass (a missing
/// database or batch, an entry not found, none asked for), and the run ends as the command line's.
#[test]
fn a_blastdbcmd_argv_is_checked_as_the_command_line_checks_it() {
    let check = |words: &[&str]| validate(&[&["blastdbcmd"][..], words].concat());
    let db = fixture("db_search/nz_n");
    for refused in [
        &["-nosuchoption"][..],
        &["-db", &db, "-entry", "all", "-entry_batch", "x"],
        &["-db", &db, "-entry", "all", "-dbtype", "dna"],
        &["-db", &db, "-info", "-range", "1-5"],
        &["-db", &db, "-entry", "all", "-out", "no-such-folder/x"],
    ] {
        emitted();
        let Err(error) = check(refused) else {
            panic!("{refused:?} passes; the library: {:?}", library(refused));
        };
        assert!(emitted().is_empty(), "{refused:?}");
        let (ended_well, stdout, stderr) = library(refused);
        assert!(!ended_well && stdout.is_empty(), "{refused:?}");
        assert_eq!(
            format!("{error}\n"),
            String::from_utf8_lossy(&stderr),
            "{refused:?}"
        );
    }
    for (label, passed, status) in [
        (
            "a missing database",
            &["-db", "bdc-missing", "-info"][..],
            2,
        ),
        (
            "a missing batch",
            &["-db", &db, "-entry_batch", "bdc-missing"],
            1,
        ),
        ("an entry not found", &["-db", &db, "-entry", "none"], 1),
        ("no entry asked for", &["-db", &db], 1),
        ("the version", &["-version"], 0),
        ("the short help", &["-h"], 0),
        ("the help", &["-help"], 0),
    ] {
        assert_eq!(check(passed), Ok(()), "{label}");
        as_the_library(label, passed, status);
    }
    assert_eq!(check(&["-xmlhelp"]), Ok(()));
    let (status, xml, _, _) = tool_run(&["-xmlhelp"]);
    assert_eq!(status, 0);
    assert!(xml.starts_with(b"<?xml"));
}
