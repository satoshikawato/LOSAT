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
