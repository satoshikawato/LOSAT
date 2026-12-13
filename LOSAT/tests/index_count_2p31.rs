//! A version 4 index file whose count of sequences is 2^31 or 2^32 - 1 (line RG item T8m), in
//! every program that opens the database. NCBI BLAST+ 2.17.0 reads the count as an `int`
//! (`CSeqDBIdxFile::GetNumOIDs`: -2147483648 and -1) and computes the bytes of each offset array
//! in `Uint4`, four for each sequence and four more (4 and 0 bytes): the volume holds no OID,
//! every loop over the OIDs runs zero times, and the count is printed and used negative. The
//! same wrap puts the arrays of a count of 2^30 + 2 on those of the 2 sequences built, and those
//! of a count of 2^30 - 1 all at the header array (line RG item T8j), in `blastdbcmd`. The
//! expected texts are NCBI's (3 identical runs each), with LOSAT's prefix where NCBI's text is an
//! error.

#![cfg(target_os = "linux")]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

mod temp_support;
use temp_support::empty_home;

const PROT: &str = ">ref|NP_000001.1| a\n\
                    MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ\n\
                    >ref|NP_000002.1| b\nMKVLAAGIVGLLLAAQPAMAWSHPQFEKGGSGGSAWSHPQFEK\n";
const NUCL: &str = ">gb|AB000001.1| a\n\
                    ACGTTGCATGCATGCAAGCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCGGGTACCGAGCTCGAATTC\n\
                    >gb|AB000002.1| b\n\
                    TTGACAGCTAGCTCAGTCCTAGGTATAATGCTAGCGGATCCAAGGAGGTACTAGATGCGTAAAGGAGAAGAA\n";
const QUERY_PROT: &str = ">q\nMKTAYIAKQRQISFVKSHFSRQLEERLG\n";
const QUERY_NUCL: &str = ">q\nGCATGCAAGCTTGCATGCCTGCAGGTCGACTCTAGAGGATCC\n";

/// The count written over the 2 of the database as built, and how NCBI prints it.
const COUNTS: [(u32, &str, &str); 2] = [
    (1 << 31, "-2147483648", "-2,147,483,648"),
    (u32::MAX, "-1", "-1"),
];

fn scratch(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("index-count-2p31-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("o")).unwrap();
    dir
}

fn losat(dir: &Path, args: &[&str]) -> Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_") || text.starts_with("NCBI_") || text.starts_with("BLAST") {
            command.env_remove(&name);
        }
    }
    command.env("NCBI_CONFIG_PATH", dir);
    empty_home(&mut command, dir);
    command
        .env("TZ", "UTC")
        .env("LC_ALL", "C")
        .env("BLAST_USAGE_REPORT", "false")
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

/// The database `db/db` of `fasta` (version 4) in `dir`, its index file's count of sequences
/// written over with `count`.
fn counted_db(dir: &Path, protein: bool, count: u32) {
    counted_db_with(dir, protein, count, &[]);
}

/// `counted_db` built with the makeblastdb options `options` added.
fn counted_db_with(dir: &Path, protein: bool, count: u32, options: &[&str]) {
    let (fasta, dbtype, ext) = if protein {
        (PROT, "prot", "pin")
    } else {
        (NUCL, "nucl", "nin")
    };
    let source = if protein { "prot.faa" } else { "nucl.fna" };
    std::fs::write(dir.join(source), fasta).unwrap();
    std::fs::write(dir.join("q.faa"), QUERY_PROT).unwrap();
    std::fs::write(dir.join("q.fna"), QUERY_NUCL).unwrap();
    let mut args = vec![
        "makeblastdb",
        "-in",
        source,
        "-dbtype",
        dbtype,
        "-out",
        "db/db",
        "-blastdb_version",
        "4",
    ];
    args.extend(options);
    let built = losat(dir, &args);
    assert!(built.status.success(), "{}", text(&built.stderr));
    let index = dir.join(format!("db/db.{ext}"));
    let mut bytes = std::fs::read(&index).unwrap();
    let word = |at: usize| u32::from_be_bytes(bytes[at..at + 4].try_into().unwrap()) as usize;
    let title = word(8);
    let date = word(12 + title);
    let at = 16 + title + date;
    assert_eq!(word(at), 2);
    bytes[at..at + 4].copy_from_slice(&count.to_be_bytes());
    std::fs::write(&index, bytes).unwrap();
}

fn assert_run(output: &Output, code: i32, what: &str) {
    assert_eq!(
        output.status.code(),
        Some(code),
        "{what}: stdout {:?} stderr {:?}",
        text(&output.stdout),
        text(&output.stderr)
    );
}

/// The readers of the database alone: blastdbcmd `-info`, `-entry all` and `-list`,
/// blastdb_aliastool, makeblastdb `-input_type blastdb` and the masker. NCBI: the negative count
/// in `-info` and the alias file, no sequence read, every program completes.
#[test]
fn a_count_of_2_31_or_more_is_ncbis_negative_count_in_the_database_readers() {
    for protein in [true, false] {
        for (count, plain, commas) in COUNTS {
            let dir = scratch(&format!("readers-{protein}-{count}"));
            counted_db(&dir, protein, count);
            let (dbtype, kind, title, total, unit, masker) = if protein {
                ("prot", "Protein", "prot.faa", 109, "residues", "segmasker")
            } else {
                ("nucl", "Nucleotide", "nucl.fna", 144, "bases", "dustmasker")
            };
            let case = format!("{dbtype} {count}");

            let info = losat(
                &dir,
                &["blastdbcmd", "-db", "db/db", "-dbtype", dbtype, "-info"],
            );
            assert_run(&info, 0, &case);
            let line = format!("\n\t{commas} sequences; {total} total {unit}\n");
            assert!(
                text(&info.stdout).contains(&line),
                "{case}: {:?}",
                text(&info.stdout)
            );

            let entry = losat(
                &dir,
                &[
                    "blastdbcmd",
                    "-db",
                    "db/db",
                    "-dbtype",
                    dbtype,
                    "-entry",
                    "all",
                ],
            );
            assert_run(&entry, 0, &case);
            assert_eq!((entry.stdout.len(), entry.stderr.len()), (0, 0), "{case}");

            let list = losat(
                &dir,
                &["blastdbcmd", "-list", "db", "-list_outfmt", "%f %p %t"],
            );
            assert_run(&list, 0, &case);
            assert_eq!(
                text(&list.stdout),
                format!("db/db {kind} {title}\n"),
                "{case}"
            );

            let alias = losat(
                &dir,
                &[
                    "blastdb_aliastool",
                    "-dblist",
                    "db/db",
                    "-dbtype",
                    dbtype,
                    "-out",
                    "o/al",
                    "-title",
                    "t",
                ],
            );
            assert_run(&alias, 0, &case);
            let created = format!(
                "Created {} BLAST (alias) database o/al with {plain} sequences\n",
                kind.to_lowercase()
            );
            assert_eq!(text(&alias.stderr), created, "{case}");
            let pal =
                std::fs::read_to_string(dir.join(format!("o/al.{}al", &dbtype[..1]))).unwrap();
            assert!(
                pal.contains(&format!("\nNSEQ {plain}\nLENGTH {total}\n")),
                "{case}: {pal}"
            );

            let copy = losat(
                &dir,
                &[
                    "makeblastdb",
                    "-in",
                    "db/db",
                    "-input_type",
                    "blastdb",
                    "-dbtype",
                    dbtype,
                    "-out",
                    "o/x",
                ],
            );
            assert_run(&copy, 0, &case);
            assert!(
                text(&copy.stdout).contains("\nNo volumes were created.\n"),
                "{case}: {:?}",
                text(&copy.stdout)
            );

            let mask = losat(
                &dir,
                &[masker, "-in", "db/db", "-infmt", "blastdb", "-out", "o/m"],
            );
            assert_run(&mask, 0, &case);
            assert_eq!(std::fs::read(dir.join("o/m")).unwrap(), b"", "{case}");
            let _ = std::fs::remove_dir_all(&dir);
        }
    }
}

/// The searches: NCBI's statistics read the negative count (`Number of sequences in database:`,
/// the length adjustment and the effective search space), no subject is searched; blastn's
/// `total / count` is 0 for -2^31 (`The average subject length is too short`, exit status 3)
/// and -144 for -1 (read as `Uint4`: the search completes).
#[test]
fn a_count_of_2_31_or_more_is_ncbis_negative_count_in_the_searches() {
    // (protein database, program, query, (effective search space or None for the error) for
    // 2^31 and for 2^32 - 1)
    let cases: [(bool, &str, &str, [Option<&str>; 2]); 4] = [
        (true, "blastp", "q.faa", [Some("57982058605"), Some("2800")]),
        (true, "blastx", "q.fna", [Some("1526"), Some("1526")]),
        (false, "blastn", "q.fna", [None, Some("5285")]),
        (false, "tblastn", "q.faa", [Some("1344"), Some("1344")]),
    ];
    for (protein, program, query, spaces) in cases {
        for ((count, _, commas), space) in COUNTS.into_iter().zip(spaces) {
            let dir = scratch(&format!("{program}-{count}"));
            counted_db(&dir, protein, count);
            let case = format!("{program} {count}");
            let run = losat(&dir, &[program, "-db", "db/db", "-query", query]);
            let out = text(&run.stdout);
            let letters = if protein { 109 } else { 144 };
            let head = format!("\n           {commas} sequences; {letters} total letters\n");
            assert!(out.contains(&head), "{case}: {out:?}");
            match space {
                Some(space) => {
                    assert_run(&run, 0, &case);
                    assert!(out.contains("***** No hits found *****"), "{case}: {out:?}");
                    let used = format!("\nEffective search space used: {space}\n");
                    assert!(out.contains(&used), "{case}: {out:?}");
                    let tail = format!("\n  Number of sequences in database:  {commas}\n");
                    assert!(out.contains(&tail), "{case}: {out:?}");
                }
                None => {
                    assert_run(&run, 3, &case);
                    assert_eq!(
                        text(&run.stderr),
                        "LOSAT engine error: The average subject length is too short\n",
                        "{case}"
                    );
                }
            }
            let _ = std::fs::remove_dir_all(&dir);
        }
    }
}

/// blastdbcheck: NCBI's sample test draws OIDs until 200 pass `CheckOrFindOID`, which none does,
/// and never ends (killed at the probe's 60 s timeout after the metadata test's line): LOSAT's
/// one refusal of a sample of a database that includes none of its OIDs, after the same lines.
#[test]
fn a_count_of_2_31_or_more_is_the_refused_endless_sample_of_blastdbcheck() {
    for protein in [true, false] {
        for (count, _, _) in COUNTS {
            let dir = scratch(&format!("check-{protein}-{count}"));
            counted_db(&dir, protein, count);
            let dbtype = if protein { "prot" } else { "nucl" };
            let case = format!("{dbtype} {count}");
            let run = losat(&dir, &["blastdbcheck", "-db", "db/db", "-dbtype", dbtype]);
            let out = text(&run.stdout);
            assert!(
                out.contains("db/db / MetaData:   [ERROR] caught exception.\n"),
                "{case}: {out:?}"
            );
            assert!(
                text(&run.stderr).contains(
                    "a random sample of a database that includes none of its OIDs (NCBI draws \
                     OIDs without end)"
                ),
                "{case}: {:?}",
                text(&run.stderr)
            );
            assert_ne!(run.status.code(), Some(0), "{case}");
            let _ = std::fs::remove_dir_all(&dir);
        }
    }
}

/// A count of 2^30 + 2 over the 2 sequences built, and one of 2^30 - 1 (line RG item T8j, review
/// finding 1): NCBI's `Uint4` bytes of each offset array, `4 * (count + 1)`, are those of the
/// built arrays (12) and 0, where all three arrays start at the header array and a sequence's
/// entries are its header's. NCBI BLAST+ 2.17.0 (`-parse_seqids`, 3 runs each): `-info` prints
/// the stored count; with 2^30 + 2 `-entry` prints each sequence as from the database as built;
/// with 2^30 - 1 the second protein is the sequence file's bytes over its header's range (the
/// zeros of the page past the file's end as `-`) and the second nucleotide prints nothing.
#[test]
fn a_count_2_30_above_the_built_one_or_2_30_minus_1_is_read_where_ncbi_reads_it() {
    let seqids = ["-parse_seqids"];
    for protein in [true, false] {
        let (dbtype, total, unit, ids) = if protein {
            ("prot", 109, "residues", ["NP_000001.1", "NP_000002.1"])
        } else {
            ("nucl", 144, "bases", ["AB000001.1", "AB000002.1"])
        };
        let built = scratch(&format!("count-2-30-built-{protein}"));
        counted_db_with(&built, protein, 2, &seqids);
        let entry = |dir: &Path, id: &str| {
            losat(
                dir,
                &[
                    "blastdbcmd",
                    "-db",
                    "db/db",
                    "-dbtype",
                    dbtype,
                    "-entry",
                    id,
                ],
            )
        };
        for (count, commas) in [
            ((1u32 << 30) + 2, "1,073,741,826"),
            ((1 << 30) - 1, "1,073,741,823"),
        ] {
            let dir = scratch(&format!("count-2-30-{protein}-{count}"));
            counted_db_with(&dir, protein, count, &seqids);
            let case = format!("{dbtype} {count}");
            let info = losat(
                &dir,
                &["blastdbcmd", "-db", "db/db", "-dbtype", dbtype, "-info"],
            );
            assert_run(&info, 0, &case);
            let line = format!("\n\t{commas} sequences; {total} total {unit}\n");
            assert!(
                text(&info.stdout).contains(&line),
                "{case}: {:?}",
                text(&info.stdout)
            );
            if count == (1 << 30) + 2 {
                for id in ids {
                    let (got, want) = (entry(&dir, id), entry(&built, id));
                    assert_run(&want, 0, &case);
                    assert_eq!(
                        (got.status.code(), text(&got.stdout), text(&got.stderr)),
                        (want.status.code(), text(&want.stdout), text(&want.stderr)),
                        "{case} {id}"
                    );
                }
            } else {
                // The first sequence starts at offset 0 of the sequence file here, which LOSAT
                // refuses where NCBI reads it: not this change (the starting offset 0 of an
                // intact count gives the same).
                let got = entry(&dir, ids[1]);
                assert_run(&got, 0, &case);
                let want = if protein {
                    ">NP_000002.1 b\nKALPDAQ-MKVLAAGIVGLLLAAQPAMAWSHPQFEKGGSGGSAWSHPQFEK--------\n"
                } else {
                    ""
                };
                assert_eq!(
                    (text(&got.stdout).as_str(), text(&got.stderr).as_str()),
                    (want, ""),
                    "{case}"
                );
            }
            let _ = std::fs::remove_dir_all(&dir);
        }
        let _ = std::fs::remove_dir_all(&built);
    }
}
