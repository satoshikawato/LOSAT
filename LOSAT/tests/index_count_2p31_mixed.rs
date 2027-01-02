//! A database of three version 4 volumes of two sequences each, one of whose index files has a
//! count of 2^32 - 1 (line RG item T8m-MIX). NCBI BLAST+ 2.17.0 reads the count as an `int`
//! (-1) and gives each volume the OIDs `[start, start + count)`, `start` the sum of the counts
//! before it, iterated `0..` the sum of every count (3): first, the volume holds no OID and the
//! next one starts at OID -1, so that its first sequence has none; last, it holds none and the
//! volume before it keeps its two OIDs; in the middle, the third volume starts at the second OID
//! of the first, which NCBI then reads from either volume (LOSAT refuses the database). An id
//! lookup gives the OID `start + local` of the volume whose files hold the id, whether the volume
//! holds that OID or not. The expected texts are NCBI's (3 identical runs each), with LOSAT's
//! prefix where NCBI's text is an error.

#![cfg(target_os = "linux")]

use std::path::Path;

use crate::support::{losat_in, Run, TempPath};

/// The sequences of volume `v`, `2v` and `2v + 1` (their accessions `XP_100v00.1` and
/// `XP_100v01.1`): each a longer flank before one core, so that the length names the sequence.
const BODIES: [&str; 6] = [
    "QCPMFIFIHGDDIFMCRGYELGVYVMYVKPRYWWETNVRAKLGWMTHM",
    "QCPYMMFIFIHGDDIFMCRGYELGVYVMYVKPRYWWETNVRAKLGWMTHM",
    "QCPYMGLMFIFIHGDDIFMCRGYELGVYVMYVKPRYWWETNVRAKLGWMTHM",
    "QCPYMGLSEMFIFIHGDDIFMCRGYELGVYVMYVKPRYWWETNVRAKLGWMTHM",
    "QCPYMGLSEFTMFIFIHGDDIFMCRGYELGVYVMYVKPRYWWETNVRAKLGWMTHM",
    "QCPYMGLSEFTPMMFIFIHGDDIFMCRGYELGVYVMYVKPRYWWETNVRAKLGWMTHM",
];

/// blastdbcmd's `-outfmt` of the rows.
const FORMAT: &str = "%o %a %l %s";

/// The probe's protein queries: residues 0..30 and 10..40 of the core of every sequence.
const QUERIES: &str = ">q1\nMFIFIHGDDIFMCRGYELGVYVMYVKPRYW\n>q2\nFMCRGYELGVYVMYVKPRYWWETNVRAKLG\n";

/// NCBI's lines of the hits of each query of `QUERIES` in the database of -1 last (rows
/// `pul2_blastp_*`, the same at `-num_threads 1` and 4 and `-mt_mode 1`, 5 runs each).
const LAST_HITS: [&str; 2] = [
    "XP_100000.1 vol0 seq0                                                 65.5    1e-21\n\
     XP_100001.1 vol0 seq1                                                 65.5    1e-21\n\
     XP_100100.1 vol1 seq0                                                 65.5    1e-21\n",
    "XP_100000.1 vol0 seq0                                                 65.9    8e-22\n\
     XP_100001.1 vol0 seq1                                                 65.5    8e-22\n\
     XP_100100.1 vol1 seq0                                                 65.5    9e-22\n",
];

/// A new directory with `db/` for the volumes of one database.
fn scratch(name: &str) -> TempPath {
    let dir = crate::support::scratch(&format!("index-count-2p31-mixed-{name}"));
    std::fs::create_dir_all(dir.join("db")).unwrap();
    dir
}

fn write_file(dir: &Path, rel: &str, contents: &str) {
    std::fs::write(dir.join(rel), contents).unwrap();
}

fn write_mix_alias(dir: &Path, name: &str, extra: &str) {
    write_file(
        dir,
        &format!("db/{name}.pal"),
        &format!("#\nTITLE mixdb\nDBLIST v0 v1 v2\n{extra}"),
    );
}

/// The alias `db/db` over the volumes `db/v0`, `db/v1` and `db/v2` (makeblastdb
/// `-parse_seqids -blastdb_version 4`, as NCBI's makeblastdb built the probe's), the count of
/// volume `rewritten` written over with 2^32 - 1.
fn mixed_db(dir: &Path, rewritten: usize) {
    for volume in 0..3 {
        let fasta: String = (0..2)
            .map(|i| {
                format!(
                    ">ref|XP_100{volume}{i:02}.1| vol{volume} seq{i}\n{}\n",
                    BODIES[2 * volume + i]
                )
            })
            .collect();
        make_volume(dir, "prot", volume, &fasta);
    }
    write_mix_alias(dir, "db", "");
    count_minus_1(dir, rewritten);
}

/// The volume `db/v<volume>` of the type `dbtype` of the FASTA text `fasta`.
fn make_volume(dir: &Path, dbtype: &str, volume: usize, fasta: &str) {
    let source = format!("v{volume}.fa");
    std::fs::write(dir.join(&source), fasta).unwrap();
    let out = format!("db/v{volume}");
    let built = losat_in(
        dir,
        &[
            "makeblastdb",
            "-in",
            &source,
            "-dbtype",
            dbtype,
            "-out",
            &out,
            "-parse_seqids",
            "-blastdb_version",
            "4",
        ],
    );
    assert_eq!(built.code, Some(0), "{}", built.stderr);
}

/// The count of `expected` sequences of the protein volume `db/v<volume>` written over with `count`.
fn rewrite_count(dir: &Path, volume: usize, expected: usize, count: u32) {
    rewrite_index_count(&dir.join(format!("db/v{volume}.pin")), expected, count);
}

/// The count of `expected` sequences of the index file `index` written over with `count`.
fn rewrite_index_count(index: &Path, expected: usize, count: u32) {
    let mut bytes = std::fs::read(index).unwrap();
    let word = |at: usize| u32::from_be_bytes(bytes[at..at + 4].try_into().unwrap()) as usize;
    let title = word(8);
    let date = word(12 + title);
    let at = 16 + title + date;
    assert_eq!(word(at), expected);
    bytes[at..at + 4].copy_from_slice(&count.to_be_bytes());
    std::fs::write(index, bytes).unwrap();
}

/// The count of the two sequences of the protein volume `db/v<volume>` written over with 2^32 - 1.
fn count_minus_1(dir: &Path, volume: usize) {
    rewrite_count(dir, volume, 2, u32::MAX);
}

/// blastdbcmd `-entry entry` of `db/db` with `FORMAT`.
fn entry(dir: &Path, entry: &str) -> Run {
    losat_in(
        dir,
        &[
            "blastdbcmd",
            "-db",
            "db/db",
            "-dbtype",
            "prot",
            "-entry",
            entry,
            "-outfmt",
            FORMAT,
        ],
    )
}

/// The `FORMAT` line of OID `oid` holding sequence `sequence` (`2v + i` of volume `v`).
fn line(oid: u32, sequence: usize) -> String {
    let body = BODIES[sequence];
    let (volume, i) = (sequence / 2, sequence % 2);
    format!("{oid} XP_100{volume}{i:02}.1 {} {body}\n", body.len())
}

fn assert_output(output: &Run, code: i32, stdout: &str, stderr: &str, what: &str) {
    assert_eq!(
        (output.code, output.text(), output.stderr.clone()),
        (Some(code), stdout.to_string(), stderr.to_string()),
        "{what}"
    );
}

const MISSING: &str = "Error: [blastdbcmd] Entry not found: ";

/// -1 in the first volume (NCBI rows `puf2_*`): OIDs 0, 1 and 2 are the second sequence of the
/// second volume and the two of the third; the first volume's accessions give OIDs 0 and 1, the
/// second volume's first accession OID -1 (not found).
#[test]
fn a_count_of_2_32_minus_1_in_the_first_volume_starts_the_next_one_at_oid_minus_1() {
    let dir = scratch("first");
    mixed_db(&dir, 0);
    let all = format!("{}{}{}", line(0, 3), line(1, 4), line(2, 5));
    assert_output(&entry(&dir, "all"), 0, &all, "", "entry all (-1 first)");
    assert_output(
        &entry(&dir, "XP_100000.1,XP_100001.1"),
        0,
        &format!("{}{}", line(0, 3), line(1, 4)),
        "",
        "volume 0's accessions",
    );
    assert_output(
        &entry(&dir, "XP_100100.1,XP_100101.1"),
        1,
        &line(0, 3),
        &format!("{MISSING}XP_100100.1\n"),
        "volume 1's accessions",
    );
}

/// -1 in the last volume (NCBI rows `pul2_*`): the two OIDs of the first volume and the first of
/// the second; `-info` counts 3 sequences and the stored residues of all six; the last volume's
/// accessions give OIDs 4 and 5, past the last OID (not found); blastp searches the three OIDs.
#[test]
fn a_count_of_2_32_minus_1_in_the_last_volume_ends_the_oids_one_short() {
    let dir = scratch("last");
    mixed_db(&dir, 2);
    let all = format!("{}{}{}", line(0, 0), line(1, 1), line(2, 2));
    assert_output(&entry(&dir, "all"), 0, &all, "", "entry all (-1 last)");
    let info = losat_in(
        &dir,
        &["blastdbcmd", "-db", "db/db", "-dbtype", "prot", "-info"],
    );
    assert_eq!(info.code, Some(0), "{}", info.stderr);
    let stdout = info.text();
    assert!(
        stdout.contains("\n\t3 sequences; 318 total residues\n")
            && stdout.contains("\tLongest sequence: 58 residues\n"),
        "{stdout}"
    );
    assert_output(
        &entry(&dir, "XP_100200.1,XP_100201.1"),
        1,
        "",
        &format!(
            "{MISSING}XP_100200.1\n{MISSING}XP_100201.1\n\
             Error: [blastdbcmd] Entry or entries not found in BLAST database\n"
        ),
        "volume 2's accessions",
    );
    std::fs::write(dir.join("q.faa"), QUERIES).unwrap();
    let search = losat_in(&dir, &["blastp", "-db", "db/db", "-query", "q.faa"]);
    let stderr = &search.stderr;
    assert_eq!((search.code, stderr.as_str()), (Some(0), ""), "blastp");
    let stdout = search.text();
    assert!(
        stdout.contains("\nDatabase: mixdb\n           3 sequences; 318 total letters\n"),
        "{stdout}"
    );
    for hits in LAST_HITS {
        assert!(
            stdout.contains(&format!("(Bits)  Value\n\n{hits}\n")),
            "{stdout}"
        );
    }
}

/// -1 in the middle volume (NCBI rows `pum2_*`): the third volume starts at OID 1, which the
/// first volume holds too; LOSAT refuses the database, naming the third volume.
#[test]
fn a_count_of_2_32_minus_1_that_makes_two_volumes_share_oids_is_refused() {
    let dir = scratch("middle");
    mixed_db(&dir, 1);
    let output = entry(&dir, "all");
    let stderr = &output.stderr;
    assert_eq!(output.code, Some(1), "{stderr}");
    assert!(output.stdout.is_empty(), "{}", output.text());
    assert!(
        stderr.starts_with("Error: ")
            && stderr.ends_with(
                "/db/v2: unsupported database: a volume of 2^31 sequences or more before it \
                 makes its OIDs overlap those of an earlier volume; this database is not \
                 supported by LOSAT's BLASTDBCMD\n"
            ),
        "{stderr}"
    );
}

/// The 120 residues of the protein of seed `seed` of the probe `probe_uh.py` (line RG item
/// T8m-MIX, Q-T8mx-UNHELD): `state = (state * 1103515245 + 12345) % 2^31`, each residue
/// `AMINO[(state >> 16) % 20]`.
fn seeded_protein(seed: u64) -> String {
    const AMINO: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";
    let mut state = seed;
    (0..120)
        .map(|_| {
            state = (state * 1_103_515_245 + 12_345) % (1 << 31);
            char::from(AMINO[((state >> 16) % 20) as usize])
        })
        .collect()
}

/// The letters of [`seeded_protein`], and with `nucleotide` one codon for each.
fn seeded_letters(seed: u64, nucleotide: bool) -> String {
    const CODONS: [&str; 20] = [
        "GCT", "TGT", "GAT", "GAA", "TTT", "GGT", "CAT", "ATT", "AAA", "CTG", "ATG", "AAT", "CCT",
        "CAA", "CGT", "TCT", "ACT", "GTT", "TGG", "TAT",
    ];
    let protein = seeded_protein(seed);
    if !nucleotide {
        return protein;
    }
    let codon = |letter| CODONS["ACDEFGHIKLMNPQRSTVWY".find(letter).unwrap()];
    protein.chars().map(codon).collect()
}

/// The records of the probe's databases (`probe_uh.py`): S, the query's subject, holds
/// `gb|DUP00001.1|`; O (no hit) holds `gb|DUP00001.2|` and a title that is a UTF8String where a
/// VisibleString is expected; S3 is S built as `gb|DUP00001.3|`, its header's version then
/// written over with 1, so that its volume's ISAM keys are `dup00001.3` and `dup00001`; F1 to F4
/// are fillers (no hit). A volume without the key `dup00001.1` answers the lookup of S's id by the
/// candidates of `dup00001`, whose headers NCBI's `x_CheckVersions` reads.
const S: (&str, u64) = ("gb|DUP00001.1| subject record", 11);
const O: (&str, u64) = ("gb|DUP00001.2| other record", 22);
const S3: (&str, u64) = ("gb|DUP00001.3| subject record", 11);
const F1: (&str, u64) = ("gb|FIL00001.1| filler 1", 33);
const F2: (&str, u64) = ("gb|FIL00002.1| filler 2", 44);
const F3: (&str, u64) = ("gb|FIL00003.1| filler 3", 55);
const F4: (&str, u64) = ("gb|FIL00004.1| filler 4", 66);

/// NCBI's warning of the read of O's header (803.10) in blastdbcmd.
const UTF8_WARNING: &str = "Warning: (803.10) [blastdbcmd] CObjectIStreamAsnBinary: UTF8String \
                            data for VisibleString member Blast-def-line-set.E.title, ASN.1 \
                            specification may need an update\n";

/// NCBI's `6 std stitle` lines of S of a database of 3 sequences and 720 letters: psiblast's, and
/// TBLASTN's where each letter is a codon.
const S_HITS: [&str; 2] = [
    "q0\tDUP00001.1\t100.000\t120\t0\t0\t1\t120\t1\t120\t2.44e-95\t258\tsubject record\n",
    "q0\tDUP00001.1\t100.000\t120\t0\t0\t1\t120\t1\t360\t2.71e-95\t258\tsubject record\n",
];

/// The probe's database `p<name>` (`probe_uh.py`): the alias `db/db` (title `uh<name>`, the
/// lines `alias` after its list) over the volumes `volumes`, O's title tag 0x1a written over with
/// 0x0c and S3's version 3 with 1, the count of volume `rewritten` with 2^32 - 1; with
/// `nucleotide` the same database of codons.
fn unheld_db(
    dir: &Path,
    nucleotide: bool,
    name: &str,
    volumes: &[&[(&str, u64)]],
    rewritten: Option<usize>,
    alias: &str,
) {
    let (dbtype, letter) = if nucleotide {
        ("nucl", 'n')
    } else {
        ("prot", 'p')
    };
    for (volume, records) in volumes.iter().enumerate() {
        let fasta: String = records
            .iter()
            .map(|&(title, seed)| format!(">{title}\n{}\n", seeded_letters(seed, nucleotide)))
            .collect();
        make_volume(dir, dbtype, volume, &fasta);
        let headers = dir.join(format!("db/v{volume}.{letter}hr"));
        let mut bytes = std::fs::read(&headers).unwrap();
        let find = |bytes: &[u8], pattern: &[u8]| {
            bytes.windows(pattern.len()).position(|at| at == pattern)
        };
        // O's title, a VisibleString (0x1a) of 12 bytes: its tag written over with 0x0c.
        if let Some(at) = find(&bytes, b"\x1a\x0cother record") {
            bytes[at] = 0x0c;
        }
        // S3's version, `[3]` (a3 80) INTEGER 3: its value written over with 1.
        if let Some(at) = find(&bytes, b"\xa3\x80\x02\x01\x03") {
            bytes[at + 4] = 0x01;
        }
        std::fs::write(&headers, bytes).unwrap();
    }
    let list: Vec<String> = (0..volumes.len()).map(|v| format!("v{v}")).collect();
    std::fs::write(
        dir.join(format!("db/db.{letter}al")),
        format!("#\nTITLE uh{name}\nDBLIST {}\n{alias}", list.join(" ")),
    )
    .unwrap();
    if let Some(volume) = rewritten {
        let index = dir.join(format!("db/v{volume}.{letter}in"));
        rewrite_index_count(&index, 2, u32::MAX);
    }
    std::fs::write(dir.join("q.faa"), format!(">q0\n{}\n", seeded_protein(11))).unwrap();
}

/// A database of `unheld_db` (its `name`, `volumes`, `rewritten` and `alias`), of proteins and of
/// codons. `blastdbcmd -entry DUP00001.1` looks S, the sequence `oid`, up by its id and writes NCBI's
/// line and its warning of the read of O's header. psiblast and TBLASTN with the query S write
/// NCBI's lines `hits` in `-outfmt "6 std stitle"`: each hit is its own record, so they look no id up
/// and never read O (PD-LOSAT-NCBI-DEFECTS, line RG-ID); NCBI's searches look S up and write the
/// warning too (2.17.0, all of them, 2027-01-03).
fn assert_lookup(
    (name, volumes, rewritten, alias): (&str, &[&[(&str, u64)]], Option<usize>, &str),
    oid: u32,
    hits: [&str; 2],
    what: &str,
) {
    // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
    let warning = losat::wording::losat_text(UTF8_WARNING);
    for (program, nucleotide, hits, letters) in [
        ("psiblast", false, hits[0], 120),
        ("tblastn", true, hits[1], 360),
    ] {
        let dir = scratch(&format!("unheld-{name}-{program}"));
        unheld_db(&dir, nucleotide, name, volumes, rewritten, alias);
        let args = [
            program,
            "-db",
            "db/db",
            "-query",
            "q.faa",
            "-outfmt",
            "6 std stitle",
        ];
        let search = losat_in(&dir, &args);
        assert_output(&search, 0, hits, "", &format!("{program}: {what}"));
        let args = [
            "blastdbcmd",
            "-db",
            "db/db",
            "-dbtype",
            if nucleotide { "nucl" } else { "prot" },
            "-entry",
            "DUP00001.1",
            "-outfmt",
            "%o %a %l %t",
        ];
        let line = format!("{oid} DUP00001.1 {letters} subject record\n");
        let what = format!("blastdbcmd, {letters} letters: {what}");
        assert_output(&losat_in(&dir, &args), 0, &line, &warning, &what);
    }
}

/// The lookup of the id `gb|DUP00001.1|` checks the version of each candidate that a volume's ISAM
/// gives (NCBI's `x_CheckVersions`), reading its header: O's, whose UTF8String title NCBI's load of the id warns of (803.10), though no OID names O. Database
/// `puf` of `probe_uh.py` (NCBI rows `puf_blastp_*`, 2 runs each): volumes `[F1 F2]` with the
/// count 2^32 - 1, `[O F3]` and `[S F4]`; O is the second volume's local OID 0, OID -1. LOSAT read
/// the sequence of O's OID or ordinal id instead and missed the warning (a debug build panicked).
#[test]
fn a_lookup_warns_of_the_utf8string_of_a_candidate_that_no_oid_names() {
    let volumes: &[&[_]] = &[&[F1, F2], &[O, F3], &[S, F4]];
    assert_lookup(("uf", volumes, Some(0), ""), 1, S_HITS, "O at OID -1");
}

/// As above, O past the last OID: database `pul` (rows `pul_blastp_*`): volumes `[F1 F2]`, `[S3
/// O]` and `[F3 F4]` with the count 2^32 - 1, so that OIDs 0 to 2 are the first four records'
/// and O, the second volume's local OID 1, is OID 3. LOSAT refused the search ("ordinal id 3 is
/// outside the database").
#[test]
fn a_lookup_warns_of_the_utf8string_of_a_candidate_past_the_last_oid() {
    let volumes: &[&[_]] = &[&[F1, F2], &[S3, O], &[F3, F4]];
    assert_lookup(("ul", volumes, Some(2), ""), 2, S_HITS, "O at OID 3");
}

/// As above, O left out by the alias file's OID range: database `prf` (rows `prf_blastp_*`):
/// volumes `[O F1]` and `[S F2]`, `FIRST_OID 2` and `LAST_OID 4`. LOSAT read the sequence that
/// O's OID 0 maps to among the included ones (F1) and missed the warning.
#[test]
fn a_lookup_warns_of_the_utf8string_of_a_candidate_that_the_alias_range_leaves_out() {
    let volumes: &[&[_]] = &[&[O, F1], &[S, F2]];
    let hits = [
        "q0\tDUP00001.1\t100.000\t120\t0\t0\t1\t120\t1\t120\t1.63e-95\t258\tsubject record\n\
         q0\tFIL00001.1\t40.000\t20\t9\t1\t51\t67\t82\t101\t8.3\t12.3\tfiller 1\n",
        "q0\tDUP00001.1\t100.000\t120\t0\t0\t1\t120\t1\t360\t1.81e-95\t258\tsubject record\n",
    ];
    let range = "FIRST_OID 2\nLAST_OID 4\n";
    assert_lookup(
        ("rf", volumes, None, range),
        2,
        hits,
        "O out of the alias range",
    );
}

const EMPTY_DB_WARNINGS: &str =
    "Warning: [blastp] Query_1 q1: Filtering resulted in an empty database. \n\
     Warning: [blastp] Query_2 q2: Filtering resulted in an empty database. \n";

const NEGATIVE_OID_LIST_TEXT: &str =
    "unsupported database: an id list or alias filter over a database with a volume of 2^31 \
     sequences or more reaches a negative OID or goes outside the OID bit set";

fn assert_list_refused(output: &Run, what: &str) {
    let stderr = &output.stderr;
    assert_ne!(output.code, Some(0), "{what}: {stderr}");
    assert!(output.stdout.is_empty(), "{what}: stdout={}", output.text());
    assert!(
        stderr.contains(NEGATIVE_OID_LIST_TEXT),
        "{what}: stderr={stderr}"
    );
}

/// Lists and alias filters on mixed `>= 2^31` version 4 databases (PD-LOSAT-NCBI-DEFECTS):
/// NCBI crashes (SIGSEGV) on negative lists whose scan hits an OID below 0 (`u122`, `t232`), on
/// positive lists that translate an id to OID `-2` or below (`t232`), and on alias `SEQIDLIST` /
/// `GILIST` whose bit set allocates 0 through -1 or a volume count of -8 or less; fails
/// (`std::bad_alloc` or SIGSEGV) on any list or alias filter when the signed total OID count is
/// negative (`wf2`); and writes past its allocated `m_Bits` byte buffer (`ClearBit`, Valgrind
/// `Invalid read/write`) when a negative list clears an OID at or above eight times the allocated
/// byte count. Where NCBI returns rc 0 with no memory error (such as `ul2` `[2, 2, -1]` user lists
/// and alias filters, `u122`/`t232` positive lists at OID `-1` or above, and `b276` `[2, 7, -6]`
/// slow `IntersectWith`), LOSAT matches NCBI byte-for-byte.
fn blastp_fmt6(dir: &Path, db: &str, extra: &[&str]) -> Run {
    let mut args = vec!["blastp", "-db", db, "-query", "q.faa", "-outfmt", "6"];
    args.extend_from_slice(extra);
    losat_in(dir, &args)
}

fn assert_blastp_refused(dir: &Path, cases: &[(&str, &[&str], &str)]) {
    for &(db, extra, label) in cases {
        assert_list_refused(&blastp_fmt6(dir, db, extra), label);
    }
}

#[test]
fn lists_over_negative_oids_are_refused_while_oid_minus_1_and_nonnegative_scans_match_ncbi() {
    // 1. u122 = [-1, 2, 2]: OID -1 in -seqidlist matches NCBI; OID 0 hits; negative list & alias
    //    SEQIDLIST refused.
    let dir = scratch("list-u122");
    mixed_db(&dir, 0);
    for (rel, body) in [
        ("q.faa", QUERIES),
        ("v1_0.txt", "XP_100100.1\n"),
        ("v1_1.txt", "XP_100101.1\n"),
        ("v2_0.txt", "XP_100200.1\n"),
        ("miss.txt", "XP_999999.1\n"),
    ] {
        write_file(&dir, rel, body);
    }
    write_mix_alias(&dir, "al_si", "SEQIDLIST ../v2_0.txt\n");

    assert_output(
        &blastp_fmt6(&dir, "db/db", &["-seqidlist", "v1_0.txt"]),
        0,
        "",
        EMPTY_DB_WARNINGS,
        "u122 OID -1",
    );
    assert_output(
        &blastp_fmt6(&dir, "db/db", &["-seqidlist", "v1_1.txt"]),
        0,
        "q1\tXP_100101.1\t100.000\t30\t0\t0\t1\t30\t10\t39\t1.73e-22\t65.5\n\
         q2\tXP_100101.1\t100.000\t30\t0\t0\t1\t30\t20\t49\t1.35e-22\t65.9\n",
        "",
        "u122 OID 0",
    );
    assert_blastp_refused(
        &dir,
        &[
            (
                "db/db",
                &["-negative_seqidlist", "v2_0.txt"],
                "u122 neg v2_0",
            ),
            (
                "db/db",
                &["-negative_seqidlist", "miss.txt"],
                "u122 neg miss",
            ),
            ("db/al_si", &[], "u122 alias SEQIDLIST"),
        ],
    );

    // 2. t232 = [-2, 3, 2] with GIs: OID -2 refused for both -seqidlist and -gilist; OID -1 gives
    //    empty-database warnings; negative seqid/GI lists refused.
    let dir = scratch("list-t232");
    for (volume, size) in [(0usize, 3usize), (1, 3), (2, 2)] {
        let fasta: String = (0..size)
            .map(|i| {
                let gi = 100_000 + volume * 100 + i;
                format!(
                    ">gi|{gi}|ref|XP_100{volume}{i:02}.1| vol{volume} seq{i}\n{}\n",
                    BODIES[(volume * 2 + i) % BODIES.len()]
                )
            })
            .collect();
        make_volume(&dir, "prot", volume, &fasta);
    }
    write_mix_alias(&dir, "db", "");
    rewrite_count(&dir, 0, 3, u32::MAX - 1);
    for (rel, body) in [
        ("q.faa", QUERIES),
        ("si_m2.txt", "XP_100100.1\n"),
        ("si_m1.txt", "XP_100101.1\n"),
        ("si_v2.txt", "XP_100200.1\n"),
        ("gi_m2.txt", "100100\n"),
        ("gi_m1.txt", "100101\n"),
        ("gi_v2.txt", "100200\n"),
    ] {
        write_file(&dir, rel, body);
    }
    assert_blastp_refused(
        &dir,
        &[
            ("db/db", &["-seqidlist", "si_m2.txt"], "t232 pos si OID -2"),
            (
                "db/db",
                &["-negative_seqidlist", "si_v2.txt"],
                "t232 neg si",
            ),
            ("db/db", &["-gilist", "gi_m2.txt"], "t232 pos gi OID -2"),
            ("db/db", &["-negative_gilist", "gi_v2.txt"], "t232 neg gi"),
        ],
    );
    for (flag, file, label) in [
        ("-seqidlist", "si_m1.txt", "t232 pos si OID -1"),
        ("-gilist", "gi_m1.txt", "t232 pos gi OID -1"),
    ] {
        let out = blastp_fmt6(&dir, "db/db", &[flag, file]);
        assert_output(&out, 0, "", EMPTY_DB_WARNINGS, label);
    }

    // 3. wf2 = [2^31, 2, 2] (negative signed total): every user list and alias filter refused.
    let dir = scratch("list-wf2");
    mixed_db(&dir, 0);
    rewrite_count(&dir, 0, u32::MAX as usize, 1u32 << 31);
    for (rel, body) in [("q.faa", QUERIES), ("wf2_id.txt", "XP_100200.1\n")] {
        write_file(&dir, rel, body);
    }
    write_mix_alias(&dir, "al_range", "FIRST_OID 1\nLAST_OID 3\n");
    assert_blastp_refused(
        &dir,
        &[
            ("db/db", &["-seqidlist", "wf2_id.txt"], "wf2 pos si"),
            (
                "db/db",
                &["-negative_seqidlist", "wf2_id.txt"],
                "wf2 neg si",
            ),
            ("db/al_range", &[], "wf2 alias range"),
        ],
    );

    // 4. ul2 = [2, 2, -1]: `m_AllBits` expands to `[0, 4)` (1 byte = 8 bits), so all user lists
    //    and alias filters stay in bounds and match NCBI BLAST+ 2.17.0 byte-for-byte (including
    //    `x_ScanTotals` counting OID 3 when OID 2 is excluded or alias `SEQIDLIST` selects OID 3).
    let dir = scratch("list-ul2");
    mixed_db(&dir, 2);
    for (rel, body) in [
        ("q.faa", QUERIES),
        ("v0_0.txt", "XP_100000.1\n"),
        ("v1_0.txt", "XP_100100.1\n"),
        ("ul2_cut.txt", "XP_100101.1\n"),
        ("miss.txt", "XP_999999.1\n"),
    ] {
        write_file(&dir, rel, body);
    }
    write_mix_alias(&dir, "al_si", "SEQIDLIST ../v0_0.txt\n");
    write_mix_alias(&dir, "al_si_cut", "SEQIDLIST ../ul2_cut.txt\n");
    write_mix_alias(&dir, "al_range", "FIRST_OID 1\nLAST_OID 2\n");
    const UL2_POS0: &str = "q1\tXP_100000.1\t100.000\t30\t0\t0\t1\t30\t4\t33\t1.50e-22\t65.5\n\
         q2\tXP_100000.1\t100.000\t30\t0\t0\t1\t30\t14\t43\t1.15e-22\t65.9\n";
    assert_output(
        &blastp_fmt6(&dir, "db/db", &["-seqidlist", "v0_0.txt"]),
        0,
        UL2_POS0,
        "",
        "ul2 pos si OID 0",
    );
    assert_output(
        &blastp_fmt6(&dir, "db/db", &["-seqidlist", "ul2_cut.txt"]),
        0,
        "",
        EMPTY_DB_WARNINGS,
        "ul2 pos si cut OID 3",
    );
    assert_output(
        &blastp_fmt6(&dir, "db/db", &["-negative_seqidlist", "v0_0.txt"]),
        0,
        "q1\tXP_100001.1\t100.000\t30\t0\t0\t1\t30\t6\t35\t3.53e-22\t65.5\n\
         q1\tXP_100100.1\t100.000\t30\t0\t0\t1\t30\t8\t37\t3.81e-22\t65.5\n\
         q2\tXP_100001.1\t100.000\t30\t0\t0\t1\t30\t16\t45\t2.68e-22\t65.5\n\
         q2\tXP_100100.1\t100.000\t30\t0\t0\t1\t30\t18\t47\t2.96e-22\t65.5\n",
        "",
        "ul2 neg si OID 0",
    );
    assert_output(
        &blastp_fmt6(&dir, "db/db", &["-negative_seqidlist", "v1_0.txt"]),
        0,
        "q1\tXP_100000.1\t100.000\t30\t0\t0\t1\t30\t4\t33\t4.76e-22\t65.5\n\
         q1\tXP_100001.1\t100.000\t30\t0\t0\t1\t30\t6\t35\t5.26e-22\t65.5\n\
         q2\tXP_100000.1\t100.000\t30\t0\t0\t1\t30\t14\t43\t3.66e-22\t65.9\n\
         q2\tXP_100001.1\t100.000\t30\t0\t0\t1\t30\t16\t45\t3.99e-22\t65.5\n",
        "",
        "ul2 neg si OID 2 (leaks OID 3 into totals)",
    );
    assert_output(
        &blastp_fmt6(&dir, "db/db", &["-negative_seqidlist", "miss.txt"]),
        0,
        "q1\tXP_100000.1\t100.000\t30\t0\t0\t1\t30\t4\t33\t4.70e-22\t65.5\n\
         q1\tXP_100001.1\t100.000\t30\t0\t0\t1\t30\t6\t35\t5.19e-22\t65.5\n\
         q1\tXP_100100.1\t100.000\t30\t0\t0\t1\t30\t8\t37\t5.61e-22\t65.5\n\
         q2\tXP_100000.1\t100.000\t30\t0\t0\t1\t30\t14\t43\t3.61e-22\t65.9\n\
         q2\tXP_100001.1\t100.000\t30\t0\t0\t1\t30\t16\t45\t3.94e-22\t65.5\n\
         q2\tXP_100100.1\t100.000\t30\t0\t0\t1\t30\t18\t47\t4.36e-22\t65.5\n",
        "",
        "ul2 neg si absent",
    );
    assert_output(
        &blastp_fmt6(&dir, "db/al_si", &[]),
        0,
        UL2_POS0,
        "",
        "ul2 alias SEQIDLIST OID 0",
    );
    assert_output(
        &blastp_fmt6(&dir, "db/al_si_cut", &[]),
        0,
        "",
        "",
        "ul2 alias SEQIDLIST OID 3",
    );
    assert_output(
        &losat_in(
            &dir,
            &[
                "blastdbcmd",
                "-db",
                "db/al_si_cut",
                "-dbtype",
                "prot",
                "-entry",
                "all",
                "-outfmt",
                "%o %a %l",
            ],
        ),
        0,
        "3 XP_100101.1 54\n",
        "",
        "ul2 alias SEQIDLIST OID 3 blastdbcmd -entry all",
    );
    let ul2_range = losat_in(
        &dir,
        &[
            "blastdbcmd",
            "-db",
            "db/al_range",
            "-dbtype",
            "prot",
            "-entry",
            "all",
            "-outfmt",
            "%o %a %l",
        ],
    );
    assert_output(
        &ul2_range,
        0,
        "0 XP_100000.1 48\n1 XP_100001.1 50\n",
        "",
        "ul2 alias range",
    );
}

fn make_sized_volumes(dir: &Path, sizes: &[usize], linear_bodies: bool) {
    let mut seq_index = 0usize;
    for (volume, &size) in sizes.iter().enumerate() {
        let fasta: String = (0..size)
            .map(|i| {
                let idx = if linear_bodies {
                    let cur = seq_index;
                    seq_index += 1;
                    cur
                } else {
                    volume * 2 + i
                };
                let body = BODIES[idx % BODIES.len()];
                format!(">ref|XP_100{volume}{i:02}.1| vol{volume} seq{i}\n{body}\n")
            })
            .collect();
        make_volume(dir, "prot", volume, &fasta);
    }
}

/// Out-of-bounds `ClearBit` (`u5l`, counts `[2, 2, 2, 2, -1]`), slow `IntersectWith` (`b276`,
/// counts `[2, 7, -6]`), and `std::bad_alloc` alias `SEQIDLIST` (`[2, 9, -8]`): LOSAT refuses only
/// where NCBI writes past `m_Bits` (Valgrind `Invalid read/write`) or throws `std::bad_alloc`, and
/// matches NCBI byte-for-byte on every deterministic in-bounds case.
#[test]
fn cut_off_volume_lists_refuse_only_oob_clears_and_bad_alloc() {
    // 1. u5l = [2, 2, 2, 2, -1]: `m_AllBits` has range `[0, 8)` (1 byte = 8 bits). Excluding
    //    vol 4 local 0 (OID 8 >= 8) writes past `m_Bits` in NCBI (Valgrind `Invalid read of
    //    size 1`) and is refused; excluding OID 0 stays in bounds and matches NCBI.
    let dir = scratch("list-u5l");
    make_sized_volumes(&dir, &[2, 2, 2, 2, 2], true);
    write_file(&dir, "db/db.pal", "#\nTITLE mixdb\nDBLIST v0 v1 v2 v3 v4\n");
    rewrite_count(&dir, 4, 2, u32::MAX);
    write_file(&dir, "q.faa", QUERIES);
    write_file(&dir, "v4_0.txt", "XP_100400.1\n");
    write_file(&dir, "v0_0.txt", "XP_100000.1\n");
    assert_list_refused(
        &blastp_fmt6(&dir, "db/db", &["-negative_seqidlist", "v4_0.txt"]),
        "u5l neg si OID 8 >= 8 OOB",
    );
    let in_bounds = blastp_fmt6(&dir, "db/db", &["-negative_seqidlist", "v0_0.txt"]);
    assert_eq!(in_bounds.code, Some(0), "u5l neg si OID 0");
    assert_eq!(
        in_bounds.text().lines().count(),
        12,
        "u5l neg si OID 0 lines"
    );

    // 2. b276 = [2, 7, -6]: `m_AllBits` has `[0, 9)` (2 bytes) vs `gilist_oids` `[0, 3)` (1 byte),
    //    taking NCBI's slow `IntersectWith` loop: `-seqidlist` of OID 1 keeps both OID 0 and OID 1
    //    in `x_ScanTotals` while `DeflineRule` drops OID 0's hit, giving E-value 3.39e-22 / 2.57e-22.
    let dir = scratch("list-b276");
    make_sized_volumes(&dir, &[2, 7, 2], false);
    write_mix_alias(&dir, "db", "");
    rewrite_count(&dir, 2, 2, u32::MAX - 5);
    write_file(&dir, "q.faa", QUERIES);
    write_file(&dir, "v0_1.txt", "XP_100001.1\n");
    assert_output(
        &blastp_fmt6(&dir, "db/db", &["-seqidlist", "v0_1.txt"]),
        0,
        "q1\tXP_100001.1\t100.000\t30\t0\t0\t1\t30\t6\t35\t3.39e-22\t65.5\n\
         q2\tXP_100001.1\t100.000\t30\t0\t0\t1\t30\t16\t45\t2.57e-22\t65.5\n",
        "",
        "b276 pos si OID 1 slow IntersectWith",
    );
    // Changing volume 2 to -8 (with volume 1 count 9 -> total 3) makes alias `SEQIDLIST`
    // throw `std::bad_alloc` in `CSeqDB_BitSet::x_Alloc`: LOSAT refuses it.
    let dir2 = scratch("list-b298");
    make_sized_volumes(&dir2, &[2, 9, 2], false);
    write_mix_alias(&dir2, "al_si", "SEQIDLIST ../v0_1.txt\n");
    rewrite_count(&dir2, 2, 2, u32::MAX - 7);
    write_file(&dir2, "q.faa", QUERIES);
    write_file(&dir2, "v0_1.txt", "XP_100001.1\n");
    assert_list_refused(
        &blastp_fmt6(&dir2, "db/al_si", &[]),
        "b298 alias SEQIDLIST bad_alloc",
    );
}
