use super::*;
use crate::algorithm::blastp::hsp::{BlastpHsp, BlastpHspList};
use crate::config::{ProteinScoringSpec, ScoringMatrix};
#[cfg(unix)]
use crate::seqdb::SeqDbError;
use crate::stats::lookup_protein_params;
use crate::utils::random_tests::Random;

/// Every subject loaded by the run (`ListedTitles::check_reported_titles`; `shared::RunReads`
/// answers so where no subject may be read by no load).
fn every_loaded(_: usize) -> shared::RankReads {
    shared::RankReads::Loaded
}

/// NCBIstdaa code of pyrrolysine (O).
const NCBISTDAA_O: u8 = 26;

fn fixture(name: &str) -> String {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/seqdb/db")
        .join(name)
        .to_str()
        .expect("fixture path is UTF-8")
        .to_string()
}

fn open(name: &str) -> BlastpDatabase {
    BlastpDatabase::open(fixture(name), &ApplicationSettings::default(), "BLASTP")
        .unwrap_or_else(|error| panic!("{name}: {error:#}"))
}

// The byte-by-byte test that `holds_non_residue_byte` makes.
fn holds_non_residue_byte_by_byte(bytes: &[u8]) -> bool {
    bytes
        .iter()
        .any(|&residue| usize::from(residue) >= BLASTAA_SIZE)
}

// Lengths across vectors of 16 and 32 bytes, gap bytes from none to all, O, the last residue
// (27), the first byte that is none (28) and 255: the flag is that of the byte-by-byte test.
#[test]
fn holds_non_residue_byte_gives_the_value_of_the_byte_by_byte_test() {
    let mut random = Random::xorshift(0x9e37_79b9_7f4a_7c15);
    let mut flagged = 0usize;
    for length in [0usize, 1, 2, 223, 224, 225, 447, 448, 449, 1_000, 4_096] {
        for gap_every in [0u64, 1, 2, 7, 300] {
            for wrong in [None, Some(27u8), Some(28), Some(255)] {
                let bytes: Vec<u8> = (0..length)
                    .map(|_| {
                        let r = random.next();
                        if gap_every != 0 && r.is_multiple_of(gap_every) {
                            NCBISTDAA_GAP
                        } else if r.is_multiple_of(11) {
                            NCBISTDAA_O
                        } else if r.is_multiple_of(97) {
                            wrong.unwrap_or(1)
                        } else {
                            1 + (r % 25) as u8
                        }
                    })
                    .collect();
                let expected = holds_non_residue_byte_by_byte(&bytes);
                flagged += usize::from(expected);
                assert_eq!(
                    holds_non_residue_byte(&bytes),
                    expected,
                    "length {length}, a gap every {gap_every}, {wrong:?}"
                );
            }
        }
    }
    assert!(flagged > 20, "cases with a byte of 28 or more: {flagged}");
    // Every byte a gap.
    assert!(!holds_non_residue_byte(&[NCBISTDAA_GAP; 1_000]));
    // A byte of 28 alone: second, after the first vectors, last of the input.
    for (length, at) in [(2usize, 1usize), (300, 224), (511, 510)] {
        let mut bytes = vec![1u8; length];
        bytes[at] = 28;
        assert!(holds_non_residue_byte(&bytes), "28 at {at} of {length}");
    }
    // O and J, the last two residues.
    let mut bytes = vec![1u8; 300];
    bytes[223] = NCBISTDAA_O;
    bytes[224] = 27;
    assert!(!holds_non_residue_byte(&bytes));
}

fn blosum62_gapped() -> KarlinParams {
    lookup_protein_params(&ProteinScoringSpec {
        matrix: ScoringMatrix::Blosum62,
        gap_open: 11,
        gap_extend: 1,
    })
}

// NCBI BLAST+ 2.17.0, `blastp -db sp_1k -query q1.faa -num_threads 1` (1,000 sequences,
// 357,308 letters; a query of 379 letters): `Effective search space used: 84653016`,
// and with `-dbsize 1000000000`: `245967282000` (the task's
// logs/db3_probe_cli1.log, cases dbsize.db.fmt0_none and dbsize.db.fmt0).
#[test]
fn search_space_is_the_one_of_ncbis_footer() {
    let params = blosum62_gapped();
    let (space, exact) =
        blastp_database_search_space(379, 357_308, 1_000, &params, "BLASTP").unwrap();
    assert_eq!(exact, 84_653_016);
    assert_eq!(space.effective_space, 84_653_016.0);
    let adj = space.length_adjustment;
    assert_eq!(
        space.effective_space,
        ((379 - adj) * (357_308 - 1_000 * adj)) as f64
    );
    let (space, exact) =
        blastp_database_search_space(379, 1_000_000_000, 1_000, &params, "BLASTP").unwrap();
    assert_eq!(exact, 245_967_282_000);
    assert_eq!(space.effective_space, 245_967_282_000.0);
    let adj = space.length_adjustment;
    assert_eq!(
        space.effective_space,
        ((379 - adj) * (1_000_000_000 - 1_000 * adj)) as f64
    );
}

// blast_setup.c:821-844: the adjustment is taken off the query once and off the
// database once per sequence.
#[test]
fn search_space_of_a_small_database_length() {
    let params = blosum62_gapped();
    // `-dbsize 1`: no length adjustment is possible (blast_stat.c: c < 0), so the
    // search space is the query length.
    let (space, exact) = blastp_database_search_space(379, 1, 1_000, &params, "BLASTP").unwrap();
    assert_eq!((space.length_adjustment, exact), (0, 379));
    // A total of five letters per sequence.
    let (space, exact) =
        blastp_database_search_space(379, 5_000, 1_000, &params, "BLASTP").unwrap();
    assert_eq!(space.length_adjustment, 4);
    assert_eq!(space.effective_space, 1_000.0 * 375.0);
    assert_eq!(exact, 1_000 * 375);
}

// NCBI's `Int8` product overflows for such a `-dbsize`; LOSAT rejects it.
#[test]
fn search_space_beyond_int8_is_rejected() {
    let error = blastp_database_search_space(
        379,
        9_000_000_000_000_000_000,
        1_000,
        &blosum62_gapped(),
        "BLASTP",
    )
    .unwrap_err();
    assert!(
        format!("{error:#}").contains("overflows NCBI BLAST+'s 64-bit effective search space"),
        "{error:#}"
    );
}

#[test]
fn database_numbers_come_from_the_index_files() {
    // LOSAT/tests/seqdb/expected/prot_mv.info.tsv (blastdbcmd -info).
    let database = open("prot_mv");
    assert_eq!(database.num_sequences(), 10);
    assert_eq!(database.total_letters(), 801);
    let shown = database.pairwise_database();
    assert_eq!(shown.definition, b"protein in volumes");
    assert_eq!(shown.databases[0].date, b"Oct 12, 2026  4:12 PM");
    assert_eq!((shown.num_sequences, shown.total_letters), (10, 801));
    // The name is the `-db` value as given.
    assert_eq!(database.name(), fixture("prot_mv").as_bytes());
}

/// A copy of the volume `prot_v4` (2 or more sequences) in a new directory whose index file has
/// its title padded with NULs so that `inside` bytes of its offset arrays lie inside its first
/// 4 KiB page, cut at 4096, and the header's total length written as 0 when `total_0`; the
/// directory and the volume's path.
fn prot_v4_at_the_page_end(
    inside: usize,
    total_0: bool,
) -> (crate::utils::test_dir::TempDir, String) {
    let from = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db");
    let dir = crate::utils::test_dir::TempDir::unique("blastp-total0");
    for entry in std::fs::read_dir(&from).unwrap() {
        let name = entry.unwrap().file_name().into_string().unwrap();
        if name.starts_with("prot_v4.") {
            std::fs::copy(from.join(&name), dir.join(&name)).unwrap();
        }
    }
    let index = dir.join("prot_v4.pin");
    let bytes = std::fs::read(&index).unwrap();
    let word = |at: usize| u32::from_be_bytes(bytes[at..at + 4].try_into().unwrap()) as usize;
    // Version, type, title, date, count, total length (8 bytes), longest.
    let title_end = 12 + word(8);
    let count_at = title_end + 4 + word(title_end);
    let pad = 4096 - inside - (count_at + 16);
    let mut padded = bytes[..8].to_vec();
    padded.extend(((word(8) + pad) as u32).to_be_bytes());
    padded.extend(&bytes[12..title_end]);
    padded.extend(vec![0u8; pad]);
    padded.extend(&bytes[title_end..]);
    padded.truncate(4096);
    if total_0 {
        padded[count_at + pad + 4..count_at + pad + 12].fill(0);
    }
    std::fs::write(&index, padded).unwrap();
    let path = dir.join("prot_v4").to_str().unwrap().to_string();
    (dir, path)
}

/// A total length of 0 makes the statistics read the length of OID 0 (`BLAST_GapAlignSetUp`),
/// which BLASTP takes where NCBI makes its formatter (`read_at_formatter`; line RG item T8n,
/// line D35-E1), not where it opens its database: with the header array and the start of OID 0
/// inside the page and its end past it, the open succeeds and the reads at the formatter refuse
/// that read with the one text of a read past the page (NCBI BLAST+ 2.17.0 reads memory past its
/// mapping there); the same file with its total opens. With only the last offset past the page,
/// the statistics hold the length of OID 0 and 1 sequence, as NCBI's setup does.
#[test]
fn a_total_of_0_reads_oid_0_where_blastp_makes_its_formatter() {
    let settings = ApplicationSettings::default();
    let count = open("prot_v4").num_sequences() as usize;
    assert!(count >= 2);
    let (_dir, path) = prot_v4_at_the_page_end(4 * (count + 1) + 4, true);
    let opened = BlastpDatabase::open_restricted(
        path.as_bytes(),
        &settings,
        "BLASTP",
        None,
        None,
        crate::seqdb::SearchProfiles::None,
        &mut crate::report::archive::RunDiagnostics::new(&mut std::io::sink(), None),
    )
    .expect("the opening reads no length of OID 0");
    let error = format!("{:#}", opened.read_at_formatter().err().unwrap());
    assert!(
        error.contains(
            "the index file ends inside its offset arrays (8 bytes wanted at offset 4092"
        ) && error.ends_with("this database is not supported by LOSAT's BLASTP"),
        "{error}"
    );
    let (_dir, path) = prot_v4_at_the_page_end(4 * (count + 1) + 4, false);
    assert!(BlastpDatabase::open(&path, &settings, "BLASTP").is_ok());
    let (_dir, path) = prot_v4_at_the_page_end(8 * (count + 1) - 4, true);
    let database = BlastpDatabase::open(&path, &settings, "BLASTP").unwrap();
    let first = open("prot_v4").seqdb().protein_length(0).unwrap();
    assert_eq!(
        (
            database.total_letters(),
            database.statistics_num_sequences()
        ),
        (i64::from(first), 1)
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:904-911
// An alias file's `LENGTH` of 2^32 letters or more over the 23 sequences of
// `tests/db_search/taxfilter/tfp` (`tests/db_search/dbcounts`, rows db.cnt.l4295.bp.*,
// db.cnt.l4294.bp.0 and db.cnt.avg2p32.bp_c0) is NCBI's `Int8` on every target, wasm32's
// 32-bit `usize` included.
#[test]
fn totals_of_2_to_the_32_letters_or_more_are_held_whole() {
    for (name, total) in [
        ("l4295", 4_294_967_296_000_000_000),
        ("l4294", 4_294_967_295_999_999_999),
        ("avg2p32", 98_784_247_808),
    ] {
        assert!(total > i64::from(u32::MAX), "{name}");
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/dbcounts")
            .join(name);
        let database = BlastpDatabase::open(
            path.to_str().unwrap(),
            &ApplicationSettings::default(),
            "BLASTP",
        )
        .unwrap_or_else(|error| panic!("{name}: {error:#}"));
        assert_eq!(
            (
                database.total_letters(),
                database.statistics_num_sequences()
            ),
            (total, 23),
            "{name}"
        );
        let shown = database.pairwise_database();
        assert_eq!(
            (shown.num_sequences, shown.total_letters),
            (23, total),
            "{name}"
        );
    }
}

// align_format_util.cpp:385-387: an empty title is shown as the name.
// (A path in the system's temporary directory or in an error text: Unix spelling.)
#[cfg(unix)]
#[test]
fn a_database_without_a_title_shows_its_name() {
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-db-notitle-{}-{:?}",
        crate::utils::test_dir::process_id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    // The fixture's index with an empty title: version, type, title length 0, then
    // the rest of the file after the stored title.
    let index = std::fs::read(fixture("prot_v4") + ".pin").unwrap();
    let title_len = u32::from_be_bytes([index[8], index[9], index[10], index[11]]) as usize;
    let mut untitled = index[..8].to_vec();
    untitled.extend_from_slice(&0u32.to_be_bytes());
    untitled.extend_from_slice(&index[12 + title_len..]);
    // The offsets of the index point into the header and sequence files, not into
    // the index itself, so they stay valid.
    std::fs::write(dir.join("u.pin"), untitled).unwrap();
    std::fs::copy(fixture("prot_v4") + ".psq", dir.join("u.psq")).unwrap();
    std::fs::copy(fixture("prot_v4") + ".phr", dir.join("u.phr")).unwrap();
    let name = dir.join("u").to_str().unwrap().to_string();
    let database = BlastpDatabase::open(&name, &ApplicationSettings::default(), "BLASTP").unwrap();
    assert_eq!(database.pairwise_database().definition, name.as_bytes());
    drop(database);
    std::fs::remove_dir_all(&dir).unwrap();
}

// DECISIONS 3 Q8 of line DBID: NCBI's choice of the Seq-ids of a database with parsed
// Seq-ids depends on SEQ_ID_PREFER_ACCESSION_OVER_GI and SEQ_ID_AVOID_GI. The refusal of the
// blastp family's database (BLASTP, PSIBLAST, RPSBLAST, DELTABLAST) comes where NCBI makes its
// formatter (`read_at_formatter`, line D35-E1): the opening reads no header.
#[test]
fn a_seq_id_variable_refuses_a_database_with_parsed_seqids_only() {
    let settings = ApplicationSettings {
        seq_id_rank_variable: Some("SEQ_ID_AVOID_GI"),
        ..ApplicationSettings::default()
    };
    let open_restricted = |name: &str, program: &'static str| {
        BlastpDatabase::open_restricted(
            fixture(name).as_bytes(),
            &settings,
            program,
            None,
            None,
            crate::seqdb::SearchProfiles::None,
            &mut crate::report::archive::RunDiagnostics::new(&mut std::io::sink(), None),
        )
    };
    open("prot_ids_v4");
    for program in ["BLASTP", "PSIBLAST"] {
        let database = open_restricted("prot_ids_v4", program)
            .expect("the opening of a database with parsed Seq-ids reads no header");
        let Err(error) = database.read_at_formatter() else {
            panic!("{program}: a database with parsed Seq-ids was read with SEQ_ID_AVOID_GI")
        };
        assert_eq!(
            format!("{error:#}"),
            format!("the environment variable SEQ_ID_AVOID_GI, which changes the Seq-ids that NCBI BLAST+ chooses for a database with parsed Seq-ids, is not supported by LOSAT's {program}")
        );
        open_restricted("prot_v4", program)
            .expect("a database without parsed Seq-ids opens with SEQ_ID_AVOID_GI")
            .read_at_formatter()
            .expect("a database without parsed Seq-ids is read with SEQ_ID_AVOID_GI");
    }
}

// The first header of each volume is read where NCBI makes its formatter (`shared::
// check_seqids` in `BlastpDatabase::read_at_formatter`, which the tests' `open` makes; line
// D35-E1), as before line DBID ID2a: a header that LOSAT does not read is refused there, and
// only one with parsed Seq-ids is let through (review 1 of ID2a, M2). A header that NCBI's read
// fails on is not refused: NCBI reads no header at the opening, and fails where a report reads
// it (RG-T5d G3); the volume is classified by its next header.
#[cfg(unix)]
#[test]
fn the_first_header_of_each_volume_is_read_at_the_formatter() {
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-db-badheader-{}-{:?}",
        crate::utils::test_dir::process_id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let header = std::fs::read(fixture("prot_v4") + ".phr").unwrap();
    std::fs::copy(fixture("prot_v4") + ".pin", dir.join("b.pin")).unwrap();
    std::fs::copy(fixture("prot_v4") + ".psq", dir.join("b.psq")).unwrap();
    let name = dir.join("b").to_str().unwrap().to_string();
    let settings = ApplicationSettings::default();
    // NCBI's `Unexpected tag: 17, expected: 16` at byte 0.
    let mut set_of = header.clone();
    set_of[0] = 0x31;
    std::fs::write(dir.join("b.phr"), &set_of).unwrap();
    for program in ["BLASTP", "PSIBLAST"] {
        assert!(
            BlastpDatabase::open(&name, &settings, program).is_ok(),
            "{program}"
        );
    }
    // A UTF8String title, which NCBI's reader takes with its warning once per process
    // (RG-T5d fix 1): the database opens, the header reads, and the reader names the member
    // of the warning, which the run posts once.
    let mut utf8 = header;
    assert_eq!(utf8[6], 0x1a);
    utf8[6] = 0x0c;
    std::fs::write(dir.join("b.phr"), &utf8).unwrap();
    for program in ["BLASTP", "PSIBLAST"] {
        let database = BlastpDatabase::open(&name, &settings, program)
            .unwrap_or_else(|error| panic!("{program}: {error:#}"));
        let headers = shared::HeaderReader::new(&database.db, false);
        shared::read_header(&headers, 0, 3, program).unwrap();
        let read = headers.first_utf8().expect("the UTF8String read").clone();
        assert_eq!(
            read,
            shared::Utf8Read {
                query: 3,
                path: "Blast-def-line-set.E.title".to_string()
            }
        );
        let posts = read
            .post(&database.db, Some("blastp"))
            .expect("the first post");
        // NCBI's text in LOSAT's words (`crate::wording::losat_bytes`).
        assert_eq!(
            posts.text(),
            &*crate::wording::losat_bytes(
                b"Warning: (803.10) [blastp] CObjectIStreamAsnBinary: UTF8String data for VisibleString member Blast-def-line-set.E.title, ASN.1 specification may need an update\n"
            )
        );
        assert!(read.post(&database.db, Some("blastp")).is_none());
        // Once posted, a reader names no member again.
        let again = shared::HeaderReader::new(&database.db, false);
        shared::read_header(&again, 0, 0, program).unwrap();
        assert!(again.first_utf8().is_none());
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// blast_app_util.hpp:185-203 and seqdb.cpp:155-165.
// (A path in the system's temporary directory or in an error text: Unix spelling.)
#[cfg(unix)]
#[test]
fn open_errors_are_ncbis_database_errors_or_losats_refusals() {
    let native = |error: anyhow::Error| {
        let native = error
            .downcast_ref::<NativeError>()
            .unwrap_or_else(|| panic!("not a native error: {error:#}"));
        (
            native.exit,
            String::from_utf8(native.message.clone()).unwrap(),
        )
    };
    let settings = ApplicationSettings::default();
    let Err(error) = BlastpDatabase::open("", &settings, "BLASTP") else {
        panic!("an empty name opened")
    };
    assert_eq!(
        native(error),
        (
            2,
            "LOSAT database error: Database name is required.\n".to_string()
        )
    );
    let Err(error) = BlastpDatabase::open(fixture("no_such_database"), &settings, "BLASTP") else {
        panic!("a missing database opened")
    };
    let (exit, message) = native(error);
    assert_eq!(exit, 2);
    assert!(
        message.starts_with(
            "LOSAT database error: No alias or index file found for protein database ["
        ),
        "{message}"
    );
    // A database with parsed Seq-ids opens for BLASTP and psiblast.
    for program in ["BLASTP", "PSIBLAST"] {
        BlastpDatabase::open(fixture("prot_ids_v4"), &settings, program)
            .unwrap_or_else(|e| panic!("{program} opens a database with parsed Seq-ids: {e:#}"));
    }
}

// local_blast.cpp:240-251 and blast_app_util.hpp:185-203: a reader error of NCBI's own
// is the search stage's text during the preliminary search (`BLAST engine error`,
// exit 3) and the reader's text elsewhere (`BLAST Database error`, exit 2); what the
// reader does not read is LOSAT's refusal in both places.
#[cfg(unix)]
#[test]
fn reader_errors_of_the_search_and_of_the_other_reads() {
    let unreadable = || SeqDbError::Open {
        path: "/data/db.psq".into(),
        source: std::io::Error::from_raw_os_error(13),
    };
    let read = shared::search_read_error(unreadable(), "BLASTP")
        .downcast::<PreliminaryReadError>()
        .expect("NCBI's error of the search stage");
    assert_eq!(read.as_bytes(), b"Database memory map file error");
    assert_eq!(
        read.to_string(),
        "LOSAT engine error: Database memory map file error"
    );
    let native = shared::database_error(unreadable(), "BLASTP");
    let native = native.downcast_ref::<NativeError>().expect("NCBI's error");
    assert_eq!(native.exit, 2);
    assert_eq!(
        native.message,
        b"LOSAT database error: Database memory map file error - CMemoryFile: Cannot memory map file '/data/db.psq':Permission denied\n"
    );
    let too_many = || SeqDbError::Open {
        path: "/data/db.psq".into(),
        source: std::io::Error::from_raw_os_error(24),
    };
    let read = shared::search_read_error(too_many(), "BLASTP")
        .downcast::<PreliminaryReadError>()
        .expect("NCBI's error of the search stage");
    assert_eq!(
        read.as_bytes(),
        b"Too many open files, please raise the open file limit"
    );
    let missing = SeqDbError::NotFound("Error: File (/data/db.psq) not found.".to_string().into());
    let read = shared::search_read_error(missing, "BLASTP")
        .downcast::<PreliminaryReadError>()
        .expect("NCBI's error of the search stage");
    assert_eq!(read.as_bytes(), b"Database memory map file error");
    for refused in [shared::search_read_error, shared::database_error] {
        let error = refused(
            SeqDbError::Unsupported {
                path: "/data/db.pal".into(),
                message: "the alias file filters sequences".to_string(),
            },
            "BLASTP",
        );
        assert!(error.downcast_ref::<NativeError>().is_none());
        assert!(error.downcast_ref::<PreliminaryReadError>().is_none());
        assert!(
            format!("{error:#}").ends_with("; this database is not supported by LOSAT's BLASTP"),
            "{error:#}"
        );
    }
}

// blast_aalookup.c:494-508: NCBI searches a stored O as it is (the lookup meets it as a
// neighbour only, the matrix scores it as X). p03 of the fixture holds every NCBIstdaa
// letter but the gap (`ABCDEFGHIKLMNPQRSTVWXYZUOJMHCENQT`).
#[test]
fn a_search_block_holds_the_stored_letters_o_included() {
    let database = open("prot_v4");
    let range = database.db.next_block(0, u64::MAX).unwrap();
    assert_eq!((range.first_ordinal, range.len()), (0, 10));
    let stored = database.db.read_block(range).unwrap();
    let block = read_search_block(&database.db, range, "BLASTP").unwrap();
    for i in 0..block.len() {
        let expected = stored.protein(i);
        assert_eq!(block.protein(i), expected, "sequence {i}");
        let subject = block_subject(&block, i);
        assert_eq!(subject.aa_len, expected.len());
        assert_eq!(subject.aa_seq.len(), expected.len() + 2);
        assert_eq!(
            (subject.aa_seq[0], subject.aa_seq[expected.len() + 1]),
            (0, 0)
        );
        assert_eq!(&subject.aa_seq[1..=expected.len()], expected);
    }
    let letters: String = block
        .protein(2)
        .iter()
        .map(|&residue| ncbistdaa_to_ascii(residue))
        .collect();
    assert_eq!(letters, "ABCDEFGHIKLMNPQRSTVWXYZUOJMHCENQT");
    assert!(block.protein(2).contains(&NCBISTDAA_O));
}

#[test]
fn a_search_block_with_a_foreign_byte_is_rejected_and_one_with_a_gap_residue_is_not() {
    let database = open("prot_v4");
    let range = database.db.next_block(0, u64::MAX).unwrap();
    // The gap character in sequence 3 (its third residue), and as the whole of sequence 5:
    // residues that NCBI searches (row and column 0 of the matrix).
    let mut block = database.db.read_block(range).unwrap();
    let at = block.protein_bytes_mut().len() - block.protein_bytes_mut().len(); // 0: the leading sentinel
    assert_eq!(block.protein_bytes_mut()[at], 0);
    let offset_of = |block: &SequenceBlock, i: usize| -> usize {
        (0..i).map(|j| block.protein(j).len() + 1).sum::<usize>() + 1
    };
    let position = offset_of(&block, 3) + 2;
    block.protein_bytes_mut()[position] = 0;
    let fifth = offset_of(&block, 5);
    let fifth_len = block.protein(5).len();
    block.protein_bytes_mut()[fifth..fifth + fifth_len].fill(0);
    prepare_search_block(&block, database.db.oid_map(), "BLASTP").unwrap();
    assert_eq!(block.protein(3)[2], 0);
    assert!(block.protein(5).iter().all(|&residue| residue == 0));
    // A byte that is no NCBIstdaa residue in sequence 9.
    let mut block = database.db.read_block(range).unwrap();
    let position = offset_of(&block, 9);
    block.protein_bytes_mut()[position] = 28;
    let error = prepare_search_block(&block, database.db.oid_map(), "BLASTP").unwrap_err();
    assert!(
        format!("{error:#}").starts_with(
            "database sequence 9 holds a byte that is no NCBIstdaa residue at position 1,"
        ),
        "{error:#}"
    );
    // A sentinel that is not NUL (the byte after sequence 0), alone and with a NUL
    // inside sequence 9, so that the count of NUL bytes alone would not show it.
    for compensated in [false, true] {
        let mut block = database.db.read_block(range).unwrap();
        let after_first = offset_of(&block, 1) - 1;
        block.protein_bytes_mut()[after_first] = 1;
        if compensated {
            let inside = offset_of(&block, 9) + 5;
            block.protein_bytes_mut()[inside] = 0;
        }
        let error = prepare_search_block(&block, database.db.oid_map(), "BLASTP").unwrap_err();
        assert!(
            format!("{error:#}").starts_with("database sequence 0 is not between two NUL bytes"),
            "{error:#}"
        );
    }
}

#[test]
fn a_rejected_search_block_of_a_restricted_database_names_the_oid() {
    // prot_v4 through an alias whose range keeps OIDs 2 to 9 (line DBID ordnum): the block's
    // sequence 7 (rank 7) is OID 9.
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat_bp_ordnum_{}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let alias = dir.join("prot_v4_r.pal");
    std::fs::write(
        &alias,
        format!(
            "TITLE prot_v4_r\nDBLIST {}\nFIRST_OID 3\nLAST_OID 10\n",
            fixture("prot_v4")
        ),
    )
    .unwrap();
    let database = BlastpDatabase::open(
        dir.join("prot_v4_r").to_str().unwrap(),
        &ApplicationSettings::default(),
        "BLASTP",
    )
    .unwrap();
    let range = database.db.next_block(0, u64::MAX).unwrap();
    assert_eq!((range.first_ordinal, range.len()), (0, 8));
    let mut block = database.db.read_block(range).unwrap();
    let position = (0..7).map(|j| block.protein(j).len() + 1).sum::<usize>() + 1;
    block.protein_bytes_mut()[position] = 28;
    let error = prepare_search_block(&block, database.db.oid_map(), "BLASTP").unwrap_err();
    assert!(
        format!("{error:#}").starts_with(
            "database sequence 9 holds a byte that is no NCBIstdaa residue at position 1,"
        ),
        "{error:#}"
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The counts of `wanted` that this build can run: one thread only without a pool.
fn thread_counts(wanted: &[usize]) -> Vec<usize> {
    let pool = cfg!(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ));
    wanted.iter().copied().filter(|&n| pool || n == 1).collect()
}

/// A kernel that records what it is given and "finds" every third sequence.
fn recording_kernel(
    window: i32,
    seen: &std::sync::Mutex<Vec<(usize, i32, Vec<u8>)>>,
) -> impl Fn(&mut BlastpSubjectScratch, usize, BlastpSubjectRef<'_>, &mut BlastpSubjectResult) + Sync + '_
{
    move |scratch, s_idx, subject, result| {
        result.reset(s_idx);
        assert_eq!(subject.aa_seq.len(), subject.aa_len + 2);
        seen.lock()
            .unwrap()
            .push((s_idx, scratch.diag_offset, subject.aa_seq.to_vec()));
        scratch.finish_subject(subject.aa_len, window);
        if s_idx % 3 == 0 {
            result.x_compact_hsp_lists.push((
                0,
                BlastpHspList {
                    oid: s_idx as u32,
                    query_index: 0,
                    hsps: vec![test_prelim_hsp(s_idx as u32, 50 + (s_idx as i32 % 2))],
                    best_evalue: 1e-5,
                },
            ));
        }
    }
}

fn test_prelim_hsp(s_idx: u32, raw_score: i32) -> XPrelimHsp {
    use crate::algorithm::blastp::gapalign::BlastpPreliminaryHsp;
    XPrelimHsp {
        hsp: BlastpPreliminaryHsp {
            query_start: 0,
            query_end: 10,
            subject_start: 0,
            subject_end: 10,
            gapped_query_start: 1,
            gapped_subject_start: 1,
            raw_score,
            query_length: 20,
            s_idx,
            ..BlastpPreliminaryHsp::blank()
        },
        e_value: 1e-5,
    }
}

fn test_hsp(s_idx: u32, raw_score: i32) -> BlastpHsp {
    BlastpHsp {
        identity: 100.0,
        length: 10,
        q_start: 1,
        q_end: 10,
        s_start: 1,
        s_end: 10,
        e_value: 1e-5,
        bit_score: 30.0,
        num_ident: 10,
        query_length: 20,
        s_idx,
        raw_score,
        num_positives: 10,
        ..BlastpHsp::blank()
    }
}

fn run_blocks(
    database: &BlastpDatabase,
    threads: usize,
    block_bytes: u64,
    window: i32,
) -> (Vec<(usize, i32, Vec<u8>)>, Vec<u32>) {
    let seen = std::sync::Mutex::new(Vec::new());
    let mut hit_lists: Vec<Option<BlastpHitList<XPrelimHsp>>> = vec![None];
    crate::utils::threading::with_search_pool(threads, "blastp", |pool| {
        search_blocks_of(
            database,
            pool,
            window,
            block_bytes,
            2,
            &|| BlastpSubjectScratch::new(16, 64, window, 21),
            &recording_kernel(window, &seen),
            &mut crate::algorithm::blastp::blast_engine::PrelimCollector {
                x_compact_hit_lists: &mut hit_lists,
                prelim_hitlist_size: 500,
            },
        )
    })
    .unwrap();
    let mut seen = seen.into_inner().unwrap();
    seen.sort_by_key(|entry| entry.0);
    let listed = hit_lists[0]
        .as_ref()
        .map(|list| {
            list.hsplist_array[..list.hsplist_count]
                .iter()
                .map(|l| l.oid)
                .collect()
        })
        .unwrap_or_default();
    (seen, listed)
}

// blast_extend.c:160-172 (the diagonal offset moves by the subject length and the
// window after every subject) and blast_engine.c:1411-1554 (the subjects in the order
// of their ordinal ids): the block driver gives the kernel every sequence once, with
// the diagonal offset of the one-thread order, whatever the block size and the thread
// count, across the six volumes of the fixture.
#[test]
fn blocks_give_every_sequence_the_diagonal_offset_of_the_one_thread_order() {
    let database = open("prot_mv");
    let single = open("prot_v4");
    let window = 40;
    // LOSAT/tests/seqdb/expected/prot_v4.entries.tsv: the lengths in ordinal order.
    let lengths = [61, 1, 33, 46, 130, 88, 45, 46, 51, 300];
    let mut expected_offsets = Vec::new();
    let mut offset = window;
    for length in lengths {
        expected_offsets.push(offset);
        offset += length + window;
    }
    let (reference, reference_listed) = run_blocks(&database, 1, u64::MAX, window);
    assert_eq!(reference.len(), 10);
    for (ordinal, (s_idx, diag_offset, aa_seq)) in reference.iter().enumerate() {
        assert_eq!(*s_idx, ordinal);
        assert_eq!(
            *diag_offset, expected_offsets[ordinal],
            "sequence {ordinal}"
        );
        assert_eq!(aa_seq.len() as i32, lengths[ordinal] + 2);
    }
    assert_eq!(reference_listed.len(), 4);
    // The same sequences from the single-volume fixture.
    assert_eq!(run_blocks(&single, 1, u64::MAX, window).0, reference);
    for threads in thread_counts(&[1, 2, 4]) {
        for block_bytes in [1u64, 64, 200, 1 << 20] {
            for db in [&database, &single] {
                let (seen, listed) = run_blocks(db, threads, block_bytes, window);
                assert_eq!(
                    seen, reference,
                    "{threads} threads, blocks of {block_bytes}"
                );
                assert_eq!(
                    listed, reference_listed,
                    "{threads} threads, blocks of {block_bytes}"
                );
            }
        }
    }
}

// blast_extend.c:168-170: at INT4_MAX / 4 the offset returns to the window.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn the_offset_recurrence_of_a_block_is_the_one_of_the_scratch() {
    let database = open("prot_v4");
    let range = database.db.next_block(0, u64::MAX).unwrap();
    let lengths = [61usize, 1, 33, 46, 130, 88, 45, 46, 51, 300];
    for (start, window) in [
        (40, 40),
        (0, 0),
        (i32::MAX / 4 - 100, 40),
        (i32::MAX / 4, 11),
    ] {
        let mut scratch = BlastpSubjectScratch::new(16, 64, window, 21);
        scratch.diag_offset = start;
        for length in lengths {
            scratch.finish_subject(length, window);
        }
        assert_eq!(
            diag_offset_after(&database.db, range, start, window),
            scratch.diag_offset,
            "from {start} with window {window}"
        );
    }
}

/// EXPERIMENT (LOSAT_X_BPDBCUT): the blocks cut by the database size and the thread count
/// (`database/x_db_cut.rs`) against the blocks of `BLOCK_BYTES`.
mod x_db_cut_blocks {
    use super::super::x_db_cut::{
        x_count_blocks, x_cut_block_bytes, x_db_cut_block_bytes, x_search_blocks_cut,
        x_sequence_bytes,
    };
    use super::*;
    use std::path::{Path, PathBuf};

    type Seen = Vec<(usize, i32, Vec<u8>)>;

    /// What the recording kernel saw (sorted by ordinal id) and the listed ordinal ids of a
    /// search of `database` at `threads` threads in rounds of `blocks_per_thread` blocks per
    /// thread: `search_blocks_of` with blocks of `block_bytes` (`Some`), or the cut's driver
    /// (`None`).
    fn search(
        database: &BlastpDatabase,
        threads: usize,
        blocks_per_thread: usize,
        block_bytes: Option<u64>,
    ) -> Result<(Seen, Vec<u32>)> {
        let driver = match block_bytes {
            None => Driver::Cut,
            Some(block_bytes) => Driver::Of(block_bytes),
        };
        search_with(database, threads, blocks_per_thread, driver)
    }

    /// The drivers of the preliminary stage that the tests call.
    #[derive(Clone, Copy, Debug)]
    enum Driver {
        /// `x_search_blocks_cut`.
        Cut,
        /// `search_blocks_of` with blocks of this many bytes.
        Of(u64),
        /// `x_db_keep::x_search_blocks_kept` with blocks of this many bytes.
        Kept(u64),
        /// `search_blocks_made` (without LOSAT_X_BPDBKEEP) with blocks of this many bytes.
        Made(u64),
        /// `x_db_window::x_search_window` with blocks of this many bytes, the window and the hook.
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        Window(u64, super::super::x_db_window::XWindowSize, Option<XHook>),
    }

    /// What the kernel does before it records a sequence (`Driver::Window`).
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    #[derive(Clone, Copy, Debug)]
    enum XHook {
        /// Sleeps 50 ms at this ordinal id.
        SleepAt(usize),
        /// Panics at this ordinal id.
        PanicAt(usize),
    }

    /// `kernel` after the hook `hook`.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn hooked_kernel<'a>(
        kernel: impl Fn(&mut BlastpSubjectScratch, usize, BlastpSubjectRef<'_>, &mut BlastpSubjectResult)
            + Sync
            + 'a,
        hook: Option<XHook>,
    ) -> impl Fn(&mut BlastpSubjectScratch, usize, BlastpSubjectRef<'_>, &mut BlastpSubjectResult)
           + Sync
           + 'a {
        move |scratch, s_idx, subject, result| {
            match hook {
                Some(XHook::SleepAt(ordinal)) if ordinal == s_idx => {
                    std::thread::sleep(std::time::Duration::from_millis(50));
                }
                Some(XHook::PanicAt(ordinal)) if ordinal == s_idx => {
                    panic!("the kernel's hook at {ordinal}");
                }
                _ => {}
            }
            kernel(scratch, s_idx, subject, result);
        }
    }

    /// `search` with the driver `driver`.
    fn search_with(
        database: &BlastpDatabase,
        threads: usize,
        blocks_per_thread: usize,
        driver: Driver,
    ) -> Result<(Seen, Vec<u32>)> {
        search_to_end(database, threads, blocks_per_thread, driver)
            .map(|(seen, listed, _)| (seen, listed))
    }

    /// `search_with`, and what the driver returns; the kernel counts each sequence.
    fn search_to_end(
        database: &BlastpDatabase,
        threads: usize,
        blocks_per_thread: usize,
        driver: Driver,
    ) -> Result<(Seen, Vec<u32>, ScanEnd)> {
        let window = 40;
        let seen = std::sync::Mutex::new(Vec::new());
        let mut hit_lists: Vec<Option<BlastpHitList<XPrelimHsp>>> = vec![None];
        let end = crate::utils::threading::with_search_pool(threads, "blastp", |pool| {
            let new_scratch = || BlastpSubjectScratch::new(16, 64, window, 21);
            let recording = recording_kernel(window, &seen);
            let kernel = |scratch: &mut BlastpSubjectScratch,
                          s_idx: usize,
                          subject: BlastpSubjectRef<'_>,
                          result: &mut BlastpSubjectResult| {
                scratch.counted += 1;
                recording(scratch, s_idx, subject, result);
            };
            let mut sink = crate::algorithm::blastp::blast_engine::PrelimCollector {
                x_compact_hit_lists: &mut hit_lists,
                prelim_hitlist_size: 500,
            };
            match driver {
                Driver::Cut => x_search_blocks_cut(
                    database,
                    pool,
                    window,
                    blocks_per_thread,
                    &new_scratch,
                    &kernel,
                    &mut sink,
                ),
                Driver::Of(block_bytes) => search_blocks_of(
                    database,
                    pool,
                    window,
                    block_bytes,
                    blocks_per_thread,
                    &new_scratch,
                    &kernel,
                    &mut sink,
                ),
                Driver::Kept(block_bytes) => super::super::x_db_keep::x_search_blocks_kept(
                    database,
                    pool,
                    window,
                    block_bytes,
                    blocks_per_thread,
                    &new_scratch,
                    &kernel,
                    &mut sink,
                ),
                Driver::Made(block_bytes) => search_blocks_made(
                    database,
                    pool,
                    window,
                    block_bytes,
                    blocks_per_thread,
                    &new_scratch,
                    &kernel,
                    &mut sink,
                ),
                #[cfg(all(
                    feature = "parallel",
                    any(not(target_arch = "wasm32"), feature = "wasm-threads")
                ))]
                Driver::Window(block_bytes, size, hook) => {
                    super::super::x_db_window::x_search_window(
                        database,
                        pool,
                        window,
                        block_bytes,
                        size,
                        &new_scratch,
                        &hooked_kernel(kernel, hook),
                        &mut sink,
                    )
                }
            }
        })?;
        let mut seen = seen.into_inner().unwrap();
        seen.sort_by_key(|entry| entry.0);
        let listed = hit_lists[0]
            .as_ref()
            .map(|list| {
                list.hsplist_array[..list.hsplist_count]
                    .iter()
                    .map(|l| l.oid)
                    .collect()
            })
            .unwrap_or_default();
        Ok((seen, listed, end))
    }

    /// The cut of `database` on a pool of `threads` threads.
    fn cut_of(database: &BlastpDatabase, threads: usize) -> u64 {
        crate::utils::threading::with_search_pool(threads, "blastp", |pool| {
            Ok(x_db_cut_block_bytes(database, pool))
        })
        .unwrap()
    }

    /// The letters of the generated database: 300 sequences of 1 to 1,500 letters from a fixed
    /// generator, with sequences of 40,000 and 70,000 letters at ordinal ids 100 and 250.
    fn generated_lengths() -> Vec<usize> {
        let mut random = Random::lcg(0x2545_f491_4f6c_dd1d);
        (0..300)
            .map(|ordinal| match ordinal {
                100 => 40_000,
                250 => 70_000,
                _ => 1 + random.next() as usize % 1_500,
            })
            .collect()
    }

    /// The generated database written by `losat makeblastdb` into a new directory of the test
    /// (`label`), with volumes of at most `max_file_sz` bytes; returns the directory and the
    /// database name.
    fn generated_database(label: &str, max_file_sz: &str) -> (PathBuf, String) {
        const LETTERS: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
        let mut fasta = Vec::new();
        let mut random = Random::lcg(7);
        for (ordinal, length) in generated_lengths().into_iter().enumerate() {
            fasta.extend_from_slice(format!(">s{ordinal} generated\n").as_bytes());
            for i in 0..length {
                fasta.push(random.pick(LETTERS));
                if i % 80 == 79 || i + 1 == length {
                    fasta.push(b'\n');
                }
            }
        }
        let dir = crate::utils::test_dir::temp_dir().join(format!(
            "losat-bpdbcut-{label}-{}",
            crate::utils::test_dir::process_id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let name = dir.join("gen").to_str().unwrap().to_string();
        let args = crate::writedb::makeblastdb::MakedbArgs {
            input: std::ffi::OsString::from("-"),
            input_type: "fasta".to_string(),
            dbtype: "prot".to_string(),
            title: Some(std::ffi::OsString::from("gen")),
            out: Some(std::ffi::OsString::from(&name)),
            blastdb_version: 4,
            max_file_sz: std::ffi::OsString::from(max_file_sz),
            metadata_output_prefix: None,
            oid_masks: None,
            logfile: None,
            parse_seqids: false,
            hash_index: false,
            taxid: None,
            taxid_map: None,
            mask_data: None,
            mask_id: None,
            mask_desc: None,
            gi_mask: false,
            gi_mask_name: None,
            randomize: false,
        };
        let now = crate::writedb::time::LocalTime {
            year: 2026,
            month: 10,
            day: 16,
            hour: 13,
            minute: 30,
            second: 0,
            unix_seconds: 1_792_157_400,
        };
        let (mut log, mut messages) = (Vec::new(), Vec::new());
        let status = crate::writedb::makeblastdb::run_with(
            &args,
            &crate::blastinput::ncbi_environment::ApplicationSettings::default(),
            Some(&now),
            crate::writedb::Platform::host(),
            &mut fasta.as_slice(),
            &mut log,
            &mut messages,
        );
        assert_eq!(
            status,
            0,
            "makeblastdb: {}",
            String::from_utf8_lossy(&messages)
        );
        (dir, name)
    }

    /// EXPERIMENT (LOSAT_X_BPDBKEEP): `cut` with the switch's largest block.
    fn x_keep_cut(cut: u64) -> u64 {
        if crate::seqdb::x_bp_db_keep() {
            cut.min(super::super::x_db_keep::X_KEEP_BLOCK_BYTES)
        } else {
            cut
        }
    }

    fn open_path(name: &str) -> BlastpDatabase {
        BlastpDatabase::open(name, &ApplicationSettings::default(), "BLASTP")
            .unwrap_or_else(|error| panic!("{name}: {error:#}"))
    }

    // The cut of the fixture databases (812 bytes of sequence, one volume or six): one thread
    // keeps 1 MiB, more threads the 4 KiB floor, and every volume is one block either way. The
    // sequence bytes are those of the one-volume sequence file.
    #[test]
    fn the_cut_of_tiny_and_multi_volume_databases() {
        let single = open("prot_v4");
        let volumes = open("prot_mv");
        let psq_bytes = |names: &[&str]| -> u64 {
            names
                .iter()
                .map(|name| std::fs::metadata(fixture(name)).unwrap().len())
                .sum()
        };
        assert_eq!(x_sequence_bytes(&single), psq_bytes(&["prot_v4.psq"]));
        assert_eq!(x_sequence_bytes(&single), 812);
        let mv: Vec<String> = (0..6).map(|v| format!("prot_mv.{v:02}.psq")).collect();
        let mv: Vec<&str> = mv.iter().map(String::as_str).collect();
        // Each further volume has its own leading sentinel byte.
        assert_eq!(x_sequence_bytes(&volumes) + 5, psq_bytes(&mv));
        assert_eq!(x_sequence_bytes(&volumes), x_sequence_bytes(&single));
        assert_eq!(cut_of(&single, 1), x_keep_cut(BLOCK_BYTES));
        assert_eq!(cut_of(&volumes, 1), x_keep_cut(BLOCK_BYTES));
        for threads in thread_counts(&[2, 3, 4, 8]) {
            assert_eq!(cut_of(&single, threads), x_cut_block_bytes(812, threads));
            assert_eq!(cut_of(&single, threads), 4096);
            assert_eq!(cut_of(&volumes, threads), 4096);
        }
        for block_bytes in [BLOCK_BYTES, 4096] {
            assert_eq!(x_count_blocks(&single.db, block_bytes), 1);
            assert_eq!(x_count_blocks(&volumes.db, block_bytes), 6);
        }
    }

    // blast_engine.c:1411-1554 and blast_extend.c:160-172: with the cut, the kernel gets every
    // sequence once with the one-thread order's diagonal offset, and the hit list gets the
    // one-thread order's updates, at 1, 2, 3 and 7 threads, in rounds of 2 and of
    // `BLOCKS_PER_THREAD` blocks per thread, on one volume and on several; the sequences of
    // 40,000 and 70,000 letters are larger than the cut at 2 threads and more (blocks of their
    // own).
    #[test]
    fn blocks_of_the_cut_give_the_one_thread_search() {
        let (single_dir, single_name) = generated_database("one", "3GB");
        let (multi_dir, multi_name) = generated_database("multi", "100000");
        let single = open_path(&single_name);
        let multi = open_path(&multi_name);
        let lengths = generated_lengths();
        let letters: usize = lengths.iter().sum();
        assert_eq!(single.total_letters(), letters as i64);
        assert_eq!(multi.total_letters(), letters as i64);
        assert_eq!(single.db.volumes().len(), 1);
        assert!(multi.db.volumes().len() > 2, "{}", multi.db.volumes().len());
        let (reference, reference_listed) = search(&single, 1, 2, Some(BLOCK_BYTES)).unwrap();
        assert_eq!(reference.len(), lengths.len());
        assert_eq!(reference_listed.len(), 100);
        assert_eq!(x_count_blocks(&single.db, BLOCK_BYTES), 1);
        for threads in thread_counts(&[1, 2, 3, 7]) {
            let cut = cut_of(&single, threads);
            if threads == 1 {
                assert_eq!(cut, x_keep_cut(BLOCK_BYTES));
            } else {
                assert_eq!(
                    cut,
                    x_cut_block_bytes(letters as u64 + lengths.len() as u64 + 1, threads)
                );
                // Both long sequences at 3 threads and more, the longer one at 2.
                assert!(cut < 70_000 + 2, "{threads} threads: {cut}");
                assert!(
                    x_count_blocks(&single.db, cut) > 2 * threads as u64,
                    "{threads} threads: {} blocks",
                    x_count_blocks(&single.db, cut)
                );
            }
            for blocks_per_thread in [2, BLOCKS_PER_THREAD] {
                for (what, db) in [("one volume", &single), ("volumes", &multi)] {
                    let (seen, listed) = search(db, threads, blocks_per_thread, None).unwrap();
                    let context =
                        format!("{what}, {threads} threads, {blocks_per_thread} blocks per thread");
                    assert!(seen == reference, "{context}");
                    assert_eq!(listed, reference_listed, "{context}");
                }
            }
        }
        let _ = std::fs::remove_dir_all(single_dir);
        let _ = std::fs::remove_dir_all(multi_dir);
    }

    // No NCBI counterpart: LOSAT_X_BPDBKEEP keeps a scratch and a block buffer per worker
    // (`x_db_keep.rs`); the kernel sees the same sequences from the same diagonal offsets, and
    // the hit lists receive the same updates, as with a scratch and a buffer per task.
    // At 1, 2, 3 and 7 threads, blocks of 1 MiB and of 4 KiB (the 40,000 and 70,000-letter
    // sequences in blocks of their own, so buffers grow and are refilled shorter), in rounds of 2 and of
    // `BLOCKS_PER_THREAD` blocks per thread, on one volume and on several.
    #[test]
    fn kept_scratches_and_buffers_give_the_search_without_them() {
        let (single_dir, single_name) = generated_database("keep1", "3GB");
        let (multi_dir, multi_name) = generated_database("keepn", "100000");
        let single = open_path(&single_name);
        let multi = open_path(&multi_name);
        let (reference, reference_listed) =
            search_with(&single, 1, 2, Driver::Made(BLOCK_BYTES)).unwrap();
        assert_eq!(reference.len(), generated_lengths().len());
        for threads in thread_counts(&[1, 2, 3, 7]) {
            for block_bytes in [BLOCK_BYTES, 4096] {
                for blocks_per_thread in [2, BLOCKS_PER_THREAD] {
                    for (what, db) in [("one volume", &single), ("volumes", &multi)] {
                        let context = format!(
                            "{what}, {threads} threads, {block_bytes}-byte blocks, {blocks_per_thread} blocks per thread"
                        );
                        let made =
                            search_with(db, threads, blocks_per_thread, Driver::Made(block_bytes))
                                .unwrap();
                        let kept =
                            search_with(db, threads, blocks_per_thread, Driver::Kept(block_bytes))
                                .unwrap();
                        assert!(made.0 == reference, "{context}");
                        assert_eq!(made.1, reference_listed, "{context}");
                        assert!(kept.0 == made.0, "{context}");
                        assert_eq!(kept.1, made.1, "{context}");
                    }
                }
            }
        }
        let _ = std::fs::remove_dir_all(single_dir);
        let _ = std::fs::remove_dir_all(multi_dir);
    }

    /// The database `name` of `generated_database` behind an alias file whose OID list keeps, of each
    /// volume, the sequences that `keep` names by their OID in the volume (`seqdb::oid_list`), in
    /// `dir`.
    fn listed_database(
        dir: &Path,
        name: &str,
        label: &str,
        keep: impl Fn(usize) -> bool,
    ) -> BlastpDatabase {
        let oids = generated_lengths().len();
        let mut list = (oids as u32 - 1).to_be_bytes().to_vec();
        list.resize(4 + oids.div_ceil(8), 0);
        for oid in (0..oids).filter(|&oid| keep(oid)) {
            list[4 + oid / 8] |= 0x80 >> (oid % 8);
        }
        std::fs::write(dir.join(format!("{label}.msk")), list).unwrap();
        std::fs::write(
            dir.join(format!("{label}.pal")),
            format!("TITLE {label}\nDBLIST {name}\nOIDLIST {label}.msk\n"),
        )
        .unwrap();
        let database = open_path(dir.join(label).to_str().unwrap());
        let volumes = database.db.volumes();
        let kept = |oids: u32| (0..oids as usize).filter(|&oid| keep(oid)).count();
        assert_eq!(
            database.db.num_seqs() as usize,
            volumes.iter().map(|v| kept(v.num_oids())).sum::<usize>(),
            "{label}"
        );
        database
    }

    // No NCBI counterpart (scheduling only): a list that leaves sequences out ends a block at each of
    // them, and the workers of the window take such blocks in units (`XUnits`). The kernel sees the
    // same sequences from the same diagonal offsets, and the hit lists receive the same updates, as
    // with a task per block: every third sequence, runs of 1 to 6 between gaps, both with the long
    // sequences 100 and 250 on one volume, and the whole database, on one volume and on several.
    #[test]
    fn a_list_of_scattered_sequences_gives_the_search_of_its_blocks() {
        let (single_dir, single_name) = generated_database("list1", "3GB");
        let (multi_dir, multi_name) = generated_database("listn", "100000");
        for (dir, name) in [(&single_dir, &single_name), (&multi_dir, &multi_name)] {
            let databases = [
                (
                    "third",
                    listed_database(dir, name, "third", |oid| oid % 3 == 1),
                ),
                (
                    "runs",
                    listed_database(dir, name, "runs", |oid| oid % 50 == 0 || oid % 7 > oid % 5),
                ),
                ("whole", listed_database(dir, name, "whole", |_| true)),
            ];
            for (label, database) in &databases {
                let reference = search_with(database, 1, 2, Driver::Made(BLOCK_BYTES)).unwrap();
                assert_eq!(reference.0.len(), database.db.num_seqs() as usize);
                for threads in thread_counts(&[1, 2, 3, 7]) {
                    for block_bytes in [1, 4096, BLOCK_BYTES] {
                        let context = format!("{name} {label}, {threads} threads, {block_bytes}");
                        let kept = search_to_end(database, threads, 2, Driver::Kept(block_bytes));
                        let (seen, listed, end) = kept.unwrap();
                        assert!(seen == reference.0, "{context}");
                        assert_eq!(listed, reference.1, "{context}");
                        assert_eq!(
                            end.counted,
                            crate::algorithm::common::database::one_batch(u64::from(
                                database.db.num_seqs()
                            )),
                            "{context}"
                        );
                    }
                }
            }
        }
        std::fs::remove_dir_all(single_dir).unwrap();
        std::fs::remove_dir_all(multi_dir).unwrap();
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
    // A block that fails or stops the scan (a negative length) inside a unit of blocks ends the
    // search as it ends the one-thread loop over the same blocks: the same hit lists, the same scan end
    // and its count, the same error, whichever comes first.
    #[test]
    fn damage_inside_a_unit_ends_the_search_as_in_the_loop_of_its_blocks() {
        type Keep = fn(usize) -> bool;
        let keeps: [(&str, Keep); 2] = [
            ("third", |oid| oid % 3 == 1),
            ("runs", |oid| oid % 50 == 0 || oid % 7 > oid % 5),
        ];
        // The sequences of negative length and of a foreign byte, and the bytes cut off the end of the
        // sequence file.
        for (case, negative, foreign, cut) in [
            ("negative", Some(190), None, 0),
            ("foreign", None, Some(103), 0),
            ("foreign, negative", Some(199), Some(190), 0),
            ("negative, foreign", Some(190), Some(202), 0),
            ("short file", None, None, 5_000),
        ] {
            let (dir, name) = generated_database("unitdmg", "3GB");
            let (index_path, sequence_path) = (
                Path::new(&name).with_extension("pin"),
                Path::new(&name).with_extension("psq"),
            );
            let mut sequences = std::fs::read(&sequence_path).unwrap();
            if let Some(oid) = foreign {
                let database = open_path(&name);
                let start = database.db.volumes()[0].index().sequence_start(oid);
                sequences[start.unwrap() as usize] = BLASTAA_SIZE as u8;
            }
            sequences.truncate(sequences.len() - cut);
            std::fs::write(&sequence_path, &sequences).unwrap();
            if let Some(oid) = negative {
                let mut index = std::fs::read(&index_path).unwrap();
                let at = index.len() - 4 * (generated_lengths().len() + 1) + 4 * oid;
                index.copy_within(at..at + 4, at + 4);
                std::fs::write(&index_path, &index).unwrap();
            }
            for (label, keep) in keeps {
                let database =
                    listed_database(&dir, &name, label, keep).with_mt_stop_at_negative(true);
                for block_bytes in [1, 4096, 20_000] {
                    let outcome = |threads, driver| {
                        search_to_end(&database, threads, 2, driver)
                            .map(|(_, listed, end)| (listed, end))
                            .map_err(|error| format!("{error:#}"))
                    };
                    let loop_of_blocks = outcome(1, Driver::Made(block_bytes));
                    let stopped =
                        matches!(&loop_of_blocks, Ok((_, end)) if end.stopped_at.is_some());
                    assert!(stopped || loop_of_blocks.is_err(), "{case} {label}");
                    for threads in thread_counts(&[1, 2, 5]) {
                        assert!(
                            outcome(threads, Driver::Kept(block_bytes)) == loop_of_blocks,
                            "{case} {label}, {block_bytes}, {threads} threads"
                        );
                    }
                }
            }
            std::fs::remove_dir_all(dir).unwrap();
        }
    }

    // No NCBI counterpart (scheduling only): `XUnits::take` gives the blocks of `next_block` in their
    // order, as many in a unit as fit a block and a 4th per worker of the bytes left, each unit from
    // the one-thread order's diagonal offset: more workers get smaller units.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    #[test]
    fn a_unit_holds_the_blocks_that_fit_one_block() {
        let (dir, name) = generated_database("units", "100000");
        let window = 40;
        let scattered = listed_database(&dir, &name, "third", |oid| oid % 3 == 1);
        let whole = open_path(&name);
        let mut units_of = Vec::new();
        for (what, database, workers) in [
            ("scattered", &scattered, 1),
            ("scattered", &scattered, 8),
            ("whole", &whole, 1),
            ("whole", &whole, 8),
        ] {
            let db = &database.db;
            let all_bytes = super::super::x_db_cut::x_sequence_bytes(database);
            let what = format!("{what}, {workers} workers");
            let bytes_of = |range: &crate::seqdb::BlockRange| -> u64 {
                let index = db.volumes()[range.volume].index();
                let offsets = index.sequence_offsets(range.first, range.end).unwrap();
                u64::from(offsets[offsets.len() - 1] - offsets[0])
            };
            for block_bytes in [0, 1, 4096, 20_000, BLOCK_BYTES] {
                let mut units = super::super::x_db_window::XUnits::new(window, all_bytes, workers);
                let mut unit = Vec::new();
                let (mut next, mut diag_offset) = (0, window);
                let mut all: Vec<Vec<crate::seqdb::BlockRange>> = Vec::new();
                loop {
                    let first_diag_offset = units.take(db, window, block_bytes, &mut unit);
                    if unit.is_empty() {
                        break;
                    }
                    assert_eq!(first_diag_offset, diag_offset, "{what} {block_bytes}");
                    for &range in &unit {
                        assert_eq!(Some(range), db.next_block(next, block_bytes), "{what}");
                        next = range.end_ordinal();
                        diag_offset = diag_offset_after(db, range, diag_offset, window);
                    }
                    all.push(unit.clone());
                }
                assert_eq!(next, db.num_seqs(), "{what} {block_bytes}");
                let sizes: Vec<u64> = all.iter().map(|u| u.iter().map(bytes_of).sum()).collect();
                let mut left = all_bytes;
                for (i, unit) in all.iter().enumerate() {
                    let context = format!("{what} {block_bytes}, unit {i}");
                    let room = block_bytes.min(left / (4 * workers as u64));
                    assert!(sizes[i] <= room || unit.len() == 1, "{context}");
                    if let Some(after) = all.get(i + 1) {
                        assert!(sizes[i] + bytes_of(&after[0]) > room, "{context}");
                    }
                    left -= sizes[i];
                }
                // One before the first sequence (`x_sequence_bytes`).
                assert_eq!(left, 1, "{what} {block_bytes}");
                units_of.push((what.clone(), block_bytes, all.len(), db.num_seqs() as usize));
            }
        }
        let units = |what: &str| {
            let of = |u: &&(String, u64, usize, usize)| u.0 == what && u.1 == 20_000;
            units_of.iter().find(of).map(|u| (u.2, u.3)).unwrap()
        };
        let (few, listed) = units("scattered, 1 workers");
        assert!(few * 3 < listed, "{few} units of {listed}");
        let (many, _) = units("scattered, 8 workers");
        assert!(many > few, "{many} units against {few}");
        std::fs::remove_dir_all(dir).unwrap();
    }

    // blast_aalookup.c:494-508 (cited at `prepare_search_block`): NCBI scans the stored
    // letters. Every driver of the preliminary stage gives the kernel each sequence as it is
    // stored, O (26) of p03 included, between its sentinel bytes, on one volume and on six, at
    // 1 and 3 threads (the window of LOSAT_X_BPDBKEEP in its two waiting sizes).
    #[test]
    fn every_driver_gives_the_kernel_the_stored_letters_o_included() {
        let single = open("prot_v4");
        let range = single.db.next_block(0, u64::MAX).unwrap();
        let stored = single.db.read_block(range).unwrap();
        assert_eq!(stored.len(), 10);
        assert!(stored.protein(2).contains(&NCBISTDAA_O));
        let volumes = open("prot_mv");
        for (what, db) in [("one volume", &single), ("volumes", &volumes)] {
            for threads in thread_counts(&[1, 3]) {
                let drivers = vec![
                    Driver::Cut,
                    Driver::Of(BLOCK_BYTES),
                    Driver::Made(BLOCK_BYTES),
                    Driver::Kept(BLOCK_BYTES),
                ];
                #[cfg(all(
                    feature = "parallel",
                    any(not(target_arch = "wasm32"), feature = "wasm-threads")
                ))]
                let drivers = {
                    let [narrow, wide] = waiting_windows(threads);
                    let windows = vec![
                        Driver::Window(BLOCK_BYTES, narrow, None),
                        Driver::Window(4096, wide, None),
                    ];
                    [drivers, windows].concat()
                };
                for driver in drivers {
                    let context = format!("{what}, {threads} threads, {driver:?}");
                    let (seen, _) = search_with(db, threads, 2, driver).unwrap();
                    assert_eq!(seen.len(), stored.len(), "{context}");
                    for (i, (ordinal, _, letters)) in seen.iter().enumerate() {
                        assert_eq!(*ordinal, i, "{context}");
                        assert_eq!(
                            letters.as_slice(),
                            stored.protein_with_sentinels(i),
                            "{context}, sequence {i}"
                        );
                    }
                }
            }
        }
    }

    /// The windows that wait on the database of the tests: of 2 blocks per thread, and wider
    /// with bytes that narrow it to those 2 per thread as soon as any result waits.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn waiting_windows(threads: usize) -> [super::super::x_db_window::XWindowSize; 2] {
        let floor = 2 * threads;
        [
            super::super::x_db_window::XWindowSize {
                floor,
                width: floor,
                max_waiting_bytes: usize::MAX,
            },
            super::super::x_db_window::XWindowSize {
                floor,
                width: 64 * threads,
                max_waiting_bytes: 1,
            },
        ]
    }

    // No NCBI counterpart: the window of LOSAT_X_BPDBKEEP and LOSAT_X_BPDBWIDE (`x_db_window.rs`)
    // with a slow block, the oldest one (the later blocks fill the window and their takers wait
    // for its merge) or a later one: the kernel sees the same sequences from the same diagonal
    // offsets and the hit lists receive the same updates as with a scratch and a buffer per
    // task. A panic of the kernel in either block ends the search with the panic (the waiting
    // workers stop). At 2, 3 and 7 threads, blocks of 4 KiB, windows that wait
    // (`waiting_windows`; the default window is wider than this database).
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    #[test]
    fn the_window_waits_for_its_oldest_block_and_ends_on_a_panic() {
        let (dir, name) = generated_database("keepw", "3GB");
        let database = open_path(&name);
        let block_bytes = 4096;
        assert!(x_count_blocks(&database.db, block_bytes) > 40);
        for threads in [2usize, 3, 7] {
            let made = search_with(&database, threads, 2, Driver::Made(block_bytes)).unwrap();
            for size in waiting_windows(threads) {
                for ordinal in [0usize, 150] {
                    let context = format!("{threads} threads, ordinal {ordinal}, {size:?}");
                    let slow = search_with(
                        &database,
                        threads,
                        2,
                        Driver::Window(block_bytes, size, Some(XHook::SleepAt(ordinal))),
                    )
                    .unwrap();
                    assert!(slow.0 == made.0, "{context}");
                    assert_eq!(slow.1, made.1, "{context}");
                    let panicked = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                        search_with(
                            &database,
                            threads,
                            2,
                            Driver::Window(block_bytes, size, Some(XHook::PanicAt(ordinal))),
                        )
                    }));
                    assert!(panicked.is_err(), "{context}");
                }
            }
        }
        let _ = std::fs::remove_dir_all(dir);
    }

    // The default takes the kept path: `search_blocks`, which every BLASTP search with `-db`
    // calls, runs its stage in `x_search_blocks_kept` in every build and at every thread count.
    // LOSAT_X_BPDBKEEP has no rule of its own, so only `=0` in the environment of the tests
    // turns it off (and skips this test).
    #[test]
    fn a_search_of_blocks_takes_the_kept_path_by_default() {
        if std::env::var("LOSAT_X_BPDBKEEP").is_ok_and(|value| value.trim() == "0") {
            return;
        }
        let database = open("prot_v4");
        let window = 40;
        for threads in thread_counts(&[1, 3]) {
            let seen = std::sync::Mutex::new(Vec::new());
            let mut hit_lists: Vec<Option<BlastpHitList<XPrelimHsp>>> = vec![None];
            let stages = crate::utils::threading::with_search_pool(threads, "blastp", |pool| {
                let stages = &super::super::x_db_keep::X_KEPT_STAGES;
                let before = stages.get();
                search_blocks(
                    &database,
                    pool,
                    window,
                    &|| BlastpSubjectScratch::new(16, 64, window, 21),
                    &recording_kernel(window, &seen),
                    &mut crate::algorithm::blastp::blast_engine::PrelimCollector {
                        x_compact_hit_lists: &mut hit_lists,
                        prelim_hitlist_size: 500,
                    },
                )?;
                Ok(stages.get() - before)
            })
            .unwrap();
            assert_eq!(stages, 1, "{threads} threads");
            assert_eq!(seen.into_inner().unwrap().len(), 10, "{threads} threads");
        }
    }

    /// `generated_database` with a negative length at sequence 199 (the next one starts where it
    /// does), which ends a scan as in NCBI's multithreaded search.
    fn stopped_database(label: &str) -> (PathBuf, BlastpDatabase) {
        let (dir, name) = generated_database(label, "3GB");
        let pin = Path::new(&name).with_extension("pin");
        let mut index = std::fs::read(&pin).unwrap();
        // The sequence offsets end the index of a protein volume: 301 big-endian numbers.
        let offsets = index.len() - 4 * (generated_lengths().len() + 1);
        index.copy_within(offsets + 4 * 199..offsets + 4 * 200, offsets + 4 * 200);
        std::fs::write(&pin, &index).unwrap();
        let database = open_path(&name).with_mt_stop_at_negative(true);
        (dir, database)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
    // Every driver lists the sequences before the negative length, counts what the search counted
    // of them and says where the scan stopped, also where it had searched later sequences by then
    // (the rounds of 100 blocks per thread have; the window's other threads can while one sleeps
    // before the stop).
    #[test]
    fn a_negative_length_ends_the_scan_and_its_count_in_every_driver() {
        let (dir, database) = stopped_database("negative-end");
        let block_bytes = 4096;
        let expected = ScanEnd {
            stopped_at: Some(199),
            counted: crate::algorithm::common::database::one_batch(199),
        };
        let listed: Vec<u32> = (0..199).filter(|ordinal| ordinal % 3 == 0).collect();
        for threads in thread_counts(&[1, 2, 5]) {
            #[allow(unused_mut)]
            let mut drivers = vec![
                (2, Driver::Of(block_bytes)),
                (2, Driver::Kept(block_bytes)),
                (100, Driver::Made(block_bytes)),
            ];
            #[cfg(all(
                feature = "parallel",
                any(not(target_arch = "wasm32"), feature = "wasm-threads")
            ))]
            if threads > 1 {
                let whole = super::super::x_db_window::XWindowSize {
                    floor: 1000,
                    width: 1000,
                    max_waiting_bytes: usize::MAX,
                };
                let [narrow, waiting] = waiting_windows(threads);
                for size in [whole, narrow, waiting] {
                    let hook = Some(XHook::SleepAt(198));
                    drivers.push((2, Driver::Window(block_bytes, size, hook)));
                }
            }
            for (blocks_per_thread, driver) in drivers {
                let context = format!("{threads} threads, {driver:?}");
                let (seen, mut found, end) =
                    search_to_end(&database, threads, blocks_per_thread, driver).unwrap();
                found.sort_unstable();
                assert_eq!(end, expected, "{context}");
                assert_eq!(found, listed, "{context}");
                if threads > 1 && blocks_per_thread == 100 {
                    assert!(seen.len() > 199, "{context}: later sequences searched");
                }
            }
        }
        let _ = std::fs::remove_dir_all(dir);
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
    // A sequence of negative length (sequence 199: the next one starts where it does) stops the
    // one-thread loop with the kept buffer where it stops the loop without it, in a block of all
    // the sequences and in blocks of 4 KiB.
    #[test]
    fn the_kept_buffer_stops_at_a_negative_length_as_a_new_one() {
        let (dir, database) = stopped_database("negative");
        for block_bytes in [BLOCK_BYTES, 4096] {
            let made = search_with(&database, 1, 2, Driver::Made(block_bytes)).unwrap();
            let kept = search_with(&database, 1, 2, Driver::Kept(block_bytes)).unwrap();
            assert_eq!(made.0.len(), 199, "{block_bytes}-byte blocks");
            assert!(kept.0 == made.0, "{block_bytes}-byte blocks");
            assert_eq!(kept.1, made.1, "{block_bytes}-byte blocks");
        }
        let _ = std::fs::remove_dir_all(dir);
    }

    fn error_text(result: Result<(Seen, Vec<u32>)>) -> String {
        match result {
            Ok(_) => panic!("the search of the damaged database succeeded"),
            Err(error) => format!("{error:#}"),
        }
    }

    // A damaged database fails as with one thread at every thread count: a sequence file 5,000
    // bytes shorter than its index says (the byte range of the read names the block), and
    // then also a byte 28 in sequence 100 (a refusal of the search block that a smaller block
    // meets before the read that fails, while the one-thread order's 1 MiB block fails to read
    // first).
    #[test]
    fn a_damaged_database_gives_the_one_thread_error_with_the_cut() {
        let (dir, name) = generated_database("damaged", "3GB");
        let psq = Path::new(&name).with_extension("psq");
        let sequence_100 = open_path(&name).db.volumes()[0]
            .index()
            .sequence_start(100)
            .unwrap() as usize;
        let mut bytes = std::fs::read(&psq).unwrap();
        bytes.truncate(bytes.len() - 5000);
        std::fs::write(&psq, &bytes).unwrap();
        for foreign in [false, true] {
            if foreign {
                bytes[sequence_100 + 1_000] = BLASTAA_SIZE as u8;
                std::fs::write(&psq, &bytes).unwrap();
            }
            let database = open_path(&name);
            let expected = error_text(search(&database, 1, 2, Some(BLOCK_BYTES)));
            assert!(
                expected.contains("passes the end of the file"),
                "{expected}"
            );
            for threads in thread_counts(&[1, 2, 4, 7]) {
                assert_eq!(
                    error_text(search(&database, threads, 2, Some(BLOCK_BYTES))),
                    expected
                );
                // At one thread the kept buffer's blocks, also where the environment of the tests
                // turns the switch off.
                let cut = if threads == 1 {
                    super::super::x_db_keep::X_KEEP_BLOCK_BYTES
                } else {
                    cut_of(&database, threads)
                };
                // Without the one-thread order's error, the cut's own error differs.
                let own = error_text(search(&database, threads, 2, Some(cut)));
                assert_ne!(own, expected, "{threads} threads");
                // EXPERIMENT (LOSAT_X_BPDBKEEP): the kept buffers give the same errors.
                for block_bytes in [BLOCK_BYTES, cut] {
                    assert_eq!(
                        error_text(search_with(
                            &database,
                            threads,
                            2,
                            Driver::Kept(block_bytes)
                        )),
                        error_text(search_with(
                            &database,
                            threads,
                            2,
                            Driver::Made(block_bytes)
                        )),
                        "{threads} threads, {block_bytes}-byte blocks"
                    );
                    // Windows whose workers wait when the failed block stops the search.
                    #[cfg(all(
                        feature = "parallel",
                        any(not(target_arch = "wasm32"), feature = "wasm-threads")
                    ))]
                    for size in waiting_windows(threads) {
                        assert_eq!(
                            error_text(search_with(
                                &database,
                                threads,
                                2,
                                Driver::Window(block_bytes, size, None)
                            )),
                            error_text(search_with(
                                &database,
                                threads,
                                2,
                                Driver::Made(block_bytes)
                            )),
                            "{threads} threads, {block_bytes}-byte blocks, {size:?}"
                        );
                    }
                }
                if foreign {
                    assert!(own.contains("is no NCBIstdaa residue"), "{own}");
                }
                assert_eq!(
                    error_text(search(&database, threads, 2, None)),
                    expected,
                    "{threads} threads"
                );
            }
        }
        let _ = std::fs::remove_dir_all(dir);
    }
}

// Line RG item X4-excl: under the negative seqid list of the rows `db.x4excl.*`
// (`tests/db_search/x4excl/fwd`), sx_frag (ordinal 3, a ti-only line) is kept without a line,
// so the redo's fetch excludes it (`exclude_fetched`): its lists leave the hit lists and leave
// marks of their places, by query, each with the number of kept lists before it in its
// query's order. Without the list, or without the fetches (`-ungapped`), nothing leaves and
// there is no mark.
#[test]
fn excluded_lists_leave_marks_of_their_places() {
    let name = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/db_search/x4excl/fwd");
    let mut warnings = Vec::new();
    let negative = crate::seqdb::DbList::Seqids(crate::seqdb::SeqidList {
        negative: true,
        file: crate::seqdb::seqidlist::read_si_list(b"XX999999.1\n", &mut warnings).unwrap(),
    });
    let settings = ApplicationSettings::default();
    // The hit list takes a list's best e-value from its HSPs (`update_best_evalue`).
    let list = |oid: u32, raw_score: i32, best_evalue: f64| BlastpHspList {
        oid,
        query_index: 0,
        hsps: vec![BlastpHsp {
            e_value: best_evalue,
            ..test_hsp(oid, raw_score)
        }],
        best_evalue,
    };
    // Query 0: sexact, sfail, sx_frag; query 2: sx_frag, sok1; query 1 has no list.
    let make = || {
        let mut first = BlastpHitList::new(10);
        for (oid, score, evalue) in [(0, 430, 1e-49), (1, 419, 1e-47), (3, 26, 0.04)] {
            first.update(list(oid, score, evalue));
        }
        let mut third = BlastpHitList::new(10);
        for (oid, score, evalue) in [(3, 90, 1e-9), (2, 60, 1e-5)] {
            third.update(list(oid, score, evalue));
        }
        vec![Some(first), None, Some(third)]
    };
    let oids = |lists: &[Option<BlastpHitList>]| -> Vec<Vec<u32>> {
        lists
            .iter()
            .flatten()
            .map(|hit_list| hit_list.hsplist_array.iter().map(|l| l.oid).collect())
            .collect()
    };
    let database = BlastpDatabase::open_restricted(
        name.as_bytes(),
        &settings,
        "BLASTP",
        Some(&negative),
        None,
        crate::seqdb::SearchProfiles::None,
        &mut crate::report::archive::RunDiagnostics::new(&mut std::io::sink(), None),
    )
    .unwrap();
    let mut lists = make();
    let listed = ListedSubjects::x_list(&database, &mut lists, &mut [], true).unwrap();
    assert_eq!(listed.ordinals, [0, 1, 2]);
    assert_eq!(oids(&lists), [vec![0, 1], vec![2]]);
    let mark = |query, position, ordinal, best_evalue| FetchExcludedMatch {
        query,
        position,
        ordinal,
        best_evalue,
    };
    assert_eq!(
        listed.fetch_excluded,
        [mark(0, 2, 3, 0.04), mark(2, 0, 3, 1e-9)]
    );
    // An ungapped search fetches no subject (`fetched` false): sx_frag stays in both lists, with
    // no mark (it leaves at the Seq-aligns, `drop_unaligned`).
    let mut lists = make();
    let listed = ListedSubjects::x_list(&database, &mut lists, &mut [], false).unwrap();
    assert_eq!(listed.ordinals, [0, 1, 2, 3]);
    assert_eq!(oids(&lists), [vec![0, 1, 3], vec![3, 2]]);
    assert!(listed.fetch_excluded.is_empty());
    // There it leaves at the Seq-aligns (ranks equal ordinals here); a gapped search's
    // `drop_unaligned` leaves the lists as they are (its fetches have excluded it).
    let mut kept = lists.clone();
    listed.drop_unaligned(&database, &mut kept, true);
    assert_eq!(oids(&kept), [vec![0, 1, 3], vec![3, 2]]);
    listed.drop_unaligned(&database, &mut lists, false);
    assert_eq!(oids(&lists), [vec![0, 1], vec![2]]);
    let database = BlastpDatabase::open(name, &settings, "BLASTP").unwrap();
    let mut lists = make();
    let listed = ListedSubjects::x_list(&database, &mut lists, &mut [], true).unwrap();
    assert_eq!(listed.ordinals, [0, 1, 2, 3]);
    assert_eq!(oids(&lists), [vec![0, 1, 3], vec![3, 2]]);
    assert!(listed.fetch_excluded.is_empty());
}

/// A copy of `x4excl/fwd` (in a directory of its own, named by `tag`, returned with it) under
/// its negative list (whose reads decode the lines, so that they see the strings), in which
/// sexact (ordinal 0) and sok1 (2) have UTF8String titles and sfail's (1) header cannot be read;
/// sx_frag (3) has no line with a Seq-id.
#[cfg(unix)]
fn x4excl_with_utf8_and_failed_headers(tag: &str) -> (BlastpDatabase, std::path::PathBuf) {
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-db-{tag}-{}-{:?}",
        crate::utils::test_dir::process_id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let source = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/db_search/x4excl/fwd");
    for ext in [
        "pdb", "pin", "pjs", "pog", "pos", "pot", "psq", "ptf", "pto",
    ] {
        std::fs::copy(format!("{source}.{ext}"), dir.join(format!("fwd.{ext}"))).unwrap();
    }
    // Each record starts with the set, its first line and the line's title (tag 0x1a at byte 6).
    let mut header = std::fs::read(format!("{source}.phr")).unwrap();
    let starts: Vec<usize> = (0..header.len().saturating_sub(7))
        .filter(|&at| header[at..at + 7] == [0x30, 0x80, 0x30, 0x80, 0xa0, 0x80, 0x1a])
        .collect();
    assert_eq!(starts.len(), 4);
    header[starts[0] + 6] = 0x0c;
    header[starts[2] + 6] = 0x0c;
    // NCBI's `Unexpected tag: 17, expected: 16` at sfail's first byte.
    header[starts[1]] = 0x31;
    std::fs::write(dir.join("fwd.phr"), &header).unwrap();
    let name = dir.join("fwd").to_str().unwrap().to_string();
    let mut warnings = Vec::new();
    let negative = crate::seqdb::DbList::Seqids(crate::seqdb::SeqidList {
        negative: true,
        file: crate::seqdb::seqidlist::read_si_list(b"XX999999.1\n", &mut warnings).unwrap(),
    });
    let database = BlastpDatabase::open_restricted(
        name.as_bytes(),
        &ApplicationSettings::default(),
        "BLASTP",
        Some(&negative),
        None,
        crate::seqdb::SearchProfiles::None,
        &mut crate::report::archive::RunDiagnostics::new(&mut std::io::sink(), None),
    )
    .unwrap();
    // As a search that makes a formatter: the names opened again, then the first headers read
    // (`open_at_formatter`, `read_at_formatter`; line D35-E1), before the batches' checks.
    database
        .open_at_formatter(None, "BLASTP", None, None, &mut std::io::sink())
        .unwrap();
    database.read_at_formatter().unwrap();
    (database, dir)
}

/// A query's hit list of the subjects `oids`, in that order (rising e-values).
#[cfg(unix)]
fn hit_list_in_order(oids: &[u32]) -> BlastpHitList {
    let mut hit_list = BlastpHitList::new(10);
    for (i, &oid) in oids.iter().enumerate() {
        let best_evalue = 1e-30 * 10f64.powi(i as i32);
        hit_list.update(BlastpHspList {
            oid,
            query_index: 0,
            hsps: vec![BlastpHsp {
                e_value: best_evalue,
                ..test_hsp(oid, 400 - i as i32)
            }],
            best_evalue,
        });
    }
    hit_list
}

// Line RG-X item BP-HDR-SERIAL: `drop_unaligned` reads the headers of the hit lists' subjects
// in ordinal order first (`shared::SeqAligned::read_in_file_order`), then decides them in NCBI's
// order of the Seq-aligns: the first read that took a UTF8String for a VisibleString is the first
// in the hit lists' order, and none after a read that failed counts, also where the ordinal order
// reads another UTF8String or the failed header first (`x4excl_with_utf8_and_failed_headers`;
// sx_frag leaves).
#[cfg(unix)]
#[test]
fn seq_aligns_note_in_hit_list_order_after_the_ordinal_order_reads() {
    let (database, dir) = x4excl_with_utf8_and_failed_headers("readahead");
    let aligned = |oids: &[u32]| {
        let mut lists = vec![Some(hit_list_in_order(oids))];
        // An ungapped search fetches no subject: every hit list reaches the Seq-aligns.
        let listed = ListedSubjects::x_list(&database, &mut lists, &mut [], false).unwrap();
        listed.drop_unaligned(&database, &mut lists, false);
        let kept: Vec<u32> = lists[0]
            .as_ref()
            .unwrap()
            .hsplist_array
            .iter()
            .map(|list| listed.ordinals[list.oid as usize])
            .collect();
        let first = listed.earlier_utf8.lock().unwrap().aligned;
        (kept, first)
    };
    let at = |ordinal| database.db.location_of(ordinal).unwrap();
    // sok1 before sexact: sok1's read notes, though sexact's comes first in ordinal order.
    assert_eq!(aligned(&[2, 0, 3]), (vec![2, 0], Some((0, at(2)))));
    // sok1 before sfail: sok1's read notes, though sfail's fails first in ordinal order.
    assert_eq!(aligned(&[2, 1]), (vec![2, 1], Some((0, at(2)))));
    // sfail first: nothing notes after its failed read, which keeps it (the reports' read of
    // its header fails there).
    assert_eq!(aligned(&[1, 0, 2]), (vec![1, 0, 2], None));
    assert_eq!(aligned(&[3, 0]), (vec![0], Some((0, at(0)))));
    drop(database);
    std::fs::remove_dir_all(&dir).unwrap();
}

// Line RG-X item BP-HDR-SERIAL: under a list whose fetches exclude the sequences without a line
// (`-negative_seqidlist`, `-gilist`, `-negative_gilist`), a gapped search's fetch check
// (`exclude_fetched`) reads the headers of the preliminary lists' subjects in ordinal order first
// (`shared::FetchExcluded::read_in_file_order`), then decides them query by query in the redo's
// order: the lists kept, the marks of the excluded ones and the subjects whose header holds a
// UTF8String or cannot be read (with their queries, the kept lists before them and their order)
// are the same, also where the ordinal order reads the failed header or another UTF8String first
// (`x4excl_with_utf8_and_failed_headers`; sx_frag is excluded and leaves a mark).
#[cfg(unix)]
#[test]
fn fetches_note_in_hit_list_order_after_the_ordinal_order_reads() {
    let (database, dir) = x4excl_with_utf8_and_failed_headers("fetch-order");
    // The hit lists of queries 0 and 2 (query 1 has none): the kept subjects by query, the marks
    // (query, place, subject), and the UTF8String and unreadable reads (query, subject, kept,
    // kept lists before it in the redo's order).
    let fetched = |first: &[u32], third: &[u32]| {
        let mut lists = vec![
            Some(hit_list_in_order(first)),
            None,
            Some(hit_list_in_order(third)),
        ];
        // A gapped search: the redo's or the traceback's fetches check every listed subject.
        let listed = ListedSubjects::x_list(&database, &mut lists, &mut [], true).unwrap();
        let kept: Vec<Vec<u32>> = lists
            .iter()
            .flatten()
            .map(|hit_list| {
                hit_list
                    .hsplist_array
                    .iter()
                    .map(|list| listed.ordinals[list.oid as usize])
                    .collect()
            })
            .collect();
        let marks: Vec<(usize, usize, u32)> = listed
            .fetch_excluded
            .iter()
            .map(|mark| (mark.query, mark.position, mark.ordinal))
            .collect();
        let reads = |reads: &[XFetchedRead]| -> Vec<(usize, u32, bool, usize)> {
            reads
                .iter()
                .map(|read| (read.query, read.key.ordinal, read.kept, read.before))
                .collect()
        };
        (
            kept,
            marks,
            reads(&listed.fetched_utf8.reads),
            reads(&listed.fetched_utf8.unreadable),
        )
    };
    // The ordinal order reads sexact (query 2's), then sfail, then sok1: query 0's sok1 is the
    // first UTF8String read, sfail's list stays in its place.
    assert_eq!(
        fetched(&[2, 1, 3], &[3, 0]),
        (
            vec![vec![2, 1], vec![0]],
            vec![(0, 2, 3), (2, 0, 3)],
            vec![(0, 2, true, 0), (2, 0, true, 0)],
            vec![(0, 1, true, 1)],
        )
    );
    // sfail first in its query: the UTF8String reads after it come too (each fetch reads its
    // own subject), in the lists' order.
    assert_eq!(
        fetched(&[1, 0, 2], &[2]),
        (
            vec![vec![1, 0, 2], vec![2]],
            vec![],
            vec![(0, 0, true, 1), (0, 2, true, 2), (2, 2, true, 0)],
            vec![(0, 1, true, 0)],
        )
    );
    drop(database);
    std::fs::remove_dir_all(&dir).unwrap();
}

// `x_list` lists the subjects and renames them to their ranks with the stored lengths and no
// copy; the redo reads the stored residues by rank; after the redo `x_read_shown` keeps the
// residues that the reports read (p03 and p08 hold an O).
#[test]
fn listed_subjects_read_the_stored_residues_by_rank() {
    let database = open("prot_mv");
    let list = |oid: u32, raw_score: i32| BlastpHspList {
        oid,
        query_index: 0,
        hsps: vec![test_hsp(oid, raw_score), test_hsp(oid, raw_score - 1)],
        best_evalue: 1e-5,
    };
    let make = || {
        let mut first = BlastpHitList::new(10);
        for (oid, score) in [(7, 60), (2, 55), (9, 50)] {
            first.update(list(oid, score));
        }
        let mut second = BlastpHitList::new(10);
        second.update(list(2, 70));
        second.update(list(0, 65));
        vec![Some(first), None, Some(second)]
    };
    let mut lists = make();
    let listed = ListedSubjects::x_list(&database, &mut lists, &mut [], true).unwrap();
    assert_eq!(listed.ordinals, [0, 2, 7, 9]);
    assert!(listed.encoded.is_empty());
    // The subjects are renamed to their ranks: ordinals 7, 2, 9 and 2, 0 are ranks 2, 1, 3
    // and 1, 0.
    let ranks = |lists: &[Option<BlastpHitList>]| -> Vec<Vec<u32>> {
        lists
            .iter()
            .flatten()
            .map(|hit_list| hit_list.hsplist_array.iter().map(|l| l.oid).collect())
            .collect()
    };
    assert_eq!(ranks(&lists), [vec![2, 1, 3], vec![1, 0]]);
    // The stored residues of each rank (between the sentinels), straight from the database.
    let stored: Vec<Vec<u8>> = listed
        .ordinals
        .iter()
        .map(|&ordinal| {
            database
                .db
                .read_sequence(ordinal)
                .unwrap()
                .protein(0)
                .to_vec()
        })
        .collect();
    let lengths: Vec<usize> = stored.iter().map(Vec::len).collect();
    assert_eq!(lengths[3], 300);
    let subjects = listed.redo_subjects(&database, None);
    assert_eq!(subjects.len(), 4);
    for (rank, &length) in lengths.iter().enumerate() {
        assert_eq!(subjects.aa_len(rank), Some(length));
        let read = subjects.read(rank as u32).unwrap();
        assert_eq!(read.residues(), &stored[rank][..]);
    }
    assert_eq!(subjects.aa_len(4), None);
    // A final hit list of ranks 1 (p03, with an O) and 3 (without); rank 2 (p08) holds an O but
    // is in no final list.
    let mut final_list = BlastpHitList::new(10);
    final_list.update(list(1, 60));
    final_list.update(list(3, 50));
    let final_lists = vec![None, Some(final_list)];
    // With `WithO`, the HSPs of a query with an O (query 0 here) keep every subject's residues.
    for (residues, query_recounted, kept) in [
        (XShownResidues::WithO, &[][..], [false, true, false, false]),
        (
            XShownResidues::WithO,
            &[false, true],
            [false, true, false, false],
        ),
        (XShownResidues::WithO, &[true], [false, true, false, true]),
        (XShownResidues::Final, &[][..], [false, true, false, true]),
        (XShownResidues::Listed, &[][..], [true; 4]),
    ] {
        let mut shown = ListedSubjects::x_list(&database, &mut make(), &mut [], true).unwrap();
        // The redo reads the subjects of the final lists (and finds the O of p03).
        for rank in [1, 3] {
            shown.redo_subjects(&database, None).read(rank).unwrap();
        }
        shown
            .x_read_shown(&database, &final_lists, residues, query_recounted)
            .unwrap();
        assert_eq!(shown.encoded.len(), 4, "{residues:?}");
        for (rank, kept) in kept.into_iter().enumerate() {
            assert_eq!(
                shown.encoded[rank].aa_len, lengths[rank],
                "{residues:?} {rank}"
            );
            if kept {
                // Between two sentinel bytes (the gap residue, as the search's letters have
                // them).
                assert_eq!(
                    shown.encoded[rank].aa_seq.len(),
                    lengths[rank] + 2,
                    "{residues:?} {rank}"
                );
                assert_eq!(
                    (
                        shown.encoded[rank].aa_seq[0],
                        shown.encoded[rank].aa_seq[lengths[rank] + 1]
                    ),
                    (NCBISTDAA_GAP, NCBISTDAA_GAP),
                    "{residues:?} {rank}"
                );
                assert_eq!(
                    &shown.encoded[rank].aa_seq[1..=lengths[rank]],
                    &stored[rank][..],
                    "{residues:?} {rank}"
                );
            } else {
                assert!(shown.encoded[rank].aa_seq.is_empty(), "{residues:?} {rank}");
            }
        }
    }
    // `read` (the unit tests' listed subjects) is `Listed`.
    let read = ListedSubjects::read(&database, &mut make(), &mut []).unwrap();
    assert_eq!(read.encoded[2].aa_len, lengths[2]);
    assert_eq!(read.encoded[3].aa_seq.len(), 302);
}

// PHI-BLAST's traceback reads a subject in place (`XRedoSubjects::residues_and_sentinel`): the
// residues followed by the sentinel after them, an encoded subject's trailing sentinel or the
// sequence file's byte after the letters, the byte that the preliminary stage's block holds there
// (NUL in a well-formed volume, another value in a damaged one); with `-db_hard_mask` the
// residues carry the masks (mask_prot_v4: algorithm 21 masks ordinals 0, 2 and 4).
#[test]
fn redo_subjects_give_the_residues_and_the_sentinel_after_them() {
    use crate::algorithm::blastp::encoding::encode_protein_sequence;
    use crate::algorithm::blastp::x_redo_subjects::{XDbSubjects, XRedoSubjects};
    use std::sync::atomic::AtomicBool;

    let encoded = [
        encode_protein_sequence(b"MKVLAAGIV"),
        encode_protein_sequence(b"W"),
    ];
    let subjects = XRedoSubjects::Encoded(&encoded);
    for (s_idx, subject) in encoded.iter().enumerate() {
        let read = subjects.read(s_idx as u32).unwrap();
        let in_place = subjects.residues_and_sentinel(s_idx as u32, &read);
        assert_eq!(in_place, &subject.aa_seq[1..]);
        assert_eq!(in_place.split_last(), Some((&0, read.residues())));
    }

    let ordinals = [0u32, 1, 2, 3, 4];
    let recounted: Vec<AtomicBool> = ordinals.iter().map(|_| AtomicBool::new(false)).collect();
    // Each rank's residues and residues with the sentinel, and the stored bytes from the
    // sentinel before the residues to the one after them.
    let read_all = |name: &str, hard_mask: Option<i32>| -> Vec<(Vec<u8>, Vec<u8>, Vec<u8>)> {
        let database =
            BlastpDatabase::open(name, &ApplicationSettings::default(), "BLASTP").unwrap();
        let lengths: Vec<u32> = ordinals
            .iter()
            .map(|&ordinal| database.db.protein_length(ordinal).unwrap())
            .collect();
        let subjects = XRedoSubjects::Database(XDbSubjects {
            db: &database.db,
            ordinals: &ordinals,
            lengths: &lengths,
            program: "BLASTP",
            recounted: &recounted,
            hard_mask,
        });
        ordinals
            .iter()
            .map(|&rank| {
                let read = subjects.read(rank).unwrap();
                let stored = database.db.read_sequence(ordinals[rank as usize]).unwrap();
                (
                    read.residues().to_vec(),
                    subjects.residues_and_sentinel(rank, &read).to_vec(),
                    stored.protein_with_sentinels(0).to_vec(),
                )
            })
            .collect()
    };
    let intact = read_all(&fixture("mask_prot_v4"), None);
    for (residues, in_place, stored) in &intact {
        assert_eq!(in_place[..], stored[1..]);
        assert_eq!(in_place.split_last(), Some((&0, &residues[..])));
    }
    let masked = read_all(&fixture("mask_prot_v4"), Some(21));
    for (rank, (residues, in_place, stored)) in masked.iter().enumerate() {
        assert_eq!(
            in_place.split_last(),
            Some((&stored[stored.len() - 1], &residues[..]))
        );
        assert_eq!(*residues != intact[rank].0, rank % 2 == 0, "rank {rank}");
    }

    // A copy whose byte after the letters of ordinal 1 is 7: the stored letters with that byte.
    let dir = crate::utils::test_dir::TempDir::unique("blastp-in-place");
    for ext in ["pin", "psq", "phr"] {
        let file = format!("mask_prot_v4.{ext}");
        std::fs::copy(
            std::path::Path::new(&fixture("mask_prot_v4")).with_file_name(&file),
            dir.join(&file),
        )
        .unwrap();
    }
    // The file: a NUL, then each sequence's letters followed by a NUL.
    let after_1 = 1 + intact[0].0.len() + 1 + intact[1].0.len();
    let psq = dir.join("mask_prot_v4.psq");
    let mut bytes = std::fs::read(&psq).unwrap();
    assert_eq!(bytes[after_1], 0);
    bytes[after_1] = 7;
    std::fs::write(&psq, bytes).unwrap();
    let damaged = read_all(dir.join("mask_prot_v4").to_str().unwrap(), None);
    for (rank, (residues, in_place, stored)) in damaged.iter().enumerate() {
        assert_eq!(residues, &intact[rank].0, "rank {rank}");
        assert_eq!(in_place[..], stored[1..], "rank {rank}");
        let sentinel = if rank == 1 { 7 } else { 0 };
        assert_eq!(in_place.split_last(), Some((&sentinel, &residues[..])));
    }
}

// The listed subjects stand for the subject set after the preliminary stage: ranks
// in ordinal order, with the stored letters (O is O; p03 and p08 of the fixture).
#[test]
fn listed_subjects_are_read_by_ordinal_and_renamed_to_ranks() {
    let database = open("prot_mv");
    let list = |oid: u32, raw_score: i32| BlastpHspList {
        oid,
        query_index: 0,
        hsps: vec![test_hsp(oid, raw_score), test_hsp(oid, raw_score - 1)],
        best_evalue: 1e-5,
    };
    let mut first = BlastpHitList::new(10);
    for (oid, score) in [(7, 60), (2, 55), (9, 50)] {
        first.update(list(oid, score));
    }
    let mut second = BlastpHitList::new(10);
    second.update(list(2, 70));
    second.update(list(0, 65));
    let mut hit_lists = vec![Some(first), None, Some(second)];
    let listed = ListedSubjects::read(&database, &mut hit_lists, &mut []).unwrap();
    assert_eq!(listed.ordinals, [0, 2, 7, 9]);
    let titles = listed.read_titles(&database, &hit_lists, &[0]).unwrap();
    let oids = |hit_list: &Option<BlastpHitList>| -> Vec<(u32, Vec<u32>)> {
        let hit_list = hit_list.as_ref().unwrap();
        hit_list.hsplist_array[..hit_list.hsplist_count]
            .iter()
            .map(|l| (l.oid, l.hsps.iter().map(|hsp| hsp.s_idx).collect()))
            .collect()
    };
    let mut renamed = oids(&hit_lists[0]);
    renamed.sort();
    assert_eq!(renamed, [(1, vec![1, 1]), (2, vec![2, 2]), (3, vec![3, 3])]);
    let mut renamed = oids(&hit_lists[2]);
    renamed.sort();
    assert_eq!(renamed, [(0, vec![0, 0]), (1, vec![1, 1])]);
    // p03: every letter; the redo and the report read the stored letters (O is O).
    assert_eq!(
        titles.records()[1].title(),
        b"p03 every letter of NCBIstdaa but the gap"
    );
    assert_eq!(
        titles.records()[1].seq(),
        b"ABCDEFGHIKLMNPQRSTVWXYZUOJMHCENQT"
    );
    let redone: String = listed.encoded[1].aa_seq[1..=listed.encoded[1].aa_len]
        .iter()
        .map(|&residue| ncbistdaa_to_ascii(residue))
        .collect();
    assert_eq!(redone, "ABCDEFGHIKLMNPQRSTVWXYZUOJMHCENQT");
    assert_eq!(listed.encoded[1].aa_seq.len(), 35);
    assert_eq!(
        titles.records()[2].seq(),
        b"MUGYDNEDMDNEPCNDCRACIGFRYKYMMVKWOFASVIHWKHVWDJ"
    );
    assert_eq!(listed.encoded[3].aa_len, 300);
    // The tabular ids of the subjects with rows, the stored titles for `stitle`.
    let (ids, accessions) = titles.tabular_subject_ids(&hit_lists, true, &[]).unwrap();
    assert!(accessions.is_empty());
    assert_eq!(
        ids.iter().map(|id| id.as_deref()).collect::<Vec<_>>(),
        [Some(&b"p01"[..]), Some(b"p03"), Some(b"p08"), Some(b"p10")]
    );
    assert_eq!(
        titles.stitles()[0].as_ref(),
        b"p01 first protein [Test organism]"
    );
    titles
        .check_shown_titles(&database, [0usize, 1, 2, 3], &HitLoads::default())
        .unwrap();
    titles
        .check_reported_titles(
            &database,
            &hit_lists,
            shared::TitleReads::Reports,
            every_loaded,
        )
        .unwrap();
}

// The residues that the reports keep (`XShownEncoded::x_lend`) take the idle buffers of the pool
// that have touched their bytes already, the longest subjects first (in rank order the first long
// subject would take the larger buffer and the longest none); a subject that no idle buffer holds
// without new pages takes none (its read makes one of exactly its bytes); a short subject takes
// none. When the reports are done, the pool's buffers go back to it, and only those.
#[test]
fn shown_residues_take_resident_buffers_longest_first() {
    use crate::utils::x_mapped::{XPool, X_MAPPED_ALLOCATOR, X_MAPPED_FROM};
    fn unbounded() -> usize {
        usize::MAX
    }
    // A pool of this test's own, which no parallel test takes from.
    static POOL: XPool<u8> = XPool::new(unbounded);
    struct TestPool;
    impl XShownPool for TestPool {
        fn pool() -> &'static XPool<u8> {
            &POOL
        }
    }
    let mf = X_MAPPED_FROM;
    // Idle buffers that touched 3 MiB + 2, 2 MiB + 2 and 1 MiB + 5 bytes.
    let mut idle: Vec<Vec<u8>> = [3 * mf + 2, 2 * mf + 2, mf + 5]
        .iter()
        .map(|&len| POOL.x_filled(len, 7))
        .collect();
    let addrs: Vec<usize> = idle.iter().map(|v| v.as_ptr() as usize).collect();
    for v in &mut idle {
        POOL.give(v);
    }
    // By rank: 1 MiB + 10 residues (1 MiB + 12 bytes: more than the third buffer touched), 40,
    // 2 MiB, 3 MiB, and 5 MiB not read.
    let lengths = [mf + 10, 40, 2 * mf, 3 * mf, 5 * mf];
    let subjects = lengths
        .iter()
        .map(|&aa_len| EncodedProtein {
            aa_seq: Vec::new(),
            aa_len,
        })
        .collect();
    let shown = XShownEncoded::<TestPool>::x_lend(subjects, &[0, 1, 2, 3]);
    let held: Vec<usize> = shown.iter().map(|s| s.aa_seq.as_ptr() as usize).collect();
    if X_MAPPED_ALLOCATOR {
        assert_eq!(shown.lent, vec![3, 2], "the longest subjects first");
        assert_eq!((held[3], held[2]), (addrs[0], addrs[1]));
        for rank in [0, 1, 4] {
            assert_eq!(
                shown[rank].aa_seq.capacity(),
                0,
                "rank {rank}: no pool buffer"
            );
        }
        assert!(
            POOL.contains_idle(addrs[2]),
            "a buffer that touched too few bytes stays"
        );
    } else {
        assert!(shown.lent.is_empty());
    }
    drop(shown);
    if X_MAPPED_ALLOCATOR {
        for addr in &addrs {
            assert!(POOL.contains_idle(*addr), "the lent buffers go back");
        }
    }
    // A buffer that the pool did not lend is freed, not pooled, however long.
    let exact = Vec::with_capacity(2 * mf + 2);
    let exact_addr = exact.as_ptr() as usize;
    let mut shown = XShownEncoded::<TestPool>::x_lend(
        vec![EncodedProtein {
            aa_seq: Vec::new(),
            aa_len: 2 * mf,
        }],
        &[],
    );
    shown.subjects[0].aa_seq = exact;
    drop(shown);
    assert!(!POOL.contains_idle(exact_addr));
    POOL.x_clear_idle();
}

// EXPERIMENT (LOSAT_X_BPLISTEDLEAN): the lean titles are the records' titles, rank by rank,
// with one shared empty title for the subjects in no final hit list, and the stored residues
// give the records' letters (`x_listed_lean.rs`).
#[test]
fn lean_titles_are_the_records_titles_and_letters() {
    let database = open("prot_mv");
    let list = |oid: u32, raw_score: i32| BlastpHspList {
        oid,
        query_index: 0,
        hsps: vec![test_hsp(oid, raw_score)],
        best_evalue: 1e-5,
    };
    let mut first = BlastpHitList::new(10);
    for (oid, score) in [(7, 60), (2, 55), (9, 50)] {
        first.update(list(oid, score));
    }
    let mut second = BlastpHitList::new(10);
    second.update(list(2, 70));
    second.update(list(0, 65));
    let mut hit_lists = vec![Some(first), None, Some(second)];
    let listed = ListedSubjects::read(&database, &mut hit_lists, &mut []).unwrap();
    // Ordinal ids 7 and 9 (ranks 2 and 3) stay listed but leave the final hit lists.
    let first = hit_lists[0].as_mut().unwrap();
    first.hsplist_array.retain(|hsp_list| hsp_list.oid == 1);
    first.hsplist_count = first.hsplist_array.len();
    let records = listed.read_titles(&database, &hit_lists, &[0]).unwrap();
    let lean = listed
        .x_read_titles_lean(&database, &hit_lists, &[0])
        .unwrap();
    let ListedShown::Lean(lean_titles) = &lean.shown else {
        panic!("lean titles");
    };
    assert!(matches!(records.shown, ListedShown::Records(_)));
    assert_eq!(lean_titles.len(), 4);
    for rank in 0..4 {
        assert_eq!(
            lean.title(rank),
            records.records()[rank].title(),
            "rank {rank}"
        );
        assert_eq!(
            lean.replaced_title_bytes[rank],
            records.replaced_title_bytes[rank]
        );
    }
    assert_eq!(lean.title(1), b"p03 every letter of NCBIstdaa but the gap");
    assert!(lean.title(2).is_empty() && lean.title(3).is_empty());
    assert_eq!(lean_titles[2].as_ptr(), lean_titles[3].as_ptr());
    assert_eq!(
        lean.tabular_subject_ids(&hit_lists, true, &[]).unwrap(),
        records.tabular_subject_ids(&hit_lists, true, &[]).unwrap()
    );
    lean.check_shown_titles(&database, [0usize, 1], &HitLoads::default())
        .unwrap();
    lean.check_reported_titles(
        &database,
        &hit_lists,
        shared::TitleReads::Reports,
        every_loaded,
    )
    .unwrap();
    let texts = |titles: &ListedTitles<'_>| -> Vec<Vec<u8>> {
        titles
            .stitles()
            .iter()
            .map(|title| title.to_vec())
            .collect()
    };
    assert_eq!(texts(&lean), texts(&records));
    // Titles, flags and every letter against the stored residues.
    x_assert_same_titles_and_letters(&lean, &records);
}

// blast_seqalign.cpp:1569-1582 and seqdbvol.cpp:2302-2310: NCBI opens a volume's
// header file when the Seq-aligns of the final hit lists are made, query by query and
// in the order of each hit list; a subject that is in no final hit list is never read.
// prot_mv: volume 00 holds the ordinal ids 0-2, 01 holds 3, 05 holds 9.
// (A path in the system's temporary directory: Unix spelling.)
#[cfg(unix)]
#[test]
fn titles_are_read_for_the_final_hit_lists_in_ncbis_order() {
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-db-nohdr-{}-{:?}",
        crate::utils::test_dir::process_id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    for entry in std::fs::read_dir(fixture("prot_mv.pal").trim_end_matches("prot_mv.pal")).unwrap()
    {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_str().unwrap().to_string();
        if name.starts_with("prot_mv.") && name != "prot_mv.00.phr" && name != "prot_mv.05.phr" {
            std::fs::copy(&path, dir.join(&name)).unwrap();
        }
    }
    let name = dir.join("prot_mv").to_str().unwrap().to_string();
    let database = BlastpDatabase::open(&name, &ApplicationSettings::default(), "BLASTP").unwrap();
    let list = |oid: u32, best_evalue: f64| BlastpHspList {
        oid,
        query_index: 0,
        hsps: vec![test_hsp(oid, 60)],
        best_evalue,
    };
    let hit_list = |lists: Vec<BlastpHspList>, count: usize| {
        let mut hit_list = BlastpHitList::new(10);
        hit_list.hsplist_array = lists;
        hit_list.hsplist_count = count;
        Some(hit_list)
    };
    // Query 1 reports ordinal id 3 (volume 01); ordinal id 1 (volume 00, no header
    // file) is in its list past the count, and is not read.
    let mut hit_lists = vec![None, hit_list(vec![list(3, 1e-9), list(1, 1e-3)], 1)];
    let listed = ListedSubjects::read(&database, &mut hit_lists, &mut []).unwrap();
    assert_eq!(listed.ordinals, [1, 3]);
    let titles = listed.read_titles(&database, &hit_lists, &[0]).unwrap();
    assert_eq!(
        titles.records()[1].title(),
        b"p04 lower case and ambiguity codes"
    );
    assert_eq!(titles.records()[0].title(), b"");
    assert_eq!(titles.records()[0].seq(), b"I");
    // EXPERIMENT (LOSAT_X_BPLISTEDLEAN): the lean titles do not read it either.
    let lean = listed
        .x_read_titles_lean(&database, &hit_lists, &[0])
        .unwrap();
    assert_eq!(lean.title(1), b"p04 lower case and ambiguity codes");
    assert_eq!(lean.title(0), b"");
    // Query 2 reports ordinal id 9 (volume 05) before ordinal id 0 (volume 00): the
    // first header file read is that of volume 05, in query 2's batch.
    let mut hit_lists = vec![
        None,
        hit_list(vec![list(3, 1e-9), list(1, 1e-3)], 1),
        hit_list(vec![list(9, 1e-9), list(0, 1e-5)], 2),
    ];
    let listed = ListedSubjects::read(&database, &mut hit_lists, &mut []).unwrap();
    assert_eq!(listed.ordinals, [0, 1, 3, 9]);
    let error = listed
        .read_titles(&database, &hit_lists, &[0])
        .err()
        .expect("a missing header file")
        .downcast::<ErrorAfterBatchReports>()
        .expect("NCBI's error, with the query that reached it");
    assert_eq!(error.query, Some(2));
    let native = error
        .error
        .downcast_ref::<NativeError>()
        .expect("NCBI's error");
    assert_eq!(native.exit, 2);
    // EXPERIMENT (LOSAT_X_BPLISTEDLEAN): the lean titles are read in the same order, with
    // the same error.
    let lean_error = listed
        .x_read_titles_lean(&database, &hit_lists, &[0])
        .err()
        .expect("a missing header file")
        .downcast::<ErrorAfterBatchReports>()
        .expect("NCBI's error, with the query that reached it");
    assert_eq!(lean_error.query, Some(2));
    assert_eq!(
        lean_error
            .error
            .downcast_ref::<NativeError>()
            .unwrap()
            .message,
        native.message
    );
    // The volume is recorded under its directory normalised with symbolic links
    // followed (seqdbalias.cpp:851-862, `NormalizePath` of `dir_name` with `eFollowLinks`), so
    // the message names that directory: on macOS the temporary directory under `/var`
    // is shown under `/private/var`.
    assert_eq!(
        String::from_utf8(native.message.clone()).unwrap(),
        format!(
            "LOSAT database error: Error: File ({}) not found.\n",
            dir.canonicalize().unwrap().join("prot_mv.05.phr").display()
        )
    );
    drop(database);
    std::fs::remove_dir_all(&dir).unwrap();
}

// Line RG-XT item X7-2h-U12 (K-B): LOSAT's refusal of a read of the call's titles (z1 of
// `tests/db_search/tchar/tc_v5z_p`, whose `lcl|` id holds the byte 0xE9) ends the reads and is held
// with the first query of the read's batch (`ParsedSubjects::hold`), taken once: the
// reads of the batches before it are made, none after it; NCBI's run may end before that batch.
// The lean reader (EXPERIMENT LOSAT_X_BPLISTEDLEAN) holds it alike.
#[test]
fn a_refused_title_read_ends_the_reads_and_is_held_with_its_batch() {
    let tchar = |name: &str| {
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/tchar")
            .join(name)
            .display()
            .to_string()
    };
    let name = format!("{} {}", tchar("tc_v5_p"), tchar("tc_v5z_p"));
    let database = BlastpDatabase::open(&name, &ApplicationSettings::default(), "BLASTP").unwrap();
    let list = |oid: u32| BlastpHspList {
        oid,
        query_index: 0,
        hsps: vec![test_hsp(oid, 60)],
        best_evalue: 1e-9,
    };
    let hit_list = |oid: u32| {
        let mut hit_list = BlastpHitList::new(10);
        hit_list.hsplist_array = vec![list(oid)];
        hit_list.hsplist_count = 1;
        Some(hit_list)
    };
    // Queries 0 and 2 report w1 (ordinal id 0, `tc_v5_p`), query 1 z1 (ordinal id 1).
    let mut hit_lists = vec![hit_list(0), hit_list(1), hit_list(0)];
    let listed = ListedSubjects::read(&database, &mut hit_lists, &mut []).unwrap();
    assert_eq!(listed.ordinals, [0, 1]);
    const REFUSAL: &str = "database sequence 1 has a stored Seq-id with a byte outside";
    // A batch per query: the refused read is of the batch of query 1; w1's read before it is made.
    for lean in [false, true] {
        let titles = if lean {
            listed.x_read_titles_lean(&database, &hit_lists, &[0, 1, 2])
        } else {
            listed.read_titles(&database, &hit_lists, &[0, 1, 2])
        }
        .unwrap();
        assert_eq!(titles.refused_batch(), Some(1), "lean {lean}");
        assert!(titles.title(0).starts_with(b"w1 fam"), "lean {lean}");
        assert_eq!(titles.title(1), b"", "lean {lean}");
        let refusal = titles.take_title_refusal().unwrap().to_string();
        assert!(refusal.starts_with(REFUSAL), "{refusal}");
        assert!(titles.take_title_refusal().is_none());
    }
    // One batch of queries 0 to 2: the refused batch is the first.
    let titles = listed.read_titles(&database, &hit_lists, &[0]).unwrap();
    assert_eq!(titles.refused_batch(), Some(0));
    // The call's reads (`CallTitles::titles`): the refusal of a read of its first batch comes at
    // once; a later batch's is held for the run's end.
    let batch = |searched: std::ops::Range<usize>| crate::blastinput::seq_range::RangedBatch {
        input: searched.clone(),
        searched,
    };
    let one = [batch(0..3)];
    let refusal = CallTitles::new(Some(&database), &one)
        .titles(Some(&listed), &hit_lists, false)
        .err()
        .expect("the first batch's refusal at once")
        .to_string();
    assert!(refusal.starts_with(REFUSAL), "{refusal}");
    let each = [batch(0..1), batch(1..2), batch(2..3)];
    let held = CallTitles::new(Some(&database), &each)
        .titles(Some(&listed), &hit_lists, false)
        .unwrap()
        .expect("a database's titles");
    assert_eq!(held.refused_batch(), Some(1));
    assert!(held.take_title_refusal().is_some());
    // Without the refused subject, nothing is held.
    let mut hit_lists = vec![hit_list(0)];
    let listed = ListedSubjects::read(&database, &mut hit_lists, &mut []).unwrap();
    let titles = listed.read_titles(&database, &hit_lists, &[0]).unwrap();
    assert_eq!(titles.refused_batch(), None);
    assert!(titles.take_title_refusal().is_none());
}

// NCBI BLAST+ 2.17.0 writes `Error: (803.7) [blastp] Blast-def-line-set.E.title`,
// `Bad char [0xE9] in string at byte 24` and the stored title to standard error
// each time it reads such a definition line past SeqDB's header cache
// (`check_reported_titles`, `title_posts`).
// (A path in the system's temporary directory or in an error text: Unix spelling.)
#[cfg(unix)]
#[test]
fn a_reported_title_with_a_byte_outside_the_visible_range_is_rejected() {
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-db-badtitle-{}-{:?}",
        crate::utils::test_dir::process_id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    for ext in ["pin", "psq"] {
        std::fs::copy(fixture("prot_v4") + "." + ext, dir.join(format!("b.{ext}"))).unwrap();
    }
    // The title of p10 (`p10 last protein`) with a byte of Latin-1 in it.
    let mut header = std::fs::read(fixture("prot_v4") + ".phr").unwrap();
    let at = header
        .windows(16)
        .position(|window| window == b"p10 last protein")
        .expect("the title of p10");
    header[at + 5] = 0xE9;
    std::fs::write(dir.join("b.phr"), header).unwrap();
    let name = dir.join("b").to_str().unwrap().to_string();
    let database = BlastpDatabase::open(&name, &ApplicationSettings::default(), "BLASTP").unwrap();
    let list = |oid: u32| BlastpHspList {
        oid,
        query_index: 0,
        hsps: vec![test_hsp(oid, 60)],
        best_evalue: 1e-5,
    };
    // A subject whose title is clean: nothing to reject.
    let mut clean = BlastpHitList::new(10);
    clean.update(list(0));
    let mut hit_lists = vec![Some(clean)];
    let listed = ListedSubjects::read(&database, &mut hit_lists, &mut []).unwrap();
    let titles = listed.read_titles(&database, &hit_lists, &[0]).unwrap();
    titles
        .check_reported_titles(
            &database,
            &hit_lists,
            shared::TitleReads::Reports,
            every_loaded,
        )
        .unwrap();
    // Its load is noted for a later call of the run only (`SeqDb::prefetch_blobs`), of a batch
    // that prefetches: the search of a run's one call makes no model of NCBI's caches.
    for (title_reads, run_ends) in [
        (shared::TitleReads::SeqAligns, false),
        (shared::TitleReads::Prefetched, true),
        (shared::TitleReads::Prefetched, false),
    ] {
        let database =
            BlastpDatabase::open(&name, &ApplicationSettings::default(), "BLASTP").unwrap();
        let posts = titles.title_posts(
            &database,
            (&hit_lists, &[]),
            [(&(0..1), Some(0))],
            (title_reads, run_ends),
            None,
            None,
            &|_, _| true,
        );
        assert!(posts.unwrap().is_empty());
        let noted = database.seqdb().has_title_caches();
        assert_eq!(
            noted,
            title_reads == shared::TitleReads::Prefetched && !run_ends
        );
    }
    // The subject with the bad byte: read as `#`, and rejected when it is reported.
    let mut bad = BlastpHitList::new(10);
    bad.update(list(9));
    bad.update(list(0));
    let mut hit_lists = vec![Some(bad)];
    let listed = ListedSubjects::read(&database, &mut hit_lists, &mut []).unwrap();
    let titles = listed.read_titles(&database, &hit_lists, &[0]).unwrap();
    assert_eq!(titles.records()[1].title(), b"p10 l#st protein");
    let error = titles
        .check_reported_titles(
            &database,
            &hit_lists,
            shared::TitleReads::Reports,
            every_loaded,
        )
        .unwrap_err();
    assert!(
        format!("{error:#}")
            .starts_with("database sequence 9 has a stored title with a byte outside ' ' to '~'"),
        "{error:#}"
    );
    // EXPERIMENT (LOSAT_X_BPLISTEDLEAN): the lean titles hold the same title and flag, and
    // give the same refusal.
    let lean = listed
        .x_read_titles_lean(&database, &hit_lists, &[0])
        .unwrap();
    assert_eq!(lean.title(1), b"p10 l#st protein");
    let lean_error = lean
        .check_reported_titles(
            &database,
            &hit_lists,
            shared::TitleReads::Reports,
            every_loaded,
        )
        .unwrap_err();
    assert_eq!(format!("{lean_error:#}"), format!("{error:#}"));
    // Where only the Seq-aligns read the definition lines (outfmt 8, 9, 11 and 12), NCBI's
    // posts are written instead: one per bad byte at the first read of the subject, none at a
    // read that SeqDB's header cache answers.
    titles
        .check_reported_titles(
            &database,
            &hit_lists,
            shared::TitleReads::SeqAligns,
            every_loaded,
        )
        .unwrap();
    let posts = titles
        .title_posts(
            &database,
            (&hit_lists, &[]),
            [(&(0..1), Some(0))],
            (shared::TitleReads::SeqAligns, false),
            None,
            None,
            &|_, _| true,
        )
        .unwrap();
    assert_eq!(posts.len(), 1);
    assert_eq!(posts[0].0, 0);
    let post: &[u8] = b"Error: (803.7) [blastp] Blast-def-line-set.E.title\nBad char [0xE9] in \
          string at byte 24\np10 l\xe9st protein\n";
    assert_eq!(posts[0].1.text(), post);
    assert!(titles
        .title_posts(
            &database,
            (&hit_lists, &[]),
            [(&(0..1), Some(0))],
            (shared::TitleReads::SeqAligns, false),
            None,
            None,
            &|_, _| true,
        )
        .unwrap()
        .is_empty());
    // RG-KB 9b-2: with the prefetch (a table, `TitleReads::Prefetched`), the batch's prefetch
    // loads the subject once more (its header found in the cache, its ids registered: one post),
    // and a batch after finds its blob in NCBI's cache of released blobs (nothing). Each row
    // that reads the definition line posts it again (`title_decodes`, by rank).
    titles
        .check_reported_titles(
            &database,
            &hit_lists,
            shared::TitleReads::Prefetched,
            every_loaded,
        )
        .unwrap();
    database.seqdb().restart_header_reads();
    let posts = titles
        .title_posts(
            &database,
            (&hit_lists, &[]),
            [(&(0..1), Some(0))],
            (shared::TitleReads::Prefetched, false),
            None,
            None,
            &|_, _| true,
        )
        .unwrap();
    assert_eq!(posts.len(), 1);
    assert_eq!(posts[0].1.text(), [post, post].concat());
    assert!(titles
        .title_posts(
            &database,
            (&hit_lists, &[]),
            [(&(0..1), Some(0))],
            (shared::TitleReads::Prefetched, false),
            None,
            None,
            &|_, _| true,
        )
        .unwrap()
        .is_empty());
    let decodes = titles.title_decodes(&database);
    assert_eq!(decodes.of(1).map(|posts| posts.text()), Some(post.to_vec()));
    assert!(decodes.of(0).is_none());
    drop(database);
    std::fs::remove_dir_all(&dir).unwrap();
}

// The compact preliminary lists (`x_prelim_compact.rs`) are listed and renamed to ranks with
// the lists of full HSPs, before they are expanded.
#[test]
fn compact_lists_are_listed_and_renamed_with_the_others() {
    use crate::algorithm::blastp::gapalign::BlastpPreliminaryHsp;
    let database = open("prot_mv");
    let compact = |oid: u32| BlastpHspList {
        oid,
        query_index: 1,
        hsps: vec![XPrelimHsp {
            hsp: BlastpPreliminaryHsp {
                query_start: 0,
                query_end: 10,
                subject_start: 0,
                subject_end: 10,
                gapped_query_start: 1,
                gapped_subject_start: 1,
                raw_score: 60,
                query_context: 1,
                query_frame: 0,
                subject_frame: 0,
                query_length: 20,
                q_idx: 1,
                s_idx: oid,
            },
            e_value: 1e-5,
        }],
        best_evalue: 1e-5,
    };
    let mut off = BlastpHitList::new(10);
    off.update(BlastpHspList {
        oid: 7,
        query_index: 0,
        hsps: vec![test_hsp(7, 60)],
        best_evalue: 1e-5,
    });
    let mut compact_list = BlastpHitList::new(10);
    compact_list.update(compact(9));
    compact_list.update(compact(2));
    let mut hit_lists = vec![Some(off), None];
    let mut compact_lists = vec![None, Some(compact_list)];
    let listed = ListedSubjects::read(&database, &mut hit_lists, &mut compact_lists).unwrap();
    assert_eq!(listed.ordinals, [2, 7, 9]);
    assert_eq!(listed.encoded.len(), 3);
    let off = &hit_lists[0].as_ref().unwrap().hsplist_array[0];
    assert_eq!((off.oid, off.hsps[0].s_idx), (1, 1));
    let mut renamed: Vec<(u32, u32)> = compact_lists[1]
        .as_ref()
        .unwrap()
        .hsplist_array
        .iter()
        .map(|list| (list.oid, list.hsps[0].hsp.s_idx))
        .collect();
    renamed.sort();
    assert_eq!(renamed, [(0, 0), (2, 2)]);
}

#[test]
fn a_pssm_read_held_after_the_report_takes_the_holders_letters_first() {
    // Line DBID hr-3: the reads that another sequence holds after the query's report
    // (`ListedTitles::pssm_holds`) answer before the lookup's (`read`) and the subject's own
    // letters, for that query only. The reads keep another sequence's letters between two
    // sentinels (`SeqDb::x_read_protein_head`) and give them without.
    let mut reads = PssmReads::default();
    reads.read.insert(2, None);
    reads.read.insert(4, Some(b"\0READ\0".to_vec()));
    let own = || Ok(std::borrow::Cow::Borrowed(&b"OWN"[..]));
    assert_eq!(reads.letters(None, 0, 2, own).unwrap(), None);
    assert_eq!(
        reads.letters(None, 0, 3, own).unwrap().as_deref(),
        Some(&b"OWN"[..])
    );
    assert_eq!(
        reads.letters(None, 0, 4, own).unwrap().as_deref(),
        Some(&b"READ"[..])
    );
    let held =
        std::collections::BTreeMap::from([((0, 2), Some(b"\0HOLDER\0".to_vec())), ((1, 3), None)]);
    assert!(reads.held.set(held).is_ok());
    // A read held already is lent, not copied.
    let holder = reads.letters(None, 0, 2, own).unwrap();
    assert_eq!(holder.as_deref(), Some(&b"HOLDER"[..]));
    assert!(matches!(holder, Some(std::borrow::Cow::Borrowed(_))));
    assert!(reads.is_held(None, 0, 2) && !reads.is_held(None, 1, 2));
    // An apart answer's walk holds its own reads, in place of the lead walk's.
    let apart = std::collections::BTreeMap::from([((1, 2), None)]);
    assert!(!reads.is_held(Some(&apart), 0, 2) && reads.is_held(Some(&apart), 1, 2));
    assert_eq!(reads.letters(None, 1, 2, own).unwrap(), None);
    assert_eq!(reads.letters(None, 1, 3, own).unwrap(), None);
    assert_eq!(
        reads.letters(None, 0, 3, own).unwrap().as_deref(),
        Some(&b"OWN"[..])
    );
}

#[test]
fn pssm_reads_without_parsed_ids_reach_the_domain_loader_and_not_the_db_walk() {
    // Line DBID item dlz fix 2 (S3, probe `nn.it2`): a read by an ordinal id
    // (`gnl|BL_ORD_ID|n`, `unparsed`) loads only its own blob from `-db`, so the call's walk
    // does not take it (`after_reads`); deltablast's scope offers it to the domain database's
    // loader first (`domain_reads`), in the order of the reads, by query.
    let mut reads = PssmReads {
        order: vec![(0, vec![(3, 10, 12), (5, 4, 6)]), (2, vec![(5, 4, 6)])],
        ..PssmReads::default()
    };
    reads.unparsed.insert(5);
    assert_eq!(reads.after_reads(3), vec![vec![3], vec![], vec![]]);
    assert_eq!(reads.domain_reads(3), vec![vec![3, 5], vec![], vec![5]]);
    // Only the call's first `queries` queries.
    assert_eq!(reads.domain_reads(1), vec![vec![3, 5]]);
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:3408-3460
// NCBI reference (598d8ae6): c++/src/objects/seqloc/PDB_seq_id.cpp:53-66
/// `LoaderAnswers` (line DBID item dlzpdb) in one query batch: two PDB ids that differ only in the
/// case of the molecule name are one handle, so a domain hit `pdb|2XYZ|B` answered by its own
/// domain sequence and a main report's `pdb|2xyz|B` answered by `-db` join, in either order
/// (probes `pr.dm2.*`, `pp.dm3.*`); a chain's case gives another handle (probe `pt.dm6.*`), the
/// same sequence answers any id, and two asks of the main reports that `-db` answers are the
/// walk's.
#[test]
fn loader_answers_join_asks_of_one_handle() {
    let main_own = loader_ask(false, false, 0, true);
    let section_own = loader_ask(true, true, 1, false);
    for (first, second) in [(section_own, main_own), (main_own, section_own)] {
        let mut answers = LoaderAnswers::default();
        answers.next_batch(false, false, LastReport::InBatch, false);
        assert_eq!(one_ask(&mut answers, b"pdb|2XYZ|B", first), None);
        assert_eq!(one_ask(&mut answers, b"pdb|2xyz|B", second), Some(first));
    }
    let mut answers = LoaderAnswers::default();
    answers.next_batch(false, false, LastReport::InBatch, false);
    assert_eq!(one_ask(&mut answers, b"pdb|1ABC|A", section_own), None);
    assert_eq!(one_ask(&mut answers, b"pdb|1ABC|a", main_own), None);
    // The domain sequence answers the main report's id too (an accession's case: `ps.dm4.*`).
    assert_eq!(one_ask(&mut answers, b"sp|P00002.1|", section_own), None);
    assert_eq!(
        one_ask(
            &mut answers,
            b"sp|p00002.1|",
            loader_ask(false, true, 1, true)
        ),
        None
    );
    // Two -db sequences of one handle in the main reports: the walk's, not a join here.
    let main_db = |ordinal| loader_ask(false, false, ordinal, true);
    assert_eq!(one_ask(&mut answers, b"pdb|3DEF|C", main_db(2)), None);
    assert_eq!(one_ask(&mut answers, b"pdb|3def|C", main_db(3)), None);
    // A domain sequence for one of them is a join.
    assert_eq!(
        one_ask(
            &mut answers,
            b"pdb|3DEF|C",
            loader_ask(false, true, 4, true)
        ),
        Some(main_db(2))
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2313
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
/// `LoaderAnswers` across query batches (review 1 of line DBID item dlzpdb, S1): NCBI resets the
/// scope after each batch but with `-outfmt 5`, and each loader answers a later ask by the
/// sequence that it found for an earlier one of the handle; the domain loader is asked first. So
/// `-db`'s `pdb|2xyz|B` of batch 1 and the domain hit `pdb|2XYZ|B` of batch 2 each show their own
/// (`xb.ab.*`), while the domain hit of batch 1 answers `-db`'s id of batch 2 (`xb.ba.*`), and
/// `-outfmt 5` joins both orders (`xb.ab.f5`).
#[test]
fn loader_answers_join_across_batches() {
    let main_db = |ordinal| loader_ask(false, false, ordinal, true);
    let section_own = loader_ask(true, true, 1, false);
    let section_db = loader_ask(true, false, 5, false);
    let asks = |keeps_scope: bool, first: (&[u8], LoaderAsk), second: (&[u8], LoaderAsk)| {
        let mut answers = LoaderAnswers::default();
        answers.next_batch(false, keeps_scope, LastReport::InBatch, false);
        assert_eq!(one_ask(&mut answers, first.0, first.1), None);
        answers.next_batch(false, keeps_scope, LastReport::InBatch, false);
        one_ask(&mut answers, second.0, second.1)
    };
    let lower = b"pdb|2xyz|B".as_slice();
    let upper = b"pdb|2XYZ|B".as_slice();
    assert_eq!(asks(false, (lower, main_db(0)), (upper, section_own)), None);
    assert_eq!(
        asks(true, (lower, main_db(0)), (upper, section_own)),
        Some(main_db(0))
    );
    assert_eq!(
        asks(false, (upper, section_own), (lower, main_db(0))),
        Some(section_own)
    );
    // `-db`'s loader answers its later ask by its earlier sequence where the domain's declines.
    assert_eq!(
        asks(false, (lower, main_db(0)), (upper, section_db)),
        Some(main_db(0))
    );
}

/// `LoaderAnswers` of the other ids of a domain Bioseq (`sp|P00002.1|MAIN2|pdb|2XYZ|B`; probes
/// `px.dm7.*` of line DBID item dlzpdb): they join an ask of their handle made after the Bioseq's
/// load (the main reports' loads without a prefetch, `px.dm7.pf0`; rounds, whose domain sections
/// come first, `px.dm7.it2`; a later batch), not one made before it (the prefetch of one round,
/// `px.dm7.f6c`; an earlier batch), and are the ones named.
#[test]
fn loader_answers_join_other_ids_of_a_domain_bioseq() {
    let (main2, upper, lower) = (
        test_id(b"sp|P00002.1|MAIN2"),
        test_id(b"pdb|2XYZ|B"),
        test_id(b"pdb|2xyz|B"),
    );
    let section_own = loader_ask(true, true, 1, false);
    let held = [&main2, &main2, &upper];
    // (rounds follow, the main report's ask is prefetched, the two asks are of two batches, they
    // join in one batch)
    for (sections_first, prefetched, batches, joins) in [
        (false, true, false, false),
        (false, false, false, true),
        (true, true, false, true),
        (false, true, true, false),
    ] {
        let main_db = loader_ask(false, false, 0, prefetched);
        for section_first in [true, false] {
            let mut answers = LoaderAnswers::default();
            answers.next_batch(sections_first, false, LastReport::InBatch, false);
            let ask = |answers: &mut LoaderAnswers, section: bool| match section {
                true => answers.ask_joins(&main2, held, section_own),
                false => answers.ask_joins(&lower, [], main_db),
            };
            assert_eq!(ask(&mut answers, section_first), None);
            if batches {
                answers.next_batch(sections_first, false, LastReport::InBatch, false);
            }
            let named = match section_first {
                true => (&lower, section_own, true),
                false => (&upper, main_db, true),
            };
            // Across batches only the main report's ask after the section's load joins.
            let expected = (joins || (batches && section_first)).then_some(named);
            assert_eq!(
                ask(&mut answers, !section_first),
                expected,
                "{sections_first} {prefetched} {batches} {section_first}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
/// `LoaderAnswers` keeps one record per handle and answer (review 2 of line DBID item dlzpdb, S1),
/// as each NCBI loader keeps one sequence per handle (`m_Ids`): 2000 query batches of one query
/// (`BATCH_SIZE=1`) that ask the same ids with the same answers join nothing and leave one record
/// per handle, and one for `sp|P00002.1|` without the name, by which the scope matches too.
#[test]
fn loader_answers_keep_one_record_per_handle() {
    let (main2, upper) = (test_id(b"sp|P00002.1|MAIN2"), test_id(b"pdb|2XYZ|B"));
    let (main_db, section_own) = (
        loader_ask(false, false, 0, true),
        loader_ask(true, true, 1, false),
    );
    let lower = test_id(b"pdb|1abc|A");
    let mut answers = LoaderAnswers::default();
    for _ in 0..2000 {
        answers.next_batch(false, false, LastReport::InBatch, false);
        assert_eq!(
            answers.ask_joins(&main2, [&main2, &upper], section_own),
            None
        );
        assert_eq!(answers.ask_joins(&lower, [], main_db), None);
        assert_eq!(answers.ask_joins(&lower, [], main_db), None);
    }
    assert_eq!(answers.by_handle.len(), 4);
    assert!(answers.by_handle.values().all(|records| records.len() == 1));
}

/// A record's ask that a later batch makes again joins the asks of that batch that the record's
/// first ask does not (`AskRecord::record`): `-db`'s `pdb|2xyz|B` reported in batches 1 to 3 and,
/// in batch 3, the domain section's hit `pdb|2XYZ|B` (one scope: review 1 of line DBID item
/// dlzpdb, `xb.*`) or, where rounds follow, the other id `pdb|2XYZ|B` of the domain sequence
/// `sp|P00002.1|MAIN2` that the batch's domain section loads before the main report's ask.
#[test]
fn loader_answers_join_the_latest_batch_of_a_record() {
    let (main_db, section_own) = (
        loader_ask(false, false, 0, true),
        loader_ask(true, true, 1, false),
    );
    let (main2, upper) = (test_id(b"sp|P00002.1|MAIN2"), test_id(b"pdb|2XYZ|B"));
    for sections_first in [false, true] {
        let mut answers = LoaderAnswers::default();
        for _ in 0..3 {
            answers.next_batch(sections_first, false, LastReport::InBatch, false);
            assert_eq!(one_ask(&mut answers, b"pdb|2xyz|B", main_db), None);
        }
        let joined = match sections_first {
            false => answers.ask_joins(&upper, [], section_own),
            true => answers.ask_joins(&main2, [&main2, &upper], section_own),
        };
        assert_eq!(joined, Some((&upper, main_db, sections_first)));
        assert_eq!(answers.by_handle.values().map(Vec::len).sum::<usize>(), 1);
    }
}

/// `LoaderAnswers`' records give the answers of the registry of fix round 1 of line DBID item
/// dlzpdb, which kept each batch's ask of a handle (`EveryBatchAsk`), for asks of ids of a few
/// handles by both databases and both kinds of call over many query batches, in each scope rule:
/// whether an ask joins one and the id that does, with one of the asks that it joins (a later one
/// than the registry's first may be named: `AskRecord::first_join`).
#[test]
fn loader_answers_records_answer_as_every_batch_ask() {
    let ids: Vec<_> = [
        b"pdb|2xyz|B".as_slice(),
        b"pdb|2XYZ|B",
        b"pdb|1ABC|A",
        b"pdb|1abc|A",
        b"pdb|1ABC|a",
        b"sp|P00002.1|MAIN2",
        b"sp|p00002.1|",
    ]
    .into_iter()
    .map(test_id)
    .collect();
    let mut random = Random::xorshift(0x9e37_79b9_7f4a_7c15);
    let mut next = |n: u64| random.below(n);
    let (mut joined, mut asked) = (0, 0);
    let last_reports = [LastReport::InBatch, LastReport::NextBatch, LastReport::Both];
    let rules = [false, true]
        .into_iter()
        .flat_map(|keeps_scope| last_reports.map(|last_report| (keeps_scope, last_report)));
    for (keeps_scope, last_report) in rules {
        // Short runs, so that the asks of a later batch also find records whose first ask does
        // not join them.
        for _ in 0..400 {
            let mut answers = LoaderAnswers::default();
            let mut reference = EveryBatchAsk::default();
            for _ in 0..24 {
                if answers.batch == 0 || next(3) == 0 {
                    answers.next_batch(next(2) == 0, keeps_scope, last_report, false);
                }
                let id = &ids[next(ids.len() as u64) as usize];
                let pssm_read = next(3) == 0;
                let ask = LoaderAsk {
                    last_report: next(2) == 0,
                    batch_load: pssm_read || next(2) == 0,
                    pssm_read,
                    ..loader_ask(next(2) == 0, next(2) == 0, next(2) as u32, next(2) == 0)
                };
                // `-db`'s ask that no sequence answers, and the ids of the sequence that it loads
                // for a domain section.
                let ask = LoaderAsk {
                    served: ask.domain || next(4) != 0,
                    ..ask
                };
                let held: Vec<_> = match (ask.domain || ask.section) && next(2) == 0 {
                    true => vec![&ids[5], &ids[next(5) as usize]],
                    false => Vec::new(),
                };
                let expected = reference.ask_joins(&answers, id, &held, ask);
                match (answers.ask_joins(id, held.iter().copied(), ask), &expected) {
                    (None, None) => {}
                    (Some((named_id, earlier, either_held)), Some((joined_id, joining))) => {
                        assert_eq!(named_id, *joined_id);
                        let named = (earlier, either_held);
                        assert!(joining.contains(&named), "{named:?} {joining:?}");
                    }
                    (named, reference) => panic!("{named:?} {reference:?}"),
                }
                (joined, asked) = (joined + usize::from(expected.is_some()), asked + 1);
            }
        }
    }
    assert!(
        joined > asked / 10 && joined < asked * 9 / 10,
        "{joined} of {asked}"
    );
}

/// The registry of fix round 1 of line DBID item dlzpdb (each batch's ask of a handle kept and
/// scanned), the reference of `loader_answers_records_answer_as_every_batch_ask`: the first id
/// with an earlier ask of its handle that joins, with every such ask.
#[derive(Default)]
struct EveryBatchAsk(
    std::collections::HashMap<crate::report::db_subject::HandleKey, Vec<AskEntry>>,
);

impl EveryBatchAsk {
    fn ask_joins<'a>(
        &mut self,
        answers: &LoaderAnswers,
        id: &'a crate::seqid::ParsedSeqId,
        held: &[&'a crate::seqid::ParsedSeqId],
        ask: LoaderAsk,
    ) -> Option<(&'a crate::seqid::ParsedSeqId, Vec<(LoaderAsk, bool)>)> {
        use crate::report::db_subject::handle_key;
        let entry = |held| answers.entry(ask, held);
        // The scope matches an id with a name and the same accession and version without one.
        let mut keyed: Vec<(_, _, AskEntry)> = Vec::new();
        for (at, &id) in std::iter::once(&id).chain(held).enumerate() {
            let mut nameless = id.clone();
            if let Some(text) = nameless.textseq_mut() {
                text.name = text.name.take().filter(|_| text.accession.is_none());
            }
            for key in [handle_key(id), handle_key(&nameless)]
                .into_iter()
                .flatten()
            {
                if keyed.iter().all(|&(_, known, _)| known != key) {
                    keyed.push((id, key, entry(at > 0)));
                }
            }
        }
        for &(id, key, later) in &keyed {
            let entries = self.0.get(&key).map_or(&[][..], Vec::as_slice);
            let joining: Vec<_> = (entries.iter())
                .filter(|&&earlier| answers.joins(earlier, later))
                .map(|earlier| (earlier.ask, earlier.held || later.held))
                .collect();
            if !joining.is_empty() {
                return Some((id, joining));
            }
        }
        for (_, key, later) in keyed {
            let entries = self.0.entry(key).or_default();
            if !entries.contains(&later) {
                entries.push(later);
            }
        }
        None
    }
}

/// With outfmt 13 to 16 (`LastReport::NextBatch`), NCBI makes the batch's last report in the next
/// batch's scope, after its prefetches, or in the epilog's after the last batch
/// (`AskEntry::scopes`): batch 1's ask of `-db`'s `pdb|2xyz|B` joins batch 2's domain hit
/// `pdb|2XYZ|B` or `sp|P00002.1|MAIN2|pdb|2XYZ|B` where it is the last report's (probes `xb.ab.f13`
/// and `xh.ab.f15` of fix round 2 of line DBID item dlzpdb, `BATCH_SIZE=1`), not where an earlier
/// query of the batch asks it (a 3-query batch: `b1.a3z`, `y.a3z`), nor batch 3's.
#[test]
fn loader_answers_join_the_next_scope_of_the_last_report() {
    let section_own = loader_ask(true, true, 1, false);
    let (main2, upper) = (test_id(b"sp|P00002.1|MAIN2"), test_id(b"pdb|2XYZ|B"));
    let of = |defers: bool| match defers {
        true => LastReport::NextBatch,
        false => LastReport::InBatch,
    };
    for (defers, last_report, gap) in [
        (false, true, 1),
        (true, false, 1),
        (true, true, 1),
        (true, true, 2),
    ] {
        let main_db = LoaderAsk {
            last_report,
            ..loader_ask(false, false, 0, true)
        };
        let joins = defers && last_report && gap == 1;
        let batch_one = || {
            let mut answers = LoaderAnswers::default();
            answers.next_batch(false, false, of(defers), false);
            // An earlier query of the batch.
            let earlier = loader_ask(false, false, 2, true);
            assert_eq!(one_ask(&mut answers, b"pdb|1abc|A", earlier), None);
            assert_eq!(one_ask(&mut answers, b"pdb|2xyz|B", main_db), None);
            for _ in 0..gap {
                answers.next_batch(false, false, of(defers), false);
            }
            answers
        };
        assert_eq!(
            one_ask(&mut batch_one(), b"pdb|2XYZ|B", section_own),
            joins.then_some(main_db)
        );
        assert_eq!(
            batch_one().ask_joins(&main2, [&main2, &upper], section_own),
            joins.then_some((&upper, main_db, true))
        );
        // The batch's earlier queries' asks: batch 2's ask of their handle does not join them.
        assert_eq!(one_ask(&mut batch_one(), b"pdb|1ABC|A", section_own), None);
    }
    // One batch (`px.dm7.f15`): the domain section that the prefetch loads after `-db`'s
    // `pdb|2xyz|B` holds its id where NCBI makes the report in the epilog's scope.
    for (defers, last_report) in [(false, true), (true, false), (true, true)] {
        let mut answers = LoaderAnswers::default();
        answers.next_batch(false, false, of(defers), false);
        let ask = |ask: LoaderAsk| LoaderAsk { last_report, ..ask };
        let main_db = ask(loader_ask(false, false, 0, true));
        assert_eq!(one_ask(&mut answers, b"pdb|2xyz|B", main_db), None);
        assert_eq!(
            answers.ask_joins(&main2, [&main2, &upper], ask(section_own)),
            (defers && last_report).then_some((&upper, main_db, true))
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:858-880
/// An id without a version read one by one shows the highest version that NCBI's scope has loaded
/// of its accession (`LoaderAnswers::version_joins`): the domain hit `gb|AB600003.3|` joins `-db`'s
/// `gb|AB600003|`, which the domain database's lookup answers by `gb|AB600003.1|`, in either order
/// of the asks. Not where the batch's prefetch asks for it (a blob for each id), but where NCBI
/// makes that report in the epilog's scope; nor the sequence that answers it, another accession,
/// two ids with versions, or a version that `-db` gave (rows `db.fqb.o3.dl.copy.dc.*`).
#[test]
fn an_id_without_a_version_joins_the_other_versions_of_its_accession() {
    let (bare, first, third) = (
        test_id(b"gb|AB600003|"),
        test_id(b"gb|AB600003.1|"),
        test_id(b"gb|AB600003.3|"),
    );
    let other = test_id(b"gb|AB600004.3|");
    let section = loader_ask(true, true, 1, false);
    for (prefetched, last, joins) in [
        (false, LastReport::InBatch, true),
        (true, LastReport::InBatch, false),
        (true, LastReport::NextBatch, true),
    ] {
        let main = LoaderAsk {
            last_report: last == LastReport::NextBatch,
            ..loader_ask(false, true, 0, prefetched)
        };
        let section = LoaderAsk {
            last_report: main.last_report,
            ..section
        };
        let answers = || {
            let mut answers = LoaderAnswers::default();
            answers.next_batch(false, false, last, false);
            answers
        };
        let case = format!("{prefetched} {last:?}");
        let mut one = answers();
        let main_db = loader_ask(false, false, 1, prefetched);
        assert_eq!(one.version_joins(&other, [&other], section), None);
        let mut db_first = answers();
        assert_eq!(db_first.version_joins(&third, [], main_db), None);
        assert_eq!(db_first.version_joins(&bare, [&first], main), None);
        assert_eq!(one.version_joins(&third, [&third], section), None);
        assert_eq!(one.version_joins(&first, [&first], main), None, "{case}");
        assert_eq!(
            one.version_joins(&bare, [&first], main),
            joins.then_some(section),
            "{case}"
        );
        let mut one = answers();
        assert_eq!(one.version_joins(&bare, [&first], main), None, "{case}");
        assert_eq!(one.version_joins(&bare, [&first], main), None, "{case}");
        assert_eq!(
            one.version_joins(&third, [&third], section),
            joins.then_some(main),
            "{case}"
        );
        // An asked id with a version that no sequence answers loads none.
        let mut one = answers();
        let missing = LoaderAsk {
            served: false,
            ..section
        };
        assert_eq!(one.version_joins(&third, [], missing), None, "{case}");
        assert_eq!(one.version_joins(&bare, [&first], main), None, "{case}");
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:651-683
/// The scope finds only the versions that it holds (`AskEntry::shows_version_of`): not those of an
/// earlier batch, which its reset drops, but with `-outfmt 5`; also those of the report that NCBI
/// makes after the reset, in the next batch's scope, whatever the batch before that one asked. Two
/// domain sections are made in the order of their asks, and another line of the answering sequence
/// is another Bioseq (review 21 of #2087).
#[test]
fn a_version_joins_in_one_scope_in_the_order_of_the_sections() {
    let (bare, first, third) = (
        test_id(b"gb|AB600003|"),
        test_id(b"gb|AB600003.1|"),
        test_id(b"gb|AB600003.3|"),
    );
    let main = loader_ask(false, true, 0, false);
    let section = loader_ask(true, true, 1, false);
    let batches = |keeps_scope: bool, last: LastReport, count: usize| {
        let mut answers = LoaderAnswers::default();
        answers.next_batch(false, keeps_scope, last, false);
        assert_eq!(answers.version_joins(&third, [&third], section), None);
        for _ in 0..count {
            answers.next_batch(false, keeps_scope, last, false);
        }
        answers.version_joins(&bare, [&first], main)
    };
    assert_eq!(batches(false, LastReport::InBatch, 0), Some(section));
    assert_eq!(batches(false, LastReport::InBatch, 1), None);
    assert_eq!(batches(true, LastReport::InBatch, 3), Some(section));

    // The last report of batch 1 is made in batch 2's scope, also where batch 1 asked before.
    let last = |ask| LoaderAsk {
        last_report: true,
        ..ask
    };
    for (gap, joined) in [(1, Some(last(section))), (2, None)] {
        let mut answers = LoaderAnswers::default();
        answers.next_batch(false, false, LastReport::NextBatch, false);
        assert_eq!(answers.version_joins(&third, [&third], last(section)), None);
        for _ in 0..gap {
            answers.next_batch(false, false, LastReport::NextBatch, false);
        }
        assert_eq!(answers.version_joins(&bare, [&first], main), joined);
    }

    // A batch that the held report goes on through: the report is made after it, with its last.
    for (joined, gap, found) in [(true, 1, true), (true, 2, true), (false, 1, false)] {
        let mut answers = LoaderAnswers::default();
        answers.next_batch(true, false, LastReport::NextBatch, false);
        assert_eq!(answers.version_joins(&third, [&third], last(main)), None);
        for _ in 0..gap {
            answers.next_batch(true, false, LastReport::NextBatch, joined);
        }
        let asked = answers.version_joins(&bare, [&first], last(section));
        assert_eq!(asked, found.then_some(last(main)));
    }

    // With rounds the sections come before the main reports' loads, but with outfmt 13 to 16: the
    // batch's last section is written after round 1's prefetch, and the last report of the batch
    // before when the batch's first section comes.
    let loaded = loader_ask(false, true, 0, true);
    for (report, joined) in [(LastReport::InBatch, false), (LastReport::NextBatch, true)] {
        let mut answers = LoaderAnswers::default();
        answers.next_batch(true, false, report, false);
        assert_eq!(answers.version_joins(&bare, [&first], section), None);
        assert_eq!(
            answers.version_joins(&third, [&third], loaded),
            joined.then_some(section)
        );
    }
    let mut answers = LoaderAnswers::default();
    answers.next_batch(true, false, LastReport::NextBatch, false);
    assert_eq!(answers.version_joins(&third, [&third], last(loaded)), None);
    answers.next_batch(true, false, LastReport::NextBatch, false);
    let asked = answers.version_joins(&bare, [&first], section);
    assert_eq!(asked, Some(last(loaded)));

    // Two domain sections: the one that asks without a version is the later.
    let other = loader_ask(true, true, 0, false);
    let sections = |asks: [(&crate::seqid::ParsedSeqId, LoaderAsk); 2]| {
        let mut answers = LoaderAnswers::default();
        answers.next_batch(true, false, LastReport::InBatch, false);
        let [(id, ask), (later, later_ask)] = asks;
        assert_eq!(answers.version_joins(id, [], ask), None);
        answers.version_joins(later, [], later_ask)
    };
    assert_eq!(sections([(&third, section), (&bare, other)]), Some(section));
    assert_eq!(sections([(&bare, other), (&third, section)]), None);

    // Another line of the sequence that answers, and the same one.
    let line = |line| LoaderAsk { line, ..section };
    assert_eq!(
        sections([(&third, line(1)), (&bare, section)]),
        Some(line(1))
    );
    assert_eq!(sections([(&third, section), (&bare, section)]), None);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2361-2375
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-369
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:404-418
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:732-748
/// With outfmt 13 to 16, NCBI's `x_PrintXML2Report` only stores the batch's last report, so its
/// batch's scope asks for the report's ids only through a load of the batch (`LoaderAsk::batch_load`,
/// `LoaderAnswers::entry`; review 3 of line DBID item dlzpdb, B2): batch 1's `-db` hit
/// `pdb|2xyz|B` and batch 2's domain hit `pdb|2XYZ|B` (or the other id of the domain sequence
/// `sp|P00002.1|MAIN2|pdb|2XYZ|B`), each the last report's, join where batch 2's prefetch loads the
/// domain hit before batch 1's report is made there (`xb.ab.f15`), not with
/// `PRE_FETCH_SEQS_LIMIT=0` (`xb.ab.f15.pf0`) nor where rounds follow, whose domain sections no
/// prefetch loads (`it.xb.ab.f15`: the sections' `BatchPrefetch` runs none, `DomainPrefetch::None`,
/// while the main reports' runs); where another format of the call makes the report in its batch
/// (`LastReport::Both`), they join. A main report's domain answer of batch 2 joins too where a
/// PSSM reads it there.
#[test]
fn loader_answers_ask_the_last_report_in_its_batch_where_a_load_makes_it() {
    let (main2, upper) = (test_id(b"sp|P00002.1|MAIN2"), test_id(b"pdb|2XYZ|B"));
    // (rounds follow, the main reports' and the sections' loads of the batch run, the call's
    // formats, the two asks join)
    for (sections_first, (loads, section_loads), last_report, joins) in [
        (false, (true, true), LastReport::NextBatch, true),
        (false, (false, false), LastReport::NextBatch, false),
        (true, (true, false), LastReport::NextBatch, false),
        (true, (false, false), LastReport::NextBatch, false),
        (false, (false, false), LastReport::Both, true),
        (true, (true, false), LastReport::Both, true),
    ] {
        let last = |ask: LoaderAsk, batch_load| LoaderAsk {
            last_report: true,
            batch_load,
            ..ask
        };
        let main_db = last(loader_ask(false, false, 0, loads), loads);
        let section_own = last(loader_ask(true, true, 1, false), section_loads);
        let batch_one = || {
            let mut answers = LoaderAnswers::default();
            answers.next_batch(sections_first, false, last_report, false);
            assert_eq!(one_ask(&mut answers, b"pdb|2xyz|B", main_db), None);
            answers.next_batch(sections_first, false, last_report, false);
            answers
        };
        let case = format!("{sections_first} {loads} {section_loads} {last_report:?}");
        assert_eq!(
            one_ask(&mut batch_one(), b"pdb|2XYZ|B", section_own),
            joins.then_some(main_db),
            "{case}"
        );
        assert_eq!(
            batch_one().ask_joins(&main2, [&main2, &upper], section_own),
            joins.then_some((&upper, main_db, true)),
            "{case}"
        );
    }
    // Rounds, no prefetch of batch 2's subjects: its main report's subject `pdb|2XYZ|B`, which
    // the domain database answers, is asked in batch 2's scope where a PSSM reads it.
    for pssm_read in [false, true] {
        let main_db = LoaderAsk {
            last_report: true,
            ..loader_ask(false, false, 0, true)
        };
        let main_domain = LoaderAsk {
            batch_load: pssm_read,
            pssm_read,
            last_report: true,
            ..loader_ask(false, true, 1, false)
        };
        let mut answers = LoaderAnswers::default();
        answers.next_batch(true, false, LastReport::NextBatch, false);
        assert_eq!(one_ask(&mut answers, b"pdb|2xyz|B", main_db), None);
        answers.next_batch(true, false, LastReport::NextBatch, false);
        assert_eq!(
            one_ask(&mut answers, b"pdb|2XYZ|B", main_domain),
            pssm_read.then_some(main_db)
        );
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-369
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2361-2375
/// In one batch of one round NCBI's main reports' prefetch loads their subjects before the domain
/// prefetch loads the domain hits, and with outfmt 13 to 16 the batch's last report is made in the
/// next batch's scope (here the epilog's), so a load of the batch for that report answers only the
/// batch's asks that come after it (`AskEntry::shows_load_of`; review 4 of line DBID item dlzpdb,
/// S2, `1b.ab.f15`: `lcl|qa`'s `-db` hit `pdb|2xyz|B`, which the main prefetch loads, and the last
/// report's domain hit `pdb|2XYZ|B`, `lcl|zzq`'s, each show their own sequence). It joins an ask
/// made after it: `lcl|qa`'s `-db` hit where no prefetch loads it, `lcl|qa`'s domain hit where the
/// main prefetch loads the last report's `-db` hit; and the two join where the batch's scope makes
/// the last report too (outfmt 6, `1b.ab.f6`; a library call of outfmt 6 and 15).
#[test]
fn loader_answers_join_a_load_for_the_next_scope_only_to_later_asks_of_its_batch() {
    let last = |ask: LoaderAsk| LoaderAsk {
        last_report: true,
        batch_load: true,
        ..ask
    };
    let (main_db, section_own) = (
        loader_ask(false, false, 0, true),
        loader_ask(true, true, 1, false),
    );
    let main_read = loader_ask(false, false, 0, false);
    // (the first query's ask, the last report's, the call's formats, the two join)
    for (first, last_ask, last_report, joins) in [
        (main_db, last(section_own), LastReport::NextBatch, false),
        (main_read, last(section_own), LastReport::NextBatch, true),
        (section_own, last(main_db), LastReport::NextBatch, true),
        (main_db, last(section_own), LastReport::InBatch, true),
        (main_db, last(section_own), LastReport::Both, true),
    ] {
        let id = |ask: LoaderAsk| match ask.domain {
            true => b"pdb|2XYZ|B".as_slice(),
            false => b"pdb|2xyz|B",
        };
        // Either recording order.
        for [earlier, later] in [[first, last_ask], [last_ask, first]] {
            let mut answers = LoaderAnswers::default();
            answers.next_batch(false, false, last_report, false);
            assert_eq!(one_ask(&mut answers, id(earlier), earlier), None);
            assert_eq!(
                one_ask(&mut answers, id(later), later),
                joins.then_some(earlier),
                "{earlier:?} {later:?} {last_report:?}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:404-418
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:518-539
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:569-577
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2361-2375
/// Where rounds follow in a batch of several queries (`-num_iterations 0`), NCBI formats every
/// query's domain section first, and from round 2 on the first query's rounds make the batch's
/// last report, which outfmt 13 to 16 write in the next batch's scope; the PSSM of the next round
/// reads each round's subjects in the batch's scope after the round's prefetch, and so does the
/// PSSM that `-save_pssm_after_last_round` saves after the last round (`LoaderAsk::pssm_read`,
/// `InBatch::Shown`; review 5 of line DBID item dlzpdb, S1): a later query's domain hit
/// `pdb|2xyz|B` that `-db` answers, loaded first, and the first query's round 2 subject
/// `pdb|2XYZ|B` that the domain database answers join where a PSSM reads that subject, not where
/// nothing of the batch reads it (the last round without `-save_pssm_after_last_round`, fix
/// round 4's rule), and with outfmt 6, whose scope makes every report in the batch.
#[test]
fn loader_answers_join_the_last_report_where_a_pssm_reads_it_in_its_batch() {
    let section_db = loader_ask(true, false, 0, false);
    // (a PSSM of the batch reads the round's subject, the call's formats, the two join)
    for (pssm_read, last_report, joins) in [
        (true, LastReport::NextBatch, true),
        (false, LastReport::NextBatch, false),
        (true, LastReport::InBatch, true),
        (false, LastReport::InBatch, true),
        (true, LastReport::Both, true),
    ] {
        let round_two = LoaderAsk {
            last_report: true,
            pssm_read,
            ..loader_ask(false, true, 1, true)
        };
        let id = |ask: LoaderAsk| match ask.domain {
            true => b"pdb|2XYZ|B".as_slice(),
            false => b"pdb|2xyz|B",
        };
        // Either recording order.
        for [earlier, later] in [[section_db, round_two], [round_two, section_db]] {
            let mut answers = LoaderAnswers::default();
            answers.next_batch(true, false, last_report, false);
            assert_eq!(one_ask(&mut answers, id(earlier), earlier), None);
            assert_eq!(
                one_ask(&mut answers, id(later), later),
                joins.then_some(earlier),
                "{earlier:?} {later:?} {last_report:?}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
/// The ids of the sequence that `-db`'s loader loads for a domain section's `Hit` (`section_shown`):
/// `-db`'s `Hit` of such an id shows that sequence where NCBI asks it after the load, or in an order
/// not known (NCBI BLAST+ 2.17.0, a domain `Hit` `pdb|1AB1|A` that `-db` alone serves, by
/// `pdb|1AB1|A ^A gb|AB700001.1|` of 212 letters, and the `-db` `Hit` `gb|AB700001.1|` of 207: its
/// row has 212), also where the domain `Hit` itself shows none (`LoaderAsk::served`); not where the
/// main reports' prefetch of one round asks it first, nor where the domain database answers it. A
/// `-db` `Hit` that no sequence answers shows the loaded one alike, its own sequence too, and shows
/// none in the place of another `Hit`'s.
#[test]
fn loader_answers_join_the_ids_of_a_main_sequence_loaded_for_a_section() {
    let (domain_hit, second) = (test_id(b"pdb|1AB1|A"), test_id(b"gb|AB700001.1|"));
    let unserved = |ask: LoaderAsk| LoaderAsk {
        served: false,
        ..ask
    };
    let loaded = loader_ask(true, false, 6, false);
    // (the section's ask, the ask of the held id, whether it is of a later batch, the two join)
    for (load, later, next_batch, joins) in [
        (loaded, loader_ask(false, false, 1, false), false, true),
        (loaded, loader_ask(false, false, 1, true), false, false),
        (loaded, loader_ask(false, false, 1, true), true, true),
        (loaded, loader_ask(false, true, 1, false), true, false),
        (loaded, loader_ask(false, false, 6, false), true, false),
        (
            loaded,
            unserved(loader_ask(false, false, 6, false)),
            true,
            true,
        ),
        (
            unserved(loaded),
            loader_ask(false, false, 1, false),
            true,
            true,
        ),
    ] {
        let mut answers = LoaderAnswers::default();
        answers.next_batch(false, false, LastReport::InBatch, false);
        assert_eq!(
            answers.ask_joins(&domain_hit, [&domain_hit, &second], load),
            None
        );
        if next_batch {
            answers.next_batch(false, false, LastReport::InBatch, false);
        }
        let held = LoaderAsk {
            served: true,
            ..load
        };
        assert_eq!(
            answers.ask_joins(&second, [], later),
            joins.then_some((&second, held, true)),
            "{load:?} {later:?} {next_batch}"
        );
    }
    // Two asks of one id: the one that no sequence answers shows the other's, not the reverse.
    let main = loader_ask(false, false, 1, false);
    for (first, later, joins) in [
        (unserved(loaded), main, false),
        (loaded, unserved(main), true),
        (unserved(loaded), unserved(main), false),
    ] {
        let mut answers = LoaderAnswers::default();
        answers.next_batch(false, false, LastReport::InBatch, false);
        assert_eq!(one_ask(&mut answers, b"pdb|1AB1|A", first), None);
        answers.next_batch(false, false, LastReport::InBatch, false);
        assert_eq!(
            one_ask(&mut answers, b"pdb|1AB1|A", later),
            joins.then_some(first),
            "{first:?} {later:?}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1064-1112
/// Asks by ids that NCBI's scope matches (`CSeq_id::Match`) without one handle, the accession and
/// version with a name and without (NCBI BLAST+ 2.17.0, a `-db` `Hit` `gb|AB600003.1|` after the
/// load of a domain sequence of `gb|AB600003.1|ABN`: it shows that sequence); not those of two
/// versions.
#[test]
fn loader_answers_join_an_id_with_a_name_and_the_same_id_without() {
    let (domain_hit, named) = (test_id(b"pdb|1AC1|A"), test_id(b"gb|AB600003.1|ABN"));
    for (later, joins) in [
        (&b"gb|AB600003.1|"[..], true),
        (b"gb|AB600003.1|ABN", true),
        (b"gb|AB600003.2|", false),
    ] {
        let mut answers = LoaderAnswers::default();
        answers.next_batch(false, false, LastReport::InBatch, false);
        let load = loader_ask(true, true, 1, false);
        assert_eq!(
            answers.ask_joins(&domain_hit, [&domain_hit, &named], load),
            None
        );
        let later_id = test_id(later);
        let joined = answers.ask_joins(&later_id, [], loader_ask(false, false, 1, false));
        assert_eq!(
            joined.map(|(_, earlier, _)| earlier),
            joins.then_some(load),
            "{}",
            String::from_utf8_lossy(later)
        );
    }
}

/// The databases of `tests/db_search/pdbchain` that `name` lists, as DELTABLAST opens them.
fn open_pdbchain(name: &str) -> BlastpDatabase {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/pdbchain");
    let paths: Vec<String> = (name.split(' '))
        .map(|name| dir.join(name).to_str().unwrap().to_owned())
        .collect();
    BlastpDatabase::open(
        paths.join(" "),
        &ApplicationSettings::default(),
        "DELTABLAST",
    )
    .unwrap_or_else(|error| panic!("{name}: {error:#}"))
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
/// The ids that a load registers (`held_ids`): the Bioseq's line's, and those of every line where
/// a later load shows them.
#[test]
fn a_loaded_sequence_holds_the_ids_of_every_line_where_a_later_load_reads_them() {
    let set = open_pdbchain("pdbtitles").seqdb().defline_set(0).unwrap();
    let line = &set.deflines[0].ids;
    let second = test_id(b"gb|AB700001.1|");
    for every_line in [false, true] {
        let mut held = held_ids(&set, line, every_line);
        assert_eq!(held.any(|id| *id == second), every_line);
        assert!(held_ids(&set, line, every_line).any(|id| *id == line[0]));
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498
/// The title of a main report's `Hit` that is shown by another id than its Seq-align id
/// (`ListedTitles::describe_shown`; rows `db.fqb.o3l.dl.ttl.*`): `pdb|1AB1|A`, served by the domain
/// record `pdb|1AB1|A dom ok ^A pdb|1AC1|A dom second`, gets the title of the shown `1AC1_A`; `gi|78`
/// of `gi|78|gb|AB600003.1| mine`, served by `-db`, keeps its own where no domain sequence holds
/// `gb|AB600003.1|`, and is refused where one does, but not where no format has a description line.
/// `gi|78` of `gi|78|gb|AB700001.1| mine` is refused where a load for another `Hit` can show it as
/// the other `-db` sequence of `gi|78`, whose line's `gb|AB600003.1|` the domain database holds.
#[test]
fn a_hit_shown_by_another_id_gets_that_ids_title_or_is_refused() {
    // The titles of the subjects that the domain database serves, after `describe_shown`.
    let described = |main: &str, oid: u32, domain: &str, describes: bool| -> Result<Vec<String>> {
        let (main, domain) = (open_pdbchain(main), open_pdbchain(domain));
        let mut hit_list = BlastpHitList::new(10);
        hit_list.update(BlastpHspList {
            oid,
            query_index: 0,
            hsps: vec![test_hsp(oid, 60)],
            best_evalue: 1e-5,
        });
        let mut hit_lists = vec![Some(hit_list)];
        let listed = ListedSubjects::read(&main, &mut hit_lists, &mut []).unwrap();
        let titles = listed.read_titles(&main, &hit_lists, &[0]).unwrap();
        let answers = std::sync::Mutex::new(LoaderAnswers::default());
        answers.lock().unwrap().note_describes(describes, describes);
        let prefetch = shared::BatchPrefetch::at(
            Some(0),
            shared::PrefetchFormat::of(0, false),
            1,
            0,
            &[],
            (|_| 0, |_| false),
        );
        let (mut shown, _) = titles.domain_shown(
            &hit_lists,
            (&[], &[]),
            (&domain, &main),
            &mut Vec::new(),
            (&answers, &prefetch),
            false,
        )?;
        titles.describe_shown((&mut shown, false), &hit_lists, (&domain, &main), &answers)?;
        Ok(shown
            .iter()
            .map(|(_, bioseq)| {
                let (start, title) = bioseq.record.description(true);
                String::from_utf8_lossy(&[start, title.text].concat()).into_owned()
            })
            .collect())
    };
    let words = |line: String| line.split_whitespace().collect::<Vec<_>>().join(" ");
    let lines = described("pdbdual", 1, "pdbdualdomt", true).unwrap();
    assert_eq!(
        lines.into_iter().map(words).collect::<Vec<_>>(),
        ["1AC1_A dom second"]
    );
    // `gb|AB600003|`, which the domain database's `gb|AB600003.1|` serves: that `-db`'s first
    // sequence holds the shown id too changes nothing (rows `db.fqb.o3.dl.copy.{ac,ca}.*`).
    let lines = described("pdbcopya pdbcopyc", 2, "pdbdualdomn", true).unwrap();
    assert_eq!(
        lines.into_iter().map(words).collect::<Vec<_>>(),
        ["AB600003.1 dom after"]
    );
    let none = Vec::<String>::new();
    assert_eq!(
        described("pdbtitleg", 0, "pdbdualdomok", true).unwrap(),
        none
    );
    assert_eq!(
        described("pdbtitleg", 0, "pdbdualdomn", false).unwrap(),
        none
    );
    let beside = "pdbtitlem pdbtitlen";
    for (domain, describes) in [("pdbdualdomok", true), ("pdbdualdomn", false)] {
        assert_eq!(described(beside, 0, domain, describes).unwrap(), none);
    }
    for (main, shown) in [
        ("pdbtitleg", "is shown"),
        (beside, "can be shown as sequence 1 of -db,"),
    ] {
        let refusal = (described(main, 0, "pdbdualdomn", true).unwrap_err()).to_string();
        let words = format!(
            "{shown} in the description lines by the id gb|AB600003.1|, which sequence 2 of the \
             domain database (-rpsdb) also holds (deltablast -show_domain_hits"
        );
        assert!(refusal.contains(&words), "{refusal}");
    }
}

fn test_id(text: &[u8]) -> crate::seqid::ParsedSeqId {
    crate::seqid::parse::parse_ids(text, 0, &mut |_| {}).expect("an id")[0]
        .clone()
        .expect("a parsed id")
}

/// An ask that is not the batch's last report's, whose batch's load makes it where its prefetch
/// does (`prefetched`), and that no PSSM reads.
fn loader_ask(section: bool, domain: bool, ordinal: u32, prefetched: bool) -> LoaderAsk {
    LoaderAsk {
        section,
        domain,
        ordinal,
        line: 0,
        served: true,
        prefetched,
        batch_load: prefetched,
        pssm_read: false,
        last_report: false,
    }
}

/// The earlier ask that the ask `later` of the one id `text` joins.
fn one_ask(answers: &mut LoaderAnswers, text: &[u8], later: LoaderAsk) -> Option<LoaderAsk> {
    answers
        .ask_joins(&test_id(text), [], later)
        .map(|(_, earlier, _)| earlier)
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:380-424
/// deltablast's `-show_domain_hits` loaders (`ListedTitles::loader_shown`) take `x_GetOid`'s
/// answer from its one front end (`shared::loader_oid`; review 36b of line RG item X7-2c, F4 and
/// N1), asked here for a Seq-id without a parsed subject: the lookup's own read of a header with a
/// UTF8String (the version check of `ref|XP_800001.3|` in a copy of `tests/blastdbcmd/db/d4`
/// whose OID 1 has a UTF8String title) refuses while the run has not posted NCBI's warning, where
/// the loader took no note of it before (N1), and serves nothing once it has; the header of the
/// sequence that the lookup gives (`dlz/u8dom`'s `lcl|Query_1`) refuses as before, and once the
/// warning is posted, the sequence it keeps with parsed Seq-ids refuses for the subject without
/// them; a first OID that the loader does not keep, though a later one holds the id
/// (`lcl|QUERY_1` of the list `dlz/pq dlz/pz`, review 36's m1), and an id that the lookup does not
/// find serve nothing.
#[cfg(unix)]
#[test]
fn the_domain_loaders_take_the_answers_of_the_one_x_get_oid_front_end() {
    let main = open("prot_mv");
    let mut first = BlastpHitList::new(10);
    first.update(BlastpHspList {
        oid: 0,
        query_index: 0,
        hsps: vec![test_hsp(0, 60)],
        best_evalue: 1e-5,
    });
    let mut hit_lists = vec![Some(first)];
    let listed = ListedSubjects::read(&main, &mut hit_lists, &mut []).unwrap();
    let titles = listed.read_titles(&main, &hit_lists, &[0]).unwrap();
    let refuse = |rank: usize, reason: &str| anyhow::anyhow!("rank {rank} {reason}");
    let loader_db = |path: String| {
        BlastpDatabase::open(&path, &ApplicationSettings::default(), "DELTABLAST")
            .unwrap_or_else(|error| panic!("{path}: {error:#}"))
    };
    let shown = |loader: &BlastpDatabase, text: &str, utf8_posted: bool| -> Result<bool> {
        let lookup = loader.seqdb().seqid_lookup().unwrap();
        let id = crate::seqid::parse::parse_ids(text.as_bytes(), 0, &mut |_| {}).unwrap()[0]
            .clone()
            .unwrap();
        let mut faults = Vec::new();
        let shown = titles.loader_shown(
            (
                loader,
                &lookup,
                utf8_posted,
                ("the domain database", "domain sequence"),
            ),
            (0, None, &id),
            &refuse,
            &mut faults,
            None,
        )?;
        assert!(faults.is_empty(), "{text}");
        assert!(lookup.take_utf8().is_none(), "{text}");
        Ok(shown.is_some())
    };
    let refusal = |answer: Result<bool>| answer.unwrap_err().to_string();
    let dir = crate::utils::test_dir::d4_with_utf8_title("loader-shown-utf8");
    let d4 = loader_db(dir.join("d4").to_str().unwrap().to_owned());
    assert_eq!(
        refusal(shown(&d4, "ref|XP_800001.3|", false)),
        "rank 0 has a Seq-align id whose lookup in the domain database reads a header that holds \
         a UTF8String, whose warning NCBI BLAST+ posts at its read"
    );
    assert!(!shown(&d4, "ref|XP_800001.3|", true).unwrap());
    let dlz_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/dlz");
    let dlz = |name: &str| dlz_dir.join(name).to_str().unwrap().to_owned();
    let u8dom = loader_db(dlz("u8dom"));
    assert_eq!(
        refusal(shown(&u8dom, "lcl|Query_1", false)),
        "rank 0 has a Seq-align id that the domain database gives for a sequence whose header \
         holds a UTF8String, whose warning NCBI BLAST+ posts at its read"
    );
    // #1944's rule (line RG-KB item 12i-b): only a subject without parsed Seq-ids refuses here.
    assert!(refusal(shown(&u8dom, "lcl|Query_1", true)).contains(
        "has no parsed Seq-ids and a Seq-align id (gnl|BL_ORD_ID|n) that a sequence of the \
         domain database with parsed Seq-ids holds"
    ));
    let pq_pz = loader_db(format!("{} {}", dlz("pq"), dlz("pz")));
    for text in ["lcl|QUERY_1", "lcl|Query_9"] {
        assert!(!shown(&pq_pz, text, false).unwrap(), "{text}");
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2160-2173
/// deltablast's `-show_domain_hits` asks the domain database's loader for a `-db` subject's
/// Seq-align id first (`ListedTitles::domain_shown`): where that loader keeps a sequence whose
/// Bioseq's build throws (`LoaderShown::Throws`; `pdbdualdom`'s dual record, OID 1, for
/// `pdb|1AB1|A`), the walk ends there, and where the subject's own load by `-db`'s loader throws
/// alike (`pdbdual`'s dual record, `ParsedSubject::bioseq_load_throws`), every format's catch is
/// that of the own load: the subject stays `-db`'s, nothing shown and nothing loaded (NCBI BLAST+
/// 2.17.0 writes the dual record's `Hit` as the catch, `PRE_FETCH_SEQS_LIMIT=0 deltablast -db
/// pdbdual -rpsdb pdbdualdom -show_domain_hits -query q_norm0.faa -outfmt 15`, rc 0). Where its own
/// load gives its Bioseq (`pdbdualnorm`'s normal record of `pdb|1AB1|A`), LOSAT still refuses.
#[test]
fn a_domain_load_that_throws_is_the_catch_of_a_subject_whose_own_load_throws_alike() {
    let pdbchain =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/pdbchain");
    let open_db = |name: &str| {
        let path = pdbchain.join(name).to_str().unwrap().to_owned();
        BlastpDatabase::open(&path, &ApplicationSettings::default(), "DELTABLAST")
            .unwrap_or_else(|error| panic!("{path}: {error:#}"))
    };
    let domain = open_db("pdbdualdom");
    // The query's hit list of the main database's OID 1 (the dual record of `pdbdual`, the
    // normal record of `pdbdualnorm`), and that subject's own load and the domain walk's answer.
    let shown = |main: &BlastpDatabase| -> (bool, Result<(usize, usize, Vec<u32>)>) {
        let mut hit_list = BlastpHitList::new(10);
        hit_list.update(BlastpHspList {
            oid: 1,
            query_index: 0,
            hsps: vec![test_hsp(1, 60)],
            best_evalue: 1e-5,
        });
        let mut hit_lists = vec![Some(hit_list)];
        let listed = ListedSubjects::read(main, &mut hit_lists, &mut []).unwrap();
        let titles = listed.read_titles(main, &hit_lists, &[0]).unwrap();
        let subject = titles
            .parsed
            .first()
            .and_then(Option::as_ref)
            .expect("parsed");
        assert_eq!(subject.alignment_fasta(), b"pdb|1AB1|A");
        let throws = subject.bioseq_load_throws();
        let mut loads = Vec::new();
        // `PRE_FETCH_SEQS_LIMIT=0`, as the probe: no batch prefetch; a run without earlier asks.
        let answers = std::sync::Mutex::new(LoaderAnswers::default());
        let prefetch = shared::BatchPrefetch::at(
            Some(0),
            shared::PrefetchFormat::of(15, false),
            1,
            0,
            &[],
            (|_| 0, |_| false),
        );
        let answer = titles
            .domain_shown(
                &hit_lists,
                (&[], &[]),
                (&domain, main),
                &mut loads,
                (&answers, &prefetch),
                false,
            )
            .map(|(shown, ordinals)| (shown.len(), ordinals.len(), loads));
        (throws, answer)
    };
    let (throws, answer) = shown(&open_db("pdbdual"));
    assert!(throws);
    assert_eq!(answer.unwrap(), (0, 0, Vec::new()));
    let (throws, answer) = shown(&open_db("pdbdualnorm"));
    assert!(!throws);
    let words = answer.unwrap_err().to_string();
    assert!(
        words.contains(
            "has a Seq-align id that the domain database gives for a sequence none of whose \
             definition lines holds it or its local form, whose load throws in NCBI BLAST+ (oid \
             headers do not contain target gi/seq_id) (deltablast -show_domain_hits"
        ),
        "{words}"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:359-415
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:373-407
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:836-877
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297
/// deltablast's `-show_domain_hits` domain section (`ListedTitles::section_shown`) whose subject
/// the domain database's loader serves no Bioseq for (`pdbdualdomn`'s dual record `dom notkept`,
/// OID 1, Seq-align id `pdb|1AB1|A`) and no query of the report's scope finds, so that the scope
/// asks `-db`'s loader, whose load of `pdbdual`'s dual record throws (`LoaderShown::Throws`):
/// where NCBI's run of each format of the call alone goes on after it
/// (`LoaderAnswers::catch_sections`, each format's own answer: XML2 and JSON, outfmt 5, a table
/// whose rows read the subject block or the length alone, a format that reads nothing of the
/// subject), the subject stays the domain database's, nothing shown, its rank returned as caught,
/// whether the report is the batch's last or not, where the batch's prefetch does not run in the
/// run of any format of the call (NCBI BLAST+ 2.17.0: `PRE_FETCH_SEQS_LIMIT=0 deltablast -db
/// pdbdual -rpsdb pdbdualdomn -show_domain_hits` of `qdn` alone, rc 0: `-outfmt 15` and 16, the
/// `Hit` as the id alone and the length 200; `-outfmt 5`, the `Hit` `Unknown` of `Hit_len` 0;
/// `-outfmt "6 qseqid sseqid slen evalue"`, the row `qdn Unknown 0 2.14e-150`; `-outfmt "6
/// qseqid slen"`, the row `qdn 200`; `-outfmt` 8, 9 and 12 and `"6 qseqid evalue"`, and 18, also
/// with the prefetch on for 8, 9 and 12, which NCBI does not prefetch for) or the batch's scope at
/// its prefetch holds a query of the id, which the prefetch skips (`-parse_deflines` of
/// `pdb|1AB1|A` then `qdn`, `-outfmt 15`, rc 0). LOSAT still refuses where the
/// format ends there (NCBI's default outfmt 6 exits 255, outfmt 0 exits 2), and where the batch's
/// prefetch runs and no query of its scope finds the id (`qdn` alone with outfmt 15: NCBI's
/// prefetch stops the run, rc 2). deltablast has one format a run; `catch_sections` asks each of
/// those that it is given, as the sets of several here.
#[test]
fn a_domain_section_hit_whose_db_load_throws_is_the_catch_where_every_format_catches_it() {
    use crate::blastinput::app::Program;
    use crate::report::archive::options::RequestKind;
    use crate::report::db_subject::FormatThrow;
    use crate::seqid::relation::QueryIndex;
    let pdbchain =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/pdbchain");
    let open_db = |name: &str| {
        let path = pdbchain.join(name).to_str().unwrap().to_owned();
        BlastpDatabase::open(&path, &ApplicationSettings::default(), "DELTABLAST")
            .unwrap_or_else(|error| panic!("{path}: {error:#}"))
    };
    let (domain, main) = (open_db("pdbdualdomn"), open_db("pdbdual"));
    // The section's hit list of the domain database's OID 1, the dual record `dom notkept`.
    let mut hit_list = BlastpHitList::new(10);
    hit_list.update(BlastpHspList {
        oid: 1,
        query_index: 0,
        hsps: vec![test_hsp(1, 60)],
        best_evalue: 1e-5,
    });
    let mut hit_lists = vec![Some(hit_list)];
    let listed = ListedSubjects::read(&domain, &mut hit_lists, &mut []).unwrap();
    let titles = listed.read_titles(&domain, &hit_lists, &[0]).unwrap();
    let subject = titles
        .parsed
        .first()
        .and_then(Option::as_ref)
        .expect("parsed");
    assert_eq!(subject.alignment_fasta(), b"pdb|1AB1|A");
    assert!(subject.found().is_none());
    // The batch's scope at its prefetch: none of the id, or a query of it.
    let (none, holding) = (
        QueryIndex::default(),
        QueryIndex::of_shown([(0, subject.alignment_id())]),
    );
    // The section's answer, by the call's `-outfmt` values (`outfmts`, as `search_delta_batch`
    // gives each to `LoaderAnswers`), `PRE_FETCH_SEQS_LIMIT` (`limit`: `Some(0)`, no prefetch;
    // `None`, the prefetch of the first format's batches where NCBI prefetches for it), the
    // batch's scope at its prefetch and whether the report is the batch's last: the number of
    // subjects shown and the caught ranks.
    let shown = |outfmts: &[&str], limit: Option<i32>, scope: &QueryIndex, last_report: bool| {
        let answers = std::sync::Mutex::new(LoaderAnswers::default());
        {
            let mut answers = answers.lock().expect("answers");
            answers.next_batch(
                false,
                false,
                LastReport::of(outfmts.iter().map(FormatThrow::is_xml2)),
                false,
            );
            answers.catch_sections(
                outfmts.iter().map(|outfmt| {
                    FormatThrow::of_outfmt(outfmt, Program::Blastp, RequestKind::Deltablast, false)
                }),
                false,
            );
        }
        let formats: Vec<shared::PrefetchFormat> = (outfmts.iter())
            .map(|outfmt| {
                let number = outfmt.split_whitespace().next().expect("number");
                shared::PrefetchFormat::of(number.parse().expect("number"), false)
            })
            .collect();
        let batches_of =
            |format| shared::BatchPrefetch::at(limit, format, 1, 0, &[], (|_| 0, |_| false));
        let prefetch = batches_of(formats[0]);
        let mut loads = Vec::new();
        titles
            .section_shown(
                &hit_lists,
                (&domain, &main),
                &mut loads,
                (&answers, &prefetch),
                (last_report, &|| scope.clone()),
            )
            .map(|(records, caught)| (records.len(), caught))
    };
    let custom = "6 qseqid sseqid slen evalue";
    for outfmts in [
        &["15"][..],
        &["16"][..],
        &["15", "16"][..],
        &["5"][..],
        &[custom][..],
        &["5", custom][..],
        &["6 qseqid slen"][..],
        &["6 qseqid slen evalue"][..],
        &["6 qseqid evalue"][..],
        &["8"][..],
        &["9"][..],
        &["12"][..],
        &["18"][..],
        &["15", "5"][..],
        &["15", "8"][..],
        &["8", "15"][..],
        &["15", custom][..],
        &["15", "18"][..],
        &["5", "8"][..],
    ] {
        for last_report in [true, false] {
            assert_eq!(
                shown(outfmts, Some(0), &none, last_report).unwrap(),
                (0, vec![0]),
                "{outfmts:?} {last_report}"
            );
        }
    }
    // With the prefetch on: a scope at the prefetch that holds a query of the id, or formats that
    // NCBI does not prefetch for (the Seq-annots).
    for outfmts in [&["15"][..], &["15", "8"][..], &["8", "15"][..]] {
        assert_eq!(
            shown(outfmts, None, &holding, true).unwrap(),
            (0, vec![0]),
            "{outfmts:?}"
        );
    }
    for outfmts in [&["8"][..], &["9"][..], &["12"][..], &["8", "12"][..]] {
        assert_eq!(
            shown(outfmts, None, &none, true).unwrap(),
            (0, vec![0]),
            "{outfmts:?}"
        );
    }
    for (outfmts, limit, scope) in [
        (&["6"][..], Some(0), &none),
        (&["0"][..], Some(0), &none),
        (&["15", "6"][..], Some(0), &none),
        (&[custom, "6"][..], Some(0), &none),
        (&["8", "0"][..], Some(0), &none),
        (&["15"][..], None, &none),
        (&["6 qseqid evalue"][..], None, &none),
        (&["15", "8"][..], None, &none),
    ] {
        let words = shown(outfmts, limit, scope, true).unwrap_err().to_string();
        assert!(
            words.contains(
                "has a Seq-align id that -db gives for a sequence none of whose definition lines \
                 holds it or its local form, whose load throws in NCBI BLAST+ (oid headers do not \
                 contain target gi/seq_id) (deltablast -show_domain_hits"
            ),
            "{outfmts:?} {limit:?}: {words}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-387
/// deltablast's `-show_domain_hits`, a `Hit` written as the catch of a load of its Seq-align id
/// `pdb|1AB1|A` that throws, where another sequence of either database holds the id
/// (`ListedTitles::refuse_held_catch`): NCBI's loader answers every id of the sequences that it
/// has loaded before its lookup, so that NCBI shows that sequence once the run has loaded it, and
/// LOSAT refuses the run whether it loads the sequence or not, and when.
///
/// - The domain section's `Hit` (`section_shown`) of the dual record (OID 1) of `pdbdualdomh`,
///   whose OID 2 holds the id in its second definition line (NCBI BLAST+ 2.17.0,
///   `PRE_FETCH_SEQS_LIMIT=0 deltablast -db pdbdual -rpsdb pdbdualdomh -show_domain_hits -query
///   q_domh_dn.faa -outfmt "6 qseqid sseqid slen evalue"`: the second query's row `qdn pdb|1AB1|A
///   220 2.14e-150`, rc 0): OID 2 before the `Hit`, after it, in no section, and with the prefetch.
/// - The same with the holder in `-db`: `pdbdualmh`, whose OID 2 holds the id in its second
///   definition line.
/// - The main report's `Hit` (`domain_shown`) of `-db`'s dual record whose load by the domain
///   database throws alike: the holder in the domain database (`pdbdualmh` as such) and in `-db`;
///   and of the same record where the domain loader serves none (`pdbdualdomh`, `pdbdualdomn`) and
///   `-db`'s own load throws.
/// - The domain section's `Hit` of the dual record that `-db` (`dlz/pg`) does not hold: the row
///   above again; and that of `pdbdomkh`, whose own load throws, so that a holder in `-db`, which
///   NCBI's scope then does not ask, does not count (`pdbdualdom` with `pdbdualmh`).
/// - The main report's `Hit` that neither database gives: `pdbonly`'s `pdb|1AB1|A` with the holder
///   `pdbdualdomh` (NCBI BLAST+ 2.17.0, two rounds, `-outfmt "6 qseqid sseqid slen"`: `qh pdb|1AB1|A
///   220`), and `kb12i/pv4`'s `pdb|1ABC|`, whose lookup gives `pdb|1ABC|A`, with `kb12i/pv6`.
/// - The `Hit`'s own record where it has an id of another handle, by which the run can load it:
///   `dlz/dg`'s `lcl|777 ^A gi|777` (OID 1), which the loader does not serve for `gi|777` (NCBI
///   BLAST+ 2.17.0 with a dual record of the lines `pdb|1AB1|A` (chain 321) and `pdb|1AB2|A`, and a
///   `-db` that holds `pdb|1AB2|A` alone: the first query's `-db` `Hit` has the domain loader load
///   the record by that id, and the section's load of `pdb|1AB1|A` then throws, rc 2).
///
/// The catch stays where no other sequence holds the id (`pdbdualdomn`, `pdbdualdom`: the record
/// that the lookup gives is no other holder; `pdbdualx`, whose OID 2 has the id alone: the loader's
/// lookup of its one id gives the dual record, whose load throws, so that no run loads it (NCBI
/// BLAST+ 2.17.0, `-db pdbdualx -rpsdb pdbdualdomn`, OID 2's letters before the domain `Hit`'s
/// query: `qdn Unknown 0 2.14e-150`, rc 0); LOSAT leaves it out because the index of `pdbdualx`
/// lists that record under chain C alone, `pdb|1ab1|c`, where `other_holder` does not look), and
/// where the reports show nothing that a load of the id gives: the domain section's in outfmt 8
/// and in a table of `slen` alone, whatever PSSM the run makes, and with the prefetch in a table
/// that reads nothing of the subject, not in one of `slen` alone, unless the holder's load by the
/// id throws, which ends the run at the prefetch (`pdbchain`'s `gb|AB600002.1|`, whose pdb Seq-id
/// has a chain INTEGER alone, in `-db` for `pdbonly`'s `Hit` of that pdb Seq-id; NCBI BLAST+
/// 2.17.0 with a dual record of the lines `pdb|1AB1|A` (chain 321) and
/// `pdb|1AB2|A` and a `-db` of `pdb|1AB2|A`, `-outfmt "6 qseqid evalue"`: rc 2, no output); the
/// main report's in those formats with no PSSM.
#[test]
fn a_catch_is_refused_where_another_sequence_of_either_database_holds_its_id() {
    use crate::blastinput::app::Program;
    use crate::report::archive::options::RequestKind;
    use crate::report::db_subject::FormatThrow;
    use crate::seqid::relation::QueryIndex;
    let pdbchain =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/pdbchain");
    let open_db = |name: &str| {
        let path = pdbchain.join(name).to_str().unwrap().to_owned();
        BlastpDatabase::open(&path, &ApplicationSettings::default(), "DELTABLAST")
            .unwrap_or_else(|error| panic!("{path}: {error:#}"))
    };
    let (held, alone, throws) = (
        open_db("pdbdualdomh"),
        open_db("pdbdualdomn"),
        open_db("pdbdualdom"),
    );
    let (main, main_held) = (open_db("pdbdual"), open_db("pdbdualmh"));
    let main_unloaded = open_db("pdbdualx");
    let (throws_held, main_without) = (open_db("pdbdomkh"), open_db("../dlz/pg"));
    let (two_handles, main_gi) = (open_db("../dlz/dg"), open_db("../dlz/pg2"));
    // One query's hit list of the sequences `oids`, in their order.
    let listed_hits = |oids: &[u32]| {
        let mut hit_list = BlastpHitList::new(10);
        for (oid, (score, best_evalue)) in oids.iter().zip([(90, 1e-9), (60, 1e-5)]) {
            hit_list.update(BlastpHspList {
                oid: *oid,
                query_index: 0,
                hsps: vec![test_hsp(*oid, score)],
                best_evalue,
            });
        }
        vec![Some(hit_list)]
    };
    let prefetch = |outfmt: &str, limit: Option<i32>| {
        let number = outfmt.split_whitespace().next().expect("number");
        let format = shared::PrefetchFormat::of(number.parse().expect("number"), false);
        shared::BatchPrefetch::at(limit, format, 1, 0, &[], (|_| 0, |_| false))
    };
    // The answers of a run of `outfmt`, `pssm_reads` where a PSSM reads its subjects.
    let run = |outfmt: &str, pssm_reads: bool| {
        let mut answers = LoaderAnswers::default();
        let xml2 = FormatThrow::is_xml2(outfmt);
        answers.next_batch(false, false, LastReport::of([xml2]), false);
        let format =
            FormatThrow::of_outfmt(outfmt, Program::Blastp, RequestKind::Deltablast, false);
        answers.catch_sections([format], pssm_reads);
        std::sync::Mutex::new(answers)
    };
    // The domain section of one query that lists `oids` of `domain`: the OIDs of the caught
    // `Hit`s. With the prefetch (`limit` `None`), a query of the batch's scope there has the dual
    // record's id.
    let section = |answers: &std::sync::Mutex<LoaderAnswers>,
                   (domain, main): (&BlastpDatabase, &BlastpDatabase),
                   oids: &[u32],
                   (outfmt, limit): (&str, Option<i32>)|
     -> Result<Vec<u32>> {
        let mut hit_lists = listed_hits(oids);
        let listed = ListedSubjects::read(domain, &mut hit_lists, &mut []).unwrap();
        let titles = listed.read_titles(domain, &hit_lists, &[0]).unwrap();
        let mut scope = QueryIndex::default();
        if limit.is_none() {
            let rank = listed.ordinals.iter().position(|&oid| oid == 1);
            let dual = titles.parsed[rank.expect("the dual record")].as_deref();
            let id = dual.expect("parsed").alignment_id();
            scope = QueryIndex::of_shown([(0, id)]);
        }
        titles
            .section_shown(
                &hit_lists,
                (domain, main),
                &mut Vec::new(),
                (answers, &prefetch(outfmt, limit)),
                (true, &|| scope.clone()),
            )
            .map(|(_, caught)| caught.iter().map(|&rank| listed.ordinals[rank]).collect())
    };
    // The main report of `-db`'s sequence `oid`: the subjects shown.
    let main_report_of = |answers: &std::sync::Mutex<LoaderAnswers>,
                          (domain, main): (&BlastpDatabase, &BlastpDatabase),
                          oid: u32,
                          (outfmt, limit): (&str, Option<i32>)| {
        let mut hit_lists = listed_hits(&[oid]);
        let listed = ListedSubjects::read(main, &mut hit_lists, &mut []).unwrap();
        let titles = listed.read_titles(main, &hit_lists, &[0]).unwrap();
        titles
            .domain_shown(
                &hit_lists,
                (&[], &[]),
                (domain, main),
                &mut Vec::new(),
                (answers, &prefetch(outfmt, limit)),
                false,
            )
            .map(|(shown, ordinals)| shown.len() + ordinals.len())
    };
    // Of its dual record (OID 1), without the prefetch.
    let main_report = |answers: &std::sync::Mutex<LoaderAnswers>, databases, outfmt: &str| {
        main_report_of(answers, databases, 1, (outfmt, Some(0)))
    };
    let refused_for = |error: anyhow::Error, (oid, place): (u32, &str)| {
        let words = error.to_string();
        let expected = format!(
            "has a Seq-align id that sequence {oid} of {place} also holds (deltablast \
             -show_domain_hits"
        );
        assert!(words.contains(&expected), "{words}");
    };
    let refused = |error: anyhow::Error, place: &str| refused_for(error, (2, place));
    let (of_domain, of_main) = ("the domain database (-rpsdb)", "-db");
    for outfmt in ["15", "5", "6 qseqid sseqid slen evalue"] {
        let off = (outfmt, Some(0));
        // The section's call of `refuse_held_catch`: the domain database, then `-db`.
        for oids in [&[2, 1][..], &[1, 2], &[1]] {
            let answers = run(outfmt, false);
            let error = section(&answers, (&held, &main), oids, off).unwrap_err();
            refused(error, of_domain);
        }
        let answers = run(outfmt, false);
        let error = section(&answers, (&alone, &main_held), &[1], off).unwrap_err();
        refused(error, of_main);
        // A section's `Hit` that neither database serves, and one whose domain load throws.
        for databases in [(&held, &main_without), (&throws_held, &main)] {
            let error = section(&run(outfmt, false), databases, &[1], off).unwrap_err();
            refused(error, of_domain);
        }
        // The `Hit`'s own record, which has an id of another handle.
        let databases = (&two_handles, &main_gi);
        let error = section(&run(outfmt, false), databases, &[1], off).unwrap_err();
        refused_for(error, (1, of_domain));
        for databases in [(&alone, &main_without), (&throws, &main_held)] {
            let caught = section(&run(outfmt, false), databases, &[1], off).unwrap();
            assert!(caught.is_empty(), "{outfmt}");
        }
        // The main report's calls of it (`domain_shown`'s answer to a load that throws, by the
        // domain database or, where that serves none, by `-db`).
        for (databases, place) in [
            ((&main_held, &main), of_domain),
            ((&throws, &main_held), of_main),
            ((&held, &main), of_domain),
            ((&alone, &main_held), of_main),
        ] {
            let error = main_report(&run(outfmt, false), databases, outfmt).unwrap_err();
            refused(error, place);
        }
        // No other holder: the catch, and `-db`'s `Hit` of the id after it.
        let answers = run(outfmt, false);
        let caught = section(&answers, (&alone, &main), &[2, 1], off).unwrap();
        assert_eq!(caught, [1], "{outfmt}");
        assert_eq!(main_report(&answers, (&alone, &main), outfmt).unwrap(), 0);
        let answers = run(outfmt, false);
        let caught = section(&answers, (&alone, &main_unloaded), &[1], off).unwrap();
        assert_eq!(caught, [1], "{outfmt}");
        let answers = run(outfmt, false);
        assert_eq!(main_report(&answers, (&throws, &main), outfmt).unwrap(), 0);
    }
    // The prefetch, which a query of its scope keeps from the `Hit`.
    let on = ("15", None);
    let error = section(&run("15", false), (&held, &main), &[1, 2], on).unwrap_err();
    refused(error, of_domain);
    let caught = section(&run("15", false), (&alone, &main), &[1, 2], on).unwrap();
    assert_eq!(caught, [1]);
    // Formats that load no Bioseq, without and with a PSSM's reads, which are of the main report's
    // subjects alone (`LoaderAnswers::holder_reads`).
    for outfmt in ["8", "6 qseqid slen"] {
        let off = (outfmt, Some(0));
        for pssm_reads in [false, true] {
            let answers = run(outfmt, pssm_reads);
            let caught = section(&answers, (&held, &main), &[2, 1], off).unwrap();
            assert_eq!(caught, [1], "{outfmt}");
            for databases in [(&held, &main_without), (&throws_held, &main)] {
                let answers = run(outfmt, pssm_reads);
                let caught = section(&answers, databases, &[1], off).unwrap();
                assert!(caught.is_empty(), "{outfmt}");
            }
        }
        let databases = (&main_held, &main);
        for databases in [databases, (&held, &main)] {
            let shown = main_report(&run(outfmt, false), databases, outfmt).unwrap();
            assert_eq!(shown, 0, "{outfmt}");
            let error = main_report(&run(outfmt, true), databases, outfmt).unwrap_err();
            refused(error, of_domain);
        }
    }
    // The prefetch loads the id, which a table of `slen` alone shows and one that reads nothing of
    // the subject does not (NCBI BLAST+ 2.17.0, `-db dlz/pg -rpsdb pdbdualdomh`, one round).
    let on = ("6 qseqid slen", None);
    let error = section(&run(on.0, false), (&held, &main_without), &[1], on).unwrap_err();
    refused(error, of_domain);
    let on = ("6 qseqid evalue", None);
    let caught = section(&run(on.0, false), (&held, &main_without), &[1], on).unwrap();
    assert!(caught.is_empty());
    // A holder whose load by the id throws ends NCBI's run at the prefetch, which without the
    // prefetch nothing loads.
    let (int_chain, int_chain_gb) = (open_db("pdbonly"), open_db("pdbchain"));
    let databases = (&int_chain, &int_chain_gb);
    let error = section(&run(on.0, false), databases, &[1], on).unwrap_err();
    refused_for(error, (1, of_main));
    let off = (on.0, Some(0));
    let caught = section(&run(on.0, false), databases, &[1], off).unwrap();
    assert!(caught.is_empty());
    // The main report's `Hit` that neither database gives: `pdbonly`'s OID 0, which its loader does
    // not keep, and `kb12i/pv4`'s `pdb|1ABC|` (OID 2), whose lookup gives `pdb|1ABC|A` first; the
    // `Hit`'s own record, which that id alone looks up, is no other holder.
    let (blank, blank_held) = (open_db("../kb12i/pv4"), open_db("../kb12i/pv6"));
    let of_oid = |oid: u32, databases, (outfmt, limit)| {
        main_report_of(&run(outfmt, false), databases, oid, (outfmt, limit))
    };
    for outfmt in ["15", "5", "6 qseqid sseqid slen"] {
        for limit in [Some(0), None] {
            let at = (outfmt, limit);
            let error = of_oid(0, (&held, &int_chain), at).unwrap_err();
            refused(error, of_domain);
            let error = of_oid(2, (&blank_held, &blank), at).unwrap_err();
            refused_for(error, (1, of_domain));
            for (oid, main) in [(0, &int_chain), (2, &blank)] {
                of_oid(oid, (&alone, main), at).expect("no other holder");
            }
        }
    }
    for at in [on, off] {
        for (oid, databases) in [(0, (&held, &int_chain)), (2, (&blank_held, &blank))] {
            of_oid(oid, databases, at).expect("a table that shows nothing of the load");
        }
    }
    // The holder whose load by the id throws (`pdbchain`'s OID 1), as for the domain section.
    let databases = (&int_chain_gb, &int_chain);
    let error = of_oid(1, databases, on).unwrap_err();
    refused_for(error, (1, of_domain));
    of_oid(1, databases, off).expect("no load");
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
/// deltablast's `-show_domain_hits` domain section (`ListedTitles::section_shown`) whose `Hit` the
/// domain database does not serve and `-db`'s lookup does: refused where another sequence of `-db`
/// holds the `Hit`'s Seq-align id (`CaughtLoad::MainServed`: `pdbdualmh`'s third record beside
/// `pdbdualdomok`'s `pdb|1AB1|A`), which NCBI BLAST+ 2.17.0 shows once a main report has loaded it
/// (`q_domh_dn.faa`: the row `qdn pdb|1AB1|A 220 main holder`, `240 dom ok` for `qdn` alone);
/// written without that sequence, in a format that shows nothing of a domain `Hit`'s load, or where
/// the other sequence has no other id (`pdbdualnorm`'s second record), so that each load of its id
/// gives the first one (the row `qdn pdb|1AB1|A 240 dom ok`). The ids of the sequence that `-db`
/// loads for the `Hit` (`kb12i/pv6d`'s `gb|DDD00001.1| ^A pdb|1ABC|` for `kb12i/pv4`'s
/// `pdb|1ABC|`) join a later `-db` ask of one of them, where the run shows what such an ask gives.
#[test]
fn a_domain_section_hit_that_the_main_database_serves_counts_its_other_holders() {
    use crate::blastinput::app::Program;
    use crate::report::archive::options::RequestKind;
    use crate::report::db_subject::FormatThrow;
    let db_search = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search");
    let open_db = |names: &[&str]| {
        let paths: Vec<_> = (names.iter())
            .map(|name| db_search.join(name).to_str().unwrap().to_owned())
            .collect();
        BlastpDatabase::open(
            paths.join(" "),
            &ApplicationSettings::default(),
            "DELTABLAST",
        )
        .unwrap_or_else(|error| panic!("{paths:?}: {error:#}"))
    };
    // The section of one query that lists the sequence `oid` of `domain`, without the prefetch:
    // the count of the subjects shown, and the run's answers.
    let section = |(domain, main): (&BlastpDatabase, &BlastpDatabase), oid: u32, outfmt: &str| {
        let mut answers = LoaderAnswers::default();
        answers.next_batch(true, false, LastReport::InBatch, false);
        let format =
            FormatThrow::of_outfmt(outfmt, Program::Blastp, RequestKind::Deltablast, false);
        answers.catch_sections([format], false);
        let answers = std::sync::Mutex::new(answers);
        let mut hit_list = BlastpHitList::new(10);
        hit_list.update(BlastpHspList {
            oid,
            query_index: 0,
            hsps: vec![test_hsp(oid, 90)],
            best_evalue: 1e-9,
        });
        let mut hit_lists = vec![Some(hit_list)];
        let listed = ListedSubjects::read(domain, &mut hit_lists, &mut []).unwrap();
        let titles = listed.read_titles(domain, &hit_lists, &[0]).unwrap();
        let number = outfmt.split_whitespace().next().expect("number");
        let format = shared::PrefetchFormat::of(number.parse().expect("number"), false);
        let prefetch = shared::BatchPrefetch::at(Some(0), format, 1, 0, &[], (|_| 0, |_| false));
        titles
            .section_shown(
                &hit_lists,
                (domain, main),
                &mut Vec::new(),
                (&answers, &prefetch),
                (false, &Default::default),
            )
            .map(|(shown, _)| (shown.len(), answers.into_inner().unwrap()))
    };
    let domain = open_db(&["pdbchain/pdbdualdomn"]);
    let served = open_db(&["pdbchain/pdbdualdomok"]);
    let two_holders = open_db(&["pdbchain/pdbdualdomok", "pdbchain/pdbdualmh"]);
    let one_id = open_db(&["pdbchain/pdbdualdomok", "pdbchain/pdbdualnorm"]);
    let (blank, loaded) = (open_db(&["kb12i/pv4"]), open_db(&["kb12i/pv6d"]));
    for outfmt in ["15", "5", "0", "6 qseqid sseqid slen", "8"] {
        let shows = outfmt != "8";
        for main in [&served, &one_id] {
            assert_eq!(section((&domain, main), 1, outfmt).unwrap().0, 1);
        }
        match section((&domain, &two_holders), 1, outfmt) {
            Ok((shown, _)) => assert!(!shows && shown == 1, "{outfmt}"),
            Err(error) => {
                let words = error.to_string();
                assert!(
                    shows && words.contains("sequence 3 of -db also holds"),
                    "{words}"
                );
            }
        }
        let (shown, mut answers) = section((&blank, &loaded), 2, outfmt).unwrap();
        assert_eq!(shown, 1, "{outfmt}");
        let later = loader_ask(false, false, 9, false);
        let joined = one_ask(&mut answers, b"gb|DDD00001.1|", later);
        assert_eq!(
            joined.map(|ask| ask.ordinal),
            shows.then_some(0),
            "{outfmt}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2160-2173
/// Whether nothing enters NCBI's scope for a domain section's `Hit`
/// (`ListedTitles::section_load_throws`): `pdbdualdomn`'s dual record `dom notkept` (OID 1,
/// `pdb|1AB1|A`), which the domain loader does not keep and whose load by `pdbdual` throws; not its
/// `dom first` (OID 0), which the domain loader serves, nor OID 1 where `-db` loads the id
/// (`pdbdualnorm`).
#[test]
fn a_domain_section_hit_enters_no_scope_where_its_db_load_throws() {
    let pdbchain =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/pdbchain");
    let open_db = |name: &str| {
        let path = pdbchain.join(name).to_str().unwrap().to_owned();
        BlastpDatabase::open(&path, &ApplicationSettings::default(), "DELTABLAST")
            .unwrap_or_else(|error| panic!("{path}: {error:#}"))
    };
    let domain = open_db("pdbdualdomn");
    let throws = |main: &BlastpDatabase, oid: u32| {
        let lines = shared::bioseq_lines(domain.seqdb(), oid).unwrap();
        let subject = ParsedSubject::new(lines).unwrap();
        ListedTitles::section_load_throws((&domain, main), (&subject, oid), "DELTABLAST")
    };
    let (dual, norm) = (open_db("pdbdual"), open_db("pdbdualnorm"));
    assert!(throws(&dual, 1));
    assert!(!throws(&dual, 0));
    assert!(!throws(&norm, 1));
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:266-272
/// deltablast's `-show_domain_hits` domain section (`ListedTitles::section_shown`) whose subject
/// the scope of the query reporting it finds as a query (a find noted by a generated id here;
/// `FoundFrom::hides_ordinal` takes either kind): NCBI's scope asks no loader for it, so the
/// domain loader's loads (`loads`, which the run checks against its dropped queries at the end of
/// the batch, `DroppedQueries::note_domain_loads`) hold none of it, and it is neither shown nor
/// caught (review 1 of PS-FQBO3-L, R1-10, probe D: NCBI BLAST+ 2.17.0 writes the dropped second
/// query by its Seq-loc id, rc 0, where LOSAT refused at the end of the batch). Where no query
/// finds them, the domain loader reads the blob of `pdbdualdomn`'s `dom first` (OID 0) but not
/// that of its dual record `dom notkept` (OID 1), which it does not keep for the id, and the
/// section catches `-db`'s throw for the latter (`-outfmt 15` without the prefetch).
#[test]
fn a_domain_section_hit_that_the_scope_finds_as_a_query_is_no_domain_load() {
    use crate::blastinput::app::Program;
    use crate::report::archive::options::RequestKind;
    use crate::report::db_subject::FormatThrow;
    use crate::seqid::relation::QueryIndex;
    let pdbchain =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/pdbchain");
    let open_db = |name: &str| {
        let path = pdbchain.join(name).to_str().unwrap().to_owned();
        BlastpDatabase::open(&path, &ApplicationSettings::default(), "DELTABLAST")
            .unwrap_or_else(|error| panic!("{path}: {error:#}"))
    };
    let (domain, main) = (open_db("pdbdualdomn"), open_db("pdbdual"));
    // `dom first`, which the domain loader loads, and `dom notkept`, which it does not keep (no
    // load) and whose Seq-align id's `-db` load throws.
    let mut hit_list = BlastpHitList::new(10);
    for (oid, score, best_evalue) in [(0, 90, 1e-9), (1, 60, 1e-5)] {
        hit_list.update(BlastpHspList {
            oid,
            query_index: 0,
            hsps: vec![test_hsp(oid, score)],
            best_evalue,
        });
    }
    let mut hit_lists = vec![Some(hit_list)];
    let listed = ListedSubjects::read(&domain, &mut hit_lists, &mut []).unwrap();
    let mut titles = listed.read_titles(&domain, &hit_lists, &[0]).unwrap();
    assert_eq!(titles.listed.ordinals[..], [0, 1]);
    // The section's subjects shown, its caught ranks and the domain loader's loads.
    let section = |titles: &ListedTitles<'_>| {
        let answers = std::sync::Mutex::new(LoaderAnswers::default());
        {
            let mut answers = answers.lock().expect("answers");
            answers.next_batch(
                false,
                false,
                LastReport::of(["15"].map(FormatThrow::is_xml2)),
                false,
            );
            answers.catch_sections(
                [FormatThrow::of_outfmt(
                    "15",
                    Program::Blastp,
                    RequestKind::Deltablast,
                    false,
                )],
                false,
            );
        }
        let format = shared::PrefetchFormat::of(15, false);
        let prefetch = shared::BatchPrefetch::at(Some(0), format, 1, 0, &[], (|_| 0, |_| false));
        let mut loads = Vec::new();
        let (shown, caught) = titles
            .section_shown(
                &hit_lists,
                (&domain, &main),
                &mut loads,
                (&answers, &prefetch),
                (true, &QueryIndex::default),
            )
            .unwrap();
        (shown.len(), caught, loads)
    };
    assert_eq!(section(&titles), (0, vec![1], vec![0]));
    assert!(!titles.seen.note_generated((0, 0), None, false));
    assert_eq!(section(&titles), (0, vec![1], vec![]));
    assert!(!titles.seen.note_generated((0, 1), None, false));
    assert_eq!(section(&titles), (0, vec![], vec![]));
}

/// The lean title of a subject with parsed Seq-ids is its record's, not a copy. A record that leaves
/// its subject's place, for a holder's (`ListedTitles::show_call_holders`) or for its changed copy
/// (`ListedTitles::note_domain_loads`: `pdbdual`'s `pdb|1AB1|A`), is not kept by that title, whose
/// text stays.
#[test]
fn a_record_that_leaves_its_place_is_not_kept_by_its_title() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/pdbchain");
    let open = |name: &str| {
        let path = dir.join(name).to_str().unwrap().to_owned();
        BlastpDatabase::open(&path, &ApplicationSettings::default(), "DELTABLAST")
            .unwrap_or_else(|error| panic!("{name}: {error:#}"))
    };
    let main = open("pdbdual");
    let mut hits = BlastpHitList::new(10);
    for oid in [0, 1] {
        hits.update(BlastpHspList {
            oid,
            query_index: 0,
            hsps: vec![test_hsp(oid, 60)],
            best_evalue: 1e-5,
        });
    }
    let mut hit_lists = vec![Some(hits)];
    let listed = ListedSubjects::read(&main, &mut hit_lists, &mut []).unwrap();
    let read = || listed.x_read_titles_lean(&main, &hit_lists, &[0]).unwrap();
    let record = |titles: &ListedTitles<'_>, rank: usize| {
        Arc::downgrade(titles.parsed[rank].as_ref().expect("parsed Seq-ids"))
    };

    let mut titles = read();
    for (rank, text) in [&b"first"[..], b"dual"].into_iter().enumerate() {
        assert_eq!(titles.title(rank), text);
        let subject = titles.parsed_subject(rank).unwrap();
        assert!(std::ptr::eq(titles.title(rank), subject.first_title()));
    }
    let own = record(&titles, 0);
    let holder = crate::report::shown_bioseq::ShownBioseq {
        record: Arc::new(titles.parsed_subject(1).unwrap().clone()),
        source: crate::seqdb::DbSequence::of_unrestricted(1),
    };
    titles.show_call_holders(&[(0, holder)]);
    assert!(own.upgrade().is_none());
    assert_eq!(titles.parsed_subject(0).unwrap().first_title(), b"dual");
    assert_eq!(titles.title(0), b"first");

    let mut titles = read();
    let thrown = (0..2)
        .find(|&rank| titles.parsed_subject(rank).unwrap().load_throws_by_id())
        .expect("a subject whose load throws");
    let own = record(&titles, thrown);
    titles.note_domain_loads(&open("pdbdualnorm"));
    assert!(own.upgrade().is_none());
    assert_eq!(titles.title(thrown), b"dual");
    let subject = titles.parsed_subject(thrown).unwrap();
    assert!(!subject.load_throws_by_id());
    assert!(std::ptr::eq(titles.title(thrown), subject.first_title()));
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:252-256
/// deltablast's `-show_domain_hits`: the load of `pdbdual`'s `pdb|1AB1|A` from `-db` throws. Where
/// the domain database's loader serves a record of that id (`pdbdualnorm`), the scope never makes
/// that load: neither the prefetch's stop nor a held report's `Hit` nor a later query's find sees a
/// throw (`ListedTitles::note_domain_loads`). Where the domain database's own load of the id throws
/// (`pdbdualdom`), or it does not serve the id (`pdbdualdomn`), the throw stays. So does the throw of
/// an id that no database can look up, and a lookup of `-db` that fails on a file keeps its throw but
/// takes the length that the domain database's lookup gives (`ParsedSubject::throw_keeps_length`).
#[test]
fn a_sequence_that_the_domain_database_serves_does_not_throw() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/pdbchain");
    let open = |name: &str| {
        let path = dir.join(name).to_str().unwrap().to_owned();
        BlastpDatabase::open(&path, &ApplicationSettings::default(), "DELTABLAST")
            .unwrap_or_else(|error| panic!("{name}: {error:#}"))
    };
    let main = open("pdbdual");
    let mut hits = BlastpHitList::new(10);
    for oid in [0, 1] {
        hits.update(BlastpHspList {
            oid,
            query_index: 0,
            hsps: vec![test_hsp(oid, 60)],
            best_evalue: 1e-5,
        });
    }
    let mut hit_lists = vec![Some(hits)];
    let listed = ListedSubjects::read(&main, &mut hit_lists, &mut []).unwrap();
    // How many of the subjects throw, at the prefetch, by the lookup and as a held report's `Hit`.
    let throws = |domain: Option<&str>| {
        let mut titles = listed.read_titles(&main, &hit_lists, &[0]).unwrap();
        if let Some(domain) = domain {
            titles.note_domain_loads(&open(domain));
        }
        let parsed = || titles.parsed.iter().flatten();
        let held = (0..titles.parsed.len())
            .filter_map(|rank| titles.held_hit(rank, &HitLoads::default()).subject)
            .filter(|subject| subject.lookup_throws().is_some())
            .count();
        (
            parsed().filter(|it| it.prefetch_stops().is_some()).count(),
            parsed().filter(|it| it.lookup_throws().is_some()).count(),
            held,
        )
    };
    assert_eq!(throws(None), (1, 1, 1));
    assert_eq!(throws(Some("pdbdualnorm")), (0, 0, 0));
    for domain in ["pdbdualdom", "pdbdualdomn"] {
        assert_eq!(throws(Some(domain)), (1, 1, 1), "{domain}");
    }
    // The first subject of one database's hit, after the domain database's answer.
    let subject = |main: &str, oid: u32, domain: Option<&str>| {
        let main = open(main);
        let mut hits = BlastpHitList::new(10);
        hits.update(BlastpHspList {
            oid,
            query_index: 0,
            hsps: vec![test_hsp(oid, 60)],
            best_evalue: 1e-5,
        });
        let mut hit_lists = vec![Some(hits)];
        let listed = ListedSubjects::read(&main, &mut hit_lists, &mut []).unwrap();
        let mut titles = listed.read_titles(&main, &hit_lists, &[0]).unwrap();
        if let Some(domain) = domain {
            titles.note_domain_loads(&open(domain));
        }
        let subject = titles.parsed.iter().flatten().next().cloned();
        subject.expect("a sequence with parsed Seq-ids")
    };
    // `pdbtagdual`'s text tag, whose lookup throws on the id in any database: the throw stays, so
    // that the prefetch fails at it and does not stop at a later sequence.
    for domain in [None, Some("pdbdualdomn"), Some("pdbdualdomok")] {
        let tag = subject("pdbtagdual", 1, domain);
        assert!(tag.prefetch_fails(), "{domain:?}");
        assert!(tag.lookup_throws().is_some(), "{domain:?}");
        assert!(!tag.throw_keeps_length(), "{domain:?}");
    }
    // `pdb|1AB1|A` of a version 5 database beside one without ids: `-db`'s lookup fails on a file.
    // Where the domain database's lookup gives a sequence that its loader does not serve
    // (`pdbdualdomn`), the throw stays and the length is read; where the domain database's own
    // load throws (`pdbdualdom`), that is the throw.
    let pair = format!("pdbv5ids {}", dir.join("pdbv5noids").display());
    for (domain, message, length) in [
        (None, "DB contains no accession info.", false),
        (Some("pdbdualdomn"), "DB contains no accession info.", true),
        (Some("pdbdualdom"), crate::seqdb::NO_TARGET_IN_HEADERS, true),
    ] {
        let failed = subject(&pair, 0, domain);
        assert_eq!(
            failed.prefetch_stops(),
            Some(message.as_bytes()),
            "{domain:?}"
        );
        assert_eq!(failed.throw_keeps_length(), length, "{domain:?}");
    }
    let served = subject(&pair, 0, Some("pdbdualnorm"));
    assert!(served.lookup_throws().is_none() && !served.throw_keeps_length());
}

#[test]
fn a_domain_section_whose_carried_hit_throws_first_is_refused_by_the_program_named() {
    // deltablast's domain section (`others_made`: its report's `-db` `Hit`s were made before
    // this walk) whose report fails at a carried `Hit`'s load: NCBI loads none of the report's
    // `Hit`s, which LOSAT refuses, naming the program; a throw at the walk's own `Hit`, or a
    // run whose other `Hit`s are not made before (psiblast's epilog), is not this refusal.
    use crate::report::db_subject::{HeldKey, HeldMade, HitLoad, HitLoads};
    let database = open("prot_v4");
    // The first `Hit`'s load throws (`HitLoads::make_held` keeps its exception with `thrown`).
    let made = |hits: Vec<HeldKey>| {
        HitLoads::making(vec![HeldMade {
            at: 0,
            hits,
            answers: vec![HitLoad::Throws],
            thrown: Some(0),
            exception: Some(crate::ncbi_exception::NcbiException::new(
                crate::seqdb::GET_BIOSEQ_SITE,
                crate::seqdb::NO_TARGET_IN_HEADERS.as_bytes(),
            )),
            made_first: false,
        }])
    };
    let carried_first = made(vec![HeldKey::Carried(0), HeldKey::Key(1)]);
    // `MadeRecord` has no `Debug`: no `expect_err`.
    let Err(error) = database.check_held_in(&[], &carried_first, Some("DELTABLAST"), None) else {
        panic!("a carried Hit that throws first is refused");
    };
    let words = error.to_string();
    assert!(
        words.contains("-show_domain_hits")
            && words.ends_with("this is not supported by LOSAT's DELTABLAST"),
        "{words}"
    );
    assert!(database
        .check_held_in(&[], &carried_first, None, None)
        .is_ok());
    let own_first = made(vec![HeldKey::Key(1), HeldKey::Carried(0)]);
    assert!(database
        .check_held_in(&[], &own_first, Some("DELTABLAST"), None)
        .is_ok());
}

// Line DBID hlb step 2b-1: the records that a subject's checks made in the scopes that read it
// (`ShownRecords::keep`): one that every scope writes is the call's; else each record with the
// scopes that write it, of which LOSAT refuses any (`report_prep::refuse_scoped_records`).
#[test]
fn a_record_of_some_query_batches_only_is_kept_with_its_scopes() {
    let base = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/ids/prot_v4");
    let db =
        crate::seqdb::SeqDb::open(base.to_str().unwrap(), crate::seqdb::SeqType::Protein).unwrap();
    let shown = |oid| crate::report::shown_bioseq::ShownBioseq {
        record: Arc::new(ParsedSubject::new(db.defline_set(oid).unwrap()).unwrap()),
        source: crate::seqdb::DbSequence::of_unrestricted(oid),
    };
    let (a, b) = (shown(0), shown(1));
    assert_ne!(a, b);
    let mut records = ShownRecords::default();
    let mut others = Vec::new();
    // The call's record (one scope, or no scope with an entry).
    assert_eq!(
        records.keep(3, Some((None, Some(a.clone()))), &mut others),
        0..0
    );
    assert_eq!(records.keep(4, Some((None, None)), &mut others), 0..0);
    assert_eq!(records.keep(5, None, &mut others), 0..0);
    // One holder's record in each scope that reads the subject.
    others.push((Some(2), Some(a.clone())));
    assert_eq!(
        records.keep(6, Some((Some(0), Some(a.clone()))), &mut others),
        0..0
    );
    assert!(others.is_empty());
    // The subject's own in each scope.
    others.push((Some(1), None));
    assert_eq!(records.keep(8, Some((Some(0), None)), &mut others), 0..0);
    let ranks = records
        .call
        .iter()
        .map(|(rank, _)| *rank)
        .collect::<Vec<_>>();
    assert_eq!(ranks, [3, 6]);
    // A's record in the first and third scopes, the subject's own in the second, B's in the
    // fourth.
    others.extend([
        (Some(1), None),
        (Some(2), Some(a.clone())),
        (Some(3), Some(b.clone())),
    ]);
    assert_eq!(
        records.keep(7, Some((Some(0), Some(a.clone()))), &mut others),
        0..2
    );
    assert!(others.is_empty());
    assert_eq!(
        records.scoped,
        [(7, vec![0, 2], a.clone()), (7, vec![3], b)]
    );
    // The subject's own in the first scope, A's in the second.
    others.push((Some(1), Some(a.clone())));
    assert_eq!(records.keep(9, Some((Some(0), None)), &mut others), 2..3);
    assert_eq!(records.scoped[2], (9, vec![1], a));
    assert_eq!(records.call.len(), 2);
}

// Line DBID hlb 2b, review rv1 N4: a record that the reports of some query batches only write
// (`ShownRecords::scoped`) is refused where a query of one of those batches finds the subject
// (`ListedTitles::keep_shown`, `HitLoads::found_in`: NCBI's scope gives that query, not the
// holder), not where only another batch's query does; and where a format of the run reads a
// subject's record by rank (`report_prep::refuse_scoped_records`), not for the pairwise report,
// the query-anchored formats, the Seq-align formats and the archive.
#[test]
fn a_record_of_some_query_batches_only_is_refused_where_its_batch_finds_the_subject() {
    use super::super::BlastpReport;
    use crate::report::pairwise::PairwiseView;
    let db = open("prot_v4");
    let mut first = BlastpHitList::new(10);
    first.update(BlastpHspList {
        oid: 0,
        query_index: 0,
        hsps: vec![test_hsp(0, 60)],
        best_evalue: 1e-5,
    });
    let mut hit_lists = vec![Some(first)];
    let listed = ListedSubjects::read(&db, &mut hit_lists, &mut []).unwrap();
    let titles = listed.read_titles(&db, &hit_lists, &[0]).unwrap();
    let subject = ParsedSubject::new(db.seqdb().defline_set(0).unwrap()).unwrap();
    let holder = crate::report::shown_bioseq::ShownBioseq {
        record: Arc::new(ParsedSubject::new(db.seqdb().defline_set(1).unwrap()).unwrap()),
        source: crate::seqdb::DbSequence::of_unrestricted(1),
    };
    // Reports 0 (scope 0) and 1 (scope 1, whose loads hold an entry).
    let loads = |found: &[(usize, usize)]| {
        HitLoads::with_copies_joined_after(1, 2, &[(1, 0)]).finding(found)
    };
    let kept = |records: &mut ShownRecords, holder_scope: u32, loads: &HitLoads| {
        let own = (Some(1 - holder_scope), None);
        let mut others = vec![own];
        titles.keep_shown(
            records,
            (0, &subject),
            Some((Some(holder_scope), Some(holder.clone()))),
            &mut others,
            loads,
        )
    };
    let refusal = "in a query batch that has a query with the subject's Seq-align id";
    // The holder's record in the first batch's scope; a query of the second finds the subject.
    let mut records = ShownRecords::default();
    kept(&mut records, 0, &loads(&[(1, 0)])).unwrap();
    assert_eq!(records.scoped, [(0, vec![0], holder.clone())]);
    // A query of the holder's batch finds it.
    let error = kept(&mut ShownRecords::default(), 0, &loads(&[(0, 0)])).unwrap_err();
    assert!(format!("{error:#}").contains(refusal), "{error:#}");
    let error = kept(&mut ShownRecords::default(), 1, &loads(&[(1, 0)])).unwrap_err();
    assert!(format!("{error:#}").contains(refusal), "{error:#}");
    // The kept record: the pairwise report and the query-anchored formats read it by query.
    let pairwise = [
        BlastpReport::Pairwise(PairwiseView::Pairwise),
        BlastpReport::Pairwise(PairwiseView::QueryAnchored {
            identity: true,
            anchored: false,
        }),
    ];
    let refuse = |plans: &[BlastpReport]| {
        super::super::report_prep::refuse_scoped_records(&titles, &records, plans, "BLASTP")
    };
    refuse(&pairwise).unwrap();
    refuse(&[]).unwrap();
    // So do the tables of ids, titles and lengths (line DBID hlb step 2c).
    let custom = |outfmt: &str| {
        BlastpReport::CustomTabular(
            crate::algorithm::blastp::tabular::custom_tabular_spec(
                outfmt,
                crate::algorithm::blastp::args::BlastpApp::Blastp,
            )
            .unwrap(),
        )
    };
    refuse(&[
        BlastpReport::Text(crate::report::outfmt6::OutputFormat::Tabular),
        custom("10 sseqid stitle slen staxids"),
    ])
    .unwrap();
    // The taxonomy names and the organism report read the batch holder's (line DBID hlb 2c-tax).
    refuse(&[
        custom("6 sseqid sscinames scomnames sblastnames sskingdoms"),
        custom("18"),
    ])
    .unwrap();
    assert!(refuse(&[custom("6 sseqid sscinames"), BlastpReport::Xml]).is_err());
    let error = refuse(&[
        BlastpReport::Pairwise(PairwiseView::Pairwise),
        BlastpReport::Xml,
    ])
    .unwrap_err();
    assert!(
        format!("{error:#}").contains("the reports of some query batches only write the record"),
        "{error:#}"
    );
    // The Seq-align formats and the archive write the subject's own ids (line DBID hlb 2c-sa).
    use crate::report::serial::SerialFormat;
    refuse(&[
        BlastpReport::Pairwise(PairwiseView::Pairwise),
        BlastpReport::Seqalign(SerialFormat::AsnText),
        BlastpReport::Seqalign(SerialFormat::AsnBinary),
        BlastpReport::Seqalign(SerialFormat::Json),
        BlastpReport::Archive,
    ])
    .unwrap();
    assert!(refuse(&[BlastpReport::Archive, BlastpReport::Xml]).is_err());
    // A call without such records.
    let none = ShownRecords::default();
    super::super::report_prep::refuse_scoped_records(
        &titles,
        &none,
        &[BlastpReport::Xml],
        "BLASTP",
    )
    .unwrap();
}

// EXPERIMENT (LOSAT_X_BPQBLOCK): the block calls' record (`BlockRecord`) reads what the calls since
// the last block's start wrote over what those before wrote; a return to that start drops the
// former and keeps the latter, as a copy taken at the start would hold.
#[test]
fn a_block_record_returns_to_its_last_mark() {
    let mut record = BlockRecord::<u8>::default();
    record.insert(1, 10);
    record.insert(2, 20);
    let first = record.mark();
    record.insert(2, 21);
    record.insert(3, 30);
    assert_eq!(
        (record.get(1), record.get(2), record.get(3)),
        (Some(10), Some(21), Some(30))
    );
    record.restore(first);
    assert_eq!(
        (record.get(1), record.get(2), record.get(3)),
        (Some(10), Some(20), None)
    );
    record.insert(3, 31);
    let second = record.mark();
    assert_eq!(second, first + 1);
    record.insert(1, 11);
    record.restore(second);
    assert_eq!(
        (record.get(1), record.get(2), record.get(3)),
        (Some(10), Some(20), Some(31))
    );
}

// EXPERIMENT (LOSAT_X_BPQBLOCK): a run handed over by its blocks (`x_hand_over`) starts again from
// the mark before its first block, whatever number of blocks marked the records since.
#[test]
fn a_restarted_run_knows_no_block_calls() {
    use crate::report::query_bioseq::ScopeFinds;
    let database = open("prot_mv");
    let found = ScopeFinds {
        generated: true,
        ..ScopeFinds::default()
    };
    let start = database.run_start();
    for ordinal in 0..3 {
        database.run_mark();
        assert!(database.finds_after_calls(ordinal, found).generated);
    }
    let later = |ordinal| database.finds_after_calls(ordinal, ScopeFinds::default());
    assert!((0..3).all(|ordinal| later(ordinal).generated));
    database.restart_run(start);
    assert!((0..3).all(|ordinal| !later(ordinal).generated));
}

// Line DBID hlb 2c, review rv2c B1: a subject for which the reports of one query batch write a
// holder's record (`ShownRecords::scoped`) and those of the next load its own record has its own
// record's taxonomy for the tables (`ListedTitles::tabular_taxonomy`), which the rows of the
// second batch write (NCBI's scope of that batch loads the subject's own Bioseq), though the
// call's answer of every batch's loads (`HitLoads::loaded`) does not load it; none where only the
// holder's batch reports it (its rows read the holder's, `tabular::holder_values`).
#[test]
fn a_split_subjects_own_record_gives_the_tables_its_taxonomy_where_its_batch_loads_it() {
    use crate::report::tabular::TabularTaxonomy;
    let db = open("prot_v4");
    let list = |query_index: u32| {
        let mut list = BlastpHitList::new(10);
        list.update(BlastpHspList {
            oid: 0,
            query_index,
            hsps: vec![test_hsp(0, 60)],
            best_evalue: 1e-5,
        });
        Some(list)
    };
    let own = ParsedSubject::new(db.seqdb().defline_set(0).unwrap()).unwrap();
    let source = crate::seqdb::DbSequence::of_unrestricted(1);
    let holder = crate::report::shown_bioseq::ShownBioseq {
        record: Arc::new(ParsedSubject::new(db.seqdb().defline_set(1).unwrap()).unwrap()),
        source,
    };
    let scoped = [(0, vec![0], holder)];
    let loads = HitLoads::writing_holder_then_own(0, source, 1, &own);
    let expected = TabularTaxonomy::of_deflines(own.deflines());
    assert_ne!(expected, TabularTaxonomy::default());
    let taxonomy =
        |hit_lists: &mut Vec<Option<BlastpHitList>>,
         scoped: &[(usize, Vec<u32>, crate::report::shown_bioseq::ShownBioseq)]| {
            let listed = ListedSubjects::read(&db, hit_lists, &mut []).unwrap();
            let titles = listed.read_titles(&db, hit_lists, &[0, 1]).unwrap();
            titles
                .tabular_taxonomy(&db, hit_lists, (&loads, scoped))
                .unwrap()
        };
    // Both batches report the subject: the second's rows write its own record's taxids.
    assert_eq!(taxonomy(&mut vec![list(0), list(1)], &scoped), [expected]);
    // The call's answer alone (no scoped record) leaves the rank empty.
    assert_eq!(
        taxonomy(&mut vec![list(0), list(1)], &[]),
        [TabularTaxonomy::default()]
    );
    // Only the holder's batch reports it.
    assert_eq!(
        taxonomy(&mut vec![list(0), None], &scoped),
        [TabularTaxonomy::default()]
    );
}

// The readers of a call's titles list the distinct subjects of each batch, in the order of their
// first reads, for the batches' prefetches (`BatchSeqAligns::subjects`), which `title_posts`
// checks against the final hit lists in a debug build: a subject of a batch before is listed again,
// one of a query before in the batch is not, and a batch without a hit lists none.
#[test]
fn the_title_readers_list_each_batchs_distinct_subjects() {
    let db = open("prot_v4");
    let list = |query_index: u32, oids: &[u32]| {
        let mut list = BlastpHitList::new(10);
        for &oid in oids {
            list.update(BlastpHspList {
                oid,
                query_index,
                hsps: vec![test_hsp(0, 60)],
                best_evalue: 1e-5,
            });
        }
        (!oids.is_empty()).then_some(list)
    };
    let mut hit_lists = vec![
        list(0, &[1, 0]),
        list(1, &[0]),
        list(2, &[]),
        list(3, &[0]),
        list(4, &[0, 1]),
    ];
    let listed = ListedSubjects::read(&db, &mut hit_lists, &mut []).unwrap();
    let batches = [0..2, 2..3, 3..5];
    let starts: Vec<usize> = batches.iter().map(|batch| batch.start).collect();
    let expected: Vec<Vec<u32>> = [0..2, 3..5]
        .map(|batch| {
            let reads = listed.header_reads(&hit_lists[batch]);
            shared::BatchSubjects::of(reads).listed().to_vec()
        })
        .to_vec();
    assert_eq!([expected[0].len(), expected[1].len()], [2, 2]);
    for titles in [
        listed.read_titles(&db, &hit_lists, &starts).unwrap(),
        listed.x_read_titles_lean(&db, &hit_lists, &starts).unwrap(),
    ] {
        assert_eq!(titles.seq_aligns.subjects, expected);
        let batches = batches.iter().map(|batch| (batch, None));
        let posts = titles
            .title_posts(
                &db,
                (&hit_lists, &[]),
                batches,
                (shared::TitleReads::Prefetched, false),
                None,
                None,
                &|_, _| true,
            )
            .unwrap();
        assert!(posts.is_empty());
    }
}

/// The final hit lists of a call by query, each of the subjects `(ordinal id, score)`, one HSP
/// each.
fn scored_hit_lists(queries: &[&[(u32, i32)]]) -> Vec<Option<BlastpHitList>> {
    let mut lists = Vec::new();
    for (query_index, subjects) in (0u32..).zip(queries) {
        let mut list = BlastpHitList::new(10);
        for &(oid, score) in *subjects {
            list.update(BlastpHspList {
                oid,
                query_index,
                hsps: vec![test_hsp(0, score)],
                best_evalue: 1e-5,
            });
        }
        lists.push(Some(list));
    }
    lists
}

/// Both readers' titles of the call of `queries` (`scored_hit_lists`), whose batches are `batches`:
/// checks the subjects they list for each batch's prefetch (`subjects`), then, in the lists that
/// the subjects without a Seq-align left, those of `title_posts` (its debug assertion) and the
/// reads of each batch (`reads`).
fn check_seq_aligns(
    queries: &[&[(u32, i32)]],
    batches: &[std::ops::Range<usize>],
    subjects: &[&[u32]],
    reads: &[&[u32]],
) {
    let db = open("prot_v4");
    let mut hit_lists = scored_hit_lists(queries);
    let listed = ListedSubjects::read(&db, &mut hit_lists, &mut []).unwrap();
    let starts: Vec<usize> = batches.iter().map(|batch| batch.start).collect();
    let both = [
        listed.read_titles(&db, &hit_lists, &starts).unwrap(),
        listed.x_read_titles_lean(&db, &hit_lists, &starts).unwrap(),
    ];
    for mut titles in both {
        let mut hit_lists = hit_lists.clone();
        ListedTitles::seqalign_order(Some(&mut titles), &mut hit_lists);
        assert_eq!(titles.seq_aligns.subjects, subjects);
        let spans = batches.iter().map(|batch| (batch, None));
        let posts = titles
            .title_posts(
                &db,
                (&hit_lists, &[]),
                spans,
                (shared::TitleReads::Prefetched, false),
                None,
                None,
                &|_, _| true,
            )
            .unwrap();
        assert!(posts.is_empty());
        // A run that ends in the call's first batch, whose later batches were walked or not (a held
        // refusal, `ParsedSubjects::hold`): no later call reads what its loads leave.
        let reached = batches.iter().take(1).map(|batch| (batch, None));
        let prefetched = (shared::TitleReads::Prefetched, true);
        let posts = titles.title_posts(
            &db,
            (&hit_lists, &[]),
            reached,
            prefetched,
            None,
            None,
            &|_, _| true,
        );
        assert!(posts.unwrap().is_empty());
        for (batch, reads) in batches.iter().zip(reads) {
            assert_eq!(titles.seq_align_reads(&hit_lists, batch.clone()), *reads);
        }
    }
}

// PR #2201, review r21 F1, F2: a subject whose HSPs all have score 0 (a very large `-evalue`) is
// read and gets no Seq-align, so its batch's prefetch does not load it, unless a later query of the
// batch has a Seq-align of it; its read stays in its place among those of the batch's Seq-aligns,
// although it left the final lists.
#[test]
fn a_subject_with_score_0_alone_is_read_and_not_prefetched() {
    check_seq_aligns(
        &[
            &[(1, 0), (0, 60), (2, 0)],
            &[(1, 60)],
            &[(1, 0)],
            &[(2, 0)],
            &[(1, 0), (2, 60)],
        ],
        &[0..3, 3..5],
        &[&[0, 1], &[2]],
        &[&[1, 0, 2, 1, 1], &[2, 1, 2]],
    );
}

// PR #2201, review r21 F4: a batch of as many subjects as NCBI's cache of released blobs keeps
// leaves nothing of the batches before it in the model, so they are not listed; the small batch
// after it is.
#[test]
fn a_batch_that_fills_the_blob_cache_drops_the_lists_before_it() {
    let all: Vec<u32> = (0..10).collect();
    assert_eq!(all.len(), crate::seqdb::RELEASED_BLOBS);
    let scored: Vec<(u32, i32)> = all.iter().map(|&oid| (oid, 60)).collect();
    check_seq_aligns(
        &[&[(0, 60)], &scored, &[(3, 0), (4, 60)]],
        &[0..1, 1..2, 2..3],
        &[&all, &[4]],
        &[&[0], &all, &[3, 4]],
    );
    // One of score 0 among the ten: the batch does not fill the cache.
    let mut nine = scored.clone();
    nine[9].1 = 0;
    check_seq_aligns(
        &[&[(0, 60)], &nine, &[(4, 60)]],
        &[0..1, 1..2, 2..3],
        &[&[0], &all[..9], &[4]],
        &[&[0], &all, &[4]],
    );
}

// Line DBID hlb step 2c: the tables of a batch's queries read the ids of the holder that the
// reports of that batch only write for a subject (`report_prep::HeldLetters::batch_holder`), so
// one whose ids LOSAT cannot write as NCBI is refused before any format is written, with a rank's
// own refusal of the subject (`ListedTitles::tabular_subject_ids`), where a table reads the
// subject; a holder whose ids LOSAT writes changes none of the ranks' ids.
#[test]
fn a_batch_holder_whose_tabular_ids_throw_is_refused_as_a_ranks_own() {
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::model::{ObjectId, ParsedSeqId};
    let db = open("prot_v4");
    let mut first = BlastpHitList::new(10);
    first.update(BlastpHspList {
        oid: 0,
        query_index: 0,
        hsps: vec![test_hsp(0, 60)],
        best_evalue: 1e-5,
    });
    let mut hit_lists = vec![Some(first)];
    let listed = ListedSubjects::read(&db, &mut hit_lists, &mut []).unwrap();
    let titles = listed.read_titles(&db, &hit_lists, &[0]).unwrap();
    let holder = |record: ParsedSubject| crate::report::shown_bioseq::ShownBioseq {
        record: Arc::new(record),
        source: crate::seqdb::DbSequence::of_unrestricted(1),
    };
    // A source that LOSAT refuses refuses the first word of the title made from it, the id.
    let failed = ParsedSubject::new(DeflineSet {
        deflines: vec![BlastDefline {
            ids: vec![ParsedSeqId::Local(ObjectId::Str(b"Subject_1".to_vec()))],
            taxid: Some(9606),
            ..BlastDefline::default()
        }],
        utf8: false,
    })
    .unwrap()
    .with_source(true, |_| {
        crate::report::defline::SourceTaxname::Refused("a failed lookup")
    });
    let thrown = [(0, vec![1], holder(failed))];
    let error = titles
        .tabular_subject_ids(&hit_lists, true, &thrown)
        .unwrap_err();
    let own = crate::algorithm::common::database::parsed_refusal(
        crate::seqdb::Oid::of_unrestricted(0),
        "has a failed lookup",
        "BLASTP",
    );
    assert_eq!(format!("{error:#}"), format!("{own:#}"));
    let ids = titles.tabular_subject_ids(&hit_lists, true, &[]).unwrap();
    assert_eq!(
        titles
            .tabular_subject_ids(&hit_lists, false, &thrown)
            .unwrap(),
        titles.tabular_subject_ids(&hit_lists, false, &[]).unwrap()
    );
    let written = [(
        0,
        vec![1],
        holder(ParsedSubject::new(db.seqdb().defline_set(1).unwrap()).unwrap()),
    )];
    assert_eq!(
        titles
            .tabular_subject_ids(&hit_lists, true, &written)
            .unwrap(),
        ids
    );
}
