//! Damaged copies of the ASN.1 and XML files that the programs read: PSSMs, BLAST archives, search
//! strategies, Seq-entries, mask files and binary definition lines. Each file is cut at many
//! lengths and damaged in rounds drawn from a fixed seed (`cases_of`, `seqdb/damaged_files_tests.rs`),
//! then read by the functions that the fuzz targets call (the `exercise_tests.rs` of each reader's
//! module). Any result but a panic or a hang is accepted. A panic is caught and named with its file
//! and case, and a test fails listing them all. Each file must open intact and read the same each
//! time, and must have a round of damage other than a cut whose copy still opens and reads
//! differently, so that the damage reaches the values read.
//!
//! No NCBI counterpart: tests of LOSAT's own code.

use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::Path;

use super::exercise_tests::{read_values, ROOTS};
use super::table::named;
use crate::read_trace_tests::Trace;
use crate::seqdb::damaged_files_tests::{cases_of, Damage, Rng};
use crate::seqdb::exercise_tests::header_records;

#[path = "../../../../tests/windows_text_mode_support/mod.rs"]
mod windows_text_mode_support;

/// The most cuts of a file, and its seeded rounds of damage: `ROUNDS`, then more until one gives a
/// copy that still opens and reads differently, at most `MOST_ROUNDS` in all. Most bytes of an XML
/// file are markup, whose damage a reader refuses: few rounds change a value alone.
const CUTS: usize = 48;
const ROUNDS: usize = 200;
const MOST_ROUNDS: usize = 4000;

/// Reads damaged copies of each file of `files` (a path under `LOSAT/tests` and the number that
/// `read` takes with it).
fn sweep(files: &[(&str, u8)], read: impl Fn(u8, &[u8], &mut Trace)) {
    let mut problems = Vec::new();
    for &(file, number) in files {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests")
            .join(file);
        let intact = std::fs::read(&path).unwrap_or_else(|error| panic!("{file}: {error}"));
        sweep_input(file, number, &intact, &read, &mut problems);
    }
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}

/// Reads damaged copies of `intact`, the input `name`, and adds what is wrong to `problems`.
fn sweep_input(
    name: &str,
    number: u8,
    intact: &[u8],
    read: &impl Fn(u8, &[u8], &mut Trace),
    problems: &mut Vec<String>,
) {
    let outcome = |bytes: &[u8]| {
        let mut trace = Trace::default();
        catch_unwind(AssertUnwindSafe(|| read(number, bytes, &mut trace))).map(|()| trace.finish())
    };
    let first = outcome(intact).expect("the intact input reads");
    assert!(first.0 > 0, "{name} ({number}): the intact input must open");
    // An address or a random order in the digest would make every case look changed.
    let again = outcome(intact).expect("the intact input reads");
    assert_eq!(again, first, "{name} ({number}): two readings differ");
    let mut changed = 0;
    let mut rng = Rng::seeded(&format!("{name}/{number}"));
    for case in cases_of(intact, &mut rng, CUTS, MOST_ROUNDS) {
        if changed > 0 && case.round.is_some_and(|(round, _)| round >= ROUNDS) {
            break;
        }
        match outcome(&case.bytes) {
            // The cuts do not count: one between two objects reads differently by what it lacks.
            Ok((opened, digest)) => {
                let cut = matches!(case.round, None | Some((_, Damage::Cut)));
                changed += usize::from(!cut && opened >= first.0 && digest != first.1);
            }
            Err(_) => problems.push(format!("{name} ({number}): {} panicked", case.describe())),
        }
    }
    if changed == 0 {
        problems.push(format!(
            "{name} ({number}): no seeded damage of an input that still opens changed what is read"
        ));
    }
    // Nor may a damaged copy leave something behind that changes a later reading.
    if outcome(intact).ok() != Some(first) {
        problems.push(format!(
            "{name} ({number}): the intact input reads differently after its damaged copies"
        ));
    }
}

/// The number of a root type (`ROOTS`).
fn root(ty: u16) -> u8 {
    ROOTS.iter().position(|&root| root == ty).unwrap() as u8
}

#[test]
fn damaged_documents_never_panic() {
    let archive = root(named::BLAST4_ARCHIVE);
    sweep(
        &[
            ("blast_formatter/in/bn.asn", archive),
            ("fixtures/asn1/bioseq.asn", root(named::BIOSEQ)),
        ],
        |root, bytes, trace| read_values(0, root, bytes, trace),
    );
    sweep(
        &[
            ("fixtures/archive_read/blastn_multi.bin", archive),
            ("fixtures/asn1/bioseq.asnb", root(named::BIOSEQ)),
            (
                "fixtures/pssm/ps9_ber_base.asnb",
                root(named::PSSMWITHPARAMETERS),
            ),
            ("seqdb/db/prot_v4.phr", root(named::BLAST_DEF_LINE_SET)),
        ],
        |root, bytes, trace| read_values(1, root, bytes, trace),
    );
    sweep(
        &[(
            "fixtures/pssm/ps9_xml_dl_ctrl.xml",
            root(named::PSSMWITHPARAMETERS),
        )],
        |root, bytes, trace| read_values(2, root, bytes, trace),
    );
}

#[test]
fn damaged_pssm_files_never_panic() {
    use crate::algorithm::pssm_search::exercise_tests::{read_in_pssm_file, read_profile_file};
    sweep(
        &[
            ("fixtures/pssm/d3c_v_pop_null_one.asn", 0),
            ("fixtures/pssm/ps9_ber_base.asnb", 0),
            ("fixtures/pssm/ps9_xml_dl_ctrl.xml", 0),
        ],
        |_, bytes, trace| read_in_pssm_file(bytes, trace),
    );
    sweep(
        &[
            ("fixtures/makeprofiledb/in/c1.smp", 0),
            ("fixtures/makeprofiledb/in/c1.smp.bin", 0),
        ],
        |_, bytes, trace| read_profile_file(bytes, trace),
    );
}

/// One archive in each format of `blast_formatter::exercise_tests::FORMATS`, each with its subject
/// sequences in it: a database that an archive names is not found from the tests' directory.
/// On Windows LOSAT reads a binary archive only up to its first Ctrl-Z and refuses it, as NCBI does
/// (`windows_text_mode_support`): there the test takes the text file of the same archive.
#[test]
fn damaged_archives_never_panic() {
    let binary = include_bytes!("../../../../tests/blast_formatter/in/bn.asnb");
    let bn = if windows_text_mode_support::refused_on_this_platform(binary) {
        "blast_formatter/in/bn.asn"
    } else {
        "blast_formatter/in/bn.asnb"
    };
    sweep(
        &[
            (bn, 0),
            ("blast_formatter/in/loc_qloc_subj.asn", 1),
            (bn, 2),
            ("blast_formatter/in/c_n_4na.asn", 3),
            ("blast_formatter/in/bn.asn", 4),
            ("blast_formatter/in/loc_qloc_subj.asn", 5),
        ],
        crate::blast_formatter::exercise_tests::format_archive_as,
    );
    sweep(
        &[
            ("fixtures/rpsbproc/arch/one.asn", 0),
            ("fixtures/rpsbproc/arch/one.xml", 0),
        ],
        |_, bytes, trace| crate::rpsbproc::exercise_tests::read_archives(bytes, trace),
    );
}

/// One strategy for each program of `api::exercise_tests::PROGRAMS`.
#[test]
fn damaged_strategies_never_panic() {
    sweep(
        &[
            ("fixtures/strategy/import/ss/blastn.sub.ss", 0),
            ("fixtures/strategy/import/ss/blastp.sub.ss", 1),
            ("fixtures/strategy/import/ss/blastx.sub.ss", 2),
            ("fixtures/strategy/import/ss/tblastn.sub.ss", 3),
            ("fixtures/strategy/import/ss/tblastx.sub.ss", 4),
        ],
        crate::api::exercise_tests::read_strategy_file,
    );
}

#[test]
fn damaged_makeblastdb_asn1_inputs_never_panic() {
    sweep(
        &[
            ("fixtures/asn1/nucprot.asn", 0),
            ("fixtures/asn1/titles.asn", 0),
            // The line of a `CFastaReader` object, binary definition lines, and a delta sequence of
            // literals.
            ("fixtures/asn1/makeblastdb/in/fr_hist.asn", 0),
            ("fixtures/asn1/makeblastdb/in/valid_binhdr.asn", 0),
            ("fixtures/asn1/makeblastdb/in/delta_ok.asn", 0),
            ("fixtures/asn1/nucprot.asnb", 1),
            ("fixtures/asn1/titles.asnb", 1),
            ("seqdb/mask_parse/b_bad_chars_two_objects.asnb", 2),
        ],
        crate::writedb::exercise_tests::read_makeblastdb_input,
    );
}

/// An entry whose location does not parse (NCBI's 1204.6) leaves the run's diagnostic stream failed,
/// after which the posts are their headers alone. The next input is another run's: its post has
/// its text.
#[test]
fn a_makeblastdb_input_does_not_change_the_reading_of_the_next() {
    let read = |name: &str| {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/asn1/makeblastdb/in")
            .join(name);
        let mut trace = Trace::default();
        crate::writedb::exercise_tests::read_makeblastdb_input(
            0,
            &std::fs::read(path).unwrap(),
            &mut trace,
        );
        trace.finish()
    };
    let alone = read("d3c5_segset_master_unknown.asn");
    read("d3c5_muted_then_segset_unknown.asn");
    assert_eq!(read("d3c5_segset_master_unknown.asn"), alone);
}

#[test]
fn damaged_definition_lines_never_panic() {
    let mut problems = Vec::new();
    for (name, protein) in [("prot_v4", true), ("nucl_v4", false)] {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/seqdb/db")
            .join(name);
        let records = header_records(&path, protein);
        assert!(!records.is_empty(), "{name} has no record");
        for (number, record) in records.iter().enumerate() {
            sweep_input(
                &format!("{name} record {number}"),
                0,
                record,
                &|_, bytes: &[u8], trace: &mut Trace| {
                    crate::seqid::exercise_tests::read_deflines(bytes, trace)
                },
                &mut problems,
            );
        }
    }
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}
