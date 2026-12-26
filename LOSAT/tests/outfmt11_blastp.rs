//! `blastp -outfmt 11` (the BLAST archive) against the bytes that NCBI BLAST+ 2.17.0 `blastp
//! -num_threads 1` writes, for the cases that need an environment variable, standard input or a
//! failing run (the searches without them are the `sa.arch.bp.*` rows of `outfmt0_manifest.tsv`
//! and the `db.sa.arch.bp.*` rows of `db_search_manifest/blastp.tsv`): `BATCH_SIZE` (one archive per
//! query batch, `EffectiveSearchSpace` per batch, an unsearched batch repeating the last value), a
//! reader error in the second batch (the archive of the first batch, then an error archive, rc 1),
//! `ARCHIVE_FORMAT` (`bin...` in any case: ASN.1 binary; `xml`: NCBI's XML archive; any other value
//! that is not empty: nothing is written, rc 0), `-outfmt "11 qseqid"` (the specification is ignored), the errors
//! NCBI turns into an error archive (a `-subject` or `-query` file that does not exist, with
//! `-subject` and with `-db`; `-query_loc` and `-subject_loc` past the end; an option error inside
//! `Run`: `-ungapped` with composition-based statistics), a query that has no letters at all, a run
//! that ends with messages no archive carried (an empty pipe as the query with `-max_target_seqs
//! 1`: an error archive without an error, rc 0) and an empty query file (`Query is Empty!`,
//! nothing written, rc 0), and the `-parse_deflines` runs of line RG-KB item 12i-d3 (`na_*`): a
//! `-subject` record whose Seq-id is a `pir` or `prf` accession alone, which NCBI's scope finds as
//! a record before it that holds that name alone (`gb||AB12`) or not, by the Seq-ids of the run's
//! `-subject` records and of the queries of its first batch. The runs of that kind that LOSAT still
//! refuses keep NCBI's bytes in `tests/fixtures/outfmt11/na_<case>.out` (`KEPT_REFUSALS`).
//!
//! Frozen bytes: `tests/fixtures/outfmt11/bp_<case>.out` and `.err`, written by NCBI's `blastp
//! -num_threads 1 <args> -outfmt 11` run from `LOSAT/` with the case's environment
//! (S/of8/scripts/freeze_outfmt11_bp_tests.sh of the line OF8 records; the `na_*` cases: three
//! equal runs of NCBI BLAST+ 2.17.0 on ws, line RG-KB item 12i-d3, 2026-12-23 and 2026-12-24).
//! Every case runs at 1, 4, 8 and 16 threads and, with the query-block search forced
//! (`LOSAT_X_BPQBLOCK=1`, a block of one batch), must give the same bytes: the archive of each
//! batch is the same document in or out of a block, and the run-level state (the last
//! `EffectiveSearchSpace` and the saved messages) is the run's.
//! A database that does not exist (rc 2) carries the search path in its message, which depends
//! on where the test runs: only the structure is compared.

use std::path::PathBuf;
use std::process::{Command, Output};

mod reach_support;

const BIN: &str = env!("CARGO_BIN_EXE_losat");
const INPUTS: &str = "tests/fasta/outfmt11";

fn engine() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn frozen(name: &str, ext: &str) -> Vec<u8> {
    crate::outfmt11_blastx::expected_losat_bytes(
        std::fs::read(
            engine()
                .join("tests/fixtures/outfmt11")
                .join(format!("bp_{name}.{ext}")),
        )
        .unwrap_or_default(),
    )
}

fn input(name: &str) -> String {
    format!("{INPUTS}/{name}")
}

/// One run of `losat blastp` from `LOSAT/` in a clean environment plus `env`.
fn run(env: &[(&str, &str)], args: &[&str], threads: &str) -> Output {
    run_program("blastp", env, args, threads)
}

/// `run` of the search program `program`.
fn run_program(program: &str, env: &[(&str, &str)], args: &[&str], threads: &str) -> Output {
    let mut command = Command::new(BIN);
    command.current_dir(engine()).arg(program).args(args);
    command.args(["-num_threads", threads]);
    for (name, _) in std::env::vars() {
        if name.starts_with("LOSAT_X_")
            || matches!(
                name.as_str(),
                "ARCHIVE_FORMAT" | "BATCH_SIZE" | "CHUNK_SIZE"
            )
        {
            command.env_remove(name);
        }
    }
    for (name, value) in env {
        command.env(name, value);
    }
    command.output().expect("run losat")
}

/// A case: the frozen NCBI bytes of `name`, the run's environment and arguments, the exit status.
struct Case {
    name: &'static str,
    env: &'static [(&'static str, &'static str)],
    /// Files by name in `tests/fasta/outfmt11`; `subject` may be a name that does not exist.
    query: &'static str,
    subject: &'static str,
    /// Arguments after `-query` and `-subject`.
    extra: &'static [&'static str],
    outfmt: &'static str,
    rc: i32,
}

const BATCH: (&str, &str) = ("BATCH_SIZE", "150");
const BIN_FORMAT: (&str, &str) = ("ARCHIVE_FORMAT", "bin");
const XML_FORMAT: (&str, &str) = ("ARCHIVE_FORMAT", "xml");

const fn case(
    name: &'static str,
    env: &'static [(&'static str, &'static str)],
    query: &'static str,
    extra: &'static [&'static str],
    rc: i32,
) -> Case {
    Case {
        name,
        env,
        query,
        subject: "arch_bp_s.faa",
        extra,
        outfmt: "11",
        rc,
    }
}

const PARSE_DEFLINES: &[&str] = &["-parse_deflines"];
const BATCH_OF_ONE: (&str, &str) = ("BATCH_SIZE", "20");
const BATCH_OF_TWO: (&str, &str) = ("BATCH_SIZE", "40");
const BATCH_OF_THREE: (&str, &str) = ("BATCH_SIZE", "60");

/// A `-parse_deflines` run of line RG-KB item 12i-d3 (`na_*` inputs): `-subject` records that hold
/// `pir|AB12|` or `prf|AB12|` after a record that holds the name alone `gb||AB12`, whose archive
/// lists that record or the `pir` record itself by the Seq-ids that the run's `-subject` records
/// and the queries of its first batch hold (`report::db_subject::archive_listed`), at every batch.
/// `BATCH_OF_ONE` reads each 26-letter query as a batch of its own, `BATCH_OF_TWO` two queries
/// (52 letters) and `BATCH_OF_THREE` three (78) to a batch.
const fn name_alone(
    name: &'static str,
    env: &'static [(&'static str, &'static str)],
    query: &'static str,
    subject: &'static str,
) -> Case {
    Case {
        subject,
        ..case(name, env, query, PARSE_DEFLINES, 0)
    }
}

const CASES: &[Case] = &[
    case("default_sub_xml", &[XML_FORMAT], "arch_bp_q.faa", &[], 0),
    case("batches_sub", &[BATCH], "arch_bp_batches.faa", &[], 0),
    case(
        "batches_sub_bin",
        &[BIN_FORMAT, BATCH],
        "arch_bp_batches.faa",
        &[],
        0,
    ),
    case(
        "warn_sub",
        &[("BATCH_SIZE", "60")],
        "arch_bp_warn.faa",
        &["-max_target_seqs", "2"],
        0,
    ),
    case("bad_sub", &[BATCH], "arch_bp_bad.faa", &[], 1),
    case(
        "bad_sub_bin",
        &[BIN_FORMAT, BATCH],
        "arch_bp_bad.faa",
        &[],
        1,
    ),
    case(
        "invbatch_sub",
        &[("BATCH_SIZE", "40")],
        "arch_bp_invbatch.faa",
        &[],
        0,
    ),
    case(
        "env_bin_upper",
        &[("ARCHIVE_FORMAT", "BIN")],
        "arch_bp_q.faa",
        &[],
        0,
    ),
    case(
        "env_binary",
        &[("ARCHIVE_FORMAT", "binary")],
        "arch_bp_q.faa",
        &[],
        0,
    ),
    case(
        "env_empty",
        &[("ARCHIVE_FORMAT", "")],
        "arch_bp_q.faa",
        &[],
        0,
    ),
    Case {
        outfmt: "11 qseqid",
        ..case("spec", &[], "arch_bp_q.faa", &[], 0)
    },
    Case {
        subject: "does_not_exist.fa",
        ..case("nosubject", &[], "arch_bp_q.faa", &[], 1)
    },
    case("noquery_sub", &[], "no_such_query.faa", &[], 1),
    case("empty_query", &[], "arch_bp_empty.faa", &[], 0),
    case("emptyonly", &[], "arch_bp_emptyonly.faa", &[], 3),
    case(
        "qloc_past",
        &[],
        "arch_bp_q.faa",
        &["-query_loc", "500-600"],
        3,
    ),
    case(
        "qloc_rev",
        &[],
        "arch_bp_q.faa",
        &["-query_loc", "50-10"],
        3,
    ),
    case(
        "sloc_past",
        &[],
        "arch_bp_q.faa",
        &["-subject_loc", "500-600"],
        1,
    ),
    case(
        "errcbs",
        &[],
        "arch_bp_q.faa",
        &["-ungapped", "-num_descriptions", "5"],
        1,
    ),
    case(
        "env_foo",
        &[("ARCHIVE_FORMAT", "foo")],
        "arch_bp_q.faa",
        &[],
        0,
    ),
    case(
        "env_spbin",
        &[("ARCHIVE_FORMAT", " bin")],
        "arch_bp_q.faa",
        &[],
        0,
    ),
    case(
        "env_asn",
        &[("ARCHIVE_FORMAT", "asn")],
        "arch_bp_q.faa",
        &[],
        0,
    ),
    case(
        "env_text",
        &[("ARCHIVE_FORMAT", "text")],
        "arch_bp_q.faa",
        &[],
        0,
    ),
    // The record of the name alone twice (no Seq-id of the run holds an `AB` accession in the
    // GenBank tree), also for `prf`, a third record of another prefix (`gb|CD34|`), a packed
    // accession of another tree (`tpg|AB34|`) or of the GenBank tree (`gb|AB345678|`), two
    // queries of two batches, and a query `gb|AB34|NAMEX` after the first batch: the first of the
    // second batch, of one query or of two (the first archive's find is listed at every batch).
    name_alone("na_q_s1", &[], "na_q.faa", "na_s1.faa"),
    name_alone("na_q_p1", &[], "na_q.faa", "na_p1.faa"),
    name_alone("na_q_s5c", &[], "na_q.faa", "na_s5c.faa"),
    name_alone("na_q_s5t", &[], "na_q.faa", "na_s5t.faa"),
    name_alone("na_q_s5p", &[], "na_q.faa", "na_s5p.faa"),
    name_alone("na_b20_q2_s1", &[BATCH_OF_ONE], "na_q2.faa", "na_s1.faa"),
    name_alone("na_b20_qqn_s1", &[BATCH_OF_ONE], "na_qqn.faa", "na_s1.faa"),
    name_alone(
        "na_b40_q2nq_s1",
        &[BATCH_OF_TWO],
        "na_q2nq.faa",
        "na_s1.faa",
    ),
    // The `pir` or `prf` record itself: a `-subject` record after or before it (with or without
    // hits) or a query of the first batch holds `gb|AB34|NAMEX` (`emb|` too, in any letter case),
    // also as the last query of a first batch of three, whose second archive lists it so too.
    name_alone("na_q_s3a", &[], "na_q.faa", "na_s3a.faa"),
    name_alone("na_q_s3b", &[], "na_q.faa", "na_s3b.faa"),
    name_alone("na_q_s3c", &[], "na_q.faa", "na_s3c.faa"),
    name_alone("na_q_s3d", &[], "na_q.faa", "na_s3d.faa"),
    name_alone("na_q_p3a", &[], "na_q.faa", "na_p3a.faa"),
    name_alone("na_q_s5e", &[], "na_q.faa", "na_s5e.faa"),
    name_alone("na_q_s5l", &[], "na_q.faa", "na_s5l.faa"),
    name_alone("na_qn_s1", &[], "na_qn.faa", "na_s1.faa"),
    name_alone("na_qn_s3a", &[], "na_qn.faa", "na_s3a.faa"),
    name_alone("na_qn_s3b", &[], "na_qn.faa", "na_s3b.faa"),
    name_alone("na_qn_s3c", &[], "na_qn.faa", "na_s3c.faa"),
    name_alone("na_qn_s3d", &[], "na_qn.faa", "na_s3d.faa"),
    name_alone("na_qn_p1", &[], "na_qn.faa", "na_p1.faa"),
    name_alone("na_b20_qnq_s1", &[BATCH_OF_ONE], "na_qnq.faa", "na_s1.faa"),
    name_alone(
        "na_b60_q2nq_s1",
        &[BATCH_OF_THREE],
        "na_q2nq.faa",
        "na_s1.faa",
    ),
];

/// The cases that the query-block search can take: more than one batch, no reader `stop`.
const MULTI_BATCH: &[&str] = &[
    "batches_sub",
    "batches_sub_bin",
    "warn_sub",
    "invbatch_sub",
    "na_b20_q2_s1",
    "na_b20_qqn_s1",
    "na_b40_q2nq_s1",
    "na_b20_qnq_s1",
    "na_b60_q2nq_s1",
];

fn check(case: &Case, extra_env: &[(&str, &str)], threads: &str) {
    let mut env: Vec<(&str, &str)> = case.env.to_vec();
    env.extend_from_slice(extra_env);
    let query = input(case.query);
    let subject = input(case.subject);
    let mut args = vec!["-query", &query, "-subject", &subject];
    args.extend_from_slice(case.extra);
    args.extend_from_slice(&["-outfmt", case.outfmt]);
    let output = run(&env, &args, threads);
    let label = format!("{} threads {threads} {extra_env:?}", case.name);
    assert_eq!(output.status.code(), Some(case.rc), "{label}: exit status");
    let want = frozen(case.name, "out");
    assert!(
        output.stdout == want,
        "{label}: stdout differs ({} bytes, NCBI wrote {}): {}",
        output.stdout.len(),
        want.len(),
        crate::outfmt11_blastx::first_difference(&output.stdout, &want)
    );
    assert_eq!(output.stderr, frozen(case.name, "err"), "{label}: stderr");
}

#[test]
fn archives_equal_ncbis_at_1_4_8_and_16_threads() {
    for case in CASES {
        for threads in ["1", "4", "8", "16"] {
            check(case, &[], threads);
        }
    }
}

/// The query-block search takes outfmt 11 (`LOSAT_X_BPQBLOCK`) and writes the same bytes: with a
/// block of one query letter, every batch is a block of its own (the reach rows of the run show
/// that the block search took the archive: `LOSAT_X_REACH`, `tests/reach_support`);
/// `LOSAT_X_BPQBLOCK=0` keeps the search of all queries.
#[test]
fn query_blocks_do_not_change_the_archives() {
    // Only these cases run more than one batch to a searched end: the others have one batch, or
    // stop or fail before a search, so the plan of blocks refuses them.
    for case in CASES.iter().filter(|case| MULTI_BATCH.contains(&case.name)) {
        for threads in ["1", "4", "8", "16"] {
            let reach = reach_support::Reach::new("outfmt11_bp");
            check(case, &[("LOSAT_X_BPQBLOCK", "1"), reach.var()], threads);
            let sides = reach.sides("LOSAT_X_BPQBLOCK");
            assert!(
                sides.0,
                "{} threads {threads}: LOSAT_X_BPQBLOCK did not take the block search: {sides:?}",
                case.name
            );
            check(case, &[("LOSAT_X_BPQBLOCK", "0")], threads);
        }
    }
}

/// A `-parse_deflines -outfmt 11` run of line RG-KB item 12i-d3 that LOSAT still refuses (exit
/// status 1, a message holding `words` and naming the program) where NCBI BLAST+ 2.17.0 writes
/// the archives frozen in `tests/fixtures/outfmt11/na_<name>.out` (its `-num_threads 1` run from
/// `LOSAT/` with `env`; standard error empty). Standard output holds NCBI's first `written`
/// archives (LOSAT's bytes of them): those of the batches before the one LOSAT refuses.
/// `ONE_SEQUENCE`: a query and a `-subject` record of one Seq-id, which another rule refuses at
/// the batch of that query (`b20_qqn_s3a`: the query of the second batch, after the first batch's
/// archive).
struct Kept {
    name: &'static str,
    program: &'static str,
    env: &'static [(&'static str, &'static str)],
    query: &'static str,
    subject: &'static str,
    /// Arguments after `-parse_deflines`.
    extra: &'static [&'static str],
    words: &'static str,
    /// How many of NCBI's archives LOSAT writes before its refusal: those of the batches before
    /// the batch that it refuses.
    written: usize,
}

const UNSURE_FIND: &str = "only by a name alone on the line of the Bioseq";
const ONE_SEQUENCE: &str = "a query and a subject record have the Seq-id";

const fn kept(
    name: &'static str,
    program: &'static str,
    env: &'static [(&'static str, &'static str)],
    query: &'static str,
    subject: &'static str,
    words: &'static str,
) -> Kept {
    Kept {
        name,
        program,
        env,
        query,
        subject,
        extra: &[],
        words,
        written: 0,
    }
}

const KEPT_REFUSALS: &[Kept] = &[
    kept(
        "qna_s1",
        "blastp",
        &[],
        "na_qna.faa",
        "na_s1.faa",
        ONE_SEQUENCE,
    ),
    Kept {
        written: 1,
        ..kept(
            "b20_qqn_s3a",
            "blastp",
            &[BATCH_OF_ONE],
            "na_qqn.faa",
            "na_s3a.faa",
            ONE_SEQUENCE,
        )
    },
];

/// A `-parse_deflines -outfmt 11` run of another program with the `-subject` records of `na_s1`
/// (line RG-KB item 12i-d3), whose archives equal NCBI BLAST+ 2.17.0's frozen in
/// `tests/fixtures/outfmt11/na_<name>.out` (three equal `-num_threads 1` runs from `LOSAT/` with
/// `env`; exit status 0, standard error empty).
struct Listed {
    name: &'static str,
    program: &'static str,
    env: &'static [(&'static str, &'static str)],
    query: &'static str,
    subject: &'static str,
    /// Arguments after `-parse_deflines`.
    extra: &'static [&'static str],
}

const fn listed(
    name: &'static str,
    program: &'static str,
    env: &'static [(&'static str, &'static str)],
    query: &'static str,
    subject: &'static str,
    extra: &'static [&'static str],
) -> Listed {
    Listed {
        name,
        program,
        env,
        query,
        subject,
        extra,
    }
}

const DOMAINS: &[&str] = &["-rpsdb", "tests/db_search/delta/deltatest"];

/// One nucleotide query (78 letters) a batch.
const NUCL_BATCH_OF_ONE: (&str, &str) = ("BATCH_SIZE", "60");

/// Of each program: `pir|AB12|` listed as the record of the name alone before it; the same where
/// the query `gb|AB34|NAMEX` is read in the second batch only (`qqn`: both archives keep the first
/// one's listing); and listed as itself where the first batch reads that query (`qnq`), also where
/// `-query_loc` skips it (`lnq`: its 3 letters end before the range).
const LISTED: &[Listed] = &[
    listed("ps_q_s1", "psiblast", &[], "na_q.faa", "na_s1.faa", &[]),
    listed("ps_qqn_s1", "psiblast", &[], "na_qqn.faa", "na_s1.faa", &[]),
    listed("ps_qnq_s1", "psiblast", &[], "na_qnq.faa", "na_s1.faa", &[]),
    listed(
        "dl_q_s1",
        "deltablast",
        &[],
        "na_q.faa",
        "na_s1.faa",
        DOMAINS,
    ),
    listed(
        "dl_b20_qqn_s1",
        "deltablast",
        &[BATCH_OF_ONE],
        "na_qqn.faa",
        "na_s1.faa",
        DOMAINS,
    ),
    listed(
        "dl_b20_qnq_s1",
        "deltablast",
        &[BATCH_OF_ONE],
        "na_qnq.faa",
        "na_s1.faa",
        DOMAINS,
    ),
    listed("bx_nq_s1", "blastx", &[], "na_nq.fna", "na_s1.faa", &[]),
    listed(
        "bx_b60_nqqn_s1",
        "blastx",
        &[NUCL_BATCH_OF_ONE],
        "na_nqqn.fna",
        "na_s1.faa",
        &[],
    ),
    listed(
        "bx_b60_nqnq_s1",
        "blastx",
        &[NUCL_BATCH_OF_ONE],
        "na_nqnq.fna",
        "na_s1.faa",
        &[],
    ),
    listed(
        "bx_nlnq_s1",
        "blastx",
        &[],
        "na_nlnq.fna",
        "na_s1.faa",
        &["-query_loc", "7-78"],
    ),
    listed("tn_q_ns1", "tblastn", &[], "na_q.faa", "na_ns1.fna", &[]),
    listed(
        "tn_b20_qqn_ns1",
        "tblastn",
        &[BATCH_OF_ONE],
        "na_qqn.faa",
        "na_ns1.fna",
        &[],
    ),
    listed(
        "tn_b20_qnq_ns1",
        "tblastn",
        &[BATCH_OF_ONE],
        "na_qnq.faa",
        "na_ns1.fna",
        &[],
    ),
    listed(
        "tn_lnq_ns1",
        "tblastn",
        &[],
        "na_lnq.faa",
        "na_ns1.fna",
        &["-query_loc", "5-26"],
    ),
    listed("tx_nq_ns1", "tblastx", &[], "na_nq.fna", "na_ns1.fna", &[]),
    listed(
        "tx_b60_nqqn_ns1",
        "tblastx",
        &[NUCL_BATCH_OF_ONE],
        "na_nqqn.fna",
        "na_ns1.fna",
        &[],
    ),
    listed(
        "tx_b60_nqnq_ns1",
        "tblastx",
        &[NUCL_BATCH_OF_ONE],
        "na_nqnq.fna",
        "na_ns1.fna",
        &[],
    ),
    listed(
        "tx_nlnq_ns1",
        "tblastx",
        &[],
        "na_nlnq.fna",
        "na_ns1.fna",
        &["-query_loc", "7-78"],
    ),
    listed("bn_nq_ns1", "blastn", &[], "na_nq.fna", "na_ns1.fna", &[]),
    listed(
        "bn_b60_nqqn_ns1",
        "blastn",
        &[NUCL_BATCH_OF_ONE],
        "na_nqqn.fna",
        "na_ns1.fna",
        &[],
    ),
    listed(
        "bn_b60_nqnq_ns1",
        "blastn",
        &[NUCL_BATCH_OF_ONE],
        "na_nqnq.fna",
        "na_ns1.fna",
        &[],
    ),
    listed(
        "bn_nlnq_ns1",
        "blastn",
        &[],
        "na_nlnq.fna",
        "na_ns1.fna",
        &["-query_loc", "7-78"],
    ),
];

#[test]
fn name_alone_listings_of_the_other_programs_are_those_of_their_first_batch() {
    for case in LISTED {
        let ncbi = std::fs::read(
            engine()
                .join("tests/fixtures/outfmt11")
                .join(format!("na_{}.out", case.name)),
        )
        .unwrap_or_default();
        assert!(
            ncbi.starts_with(b"Blast4-archive ::="),
            "{}: NCBI's archive is frozen",
            case.name
        );
        let want = crate::outfmt11_blastx::expected_losat_bytes(ncbi);
        let query = input(case.query);
        let subject = input(case.subject);
        let mut args = vec!["-query", &query, "-subject", &subject, "-parse_deflines"];
        args.extend_from_slice(case.extra);
        args.extend_from_slice(&["-outfmt", "11"]);
        for threads in ["1", "4"] {
            let output = run_program(case.program, case.env, &args, threads);
            let label = format!("{} threads {threads}", case.name);
            let stderr = String::from_utf8_lossy(&output.stderr);
            assert_eq!(output.status.code(), Some(0), "{label}: {stderr}");
            assert!(
                output.stdout == want,
                "{label}: {}",
                crate::outfmt11_blastx::first_difference(&output.stdout, &want)
            );
        }
    }
}

#[test]
fn name_alone_listings_that_the_run_does_not_decide_stay_refused() {
    for kept in KEPT_REFUSALS {
        let ncbi = std::fs::read(
            engine()
                .join("tests/fixtures/outfmt11")
                .join(format!("na_{}.out", kept.name)),
        )
        .unwrap_or_default();
        assert!(
            ncbi.starts_with(b"Blast4-archive ::="),
            "{}: NCBI's archive is frozen",
            kept.name
        );
        let ncbi = crate::outfmt11_blastx::expected_losat_bytes(ncbi);
        let starts: Vec<usize> = (0..ncbi.len())
            .filter(|&at| ncbi[at..].starts_with(b"Blast4-archive ::="))
            .collect();
        let written = &ncbi[..*starts
            .get(kept.written)
            .unwrap_or_else(|| panic!("{}: NCBI writes a refused archive", kept.name))];
        let query = input(kept.query);
        let subject = input(kept.subject);
        let mut args = vec!["-query", &query, "-subject", &subject, "-parse_deflines"];
        args.extend_from_slice(kept.extra);
        args.extend_from_slice(&["-outfmt", "11"]);
        for threads in ["1", "4"] {
            let output = run_program(kept.program, kept.env, &args, threads);
            let label = format!("{} threads {threads}", kept.name);
            assert_eq!(output.status.code(), Some(1), "{label}: exit status");
            assert!(
                output.stdout == written,
                "{label}: NCBI's first {} archives on standard output",
                kept.written
            );
            let stderr = String::from_utf8_lossy(&output.stderr);
            let program = format!("not supported by LOSAT's {}", kept.program.to_uppercase());
            assert!(
                stderr.contains(kept.words) && stderr.contains(&program),
                "{label}: the refusal: {stderr}"
            );
        }
    }
}

/// With `-import_search_strategy` the listing that the queries decide stays refused in the
/// programs of `LISTED` that import a strategy (`report::db_subject::ArchiveQueries::Unknown`):
/// NCBI writes every query of the strategy out before the first batch, so its first batch alone
/// may not decide it.
#[test]
fn name_alone_listings_of_an_imported_strategy_stay_refused() {
    let dir = std::env::temp_dir().join(format!("losat_outfmt11_na_import_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    for (program, query, subject) in [
        ("blastn", "na_nq.fna", "na_ns1.fna"),
        ("blastx", "na_nq.fna", "na_s1.faa"),
        ("tblastn", "na_q.faa", "na_ns1.fna"),
        ("tblastx", "na_nq.fna", "na_ns1.fna"),
    ] {
        let strategy = dir.join(format!("{program}.asn"));
        let strategy = strategy.to_str().unwrap();
        let (query, subject) = (input(query), input(subject));
        let export = ["-query", &query, "-subject", &subject, "-parse_deflines"];
        let export = [&export[..], &["-export_search_strategy", strategy]].concat();
        let output = run_program(program, &[], &export, "1");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(0), "{program} export: {stderr}");
        let import = ["-import_search_strategy", strategy, "-parse_deflines"];
        let import = [&import[..], &["-outfmt", "11"]].concat();
        for threads in ["1", "4"] {
            let output = run_program(program, &[], &import, threads);
            let label = format!("{program} threads {threads}");
            let stderr = String::from_utf8_lossy(&output.stderr);
            assert_eq!(output.status.code(), Some(1), "{label}: {stderr}");
            assert!(output.stdout.is_empty(), "{label}: standard output");
            let words = format!("not supported by LOSAT's {}", program.to_uppercase());
            assert!(
                stderr.contains(UNSURE_FIND) && stderr.contains(&words),
                "{label}: the refusal: {stderr}"
            );
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// `-out FILE` receives the bytes of the standard output; `ARCHIVE_FORMAT` that NCBI does not
/// write still creates the (empty) file.
#[test]
fn the_out_file_receives_the_archive() {
    let dir = std::env::temp_dir().join(format!("losat_outfmt11_bp_out_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let query = input("arch_bp_q.faa");
    let subject = input("arch_bp_s.faa");
    for (format, want) in [
        ("", frozen("env_empty", "out")),
        ("foo", Vec::new()),
        ("bin", frozen("env_bin_upper", "out")),
    ] {
        let file = dir.join(format!("out_{format}.asn"));
        let _ = std::fs::remove_file(&file);
        let output = run(
            &[("ARCHIVE_FORMAT", format)],
            &[
                "-query",
                &query,
                "-subject",
                &subject,
                "-outfmt",
                "11",
                "-out",
                file.to_str().unwrap(),
            ],
            "1",
        );
        assert_eq!(output.status.code(), Some(0), "{format}");
        assert!(
            output.stdout.is_empty(),
            "{format}: nothing on standard output"
        );
        assert_eq!(
            std::fs::read(&file).unwrap(),
            want,
            "-out file with ARCHIVE_FORMAT={format:?}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// In the text and binary archives a title with a byte outside `0x20..=0x7E` (0x80 and above,
/// and 0x7F) is written as `#` by NCBI, with a diagnostic per byte (in XML NCBI writes the byte,
/// and so does LOSAT), query and `-subject`; a `-db` name names a database that does not exist.
/// NCBI's bytes are frozen in `tests/archive_replaced/`.
#[test]
fn non_ascii_titles_and_database_names_are_written_as_ncbi_writes_them() {
    let dir = std::env::temp_dir().join(format!("losat_outfmt11_bp_title_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let plain = engine().join(input("arch_bp_s.faa"));
    let plain = plain.to_str().unwrap();
    for (bytes, name) in [
        (
            &b">t caf\xc3\xa9\nMKVLAAGIVALLLAAGCSSKVLAAGIVALLLAAGCSS\n"[..],
            "utf8",
        ),
        (
            &b">t ti\x7ftle\nMKVLAAGIVALLLAAGCSSKVLAAGIVALLLAAGCSS\n"[..],
            "del",
        ),
    ] {
        let titled = dir.join(format!("titled_{name}.fna"));
        std::fs::write(&titled, bytes).unwrap();
        let titled = titled.to_str().unwrap();
        for (args, role) in [
            (vec!["-query", titled, "-subject", plain], "query"),
            (vec!["-query", plain, "-subject", titled], "subject"),
        ] {
            let mut full = args.clone();
            full.extend_from_slice(&["-outfmt", "11"]);
            let output = run(&[], &full, "1");
            assert_eq!(output.status.code(), Some(0), "{name} {role}");
            crate::outfmt11_titles::assert_replaced(name, &output, &format!("{name} {role}"));
        }
        // The same title is plain text in outfmt 8.
        let output = run(
            &[],
            &["-query", titled, "-subject", plain, "-outfmt", "8"],
            "1",
        );
        assert_eq!(output.status.code(), Some(0), "{name}");
    }
    for database in ["caf\u{e9}", "d\u{7f}b"] {
        let output = run(
            &[],
            &["-query", plain, "-db", database, "-outfmt", "11"],
            "1",
        );
        crate::outfmt11_titles::assert_missing_database(&output, database);
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// A database that does not exist: rc 2 and an error archive whose message is the line on
/// standard error (the message wraps at 78 columns, so the comparison joins the lines).
#[test]
fn a_missing_database_gives_an_error_archive() {
    let query = input("arch_bp_q.faa");
    let output = run(
        &[],
        &[
            "-query",
            &query,
            "-db",
            "tests/fasta/outfmt11/no_such_db",
            "-outfmt",
            "11",
        ],
        "1",
    );
    assert_eq!(output.status.code(), Some(2));
    let stderr = String::from_utf8(output.stderr).unwrap();
    let line = stderr.trim_end();
    assert!(
        line.starts_with(
            "LOSAT database error: No alias or index file found for protein database ["
        ),
        "{line}"
    );
    let text = String::from_utf8(output.stdout).unwrap();
    let head = "Blast4-archive ::= {\n  request {\n    body get-request-info {\n      request-id \"Error\"\n    }\n  },\n  results {\n  },\n  messages {\n    {\n      code 2,\n      message \"";
    assert!(text.starts_with(head), "{text}");
    let rest = &text[head.len()..];
    let end = rest
        .find("\"\n    }\n  }\n}\n")
        .expect("end of the message");
    assert_eq!(rest[..end].replace('\n', ""), line);
    assert_eq!(&rest[end..], "\"\n    }\n  }\n}\n");
    // Every line of the message but the first starts with a space (the wrap goes before the blank).
    assert!(rest[..end]
        .lines()
        .skip(1)
        .all(|line| line.starts_with(' ')));
}

/// The archive written to a pipe equals the file (`Write` of a pipe in pieces).
#[test]
fn an_archive_read_from_standard_input_equals_the_file_run() {
    use std::io::Write;
    use std::process::Stdio;
    let query = std::fs::read(engine().join(input("arch_bp_q.faa"))).unwrap();
    let subject = input("arch_bp_s.faa");
    let mut child = Command::new(BIN)
        .current_dir(engine())
        .args([
            "blastp",
            "-query",
            "-",
            "-subject",
            &subject,
            "-outfmt",
            "11",
            "-num_threads",
            "1",
        ])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(&query).unwrap();
    let output = child.wait_with_output().unwrap();
    assert_eq!(output.status.code(), Some(0));
    assert!(output.stdout == frozen("env_empty", "out"));
}

/// A `-query` file that does not exist, with a database: the error archive of NCBI, rc 1.
#[test]
fn a_missing_query_file_gives_an_error_archive_with_a_database() {
    for threads in ["1", "4", "8", "16"] {
        let output = run(
            &[],
            &[
                "-query",
                &input("no_such_query.faa"),
                "-db",
                "tests/db_search/arch_sprot",
                "-outfmt",
                "11",
            ],
            threads,
        );
        assert_eq!(output.status.code(), Some(1));
        assert_eq!(output.stdout, frozen("noquery_db", "out"));
        assert_eq!(output.stderr, frozen("noquery_db", "err"));
    }
}

/// A query that is an empty pipe is not NCBI's `Query is Empty!` (it cannot tell): the search
/// ends with the message of `-max_target_seqs 1` and no archive, so an error archive without an
/// error follows (`PrintErrorArchive` when messages are left, rc 0).
#[test]
fn messages_left_at_the_end_make_an_error_archive() {
    use std::io::Write;
    use std::process::Stdio;
    for threads in ["1", "4", "8", "16"] {
        let mut command = Command::new(BIN);
        command
            .current_dir(engine())
            .args(["blastp", "-query", "-", "-subject"])
            .arg(input("arch_bp_s.faa"))
            .args([
                "-outfmt",
                "11",
                "-max_target_seqs",
                "1",
                "-num_threads",
                threads,
            ])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped());
        for (name, _) in std::env::vars() {
            if name.starts_with("LOSAT_X_")
                || matches!(
                    name.as_str(),
                    "ARCHIVE_FORMAT" | "BATCH_SIZE" | "CHUNK_SIZE"
                )
            {
                command.env_remove(name);
            }
        }
        let mut child = command.spawn().expect("run losat");
        child.stdin.take().expect("stdin").flush().unwrap();
        let output = child.wait_with_output().expect("wait for losat");
        assert_eq!(output.status.code(), Some(0), "threads {threads}");
        assert_eq!(
            output.stdout,
            frozen("empty_pipe_mts1", "out"),
            "threads {threads}"
        );
        assert_eq!(
            output.stderr,
            frozen("empty_pipe_mts1", "err"),
            "threads {threads}"
        );
    }
}

/// NCBI's `PrintErrorArchive` converts the trimmed `-outfmt` text to an integer and writes
/// nothing when that throws (`11 qseqid`); `11` with white space around it converts. NCBI 2.17.0
/// with a missing `-query`: rc 1 and no bytes for `11 qseqid` and ` 11 qseqid`, the error
/// archive of `noquery_sub` for ` 11 `.
#[test]
fn an_outfmt_spec_gets_no_error_archive() {
    for threads in ["1", "4", "8", "16"] {
        for (outfmt, written) in [("11 qseqid", false), (" 11 qseqid", false), (" 11 ", true)] {
            let output = run(
                &[],
                &[
                    "-query",
                    &input("no_such_query.faa"),
                    "-subject",
                    &input("arch_bp_s.faa"),
                    "-outfmt",
                    outfmt,
                ],
                threads,
            );
            assert_eq!(output.status.code(), Some(1), "{outfmt:?}");
            if written {
                assert_eq!(output.stdout, frozen("noquery_sub", "out"), "{outfmt:?}");
            } else {
                assert!(
                    output.stdout.is_empty(),
                    "{outfmt:?}: {} bytes",
                    output.stdout.len()
                );
            }
            assert_eq!(output.stderr, frozen("noquery_sub", "err"), "{outfmt:?}");
        }
    }
}
