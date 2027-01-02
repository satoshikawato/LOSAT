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
//! `-subject` records and of the queries of its first batch. BLASTP lists each record as itself
//! (#2709). The runs of that kind that the other programs refuse keep NCBI's bytes in
//! `tests/fixtures/outfmt11/na_<case>.out` (`KEPT_REFUSALS`).
//!
//! Frozen bytes: `tests/fixtures/outfmt11/bp_<case>.out` and `.err`, written by NCBI's `blastp
//! -num_threads 1 <args> -outfmt 11` run from `LOSAT/` with the case's environment
//! (S/of8/scripts/freeze_outfmt11_bp_tests.sh of the line OF8 records; the `na_*` cases: three
//! equal runs of NCBI BLAST+ 2.17.0 on ws, line RG-KB item 12i-d3, 2026-12-23 and 2026-12-24; of
//! the 12 whose archive held another record or the query in a hit's place, NCBI's run with other
//! ids: see [`name_alone`]).
//! Every case runs at 1, 4, 8 and 16 threads and, with the query-block search forced
//! (`LOSAT_X_BPQBLOCK=1`, a block of one batch), must give the same bytes: the archive of each
//! batch is the same document in or out of a block, and the run-level state (the last
//! `EffectiveSearchSpace` and the saved messages) is the run's.
//! A database that does not exist (rc 2) carries the search path in its message, which depends
//! on where the test runs: only the structure is compared.

use std::process::Output;

use crate::support::formats::archive::{self, input, Case, Program};
use crate::support::formats::THREADS;
use crate::support::{crate_dir, fixture, losat, scratch, LosatCommand, Reach};

const BLASTP: Program = Program {
    name: "blastp",
    frozen: "bp_",
    query: "arch_bp_q.faa",
    subject: "arch_bp_s.faa",
    missing_query: "no_such_query.faa",
    database_kind: "protein",
    plain_query: "arch_bp_s.faa",
};

fn frozen(name: &str, ext: &str) -> Vec<u8> {
    archive::frozen(&BLASTP, name, ext)
}

/// One run of `losat blastp` from `LOSAT/` in a clean environment plus `env`.
fn run(env: &[(&str, &str)], args: &[&str], threads: &str) -> Output {
    archive::run(&BLASTP, env, args, threads)
}

/// `run` of the search program `program`.
fn run_program(program: &str, env: &[(&str, &str)], args: &[&str], threads: &str) -> Output {
    losat()
        .current_dir(crate_dir())
        .arg(program)
        .args(args)
        .threads(threads)
        .vars(env)
        .output()
        .expect("run losat")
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
        db: None,
    }
}

const PARSE_DEFLINES: &[&str] = &["-parse_deflines"];
const BATCH_OF_ONE: (&str, &str) = ("BATCH_SIZE", "20");
const BATCH_OF_TWO: (&str, &str) = ("BATCH_SIZE", "40");
const BATCH_OF_THREE: (&str, &str) = ("BATCH_SIZE", "60");

/// A `-parse_deflines` run of line RG-KB item 12i-d3 (`na_*` inputs): `-subject` records that hold
/// `pir|AB12|` or `prf|AB12|` after a record that holds the name alone `gb||AB12`. NCBI's archive
/// lists that record or the `pir` record itself by the Seq-ids that the run's `-subject` records
/// and the queries of its first batch hold, at every batch, and the query `gb|AB34|NAMEX` for the
/// `-subject` record of its id. BLASTP lists the record that was hit (PD-LOSAT-NCBI-DEFECTS #2709).
///
/// The 12 cases where NCBI's archive of the files as they are differs (`q_s1`, `q_p1`, `q_s5c`,
/// `q_s5t`, `q_s5p`, `b20_q2_s1`, `b20_qqn_s1`, `b40_q2nq_s1`, `qn_s3a` to `qn_s3d`) hold NCBI
/// BLAST+ 2.17.0's archive of 2027-01-02 with the `-subject` ids set apart (`lcl|ZZ12|gb||ZZ12`,
/// `pir|YY12|`, `prf|YY12|`, `gb|ZZ34|NQMEX`, as long as the old ones) and the old ids put back in
/// its output. The same run of the other 11 cases gives the bytes that NCBI writes with the ids as
/// they are.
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
    // NCBI lists the record of the name alone twice (no Seq-id of the run holds an `AB` accession
    // in the GenBank tree), also for `prf`, a third record of another prefix (`gb|CD34|`), a packed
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
    // NCBI lists the `pir` or `prf` record itself: a `-subject` record after or before it (with or
    // without hits) or a query of the first batch holds `gb|AB34|NAMEX` (`emb|` too, in any letter case),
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

#[test]
fn archives_equal_ncbis_at_1_4_8_and_16_threads() {
    archive::archives_equal_ncbis(&BLASTP, CASES, &THREADS);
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
        for threads in THREADS {
            let reach = Reach::new("outfmt11_bp");
            archive::check(
                &BLASTP,
                case,
                &[("LOSAT_X_BPQBLOCK", "1"), reach.var()],
                threads,
            );
            let sides = reach.sides("LOSAT_X_BPQBLOCK");
            assert!(
                sides.0,
                "{} threads {threads}: LOSAT_X_BPQBLOCK did not take the block search: {sides:?}",
                case.name
            );
            archive::check(&BLASTP, case, &[("LOSAT_X_BPQBLOCK", "0")], threads);
        }
    }
}

/// A `-parse_deflines -outfmt 11` run of line RG-KB item 12i-d3 that LOSAT still refuses (exit
/// status 1, a message holding `words` and naming the program, nothing on standard output) where
/// NCBI BLAST+ 2.17.0 writes the archive frozen in `tests/fixtures/outfmt11/na_<name>.out` (its
/// `-num_threads 1` run from `LOSAT/` with `env`; standard error empty).
/// `UNSURE_FIND`: the `-subject` record `pir|AB12|` after the record `lcl|AB12|gb||AB12` in the
/// searches other than blastn, blastp, blastx and tblastx, whose archives list every record as itself.
struct Kept {
    name: &'static str,
    program: &'static str,
    env: &'static [(&'static str, &'static str)],
    query: &'static str,
    subject: &'static str,
    /// Arguments after `-parse_deflines`.
    extra: &'static [&'static str],
    words: &'static str,
}

const UNSURE_FIND: &str = "only by a name alone on the line of the Bioseq";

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
    }
}

const KEPT_REFUSALS: &[Kept] = &[
    kept(
        "ps_q_s1",
        "psiblast",
        &[],
        "na_q.faa",
        "na_s1.faa",
        UNSURE_FIND,
    ),
    Kept {
        extra: &["-rpsdb", "tests/db_search/delta/deltatest"],
        ..kept(
            "dl_q_s1",
            "deltablast",
            &[],
            "na_q.faa",
            "na_s1.faa",
            UNSURE_FIND,
        )
    },
];

#[test]
fn name_alone_listings_that_the_run_does_not_decide_stay_refused() {
    for kept in KEPT_REFUSALS {
        let ncbi = std::fs::read(fixture("outfmt11").join(format!("na_{}.out", kept.name)))
            .unwrap_or_default();
        assert!(
            ncbi.starts_with(b"Blast4-archive ::="),
            "{}: NCBI's archive is frozen",
            kept.name
        );
        let query = input(kept.query);
        let subject = input(kept.subject);
        let mut args = vec!["-query", &query, "-subject", &subject, "-parse_deflines"];
        args.extend_from_slice(kept.extra);
        args.extend_from_slice(&["-outfmt", "11"]);
        for threads in ["1", "4"] {
            let output = run_program(kept.program, kept.env, &args, threads);
            let label = format!("{} threads {threads}", kept.name);
            assert_eq!(output.status.code(), Some(1), "{label}: exit status");
            assert!(output.stdout.is_empty(), "{label}: standard output");
            let stderr = String::from_utf8_lossy(&output.stderr);
            let program = format!("not supported by LOSAT's {}", kept.program.to_uppercase());
            assert!(
                stderr.contains(kept.words) && stderr.contains(&program),
                "{label}: the refusal: {stderr}"
            );
        }
    }
}

/// BLASTP writes each hit as its own record where a query's Seq-id is also a `-subject` record's:
/// the archives hold the record that was hit (PD-LOSAT-NCBI-DEFECTS, line RG-ID). NCBI BLAST+
/// 2.17.0's archives of the same searches, with ids that meet no query (`tests/fasta/outfmt11/
/// na_qna.faa` against `na_s1.faa`, and at `BATCH_SIZE=20` `na_qqn.faa` against `na_s3a.faa`, with
/// the subject ids `lcl|AB12|gb||AB12`, `pir|AB12|` and `gb|AB34|NAMEX` written `lcl|ZZ12|gb||ZZ12`,
/// `pir|YY12|` and `gb|ZZ34|ZZNAMEX`, and those names put back in its output), are frozen in
/// `tests/fixtures/outfmt11/na_own_<name>.out` (review 2 of PR 2709, N3, 2027-01-01). NCBI's run
/// with the ids as they are lists the first record for both hits (`na_<name>.out`).
#[test]
fn blastp_writes_the_record_that_was_hit_where_a_query_has_its_id() {
    for (name, env, query, subject) in [
        ("qna_s1", &[][..], "na_qna.faa", "na_s1.faa"),
        (
            "b20_qqn_s3a",
            &[BATCH_OF_ONE][..],
            "na_qqn.faa",
            "na_s3a.faa",
        ),
    ] {
        let ncbi = std::fs::read(fixture("outfmt11").join(format!("na_own_{name}.out"))).unwrap();
        assert!(ncbi.starts_with(b"Blast4-archive ::="), "{name}");
        let want = crate::outfmt11_blastx::expected_losat_bytes(ncbi);
        let (query, subject) = (input(query), input(subject));
        let args = [
            "-query",
            &query,
            "-subject",
            &subject,
            "-parse_deflines",
            "-outfmt",
            "11",
        ];
        for threads in ["1", "4"] {
            let output = run_program("blastp", env, &args, threads);
            assert_eq!(output.status.code(), Some(0), "{name} threads {threads}");
            assert!(
                output.stdout == want,
                "{name} threads {threads}:\n{}",
                String::from_utf8_lossy(&output.stdout)
            );
            assert!(output.stderr.is_empty(), "{name} threads {threads}");
        }
    }
}

/// BLASTN, BLASTX, TBLASTN and TBLASTX list each hit's own record: `lcl|AB12|gb||AB12`, then
/// `pir|AB12|`, whose Seq-ids match. NCBI BLAST+ 2.17.0's archives (`na_bn_nq_ns1.out`,
/// `na_bx_nq_s1.out`, `na_tn_q_ns1.out`, `na_tx_nq_ns1.out`) list the first record in both places;
/// where the second one has the name `ZZ12`, which matches no other, NCBI lists it after the first
/// as the subject file (`tests/fasta/outfmt11/na_s1.faa`, `na_ns1.fna`) holds it (2026-12-31,
/// 2027-01-01), and nothing else of the archive differs.
#[test]
fn blastn_blastx_tblastn_and_tblastx_list_a_name_alone_record_as_itself() {
    for (program, query, frozen, subject) in [
        ("blastn", "na_nq.fna", "na_bn_nq_ns1.out", "na_ns1.fna"),
        ("blastx", "na_nq.fna", "na_bx_nq_s1.out", "na_s1.faa"),
        ("tblastn", "na_q.faa", "na_tn_q_ns1.out", "na_ns1.fna"),
        ("tblastx", "na_nq.fna", "na_tx_nq_ns1.out", "na_ns1.fna"),
    ] {
        let ncbi = std::fs::read(fixture("outfmt11").join(frozen)).unwrap();
        let mut want =
            String::from_utf8(crate::outfmt11_blastx::expected_losat_bytes(ncbi)).unwrap();
        for (found, own) in [
            (
                "            local str \"AB12\",\n            genbank {\n              name \"AB12\"\n",
                "            pir {\n              accession \"AB12\"\n",
            ),
            (">lcl|AB12|gb||AB12 name rec", ">pir|AB12| pir rec"),
            ("title \"name rec\"", "title \"pir rec\""),
        ] {
            assert_eq!(want.matches(found).count(), 2, "{program}: {found}");
            let second = want.rfind(found).unwrap();
            want.replace_range(second..second + found.len(), own);
        }
        let query = input(query);
        let subject = input(subject);
        let args = [
            "-query",
            &query,
            "-subject",
            &subject,
            "-parse_deflines",
            "-outfmt",
            "11",
        ];
        for threads in ["1", "4"] {
            let label = format!("{program} threads {threads}");
            let output = run_program(program, &[], &args, threads);
            assert_eq!(output.status.code(), Some(0), "{label}");
            assert_eq!(String::from_utf8_lossy(&output.stdout), want, "{label}");
            assert!(output.stderr.is_empty(), "{label}");
        }
    }
}

/// `-out FILE` receives the bytes of the standard output; `ARCHIVE_FORMAT` that NCBI does not
/// write still creates the (empty) file.
#[test]
fn the_out_file_receives_the_archive() {
    archive::out_file_receives_the_archive(&BLASTP, &[]);
}

/// In the text and binary archives a title with a byte outside `0x20..=0x7E` (0x80 and above,
/// and 0x7F) is written as `#` by NCBI, with a diagnostic per byte (in XML NCBI writes the byte,
/// and so does LOSAT), query and `-subject`; a `-db` name names a database that does not exist.
/// NCBI's bytes are frozen in `tests/archive_replaced/`.
#[test]
fn non_ascii_titles_and_database_names_are_written_as_ncbi_writes_them() {
    let dir = scratch("outfmt11_bp_title");
    let letters = "MKVLAAGIVALLLAAGCSSKVLAAGIVALLLAAGCSS";
    archive::titled_queries_and_subjects(&BLASTP, &dir, letters, letters, &["query"]);
    archive::missing_database_names(&BLASTP);
}

/// A database that does not exist: rc 2 and an error archive whose message is the line on
/// standard error (the message wraps at 78 columns, so the comparison joins the lines).
#[test]
fn a_missing_database_gives_an_error_archive() {
    archive::missing_database_gives_an_error_archive(&BLASTP);
}

/// The archive written to a pipe equals the file (`Write` of a pipe in pieces).
#[test]
fn an_archive_read_from_standard_input_equals_the_file_run() {
    use std::io::Write;
    use std::process::Stdio;
    let query = std::fs::read(crate_dir().join(input("arch_bp_q.faa"))).unwrap();
    let subject = input("arch_bp_s.faa");
    let mut child = losat()
        .current_dir(crate_dir())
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
    for threads in THREADS {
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
    for threads in THREADS {
        let mut command = losat();
        command
            .current_dir(crate_dir())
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
    archive::outfmt_spec_gets_no_error_archive(&BLASTP);
}
