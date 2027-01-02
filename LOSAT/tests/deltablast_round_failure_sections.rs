//! `losat deltablast -show_domain_hits` with rounds: NCBI BLAST+ formats a query's domain section
//! before the query's round 1 is prefetched, so a failure of that prefetch comes after the section,
//! and after the held JSON report that the section's arrival makes. NCBI's own read of
//! `PRE_FETCH_SEQS_LIMIT` fails there (exit status 255), and LOSAT writes the same bytes before it
//! fails with the same exit status: the frozen NCBI runs of the rows `db.ps15b5.pfx.*` of
//! `tests/db_search_manifest/deltablast.ps15b5.tsv`, in LOSAT's words
//! (`losat::wording::losat_output_bytes`). Where NCBI's run ends because it looks a hit up by an id
//! (the rows `db.ps15b5.dsf.*`, against `multidb/ldl`, a version 5 database without its accession
//! table, and `multidb/ldp`), LOSAT, which reads the hit's own record, writes the section and goes
//! on. Where NCBI crashes on an empty taxonomy database in a domain section (the row
//! `db.ps15b5.dsf.tx.it0.7t.reject`), LOSAT writes the sections before, the first bytes of NCBI's
//! run without a taxonomy database, then refuses.

use crate::support::{crate_dir, losat, scratch, LosatCommand};
use std::path::Path;

/// The domain database of the rows `db.ps15b5.dsf.*` but `db.ps15b5.dsf.tx.*`, and of the rows
/// `db.ps15b5.pfx.*`.
const DELTATEST: &str = "tests/db_search/delta/deltatest";

/// The databases and queries of the rows `db.ps15b5.dsf.*` (but `db.ps15b5.dsf.tx.*`) and
/// `db.ps15b5.pfx.it0.*`: the queries of `multidb/mix2_q.faa` (mix2_u, then P69905.2) against
/// `multidb/ldl` and `multidb/ldp`, the domain database `delta/deltatest`.
const MIX2: (&str, &str, &str) = (
    "tests/db_search/multidb/ldl tests/db_search/multidb/ldp",
    "tests/db_search/multidb/mix2_q.faa",
    DELTATEST,
);

/// The database and query of the rows `db.ps15b5.pfx.it2.*`: qserp against `delta/dbs`, the domain
/// database `delta/deltatest`.
const SERPIN: (&str, &str, &str) = (
    "tests/db_search/delta/dbs",
    "tests/db_search/delta/q_serpin.faa",
    DELTATEST,
);

/// The database, query and domain database of the rows `db.ps15b5.dsf.tx.*`: lcl|zzq, then lcl|zz8
/// (whose domain hit is `dlz/dg2`'s `lcl|888`, taxid 9606) against `dlz/pg2`.
const ZQ8: (&str, &str, &str) = (
    "tests/db_search/dlz/pg2",
    "tests/db_search/dlz/zq8.faa",
    "tests/db_search/dlz/dg2",
);

/// The search path of the taxonomy database of the rows `db.ps15b5.dsf.tx.*.reject`: an empty
/// `taxdb.btd`, which NCBI maps as a null pointer and crashes at its first lookup.
const BTD_EMPTY: &str = "tests/seqdb/taxdb/btd_empty";

/// The exit status of NCBI's runs of the rows `db.ps15b5.pfx.*`, which end at NCBI's exception of
/// `PRE_FETCH_SEQS_LIMIT=abc` at round 1's prefetch.
const EXCEPTION: Option<i32> = Some(255);

/// The exit status of LOSAT's refusal of the rows `db.ps15b5.dsf.tx.*.reject`, where NCBI crashes.
const LOSAT_REFUSAL: Option<i32> = Some(1);

/// A run of `losat deltablast -show_domain_hits` from `root`: its databases, query file and domain
/// database `(db, query, rpsdb)`, its `PRE_FETCH_SEQS_LIMIT` (`None`: unset, the prefetch on), its
/// `BLASTDB` (`None`: unset, no taxonomy database) and its other arguments `args`.
struct Run<'a> {
    inputs: (&'a str, &'a str, &'a str),
    prefetch_limit: Option<&'a str>,
    blastdb: Option<&'a str>,
    args: &'a [&'a str],
}

/// The run `run` from `root`: its standard output and exit status.
fn deltablast(root: &Path, run: &Run<'_>) -> (Vec<u8>, Option<i32>) {
    let (db, query, rpsdb) = run.inputs;
    let mut command = losat();
    command.current_dir(root);
    if let Some(limit) = run.prefetch_limit {
        command.env("PRE_FETCH_SEQS_LIMIT", limit);
    }
    if let Some(blastdb) = run.blastdb {
        command.env("BLASTDB", blastdb);
    }
    let run = command
        .args([
            "deltablast",
            "-db",
            db,
            "-query",
            query,
            "-rpsdb",
            rpsdb,
            "-show_domain_hits",
        ])
        .args(run.args)
        .run();
    (run.stdout, run.code)
}

/// NCBI's frozen standard output of the row `row` (`tests/fixtures/db_search`), its first `cut`
/// bytes (`None`: all), in LOSAT's words.
fn frozen(root: &Path, row: &str, cut: Option<usize>) -> Vec<u8> {
    let ncbi = std::fs::read(root.join(format!("tests/fixtures/db_search/{row}.out")))
        .expect("a frozen NCBI run");
    let ncbi = &ncbi[..cut.unwrap_or(ncbi.len())];
    losat::wording::losat_output_bytes(ncbi).into_owned()
}

/// Checks the run `run` against the row `row` (its first `cut` bytes, `None`: all): the same bytes
/// on standard output and the exit status `status`.
fn assert_row(root: &Path, (row, cut): (&str, Option<usize>), run: &Run<'_>, status: Option<i32>) {
    let expected = frozen(root, row, cut);
    assert!(!expected.is_empty(), "{row}: NCBI writes before it fails");
    let (stdout, code) = deltablast(root, run);
    assert_eq!(
        String::from_utf8_lossy(&stdout),
        String::from_utf8_lossy(&expected),
        "{row}: standard output"
    );
    assert_eq!(code, status, "{row}: exit status");
}

/// The run `run` writes NCBI's frozen bytes of the row `row`, whose round 1 NCBI's lookup by id
/// ends, and goes on to its end.
fn assert_goes_on(root: &Path, row: &str, run: &Run<'_>) {
    let ncbi = frozen(root, row, None);
    assert!(!ncbi.is_empty(), "{row}: NCBI writes before it fails");
    let (stdout, code) = deltablast(root, run);
    let stdout = String::from_utf8_lossy(&stdout);
    let rest = stdout.strip_prefix(&*String::from_utf8_lossy(&ncbi));
    assert!(rest.is_some_and(|rest| !rest.is_empty()), "{row}: {stdout}");
    assert_eq!(code, Some(0), "{row}: exit status");
}

#[test]
fn the_rounds_follow_the_domain_section_where_ncbis_lookup_ends_the_first() {
    // NCBI has written mix2_u's domain section (no hit) before its round 1 prefetch fails.
    let root = crate_dir();
    let run = Run {
        inputs: MIX2,
        prefetch_limit: None,
        blastdb: None,
        args: &["-num_iterations", "2", "-outfmt", "7 qseqid slen evalue"],
    };
    assert_goes_on(root, "db.ps15b5.dsf.it2.7s", &run);
}

#[test]
fn the_next_query_s_rounds_follow_its_domain_section_where_ncbis_lookup_ends_them() {
    // With -evalue 1e-50 mix2_u's rounds are written; NCBI's round 1 prefetch of P69905.2 fails
    // after its domain section, whose arrival makes mix2_u's held report first (outfmt 16).
    let root = crate_dir();
    for (row, outfmt) in [
        ("db.ps15b5.dsf.e50.it2.7s", "7 qseqid sseqid slen evalue"),
        ("db.ps15b5.dsf.e50.it2.16", "16"),
    ] {
        let run = Run {
            inputs: MIX2,
            prefetch_limit: None,
            blastdb: None,
            args: &[
                "-evalue",
                "1e-50",
                "-num_iterations",
                "2",
                "-outfmt",
                outfmt,
            ],
        };
        assert_goes_on(root, row, &run);
    }
}

#[test]
fn the_domain_sections_come_before_ncbi_s_read_of_the_prefetch_limit() {
    // NCBI reads PRE_FETCH_SEQS_LIMIT first at round 1's prefetch, after the batch's domain
    // sections: qserp's with two rounds (outfmt 7 and 0), both queries' of mix2_q.faa's one batch
    // with -num_iterations 0.
    let root = crate_dir();
    for (row, inputs, iterations, outfmt) in [
        ("db.ps15b5.pfx.it2.7s", SERPIN, "2", "7 qseqid slen evalue"),
        ("db.ps15b5.pfx.it2.0", SERPIN, "2", "0"),
        ("db.ps15b5.pfx.it0.7s", MIX2, "0", "7 qseqid slen evalue"),
    ] {
        let run = Run {
            inputs,
            prefetch_limit: Some("abc"),
            blastdb: None,
            args: &["-num_iterations", iterations, "-outfmt", outfmt],
        };
        assert_row(root, (row, None), &run, EXCEPTION);
    }
}

#[test]
fn the_sections_before_ncbi_s_crash_on_an_empty_taxonomy_database_come_before_the_refusal() {
    // One batch of lcl|zzq and lcl|zz8 with -num_iterations 0, BLASTDB an empty taxdb.btd: NCBI
    // formats each domain section with no prefetch and crashes where it first looks lcl|zz8's
    // taxid 9606 up: in lcl|zz8's section with staxid, after lcl|zzq's (the first 186 bytes of its
    // run without a taxonomy database). LOSAT writes that section, then refuses (exit status 1).
    // Without staxid NCBI crashes at round 1's prefetch: it takes -db's gi|888, which has no taxid,
    // for the domain's record of that id. LOSAT writes the whole run.
    let root = crate_dir();
    for (row, cut, outfmt, status) in [
        (
            "db.ps15b5.dsf.tx.it0.7t",
            Some(186),
            "7 qseqid sseqid slen staxid",
            LOSAT_REFUSAL,
        ),
        (
            "db.ps15b5.dsf.tx.it0.7s",
            None,
            "7 qseqid slen evalue",
            Some(0),
        ),
    ] {
        let run = Run {
            inputs: ZQ8,
            prefetch_limit: None,
            blastdb: Some(BTD_EMPTY),
            args: &["-num_iterations", "0", "-outfmt", outfmt],
        };
        assert_row(root, (row, cut), &run, status);
    }
}

#[test]
fn a_damaged_domain_of_a_hits_id_is_not_read_for_the_held_report() {
    // Two random sequences, a database of both and a query of each. The second query's hit,
    // lcl|888, is also a sequence of the domain database dlz/dg2, whose record of it is damaged
    // here: the tag of its title (byte 156 of the header file) is an octet string's. The first
    // query's hit, lcl|a2, has the second query's id. NCBI BLAST+ 2.17.0 reads the damaged record
    // and warns, and writes the first query's Hit with the second query's title. LOSAT writes each
    // Hit with the title of its own record, as with the whole domain database.
    const A: &str =
        "SSDGTTFDPLVEDGSDRTTREFQWFNHVLYEMCYCCQRKNVGPEHQGKPNNAPHRHWKNMHWSMYEKCDYCGDYLRPNGHQE\
                     IASIRMPA";
    const B: &str =
        "LFWHWHKHVFCERCCCYGGERITERCNYPRKMWTINWQMHCMTRYIELHHKWNWDVWEHDRRDSDRTYFDGARKFNTCIHPQ\
                     YLCYCCCL";
    let root = crate_dir();
    let dir = scratch("losat-deltablast-round-failure-held");
    let write = |name: &str, bytes: &[u8]| {
        std::fs::write(dir.join(name), bytes).expect("writes an input");
    };
    write(
        "main.faa",
        format!(">lcl|a2 main record of a2\n{A}\n>lcl|888 main record of 888\n{B}\n").as_bytes(),
    );
    write(
        "q.faa",
        format!(">lcl|q1 first query\n{A}\n>lcl|a2 second query\n{B}\n").as_bytes(),
    );
    for entry in std::fs::read_dir(root.join("tests/db_search/dlz")).expect("the fixtures") {
        let path = entry.expect("a fixture").path();
        if path.file_stem().is_some_and(|stem| stem == "dg2") {
            let extension = path.extension().and_then(|extension| extension.to_str());
            let extension = extension.expect("a fixture's extension");
            let mut bytes = std::fs::read(&path).expect("reads a fixture");
            write(&format!("whole.{extension}"), &bytes);
            if extension == "phr" {
                assert_eq!(&bytes[156..165], b"\x1a\x07dom loc", "the title of lcl|888");
                bytes[156] = 0x04;
            }
            write(&format!("damaged.{extension}"), &bytes);
        }
    }
    losat()
        .current_dir(&*dir)
        .args(["makeblastdb", "-in", "main.faa", "-dbtype", "prot"])
        .args(["-parse_seqids", "-out", "main"])
        .ok();
    let [whole, damaged] = ["whole", "damaged"].map(|domains| {
        let run = Run {
            inputs: ("main", "q.faa", domains),
            prefetch_limit: None,
            blastdb: None,
            args: &[
                "-parse_deflines",
                "-num_iterations",
                "2",
                "-evalue",
                "1e-10",
                "-outfmt",
                "15",
            ],
        };
        let (stdout, code) = deltablast(&dir, &run);
        assert_eq!(code, Some(0), "{domains}");
        String::from_utf8(stdout).expect("a report in UTF-8")
    });
    for title in ["main record of a2", "main record of 888"] {
        assert!(whole.contains(title), "{title}: {whole}");
    }
    assert_eq!(damaged, whole);
}
