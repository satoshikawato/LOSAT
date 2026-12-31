//! tblastn `-in_pssm` (PSI-TBLASTN; line PS, item PS7, DECISIONS 35): what a fixture row cannot
//! hold. The searches and NCBI's errors are fixture rows (`db_search_manifest`, prefix
//! `db.tbn.inpssm.`, frozen from NCBI BLAST+ 2.17.0).

#[cfg(target_os = "linux")]
use std::path::Path;
use std::process::{Command, Stdio};

use crate::support::{crate_dir, fixture, LosatCommand, Run};
#[cfg(target_os = "linux")]
use crate::support::{scratch, temp::expected_losat_bytes};

/// `losat tblastn -db tests/db_search/tslice -outfmt 6 -num_threads 1 <args>` from `LOSAT/`, without
/// the variables that change a search.
fn tblastn(args: &[&str], stdin: Stdio) -> Run {
    tblastn_on(&["-db", "tests/db_search/tslice"], "1", args, stdin)
}

/// `losat tblastn <subjects> -outfmt 6 -num_threads <threads> <args>` from `LOSAT/`, without the
/// variables that change a search.
fn tblastn_on(subjects: &[&str], threads: &str, args: &[&str], stdin: Stdio) -> Run {
    losat_tblastn()
        .args(subjects)
        .args(["-outfmt", "6", "-num_threads", threads])
        .args(args)
        .stdin(stdin)
        .run()
}

/// `losat tblastn` from `LOSAT/`, without the variables that change a search.
fn losat_tblastn() -> Command {
    let mut command = crate::support::losat();
    command.current_dir(crate_dir()).arg("tblastn");
    command
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:717-721
// NCBI 2.17.0 (step-1 case `pf.stdin.6` of line PS PS7: the bytes of the run that names the file):
// `-in_pssm -` reads the PSSM from the standard input, and the default `-query -` is not read.
#[test]
fn in_pssm_dash_reads_the_standard_input() {
    let pssm = fixture("db_search").join("db.ps.asn.rnd.6.asn");
    let named = tblastn(
        &["-in_pssm", pssm.to_str().unwrap(), "-evalue", "1000"],
        Stdio::null(),
    );
    let piped = tblastn(
        &["-in_pssm", "-", "-evalue", "1000"],
        std::fs::File::open(&pssm).unwrap().into(),
    );
    assert_eq!(named.code, Some(0), "{named:?}");
    assert!(!named.stdout.is_empty());
    assert_eq!(
        (piped.code, &piped.stdout, &piped.stderr),
        (named.code, &named.stdout, &named.stderr)
    );
    let empty = tblastn(&["-in_pssm", "-"], Stdio::null());
    assert_eq!(empty.code, Some(1));
    assert_eq!(
        empty.stderr,
        "LOSAT query/options error: Unsupported format for PSSM\nPlease refer to the LOSAT user manual.\n"
    );
}

// NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:159-164
// NCBI 2.17.0 (step-1 cases `ts1.mt1.n2.6`, `ts1.mt1.n1.6`, `ts1.subj.mt1.n2.6` of line PS PS7): a PSSM
// search split by queries aborts with `-db` (LOSAT's refusal, DECISIONS 35 Q4), and runs as one
// thread with one thread or with `-subject` (whose thread warning LOSAT does not write,
// PD-LOSAT-CLI-NONSEARCH-DIFFERENCES). A fixture row cannot hold it: its runner sets `-num_threads`.
#[test]
fn mt_mode_1_with_threads_and_a_database_is_refused() {
    let pssm = fixture("db_search").join("db.ps.asn.rnd.6.asn");
    let pssm = pssm.to_str().unwrap();
    let db = ["-db", "tests/db_search/tslice"];
    let refused = tblastn_on(
        &db,
        "2",
        &["-in_pssm", pssm, "-mt_mode", "1"],
        Stdio::null(),
    );
    assert_eq!(refused.code, Some(1), "{refused:?}");
    assert!(refused.stdout.is_empty());
    assert!(refused
        .stderr
        .contains("-mt_mode 1 with -num_threads above 1, -db and -in_pssm, with which"));
    let args = ["-in_pssm", pssm, "-evalue", "1000"];
    let one = tblastn_on(&db, "1", &args, Stdio::null());
    let mut mt1 = args.to_vec();
    mt1.extend(["-mt_mode", "1"]);
    let one_mt1 = tblastn_on(&db, "1", &mt1, Stdio::null());
    assert_eq!(one.code, Some(0));
    assert_eq!((&one_mt1.stdout, one_mt1.code), (&one.stdout, Some(0)));
    let subject = ["-subject", "tests/db_search/tslice.fna"];
    let subject_one = tblastn_on(&subject, "1", &args, Stdio::null());
    let subject_mt1 = tblastn_on(&subject, "2", &mt1, Stdio::null());
    assert_eq!(subject_one.code, Some(0));
    assert_eq!(
        (&subject_mt1.stdout, subject_mt1.code),
        (&subject_one.stdout, Some(0))
    );
}

/// NCBI 2.17.0's frozen file `name` (tests/fixtures/db_search), as NCBI wrote it.
#[cfg(target_os = "linux")]
fn ncbi_file(name: &str) -> Vec<u8> {
    std::fs::read(fixture("db_search").join(name)).unwrap()
}

// NCBI 2.17.0 (probes t.file, t.full, t.full11 of I-D48s2, t.file11 of I-D48t2, line WQA D48,
// 2026-12-06): `-export_search_strategy` of the XML PSSM whose delayed member's read fails (rows
// `db.xml.tbn.dl_ovf.*`). NCBI's object stream throws in the request's member and its `Close`
// flushes the 420 bytes before it (`/dev/full`: the chain of four errors); the run ends with the
// exception, status 255, after the prolog and before the search. With `-outfmt 11` that is NCBI's
// error archive: LOSAT's refusal of tblastn's `-in_pssm` archive is of a run that searches
// (`PsiSearch::searches`). The file rows' standard error is that of row
// `db.xml.tbn.dl_ovf.strat` (`-export_search_strategy /dev/null`), their request psiblast's of
// row `db.xml.ps.dl_ovf.strat`: the same bytes.
#[cfg(target_os = "linux")]
#[test]
fn a_strategy_request_unwound_by_a_failed_read_ends_the_run_before_the_search() {
    let dir = scratch("losat_tblastn_in_pssm_strat_unwound");
    let file = dir.join("s.asn");
    let target = file.to_str().unwrap();
    let rows: [(&str, &[&str], &str, &str); 4] = [
        (
            target,
            &[],
            "db.xml.tbn.dl_ovf.strat.out",
            "db.xml.tbn.dl_ovf.strat.err",
        ),
        (
            target,
            &["-outfmt", "11"],
            "db.xml.tbn.dl_ovf.strat.file11.out",
            "db.xml.tbn.dl_ovf.strat.err",
        ),
        (
            "/dev/full",
            &[],
            "db.xml.tbn.dl_ovf.strat.out",
            "db.xml.tbn.dl_ovf.strat.full.err",
        ),
        (
            "/dev/full",
            &["-outfmt", "11"],
            "db.xml.tbn.dl_ovf.strat.full11.out",
            "db.xml.tbn.dl_ovf.strat.full.err",
        ),
    ];
    for (target, args, out, err) in rows {
        std::fs::remove_file(&file).ok();
        let output = losat_tblastn()
            .args(["-db", "tests/db_search/tslice"])
            .args(["-in_pssm", "tests/fixtures/pssm/ps9_xml_dl_ovf.xml"])
            .args(["-num_threads", "1", "-export_search_strategy", target])
            .args(args)
            .run();
        assert_eq!(
            output.code,
            Some(255),
            "{target} {args:?}: {}",
            output.stderr
        );
        assert_eq!(
            output.stdout,
            expected_losat_bytes(ncbi_file(out)),
            "{target} {args:?}"
        );
        assert_eq!(
            output.stderr.as_bytes(),
            expected_losat_bytes(ncbi_file(err)),
            "{target} {args:?}"
        );
        if target != "/dev/full" {
            assert_eq!(
                std::fs::read(&file).unwrap(),
                ncbi_file("db.xml.ps.dl_ovf.strat.asn"),
                "{args:?}"
            );
        }
    }
    // NCBI 2.17.0 (probes tbn.m.s, tbn.mok.s of I-D48v, 2026-12-07; capped at 60 s): a PSSM of
    // frequency ratios from which NCBI's PSSM engine makes no scaled scores, which LOSAT refuses
    // where NCBI computes the scores, after the request (`StopError::Refused`): with the
    // overflow the request throws first (the bytes of the first row); without it NCBI writes the
    // whole request (`db.xml.tbn.dl_id7_unscaled.strat.asn`) and does not finish, and LOSAT's run
    // ends with its refusal after the prolog and that request, status 1.
    let unscaled = |pssm: &str| {
        std::fs::remove_file(&file).ok();
        losat_tblastn()
            .args(["-db", "tests/db_search/tslice", "-in_pssm", pssm])
            .args(["-num_threads", "1", "-export_search_strategy", target])
            .run()
    };
    let output = unscaled("tests/fixtures/pssm/ps9_xml_dl_ovf_unscaled.xml");
    assert_eq!(output.code, Some(255));
    assert_eq!(
        output.stdout,
        expected_losat_bytes(ncbi_file("db.xml.tbn.dl_ovf.strat.out"))
    );
    assert_eq!(
        output.stderr.as_bytes(),
        expected_losat_bytes(ncbi_file("db.xml.tbn.dl_ovf.strat.err"))
    );
    assert_eq!(
        std::fs::read(&file).unwrap(),
        ncbi_file("db.xml.ps.dl_ovf.strat.asn")
    );
    let output = unscaled("tests/fixtures/pssm/ps9_xml_dl_id7_unscaled.xml");
    assert_eq!(output.code, Some(1));
    assert_eq!(
        output.stdout,
        expected_losat_bytes(ncbi_file("db.xml.tbn.dl_ovf.strat.out"))
    );
    assert_eq!(
        output.stderr,
        "Error: a PSSM of frequency ratios from which NCBI's PSSM engine makes no scaled scores (NCBI BLAST+ 2.17.0 does not finish or stops with an error) is not supported by LOSAT's TBLASTN\n"
    );
    assert_eq!(
        std::fs::read(&file).unwrap(),
        ncbi_file("db.xml.tbn.dl_id7_unscaled.strat.asn")
    );
}

/// The XML PSSM `tests/fixtures/pssm/<base>` with each `(from, to)` of `edits` made (each `from`
/// once in it), written into `dir` as `name`: the inputs of the probes of B-D48b2 (line WQA D48,
/// 2026-12-07; `fix-d48/probe-d48b2/mkin.sh` makes the same bytes; `psiblast_pssm_files.rs` has
/// the same helper).
#[cfg(target_os = "linux")]
fn pssm_variant(dir: &Path, name: &str, base: &str, edits: &[(&str, &str)]) -> std::path::PathBuf {
    let mut text = std::fs::read_to_string(fixture("pssm").join(base)).unwrap();
    for (from, to) in edits {
        assert_eq!(text.matches(from).count(), 1, "{base}: {from}");
        text = text.replace(from, to);
    }
    std::fs::create_dir_all(dir).unwrap();
    let file = dir.join(name);
    std::fs::write(&file, text).unwrap();
    file
}

/// A query Seq-inst of repr `virtual`, a nucleotide query (mol `dna`), its Seq-data in iupacna and
/// a query without its title whose annotations hold a `prot` feature: edits of the B-D48b2 probes;
/// no Seq-data and its Seq-data in ncbi8aa: edits of the I-D48w6a and I-D48w6a2 probes (those of
/// `psiblast_pssm_files.rs`'s `mod b2`).
#[cfg(target_os = "linux")]
mod b2 {
    pub const NO_TITLE: (&str, &str) = (
        "\n                  <Seqdesc>\n                    <Seqdesc_title>rnd random</Seqdesc_title>\n                  </Seqdesc>",
        "",
    );
    pub const PROT_FEATURE: (&str, &str) = (
        "</Bioseq_inst>",
        "</Bioseq_inst>\n              <Bioseq_annot><Seq-annot><Seq-annot_data><Seq-annot_data_ftable><Seq-feat><Seq-feat_data><SeqFeatData><SeqFeatData_prot><Prot-ref><Prot-ref_name><Prot-ref_name_E>myprot</Prot-ref_name_E></Prot-ref_name></Prot-ref></SeqFeatData_prot></SeqFeatData></Seq-feat_data><Seq-feat_location><Seq-loc><Seq-loc_whole><Seq-id><Seq-id_local><Object-id><Object-id_str>Query_1</Object-id_str></Object-id></Seq-id_local></Seq-id></Seq-loc_whole></Seq-loc></Seq-feat_location></Seq-feat></Seq-annot_data_ftable></Seq-annot_data></Seq-annot></Bioseq_annot>",
    );
    pub const VIRTUAL: (&str, &str) = (
        "<Seq-inst_repr value=\"raw\"/>",
        "<Seq-inst_repr value=\"virtual\"/>",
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
    pub const NCBI8AA: (&str, &str) = (
        "<Seq-data_ncbistdaa>\n                        <NCBIstdaa>0C</NCBIstdaa>\n                      </Seq-data_ncbistdaa>",
        "<Seq-data_ncbi8aa>\n                        <NCBI8aa>0C</NCBI8aa>\n                      </Seq-data_ncbi8aa>",
    );
}

// NCBI 2.17.0 (probes c.T, m1.tbn.na of B-D48b2, line WQA D48, 2026-12-07; review r3 rows (c),
// (f)): tblastn's `-export_search_strategy` of an XML PSSM with scores. A query Seq-inst of repr
// `virtual` in the PSSM whose request NCBI's stream throws in (`ps9_xml_dl_ovf.xml`): the request
// throws first, and the run ends as row `db.xml.tbn.dl_ovf.strat` does (NCBI's exception, status
// 255, after the prolog and the request's bytes before the throw). A nucleotide query (mol `dna`,
// Seq-data iupacna) of `ps9_xml_dl_base.xml`: NCBI writes the whole request, then its query set-up
// stops the run with the engine error "Nucleotide Bioseq specified in program which expects
// protein query", status 3 (blast_setup_cxx.cpp:485-652). The other set-up errors of that query
// source end the same way after the whole request (probes c.W and w5.tbn.na of B-D48b2, t.nodata
// of I-D48w6a, t.8aa of I-D48w6a2; DECISIONS 157 (a)): a Seq-inst of repr `virtual`, no Seq-data,
// letters in iupacna (`Unknown conversion.`) and in ncbi8aa, which NCBI's query source does not
// convert (`Encoding not handled`, in LOSAT's words).
#[cfg(target_os = "linux")]
#[test]
fn a_refused_or_nucleotide_pssm_query_ends_where_ncbis_request_or_set_up_stops() {
    let dir = scratch("losat_tblastn_in_pssm_b2");
    let file = dir.join("s.asn");
    let inputs = dir.join("in");
    let rows: [(&str, &str, &[(&str, &str)], i32, &str, &str); 6] = [
        (
            "virtual.xml",
            "ps9_xml_dl_ovf.xml",
            &[b2::VIRTUAL],
            255,
            "db.xml.tbn.dl_ovf.strat.err",
            "db.xml.ps.dl_ovf.strat.asn",
        ),
        (
            "na.xml",
            "ps9_xml_dl_base.xml",
            &[b2::DNA, b2::IUPACNA],
            3,
            "db.xml.ps.b2_m1.err",
            "db.xml.tbn.b2_m1_na.strat.asn",
        ),
        (
            "w5_virtual.xml",
            "ps9_xml_dl_base.xml",
            &[b2::VIRTUAL],
            3,
            "db.xml.ps.b2_virtual.err",
            "db.xml.tbn.b2_w5_virtual.strat.asn",
        ),
        (
            "w5_na.xml",
            "ps9_xml_dl_base.xml",
            &[b2::IUPACNA],
            3,
            "db.xml.ps.b2_conversion.err",
            "db.xml.tbn.b2_w5_na.strat.asn",
        ),
        (
            "nodata.xml",
            "ps9_xml_dl_base.xml",
            &[b2::NO_DATA],
            3,
            "db.xml.ps.w6a_nodata.err",
            "db.xml.tbn.w6a_nodata.strat.asn",
        ),
        (
            "8aa.xml",
            "ps9_xml_dl_base.xml",
            &[b2::NCBI8AA],
            3,
            "db.xml.ps.w6a2_8aa.err",
            "db.xml.tbn.w6a2_8aa.strat.asn",
        ),
    ];
    for (name, pssm, edits, status, err, request) in rows {
        let input = pssm_variant(&inputs, name, pssm, edits);
        std::fs::remove_file(&file).ok();
        let output = losat_tblastn()
            .args(["-db", "tests/db_search/tslice"])
            .args(["-in_pssm", input.to_str().unwrap()])
            .args(["-num_threads", "1", "-export_search_strategy"])
            .arg(&file)
            .run();
        assert_eq!(output.code, Some(status), "{name}: {}", output.stderr);
        assert_eq!(
            output.stdout,
            expected_losat_bytes(ncbi_file("db.xml.tbn.dl_ovf.strat.out")),
            "{name}"
        );
        assert_eq!(
            output.stderr.as_bytes(),
            expected_losat_bytes(ncbi_file(err)),
            "{name}"
        );
        assert_eq!(std::fs::read(&file).unwrap(), ncbi_file(request), "{name}");
    }
}

// NCBI 2.17.0 (probe t.d22 of I-D48w6b1, line WQA D48, 2026-12-07; DECISIONS 153, row 22; its
// standard output frozen again on 2026-12-13): the query of `ps9_xml_dl_base.xml` without its
// title, a `prot` feature in its annotations, with -outfmt 5. NCBI writes the request, then
// searches and names the query after the feature in its XML report (`myprot`, status 0); LOSAT
// writes the same request and the same report, the query's definition being the title of its
// whole Bioseq (`in_pssm::query_source`).
#[cfg(target_os = "linux")]
#[test]
fn a_query_definition_named_after_its_feature_comes_after_the_request() {
    let dir = scratch("losat_tblastn_in_pssm_annot_twin");
    let file = dir.join("s.asn");
    let input = pssm_variant(
        &dir.join("in"),
        "annot.xml",
        "ps9_xml_dl_base.xml",
        &[b2::NO_TITLE, b2::PROT_FEATURE],
    );
    let output = losat_tblastn()
        .args(["-db", "tests/db_search/tslice"])
        .args(["-in_pssm", input.to_str().unwrap()])
        .args(["-num_threads", "1", "-outfmt", "5"])
        .arg("-export_search_strategy")
        .arg(&file)
        .run();
    assert_eq!(output.code, Some(0), "{}", output.stderr);
    assert_eq!(
        output.stdout,
        expected_losat_bytes(ncbi_file("db.xml.tbn.w6b1_annot_twin.out"))
    );
    assert_eq!(output.stderr, "");
    assert_eq!(
        std::fs::read(&file).unwrap(),
        ncbi_file("db.xml.tbn.w6b1_annot_twin.strat.asn")
    );
}
