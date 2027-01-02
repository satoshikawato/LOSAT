use super::*;
use crate::blastinput::app::{FormatChoice, ReportFormat};
use crate::common::{GapEditOp, Hit};
use crate::report::tabular::taxdb_warning_line;

fn hit(q: (usize, usize), s: (usize, usize), s_idx: u32) -> Hit {
    Hit {
        identity: 50.0,
        length: q.1 - q.0 + 1,
        mismatch: 2,
        q_start: q.0,
        q_end: q.1,
        s_start: s.0,
        s_end: s.1,
        e_value: 1.0e-10,
        bit_score: 40.5,
        num_ident: q.1 - q.0 - 1,
        query_length: 100,
        s_idx,
        raw_score: 90,
        ..Hit::blank()
    }
}

fn hit_list(hsp_lists: Vec<Vec<Hit>>, count: usize) -> BlastpHitList {
    BlastpHitList {
        hsplist_count: count,
        hsplist_max: hsp_lists.len(),
        worst_evalue: 0.0,
        low_score: 0,
        heapified: false,
        hsplist_array: hsp_lists
            .into_iter()
            .map(|hits| super::super::hsp::BlastpHspList {
                oid: hits[0].s_idx,
                query_index: 0,
                hsps: hits.into_iter().map(BlastpHsp::from_hit).collect(),
                best_evalue: 0.0,
            })
            .collect(),
        hsplist_current: 0,
        num_hits: 0,
    }
}

fn report(
    number: i32,
    fields: &str,
    app: BlastpApp,
    hit_lists: &[Option<BlastpHitList>],
) -> (String, String) {
    report_with(
        number,
        fields,
        app,
        hit_lists,
        &crate::algorithm::blastp::seqalign::EngineCounts::of_call(false),
    )
}

/// `report`, with the Seq-aligns' counts `engine_counts`.
fn report_with(
    number: i32,
    fields: &str,
    app: BlastpApp,
    hit_lists: &[Option<BlastpHitList>],
    engine_counts: &crate::algorithm::blastp::seqalign::EngineCounts,
) -> (String, String) {
    report_as(number, fields, (app, app), hit_lists, engine_counts)
}

/// `report_with` of the call of `app` whose report the formatter of `formatter_app` writes
/// (`BlastpTabular::formatter_app`; a domain section of deltablast's `-show_domain_hits`:
/// rpsblast's call, deltablast's formatter), whose refusals name `formatter_app`'s program.
fn report_as(
    number: i32,
    fields: &str,
    (app, formatter_app): (BlastpApp, BlastpApp),
    hit_lists: &[Option<BlastpHitList>],
    engine_counts: &crate::algorithm::blastp::seqalign::EngineCounts,
) -> (String, String) {
    let of_apps = (app, formatter_app);
    report_occurrences(number, fields, of_apps, hit_lists, engine_counts, None)
}

/// `report_as` whose queries are the pattern occurrences of the call's query `occurrences_of`
/// (`BlastpTabular::occurrences_of`).
fn report_occurrences(
    number: i32,
    fields: &str,
    (app, formatter_app): (BlastpApp, BlastpApp),
    hit_lists: &[Option<BlastpHitList>],
    engine_counts: &crate::algorithm::blastp::seqalign::EngineCounts,
    occurrences_of: Option<u32>,
) -> (String, String) {
    let format = ReportFormat::from_number(number).unwrap();
    let spec = TabularSpec::of_app(
        format,
        &FormatChoice {
            number,
            spec: fields.as_bytes().to_vec(),
            delimiter: Vec::new(),
        },
        app.request_kind(),
    )
    .unwrap();
    let ids: Vec<crate::algorithm::common::tabular::SubjectId> =
        vec![Some(Arc::from(&b"s1"[..])), Some(Arc::from(&b"s2"[..]))];
    let length = |s_idx: usize| 200 + s_idx;
    let tab = BlastpTabular {
        spec: &spec,
        app,
        program: formatter_app.name(),
        formatter_app,
        program_version: "PSIBLAST 2.17.0+",
        iteration: (app == BlastpApp::Psiblast).then_some(1),
        matrix: ScoringMatrix::Blosum62,
        query_ids: &[Arc::from(&b"q1"[..]), Arc::from(&b"q2"[..])],
        query_records: &[],
        query_titles: &[Arc::from(&b"q1 first"[..]), Arc::from(&b"q2"[..])],
        searched_lengths: &[100, 50],
        range_length: None,
        repeat_lengths: None,
        ungapped: false,
        database: b"User specified sequence set (Input: s.faa)",
        subjects: TabularSubjects::Records {
            records: &[],
            ids: &ids,
            accessions: &[],
            parsed: &[],
            length: &length,
            seen: Default::default(),
        },
        unsearched: &[false, true],
        hits_found: None,
        epilog: Some(2),
        taxdb_found: false,
        names: None,
        engine_counts,
        occurrences_of,
        query_other_coding: None,
    };
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let before = [crate::report::diag_log::Posts::of_lines(
        b"Warning: q1\n".to_vec(),
    )];
    let mut warnings = QueryWarnings::of_posts(&before, None, &mut err);
    write_blastp_tabular(&tab, hit_lists, &mut out, Some(&mut warnings), None, None).unwrap();
    drop(warnings);
    (
        String::from_utf8(out).unwrap(),
        String::from_utf8(err).unwrap(),
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1061-1091 (frames 1, `sstrand` N/A of a protein subject), c++/src/algo/blast/format/blastfmtutil.cpp
// :629-640 (`qcovs`, the union of the subject's HSPs; `qcovus` is blastn's only), tabular.cpp
// :1264-1298 (outfmt 7's lines: psiblast's round, no count for an unsearched batch) and the
// taxonomy database's warning of each formatter (tabular.cpp:1093-1104).
#[test]
fn rows_and_comment_lines_are_ncbis() {
    let lists = [
        Some(hit_list(
            vec![
                vec![hit((1, 40), (1, 40), 0), hit((31, 60), (101, 130), 0)],
                vec![hit((5, 14), (5, 14), 1)],
            ],
            1,
        )),
        None,
    ];
    let (out, err) = report(
        6,
        "qseqid sseqid slen qcovs qcovhsp qcovus sstrand frames stitle",
        BlastpApp::Blastp,
        &lists,
    );
    assert_eq!(
        out,
        "q1\ts1\t200\t60\t40\tN/A\tN/A\t1/1\tN/A\nq1\ts1\t200\t60\t30\tN/A\tN/A\t1/1\tN/A\n"
    );
    assert_eq!(err, "Warning: q1\n");
    let (out, err) = report(7, "qseqid sseqid sscinames", BlastpApp::Psiblast, &lists);
    assert_eq!(
        out,
        "# PSIBLAST 2.17.0+\n# Iteration: 1\n# Query: q1 first\n# Database: User specified sequence set (Input: s.faa)\n# Fields: query id, subject id, subject sci names\n# 2 hits found\nq1\ts1\tN/A\nq1\ts1\tN/A\n\
             # PSIBLAST 2.17.0+\n# Iteration: 1\n# Query: q2\n# Database: User specified sequence set (Input: s.faa)\n# BLAST processed 2 queries\n"
    );
    let warning = taxdb_warning_line("psiblast");
    assert_eq!(err, format!("Warning: q1\n{warning}{warning}{warning}"));
    // Outfmt 20's line of the field names is the driver's, before the search
    // (`report::tabular::write_field_names`): the report writes the rows.
    let (out, _) = report(20, "qseqid evalue", BlastpApp::Blastp, &lists);
    assert_eq!(out, "q1,1.00e-10\nq1,1.00e-10\n");
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:261-283
// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:979-1034
// A domain section of deltablast's `-show_domain_hits` is rpsblast's call that deltablast's
// formatter writes, in deltablast's run: NCBI's messages of the section name deltablast (NCBI
// BLAST+ 2.17.0, row `db.fqb.o3.dl.dsec.rc_rep.it1.18`: the organism report's posts of a
// `./.ncbirc` that repeats an entry, `[deltablast] Found multiple ...` in the domain section and
// in the `-db` report). The organism report's posts (`write_blastp_tax_report`, which named the
// call's rpsblast before: here the error that a lookup in the taxonomy database
// `offset_last_past_end` posts with the prefix of the `./.ncbirc` posts) and the taxonomy
// database's warning of the other tabular reports take the name from one place
// (`BlastpTabular::post_name`); rpsblast's own report names rpsblast.
#[test]
fn a_domain_sections_messages_name_deltablast() {
    use crate::report::tabular::{TabularNames, TabularTaxonomy};
    let counts = crate::algorithm::blastp::seqalign::EngineCounts::of_call(false);
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/seqdb/taxdb/offset_last_past_end");
    let names = || {
        TabularNames::for_report(
            crate::report::tax_report::TaxNamesDb::new(
                Arc::new(crate::seqdb::taxdb::LazyTaxDb::new(
                    crate::seqdb::SearchPath::new(&dir, Some(dir.as_os_str()), None),
                )),
                None,
                |error: crate::seqdb::SeqDbError, _: &str| anyhow::anyhow!("{error}"),
            ),
            Some("deltablast"),
        )
    };
    let spec = custom_tabular_spec("6 qseqid", BlastpApp::Rpsblast).unwrap();
    let ids: Vec<crate::algorithm::common::tabular::SubjectId> =
        vec![Some(Arc::from(&b"BL_ORD_ID:0"[..]))];
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"b_title"[..])];
    // The subject's taxid, whose lookup in that database posts the offset error.
    let taxonomy = [TabularTaxonomy {
        taxid: 99990,
        taxids: vec![99990],
    }];
    let parsed: Vec<Option<Arc<ParsedSubject>>> = vec![None];
    let loads = crate::report::db_subject::HitLoads::default();
    let caught = crate::report::query_bioseq::CaughtLength::of(None);
    let length = |_: usize| 300_usize;
    let lists = [Some(hit_list(vec![vec![hit((1, 40), (1, 40), 0)]], 1))];
    // The standard error of the organism report of the section's call (rpsblast's) that the
    // formatter of `formatter_app` writes.
    let organism_report_posts = |formatter_app: BlastpApp| {
        // A run's own: the warning comes once a run.
        let names = names();
        let tab = BlastpTabular {
            spec,
            app: BlastpApp::Rpsblast,
            program: formatter_app.name(),
            formatter_app,
            program_version: "DELTABLAST 2.17.0+",
            iteration: None,
            matrix: ScoringMatrix::Blosum62,
            query_ids: &[Arc::from(&b"q1"[..])],
            query_records: &[],
            query_titles: &[Arc::from(&b"q1 first"[..])],
            searched_lengths: &[100],
            range_length: None,
            repeat_lengths: None,
            ungapped: false,
            database: b"dg",
            subjects: TabularSubjects::Database {
                ids: &ids,
                accessions: &[],
                ordinals: &[0],
                oids: crate::seqdb::OidMap::unrestricted(),
                titles: &crate::report::subject_titles::SubjectTitle::texts(&titles),
                parsed: &parsed,
                sources: &[],
                length: &length,
                taxonomy: &taxonomy,
                loads: &loads,
                caught: &caught,
                pssm_read: None,
                before: crate::report::query_bioseq::PrefetchBefore::None,
                domain_loads: None,
                seen: Default::default(),
                held: None,
                rows_query: None,
            },
            unsearched: &[false],
            hits_found: None,
            epilog: None,
            taxdb_found: true,
            names: Some(&names),
            engine_counts: &counts,
            occurrences_of: None,
            query_other_coding: None,
        };
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let before = [crate::report::diag_log::Posts::of_lines(
            b"Warning: q1\n".to_vec(),
        )];
        let mut warnings = QueryWarnings::of_posts(&before, None, &mut err);
        let mut sink = crate::api::local_blast::OutputSink::Writer(&mut out);
        let mut writer = crate::cli::NcbiOstream::sink(&mut sink).unwrap();
        write_blastp_tax_report(
            &tab,
            &[100],
            &lists,
            &mut writer,
            Some(&mut warnings),
            false,
        )
        .unwrap();
        drop(writer);
        drop(warnings);
        String::from_utf8(err).unwrap()
    };
    for (formatter_app, name, other) in [
        (BlastpApp::Deltablast, "deltablast", "rpsblast"),
        (BlastpApp::Rpsblast, "rpsblast", "deltablast"),
    ] {
        let err = organism_report_posts(formatter_app);
        assert!(
            err.starts_with("Warning: q1\n")
                && err.contains(&crate::seqdb::taxdb::tests::short_btd_fixture(name))
                && !err.contains(&format!("[{other}]")),
            "{formatter_app:?}: {err}"
        );
        let (out, err) = report_as(
            6,
            "qseqid sscinames",
            (BlastpApp::Rpsblast, formatter_app),
            &[None, None],
            &counts,
        );
        assert_eq!(out, "");
        let warning = taxdb_warning_line(name);
        let posts = err
            .strip_prefix("Warning: q1\n")
            .unwrap_or_else(|| panic!("{err}"));
        assert!(
            !posts.is_empty() && posts.replace(&warning, "").is_empty(),
            "{formatter_app:?}: {err}"
        );
    }
}

// NCBI 2.17.0 (line RG F/d36 probes bp.f20at, bp.f6at, ps.f20at, ps.f6at, ps.f7comma,
// rps.f10at, rps.f6at): blastp's reports take `delim=`, psiblast's and rpsblast's keep the
// format's delimiter, and their `6 delim=@` and `7 delim=,` are the default reports; the value
// is the command line's or the library's as given.
#[test]
fn the_spec_is_the_apps_formatters() {
    let spec = custom_tabular_spec("20 delim=@ qseqid evalue", BlastpApp::Blastp).unwrap();
    assert_eq!(
        (spec.kind, spec.delimiter.as_slice()),
        (TabularKind::CsvWithHeader, b"@".as_slice())
    );
    assert_eq!(
        custom_tabular_spec("6 delim=@", BlastpApp::Blastp).map(|spec| spec.delimiter.as_slice()),
        Some(b"@".as_slice())
    );
    assert_eq!(
        custom_tabular_spec("10 delim=@ qseqid", BlastpApp::Blastp)
            .map(|spec| spec.delimiter.as_slice()),
        Some(b"@".as_slice())
    );
    for app in [BlastpApp::Psiblast, BlastpApp::Rpsblast] {
        let spec = custom_tabular_spec("20 delim=@ qseqid evalue", app).unwrap();
        assert_eq!(
            (spec.kind, spec.delimiter.as_slice(), spec.fields.len()),
            (TabularKind::CsvWithHeader, b",".as_slice(), 2),
            "{app:?}"
        );
        let spec = custom_tabular_spec("10 delim=@ qseqid", app).unwrap();
        assert_eq!(spec.delimiter, b",", "{app:?}");
        assert!(custom_tabular_spec("6 delim=@", app).is_none(), "{app:?}");
        assert!(custom_tabular_spec("7 delim=,", app).is_none(), "{app:?}");
        assert!(custom_tabular_spec("6", app).is_none(), "{app:?}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:773-780 (an ungapped HSP's
// `align_length` is the length of its query range): an HSP of length 0 is one row whose
// `qend` is `qstart - 1`, with 0.000 identity and no coverage; `qcovs` leaves it out.
#[test]
fn an_hsp_of_length_zero_is_a_row_that_covers_nothing() {
    let mut empty = hit((3, 4), (24, 25), 0);
    empty.length = 0;
    empty.q_end = 2;
    empty.s_end = 23;
    empty.num_ident = 0;
    empty.mismatch = 0;
    empty.identity = 0.0;
    let lists = [
        Some(hit_list(vec![vec![hit((31, 60), (101, 130), 0), empty]], 1)),
        None,
    ];
    let (out, _) = report(
        6,
        "qseqid sseqid pident length qstart qend sstart send qcovs qcovhsp",
        BlastpApp::Blastp,
        &lists,
    );
    assert_eq!(
        out,
        "q1\ts1\t93.333\t30\t31\t60\t101\t130\t30\t30\nq1\ts1\t0.000\t0\t3\t2\t24\t23\t30\t0\n"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:168-246
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1222-1226
// A row prints its Seq-align's ends (the starts plus the edit script), `qcovs` covers the
// Seq-aligns' query ranges, and `qcovhsp` is the HSP's own span (`hsp_percent_coverage` of the
// BlastHSP): a PHI-BLAST HSP of a long subject's merged parts whose Seq-align runs past the
// query's end (review PS8a-2 B1: NCBI's `1 442 ... qcovhsp 100 qcovs 103` for a query of 429)
// or ends after its own ends inside the query (B2).
#[test]
fn a_row_prints_its_seqalign_ends_and_its_own_coverage() {
    let mut past = hit((1, 100), (1, 100), 0);
    past.gap_info = Some(vec![GapEditOp::Sub(100), GapEditOp::Ins(13)]);
    past.length = 113;
    let mut inside = hit((19, 48), (101, 130), 0);
    inside.gap_info = Some(vec![GapEditOp::Sub(40)]);
    inside.length = 40;
    let mut list = hit_list(vec![vec![past, inside]], 1);
    for hsp in &mut list.hsplist_array[0].hsps {
        hsp.seqalign_ends_from_ops = true;
    }
    let lists = [Some(list), None];
    let (out, _) = report(
        6,
        "qseqid qstart qend sstart send qcovs qcovhsp",
        BlastpApp::Psiblast,
        &lists,
    );
    assert_eq!(
        out,
        "q1\t1\t113\t1\t100\t113\t100\nq1\t19\t58\t101\t140\t113\t30\n"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-910
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:739-818
// PHI-BLAST's Seq-aligns count no identities (`EngineCounts::of_call`), and NCBI 2.17.0 prints that
// 0 for `nident` alone (psiblast `-phi_pattern` `-outfmt "6 qseqid sseqid nident"`, line DBID phirc
// probe f6n: `qp1 NP_100001.1 0`). LOSAT prints the count that `pident` in the same table shows,
// as another search's (`TabularSpec::shows_counts`).
#[test]
fn phi_blasts_nident_alone_is_its_count() {
    let lists = [
        Some(hit_list(vec![vec![hit((1, 40), (1, 40), 0)]], 1)),
        None,
    ];
    let fields = "qseqid sseqid nident";
    let phi = crate::algorithm::blastp::seqalign::EngineCounts::of_call(true);
    let (out, _) = report_with(6, fields, BlastpApp::Psiblast, &lists, &phi);
    assert_eq!(out, "q1\ts1\t38\n");
    let (out, _) = report(6, fields, BlastpApp::Psiblast, &lists);
    assert_eq!(out, "q1\ts1\t38\n");
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-910
// `nident` alone where Seq-ids meet: the reports count another record's letters for the second
// subject (a holder's or a found query's, `EngineCounts::note_other`), which is not the hit's
// count. With the engine's count of 0 its row keeps that 0 and the frames 0, as NCBI 2.17.0 prints
// them (rows `db.hr2.ps.phi.ng.6n` and `db.hr2.ps.phi.x7.6n`), and the first subject's shows its
// count (`TabularSpec::keeps_engine_count`); with identities both show the rows' count.
#[test]
fn nident_alone_counts_no_other_records_letters() {
    use crate::algorithm::blastp::seqalign::EngineCounts;
    let lists = [
        Some(hit_list(
            vec![
                vec![hit((1, 40), (1, 40), 0)],
                vec![hit((5, 14), (5, 14), 1)],
            ],
            2,
        )),
        None,
    ];
    let table = |fields: &str, phi: bool| {
        let apps = (BlastpApp::Psiblast, BlastpApp::Psiblast);
        let mut counts = EngineCounts::of_call(phi);
        counts.note_other(0, 1);
        report_as(6, fields, apps, &lists, &counts).0
    };
    let alone = "sseqid nident frames";
    assert_eq!(table(alone, true), "s1\t38\t1/1\ns2\t0\t0/0\n");
    assert_eq!(table(alone, false), "s1\t38\t1/1\ns2\t8\t1/1\n");
    // Another field of the alignment opens NCBI's block: the counts of the letters shown.
    let opened = "sseqid nident frames length";
    assert_eq!(table(opened, true), "s1\t38\t1/1\t40\ns2\t8\t1/1\t10\n");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2039-2057
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-910
// PHI-BLAST's tables number their rows by the pattern's occurrences, while the pairs whose counts
// are another record's are the call's queries' (`EngineCounts::shows_other`): each occurrence of
// the call's query 0 keeps the 0 of the subject that the scope finds as another record in its
// reports, and no occurrence of its query 1 does, whose reports show the hit's own letters
// (review 1 of #2632: occurrence 2 asked for the call's query 1).
#[test]
fn every_occurrence_asks_for_the_records_of_its_own_query() {
    let list = |occurrence: u32| {
        let mut hit = hit((1, 40), (1, 40), 0);
        hit.q_idx = occurrence;
        Some(hit_list(vec![vec![hit]], 1))
    };
    let lists = [list(0), list(1)];
    let mut counts = crate::algorithm::blastp::seqalign::EngineCounts::of_call(true);
    counts.note_other(0, 0);
    let table = |occurrences_of: Option<u32>| {
        let (apps, fields) = ((BlastpApp::Psiblast, BlastpApp::Psiblast), "sseqid nident");
        report_occurrences(6, fields, apps, &lists, &counts, occurrences_of).0
    };
    assert_eq!(table(Some(0)), "s1\t0\ns1\t0\n");
    assert_eq!(table(Some(1)), "s1\t38\ns1\t38\n");
    // The call's own lists: each query's pair.
    assert_eq!(table(None), "s1\t0\ns1\t38\n");
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:891-898
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:252-256
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
// deltablast `-db pdbdual -rpsdb pdbdualdomn -show_domain_hits` with the prefetch off (NCBI
// BLAST+ 2.17.0, `-outfmt "6 qseqid slen"`): the row of `pdbdual`'s dual record (OID 1, 220
// long), whose own load throws, shows `slen` 200, that of the domain database's sequence that its
// lookup gives for `pdb|1AB1|A` (`sequence::GetLength` asks the domain loader first, whether that
// loader keeps the sequence or not), as the XML2 and JSON `Hit` does. Without a domain database
// the record's own 220; a row that reads the subject block (`sseqid`) loads the subject, and the
// `catch` of the throw leaves `slen` 0. A row of `slen` alone loads nothing (no throw recorded,
// `HitLoads::default`), one after a load that threw in the report reads the same length.
#[test]
fn the_slen_of_a_subject_whose_load_throws_reads_the_domain_database_first() {
    use crate::report::db_subject::{AfterThrow, HitLoads, LoadsBefore, RunThrow};
    use crate::report::query_bioseq::CaughtLength;
    fn pdbchain(name: &str) -> crate::seqdb::SeqDb {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/pdbchain")
            .join(name);
        crate::seqdb::SeqDb::open(path.to_str().unwrap(), crate::seqdb::SeqType::Protein).unwrap()
    }
    let dual_db = pdbchain("pdbdual");
    let set = crate::algorithm::common::database::bioseq_lines(&dual_db, 1).unwrap();
    let parsed = vec![Some(Arc::new(ParsedSubject::new(set).unwrap()))];
    assert!(parsed[0].as_deref().unwrap().bioseq_load_throws());
    let unread = HitLoads::default();
    let thrown = HitLoads::of(
        LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::WritesRow)),
        [(true, vec![Some(0)])],
        |rank: usize| parsed[rank].as_deref(),
        |_, _| 0,
    );
    assert!(unread.thrown_in(0, 0).is_none() && thrown.thrown_in(0, 0).is_some());
    let ids: Vec<crate::algorithm::common::tabular::SubjectId> =
        vec![Some(Arc::from(&b"pdb|1AB1|A"[..]))];
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"dual"[..])];
    let length = |_: usize| 220_usize;
    let slen = |domain: Option<&str>, loads: &HitLoads, fields: &str| {
        let domain_db = domain.map(pdbchain);
        let caught = CaughtLength::of(domain_db.as_ref());
        let subjects = TabularSubjects::Database {
            ids: &ids,
            accessions: &[],
            ordinals: &[1],
            oids: crate::seqdb::OidMap::unrestricted(),
            titles: &crate::report::subject_titles::SubjectTitle::texts(&titles),
            parsed: &parsed,
            sources: &[],
            length: &length,
            taxonomy: &[],
            loads,
            caught: &caught,
            pssm_read: None,
            before: crate::report::query_bioseq::PrefetchBefore::None,
            domain_loads: None,
            seen: Default::default(),
            held: None,
            rows_query: None,
        };
        let spec = custom_tabular_spec(fields, BlastpApp::Deltablast).unwrap();
        // A local, dropped before the subjects and the lookups that its values borrow.
        let values = subjects
            .values(
                0,
                0,
                None,
                spec,
                "DELTABLAST",
                None,
                subjects.light_length(spec),
            )
            .unwrap();
        values.length
    };
    for (name, loads) in [("unread", &unread), ("thrown", &thrown)] {
        assert_eq!(
            slen(Some("pdbdualdomn"), loads, "6 qseqid slen"),
            200,
            "{name}"
        );
        assert_eq!(
            slen(Some("pdbdualdoms"), loads, "6 qseqid slen"),
            200,
            "{name}"
        );
        assert_eq!(
            slen(Some("pdbdualdom"), loads, "6 qseqid slen"),
            220,
            "{name}"
        );
        assert_eq!(slen(None, loads, "6 qseqid slen"), 220, "{name}");
    }
    assert_eq!(
        slen(Some("pdbdualdomn"), &thrown, "6 qseqid sseqid slen"),
        0
    );
    assert_eq!(slen(None, &thrown, "6 qseqid sseqid slen"), 0);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:891-898
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:291
// deltablast `-db pdbdual -rpsdb pdbdualdomn -show_domain_hits`, a `-db` sequence whose load does
// not throw and whose Seq-align id (`pdb|1AB1|A`, 220 long in `-db`) the domain database holds
// 200 long (NCBI BLAST+ 2.17.0, `-outfmt "6 qseqid slen"`, probe `dualnorm`): with the prefetch off,
// round 1 of the batch writes `slen` 200 (nothing holds the sequence, the domain loader is asked
// first), round 2 writes 220 (round 1's PSSM loaded it); with the prefetch on, 220 (the prefetch
// holds `-db`'s Bioseq). LOSAT writes the first round's 200, the prefetch's 220 and a later round's
// 220 where an earlier round of the query included the subject (its PSSM read it into the scope
// that the query's rounds keep: round 3 after round 1's set, whether round 2's holds it or not),
// and refuses what it does not follow: a later round without the prefetch whose earlier rounds did
// not include the subject, a field that reads the sequence, loads not made by a call's walk. A
// domain database without the id, or of the same length, gives 220.
#[test]
fn the_slen_of_a_loaded_subject_reads_the_domain_database_where_nothing_holds_it() {
    use crate::report::db_subject::{AfterThrow, HitLoads, LoadsBefore, RunThrow};
    use crate::report::query_bioseq::CaughtLength;
    fn pdbchain(name: &str) -> crate::seqdb::SeqDb {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/pdbchain")
            .join(name);
        crate::seqdb::SeqDb::open(path.to_str().unwrap(), crate::seqdb::SeqType::Protein).unwrap()
    }
    let ids = crate::seqid::parse::parse_ids(b"pdb|1AB1|A", 0, &mut |_| {})
        .unwrap()
        .into_iter()
        .flatten()
        .collect();
    let subject = ParsedSubject::new(crate::seqid::DeflineSet {
        deflines: vec![crate::seqid::BlastDefline {
            title: Some(b"loaded".to_vec()),
            ids,
            ..Default::default()
        }],
        utf8: false,
    })
    .unwrap();
    assert!(!subject.bioseq_load_throws());
    assert_eq!(subject.read_length(220), 220);
    let parsed = vec![Some(Arc::new(subject))];
    // One query's report: its batch's prefetch on (`one_by_one` false) or off.
    let loads = |one_by_one: bool| {
        HitLoads::of(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::WritesRow)),
            [(one_by_one, vec![Some(0)])],
            |rank: usize| parsed[rank].as_deref(),
            |_, _| 0,
        )
    };
    let (prefetched, one_by_one, unwalked) = (loads(false), loads(true), HitLoads::default());
    assert!(prefetched.thrown_in(0, 0).is_none() && one_by_one.thrown_in(0, 0).is_none());
    assert!(unwalked.prefetch_of_report(0).is_none());
    let ids: Vec<crate::algorithm::common::tabular::SubjectId> =
        vec![Some(Arc::from(&b"pdb|1AB1|A"[..]))];
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"loaded"[..])];
    let length = |_: usize| 220_usize;
    // `pssm_read`: an earlier round's PSSM read the subject (the subject is in the inclusion set of
    // some round before, `IterationState::ever_found`).
    let slen_of = |parsed: &[Option<Arc<ParsedSubject>>],
                   domain: Option<&str>,
                   loads: &HitLoads,
                   fields: &str,
                   iteration: Option<u32>,
                   pssm_read: &[bool]| {
        let domain_db = domain.map(pdbchain);
        let caught = CaughtLength::of(domain_db.as_ref());
        let sets = earlier_sets(pssm_read, parsed, &[0]);
        let subjects = TabularSubjects::Database {
            ids: &ids,
            accessions: &[],
            ordinals: &[0],
            oids: crate::seqdb::OidMap::unrestricted(),
            titles: &crate::report::subject_titles::SubjectTitle::texts(&titles),
            parsed,
            sources: &[],
            length: &length,
            taxonomy: &[],
            loads,
            caught: &caught,
            pssm_read: Some(&sets),
            before: crate::report::query_bioseq::PrefetchBefore::None,
            domain_loads: None,
            seen: Default::default(),
            held: None,
            rows_query: None,
        };
        let spec = custom_tabular_spec(fields, BlastpApp::Deltablast).unwrap();
        // A local, dropped before the subjects and the lookups that its values borrow.
        let values = subjects.values(
            0,
            0,
            None,
            spec,
            "DELTABLAST",
            iteration,
            subjects.light_length(spec),
        );
        values
            .map(|values| values.length)
            .map_err(|refusal| refusal.to_string())
    };
    let slen_read = |domain: Option<&str>,
                     loads: &HitLoads,
                     fields: &str,
                     iteration: Option<u32>,
                     pssm_read: &[bool]| {
        slen_of(&parsed, domain, loads, fields, iteration, pssm_read)
    };
    let slen = |domain: Option<&str>, loads: &HitLoads, fields: &str, iteration: Option<u32>| {
        slen_read(domain, loads, fields, iteration, &[])
    };
    let domn = Some("pdbdualdomn");
    let light = "6 qseqid slen";
    // deltablast's one round (`None`) and round 1 of more.
    for iteration in [None, Some(1)] {
        assert_eq!(slen(domn, &one_by_one, light, iteration), Ok(200));
        assert_eq!(slen(domn, &prefetched, light, iteration), Ok(220));
        assert_eq!(
            slen(Some("pdbdualdom"), &one_by_one, light, iteration),
            Ok(220)
        );
        assert_eq!(slen(None, &one_by_one, light, iteration), Ok(220));
    }
    assert_eq!(slen(domn, &prefetched, light, Some(2)), Ok(220));
    // Round 2 without the prefetch: round 1's PSSM read the subject into the query's scope.
    assert_eq!(
        slen_read(domn, &one_by_one, light, Some(2), &[true]),
        Ok(220)
    );
    assert_eq!(slen_read(domn, &unwalked, light, Some(3), &[true]), Ok(220));
    // Round 3 without the prefetch, the subject in round 1's set and not in round 2's: round 1's
    // PSSM read it, and the query's scope keeps it.
    assert_eq!(
        slen_read(domn, &one_by_one, light, Some(3), &[true]),
        Ok(220)
    );
    assert!(slen_read(domn, &one_by_one, light, Some(3), &[false])
        .unwrap_err()
        .contains("the prefetch or report of an earlier round of the query batch"));
    assert!(slen_read(domn, &one_by_one, light, Some(2), &[false])
        .unwrap_err()
        .contains("an earlier round of the query batch"));
    for (loads, fields, iteration, why) in [
        (
            &one_by_one,
            light,
            Some(2),
            "an earlier round of the query batch",
        ),
        (
            &one_by_one,
            "6 qseqid slen sseq",
            None,
            "a field of the report reads",
        ),
        (&unwalked, light, None, "prefetch is unknown"),
    ] {
        let refusal = slen(domn, loads, fields, iteration).unwrap_err();
        assert!(
            refusal.contains("the slen of pdb|1AB1|A") && refusal.contains(why),
            "{refusal}"
        );
    }
    // A row that reads the subject's ids or title loads it: `-db`'s length, as before.
    assert_eq!(
        slen(domn, &one_by_one, "6 qseqid sseqid slen", None),
        Ok(220)
    );
    assert_eq!(
        slen(domn, &unwalked, "6 qseqid sseqid slen", Some(2)),
        Ok(220)
    );
    // `pdbonly`'s first record, of the same id, gives an empty handle: no prefetch and no PSSM
    // loads a Bioseq for it, so the domain loader is asked first whatever ran before (NCBI BLAST+
    // 2.17.0, `-db pdbonly -rpsdb pdbdualdomn`, prefetch on, rounds 1 and 2: 200).
    let set = crate::algorithm::common::database::bioseq_lines(&pdbchain("pdbonly"), 0).unwrap();
    let empty = vec![Some(Arc::new(ParsedSubject::new(set).unwrap()))];
    let subject = empty[0].as_deref().unwrap();
    assert!(subject.empty_handle() && !subject.bioseq_load_throws());
    for (loads, iteration, read) in [
        (&prefetched, None, false),
        (&one_by_one, None, false),
        (&prefetched, Some(2), true),
        (&one_by_one, Some(2), true),
        (&one_by_one, Some(3), false),
    ] {
        let length =
            |domain: Option<&str>| slen_of(&empty, domain, loads, light, iteration, &[read]);
        assert_eq!(length(domn), Ok(200), "{iteration:?} {read}");
        assert_eq!(length(Some("pdbdualdom")), Ok(220), "{iteration:?} {read}");
        assert_eq!(length(None), Ok(220), "{iteration:?} {read}");
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:522-532,836-877
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:891-898
// deltablast `-show_domain_hits`: a domain section's subject whose `-db` load throws, after which
// NCBI's run of each format of the call alone goes on (`HitLoads::note_section_throws`): its row
// is NCBI's `catch` of `GetBioseqHandle` (`SubjectValues::thrown`: the Seq-align id alone, which
// keeps the subject id of the row before, and `slen` 0, the `catch` returning before the length's
// read), not the empty handle's form, where only `-db`'s build of the Bioseq throws
// (`ThrownLookup::bioseq_only`); a row of `slen` alone writes the length that
// `sequence::GetLength` reads from the domain loader, the record's own (NCBI BLAST+ 2.17.0,
// `-outfmt "6 qseqid slen"`: `qdn 200`, rc 0), and does not end the run; a subject not noted has
// its own values.
#[test]
fn a_domain_section_subject_whose_db_load_throws_writes_the_catch_of_the_load() {
    use crate::report::db_subject::HitLoads;
    use crate::report::query_bioseq::CaughtLength;
    let ids = crate::seqid::parse::parse_ids(b"pdb|1AB1|A", 0, &mut |_| {})
        .unwrap()
        .into_iter()
        .flatten()
        .collect();
    let subject = ParsedSubject::new(crate::seqid::DeflineSet {
        deflines: vec![crate::seqid::BlastDefline {
            title: Some(b"loaded".to_vec()),
            ids,
            ..Default::default()
        }],
        utf8: false,
    })
    .unwrap();
    let parsed = vec![Some(Arc::new(subject))];
    let ids: Vec<crate::algorithm::common::tabular::SubjectId> =
        vec![Some(Arc::from(&b"pdb|1AB1|A"[..]))];
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"loaded"[..])];
    let length = |_: usize| 220_usize;
    let caught = CaughtLength::of(None);
    let custom = custom_tabular_spec("6 qseqid sseqid slen evalue", BlastpApp::Deltablast).unwrap();
    let alone = custom_tabular_spec("6 qseqid slen", BlastpApp::Deltablast).unwrap();
    // The row's subject id, length and, where it is a load's throw (`FailedValues::thrown`),
    // whether only the build of the Bioseq throws.
    let row = |loads: &HitLoads, spec: &TabularSpec| {
        let subjects = TabularSubjects::Database {
            ids: &ids,
            accessions: &[],
            ordinals: &[0],
            oids: crate::seqdb::OidMap::unrestricted(),
            titles: &crate::report::subject_titles::SubjectTitle::texts(&titles),
            parsed: &parsed,
            sources: &[],
            length: &length,
            taxonomy: &[],
            loads,
            caught: &caught,
            pssm_read: None,
            before: crate::report::query_bioseq::PrefetchBefore::None,
            domain_loads: None,
            seen: Default::default(),
            held: None,
            rows_query: None,
        };
        // A local, dropped before the subjects and the lookups that its values borrow.
        let values = subjects.values(
            0,
            0,
            None,
            spec,
            "DELTABLAST",
            None,
            subjects.light_length(spec),
        );
        values
            .map(|values| {
                let thrown = (values.failed.as_ref())
                    .and_then(|failed| failed.thrown)
                    .map(|(_, _, bioseq_only)| bioseq_only);
                (values.id.to_vec(), values.length, thrown)
            })
            .map_err(|refusal| refusal.to_string())
    };
    let mut section = HitLoads::default();
    section.note_section_throws(&[0]);
    assert!(section.thrown(0).is_none() && section.section_thrown(0).is_some());
    assert_eq!(row(&section, custom), Ok((Vec::new(), 0, Some(true))));
    assert_eq!(row(&section, alone), Ok((Vec::new(), 220, Some(true))));
    // The row of `slen` alone goes on where only the Bioseq's build throws, and would end the
    // run at a throw of the lookup (`TabularWriter::ends_run`).
    let program = crate::blastinput::app::Program::Blastp;
    assert_eq!(alone.row_throw_for(program, 1, true), None);
    assert_eq!(
        alone.row_throw_for(program, 1, false),
        Some(crate::report::db_subject::AfterThrow::EndsRun)
    );
    for spec in [custom, alone] {
        assert_eq!(
            row(&HitLoads::default(), spec),
            Ok((b"pdb|1AB1|A".to_vec(), 220, None))
        );
    }
    // The key follows the walk's renaming, as the other answers' do.
    let renamed = section.renamed(|old| Some(old + 1));
    assert!(renamed.section_thrown(0).is_none() && renamed.section_thrown(1).is_some());
}

// The union of the earlier rounds' sets (`TabularSubjects::Database`'s `pssm_read`) that holds
// the subjects of an unrestricted database `parsed` at the subject indices where `read` is true,
// by their keys (`SetKey::of_database`; `ordinals`: the subjects' OIDs).
fn earlier_sets(
    read: &[bool],
    parsed: &[Option<Arc<ParsedSubject>>],
    ordinals: &[u32],
) -> InclusionSet {
    (read.iter().enumerate())
        .filter(|&(_, &taken)| taken)
        .map(|(at, _)| {
            SetKey::of_database(
                parsed[at].as_deref().map(|subject| subject.alignment_id()),
                || ordinals[at],
            )
        })
        .collect()
}

// What the scope of a report's batch holds of a sequence whose load does not throw when a row
// reads its length alone (`HeldBioseq::of`): the prefetch's `-db` Bioseq where it runs and does
// not fail, or the one that the PSSM of an earlier round of the query read; nothing without them
// in the batch's first round where no row reads the sequence and no `-db` prefetch ran before (a
// domain section with one round after a `-db` prefetch that did not run); else what LOSAT does
// not follow.
#[test]
fn the_scope_of_a_batch_holds_the_prefetched_bioseq_or_nothing() {
    use crate::report::db_subject::ReportRead;
    use crate::report::query_bioseq::{HeldBioseq, PrefetchBefore};
    use crate::report::tabular::SubjectFetch;
    let read = |one_by_one: bool, prefetch_fails: bool| ReportRead {
        one_by_one,
        batch: Some(0),
        prefetch_fails,
    };
    let never = SubjectFetch::Never;
    let none = PrefetchBefore::None;
    let db_off = PrefetchBefore::Db(read(true, false));
    assert_eq!(
        HeldBioseq::of(Some(read(false, false)), || never, true, || false, || none),
        HeldBioseq::Loaded
    );
    assert_eq!(
        HeldBioseq::of(
            Some(read(false, false)),
            || SubjectFetch::Every,
            false,
            || false,
            || none
        ),
        HeldBioseq::Loaded
    );
    // A domain section whose own prefetch runs after `-db`'s.
    assert_eq!(
        HeldBioseq::of(
            Some(read(false, false)),
            || never,
            true,
            || false,
            || PrefetchBefore::Unknown
        ),
        HeldBioseq::Loaded
    );
    // Round 2 or later, where an earlier round of the query read the sequence for its PSSM.
    for report in [None, Some(read(true, false)), Some(read(true, true))] {
        for fetch in [never, SubjectFetch::Every] {
            assert_eq!(
                HeldBioseq::of(report, || fetch, false, || true, || none),
                HeldBioseq::Loaded
            );
        }
    }
    for before in [none, db_off] {
        assert_eq!(
            HeldBioseq::of(Some(read(true, false)), || never, true, || false, || before),
            HeldBioseq::Nothing
        );
    }
    for held in [
        HeldBioseq::of(None, || never, true, || false, || none),
        HeldBioseq::of(Some(read(true, true)), || never, true, || false, || none),
        HeldBioseq::of(
            Some(read(true, false)),
            || SubjectFetch::Every,
            true,
            || false,
            || none,
        ),
        HeldBioseq::of(
            Some(read(true, false)),
            || SubjectFetch::WithIdentities,
            true,
            || false,
            || none,
        ),
        HeldBioseq::of(Some(read(true, false)), || never, false, || false, || none),
        HeldBioseq::of(
            Some(read(true, false)),
            || never,
            true,
            || false,
            || PrefetchBefore::Db(read(false, false)),
        ),
        HeldBioseq::of(
            Some(read(true, false)),
            || never,
            true,
            || false,
            || PrefetchBefore::Db(read(true, true)),
        ),
        HeldBioseq::of(
            Some(read(true, false)),
            || never,
            true,
            || false,
            || PrefetchBefore::Unknown,
        ),
    ] {
        assert!(matches!(held, HeldBioseq::Untold(_)), "{held:?}");
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:891-898
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
// deltablast `-db dbs -rpsdb deltatest -show_domain_hits -outfmt "6 qseqid slen evalue"` with
// `PRE_FETCH_SEQS_LIMIT=0` (NCBI BLAST+ 2.17.0): `dbs`' sequences have no parsed Seq-ids, and the
// domain loader answers their Seq-align id `gnl|BL_ORD_ID|N` by its own OID N, kept or not: the
// rows of `dbs`' OIDs 0 and 1 (369 and 359 long) show 364 and 369, `deltatest`'s OIDs 0 and 1;
// with the prefetch on, 369 and 359 (the prefetch holds `-db`'s Bioseqs). A subject at an OID that
// the domain database lacks (`dbs`' OID 3, 1203 long; `deltatest` has 3 sequences) shows its own
// length, as without a domain database. In a later round without the prefetch, a subject that an
// earlier round included (its PSSM read it) shows its own length; another one is refused.
#[test]
fn the_slen_of_a_subject_without_parsed_ids_reads_the_domain_database_by_its_oid() {
    use crate::report::db_subject::{AfterThrow, HitLoads, LoadsBefore, RunThrow};
    use crate::report::query_bioseq::{CaughtLength, PrefetchBefore};
    fn delta(name: &str) -> crate::seqdb::SeqDb {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/delta")
            .join(name);
        crate::seqdb::SeqDb::open(path.to_str().unwrap(), crate::seqdb::SeqType::Protein).unwrap()
    }
    let deltatest = delta("deltatest");
    let parsed: Vec<Option<Arc<ParsedSubject>>> = vec![None];
    let loads = |one_by_one: bool| {
        HitLoads::of(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::WritesRow)),
            [(one_by_one, vec![Some(0)])],
            |rank: usize| parsed[rank].as_deref(),
            |_, _| 0,
        )
    };
    let (prefetched, one_by_one) = (loads(false), loads(true));
    let ids: Vec<crate::algorithm::common::tabular::SubjectId> =
        vec![Some(Arc::from(&b"BL_ORD_ID:0"[..]))];
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"unparsed"[..])];
    let slen = |(ordinal, own): (u32, usize),
                domain: bool,
                loads: &HitLoads,
                iteration: Option<u32>,
                pssm_read: &[bool]| {
        let caught = CaughtLength::of(domain.then_some(&deltatest));
        let length = move |_: usize| own;
        let ordinals = [ordinal];
        let sets = earlier_sets(pssm_read, &parsed, &ordinals);
        let subjects = TabularSubjects::Database {
            ids: &ids,
            accessions: &[],
            ordinals: &ordinals,
            oids: crate::seqdb::OidMap::unrestricted(),
            titles: &crate::report::subject_titles::SubjectTitle::texts(&titles),
            parsed: &parsed,
            sources: &[],
            length: &length,
            taxonomy: &[],
            loads,
            caught: &caught,
            pssm_read: Some(&sets),
            before: PrefetchBefore::None,
            domain_loads: None,
            seen: Default::default(),
            held: None,
            rows_query: None,
        };
        let spec = custom_tabular_spec("7 qseqid slen evalue", BlastpApp::Deltablast).unwrap();
        // A local, dropped before the subjects and the lookups that its values borrow.
        let values = subjects.values(
            0,
            0,
            None,
            spec,
            "DELTABLAST",
            iteration,
            subjects.light_length(spec),
        );
        values
            .map(|values| values.length)
            .map_err(|refusal| refusal.to_string())
    };
    let (oid0, oid1, oid3) = ((0, 369), (1, 359), (3, 1203));
    for iteration in [None, Some(1)] {
        assert_eq!(slen(oid0, true, &one_by_one, iteration, &[]), Ok(364));
        assert_eq!(slen(oid1, true, &one_by_one, iteration, &[]), Ok(369));
        assert_eq!(slen(oid0, true, &prefetched, iteration, &[]), Ok(369));
        assert_eq!(slen(oid1, true, &prefetched, iteration, &[]), Ok(359));
        assert_eq!(slen(oid3, true, &one_by_one, iteration, &[]), Ok(1203));
        assert_eq!(slen(oid0, false, &one_by_one, iteration, &[]), Ok(369));
    }
    assert_eq!(slen(oid0, true, &one_by_one, Some(2), &[true]), Ok(369));
    assert_eq!(slen(oid1, true, &one_by_one, Some(2), &[true]), Ok(359));
    assert_eq!(slen(oid3, true, &one_by_one, Some(2), &[false]), Ok(1203));
    // Round 3, the subject included in round 1 and not in round 2.
    assert_eq!(slen(oid0, true, &one_by_one, Some(3), &[true]), Ok(369));
    let refusal = slen(oid0, true, &one_by_one, Some(2), &[false]).unwrap_err();
    assert!(
        refusal.contains("the slen of gnl|BL_ORD_ID|0")
            && refusal.contains("(369 in the -db database)")
            && refusal.contains("(364)")
            && refusal.contains("an earlier round of the query batch"),
        "{refusal}"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:891-898
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:363-368
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:405-417
// deltablast `-db pg -rpsdb dg -show_domain_hits -outfmt "7 qseqid slen evalue"` (NCBI BLAST+
// 2.17.0): the domain section's row of `dg`'s `lcl|777 ^A gi|777` (18 long), whose Bioseq NCBI's
// scope takes from `-db`'s `gi|777` (20 long, the holder), shows 18 with
// `PRE_FETCH_SEQS_LIMIT=0`, and with rounds also with the prefetch on (NCBI formats the sections
// before any prefetch, so the section's call reads one by one at its limit 0): the domain loader
// answers the Seq-align id first and nothing holds the sequence. With one round and the prefetch
// on, 20 (the section's prefetch holds `-db`'s Bioseq). With one round, `-db`'s prefetch runs
// before the section's: where it runs or fails while the section's does not, or where LOSAT does
// not know it, the row is refused.
#[test]
fn the_slen_of_a_domain_sections_light_row_reads_the_domain_database_first() {
    use crate::report::db_subject::{AfterThrow, HitLoads, LoadsBefore, ReportRead, RunThrow};
    use crate::report::query_bioseq::{CaughtLength, PrefetchBefore};
    fn dlz(name: &str) -> crate::seqdb::SeqDb {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/dlz")
            .join(name);
        crate::seqdb::SeqDb::open(path.to_str().unwrap(), crate::seqdb::SeqType::Protein).unwrap()
    }
    let dg = dlz("dg");
    let set = crate::algorithm::common::database::bioseq_lines(&dg, 1).unwrap();
    let subject = ParsedSubject::new(set).unwrap();
    assert!(!subject.bioseq_load_throws());
    let parsed = vec![Some(Arc::new(subject))];
    let loads = |one_by_one: bool| {
        HitLoads::of(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::WritesRow)),
            [(one_by_one, vec![Some(0)])],
            |rank: usize| parsed[rank].as_deref(),
            |_, _| 0,
        )
    };
    let (prefetched, one_by_one) = (loads(false), loads(true));
    let ids: Vec<crate::algorithm::common::tabular::SubjectId> =
        vec![Some(Arc::from(&b"gi|777"[..]))];
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b""[..])];
    // The holder's length: `-db`'s `gi|777`.
    let length = |_: usize| 20_usize;
    let slen = |loads: &HitLoads, before: PrefetchBefore| {
        let caught = CaughtLength::of(Some(&dg));
        let subjects = TabularSubjects::Database {
            ids: &ids,
            accessions: &[],
            ordinals: &[1],
            oids: crate::seqdb::OidMap::unrestricted(),
            titles: &crate::report::subject_titles::SubjectTitle::texts(&titles),
            parsed: &parsed,
            sources: &[],
            length: &length,
            taxonomy: &[],
            loads,
            caught: &caught,
            pssm_read: None,
            before,
            domain_loads: None,
            seen: Default::default(),
            held: None,
            rows_query: None,
        };
        let spec = custom_tabular_spec("7 qseqid slen evalue", BlastpApp::Rpsblast).unwrap();
        // A local, dropped before the subjects and the lookups that its values borrow. The
        // section's writer names the program the user ran (`BlastpTabular::program`).
        let values = subjects.values(
            0,
            0,
            None,
            spec,
            "DELTABLAST",
            None,
            subjects.light_length(spec),
        );
        values
            .map(|values| values.length)
            .map_err(|refusal| refusal.to_string())
    };
    let db = |one_by_one: bool, prefetch_fails: bool| {
        PrefetchBefore::Db(ReportRead {
            one_by_one,
            batch: Some(0),
            prefetch_fails,
        })
    };
    // With rounds (no `-db` prefetch before), or with one round after a `-db` prefetch that did not
    // run: the domain database's 18.
    assert_eq!(slen(&one_by_one, PrefetchBefore::None), Ok(18));
    assert_eq!(slen(&one_by_one, db(true, false)), Ok(18));
    // One round, the section's prefetch on: the holder's 20.
    for before in [
        PrefetchBefore::None,
        db(false, false),
        PrefetchBefore::Unknown,
    ] {
        assert_eq!(slen(&prefetched, before), Ok(20));
    }
    for before in [db(false, false), db(true, true), PrefetchBefore::Unknown] {
        let refusal = slen(&one_by_one, before).unwrap_err();
        assert!(
            refusal.contains("(20 in the -db database)")
                && refusal.contains("(18)")
                && refusal.contains("which runs before this domain report")
                && refusal.ends_with("this is not supported by LOSAT's DELTABLAST"),
            "{refusal}"
        );
    }
}

// deltablast's `-show_domain_hits` with one round: the prefetch of the batch's domain results runs
// in the scope before the `-db` report (`DomainLoads`), so a row of a `-db` subject that reads its
// length alone, whose report's own prefetch does not run, reads the `-db` Bioseq where that
// prefetch loaded it by the row's Seq-align id, else the domain database's length; the row is
// refused where that prefetch fails, LOSAT does not know it, or it loaded the id for another
// sequence or as another id of a loaded one (pg's `gi|777`, 20 long, is dg's `lcl|777 ^A gi|777`,
// 18 long).
#[test]
fn a_db_reports_light_row_takes_what_the_domain_prefetch_loaded() {
    use crate::report::db_subject::{AfterThrow, HitLoads, LoadsBefore, ReportRead, RunThrow};
    use crate::report::query_bioseq::{CaughtLength, DomainLoads, PrefetchBefore};
    use crate::seqid::ParsedSeqId;
    fn dlz(name: &str) -> crate::seqdb::SeqDb {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/dlz")
            .join(name);
        crate::seqdb::SeqDb::open(path.to_str().unwrap(), crate::seqdb::SeqType::Protein).unwrap()
    }
    let (dg, pg) = (dlz("dg"), dlz("pg"));
    let set = crate::algorithm::common::database::bioseq_lines(&pg, 0).unwrap();
    let subject = ParsedSubject::new(set).unwrap();
    assert!(!subject.bioseq_load_throws());
    let (asked, bioseq_ids) = (
        subject.alignment_id().clone(),
        subject.bioseq_defline().ids.clone(),
    );
    let other: ParsedSeqId = crate::seqid::parse::parse_ids(b"gi|778", 0, &mut |_| {})
        .unwrap()
        .into_iter()
        .flatten()
        .next()
        .unwrap();
    let parsed = vec![Some(Arc::new(subject))];
    // The `-db` report's own prefetch does not run.
    let loads = HitLoads::of(
        LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::WritesRow)),
        [(true, vec![Some(0)])],
        |rank: usize| parsed[rank].as_deref(),
        |_, _| 0,
    );
    let ids: Vec<crate::algorithm::common::tabular::SubjectId> =
        vec![Some(Arc::from(&b"gi|777"[..]))];
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b""[..])];
    let length = |_: usize| 20_usize;
    let slen = |read: Option<ReportRead>, loaded: &[(&ParsedSeqId, u32, &[ParsedSeqId])]| {
        let domain = DomainLoads::of(read, loaded.iter().copied());
        let caught = CaughtLength::of(Some(&dg));
        let subjects = TabularSubjects::Database {
            ids: &ids,
            accessions: &[],
            ordinals: &[0],
            oids: crate::seqdb::OidMap::unrestricted(),
            titles: &crate::report::subject_titles::SubjectTitle::texts(&titles),
            parsed: &parsed,
            sources: &[],
            length: &length,
            taxonomy: &[],
            loads: &loads,
            caught: &caught,
            pssm_read: None,
            before: PrefetchBefore::None,
            domain_loads: Some(&domain),
            seen: Default::default(),
            held: None,
            rows_query: None,
        };
        let spec = custom_tabular_spec("7 qseqid slen evalue", BlastpApp::Deltablast).unwrap();
        // A local, dropped before the subjects and the lookups that its values borrow.
        let values = subjects.values(
            0,
            0,
            None,
            spec,
            "DELTABLAST",
            None,
            subjects.light_length(spec),
        );
        values
            .map(|values| values.length)
            .map_err(|refusal| refusal.to_string())
    };
    let (ran, off) = (Some(ReportRead::from(false)), Some(ReportRead::from(true)));
    let fails = Some(ReportRead {
        one_by_one: true,
        batch: None,
        prefetch_fails: true,
    });
    let own: &[ParsedSeqId] = &bioseq_ids;
    let both = [asked.clone(), other.clone()];
    // Loaded by the row's Seq-align id (also where another id asked the same sequence): 20.
    assert_eq!(slen(ran, &[(&asked, 0, own)]), Ok(20));
    assert_eq!(slen(ran, &[(&asked, 0, &both), (&other, 0, &both)]), Ok(20));
    // Not run, nothing loaded, or another sequence loaded by another id: the domain's 18.
    assert_eq!(slen(off, &[(&asked, 0, own)]), Ok(18));
    assert_eq!(slen(ran, &[]), Ok(18));
    assert_eq!(
        slen(ran, &[(&other, 5, std::slice::from_ref(&other))]),
        Ok(18)
    );
    // Failed, unknown, the id asked for another sequence, or another id of a loaded sequence.
    for (read, at, by) in [
        (fails, 0, &asked),
        (None, 0, &asked),
        (ran, 3, &asked),
        (ran, 5, &other),
    ] {
        let refusal = slen(read, &[(by, at, &both)]).unwrap_err();
        assert!(
            refusal.contains("(20 in the -db database)")
                && refusal.contains("(18)")
                && refusal.contains("the query batch's domain results"),
            "{refusal}"
        );
    }
}

/// A database sequence of the definition lines `lines` (the RefSeq accession of its one Seq-id,
/// `None` for a line without one; title; taxid), parsed.
fn parsed_lines(lines: &[(Option<&str>, &str, i32)]) -> Arc<ParsedSubject> {
    use crate::seqid::{BlastDefline, DeflineSet, ParsedSeqId};
    let deflines = lines
        .iter()
        .map(|&(accession, title, taxid)| BlastDefline {
            ids: accession
                .map(|accession| {
                    ParsedSeqId::Other(crate::seqid::model::TextseqId {
                        accession: Some(accession.as_bytes().to_vec()),
                        version: Some(1),
                        ..Default::default()
                    })
                })
                .into_iter()
                .collect(),
            title: Some(title.as_bytes().to_vec()),
            taxid: Some(taxid),
            ..BlastDefline::default()
        })
        .collect();
    let set = DeflineSet {
        deflines,
        utf8: false,
    };
    Arc::new(ParsedSubject::new(set).unwrap())
}

// Line DBID hlb 2c-tax (review rvsx S2): the organism report finds a pair's batch holder where
// the rows do (`TabularSubjects::pair_record`), with the holder's definition lines, and asks for
// the reads again of a holder whose walk meets a line without a Seq-id
// (`SeenRecords::may_have_lineless_holder`), though no subject's own record has one.
#[test]
fn the_organism_report_finds_each_pairs_batch_holder() {
    use crate::report::tax_report::{SeenRecord, SeenRecords, TaxHsp, TaxQuery};
    let own = [
        Some(parsed_lines(&[(Some("NP_000101"), "alpha", 9606)])),
        Some(parsed_lines(&[(Some("NP_000102"), "beta", 9606)])),
    ];
    let holder = parsed_lines(&[(Some("NP_000110"), "g1", 9606), (None, "g2", 10090)]);
    // The reports of query 1's batch write the holder for subject 0.
    let records: Vec<crate::report::pairwise::FoundRecord> = vec![((1, 0), Arc::clone(&holder))];
    let held_length = |q_idx: usize, s_idx: usize| (q_idx == 1 && s_idx == 0).then_some(80_usize);
    let hit_loads = crate::report::db_subject::HitLoads::default();
    let no_length = |_: usize| 0;
    let caught = crate::report::query_bioseq::CaughtLength::of(None);
    let subjects = |held: bool| TabularSubjects::Database {
        ids: &[],
        accessions: &[],
        ordinals: &[0, 1],
        oids: crate::seqdb::OidMap::unrestricted(),
        titles: &[],
        parsed: &own,
        sources: &[],
        length: &no_length,
        taxonomy: &[],
        loads: &hit_loads,
        caught: &caught,
        pssm_read: None,
        before: crate::report::query_bioseq::PrefetchBefore::None,
        domain_loads: None,
        seen: Default::default(),
        held: held.then_some((
            crate::report::pairwise::FoundRecords::new(&records),
            &held_length as &dyn Fn(_, _) -> _,
        )),
        rows_query: None,
    };
    let hsps = || {
        Some(
            (0..2)
                .map(|subject| TaxHsp {
                    subject,
                    evalue: 1e-10,
                    bit_score: 50.0,
                })
                .collect(),
        )
    };
    let queries = [
        TaxQuery {
            title: b"q0",
            length: 10,
            hsps: hsps(),
        },
        TaxQuery {
            title: b"q1",
            length: 10,
            hsps: hsps(),
        },
    ];
    let with_held = subjects(true);
    let holders = holder_tax_lines(&with_held, &queries, None).unwrap();
    let scopes = TaxScopes {
        subjects: &with_held,
        query_of: None,
        holders: Some(&holders),
    };
    assert!(scopes.may_have_lineless_holder());
    assert!(scopes.of(0, 0).is_none());
    assert!(scopes.of(0, 1).is_none());
    assert!(scopes.of(1, 1).is_none());
    match scopes.of(1, 0) {
        Some(SeenRecord::Holder { record, deflines }) => {
            assert!(std::ptr::eq(record, &*holder));
            assert_eq!(deflines, holder.tax_deflines(true).as_slice());
        }
        _ => panic!("query 1's report finds subject 0's batch holder"),
    }
    // Without `held`, the reports write no holder.
    assert!(holder_tax_lines(&subjects(false), &queries, None).is_none());
}

// NCBI BLAST+ 2.17.0, rows `db.thr.psiblast.phi.*` (line DBID item dlz-thr-f0, review 5 B1): in
// psiblast `-phi_pattern`'s tables, whose rows are numbered by the pattern's occurrences, a
// subject whose lookup throws and that only the batch of the call's query 0 finds (as query 0)
// shows query 0 in every occurrence of query 0 and throws in every occurrence of query 1.
#[test]
fn an_occurrence_reads_the_throws_of_its_own_query() {
    use crate::report::db_subject::{
        AfterThrow, CallReads, FoundInstead, HitLoads, LoadsBefore, ReportKeys, ReportRead,
        RunThrow, NO_HOLDER_LINES,
    };
    use crate::report::query_bioseq::{FoundShown, QueryRecordRef};
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    let thrower = ParsedSubject::new(DeflineSet {
        deflines: vec![BlastDefline {
            title: Some(b"t".to_vec()),
            ids: vec![crate::seqid::ParsedSeqId::Genbank(
                crate::seqid::model::TextseqId {
                    accession: Some(b"AAA00001".to_vec()),
                    version: Some(1),
                    ..Default::default()
                },
            )],
            ..BlastDefline::default()
        }],
        utf8: false,
    })
    .unwrap()
    .found_instead(Some(FoundInstead::ThrowsOnId(
        crate::ncbi_exception::NcbiException::new(
            crate::seqdb::isam::OBJECT_ID_GET_ID,
            "Invalid choice selection",
        ),
    )));
    let parsed = [Some(Arc::new(thrower))];
    let report = |batch: usize| {
        (
            ReportRead {
                one_by_one: true,
                batch: Some(batch),
                prefetch_fails: false,
            },
            ReportKeys::Entries(vec![Some(0)]),
        )
    };
    let call = CallReads {
        found: [(0, 0)].into_iter().collect(),
        ..CallReads::default()
    };
    let loads = HitLoads::of_call(
        LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::WritesRow)),
        (0..2).map(report),
        |key| parsed.get(key).and_then(Option::as_deref),
        |_, _| 0,
        (&call, NO_HOLDER_LINES),
    );
    let mut seen = FoundShown::default();
    let query = QueryRecordRef {
        believed: None,
        local_id: "Query_1",
        title: b"query title",
        length: 148,
        letters: b"MKVL",
        source: None,
    };
    seen.note_generated((0, 0), Some(query), true);
    let spec = TabularSpec::of_app(
        ReportFormat::from_number(6).unwrap(),
        &FormatChoice {
            number: 6,
            spec: b"qseqid sseqid slen".to_vec(),
            delimiter: Vec::new(),
        },
        BlastpApp::Psiblast.request_kind(),
    )
    .unwrap();
    let ids: Vec<crate::algorithm::common::tabular::SubjectId> =
        vec![Some(Arc::from(&b"gb|AAA00001.1|"[..]))];
    let length = |_: usize| 120;
    let subjects = TabularSubjects::Database {
        ids: &ids,
        accessions: &[],
        ordinals: &[0],
        oids: crate::seqdb::OidMap::unrestricted(),
        titles: &[],
        parsed: &parsed,
        sources: &[],
        length: &length,
        taxonomy: &[],
        loads: &loads,
        caught: &crate::report::query_bioseq::CaughtLength::of(None),
        pssm_read: None,
        before: crate::report::query_bioseq::PrefetchBefore::None,
        domain_loads: None,
        seen: seen.numbered_from(0),
        held: None,
        rows_query: None,
    };
    let throws = |subjects: &TabularSubjects<'_>, row: usize| {
        let values = subjects
            .values_for(
                row,
                0,
                &spec,
                BlastpApp::Psiblast.name(),
                Some(1),
                subjects.light_length(&spec),
            )
            .unwrap();
        let stopped = format!("{:?}", subjects.stopped_subject(row, 0, false));
        (
            values.id.is_empty(),
            values.length,
            stopped.contains("Invalid choice selection"),
        )
    };
    // The call's own numbers.
    assert_eq!(throws(&subjects, 0), (false, 148, false));
    assert_eq!(throws(&subjects, 1), (true, 0, true));
    for (query, expected) in [(0, (false, 148, false)), (1, (true, 0, true))] {
        let mut occurrences = FoundShown::default();
        let shown = subjects.of_occurrences(query, 3, &mut occurrences);
        for occurrence in 0..3 {
            assert_eq!(throws(&shown, occurrence), expected, "{query} {occurrence}");
        }
    }
}
