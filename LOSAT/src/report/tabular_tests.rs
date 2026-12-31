use super::*;

/// The spec of an application whose formatter gets the custom delimiter (blastp's).
fn blastp_spec(format: ReportFormat, choice: &FormatChoice) -> Option<TabularSpec> {
    TabularSpec::of_app(
        format,
        choice,
        crate::report::archive::options::RequestKind::Blastp,
    )
}

#[test]
fn fields_follow_ncbis_rules() {
    assert_eq!(parse_fields(""), STD_FIELDS.to_vec());
    assert_eq!(parse_fields("bogus"), STD_FIELDS.to_vec());
    assert_eq!(
        parse_fields("qseqid  sseqid qseqid -qseqid evalue"),
        vec![SubjectSeqId, Evalue]
    );
    let mut std_less = STD_FIELDS.to_vec();
    std_less.retain(|field| *field != Evalue);
    std_less.push(QueryCovHsp);
    assert_eq!(parse_fields("std -evalue qcovhsp"), std_less);
    for (index, (name, field, _)) in FIELDS.iter().enumerate() {
        assert_eq!(*field as usize, index);
        assert_eq!(TabularField::from_name(name), Some(*field));
    }
}

// Line DBID P1: with NCBI's prefetch off, the rows read the subject's Bioseq (and look its
// taxids up) only for these fields (review 1 of P1, field by field against NCBI 2.17.0); P2
// (review 1): in the translated programs also for the subject's frame with a coordinate; L1
// (review 2 of P2): `nident` without another field of the block only on rows with identities.
#[test]
fn rows_read_the_subject_for_its_ids_taxonomy_titles_strand_and_letters() {
    use crate::blastinput::app::Program;
    let spec = |fields: &str| TabularSpec {
        kind: TabularKind::Tabular,
        fields: parse_fields(fields),
        delimiter: "\t".into(),
        scores: crate::report::tabular::InsertedScores::of_text(fields.as_bytes()),
    };
    let fetch = |fields: &str, no_fetch: bool| {
        spec(fields).subject_fetch(if no_fetch {
            Program::Blastn
        } else {
            Program::Blastp
        })
    };
    for (fields, translated) in [
        ("qseqid sframe", SubjectFetch::Never),
        ("qseqid frames qcovs", SubjectFetch::Never),
        ("qseqid sstart sframe", SubjectFetch::Every),
        ("qseqid qframe frames", SubjectFetch::Every),
        ("qseqid length sframe", SubjectFetch::Every),
        ("qseqid qstart qframe slen", SubjectFetch::Never),
        ("qseqid nident sframe", SubjectFetch::WithIdentities),
        ("qseqid nident frames sstart", SubjectFetch::Every),
    ] {
        for program in [Program::Blastx, Program::Tblastn, Program::Tblastx] {
            assert_eq!(spec(fields).subject_fetch(program), translated, "{fields}");
        }
        let protein = match translated {
            SubjectFetch::Every if !fields.contains("nident") => SubjectFetch::Never,
            fetch => fetch,
        };
        assert_eq!(
            spec(fields).subject_fetch(Program::Blastp),
            protein,
            "{fields}"
        );
        assert_eq!(
            spec(fields).subject_fetch(Program::Blastn),
            SubjectFetch::Never,
            "{fields}"
        );
    }
    for fields in [
        "qseqid evalue",
        "qseqid qacc qlen slen qstart qend sstart send evalue bitscore score length gaps gapopen",
        "qseqid qframe sframe frames qcovs qcovhsp qcovus",
    ] {
        assert_eq!(fetch(fields, false), SubjectFetch::Never, "{fields}");
    }
    for fields in [
        "std",
        "qseqid sseqid",
        "qseqid sallacc",
        "qseqid staxid",
        "qseqid sskingdoms",
        "qseqid salltitles",
        "qseqid sstrand",
        "qseqid sseq",
        "qseqid btop",
        "qseqid ppos",
        "qseqid nident sseqid",
    ] {
        assert_eq!(fetch(fields, false), SubjectFetch::Every, "{fields}");
        assert_eq!(fetch(fields, true), SubjectFetch::Every, "{fields}");
    }
    for fields in ["qseqid mismatch", "qseqid pident", "qseqid nident length"] {
        assert_eq!(fetch(fields, false), SubjectFetch::Every, "{fields}");
        assert_eq!(fetch(fields, true), SubjectFetch::Never, "{fields}");
    }
    for fields in ["qseqid nident", "nident evalue qcovs slen"] {
        assert_eq!(
            fetch(fields, false),
            SubjectFetch::WithIdentities,
            "{fields}"
        );
        assert_eq!(fetch(fields, true), SubjectFetch::Never, "{fields}");
    }
    assert!(!SubjectFetch::WithIdentities.reads(0) && SubjectFetch::WithIdentities.reads(1));
    assert!(SubjectFetch::Every.reads(0) && !SubjectFetch::Never.reads(1));
}

// Line DBID tabfields: a table reads the sequence that NCBI finds by the subject's Seq-align
// id where its rows read the Bioseq or letters, or its length (`slen`); NCBI 2.17.0 writes
// every other list the same for a subject it finds as another sequence or not at all (probe
// `blastdb-ids-20261021/R/tabfields`).
#[test]
fn tables_read_the_found_sequence_for_the_bioseq_its_letters_and_slen() {
    use crate::blastinput::app::Program;
    let spec = |fields: &str| TabularSpec {
        kind: TabularKind::Tabular,
        fields: parse_fields(fields),
        delimiter: "\t".into(),
        scores: crate::report::tabular::InsertedScores::of_text(fields.as_bytes()),
    };
    let all = [
        Program::Blastp,
        Program::Blastn,
        Program::Blastx,
        Program::Tblastn,
        Program::Tblastx,
    ];
    assert!(all.iter().all(|&program| reads_subject(None, program)));
    for fields in [
        "qseqid evalue",
        "qseqid qlen qstart qend sstart send evalue bitscore score length gaps gapopen qcovhsp",
        "qseqid qcovs qcovus",
    ] {
        for program in all {
            assert!(!spec(fields).reads_subject(program), "{fields} {program:?}");
            assert!(!reads_subject(Some(&spec(fields)), program), "{fields}");
        }
    }
    for fields in [
        "std",
        "qseqid sseqid",
        "qseqid slen",
        "evalue stitle",
        "qseqid sseq",
    ] {
        for program in all {
            assert!(spec(fields).reads_subject(program), "{fields} {program:?}");
        }
    }
    // BLASTN's formatter counts the identities without the letters; the translated
    // programs read the subject for its frame.
    for fields in ["qseqid pident", "qseqid nident", "qseqid mismatch length"] {
        assert!(!spec(fields).reads_subject(Program::Blastn), "{fields}");
        assert!(spec(fields).reads_subject(Program::Blastp), "{fields}");
    }
    assert!(spec("qseqid sstart sframe").reads_subject(Program::Tblastn));
    assert!(!spec("qseqid sstart sframe").reads_subject(Program::Blastp));
}

#[test]
fn delimiter_conflicts_are_ncbis() {
    assert!(custom_delimiter_conflict("qseqid staxids", ";")
        .unwrap()
        .contains("(staxids)"));
    assert!(custom_delimiter_conflict("std -frames", "/").is_some());
    assert!(custom_delimiter_conflict("salltitles", "<>").is_some());
    assert!(custom_delimiter_conflict("qseqid", ";").is_none());
    assert!(custom_delimiter_conflict("  ", ";").is_none());
}

#[test]
fn default_reports_have_no_spec() {
    let choice = |spec: &str, delimiter: &str| FormatChoice {
        number: 6,
        spec: spec.as_bytes().to_vec(),
        delimiter: delimiter.as_bytes().to_vec(),
    };
    assert!(blastp_spec(ReportFormat::Tabular, &choice("", "")).is_none());
    assert!(blastp_spec(ReportFormat::Tabular, &choice("std", "\t")).is_none());
    assert!(blastp_spec(ReportFormat::TabularWithComments, &choice("", "")).is_none());
    let csv = blastp_spec(ReportFormat::CommaSeparatedValues, &choice("", "")).unwrap();
    assert_eq!(
        (csv.delimiter.as_slice(), csv.fields.len()),
        (b",".as_slice(), 12)
    );
    let piped = blastp_spec(ReportFormat::Tabular, &choice("std", "|")).unwrap();
    assert_eq!(piped.delimiter, b"|");
}

// NCBI 2.17.0 (line RG F/d36 probes ps.f10at, ps.f20at, ps.f6at, ps.pssm.f10at, bp.f20at,
// bp.f6at, rps.f10at, rps.f6at, rpst.f10at): `-outfmt "10 delim=@ qseqid sseqid evalue"`
// writes `,` in psiblast, rpsblast and rpstblastn, `@` in blastp; `6 delim=@` is the default
// outfmt 6 of the first three.
#[test]
fn only_the_apps_that_set_the_delimiter_take_it() {
    use crate::report::archive::options::RequestKind;
    let choice = |number: i32, spec: &str| FormatChoice {
        number,
        spec: spec.as_bytes().to_vec(),
        delimiter: b"@".to_vec(),
    };
    let csv = choice(10, "qseqid sseqid evalue");
    let std6 = choice(6, "");
    let header = choice(20, "qseqid");
    for app in [
        RequestKind::Blastn,
        RequestKind::Blastp,
        RequestKind::Blastx,
        RequestKind::Tblastn,
        RequestKind::PsiTblastn,
        RequestKind::Tblastx,
    ] {
        let spec = TabularSpec::of_app(ReportFormat::CommaSeparatedValues, &csv, app).unwrap();
        assert_eq!(
            (spec.kind, spec.delimiter.as_slice(), spec.fields.len()),
            (TabularKind::Csv, b"@".as_slice(), 3),
            "{app:?}"
        );
        let spec = TabularSpec::of_app(ReportFormat::Tabular, &std6, app).unwrap();
        assert_eq!(spec.delimiter, b"@", "{app:?}");
    }
    for app in [
        RequestKind::Psiblast,
        RequestKind::Deltablast,
        RequestKind::Rpsblast,
        RequestKind::Rpstblastn,
    ] {
        let spec = TabularSpec::of_app(ReportFormat::CommaSeparatedValues, &csv, app).unwrap();
        assert_eq!(
            (spec.kind, spec.delimiter.as_slice(), spec.fields.len()),
            (TabularKind::Csv, b",".as_slice(), 3),
            "{app:?}"
        );
        let spec = TabularSpec::of_app(ReportFormat::CommaSeparatedValuesWithHeader, &header, app);
        assert_eq!(spec.unwrap().delimiter, b",", "{app:?}");
        assert!(TabularSpec::of_app(ReportFormat::Tabular, &std6, app).is_none());
        let commented = choice(7, "qseqid");
        let spec = TabularSpec::of_app(ReportFormat::TabularWithComments, &commented, app);
        assert_eq!(spec.unwrap().delimiter, b"\t", "{app:?}");
    }
}

#[test]
fn coverage_merges_touching_ranges() {
    assert_eq!(
        subject_covered_length(&mut [(10, 19), (0, 9), (30, 39)]),
        30
    );
    assert_eq!(subject_covered_length(&mut [(0, 9), (5, 14)]), 15);
    assert_eq!(subject_covered_length(&mut [(0, 9), (9, 14), (20, 20)]), 16);
    assert_eq!(coverage_percent(0, 100), -1);
    assert_eq!(coverage_percent(50, 100), 50);
    assert_eq!(coverage_percent(995, 1000), 99);
    assert_eq!(coverage_percent(1000, 1000), 100);
}

// Line DBID item S7 (NCBI BLAST+ 2.17.0's blastp with `-subject -parse_deflines`, probes
// `blastdb-ids-20261021/R/ad63/s7wk/p1/`): the hit lists of a query whose subjects' Seq-align ids
// match follow each other as one hit (`InsertSubjectScores`), whose first list's rows show the
// coverage of the HSPs of all its lists; a later list's rows keep it while each subject's Seq-align
// id has the FASTA string of the one before it (`x_SetQueryCovSubject` compares them), then show
// `N/A`, as does a list without HSPs. Line WPUB SORT14 (NCBI BLAST+ 2.17.0): rows
// `db.sortjoin.<program>.so.6.qcov` (`gb|JHT00001|` after `gb|JHT00001.1|`, whose record NCBI's
// lookup gives for both: `N/A`), and blastp `-subject -parse_deflines` of two records
// `gb|JHT00001.1|` with other titles (the coverage kept) and of `emb||LOCUSY x`, `gb||LOCUSY y`
// (`N/A`).
#[test]
fn subject_coverage_shows_a_joined_group_on_its_first_list() {
    use crate::report::db_subject::ParsedSubject;
    use crate::seqid::{BlastDefline, DeflineSet, ParsedSeqId};
    use std::sync::Arc;
    use SubjectCoverage::{Group, Kept, Unset};
    let gb = |accession: &str, version: Option<i32>| {
        ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
            accession: Some(accession.as_bytes().to_vec()),
            version,
            ..Default::default()
        })
    };
    // A database sequence of one definition line.
    let sequence = |id: ParsedSeqId, title: &[u8]| {
        ParsedSubject::new(DeflineSet {
            deflines: vec![BlastDefline {
                title: Some(title.to_vec()),
                ids: vec![id],
                ..BlastDefline::default()
            }],
            utf8: false,
        })
        .unwrap()
    };
    let first = sequence(gb("JHT00001", Some(1)), b"record one");
    // `gb|JHT00001|` as the writer reads it: the record of `first`, which NCBI's lookup of its id
    // gives, with its own Seq-align id.
    let held = ParsedSubject::shown_by(
        &first,
        0,
        &sequence(gb("JHT00001", None), b"record one again"),
    )
    .unwrap();
    let parsed: Vec<Option<Arc<ParsedSubject>>> = vec![
        Some(Arc::new(first.clone())),
        Some(Arc::new(held.clone())),
        // A copy of `first` (another volume's) and one of `held`.
        Some(Arc::new(first)),
        Some(Arc::new(held)),
        Some(Arc::new(sequence(gb("JHT00002", Some(1)), b"record two"))),
        // A subject without parsed Seq-ids.
        None,
    ];
    let coverage = |lists: &[Option<usize>]| subject_coverage(lists, |list| *list, &parsed);
    // One hit (the holder's names), but another Seq-align id: `N/A`.
    assert_eq!(coverage(&[Some(0), Some(1)]), [Group(0..2), Unset]);
    // A copy keeps the coverage; then another Seq-align id, and the list of a copy of that one
    // after it: `N/A` (the rows forget the coverage).
    assert_eq!(
        coverage(&[Some(0), Some(2), Some(1), Some(3)]),
        [Group(0..4), Kept, Unset, Unset]
    );
    // A list without HSPs inside the group neither ends it nor breaks the copies; another
    // sequence stands alone.
    assert_eq!(
        coverage(&[Some(0), None, Some(2), Some(4)]),
        [Group(0..3), Unset, Kept, Group(3..4)]
    );
    // Lists of the same subject join, also without parsed Seq-ids.
    assert_eq!(
        coverage(&[None, Some(5), Some(5), Some(4), Some(4)]),
        [Unset, Group(1..3), Kept, Group(3..5), Kept]
    );
    // `-subject` records: one Seq-align id with other titles keeps the coverage; two names under
    // two types are one hit of two Seq-align ids.
    let record = |id: ParsedSeqId, title: &[u8]| {
        let ids = crate::blastinput::fasta_reader::believed::BelievedIds::new(
            vec![id],
            crate::report::archive::bioseq::SeqLocStrand::Unknown,
        );
        Some(Arc::new(ParsedSubject::of_record(&ids, title)))
    };
    let mut records = vec![
        record(gb("JHT00001", Some(1)), b"record one"),
        record(gb("JHT00001", Some(1)), b"record two"),
    ];
    records.extend(crate::report::db_subject::records_joined_in_hit());
    assert_eq!(
        subject_coverage(&[Some(0), Some(1)], |list| *list, &records),
        [Group(0..2), Kept]
    );
    assert_eq!(
        subject_coverage(&[Some(2), Some(3)], |list| *list, &records),
        [Group(0..2), Unset]
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1397-1447
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3162-3205
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:737-747
// The values that NCBI BLAST+ 2.17.0 writes. BLASTN: x1bp fix 2's d3mK probe, a 200-letter HSP
// with -query_loc 1203-1000000 of a record of 2202 letters (998798 as given, 1000 searched).
// BLASTP and TBLASTN -ungapped -comp_based_stats 0: rows db.x1bp.cov.bp.6 and db.x1bp.cov.tbn.6
// (q_plain, 142 residues, with -query_loc 1-1000000), the review's probe D without the range and
// gapped. BLASTX: tab.bx.cov.6 (qn2, 135 letters; a gapped search counts a frame's residues
// against a third of them), with -query_loc a range of 300 as given.
/// The `qcovhsp` of one HSP: its subject's rule (`QueryCoveragePerHsp::of_subject`), then the
/// row's division.
fn query_coverage_per_hsp(
    ungapped: bool,
    hsps: usize,
    span: i32,
    context_length: i32,
    seqalign_span: i32,
    query_length: i32,
) -> i32 {
    QueryCoveragePerHsp::of_subject(ungapped, hsps, context_length, query_length)
        .of_hsp(span, seqalign_span)
}

#[test]
fn query_coverage_per_hsp_reads_the_seq_align_that_the_formatter_gets() {
    // A subject's single ungapped HSP counts against the range as given; several, or a gapped
    // HSP, against the searched letters.
    assert_eq!(query_coverage_per_hsp(true, 1, 200, 1000, 200, 998_798), 0);
    assert_eq!(query_coverage_per_hsp(true, 2, 200, 1000, 200, 998_798), 20);
    assert_eq!(
        query_coverage_per_hsp(false, 1, 200, 1000, 200, 998_798),
        20
    );
    // BLASTP: 120 residues; TBLASTN: 142.
    assert_eq!(query_coverage_per_hsp(true, 1, 120, 142, 120, 1_000_000), 0);
    assert_eq!(query_coverage_per_hsp(true, 1, 120, 142, 120, 142), 85);
    assert_eq!(
        query_coverage_per_hsp(false, 1, 120, 142, 120, 1_000_000),
        85
    );
    assert_eq!(query_coverage_per_hsp(true, 1, 142, 142, 142, 1_000_000), 0);
    assert_eq!(query_coverage_per_hsp(true, 1, 142, 142, 142, 142), 100);
    // BLASTX: residues of the frame in the HSP, the Seq-align's nucleotides.
    assert_eq!(query_coverage_per_hsp(false, 2, 6, 45, 18, 135), 13);
    assert_eq!(query_coverage_per_hsp(false, 1, 15, 45, 45, 135), 33);
    assert_eq!(query_coverage_per_hsp(true, 2, 6, 135, 18, 135), 4);
    assert_eq!(query_coverage_per_hsp(true, 1, 6, 135, 18, 135), 13);
    assert_eq!(query_coverage_per_hsp(false, 1, 140, 140, 420, 420), 100);
    assert_eq!(query_coverage_per_hsp(false, 1, 15, 45, 45, 300), 33);
    assert_eq!(query_coverage_per_hsp(true, 2, 6, 135, 18, 300), 4);
    assert_eq!(query_coverage_per_hsp(true, 1, 6, 135, 18, 300), 6);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:626-633 and 693-700: without the taxonomy database's names, `staxids`
// brings `N/A` fillers, quoted in a CSV (the singular names only for a non-zero taxid, the
// plural ones once per taxid).
#[test]
fn taxonomy_names_get_ncbis_fillers() {
    let row = |format: ReportFormat,
               fields: &str,
               taxonomy: &TabularTaxonomy,
               names: Option<&TabularNames>| {
        let choice = FormatChoice {
            number: 10,
            spec: fields.as_bytes().to_vec(),
            delimiter: Vec::new(),
        };
        let spec = blastp_spec(format, &choice).unwrap();
        let writer = TabularWriter::new(
            &spec,
            crate::blastinput::app::Program::Blastn,
            "BLASTN 2.17.0+",
            None,
        );
        let subject = TabularSubject {
            id: b"s",
            accession: b"s",
            accession_version: b"s",
            gi: 0,
            all_ids: &[],
            length: 10,
            titles: None,
            taxonomy,
            names,
            nucleotide: true,
            qcovs: -1,
            qcovus: -1,
            lookup: SubjectLookup::Found,
            index: 0,
        };
        let hsp = TabularHsp {
            q_start: 1,
            q_end: 10,
            s_start: 1,
            s_end: 10,
            evalue: 1e-5,
            bit_score: 20.0,
            score: 10,
            length: 10,
            gap_opens: 0,
            gaps: 0,
            num_ident: 10,
            engine_ident: 10,
            q_frame: 1,
            s_frame: 1,
            rows: None,
            ops: &[],
            qcovhsp: 100,
        };
        let mut out = Vec::new();
        let stop = writer.row(
            &mut out,
            &mut TabularRows::default(),
            &TabularQuery::local(b"q", 10),
            &subject,
            None,
            &hsp,
        );
        assert_eq!(stop, None);
        String::from_utf8(out).unwrap()
    };
    let two = TabularTaxonomy {
        taxid: 9606,
        taxids: vec![9606, 10090],
    };
    let fields =
        "ssciname scomname sblastname sskingdom sscinames scomnames sblastnames sskingdoms";
    assert_eq!(
        row(
            ReportFormat::CommaSeparatedValues,
            &format!("{fields} staxids"),
            &two,
            None
        ),
        "\"N/A\",\"N/A\",N/A,N/A,\"N/A;N/A\",\"N/A;N/A\",\"N/A\",N/A,9606;10090\n"
    );
    assert_eq!(
        row(
            ReportFormat::Tabular,
            &format!("{fields} staxids"),
            &two,
            None
        ),
        "N/A\tN/A\tN/A\tN/A\tN/A;N/A\tN/A;N/A\tN/A\tN/A\t9606;10090\n"
    );
    assert_eq!(
        row(ReportFormat::CommaSeparatedValues, fields, &two, None),
        "N/A,N/A,N/A,N/A,\"N/A\",\"N/A\",\"N/A\",N/A\n"
    );
    let none = TabularTaxonomy {
        taxid: 0,
        taxids: vec![0],
    };
    assert_eq!(
        row(
            ReportFormat::CommaSeparatedValues,
            "ssciname sscinames staxid staxids",
            &none,
            None
        ),
        "N/A,\"N/A\",N/A,0\n"
    );
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:612-624 and 669-680 with the names found (RESULTS.md §3 of line OF
    // taxdb): the plural blast names and super kingdoms are sorted sets, `-` and
    // `unclassified` are dropped, an empty common name stays empty in the plural list and is
    // `N/A` alone; a taxid not found gets the fillers.
    let entry = |taxid, sci: &str, common: &str, blast: &str, kingdom: &str| {
        let names = crate::seqdb::taxdb::TaxNames {
            taxid,
            scientific_name: sci.into(),
            common_name: common.into(),
            blast_name: blast.into(),
            super_kingdom: Ok(kingdom.into()),
        };
        (taxid, Some(names))
    };
    let found = TabularNames::of_answers(
        Some("blastp"),
        Vec::new(),
        [
            entry(9606, "Homo sapiens", "human", "primates", "Eukaryota"),
            entry(7777, "Quote \"x\", y; z", "", "-", "Eukaryota"),
            entry(32630, "synthetic construct", "", "unclassified", "-"),
        ]
        .into_iter()
        .collect(),
    );
    let three = TabularTaxonomy {
        taxid: 9606,
        taxids: vec![7777, 9606, 10090, 32630],
    };
    assert_eq!(
        row(
            ReportFormat::CommaSeparatedValues,
            &format!("{fields} staxids"),
            &three,
            Some(&found)
        ),
        "\"Homo sapiens\",\"human\",\"primates\",Eukaryota,\"Quote \\\"x\\\", y; z;Homo sapiens;N/A;synthetic construct\",\";human;N/A;\",\"primates\",Eukaryota,7777;9606;10090;32630\n"
    );
    let quote = TabularTaxonomy {
        taxid: 7777,
        taxids: vec![7777],
    };
    assert_eq!(
        row(ReportFormat::Tabular, fields, &quote, Some(&found)),
        "Quote \"x\", y; z\tN/A\tN/A\tEukaryota\tQuote \"x\", y; z\t\tN/A\tEukaryota\n"
    );
}

// The texts of the lookups (of opening, and the run's one warning of a short `taxdb.btd`) come at
// the first lookup of the report.
#[test]
fn row_messages_follow_the_lookups() {
    let spec = blastp_spec(
        ReportFormat::Tabular,
        &FormatChoice {
            number: 6,
            spec: b"ssciname sscinames".to_vec(),
            delimiter: Vec::new(),
        },
    )
    .unwrap();
    let names = TabularNames::of_answers(
        Some("blastn"),
        vec!["open".into(), "warning".into()],
        [(99990, None), (9606, None)].into_iter().collect(),
    );
    let none = TabularTaxonomy::default();
    assert!(names.row_messages(&spec, &none).is_empty());
    let last = TabularTaxonomy {
        taxid: 99990,
        taxids: vec![9606, 99990],
    };
    assert_eq!(
        String::from_utf8(names.row_messages(&spec, &last)).unwrap(),
        "Error: [blastn] open\nError: [blastn] warning\n"
    );
    assert!(names.row_messages(&spec, &last).is_empty());
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-908 (the frames only with a field of `SetCounts`' block, `num_ident >
// 0` for `nident`), tabular.cpp:1003-1021 (the positives of the rows by the formatter's
// matrix, `GetAsciiProteinMatrix`: U and C count as C-C, a J pair not, `*` with `*` is 1)
// and tabular.cpp:1293-1298 (psiblast's round).
#[test]
fn protein_rows_frames_and_rounds_are_ncbis() {
    let spec = |format: ReportFormat, fields: &str| {
        blastp_spec(
            format,
            &FormatChoice {
                number: 6,
                spec: fields.as_bytes().to_vec(),
                delimiter: Vec::new(),
            },
        )
        .unwrap()
    };
    let taxonomy = TabularTaxonomy::default();
    let subject = TabularSubject {
        id: b"s",
        accession: b"s",
        accession_version: b"s",
        gi: 0,
        all_ids: &[],
        length: 10,
        titles: None,
        taxonomy: &taxonomy,
        names: None,
        nucleotide: false,
        qcovs: -1,
        qcovus: -1,
        lookup: SubjectLookup::Found,
        index: 0,
    };
    let row = |spec: &TabularSpec, num_ident: usize, rows: Option<(&[u8], &[u8])>| {
        let writer = TabularWriter::new(
            spec,
            crate::blastinput::app::Program::Blastp,
            "BLASTP 2.17.0+",
            Some(ScoringMatrix::Blosum62),
        );
        let hsp = TabularHsp {
            q_start: 1,
            q_end: 6,
            s_start: 1,
            s_end: 6,
            evalue: 1e-5,
            bit_score: 20.0,
            score: 10,
            length: 6,
            gap_opens: 0,
            gaps: 0,
            num_ident,
            engine_ident: num_ident,
            q_frame: 1,
            s_frame: 1,
            rows,
            ops: &[],
            qcovhsp: 100,
        };
        let mut out = Vec::new();
        let stop = writer.row(
            &mut out,
            &mut TabularRows::default(),
            &TabularQuery::local(b"q", 6),
            &subject,
            None,
            &hsp,
        );
        assert_eq!(stop, None);
        String::from_utf8(out).unwrap()
    };
    let frames = spec(ReportFormat::Tabular, "qseqid frames sframe");
    assert_eq!(row(&frames, 3, None), "q\t0/0\t0\n");
    let counted = spec(ReportFormat::Tabular, "nident frames sframe");
    // `nident` alone shows the count and the frames also of an HSP without identities, where
    // NCBI 2.17.0's block stays closed (`TabularSpec::shows_counts`).
    assert_eq!(row(&counted, 0, None), "0\t1/1\t1\n");
    assert_eq!(row(&counted, 3, None), "3\t1/1\t1\n");
    let positives = spec(ReportFormat::Tabular, "nident positive mismatch sstrand");
    assert_eq!(
        row(&positives, 1, Some((b"UCJ*KA", b"CUJ*IA"))),
        "3\t5\t3\tN/A\n"
    );
    assert_eq!(row(&positives, 1, Some((b"UJ", b"UI"))), "1\t1\t5\tN/A\n");
    // NCBI reference (598d8ae6): c++/include/objtools/align_format/tabular.hpp:444-449 and
    // :482-485 (`ppos` and `positive` print the count of the positives, cited at
    // `TabularWriter::new`): either field alone keeps the matrix (U-C, C-U, J-J, *-*, A-A
    // of 6; K-I is -3), so a writer that kept it for one of them only would print 50.00 / 3.
    let percent = spec(ReportFormat::Tabular, "ppos");
    assert_eq!(row(&percent, 1, Some((b"UCJ*KA", b"CUJ*IA"))), "83.33\n");
    let count = spec(ReportFormat::Tabular, "positive");
    assert_eq!(row(&count, 1, Some((b"UCJ*KA", b"CUJ*IA"))), "5\n");
    let commented = spec(ReportFormat::TabularWithComments, "qseqid");
    let writer = TabularWriter::new(
        &commented,
        crate::blastinput::app::Program::Blastp,
        "PSIBLAST 2.17.0+",
        Some(ScoringMatrix::Blosum62),
    );
    let mut out = Vec::new();
    writer
        .round_query_header(&mut out, Some(1), b"q1 title", b"db", Some(0))
        .unwrap();
    assert_eq!(
        String::from_utf8(out).unwrap(),
        "# PSIBLAST 2.17.0+\n# Iteration: 1\n# Query: q1 title\n# Database: db\n# 0 hits found\n"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-908
// The rows that keep NCBI's 0 (`TabularSpec::keeps_engine_count`): `nident` as the only field of the
// alignment, an engine's count of 0 and another record's letters. Any other row shows its counts,
// and the last question is not asked for it.
#[test]
fn only_another_records_letters_keep_the_engines_count_of_nident_alone() {
    let keeps = |fields: &str, engine_ident: usize, other: bool| {
        let asked = std::cell::Cell::new(false);
        let choice = FormatChoice {
            number: 6,
            spec: fields.as_bytes().to_vec(),
            delimiter: Vec::new(),
        };
        let spec = blastp_spec(ReportFormat::Tabular, &choice).unwrap();
        let kept = spec.keeps_engine_count(engine_ident, || {
            asked.set(true);
            other
        });
        (kept, asked.get())
    };
    for alone in ["nident", "qseqid sseqid nident frames sframe evalue"] {
        assert_eq!(keeps(alone, 0, true), (true, true), "{alone}");
        assert_eq!(keeps(alone, 0, false), (false, true), "{alone}");
        assert_eq!(keeps(alone, 1, true), (false, false), "{alone}");
    }
    for other_fields in ["nident pident", "nident length", "qseqid frames sframe"] {
        assert_eq!(
            keeps(other_fields, 0, true),
            (false, false),
            "{other_fields}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:219-255 (`sseqid`, `sacc`, `saccver`, `sgi`: the subject's own ids) and
// :387-439 (`salltitles` joined by `<>`, `stitle` the first title, an empty one `N/A`); a local
// query's id is its `qseqid`, `qacc` and `qaccver` alike.
#[test]
fn id_columns_are_the_subject_s_own() {
    let spec = blastp_spec(
        ReportFormat::Tabular,
        &FormatChoice {
            number: 6,
            spec: b"qseqid qacc qaccver sseqid sacc saccver sgi stitle salltitles".to_vec(),
            delimiter: Vec::new(),
        },
    )
    .unwrap();
    let taxonomy = TabularTaxonomy::default();
    let titles: [&[u8]; 2] = [b"first title", b""];
    let subject = TabularSubject {
        id: b"gb|AE000111.1|",
        accession: b"AE000111",
        accession_version: b"AE000111.1",
        gi: 42,
        all_ids: &[],
        length: 10,
        titles: Some(&titles),
        taxonomy: &taxonomy,
        names: None,
        nucleotide: false,
        qcovs: -1,
        qcovus: -1,
        lookup: SubjectLookup::Found,
        index: 0,
    };
    let hsp = TabularHsp {
        q_start: 1,
        q_end: 6,
        s_start: 1,
        s_end: 6,
        evalue: 1e-5,
        bit_score: 20.0,
        score: 10,
        length: 6,
        gap_opens: 0,
        gaps: 0,
        num_ident: 6,
        engine_ident: 6,
        q_frame: 1,
        s_frame: 1,
        rows: None,
        ops: &[],
        qcovhsp: 100,
    };
    let mut out = Vec::new();
    let stop = TabularWriter::new(
        &spec,
        crate::blastinput::app::Program::Blastp,
        "BLASTP 2.17.0+",
        None,
    )
    .row(
        &mut out,
        &mut TabularRows::default(),
        &TabularQuery::local(b"q1", 6),
        &subject,
        None,
        &hsp,
    );
    assert_eq!(stop, None);
    assert_eq!(
        String::from_utf8(out).unwrap(),
        "q1\tq1\tq1\tgb|AE000111.1|\tAE000111\tAE000111.1\t42\tfirst title\tfirst title<>N/A\n"
    );
}

// The estimates of a parallel writer's cut (`TabularWriter::query_bytes`, `subject_bytes`) are
// the bytes that the fields of the query's ids and of the subject write in a row: a row of only
// them is their bytes, a delimiter between two fields and the newline; neither counts the
// other's fields.
#[test]
fn query_and_subject_bytes_are_their_fields_bytes_in_a_row() {
    let taxonomy = TabularTaxonomy::default();
    let titles: [&[u8]; 2] = [b"first title", b"second, longer title"];
    let subject = TabularSubject {
        id: b"gb|AE000111.1|",
        accession: b"AE000111",
        accession_version: b"AE000111.1",
        gi: 42,
        all_ids: &[],
        length: 12345,
        titles: Some(&titles),
        taxonomy: &taxonomy,
        names: None,
        nucleotide: false,
        qcovs: -1,
        qcovus: -1,
        lookup: SubjectLookup::Found,
        index: 0,
    };
    let hsp = TabularHsp {
        q_start: 1,
        q_end: 6,
        s_start: 1,
        s_end: 6,
        evalue: 1e-5,
        bit_score: 20.0,
        score: 10,
        length: 6,
        gap_opens: 0,
        gaps: 0,
        num_ident: 6,
        engine_ident: 6,
        q_frame: 1,
        s_frame: 1,
        rows: None,
        ops: &[],
        qcovhsp: 100,
    };
    let query = TabularQuery::local(b"query_one", 6);
    // The row of `fields`, and the estimates of its query's and its subject's fields.
    let row = |fields: &str| {
        let spec = blastp_spec(
            ReportFormat::Tabular,
            &FormatChoice {
                number: 6,
                spec: fields.as_bytes().to_vec(),
                delimiter: Vec::new(),
            },
        )
        .unwrap();
        let writer = TabularWriter::new(
            &spec,
            crate::blastinput::app::Program::Blastp,
            "BLASTP 2.17.0+",
            None,
        );
        let mut out = Vec::new();
        let stop = writer.row(
            &mut out,
            &mut TabularRows::default(),
            &query,
            &subject,
            None,
            &hsp,
        );
        assert_eq!(stop, None, "{fields}");
        let fields = spec.fields.len();
        (
            out.len() - fields,
            writer.query_bytes(&query),
            writer.subject_bytes(&subject),
        )
    };
    assert_eq!(row("qseqid qacc qaccver"), (27, 27, 0));
    let (bytes, query_bytes, subject_bytes) = row(
        "sseqid sacc saccver sgi sallseqid sallgi sallacc slen stitle salltitles staxid staxids \
         sscinames scomnames sblastnames sskingdoms",
    );
    assert_eq!((query_bytes, subject_bytes), (0, bytes));
    // The fields of neither (the HSP's numbers) count in neither.
    let (_, query_bytes, subject_bytes) = row("evalue bitscore length pident");
    assert_eq!((query_bytes, subject_bytes), (0, 0));
}

/// The rows of `subjects` (failed or found, in order) of one query under `fields`, with a
/// nucleotide HSP of 450 letters (qcovs 99, qcovhsp 50) and query length 900; a row that stops
/// where NCBI has no result (`RowStop`) ends them with `<stop N>`, N its subject index.
fn failed_rows(fields: &str, subjects: &[TabularSubject<'_>]) -> String {
    let spec = blastp_spec(
        ReportFormat::Tabular,
        &FormatChoice {
            number: 6,
            spec: fields.as_bytes().to_vec(),
            delimiter: Vec::new(),
        },
    )
    .unwrap();
    let hsp = TabularHsp {
        q_start: 1,
        q_end: 450,
        s_start: 1,
        s_end: 450,
        evalue: 0.0,
        bit_score: 812.0,
        score: 900,
        length: 450,
        gap_opens: 0,
        gaps: 0,
        num_ident: 450,
        engine_ident: 450,
        q_frame: 1,
        s_frame: 1,
        rows: None,
        ops: &[],
        qcovhsp: 50,
    };
    let writer = TabularWriter::new(
        &spec,
        crate::blastinput::app::Program::Blastn,
        "BLASTN 2.17.0+",
        None,
    );
    let mut rows = TabularRows::default();
    let mut out = Vec::new();
    for subject in subjects {
        // The kept subject of a failed row: the last found one, by its index.
        let kept = rows
            .last_found()
            .and_then(|index| subjects.iter().find(|subject| subject.index == index));
        if let Some(stop) = writer.row(
            &mut out,
            &mut rows,
            &TabularQuery::local(b"nq1", 900),
            subject,
            kept.filter(|_| writer.fails(subject)),
            &hsp,
        ) {
            out.extend_from_slice(format!("<stop {}>", stop.subject).as_bytes());
            break;
        }
    }
    String::from_utf8(out).unwrap()
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:828-875 and 1374-1378 (the catch of `SetFields` and `SetSubjectId` of `list`):
// NCBI BLAST+ 2.17.0 `blastn -subject` with two titles `Subject_9 bad x\x81y title`,
// `Subject_7 other \x8dz` (probe `remaining-gaps-20261112/T/t7`, `s.bb.blastn.f6wide`), and a
// found subject before a failed one (`s.gb`): `sseqid` Unknown, `sgi` 0, the Seq-align ids added
// to `sall*` row by row, the counts of `x_ResetFields`, `slen` 0, the scores, the query's ids
// and coverages real, the titles and taxonomy of the last found row.
#[test]
fn failed_lookups_write_ncbis_catch_row() {
    let taxonomy = TabularTaxonomy::default();
    let subject = |id: &'static [u8], failed: Option<&'static [u8]>, index| TabularSubject {
        id,
        accession: id,
        accession_version: id,
        gi: 0,
        all_ids: &[],
        length: 1350,
        titles: None,
        taxonomy: &taxonomy,
        names: None,
        nucleotide: true,
        qcovs: 99,
        qcovus: -1,
        lookup: match failed {
            Some(align_id) => SubjectLookup::Failed(FailedLookup {
                full: align_id,
                accession: align_id,
                subject_id: true,
                all_ids: None,
                empty_handle: false,
            }),
            None => SubjectLookup::Found,
        },
        index,
    };
    let wide = "qseqid sseqid evalue bitscore pident length mismatch qstart sstart slen qlen \
                    nident sgi sallseqid sallgi sallacc stitle salltitles staxids sscinames \
                    sstrand qcovs qcovhsp";
    let bad = |n: &'static [u8]| subject(b"", Some(n), 9);
    let fallback = "\t0.0\t812\t0.000\t0\t0\t0\t0\t0\t900\t0\t0\t";
    let tail = "\tN/A\tN/A\tN/A\tN/A\tN/A\t99\t50\n";
    assert_eq!(
        failed_rows(
            wide,
            &[bad(b"Subject_1"), bad(b"Subject_1"), bad(b"Subject_2")]
        ),
        format!(
            "nq1\tUnknown{fallback}Subject_1\t0\tSubject_1{tail}\
                 nq1\tUnknown{fallback}Subject_1;Subject_1\t0;0\tSubject_1;Subject_1{tail}\
                 nq1\tUnknown{fallback}Subject_1;Subject_1;Subject_2\t0;0;0\t\
                 Subject_1;Subject_1;Subject_2{tail}"
        )
    );
    let rows = failed_rows(wide, &[subject(b"s2", None, 1), bad(b"Subject_2")]);
    assert_eq!(
        rows.lines().nth(1).unwrap(),
        format!(
            "nq1\tUnknown{fallback}s2;Subject_2\t0;0\ts2;Subject_2{}",
            tail.trim_end()
        )
    );
    // Without `sseqid`, `sgi`, `sacc` and `saccver` a `-subject` record's lookup does not run
    // (`x_SetSubjectIds` of a record has no `GetSeqIdList`): the row is the found one's.
    assert_eq!(
        failed_rows(
            "qseqid sallseqid evalue",
            &[subject(b"Subject_9", Some(b"Subject_1"), 0)]
        ),
        "nq1\tSubject_9\t0.0\n"
    );
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1108 (cited at
    // `row_stop_field`)
    // The row stops at the first field where NCBI has no result: `sacc` or `saccver` of the empty
    // `m_SubjectId` at any row, `staxid` at the query's first row; the rows before it and the
    // row's fields before that one, each after its delimiter, are NCBI's bytes (probe of line
    // RG-KB item 18b, `blastn.nq.s_gb.f6sacc`: `nq1\ts2\t...\nnq1\tUnknown\t`).
    let found_then_bad = [subject(b"s2", None, 1), bad(b"Subject_2")];
    assert_eq!(
        failed_rows("qseqid sseqid sacc evalue", &found_then_bad),
        "nq1\ts2\ts2\t0.0\nnq1\tUnknown\t<stop 9>"
    );
    assert_eq!(
        failed_rows("saccver qseqid", &found_then_bad),
        "s2\tnq1\n<stop 9>"
    );
    assert_eq!(
        failed_rows("qseqid evalue staxid sacc", &[bad(b"Subject_2")]),
        "nq1\t0.0\t<stop 9>"
    );
    // A later row's `staxid` prints what the row before set (`N/A` of a FASTA subject): the stop
    // is at `saccver` (probe `blastn.nq.s_bg.f6tax`: `nq1\tN/A\ts2\n...nq1\tN/A\t`).
    assert_eq!(
        failed_rows("qseqid staxid saccver", &found_then_bad),
        "nq1\tN/A\ts2\nnq1\tN/A\t<stop 9>"
    );
    // A found subject, or a failed one whose fields read neither, writes its whole row.
    assert_eq!(
        failed_rows("qseqid sseqid evalue", &found_then_bad),
        "nq1\ts2\t0.0\nnq1\tUnknown\t0.0\n"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/format_flags.cpp:38-43
// The default fields (`qaccver saccver ...`): a row whose `saccver` is NCBI's null pointer stops
// after `qaccver` and its tab; a load that throws stops only at the query's first row
// (`TabularRows::write_thrown_default` writes the later ones).
#[test]
fn default_rows_stop_at_saccver() {
    let mut rows = TabularRows::default();
    let failed = LookupFailure {
        subject_id: true,
        ..LookupFailure::default()
    };
    assert_eq!(rows.default_stop(b"q1", None, 0), None);
    let (written, stop) = rows.default_stop(b"q1", Some(failed), 3).unwrap();
    assert_eq!(written, b"q1\t");
    assert_eq!(stop.subject, 3);
    assert_eq!(
        stop.kind,
        RowStopKind::Refused(RowRefusal::NullPointerAccession)
    );
    assert!(rows
        .default_stop(b"q1", Some(LookupFailure::thrown()), 4)
        .is_some());
    rows.found(0);
    assert!(rows.default_stop(b"q1", Some(failed), 3).is_some());
    assert_eq!(
        rows.default_stop(b"q1", Some(LookupFailure::thrown()), 4),
        None
    );
}

// The end of the run at a stop: the bytes before it, flushed (`ncbi_flush` and `flush`), the
// reads ended, and LOSAT's refusal naming the subject and the program.
#[test]
fn row_stop_end_writes_the_bytes_before_and_refuses() {
    struct Spy {
        bytes: Vec<u8>,
        ncbi_flushed: bool,
        flushed: bool,
    }
    impl std::io::Write for Spy {
        fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
            self.bytes.extend_from_slice(buf);
            Ok(buf.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            self.flushed = true;
            Ok(())
        }
    }
    impl crate::report::ostream::ReportWrite for Spy {
        fn ncbi_flush(&mut self) -> std::io::Result<()> {
            self.ncbi_flushed = true;
            Ok(())
        }
    }
    let mut out = Spy {
        bytes: Vec::new(),
        ncbi_flushed: false,
        flushed: false,
    };
    let mut ended = false;
    let error = row_stop_end(
        &mut out,
        b"q1\t",
        RowStop {
            subject: 1,
            kind: RowStopKind::Refused(RowRefusal::NullPointerAccession),
            lineless: false,
        },
        StoppedSubject::record(1, b"Subject_9"),
        "BLASTN",
        || ended = true,
    );
    assert_eq!(out.bytes, b"q1\t");
    assert!(out.ncbi_flushed);
    assert!(out.flushed);
    assert!(ended);
    assert!(error.downcast_ref::<FailedLookupRefusal>().is_some());
    let text = error.to_string();
    assert!(text.starts_with("subject record 2 (Subject_9) has a title"));
    assert!(text.contains("null pointer exception"));
    assert!(text.ends_with("which is not supported by LOSAT's BLASTN"));
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:86-103
// The end of the run at the alignment exception of a subject whose Bioseq handle is empty (line
// RG-KB item 12-exc): the bytes before it, flushed, the reads ended, and NCBI's exception naming
// the subject's Seq-align id, exit status 255 (NCBI BLAST+ 2.17.0, probe x12e: `blastp -db
// pdbonly -outfmt "6 qseqid sseq"` writes these 345 bytes for `pdb|1AB3|` chain 383, here a
// chain-id `A`). Without the Seq-align id (a `-subject` record) the stop stays LOSAT's refusal.
#[test]
fn row_stop_end_writes_the_bytes_before_and_ncbi_s_alignment_exception() {
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::parse::seq_id_from_text;
    struct Spy {
        bytes: Vec<u8>,
        ncbi_flushed: bool,
    }
    impl std::io::Write for Spy {
        fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
            self.bytes.extend_from_slice(buf);
            Ok(buf.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    impl crate::report::ostream::ReportWrite for Spy {
        fn ncbi_flush(&mut self) -> std::io::Result<()> {
            self.ncbi_flushed = true;
            Ok(())
        }
    }
    let id = seq_id_from_text(b"pdb|1AB3|A", parse_flags::ANY_RAW, &mut |_| {}).expect("a Seq-id");
    let subject = crate::report::db_subject::ParsedSubject::no_bioseq(id);
    let stop = RowStop {
        subject: 2,
        kind: RowStopKind::UnresolvedRow,
        lineless: false,
    };
    let mut out = Spy {
        bytes: Vec::new(),
        ncbi_flushed: false,
    };
    let mut ended = false;
    let error = row_stop_end(
        &mut out,
        b"q1\tAAA\nq1\t",
        stop,
        StoppedSubject::database(2, None, Some(&subject), false),
        "BLASTP",
        || ended = true,
    );
    assert_eq!(out.bytes, b"q1\tAAA\nq1\t");
    assert!(out.ncbi_flushed);
    assert!(ended);
    let native = error
        .downcast_ref::<crate::cli::NativeError>()
        .expect("NCBI's exception");
    assert_eq!(native.exit, 255);
    let thrown = unresolved_row(subject.alignment_id());
    assert_eq!(
        String::from_utf8(thrown.ncbi_what()).unwrap(),
        format!(
            "NCBI C++ Exception:\n    T0 \"{}/src/objtools/alnmgr/alnvec.cpp\", line 102: Error: \
             (CAlnException::eInvalidSeqId) CAlnVec::GetBioseqHandle(): Seq-id cannot be \
             resolved: pdb|1AB3|A\n",
            crate::ncbi_exception::NCBI_BUILD_ROOT
        )
    );
    assert_eq!(
        native.message,
        [b"Error: ".as_slice(), &thrown.what(), b"\n"].concat()
    );
    let refused = row_stop_end(
        &mut Vec::new(),
        b"",
        stop,
        StoppedSubject::record(2, b"Subject_3"),
        "BLASTP",
        || {},
    );
    assert!(refused.downcast_ref::<FailedLookupRefusal>().is_some());
    assert!(refused
        .to_string()
        .contains("NCBI BLAST+ stops with an alignment exception (exit 255)"));
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:828-875 (the catch of the subject block, `SetSubjectId` of `list`, then a return of -1)
// where the load of the subject throws (`DB contains no accession info.`, a batch whose
// prefetch is off; probe of line DBID pfoff-2, `R/pfoff/p2`, `bp.U2.*`, DECISIONS 62 (12)):
// the row keeps the last loaded row's ids, titles and taxonomy, `sall*` add the Seq-align id
// (its GI in `sallgi`), `slen` and the counts are `x_ResetFields`' 0, `qlen` comes only with
// a field of the query block; before any loaded row `sseqid` is `Unknown`, the titles and
// names `N/A` (quoted in CSV).
#[test]
fn a_load_that_throws_writes_the_kept_row() {
    let exception =
        crate::report::db_subject::LookupFailure::ncbi(crate::seqdb::tax_files::NO_ACCESSION_INFO)
            .exception()
            .unwrap();
    let taxonomy = TabularTaxonomy {
        taxid: 9606,
        taxids: vec![9606],
    };
    let none = TabularTaxonomy::default();
    let titles: [&[u8]; 1] = [b"found title"];
    let all_ids = [DeflineIds {
        id: b"gb|AAA00001.1|".to_vec(),
        gi: 7,
        accession: b"AAA00001".to_vec(),
        lineless: false,
    }];
    let found = TabularSubject {
        id: b"gb|AAA00001.1|",
        accession: b"AAA00001",
        accession_version: b"AAA00001.1",
        gi: 7,
        all_ids: &all_ids,
        length: 1350,
        titles: Some(&titles),
        taxonomy: &taxonomy,
        names: None,
        nucleotide: true,
        qcovs: 99,
        qcovus: -1,
        lookup: SubjectLookup::Found,
        index: 0,
    };
    let thrown = TabularSubject {
        id: b"",
        accession: b"",
        accession_version: b"",
        gi: 0,
        all_ids: &[],
        length: 0,
        titles: None,
        taxonomy: &none,
        names: None,
        nucleotide: true,
        qcovs: 98,
        qcovus: -1,
        lookup: SubjectLookup::Throws(ThrownLookup {
            full: b"gi|5|gb|BBB00002.1|",
            gi: 5,
            accession: b"BBB00002",
            exception: &exception,
            bioseq_only: false,
        }),
        index: 1,
    };
    assert!(thrown.throws() && !found.throws());
    assert_eq!(
        failed_rows(
            "qseqid sseqid sacc saccver sgi slen qlen length pident evalue stitle staxids \
                 sstrand qcovs",
            &[found, thrown]
        )
        .lines()
        .nth(1)
        .unwrap(),
        "nq1\tgb|AAA00001.1|\tAAA00001\tAAA00001.1\t7\t0\t900\t0\t0.000\t0.0\tfound title\t9606\tN/A\t98"
    );
    // `qlen` without a field of the query block keeps `x_ResetFields`' 0.
    assert_eq!(
        failed_rows("sseqid qlen slen evalue", &[found, thrown])
            .lines()
            .nth(1)
            .unwrap(),
        "gb|AAA00001.1|\t0\t0\t0.0"
    );
    // `sall*`: the kept lists and the Seq-align id, row by row.
    assert_eq!(
        failed_rows("qseqid sallseqid sallgi sallacc", &[found, thrown, thrown]),
        "nq1\tgb|AAA00001.1|\t7\tAAA00001\n\
             nq1\tgb|AAA00001.1|;gi|5|gb|BBB00002.1|\t7;5\tAAA00001;BBB00002\n\
             nq1\tgb|AAA00001.1|;gi|5|gb|BBB00002.1|;gi|5|gb|BBB00002.1|\t7;5;5\t\
             AAA00001;BBB00002;BBB00002\n"
    );
    // Before any loaded row: `Unknown`, `sgi` 0, the titles `N/A`.
    assert_eq!(
        failed_rows("qseqid sseqid sgi stitle sallseqid evalue", &[thrown]),
        "nq1\tUnknown\t0\tN/A\tgi|5|gb|BBB00002.1|\t0.0\n"
    );
    // The stops (`row_stop_end`): a first row with `sacc`, `saccver` (the default fields) or
    // `staxid`; a later one has a result.
    let spec = |fields: &str| {
        blastp_spec(
            ReportFormat::Tabular,
            &FormatChoice {
                number: 6,
                spec: fields.as_bytes().to_vec(),
                delimiter: Vec::new(),
            },
        )
        .unwrap()
    };
    let thrown = LookupFailure::thrown();
    assert!(failed_lookup_stop(None, thrown, true).is_some());
    assert!(failed_lookup_stop(None, thrown, false).is_none());
    assert!(failed_lookup_stop(Some(&spec("qseqid saccver")), thrown, true).is_some());
    assert!(failed_lookup_stop(Some(&spec("qseqid saccver")), thrown, false).is_none());
    assert!(failed_lookup_stop(Some(&spec("staxid")), thrown, true).is_some());
    assert!(failed_lookup_stop(Some(&spec("qseqid sseqid")), thrown, true).is_none());
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:828-875 (the catch of the subject block) for the default fields (probe of
// line DBID pfoff-2, `R/pfoff/p2`, `*.U2.dflt.6`; review 2, M3): the one writer of the
// default tables' rows of a subject whose load throws (BLASTP's, BLASTN's, TBLASTN's and
// TBLASTX's, `TabularRows::write_thrown_default`; BLASTX's are the `std` fields of
// `TabularWriter::row`) prints `saccver` of the query's last loaded row
// (`TabularRows::found`), the counts and coordinates 0 and the scores; a new
// query's formatter keeps none. The end of the run (`run_end`) writes the rows before it,
// ends the reads and gives NCBI's exception (exit status 2).
#[test]
fn the_default_row_of_a_throw_keeps_the_last_loaded_subject() {
    let config = crate::report::outfmt6::OutputConfig::ncbi_compat();
    let saccver = |index: usize| ["AAA00001.1", "BBB00002.1"][index];
    let mut rows = TabularRows::default();
    assert!(rows.kept_id().is_none());
    rows.found(1);
    assert_eq!(rows.kept_id(), Some(1));
    let mut out = Vec::new();
    rows.write_thrown_default(&mut out, b"q1", saccver, 1e-30, 55.4, &config)
        .unwrap();
    rows.found(0);
    rows.write_thrown_default(&mut out, b"q1", saccver, 0.5, 120.7, &config)
        .unwrap();
    assert_eq!(
        String::from_utf8(out).unwrap(),
        "q1\tBBB00002.1\t0.000\t0\t0\t0\t0\t0\t0\t0\t1.00e-30\t55.4\n\
             q1\tAAA00001.1\t0.000\t0\t0\t0\t0\t0\t0\t0\t0.50\t120\n"
    );
    let exception =
        crate::report::db_subject::LookupFailure::ncbi(crate::seqdb::tax_files::NO_ACCESSION_INFO)
            .exception()
            .unwrap();
    let (mut written, mut ended) = (Vec::new(), false);
    let error = run_end(&mut written, b"rows before\n", &exception, || ended = true);
    assert_eq!(written, b"rows before\n");
    assert!(ended);
    let native = error.downcast::<crate::cli::NativeError>().unwrap();
    assert_eq!(native.exit, 2);
    assert!(
        String::from_utf8_lossy(&native.message).contains("DB contains no accession info."),
        "{}",
        String::from_utf8_lossy(&native.message)
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:833-898: which rows end the run where the load throws (`slen`, the
// letters after the subject block), which are written (a field of that block), and which
// read nothing; `nident` alone reads only on rows with identities.
#[test]
fn a_rows_fields_say_what_its_throw_does() {
    use crate::blastinput::app::Program;
    use crate::report::db_subject::{AfterThrow, FormatThrow, RunThrow};
    let spec = |fields: &str| {
        blastp_spec(
            ReportFormat::CommaSeparatedValues,
            &FormatChoice {
                number: 10,
                spec: fields.as_bytes().to_vec(),
                delimiter: Vec::new(),
            },
        )
        .unwrap()
    };
    let row = |fields: &str, program, ident| spec(fields).row_throw(program, ident);
    assert_eq!(
        row("qseqid stitle slen", Program::Blastp, 1),
        Some(AfterThrow::WritesRow)
    );
    assert_eq!(
        row("qseqid slen", Program::Blastn, 1),
        Some(AfterThrow::EndsRun)
    );
    assert_eq!(
        row("qseqid sseq", Program::Tblastx, 1),
        Some(AfterThrow::EndsRun)
    );
    assert_eq!(
        row("qseqid nident", Program::Blastx, 1),
        Some(AfterThrow::EndsRun)
    );
    assert_eq!(row("qseqid nident", Program::Blastx, 0), None);
    assert_eq!(row("qseqid nident", Program::Blastn, 1), None);
    assert_eq!(row("qseqid evalue qcovs", Program::Tblastn, 1), None);
    assert_eq!(
        spec("qseqid nident").format_throw(Program::Blastx),
        FormatThrow::Writes(RunThrow {
            rows: SubjectFetch::WithIdentities,
            bioseq_rows: SubjectFetch::WithIdentities,
            ..RunThrow::every_row(AfterThrow::EndsRun)
        })
    );
    // `slen` and a field of the alignment block read the subject at every row for lookup throws;
    // for `bioseq_only` (`bioseq_load_throws`, line DBID pfoff-9), `slen` succeeds without
    // loading the Bioseq so `nident slen` throws only on rows with identities.
    assert_eq!(
        spec("qseqid nident slen").throw_rows(Program::Blastx),
        SubjectFetch::Every
    );
    assert_eq!(
        spec("qseqid nident slen").format_throw(Program::Blastx),
        FormatThrow::Writes(RunThrow {
            bioseq_rows: SubjectFetch::WithIdentities,
            ..RunThrow::every_row(AfterThrow::EndsRun)
        })
    );
    assert_eq!(
        spec("qseqid nident slen").row_throw(Program::Blastx, 0),
        Some(AfterThrow::EndsRun)
    );
    assert_eq!(
        spec("qseqid nident slen").row_throw_for(Program::Blastx, 0, true),
        None
    );
    assert_eq!(
        spec("qseqid nident slen").row_throw_for(Program::Blastx, 1, true),
        Some(AfterThrow::EndsRun)
    );
    assert_eq!(
        spec("qseqid slen").row_throw_for(Program::Blastp, 1, true),
        None
    );
    assert_eq!(
        spec("qseqid nident qstart").throw_rows(Program::Blastx),
        SubjectFetch::Every
    );
    assert_eq!(
        spec("qseqid nident qstart").format_throw(Program::Blastx),
        FormatThrow::Writes(RunThrow::every_row(AfterThrow::EndsRun))
    );
    assert_eq!(
        spec("qseqid nident qstart").row_throw(Program::Blastx, 0),
        Some(AfterThrow::EndsRun)
    );
    // The organism report (outfmt 18) leaves out the HSPs of a throwing subject and goes on.
    let report = blastp_spec(
        ReportFormat::TaxFormat,
        &FormatChoice {
            number: 18,
            spec: Vec::new(),
            delimiter: Vec::new(),
        },
    )
    .unwrap();
    assert_eq!(
        report.format_throw(Program::Blastp),
        FormatThrow::Writes(RunThrow::every_row(AfterThrow::WritesRow))
    );
    assert_eq!(
        spec("qseqid evalue").format_throw(Program::Blastx),
        FormatThrow::Unread
    );
}

// NCBI BLAST+ 2.17.0 `blastn -db` of a sequence with an empty title and a taxid whose
// name has 0x81 after one of Homo sapiens (probe `t.tx_bh.blastn.f6all|f6wide`): without
// `sseqid` the lookup fails in `x_SetSubjectIds`, which clears `m_SubjectIds` first, so the
// Seq-align id is the list alone and `slen` is set; the taxonomy is the last found row's.
#[test]
fn a_database_lookup_failing_in_x_set_subject_ids_keeps_the_length() {
    let homo = TabularTaxonomy {
        taxid: 9606,
        taxids: vec![9606],
    };
    let none = TabularTaxonomy::default();
    let titles: [&[u8]; 1] = [b""];
    let subject = |id: &'static [u8], taxonomy, failed: bool, index| TabularSubject {
        id,
        accession: id,
        accession_version: id,
        gi: 0,
        all_ids: &[],
        length: 660,
        titles: Some(&titles),
        taxonomy,
        names: None,
        nucleotide: true,
        qcovs: 100,
        qcovus: -1,
        lookup: if failed {
            SubjectLookup::Failed(FailedLookup {
                full: b"gnl|BL_ORD_ID|0",
                accession: b"BL_ORD_ID:0",
                subject_id: true,
                all_ids: Some(&[]),
                empty_handle: false,
            })
        } else {
            SubjectLookup::Found
        },
        index,
    };
    let found = subject(b"Homo", &homo, false, 1);
    let failed = subject(b"", &none, true, 0);
    assert_eq!(
        failed_rows("qseqid sallseqid sallacc slen staxids", &[found, failed]),
        "nq1\tHomo\tHomo\t660\t9606\nnq1\tgnl|BL_ORD_ID|0\tBL_ORD_ID:0\t660\t9606\n"
    );
    assert_eq!(
        failed_rows("qseqid sseqid slen staxids", &[found, failed]),
        "nq1\tHomo\t660\t9606\nnq1\tUnknown\t0\t9606\n"
    );
}

// NCBI BLAST+ 2.17.0 `blastn -db` of a `-parse_seqids` sequence with the definition lines
// `gb|AB000001.1|` and `lcl|Subject_9`, an empty title and a taxid whose name has 0x81 (probe
// `T/t7/review` `B.gbs9.blastn.f6wide`): `SetSubjectId` finds the Bioseq's `gb` id, and
// `x_SetSubjectIds` throws at the second line after it pushed the first one's ids, so `sall*`
// are the first line's and the Seq-align id; `slen` is set, the counts are `x_ResetFields`'.
#[test]
fn a_lookup_failing_after_the_first_definition_line_keeps_its_ids() {
    let none = TabularTaxonomy::default();
    let titles: [&[u8]; 2] = [b"", b""];
    let before = [DeflineIds {
        id: b"gb|AB000001.1|".to_vec(),
        gi: 0,
        accession: b"AB000001".to_vec(),
        lineless: false,
    }];
    let subject = TabularSubject {
        id: b"gb|AB000001.1|",
        accession: b"AB000001",
        accession_version: b"AB000001.1",
        gi: 0,
        all_ids: &before,
        length: 1350,
        titles: Some(&titles),
        taxonomy: &none,
        names: None,
        nucleotide: true,
        qcovs: 99,
        qcovus: -1,
        lookup: SubjectLookup::Failed(FailedLookup {
            full: b"gb|AB000001.1|",
            accession: b"AB000001",
            subject_id: false,
            all_ids: Some(&before),
            empty_handle: false,
        }),
        index: 0,
    };
    assert_eq!(
        failed_rows(
            "qseqid sseqid slen sallseqid sallgi sallacc evalue",
            &[subject; 2]
        ),
        "nq1\tgb|AB000001.1|\t1350\tgb|AB000001.1|;gb|AB000001.1|\t0;0\tAB000001;AB000001\t0.0\n"
            .repeat(2)
    );
    // `saccver` is the Bioseq's: no stop where only `x_SetSubjectIds` throws.
    assert_eq!(
        failed_rows("qseqid saccver sallseqid", &[subject]),
        "nq1\tAB000001.1\tgb|AB000001.1|;gb|AB000001.1|\n"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:174-185 (`FindBestChoice` of the empty `m_SubjectId`, a null pointer:
// NCBI BLAST+ 2.17.0 exits 255) and :266-273 (`staxid` of an `m_SubjectTaxId` that no row set:
// a different number in each run, probe of line RG T7 `6 qseqid sseqid staxid`).
#[test]
fn failed_lookups_stop_where_ncbi_has_no_result() {
    let spec = |fields: &str| {
        blastp_spec(
            ReportFormat::CommaSeparatedValues,
            &FormatChoice {
                number: 10,
                spec: fields.as_bytes().to_vec(),
                delimiter: Vec::new(),
            },
        )
        .unwrap()
    };
    let stop = |fields: Option<&str>, all_ids: bool, first: bool| {
        let spec = fields.map(spec);
        let failure = LookupFailure {
            subject_id: true,
            all_ids,
            bioseq: false,
            length: false,
            lineless: false,
            map_length: false,
        };
        failed_lookup_stop(spec.as_ref(), failure, first).is_some()
    };
    assert!(stop(None, false, false));
    assert!(stop(Some(""), false, false));
    assert!(stop(Some("qseqid sacc"), false, false));
    assert!(stop(Some("qseqid saccver"), true, false));
    assert!(!stop(Some("qseqid sseqid evalue"), false, true));
    assert!(stop(Some("qseqid sseqid staxid"), false, true));
    assert!(!stop(Some("qseqid sseqid staxid"), false, false));
    assert!(!stop(Some("qseqid sallseqid staxid"), false, true));
    assert!(stop(Some("qseqid sallseqid staxid"), true, true));
    // `SetSubjectId` finds the ids where only `x_SetSubjectIds` throws: no null pointer.
    let only_all = LookupFailure {
        subject_id: false,
        all_ids: true,
        bioseq: false,
        length: false,
        lineless: false,
        map_length: false,
    };
    assert!(failed_lookup_stop(Some(&spec("qseqid saccver sallseqid")), only_all, false).is_none());
    assert!(failed_lookup_stop(None, only_all, true).is_none());
    // The field of the stop (`row_stop_field`): the first that NCBI has no result for.
    let field = |fields: Option<&str>, failure, first| {
        row_stop_field(fields.map(spec).as_ref(), failure, first).map(|(at, _)| at)
    };
    let failed = LookupFailure {
        subject_id: true,
        ..LookupFailure::default()
    };
    assert_eq!(field(None, failed, false), Some(1));
    assert_eq!(field(Some("qseqid staxid sacc"), failed, true), Some(1));
    assert_eq!(field(Some("qseqid staxid sacc"), failed, false), Some(2));
    assert_eq!(field(Some("qseqid sseqid staxid"), failed, false), None);
    assert_eq!(field(Some("qseqid sseqid evalue"), failed, true), None);
}

// Line RG D1c-1c-b PR 2b (NCBI BLAST+ 2.17.0 probe `D/logs/d1c1cb/probe`: `6 qseqid sallacc` exits
// 255 after `<query>\t<the accessions of the lines before>;`): the `sallacc` of a subject with a
// definition line without a Seq-id takes the label of that line's null best id at every row,
// with no `catch`; the other fields have a result (`Unknown`, 0, `N/A`). LOSAT writes NCBI's
// bytes before the stop and refuses the report there, naming the subject and the program.
#[test]
fn the_sallacc_of_a_line_without_a_seq_id_stops_at_every_row() {
    let spec = |fields: &str| {
        blastp_spec(
            ReportFormat::Tabular,
            &FormatChoice {
                number: 6,
                spec: fields.as_bytes().to_vec(),
                delimiter: Vec::new(),
            },
        )
        .unwrap()
    };
    let lineless = LookupFailure {
        lineless: true,
        ..LookupFailure::default()
    };
    for first in [true, false] {
        assert_eq!(
            failed_lookup_stop(Some(&spec("qseqid sallacc")), lineless, first),
            Some(RowStopKind::Refused(RowRefusal::LinelessAccession))
        );
        assert!(failed_lookup_stop(
            Some(&spec("qseqid sallseqid sallgi salltitles saccver")),
            lineless,
            first
        )
        .is_none());
        assert!(failed_lookup_stop(None, lineless, first).is_none());
    }
    let all_ids = [
        DeflineIds {
            id: b"gb|AAA00001.1|".to_vec(),
            gi: 0,
            accession: b"AAA00001".to_vec(),
            lineless: false,
        },
        DeflineIds {
            id: b"Unknown".to_vec(),
            gi: 0,
            accession: Vec::new(),
            lineless: true,
        },
    ];
    let none = TabularTaxonomy::default();
    let subject = TabularSubject {
        id: b"gb|AAA00001.1|",
        accession: b"AAA00001",
        accession_version: b"AAA00001.1",
        gi: 0,
        all_ids: &all_ids,
        length: 100,
        titles: None,
        taxonomy: &none,
        names: None,
        nucleotide: false,
        qcovs: 100,
        qcovus: -1,
        lookup: SubjectLookup::Found,
        index: 1,
    };
    let query = TabularQuery::local(b"q1", 100);
    let hsp = TabularHsp {
        q_start: 1,
        q_end: 10,
        s_start: 1,
        s_end: 10,
        evalue: 1e-5,
        bit_score: 30.0,
        score: 60,
        length: 10,
        gap_opens: 0,
        gaps: 0,
        num_ident: 10,
        engine_ident: 10,
        q_frame: 0,
        s_frame: 0,
        rows: None,
        ops: &[],
        qcovhsp: 10,
    };
    let s = spec("qseqid sallacc evalue");
    let writer = TabularWriter::new(
        &s,
        crate::blastinput::app::Program::Blastp,
        "BLASTP 2.17.0+",
        None,
    );
    let mut rows = TabularRows::default();
    let mut buf = Vec::new();
    let stop = writer.row(&mut buf, &mut rows, &query, &subject, None, &hsp);
    assert_eq!(buf, b"q1\tAAA00001;");
    assert_eq!(
        stop,
        Some(RowStop {
            subject: 1,
            kind: RowStopKind::Refused(RowRefusal::LinelessAccession),
            lineless: true,
        })
    );
    let mut out = Vec::new();
    let error = row_stop_end(
        &mut out,
        &buf,
        stop.unwrap(),
        StoppedSubject::database(1, None, None, true),
        "BLASTP",
        || {},
    );
    assert_eq!(out, b"q1\tAAA00001;");
    assert_eq!(
        error.to_string(),
        format!(
            "database sequence 1 has a definition line without a Seq-id (a hand-edited database); \
             {LINELESS_ACCESSION_NULL_POINTER}, which is not supported by LOSAT's BLASTP"
        )
    );
}

#[test]
fn btop_counts_runs() {
    use crate::common::GapEditOp::{Del, Sub};
    let mut out = Vec::new();
    write_btop(&mut out, b"ACGT-A", b"ACCTTA", &[Sub(4), Del(1), Sub(1)]);
    assert_eq!(out, b"2GC1-T1");
}

// tabular.cpp:982-1027 (cited at `push_alignment_row` and `write_btop`): a row's end gaps (its
// gap operations of the script before its first letter and after its last, `row_end_gaps`) are
// spaces, its inner gaps `-`; an end-gap column of `btop` is a letter and a space.
#[test]
fn end_gaps_are_spaces_in_the_rows_and_btop() {
    use crate::common::GapEditOp::{Del, Ins, Sub};
    use crate::report::serial::seqalign::AlignRow::{Query, Subject};
    let mut out = Vec::new();
    let script = [Del(3), Sub(2), Del(1), Sub(2), Del(2)];
    push_alignment_row(&mut out, b"---AC-DE--", &script, Query);
    assert_eq!(out, b"   AC-DE  ");
    out.clear();
    push_alignment_row(&mut out, b"MKV-L", &[Sub(3), Del(1), Sub(1)], Query);
    assert_eq!(out, b"MKV-L");
    out.clear();
    let script = [Ins(3), Sub(2), Del(1), Sub(1)];
    push_alignment_row(&mut out, b"---ACKD", &script, Subject);
    assert_eq!(out, b"   ACKD");
    out.clear();
    write_btop(&mut out, b"MQLAC-D", b"---ACKD", &script);
    assert_eq!(out, b"M Q L 2-K1");
    out.clear();
    write_btop(
        &mut out,
        b"AC-DKK",
        b"ACGD--",
        &[Sub(2), Del(1), Sub(1), Ins(2)],
    );
    assert_eq!(out, b"2-G1K K ");
    // Rows whose `-` fill a segment, without a script (BLASTX's mapped row past a query's end,
    // db.x2g.bx.s1o.subj.6w and .10: NCBI's `TCGGCATGGCTG-` and BTOP `...-X`).
    out.clear();
    push_alignment_row(&mut out, b"TCG-", &[], Query);
    assert_eq!(out, b"TCG-");
    out.clear();
    write_btop(&mut out, b"TCG-", b"TANX", &[]);
    assert_eq!(out, b"1CAGN-X");
    // A `-` that is a residue (a PSSM query's gap residue, a database's stored gap character) is
    // a letter of the script, no end gap (M4a-1c LG probe `ts_std0first.f2`: NCBI's qseq
    // `-ASLG...` and BTOP `-M23...` for a query whose first residue is the gap residue).
    out.clear();
    push_alignment_row(&mut out, b"-ASL-", &[Sub(4), Del(1)], Query);
    assert_eq!(out, b"-ASL ");
    out.clear();
    write_btop(&mut out, b"-ASL", b"MASL", &[Sub(4)]);
    assert_eq!(out, b"-M3");
    out.clear();
    write_btop(&mut out, b"MASLK", b"MASL-", &[Sub(5)]);
    assert_eq!(out, b"4K-");
}

// Review S1 of PS15a-2 (`tmp/rev15a2/col`, every field alone against NCBI with a profile whose id
// is `lcl|Query_1`): the RPS programs refuse outfmt 18 and 20 only where NCBI's bytes differ.
#[test]
fn an_rps_report_refuses_a_generated_id_where_ncbi_shows_the_query() {
    use crate::blastinput::app::Program;
    let spec = |number: i32, format: ReportFormat, fields: &str| {
        TabularSpec::of_app(
            format,
            &FormatChoice {
                number,
                spec: fields.as_bytes().to_vec(),
                delimiter: Vec::new(),
            },
            crate::report::archive::options::RequestKind::Rpsblast,
        )
        .unwrap()
    };
    let csv = |fields: &str| spec(20, ReportFormat::CommaSeparatedValuesWithHeader, fields);
    let differs = |spec: &TabularSpec, program, ident, taxid, taxdb| {
        crate::report::query_bioseq::tabular_differs_for_generated_id(
            Some(spec),
            program,
            ident,
            (
                crate::report::query_bioseq::FoundShows::query(taxid, true),
                taxdb,
                false,
            ),
            &crate::report::query_bioseq::FoundMatch::default,
        )
    };
    let refuses =
        |fields: &str, program, ident, taxid| differs(&csv(fields), program, ident, taxid, true);
    for program in [Program::Blastp, Program::Blastx] {
        // The profile's own ids and the scores: NCBI's bytes.
        for fields in [
            "qseqid sseqid sacc saccver sgi sallgi evalue",
            "qseqid bitscore score qcovs qcovus",
        ] {
            assert!(!refuses(fields, program, 5, true), "{fields} {program:?}");
        }
        // What NCBI finds by the id beyond it: refused.
        for fields in [
            "qseqid sallseqid",
            "qseqid sallacc",
            "qseqid stitle",
            "qseqid salltitles",
            "qseqid staxids",
            "qseqid slen",
            "qseqid sseq",
            "qseqid pident",
            "",
        ] {
            assert!(refuses(fields, program, 5, false), "{fields} {program:?}");
        }
        // Taxonomy: only where the profile has a taxid; its names only with a taxonomy database
        // (without one both print `N/A`, probe `rps.f6tx` of `x71/fix2/rps18`; review 1, N4).
        for fields in ["qseqid staxid", "qseqid ssciname", "qseqid sskingdoms"] {
            assert!(!refuses(fields, program, 5, false), "{fields} {program:?}");
            assert!(refuses(fields, program, 5, true), "{fields} {program:?}");
        }
        assert!(differs(&csv("qseqid staxid"), program, 5, true, false));
        for fields in ["qseqid ssciname", "qseqid sskingdoms", "qseqid scomnames"] {
            assert!(
                !differs(&csv(fields), program, 5, true, false),
                "{fields} {program:?}"
            );
        }
        // `nident` where the block opens for it (identities).
        assert!(!refuses("qseqid nident", program, 0, false));
        assert!(refuses("qseqid nident", program, 1, false));
        // The organism report: only a profile with a taxid that the taxonomy database names
        // (probe `tx.bp.qid.f18` of line RG item X7-1: without one NCBI lists neither); outfmt 6, 7
        // and 10 as 20 (line RG item X7-1).
        let report = spec(18, ReportFormat::TaxFormat, "");
        assert!(!differs(&report, program, 5, false, true));
        assert!(!differs(&report, program, 5, true, false));
        assert!(differs(&report, program, 5, true, true));
        for (number, format) in [
            (6, ReportFormat::Tabular),
            (7, ReportFormat::TabularWithComments),
            (10, ReportFormat::CommaSeparatedValues),
        ] {
            assert!(differs(
                &spec(number, format, "qseqid stitle"),
                program,
                5,
                true,
                true
            ));
            assert!(!differs(
                &spec(number, format, "qseqid sseqid"),
                program,
                5,
                true,
                true
            ));
        }
    }
    // RPSBLAST: the query's letters and the strand; RPSTBLASTN: the alignment block throws.
    for fields in ["qseqid qseq", "qseqid sstrand", "qseqid qstart length"] {
        assert!(!refuses(fields, Program::Blastp, 5, false), "{fields}");
        assert!(refuses(fields, Program::Blastx, 5, false), "{fields}");
    }
    // A found query whose record is the profile's sequence letter for letter (`compare_found`:
    // `rpscol`'s query `qp1`): its letters and length are the profile's, its titles, ids and
    // taxonomy are not; RPSTBLASTN's block still throws.
    let both = || crate::report::query_bioseq::FoundMatch {
        length: true,
        aligned: true,
        unstraddled: true,
    };
    let same = |spec: Option<&TabularSpec>, program| {
        crate::report::query_bioseq::tabular_differs_for_generated_id(
            spec,
            program,
            5,
            (
                crate::report::query_bioseq::FoundShows::query(true, true),
                true,
                false,
            ),
            &both,
        )
    };
    for fields in [
        "qseqid sseq pident mismatch btop",
        "qseqid slen positive ppos",
    ] {
        assert!(!same(Some(&csv(fields)), Program::Blastp), "{fields}");
        assert!(same(Some(&csv(fields)), Program::Blastx), "{fields}");
    }
    for fields in [
        "qseqid stitle",
        "qseqid sallseqid",
        "qseqid staxids",
        "qseqid ssciname",
    ] {
        assert!(same(Some(&csv(fields)), Program::Blastp), "{fields}");
    }
    assert!(!same(None, Program::Blastp));
    assert!(same(None, Program::Blastx));
    assert!(!same(None, Program::Blastn));
    assert!(same(
        Some(&spec(18, ReportFormat::TaxFormat, "")),
        Program::Blastp
    ));
    // Letters over the HSPs without the length: `slen` differs, the letters do not
    // (`bp.tail.f6slen`, `bp.tail.f6btop` of `x71/fix2/ev2`).
    let aligned = || crate::report::query_bioseq::FoundMatch {
        length: false,
        aligned: true,
        unstraddled: true,
    };
    let tail = |fields: &str| {
        crate::report::query_bioseq::tabular_differs_for_generated_id(
            Some(&csv(fields)),
            Program::Blastp,
            5,
            (
                crate::report::query_bioseq::FoundShows::query(false, true),
                false,
                false,
            ),
            &aligned,
        )
    };
    assert!(tail("qseqid sseqid slen"));
    assert!(!tail(
        "qseqid sseqid sseq pident nident mismatch positive ppos btop"
    ));
}

/// The exception of a query of the molecule `other` names the coding of its Seq-data (NCBI's
/// object manager converts it to the coding 1).
#[test]
fn the_sequence_exception_names_the_codings_of_the_query() {
    for coding in [2, 8, 10] {
        let message = query_sequence_exception(coding).get_msg().to_vec();
        assert_eq!(
            message,
            format!("Incompatible sequence codings: {coding} -> 1").into_bytes()
        );
    }
}

/// A table row counts only the columns inside the query row's aligned range
/// (`TabularHsp::within_query_range` of its script, NCBI's `GetAlignLengths`): the query row's end
/// gaps of a Smith-Waterman alignment come off `length`, `gaps` and `gapopen`; a subject row's end
/// gaps and the inner gaps of an X-drop script stay.
#[test]
fn table_counts_leave_out_the_query_rows_end_gaps() {
    use crate::common::GapEditOp::{self, Del, Ins, Sub};
    let counts = |length, gap_opens, gaps, ops: &[GapEditOp]| {
        let hsp = TabularHsp {
            q_start: 1,
            q_end: 190,
            s_start: 1,
            s_end: 285,
            evalue: 1e-100,
            bit_score: 380.0,
            score: 990,
            length,
            gap_opens,
            gaps,
            num_ident: 190,
            engine_ident: 190,
            q_frame: 0,
            s_frame: 0,
            rows: None,
            ops,
            qcovhsp: 100,
        }
        .within_query_range();
        (hsp.length, hsp.gaps, hsp.gap_opens)
    };
    // The probe's alignment: 95 gaps before the query's first letter.
    assert_eq!(counts(285, 1, 95, &[Del(95), Sub(190)]), (190, 0, 0));
    // A gap end in the query's row, with an inner gap that stays.
    assert_eq!(
        counts(20, 2, 6, &[Sub(10), Ins(2), Sub(4), Del(4)]),
        (16, 2, 1)
    );
    // The subject row's end gaps are inside the query row's range.
    assert_eq!(counts(14, 2, 4, &[Ins(3), Sub(10), Ins(1)]), (14, 4, 2));
    // An X-drop script (a substitution at each end) and an ungapped HSP keep their counts.
    let xdrop = [Sub(10), Ins(1), Sub(5), Del(2), Sub(3)];
    assert_eq!(counts(21, 2, 3, &xdrop), (21, 3, 2));
    assert_eq!(counts(190, 0, 0, &[]), (190, 0, 0));
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:833-1085
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1233-1245
// NCBI reference (598d8ae6): c++/src/corelib/ncbiobj.cpp:1002-1014
// Without a subject-block field, an empty subject handle is not caught in `SetFields`' subject
// block; NCBI throws `CAlnException::eInvalidSeqId` in `CAlnVec::GetWholeAlnSeqString` on the
// subject row, or `CCoreException::eNullPtr` in `CAlignFormatUtil::GetFrame` for translated-subject
// minus-strand HSPs (plus-strand HSPs compute `(start % 3) + 1` without touching the handle). With
// a subject-block field (such as `sseqid`), NCBI catches the empty handle and prints its fallback
// row.
#[test]
fn empty_handle_tabular_fields_stop_only_without_subject_block_catch() {
    use crate::blastinput::app::Program;
    let spec = |fields: &str| {
        blastp_spec(
            ReportFormat::Tabular,
            &FormatChoice {
                number: 6,
                spec: fields.as_bytes().to_vec(),
                delimiter: Vec::new(),
            },
        )
        .unwrap()
    };
    let empty = LookupFailure::empty_handle();
    let plain = LookupFailure {
        subject_id: true,
        all_ids: true,
        ..LookupFailure::default()
    };
    // `GetNoFetch`: BLASTN's report.
    let no_fetch = |program: Program| program == Program::Blastn;
    // A subject-block field catches the empty handle before the alignment block runs, on either
    // strand, whatever the identities.
    for (fields, program) in [
        ("sseqid sseq", Program::Blastp),
        ("sseqid qseq", Program::Blastn),
        ("stitle pident", Program::Blastx),
        ("sseqid sframe qstart", Program::Tblastx),
        ("sseqid nident", Program::Tblastx),
    ] {
        let s = spec(fields);
        assert_eq!(
            s.empty_handle_stop(no_fetch(program), true, true, 10, false),
            None,
            "{fields} {program:?}"
        );
    }
    // The lookup's own stops (`failed_lookup_stop`) are not those of the empty handle.
    assert!(failed_lookup_stop(Some(&spec("qseqid sseq")), empty, true).is_none());
    // Without a subject-block field, sequence/scoring fields throw an alignment exception on empty
    // handle regardless of strand and identities, except in a row that ends at the query block's
    // `catch` (`left`: `SetFields` returns before the counts' block).
    for fields in [
        "qseqid sseq",
        "qseqid qseq",
        "qseqid positive",
        "qseqid ppos",
        "qseqid btop",
    ] {
        let s = spec(fields);
        for program in [
            Program::Blastp,
            Program::Blastn,
            Program::Blastx,
            Program::Tblastn,
            Program::Tblastx,
        ] {
            assert!(
                s.empty_handle_reads_letters(no_fetch(program), 0, false),
                "{fields} {program:?}"
            );
            for minus in [false, true] {
                assert_eq!(
                    s.empty_handle_stop(no_fetch(program), true, minus, 0, false),
                    Some(RowStopKind::UnresolvedRow),
                    "{fields} {program:?}"
                );
                assert_eq!(
                    s.empty_handle_stop(no_fetch(program), true, minus, 10, true),
                    None,
                    "{fields} {program:?} left"
                );
            }
            assert!(
                failed_lookup_stop(Some(&s), plain, false).is_none(),
                "{fields} {program:?}"
            );
        }
    }
    // `pident`/`nident`/`mismatch` throw outside BLASTN, and do not throw in BLASTN alone;
    // `nident` alone opens the counts' block only with identities (tabular.cpp:900-908).
    for fields in ["qseqid pident", "qseqid nident", "qseqid mismatch"] {
        let s = spec(fields);
        assert!(!s.empty_handle_reads_letters(true, 10, false), "{fields}");
        assert!(s.empty_handle_reads_letters(false, 10, false), "{fields}");
        assert!(
            !s.empty_handle_reads_letters(false, 10, true),
            "{fields} left"
        );
        assert_eq!(
            s.empty_handle_reads_letters(false, 0, false),
            fields != "qseqid nident",
            "{fields} without identities"
        );
    }
    // `sframe`/`frames` with an `opens_counts` field throw a null pointer exception for
    // translated (Std-seg) minus-strand rows only; plus-strand rows do not stop. The row's form
    // decides the frame, whatever the report's program (blast_formatter's Std-seg rows of a
    // BLASTN file, `translated_rows`).
    for fields in ["qseqid qstart sframe", "qseqid length frames"] {
        let s = spec(fields);
        assert!(s.empty_handle_reads_minus_frame(true, 0, false));
        assert!(!s.empty_handle_reads_minus_frame(false, 0, false));
        assert!(!s.empty_handle_reads_minus_frame(true, 0, true));
        for no_fetch in [false, true] {
            assert_eq!(s.empty_handle_stop(no_fetch, false, true, 10, false), None);
            assert_eq!(s.empty_handle_stop(no_fetch, true, false, 10, false), None);
            assert_eq!(
                s.empty_handle_stop(no_fetch, true, true, 10, false),
                Some(RowStopKind::Refused(RowRefusal::EmptyHandleFrame)),
                "{fields} {no_fetch}"
            );
        }
    }
    // `nident` with `sframe` opens the counts' block (and reads the frame) only with identities.
    let nident_frame = spec("qseqid nident sframe");
    assert_eq!(
        nident_frame.empty_handle_stop(true, true, true, 0, false),
        None
    );
    assert_eq!(
        nident_frame.empty_handle_stop(true, true, true, 10, false),
        Some(RowStopKind::Refused(RowRefusal::EmptyHandleFrame))
    );
    // `TabularWriter::row` writes plus-strand empty-handle rows and stops before writing any byte
    // of a minus-strand empty-handle row (with earlier rows intact).
    let frame_spec = spec("qseqid qstart sframe");
    let writer = TabularWriter::new(&frame_spec, Program::Tblastn, "TBLASTN 2.17.0+", None);
    let none = TabularTaxonomy::default();
    let empty_subject = TabularSubject {
        id: b"pdb|1AB3|",
        accession: b"1AB3",
        accession_version: b"1AB3",
        gi: 0,
        all_ids: &[],
        length: 0,
        titles: None,
        taxonomy: &none,
        names: None,
        nucleotide: true,
        qcovs: 100,
        qcovus: -1,
        lookup: SubjectLookup::Failed(FailedLookup {
            full: b"pdb|1AB3|",
            accession: b"1AB3",
            subject_id: true,
            all_ids: None,
            empty_handle: true,
        }),
        index: 0,
    };
    let query = TabularQuery::local(b"q1", 100);
    let mut hsp = TabularHsp {
        q_start: 1,
        q_end: 10,
        s_start: 1,
        s_end: 30,
        evalue: 1e-5,
        bit_score: 30.0,
        score: 60,
        length: 10,
        gap_opens: 0,
        gaps: 0,
        num_ident: 10,
        engine_ident: 10,
        q_frame: 0,
        s_frame: 1,
        rows: None,
        ops: &[],
        qcovhsp: 10,
    };
    let mut rows = TabularRows::default();
    let mut buf = Vec::new();
    let mut write_row = |out: &mut Vec<u8>, hsp: &TabularHsp<'_>| {
        writer.row(out, &mut rows, &query, &empty_subject, None, hsp)
    };
    assert!(write_row(&mut buf, &hsp).is_none());
    let first_row = buf.clone();
    assert_eq!(first_row, b"q1\t1\t1\n");
    hsp.s_frame = -1;
    let stop = write_row(&mut buf, &hsp).unwrap();
    assert_eq!(buf, first_row);
    assert_eq!(
        stop.kind,
        RowStopKind::Refused(RowRefusal::EmptyHandleFrame)
    );
    // The refusal's words are those of the minus-strand frame's null pointer.
    let text = RowRefusal::EmptyHandleFrame.text();
    assert!(
        text.contains("null pointer exception") && text.contains("minus-strand"),
        "{text}"
    );
    // A row that reads the subject's letters stops at NCBI's alignment exception on either
    // strand, before any byte of it (`row_stop_end` writes the exception).
    let letters_spec = spec("qseqid sseq");
    let letters = TabularWriter::new(&letters_spec, Program::Tblastn, "TBLASTN 2.17.0+", None);
    let mut letters_rows = TabularRows::default();
    for s_frame in [1, -1] {
        hsp.s_frame = s_frame;
        let mut out = b"q0\tAAA\n".to_vec();
        let stop = letters
            .row(
                &mut out,
                &mut letters_rows,
                &query,
                &empty_subject,
                None,
                &hsp,
            )
            .expect("a stop");
        assert_eq!(out, b"q0\tAAA\n");
        assert_eq!(stop.kind, RowStopKind::UnresolvedRow);
        assert_eq!(stop.subject, 0);
    }
    // blast_formatter's Std-seg rows of a BLASTN report (`translated_rows`): the letters follow
    // BLASTN (`mismatch` fetches none, tabular.cpp:978-980), the minus-strand frame the row's
    // form (tabular.cpp:1071-1085).
    let mismatch_spec = spec("qseqid mismatch");
    let std_rows = [&mismatch_spec, &frame_spec]
        .map(|s| TabularWriter::new(s, Program::Blastn, "BLASTN 2.17.0+", None).translated_rows());
    let mut rows = TabularRows::default();
    let mut buf = Vec::new();
    assert!(std_rows[0]
        .row(&mut buf, &mut rows, &query, &empty_subject, None, &hsp)
        .is_none());
    assert_eq!(buf, b"q1\t0\n");
    let stop = std_rows[1]
        .row(&mut buf, &mut rows, &query, &empty_subject, None, &hsp)
        .unwrap();
    assert_eq!(
        stop.kind,
        RowStopKind::Refused(RowRefusal::EmptyHandleFrame)
    );
    assert_eq!(
        mismatch_spec.subject_fetch_rows(Program::Blastn, true),
        SubjectFetch::Never
    );
    assert_eq!(
        mismatch_spec.subject_fetch_rows(Program::Blastp, true),
        mismatch_spec.subject_fetch(Program::Tblastn)
    );
    assert_eq!(
        frame_spec.subject_fetch_rows(Program::Blastn, true),
        frame_spec.subject_fetch(Program::Tblastn)
    );
    // The writer asks the pre-pass's rule of the row (blast_formatter `PrePass::row`): TBLASTX's
    // `nident` alone reads the letters only where the row has identities (NCBI: `q1\t0` for an
    // HSP of the empty handle without identities), BLASTN's never.
    hsp.s_frame = 1;
    let nident_spec = spec("qseqid nident");
    let tblastx = TabularWriter::new(&nident_spec, Program::Tblastx, "TBLASTX 2.17.0+", None);
    let blastn = TabularWriter::new(&nident_spec, Program::Blastn, "BLASTN 2.17.0+", None);
    let mut rows = TabularRows::default();
    let mut buf = Vec::new();
    (hsp.num_ident, hsp.engine_ident) = (0, 0);
    assert!(tblastx
        .row(&mut buf, &mut rows, &query, &empty_subject, None, &hsp)
        .is_none());
    assert_eq!(buf, b"q1\t0\n");
    (hsp.num_ident, hsp.engine_ident) = (10, 10);
    let stop = tblastx
        .row(&mut buf, &mut rows, &query, &empty_subject, None, &hsp)
        .expect("the letters of a row with identities");
    assert_eq!(stop.kind, RowStopKind::UnresolvedRow);
    assert_eq!(buf, b"q1\t0\n");
    assert!(blastn
        .row(&mut buf, &mut rows, &query, &empty_subject, None, &hsp)
        .is_none());
    assert_eq!(buf, b"q1\t0\nq1\t10\n");
    // A row that ends at the query block's `catch` (`TabularQuery::caught`) writes its fields
    // before the catch and `x_ResetFields`' empty letters (NCBI: `Query_1\t`); the same row
    // without the catch reads the subject's letters.
    let caught = TabularQuery {
        id: b"Query_1",
        accession: b"Query_1",
        accession_version: b"Query_1",
        gi: 0,
        length: 0,
        caught: true,
    };
    let mut rows = TabularRows::default();
    let mut buf = Vec::new();
    (hsp.num_ident, hsp.engine_ident) = (0, 0);
    for s_frame in [1, -1] {
        hsp.s_frame = s_frame;
        assert!(letters
            .row(&mut buf, &mut rows, &caught, &empty_subject, None, &hsp)
            .is_none());
    }
    assert_eq!(buf, b"Query_1\t\nQuery_1\t\n");
    let uncaught = TabularQuery {
        caught: false,
        ..caught
    };
    assert_eq!(
        letters
            .row(&mut buf, &mut rows, &uncaught, &empty_subject, None, &hsp)
            .map(|stop| stop.kind),
        Some(RowStopKind::UnresolvedRow)
    );
    // `nident` and `sframe` of a minus-strand Std-seg row in a BLASTN report: the frame's null
    // pointer only where the engine's identities open NCBI's counts' block; without them the row
    // shows the frame it is given (`TabularSpec::shows_counts`; NCBI's 0).
    let nident_frame_rows =
        TabularWriter::new(&nident_frame, Program::Blastn, "BLASTN 2.17.0+", None)
            .translated_rows();
    let mut rows = TabularRows::default();
    let mut buf = Vec::new();
    hsp.s_frame = -1;
    assert!(nident_frame_rows
        .row(&mut buf, &mut rows, &query, &empty_subject, None, &hsp)
        .is_none());
    assert_eq!(buf, b"q1\t0\t-1\n");
    (hsp.num_ident, hsp.engine_ident) = (10, 10);
    assert_eq!(
        nident_frame_rows
            .row(&mut buf, &mut rows, &query, &empty_subject, None, &hsp)
            .map(|stop| stop.kind),
        Some(RowStopKind::Refused(RowRefusal::EmptyHandleFrame))
    );
    // Standalone `sframe`/`frames` never open the alignment block.
    for program in [Program::Tblastx, Program::Tblastn] {
        assert_eq!(
            spec("qseqid sframe frames").empty_handle_stop(
                no_fetch(program),
                true,
                true,
                10,
                false
            ),
            None
        );
    }
}

// Line DBID hr-2: a table whose `slen` is its only field of the subject's Bioseq asks NCBI's scope
// for the length apart (`sequence::GetLength`, tabular.cpp:891-898: `light_length`), and a table
// prints identities that NCBI counts on the Bioseq's letters (`prints_identities`, the default
// fields too).
#[test]
fn a_table_reads_the_length_apart_and_prints_identities_by_its_fields() {
    let spec = |fields: &str| {
        blastp_spec(
            ReportFormat::Tabular,
            &FormatChoice {
                number: 6,
                spec: fields.as_bytes().to_vec(),
                delimiter: Vec::new(),
            },
        )
        .unwrap()
    };
    assert!(spec("qseqid slen evalue").light_length());
    assert!(!spec("qseqid sseqid slen evalue").light_length());
    assert!(!spec("qseqid stitle slen").light_length());
    assert!(!spec("qseqid sseqid evalue").light_length());
    assert!(prints_identities(None));
    for fields in [
        "qseqid nident",
        "qseqid pident",
        "qseqid mismatch",
        "std qcovhsp",
    ] {
        assert!(prints_identities(Some(&spec(fields))), "{fields}");
    }
    assert!(!prints_identities(Some(&spec(
        "qseqid sseqid slen positive"
    ))));
    // With the rows, the identities are the rows' (line DBID hr-2c).
    assert!(!prints_identities(Some(&spec("qseqid pident sseq"))));
    assert!(!prints_identities(Some(&spec("qseqid nident btop"))));
}

// RG-KB 9b-2 (probe `K/kb/i9b2/probe`, NCBI BLAST+ 2.17.0): a row reads the subject's definition
// line again, which posts each byte outside ' ' ..= '~' of its title once, only for its `sall*`
// ids, taxonomy and title fields, whatever their number; not for `sseqid`, `sacc` or `sgi`.
#[test]
fn rows_read_the_definition_line_for_their_ids_taxonomy_and_titles() {
    let spec = |kind: TabularKind, fields: &str| TabularSpec {
        kind,
        fields: parse_fields(fields),
        delimiter: "\t".into(),
        scores: crate::report::tabular::InsertedScores::of_text(fields.as_bytes()),
    };
    for fields in [
        "std",
        "qseqid sseqid sacc saccver sgi evalue",
        "qseqid sstart send slen sseq",
    ] {
        assert!(
            !spec(TabularKind::Tabular, fields).reads_defline(),
            "{fields}"
        );
    }
    for fields in [
        "std stitle",
        "qseqid salltitles",
        "qseqid sallseqid",
        "qseqid sallgi",
        "qseqid sallacc",
        "qseqid staxid",
        "qseqid ssciname",
        "qseqid scomname",
        "qseqid sblastname",
        "qseqid sskingdom",
        "qseqid staxids",
        "qseqid sscinames",
        "qseqid scomnames",
        "qseqid sblastnames",
        "qseqid sskingdoms",
        "stitle salltitles staxids",
    ] {
        for kind in [TabularKind::Tabular, TabularKind::Commented] {
            assert!(spec(kind, fields).reads_defline(), "{fields}");
        }
        assert!(
            !spec(TabularKind::TaxReport, fields).reads_defline(),
            "{fields}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:836-877 (the subject block: `SetSubjectId`, then `GetBioseqLength`, whose throw the catch takes)
// A -subject Bioseq of 4294967295 letters whose map BL2SEQ_LEGACY's prefetch made (probes
// of6_t_huge1, of6_t_huge1_all of agent E3 and of6_l_huge1x2_ids of agent E3L, 2026-11-27): the
// row's ids are the subject's own, `sall*` add the Seq-align id row by row, `slen` and the counts
// are `x_ResetFields`' 0; before a found row `staxid` reads NCBI's uninitialised member.
#[test]
fn a_length_that_throws_writes_the_subject_s_own_ids() {
    let taxonomy = TabularTaxonomy::default();
    let subject = |id: &'static [u8], thrown: bool, index| TabularSubject {
        id,
        accession: id,
        accession_version: id,
        gi: 0,
        all_ids: &[],
        length: 500,
        titles: None,
        taxonomy: &taxonomy,
        names: None,
        nucleotide: true,
        qcovs: 100,
        qcovus: -1,
        lookup: if thrown {
            SubjectLookup::MapLength(MapLengthLookup {
                full: b"Subject_1",
                gi: 0,
                accession: b"Subject_1",
                subject_id: false,
            })
        } else {
            SubjectLookup::Found
        },
        index,
    };
    let (sb, sa) = (subject(b"sb", false, 1), subject(b"sa", true, 0));
    assert_eq!(
        failed_rows(
            "qseqid sseqid sallseqid sallacc sallgi slen evalue",
            &[sb, sa, sa]
        ),
        "nq1\tsb\tsb\tsb\t0\t500\t0.0\n\
         nq1\tsa\tsb;Subject_1\tsb;Subject_1\t0;0\t0\t0.0\n\
         nq1\tsa\tsb;Subject_1;Subject_1\tsb;Subject_1;Subject_1\t0;0;0\t0\t0.0\n"
    );
    assert_eq!(
        failed_rows("std slen sstrand qcovhsp", &[sa]),
        "nq1\tsa\t0.000\t0\t0\t0\t0\t0\t0\t0\t0.0\t812\t0\tN/A\t50\n"
    );
    // Without a field of the subject block no catch runs: the row is the found one's.
    assert!(failed_rows("qseqid length", &[sa]).starts_with("nq1\t450"));
    let spec = |fields: &str| {
        blastp_spec(
            ReportFormat::Tabular,
            &FormatChoice {
                number: 6,
                spec: fields.as_bytes().to_vec(),
                delimiter: Vec::new(),
            },
        )
    };
    let SubjectLookup::MapLength(thrown) = sa.lookup else {
        unreachable!()
    };
    let first = |fields: &str| failed_lookup_stop(spec(fields).as_ref(), thrown.failure(), true);
    assert_eq!(first("std sacc"), None, "m_SubjectId is the subject's");
    assert!(first("qseqid staxid").is_some(), "an uninitialised staxid");
}

// `sstart`, `send` and `slen` of outfmt 6, 7 and 10 are their values past 2^31 (NCBI's `int`
// columns; line RG-D2 item ls widens a subject's positions and length for subjects of 2^31
// letters or more, Owner 2026-11-30 Q-LS-OUT=A): a plus and a minus HSP of 6 letters at the end
// of a subject of 2^31, 2^32 - 1, 2^32 and 2^33 + 5 letters, written as their digits.
#[test]
fn subject_columns_past_int4_are_their_values() {
    let taxonomy = TabularTaxonomy::default();
    for (format, number, delimiter) in [
        (ReportFormat::Tabular, 6, "\t"),
        (ReportFormat::TabularWithComments, 7, "\t"),
        (ReportFormat::CommaSeparatedValues, 10, ","),
    ] {
        let spec = blastp_spec(
            format,
            &FormatChoice {
                number,
                spec: b"qseqid sseqid sstart send slen".to_vec(),
                delimiter: Vec::new(),
            },
        )
        .unwrap();
        let writer = TabularWriter::new(
            &spec,
            crate::blastinput::app::Program::Blastn,
            "BLASTN 2.17.0+",
            None,
        );
        for length in [1u64 << 31, (1 << 32) - 1, 1 << 32, (1 << 33) + 5] {
            let subject = TabularSubject {
                id: b"Subject_1",
                accession: b"Subject_1",
                accession_version: b"Subject_1",
                gi: 0,
                all_ids: &[],
                length: usize::try_from(length).unwrap(),
                titles: None,
                taxonomy: &taxonomy,
                names: None,
                nucleotide: true,
                qcovs: -1,
                qcovus: -1,
                lookup: SubjectLookup::Found,
                index: 0,
            };
            let last = i64::try_from(length).unwrap();
            for (s_start, s_end, s_frame) in [(last - 5, last, 1), (last, last - 5, -1)] {
                let hsp = TabularHsp {
                    q_start: 1,
                    q_end: 6,
                    s_start,
                    s_end,
                    evalue: 1e-5,
                    bit_score: 20.0,
                    score: 10,
                    length: 6,
                    gap_opens: 0,
                    gaps: 0,
                    num_ident: 6,
                    engine_ident: 6,
                    q_frame: 1,
                    s_frame,
                    rows: None,
                    ops: &[],
                    qcovhsp: 100,
                };
                let mut out = Vec::new();
                let stop = writer.row(
                    &mut out,
                    &mut TabularRows::default(),
                    &TabularQuery::local(b"q1", 6),
                    &subject,
                    None,
                    &hsp,
                );
                assert_eq!(stop, None);
                let d = delimiter;
                assert_eq!(
                    String::from_utf8(out).unwrap(),
                    format!("q1{d}Subject_1{d}{s_start}{d}{s_end}{d}{length}\n"),
                    "outfmt {number}"
                );
            }
        }
    }
}

// PR #2079 fix round 1 stage D: `needs` reads the fields once into a set; for one field alone, a
// few field lists and the organism report it equals the groups tested one by one (its former form).
#[test]
fn needs_is_the_groups_of_the_fields() {
    fn oracle(spec: &TabularSpec) -> TabularNeeds {
        if spec.kind == TabularKind::TaxReport {
            return TabularNeeds {
                taxonomy: true,
                taxonomy_names: true,
                ..TabularNeeds::default()
            };
        }
        let names = [
            SubjectSciName,
            SubjectCommonName,
            SubjectBlastName,
            SubjectSuperKingdom,
            SubjectSciNames,
            SubjectCommonNames,
            SubjectBlastNames,
            SubjectSuperKingdoms,
        ];
        TabularNeeds {
            rows: spec.has_any(&[QuerySeq, SubjectSeq, Btop, Positives, PercentPositives]),
            qcovs: spec.has(QueryCovSubject),
            qcovus: spec.has(QueryCovUniqSubject),
            taxonomy: spec.has_any(&names) || spec.has_any(&[SubjectTaxId, SubjectTaxIds]),
            taxonomy_names: spec.has_any(&names),
            all_deflines: spec.has_any(&[
                SubjectAllSeqIds,
                SubjectAllGis,
                SubjectAllAccessions,
                SubjectAllTitles,
            ]),
        }
    }
    let spec = |kind: TabularKind, fields: Vec<TabularField>| TabularSpec {
        kind,
        fields,
        delimiter: "\t".into(),
        scores: Default::default(),
    };
    let mut specs: Vec<TabularSpec> = FIELDS
        .iter()
        .map(|&(_, field, _)| spec(TabularKind::Tabular, vec![field]))
        .collect();
    for fields in [
        "",
        "std",
        "qseqid stitle pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen sseq",
        "qseqid sseqid staxids ssciname sscinames sskingdoms stitle evalue",
        "qseqid staxid qcovs qcovus sallseqid",
        "qseqid sallgi salltitles btop",
        "qseqid scomname sblastnames positive ppos",
    ] {
        specs.push(spec(TabularKind::Tabular, parse_fields(fields)));
    }
    specs.push(spec(
        TabularKind::Commented,
        parse_fields("qseqid sseqid qcovs"),
    ));
    specs.push(spec(TabularKind::TaxReport, parse_fields("qseqid evalue")));
    let mut every = TabularNeeds::default();
    for spec in &specs {
        let needs = spec.needs();
        assert_eq!(needs, oracle(spec), "{:?} {:?}", spec.kind, spec.fields);
        every = TabularNeeds {
            rows: every.rows || needs.rows,
            qcovs: every.qcovs || needs.qcovs,
            qcovus: every.qcovus || needs.qcovus,
            taxonomy: every.taxonomy || needs.taxonomy,
            taxonomy_names: every.taxonomy_names || needs.taxonomy_names,
            all_deflines: every.all_deflines || needs.all_deflines,
        };
    }
    // Premise: each group is met by some spec.
    assert_eq!(
        every,
        TabularNeeds {
            rows: true,
            qcovs: true,
            qcovus: true,
            taxonomy: true,
            taxonomy_names: true,
            all_deflines: true,
        }
    );
}

// NCBI computes `qcovs` for every program and `qcovus` for BLASTN alone (blast_format.cpp:812-824):
// the other programs' tables show `N/A` for `qcovus` and join no following subjects for it.
#[test]
fn qcovus_joins_following_subjects_for_blastn_alone() {
    use crate::blastinput::app::Program;
    let joins = |fields: &str, program| {
        TabularSpec {
            kind: TabularKind::Tabular,
            fields: parse_fields(fields),
            scores: InsertedScores::of_text(fields.as_bytes()),
            delimiter: "\t".into(),
        }
        .needs()
        .joins_subjects(program)
    };
    for program in [
        Program::Blastn,
        Program::Blastp,
        Program::Blastx,
        Program::Tblastn,
        Program::Tblastx,
    ] {
        assert!(joins("sseqid qcovs", program), "{program:?}");
        assert!(joins("sseqid qcovs qcovus", program), "{program:?}");
        assert!(!joins("sseqid qcovhsp", program), "{program:?}");
        assert_eq!(
            joins("sseqid qcovus", program),
            program == Program::Blastn,
            "{program:?}"
        );
    }
}

// Line PAUD SIS-2: the count of the rows without end gaps is a function of its own; it equals the
// loop it replaced (a straight copy here), with and without a matrix, for equal and unequal letters
// and rows of unequal length (the zip stops at the shorter).
#[test]
fn row_counts_equal_the_loop_they_replaced() {
    fn old_loop(qrow: &[u8], srow: &[u8], matrix: Option<ScoringMatrix>) -> (usize, usize) {
        let (mut ident, mut positive) = (0usize, 0usize);
        for (&q, &s) in qrow.iter().zip(srow) {
            if q == s {
                ident += 1;
                positive += 1;
            } else if matrix
                .is_some_and(|matrix| crate::utils::matrix::protein_display_score(matrix, q, s) > 0)
            {
                positive += 1;
            }
        }
        (ident, positive)
    }
    let letters = b"ACDEFGHIKLMNPQRSTVWYXBZUO*-acgtn";
    let mut state = 0x2545_f491_4f6c_dd1du64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    for len in 0..300usize {
        // A subject row of mostly equal letters (a hit), one of random letters, one shorter.
        let qrow: Vec<u8> = (0..len)
            .map(|_| letters[(next() % letters.len() as u64) as usize])
            .collect();
        let near: Vec<u8> = qrow
            .iter()
            .map(|&q| {
                if next() % 4 == 0 {
                    letters[(next() % letters.len() as u64) as usize]
                } else {
                    q
                }
            })
            .collect();
        let random: Vec<u8> = (0..len)
            .map(|_| letters[(next() % letters.len() as u64) as usize])
            .collect();
        let shorter = &near[..len / 2];
        for srow in [&near[..], &random[..], shorter] {
            for matrix in [None, Some(ScoringMatrix::Blosum62)] {
                assert_eq!(
                    count_row_ident_and_positives(&qrow, srow, matrix),
                    old_loop(&qrow, srow, matrix),
                    "len {len}, matrix {matrix:?}"
                );
                assert_eq!(
                    count_row_ident_and_positives(srow, &qrow, matrix),
                    old_loop(srow, &qrow, matrix),
                    "len {len}, matrix {matrix:?}, swapped"
                );
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:815-825
// The scores follow the field list's text, not its fields: a token that names no field or takes
// one away computes the score that no row shows, and such a list is not blastn's default report.
// In the other programs no score throws, and the `std` fields stay the default report.
#[test]
fn the_inserted_scores_follow_the_text_of_the_field_list() {
    use crate::report::archive::options::RequestKind;
    let of_app = |text: &str, app: RequestKind| {
        let choice = FormatChoice {
            number: 6,
            spec: text.as_bytes().to_vec(),
            delimiter: Vec::new(),
        };
        TabularSpec::of_app(ReportFormat::Tabular, &choice, app)
    };
    let of = |text: &str| of_app(text, RequestKind::Blastn);
    for (text, qcovs, qcovus, joins) in [
        ("qseqid qcovs", true, false, true),
        ("qseqid qcovus", false, true, true),
        ("qseqid qcovus -qcovs", true, true, true),
        ("qseqid -qcovs", true, false, false),
        ("qseqid xqcovs", true, false, false),
        ("std -qcovus", false, true, false),
        ("qseqid qcovhsp", false, false, false),
    ] {
        let spec = of(text).expect("a spec of its own");
        assert_eq!(spec.scores, InsertedScores { qcovs, qcovus }, "{text}");
        assert_eq!(
            spec.needs()
                .joins_subjects(crate::blastinput::app::Program::Blastn),
            joins,
            "{text}"
        );
    }
    assert_eq!(of("std"), None);
    assert_eq!(of(""), None);
    for app in [
        RequestKind::Blastp,
        RequestKind::Blastx,
        RequestKind::Tblastn,
        RequestKind::Tblastx,
        RequestKind::Psiblast,
    ] {
        assert_eq!(of_app("std -qcovs", app), None);
    }
}
