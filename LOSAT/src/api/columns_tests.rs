use super::*;
use crate::api::{read_fasta, run_batches, run_collect, validate, HspRecord, Role};

const PROTEIN: &[u8] = b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ";

/// The report of the columns `names` in a search of the record `query` by `program` against the
/// record `subject` or, without one, a database.
fn report_of(
    names: &[&str],
    program: Program,
    query: &FastaRecord,
    subject: Option<&FastaRecord>,
) -> ColumnReport {
    let query = std::slice::from_ref(query);
    let inputs = match subject {
        Some(subject) => Inputs::new(query, std::slice::from_ref(subject)),
        None => Inputs::database(query, "db"),
    };
    let columns = Columns::parse(names).unwrap();
    ColumnReport::of(&columns.cut, program, &inputs)
}

/// The `-outfmt` values of `report`.
fn outfmts(report: &ColumnReport) -> Vec<String> {
    let text = |outfmt: &Vec<u8>| String::from_utf8(outfmt.clone()).unwrap();
    report.outfmts.iter().map(text).collect()
}

fn text(column: &str, values: &ColumnValues) -> Vec<Vec<u8>> {
    match values.get(Column::from_name(column).unwrap()) {
        Some(ColumnData::Text(text)) => text.iter().map(<[u8]>::to_vec).collect(),
        other => panic!("{column}: {other:?}"),
    }
}

#[test]
fn names_are_read_once_each_and_unknown_ones_are_refused() {
    let columns = Columns::parse(["stitle", "std", "evalue", "stitle", "ppos"]).unwrap();
    let names: Vec<&str> = columns.iter().map(Column::name).collect();
    assert_eq!(names[0], "stitle");
    assert_eq!(names[1], "qaccver");
    assert_eq!(names.len(), 14);
    assert_eq!(names[13], "ppos");
    for wrong in ["title", "-stitle", "", "stitle staxid"] {
        let error = Columns::parse(["evalue", wrong]).unwrap_err();
        assert!(matches!(error, Error::Argv(_)), "{wrong}");
        assert!(error.to_string().contains(wrong), "{wrong}: {error}");
    }
}

/// Of the 50 fields, 24 are values of the records; the report holds the others, each once.
#[test]
fn every_field_is_in_the_record_or_in_the_report() {
    let all: Vec<&str> = crate::report::tabular::field_names()
        .map(|(name, _)| name)
        .collect();
    assert_eq!(all.len(), 50);
    let columns = Columns::parse(&all).unwrap();
    assert_eq!(columns.asked.len(), 50);
    assert_eq!(columns.cut.len(), 26);
    let record = FastaRecord::new("Query_1", b"q", PROTEIN);
    let report = report_of(&all, Program::Blastp, &record, None);
    let mut held: Vec<usize> = report.fields.iter().flatten().copied().collect();
    held.sort_unstable();
    assert_eq!(held, (0..26).collect::<Vec<usize>>());
    assert_eq!(report.fields.len(), 26 + STD_FIELDS.len());
}

/// The report is `6 std` and the columns asked for. It is written with commas too only where the
/// caller's records hold a tab that two or more of its fields may show.
#[test]
fn the_comma_report_is_there_for_tabs_of_the_callers_records() {
    use Program::{Blastn, Blastp, Tblastx};
    let numbers = "pident length mismatch gapopen qstart qend sstart send evalue bitscore";
    let std = format!("6 qaccver saccver {numbers}");
    let plain = FastaRecord::new("Query_1", b"q a title", b"ACGT");
    let in_id = FastaRecord::new("Query_1", b" q\tr a title", b"ACGT");
    let in_title = FastaRecord::new("Query_1", b"q a\ttitle", b"ACGT");
    let in_local_id = FastaRecord::new("a\tb", b"", b"ACGT");
    let in_letters = FastaRecord::new("Query_1", b"q", b"AC\tGT");
    let of = |names: &[&str], program, query, subject| -> Vec<String> {
        outfmts(&report_of(names, program, query, subject))
    };
    let none: [String; 0] = [];
    assert_eq!(of(&["std", "ppos", "qseq"], Blastp, &in_id, None), none);
    // No column that may hold a tab: the ids of `std` stand last and are not cut.
    let last = format!("6 {numbers} staxids scomnames frames qaccver saccver");
    for query in [&plain, &in_id] {
        let names = ["scomnames", "frames"];
        assert_eq!(of(&names, Tblastx, query, Some(&in_id)), [&*last]);
    }
    // Records without a tab, and a database's ids and titles.
    let names = ["stitle", "btop", "sskingdom", "sseqid"];
    let one = format!("{std} stitle btop sskingdom sseqid");
    assert_eq!(of(&names, Blastn, &plain, Some(&plain)), [&*one]);
    let one = format!("{std} stitle btop sseqid sskingdom");
    for query in [&plain, &in_title] {
        assert_eq!(of(&names, Blastn, query, None), [&*one]);
    }
    // One field alone may hold the tab.
    let one = format!("{std} qcovs btop");
    let report = report_of(&["btop", "qcovs"], Blastn, &in_letters, None);
    assert_eq!(outfmts(&report), [&*one]);
    assert!(report.one_reading);
    let one = format!("6 saccver {numbers} sseqid qaccver");
    assert_eq!(of(&["sseqid"], Blastp, &in_id, None), [&*one]);
    // A title that is written has no tab.
    let one = format!("6 {numbers} stitle qaccver saccver");
    assert_eq!(of(&["stitle"], Blastp, &plain, Some(&in_title)), [&*one]);
    // The letters: BLASTN alone writes them as they are.
    let one = format!("{std} staxid btop");
    assert_eq!(of(&["btop", "staxid"], Blastn, &in_letters, None), [&*one]);
    let one = format!("{std} btop staxid");
    assert_eq!(of(&["btop", "staxid"], Tblastx, &in_letters, None), [&*one]);
    // Two fields.
    let both = |safe: &str, last: &str| {
        [
            format!("6 {safe} {last}"),
            format!("10 {} length {last}", safe.split(' ').next().unwrap()),
        ]
    };
    for query in [&in_id, &in_local_id] {
        let names = ["qseqid", "stitle"];
        let safe = format!("saccver {numbers} stitle");
        assert_eq!(
            of(&names, Blastp, query, None),
            both(&safe, "qaccver qseqid")
        );
    }
    let safe = format!("qaccver {numbers}");
    let two = both(&safe, "saccver sseqid");
    assert_eq!(of(&["sseqid"], Blastp, &plain, Some(&in_id)), two);
    // Every id of a database sequence, which can be the query's.
    let safe = format!("saccver {numbers}");
    let two = both(&safe, "qaccver sallseqid");
    assert_eq!(of(&["sallseqid"], Blastp, &in_id, None), two);
}

/// The reports of one search give the same answer for a subject whose load throws
/// (`FormatThrow::of_outfmt`), so psiblast's rounds write them side by side.
#[test]
fn psiblasts_reports_have_one_answer_for_a_failed_load() {
    use crate::blastinput::app::Program as App;
    use crate::report::archive::options::RequestKind;
    use crate::report::db_subject::FormatThrow;
    let all: Vec<&str> = crate::report::tabular::field_names()
        .map(|(name, _)| name)
        .collect();
    let of = |outfmt: &str| {
        let kind = RequestKind::Psiblast;
        let throw = FormatThrow::of_outfmt(outfmt.as_bytes(), App::Blastp, kind, false);
        format!("{throw:?}")
    };
    let query = FastaRecord::new("Query_1", b"q\tr", PROTEIN);
    for names in [&all[..], &["qacc"], &["qcovs"]] {
        let report = report_of(names, Program::Psiblast, &query, None);
        let reports = if names == ["qcovs"] { 1 } else { 2 };
        assert_eq!(report.outfmts.len(), reports);
        for outfmt in outfmts(&report) {
            assert_eq!(of(&outfmt), of("6"), "{outfmt}");
        }
    }
}

/// A row with more tabs than its fields leave: the one field that may hold them has them; where
/// two may and no row with commas tells them apart, there is an error, not a guess.
#[test]
fn a_row_with_a_tab_from_elsewhere_is_no_guess() {
    let record = FastaRecord::new("Query_1", b"q", PROTEIN);
    let split = |names: &[&str], end: &[u8]| -> Result<Vec<Vec<u8>>, Error> {
        let report = report_of(names, Program::Blastp, &record, None);
        assert_eq!(report.outfmts.len(), 1);
        let row = [&b"q\ts\t1\t2\t3\t4\t5\t6\t7\t8\t9\t10\t"[..], end].concat();
        let mut values = Vec::new();
        report.split(&row, || None, &mut values)?;
        Ok(values[12..].iter().map(|value| value.to_vec()).collect())
    };
    let values = |values: &[&[u8]]| {
        values
            .iter()
            .map(|value| value.to_vec())
            .collect::<Vec<_>>()
    };
    let one = split(&["sskingdom", "staxid"], b"9606\tA\tB").unwrap();
    assert_eq!(one, values(&[b"9606", b"A\tB"]));
    let two = split(&["sskingdom", "sskingdoms"], b"A\tB").unwrap();
    assert_eq!(two, values(&[b"A", b"B"]));
    for (names, end) in [
        (&["sskingdom", "sskingdoms"][..], &b"A\tB\tA"[..]),
        (&["stitle", "sseqid"], b"a\ttitle\tid"),
    ] {
        let error = split(names, end).unwrap_err().to_string();
        assert!(error.contains("without one reading"), "{error}");
        assert!(
            error.ends_with(std::str::from_utf8(end).unwrap()),
            "{error}"
        );
    }
    assert!(split(&["stitle", "sseqid"], b"title").is_err());
}

/// The delimiters are the bytes that differ, whatever tabs and commas the values hold; rows that
/// differ otherwise are not one row.
#[test]
fn the_two_rows_of_an_hsp_split_each_other() {
    for values in [
        &[&b"a"[..], b"b"][..],
        &[b"", b""],
        &[b"\t", b","],
        &[b",\t,", b"\t\t", b",,", b""],
        &[b"\xff\t", b"", b"\t\xff,"],
    ] {
        let tabs = values.join(&b'\t');
        let commas = values.join(&b',');
        let commas = [b"17,\"x\"\"y\",", &commas[..]].concat();
        let mut found = Vec::new();
        split_as(&tabs, &commas, &mut found).unwrap();
        assert_eq!(found, values);
        let shorter = &commas[..commas.len() - 1];
        assert!(split_as(&tabs, shorter, &mut Vec::new()).is_none());
    }
    assert!(split_as(b"a\tb", b"1,a;b", &mut Vec::new()).is_none());
    assert!(split_as(b"a\tb", b"a,b", &mut Vec::new()).is_none());
}

/// Of the report with commas, only the rows that hold a tab are kept.
#[test]
fn the_comma_rows_without_a_tab_are_not_kept() {
    let record = FastaRecord::new("Query_1", b"q\tr", PROTEIN);
    let mut writers = report_of(&["qacc"], Program::Blastp, &record, None).writers();
    assert_eq!(writers.len(), 2);
    for writer in &mut writers {
        writer.write_all(b"1,a,b\n").unwrap();
        writer.write_all(b"1,a\t,b\n").unwrap();
    }
    assert_eq!(writers[0].kept.bytes, b"1,a,b\n1,a\t,b\n");
    assert_eq!(writers[1].kept.bytes, b"1,a\t,b\n");
}

/// An id is the title's text before its first space, so it may hold a tab, as a title may; an
/// empty title has none, and bytes that are not UTF-8 stay.
#[test]
fn a_tab_in_an_id_or_a_title_moves_no_value() {
    let query = [
        FastaRecord::new("Query_1", b"q\tone two\tthree", PROTEIN),
        FastaRecord::new("Query_2", b"q2,", PROTEIN),
    ];
    let subject = [
        FastaRecord::new("Subject_1", b"s\t57\t1 a\ttitle \xe9", PROTEIN),
        FastaRecord::new("Subject_2", b"", PROTEIN),
        FastaRecord::new("Subject_3", b"s;3 last", PROTEIN),
        FastaRecord::new("Subject_4", b",\t,\t a,\t\t,b", PROTEIN),
        FastaRecord::new("Subject_5", b"\t", PROTEIN),
    ];
    let names = [
        "qseqid",
        "sseqid",
        "sallseqid",
        "sacc",
        "stitle",
        "salltitles",
        "btop",
        "staxid",
        "sgi",
        "qcovs",
        "frames",
    ];
    for program in [Program::Blastp, Program::Psiblast] {
        let search = validate(program, &[]).unwrap();
        let inputs = Inputs::new(&query, &subject);
        let plain: Vec<_> = run_batches(&search, inputs)
            .unwrap()
            .map(Result::unwrap)
            .collect();
        let mut batches = run_batches(&search, inputs)
            .unwrap()
            .with_columns(Columns::parse(names).unwrap());
        assert!(batches.take_columns().is_none());
        for batch in &plain {
            assert_eq!(&batches.next().unwrap().unwrap(), batch, "{program}");
            let values = batches.take_columns().unwrap();
            assert!(batches.take_columns().is_none());
            assert_eq!(values.len(), batch.hsps.len());
            assert!(!values.is_empty());
            let ids = |id: fn(&HspRecord) -> &[u8]| -> Vec<Vec<u8>> {
                batch.hsps.iter().map(|hsp| id(hsp).to_vec()).collect()
            };
            assert_eq!(text("qseqid", &values), ids(|hsp| hsp.query_id.as_bytes()));
            for column in ["sseqid", "sacc"] {
                let own = ids(|hsp| hsp.subject_id.as_bytes());
                assert_eq!(text(column, &values), own, "{program} {column}");
            }
            assert_eq!(
                values.get(Column::from_name("staxid").unwrap()),
                Some(&ColumnData::Int(vec![None; batch.hsps.len()]))
            );
            assert_eq!(
                values.get(Column::from_name("qcovs").unwrap()),
                Some(&ColumnData::Int(vec![Some(100); batch.hsps.len()]))
            );
            assert!(text("btop", &values).iter().all(|btop| btop == b"66"));
            assert!(text("frames", &values)
                .iter()
                .all(|frames| frames != b"0/0"));
            assert!(values.get(Column::from_name("evalue").unwrap()).is_none());
            assert!(values.get(Column::from_name("qcovhsp").unwrap()).is_none());
        }
        assert!(batches.next().is_none());
        assert!(batches.take_columns().is_none());
        assert!(plain[0].hsps.iter().any(|hsp| hsp.query_id == "q\tone"));
        // Each column of the batches is the report of that column alone.
        let mut batches = run_batches(&search, inputs)
            .unwrap()
            .with_columns(Columns::parse(names).unwrap());
        let mut reports = vec![Vec::new(); names.len()];
        while let Some(batch) = batches.next() {
            batch.unwrap();
            let values = batches.take_columns().unwrap();
            for (name, report) in names.iter().zip(&mut reports) {
                match values.get(Column::from_name(name).unwrap()).unwrap() {
                    ColumnData::Int(numbers) => {
                        for number in numbers {
                            let text = number.map_or("N/A".to_string(), |n| n.to_string());
                            report.extend_from_slice(text.as_bytes());
                            report.push(b'\n');
                        }
                    }
                    ColumnData::Text(text) => {
                        for value in text.iter() {
                            report.extend_from_slice(value);
                            report.push(b'\n');
                        }
                    }
                }
            }
        }
        for (name, report) in names.iter().zip(&reports) {
            // Alone, `frames` is `0/0`: no field of the counts is there.
            let outfmt = match *name {
                "frames" => "6 length frames".to_string(),
                _ => format!("6 {name}"),
            };
            let whole = run_collect(&search, inputs, &[&outfmt]).unwrap();
            let mut whole = whole.reports[0].bytes.clone();
            if *name == "frames" {
                whole = String::from_utf8(whole).unwrap().replace("66\t", "").into();
            }
            assert!(!whole.is_empty());
            assert_eq!(report, &whole, "{program} {name}");
        }
    }
}

/// In PSI-BLAST, a database sequence that has the generated id of the query is shown as the query:
/// every id of it is then the first word of the query's title, which may hold a tab. BLASTP shows
/// it as itself (PD-LOSAT-NCBI-DEFECTS #2709), as NCBI BLAST+ 2.17.0 does where the sequence has
/// another id (`lcl|Zuery_1` in a copy of the database, 2027-01-02: that id in both fields).
#[test]
fn a_tab_of_a_query_shown_as_the_subject_moves_no_value() {
    let bytes = std::fs::read("tests/db_search/of1/qid_q1.fa").unwrap();
    let read = read_fasta(Program::Blastp, Role::Query, &bytes).unwrap();
    let query = [FastaRecord::new("Query_1", b"q\tr one", read[0].seq())];
    let inputs = Inputs::database(&query, "tests/db_search/of1/qid");
    for (program, shown) in [
        (Program::Psiblast, &b"q\tr"[..]),
        (Program::Blastp, &b"Query_1"[..]),
    ] {
        let search = validate(program, &[]).unwrap();
        let whole = run_collect(&search, inputs, &["6 sallseqid"]).unwrap();
        let first = whole.reports[0].bytes.split(|&byte| byte == b'\n').next();
        assert_eq!(first, Some(shown), "{program}");
        for names in [
            &["sallseqid"][..],
            &["sallacc"],
            &["sallseqid", "staxid", "qcovs"],
            &["sallseqid", "qseqid", "sallacc"],
        ] {
            let mut batches = run_batches(&search, inputs)
                .unwrap()
                .with_columns(Columns::parse(names).unwrap());
            assert!(!batches.next().unwrap().unwrap().hsps.is_empty());
            let values = batches.take_columns().unwrap();
            for name in names.iter().filter(|name| name.starts_with("sall")) {
                assert_eq!(text(name, &values)[0], shown, "{program} {names:?} {name}");
            }
        }
    }
}

/// BLASTN writes the letters of a caller's record as they are, a tab too, in `btop`; the batch is
/// that of a search without columns, and the columns beside `btop` keep their values. (Megablast's
/// alignment ends at the tab.)
#[test]
fn a_tab_among_the_letters_moves_no_value() {
    let mut state = 1u32;
    let letters: Vec<u8> = (0..300)
        .map(|_| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            b"ACGT"[(state >> 24) as usize % 4]
        })
        .collect();
    let mut tabbed = letters.clone();
    tabbed[150] = b'\t';
    let query = [FastaRecord::new("Query_1", b"q", &tabbed)];
    let subject = [FastaRecord::new("Subject_1", b"s\t1 title", &letters)];
    let search = validate(Program::Blastn, &["-task", "blastn"]).unwrap();
    let inputs = Inputs::new(&query, &subject);
    let plain: Vec<_> = run_batches(&search, inputs)
        .unwrap()
        .map(Result::unwrap)
        .collect();
    assert_eq!((plain.len(), plain[0].hsps.len()), (1, 1));
    let whole = run_collect(&search, inputs, &["6 std btop"]).unwrap();
    let row = whole.reports[0].bytes.strip_suffix(b"\n").unwrap();
    // `std` holds the subject's id, with a tab.
    let btop = row.splitn(14, |&byte| byte == b'\t').last().unwrap();
    assert!(btop.contains(&b'\t'), "{}", String::from_utf8_lossy(btop));
    for names in [
        &["btop"][..],
        &["btop", "staxid"],
        &["btop", "stitle", "sacc", "qacc", "qcovs"],
    ] {
        let mut batches = run_batches(&search, inputs)
            .unwrap()
            .with_columns(Columns::parse(names).unwrap());
        assert_eq!(batches.next().unwrap().unwrap(), plain[0], "{names:?}");
        let values = batches.take_columns().unwrap();
        for &name in names {
            let own = match name {
                "btop" => btop,
                // A `-subject` record's title is not written.
                "stitle" => b"N/A",
                "sacc" => b"s\t1",
                "qacc" => b"q",
                _ => {
                    let column = values.get(Column::from_name(name).unwrap()).unwrap();
                    assert!(matches!(column, ColumnData::Int(numbers) if numbers.len() == 1));
                    continue;
                }
            };
            assert_eq!(text(name, &values), [own], "{names:?} {name}");
        }
    }
}

#[test]
fn columns_of_the_records_alone_make_no_report() {
    let record = [FastaRecord::new("Query_1", b"q", PROTEIN)];
    let search = validate(Program::Blastp, &[]).unwrap();
    let mut batches = run_batches(&search, Inputs::new(&record, &record))
        .unwrap()
        .with_columns(Columns::parse(["evalue", "ppos"]).unwrap());
    let batch = batches.next().unwrap().unwrap();
    assert_eq!(batch.hsps[0].percent_positives(), 100.0);
    let values = batches.take_columns().unwrap();
    assert_eq!(values.len(), 1);
    assert!(values.columns.is_empty());
}

/// A dry run's one batch has the columns without values, as it has no records.
#[test]
fn a_dry_run_has_columns_without_values() {
    let record = [FastaRecord::new("Query_1", b"q", PROTEIN)];
    let search = validate(Program::Blastp, &["-dryrun"]).unwrap();
    assert!(search.dry_run());
    let inputs = Inputs::new(&record, &record);
    let plain: Vec<_> = run_batches(&search, inputs).unwrap().collect();
    let columns = Columns::parse(["stitle", "qcovs"]).unwrap();
    let mut batches = run_batches(&search, inputs).unwrap().with_columns(columns);
    assert_eq!(plain.len(), 1);
    assert_eq!(batches.next().as_ref(), Some(&plain[0]));
    let values = batches.take_columns().unwrap();
    assert!(values.is_empty());
    assert!(text("stitle", &values).is_empty());
    assert_eq!(
        values.get(Column::from_name("qcovs").unwrap()),
        Some(&ColumnData::Int(Vec::new()))
    );
    assert!(batches.next().is_none());
    assert!(batches.take_columns().is_none());
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-378
/// deltablast's round 1 begins every result of a query batch before the rows of the first
/// (`FormatObserver::round_result`): each value stands at the record of its own row, in the order
/// of the records.
#[test]
fn the_rows_of_results_that_began_before_go_to_their_own_records() {
    struct Results(crate::api::parts::Parts);
    impl FormatObserver for Results {
        fn hsp_begin(&mut self, _format: usize, _hsp: HspIndex) {}
        fn hsp_end(&mut self, _format: usize, _hsp: HspIndex) {}
        fn round_begin(&mut self, query: usize, round: u32, subject: usize) {
            self.0.round_begin(query, round, subject);
        }
        fn round_result(&mut self, query: usize, round: u32, subject: usize) {
            self.0.round_result(query, round, subject);
        }
    }
    let record = FastaRecord::new("Query_1", b"q", PROTEIN);
    let report = report_of(&["sskingdom"], Program::Blastp, &record, None);
    let columns = Columns::parse(["sskingdom"]).unwrap();
    let cut = |lengths: &[(usize, usize)]| {
        let mut writers = report.writers();
        let mut rows = RowRanges::new(&writers);
        let mut results = Results(crate::api::parts::Parts::new(false));
        let mut observer = ColumnObserver {
            batch: &mut results,
            part: |results| results.0.current(),
            rows: &mut rows,
        };
        let mut write = |observer: &mut ColumnObserver<'_, Results>, values: &[&str]| {
            for (hsp, value) in values.iter().enumerate() {
                observer.hsp_begin(0, hsp);
                let row = format!("q\ts\t1\t2\t3\t4\t5\t6\t7\t8\t9\t10\t{value}\n");
                writers[0].write_all(row.as_bytes()).unwrap();
                observer.hsp_end(0, hsp);
            }
        };
        observer.round_begin(0, 1, 0);
        observer.round_begin(1, 1, 0);
        observer.round_result(0, 1, 0);
        write(&mut observer, &["q0 r1"]);
        observer.round_result(1, 1, 0);
        write(&mut observer, &["q1 r1", "q1 r1, its second"]);
        observer.round_begin(0, 2, 0);
        write(&mut observer, &["q0 r2"]);
        let hsps = lengths.iter().map(|&(_, length)| length).sum();
        report.cut(&columns, writers, rows, hsps, lengths)
    };
    let values = cut(&[(0, 1), (2, 1), (1, 2)]).unwrap();
    let wanted = ["q0 r1", "q0 r2", "q1 r1", "q1 r1, its second"];
    assert_eq!(text("sskingdom", &values), wanted.map(str::as_bytes));
    // A part with rows and no records.
    let error = cut(&[(0, 1), (2, 1)]).unwrap_err().to_string();
    assert!(error.contains("not a row for each HSP"), "{error}");
}
