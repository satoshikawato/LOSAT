use super::*;
use crate::api::{run_batches, run_collect, validate, FastaRecord, Inputs, Program};

const PROTEIN: &[u8] = b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ";

fn outfmts(names: &[&str]) -> Vec<String> {
    Columns::parse(names)
        .unwrap()
        .outfmts
        .into_iter()
        .map(|outfmt| String::from_utf8(outfmt).unwrap())
        .collect()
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
    let mut held: Vec<usize> = columns.fields.iter().flatten().copied().collect();
    held.sort_unstable();
    assert_eq!(held, (0..26).collect::<Vec<usize>>());
}

#[test]
fn the_fields_that_may_hold_a_tab_stand_last() {
    assert!(outfmts(&["std", "ppos", "qseq"]).is_empty());
    assert_eq!(outfmts(&["frames"]), ["6 length frames saccver"]);
    assert_eq!(
        outfmts(&["stitle", "btop", "sscinames", "sskingdom"]),
        [
            "6 length staxids btop sscinames saccver stitle sskingdom",
            "10 length staxids btop sscinames saccver stitle sskingdom"
        ]
    );
    assert_eq!(
        outfmts(&["staxids", "scomnames"]),
        ["6 length staxids scomnames saccver"]
    );
}

/// The reports of one search give the same answer for a subject whose load throws
/// (`FormatThrow::of_outfmt`), so psiblast's rounds write them side by side.
#[test]
fn psiblasts_reports_have_one_answer_for_a_failed_load() {
    use crate::blastinput::app::Program as App;
    use crate::report::archive::options::RequestKind;
    use crate::report::db_subject::FormatThrow;
    let all = Columns::parse(crate::report::tabular::field_names().map(|(name, _)| name)).unwrap();
    let of = |outfmt: &[u8]| {
        format!(
            "{:?}",
            FormatThrow::of_outfmt(outfmt, App::Blastp, RequestKind::Psiblast, false)
        )
    };
    let std = of(b"6");
    assert_eq!(all.outfmts.len(), 2);
    for outfmt in &all.outfmts {
        let shown = String::from_utf8_lossy(outfmt);
        assert_eq!(of(outfmt), std, "{shown}");
    }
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
    let mut writers = Columns::parse(["stitle"]).unwrap().writers();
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
