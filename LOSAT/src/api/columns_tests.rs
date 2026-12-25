use super::*;
use crate::api::{run_batches, run_collect, validate, FastaRecord, Inputs, Program};

const PROTEIN: &[u8] = b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ";

fn outfmts(names: &[&str]) -> Vec<String> {
    Columns::parse(names)
        .unwrap()
        .formats
        .into_iter()
        .map(|format| String::from_utf8(format.outfmt).unwrap())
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

/// Of the 50 fields, 24 are values of the records; the reports hold the others, each in one.
#[test]
fn every_field_is_in_the_record_or_in_one_report() {
    let all: Vec<&str> = crate::report::tabular::field_names()
        .map(|(name, _)| name)
        .collect();
    assert_eq!(all.len(), 50);
    let columns = Columns::parse(&all).unwrap();
    assert_eq!(columns.asked.len(), 50);
    assert_eq!(columns.cut.len(), 26);
    let mut held: Vec<usize> = columns
        .formats
        .iter()
        .flat_map(|format| format.fields.iter().flatten().copied())
        .collect();
    held.sort_unstable();
    assert_eq!(held, (0..26).collect::<Vec<usize>>());
}

#[test]
fn a_report_has_one_column_that_may_hold_a_tab_as_its_last() {
    assert!(outfmts(&["std", "ppos", "qseq"]).is_empty());
    assert_eq!(outfmts(&["frames"]), ["6 std frames"]);
    assert_eq!(
        outfmts(&["stitle", "btop", "sscinames", "salltitles"]),
        ["6 std btop sscinames staxids stitle", "6 std salltitles"]
    );
    // The first report has the plural names, whose warning is the run's.
    assert_eq!(
        outfmts(&["stitle", "sskingdom", "qcovs", "sskingdoms", "qseqid"]),
        [
            "6 std qcovs sskingdoms",
            "6 std sskingdom",
            "6 std stitle",
            "6 std qseqid"
        ]
    );
    assert_eq!(
        outfmts(&["staxids", "scomnames"]),
        ["6 std staxids scomnames"]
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
            FormatThrow::of_outfmt(outfmt, App::Psiblast, RequestKind::Psiblast, false)
        )
    };
    let std = of(b"6");
    for format in &all.formats {
        let shown = String::from_utf8_lossy(&format.outfmt);
        assert_eq!(of(&format.outfmt), std, "{shown}");
    }
}

/// An id is the title's text before its first space, so it may hold a tab, as a title may; an
/// empty title has none, and bytes that are not UTF-8 stay.
#[test]
fn a_tab_in_an_id_or_a_title_moves_no_value() {
    let query = [
        FastaRecord::new("Query_1", b"q\tone two\tthree", PROTEIN),
        FastaRecord::new("Query_2", b"q2", PROTEIN),
    ];
    let subject = [
        FastaRecord::new("Subject_1", b"s\t57\t1 a\ttitle \xe9", PROTEIN),
        FastaRecord::new("Subject_2", b"", PROTEIN),
        FastaRecord::new("Subject_3", b"s;3 last", PROTEIN),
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
            for column in ["sseqid", "sallseqid", "sacc"] {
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
        // `-subject` records' titles: the report of the title alone.
        let whole = run_collect(&search, inputs, &["6 stitle"]).unwrap();
        let mut batches = run_batches(&search, inputs)
            .unwrap()
            .with_columns(Columns::parse(["stitle"]).unwrap());
        let mut titles = Vec::new();
        while let Some(batch) = batches.next() {
            batch.unwrap();
            for title in text("stitle", &batches.take_columns().unwrap()) {
                titles.extend_from_slice(&title);
                titles.push(b'\n');
            }
        }
        assert_eq!(titles, whole.reports[0].bytes, "{program}");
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
