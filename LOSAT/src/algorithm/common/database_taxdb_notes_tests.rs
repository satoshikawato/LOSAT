use super::*;

fn lines(printer: &mut TaxdbPrinter<'_>, taxid: i32) -> String {
    let mut sink = Vec::new();
    printer.at_hit(taxid, &mut sink).unwrap();
    String::from_utf8(sink).unwrap()
}

/// NCBI writes the texts of opening that a `Hit`'s lookup made at the first `Hit` with a taxid
/// (a negative one too: the volume's lookup of a load asks for positive taxids only, the `Hit`
/// for every taxid that is not 0), and none after it; the loads' texts are the prefetch's or the
/// reads' (`read_reported_taxonomy`).
#[test]
fn the_texts_of_opening_come_at_the_first_hit_that_asks() {
    let notes = TaxdbNotes {
        program: Some("blastp".to_string()),
        open: vec!["Error: open".to_string()],
    };
    let mut printer = notes.printer();
    // a subject without a taxid writes nothing and does not open the database
    assert_eq!(lines(&mut printer, 0), "");
    assert_eq!(lines(&mut printer, -7), "Error: [blastp] Error: open\n");
    // the database is open
    assert_eq!(lines(&mut printer, 9606), "");
    // no texts (a load opened the database, or no taxonomy database)
    let none = TaxdbNotes::default();
    assert_eq!(lines(&mut none.printer(), 9606), "");
}
