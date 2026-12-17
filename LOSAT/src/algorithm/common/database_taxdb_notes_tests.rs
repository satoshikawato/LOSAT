use super::*;
use crate::report::blast_xml::HitTaxonomy;

fn lines(printer: &mut TaxdbPrinter<'_>, taxid: i32, hit: &HitTaxonomy) -> String {
    let mut sink = Vec::new();
    printer.at_hit(taxid, hit, &mut sink).unwrap();
    String::from_utf8(sink).unwrap()
}

/// NCBI writes the texts of opening that a `Hit`'s lookup made at the first `Hit` with a taxid
/// (a negative one too: the volume's lookup of a load asks for positive taxids only, the `Hit`
/// for every taxid that is not 0), and the `Hit`'s own lookup every time, each after the lines
/// before it; the loads' texts are the prefetch's or the reads' (`read_reported_taxonomy`).
#[test]
fn the_texts_of_opening_come_at_the_first_hit_that_asks() {
    let notes = TaxdbNotes {
        program: Some("blastp".to_string()),
        open: vec!["Error: open".to_string()],
    };
    let mut printer = notes.printer();
    let missing = HitTaxonomy::NotFound(vec!["Error: hit".to_string()]);
    // a subject without a taxid writes nothing and does not open the database
    assert_eq!(lines(&mut printer, 0, &HitTaxonomy::Unnamed), "");
    assert_eq!(
        lines(&mut printer, -7, &missing),
        "Error: [blastp] Error: open\nError: [blastp] Error: hit\n"
    );
    // the database is open: the `Hit`'s own lookup alone
    assert_eq!(
        lines(&mut printer, 9606, &missing),
        "Error: [blastp] Error: hit\n"
    );
    assert_eq!(
        lines(&mut printer, 9606, &HitTaxonomy::Named(Vec::new())),
        ""
    );
    // no texts (a load opened the database, or no taxonomy database)
    let none = TaxdbNotes::default();
    assert_eq!(lines(&mut none.printer(), 9606, &HitTaxonomy::Unnamed), "");
}

/// A run's restart (`TaxdbRun::restart`: blastp's search again of the batches before a failed
/// one) restarts the runs alone of the formats whose batches prefetch by the other answer
/// (`TaxdbRun::other_run`), whose records then have looked nothing up, as those runs' searches
/// again do; each rule keeps its one run, of its own scope, after the calls before of the run
/// (review RV-PORTS0 M1 and M2 of line RG item X7-2h PR 2).
#[test]
fn a_restart_reaches_the_runs_alone_of_the_other_answer() {
    let mut run = TaxdbRun::running("blastp");
    run.note_calls_before(true);
    let rule = AloneRule {
        unchanged_by_load_throws: true,
        keeps_scope: false,
    };
    let other = run.other_run(rule);
    let xml = run.other_run(AloneRule {
        keeps_scope: true,
        ..rule
    });
    assert!(
        std::sync::Arc::ptr_eq(&other, &run.other_run(rule)),
        "one run per rule"
    );
    assert!(!std::sync::Arc::ptr_eq(&other, &xml), "a run per rule");
    for (alone, keeps) in [(&other, false), (&xml, true)] {
        assert!(alone.unrecorded_calls(), "the calls before of the run");
        let mut record = alone.volume_lookups.lock().unwrap();
        assert_eq!(record.keeps_scope, keeps, "the rule's scope");
        record.looked_up = true;
        record.unrecorded_reads = true;
    }
    run.restart();
    for (alone, keeps) in [(&other, false), (&xml, true)] {
        let record = alone.volume_lookups.lock().unwrap();
        assert!(!record.looked_up, "looked nothing up after the restart");
        assert!(!record.unrecorded_reads, "read nothing after the restart");
        assert_eq!(
            record.keeps_scope, keeps,
            "the rule's scope after the restart"
        );
    }
}
