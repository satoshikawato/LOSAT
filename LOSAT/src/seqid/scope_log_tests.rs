use super::{Answer, ScopeLog, Taken};
use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::seqid::mask_handle::AccessionForm;
use std::sync::Arc;

/// The ids `ids` as `-parse_deflines` reads them.
fn believed(ids: &str) -> Arc<BelievedIds> {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    let config = ReaderConfig::query("BLASTP", false, false).with_parse_deflines(true);
    let fasta = format!(">{ids} x\nMKV\n");
    let mut source = FastaInputSource::from_bytes(fasta.as_bytes(), config);
    let records = read_all(&mut source, &mut |_| Ok(())).unwrap();
    records[0].believed_shared().unwrap()
}

/// Adds the record to a log that covers every accession that it holds.
fn add(log: &mut ScopeLog, taken: Taken, ids: &str) {
    let ids = believed(ids);
    for form in ids.ids.iter().filter_map(super::form_of) {
        if let Some(id) = AccessionForm::of(&form) {
            log.cover(&id.accession_key());
        }
        log.note_made(&form, 1);
    }
    log.add(taken, &ids);
}

fn shown(answer: Option<Answer>) -> String {
    match answer {
        None => "-".to_owned(),
        Some(Answer::Untold) => "?".to_owned(),
        Some(Answer::Of(Taken::Query(number))) => format!("q{number}"),
        Some(Answer::Of(Taken::Record(index))) => format!("s{index}"),
    }
}

// Scopes of one batch as review RVD's simulator of NCBI's rules plays them (`p/sim.py`, which agrees
// with NCBI BLAST+ 2.17.0 in about 4,000 runs; the cases are `h/lead149/ST2B/p/gen.py`'s), one a
// line, of the steps `q` and `s` (a query or a `-subject` record is added), `r` and `p` (an id is
// looked up, or its length read: what it finds, `-` for nothing, `?` where the simulator does not
// tell) and `y` (a query's synonyms are asked: the number of NCBI's warnings).
#[test]
fn a_scope_resolves_ids_as_ncbis_does() {
    for (at, case) in include_str!("scope_log_cases.txt").lines().enumerate() {
        let mut log = ScopeLog::default();
        log.begin_batch(1);
        let (mut queries, mut records) = (0, 0);
        for step in case.split(';') {
            let (kind, of) = step.split_once(' ').unwrap();
            let expected = |found: &str| {
                assert_eq!(found, of.split_once('=').unwrap().1, "{at}: {case}: {step}")
            };
            let id = || believed(of.split_once('=').unwrap().0).best.clone();
            match kind {
                "q" => {
                    add(&mut log, Taken::Query(queries), of);
                    queries += 1;
                }
                "s" => {
                    add(&mut log, Taken::Record(records), of);
                    records += 1;
                }
                "y" => {
                    let query = of[1..].split_once('=').unwrap().0.parse().unwrap();
                    log.ask_synonyms(Taken::Query(query));
                    expected(&log.take_asked().failed.len().to_string());
                }
                _ if of.ends_with('?') => {}
                "r" => expected(&shown(log.look_up(&id()))),
                "p" => expected(&shown(log.peek(&id()))),
                _ => unreachable!("{step}"),
            }
        }
    }
}

/// A log whose batch 1 holds the query 0 `first`, and the `-subject` record 0 `record`.
fn beside(record: &str, first: &str) -> ScopeLog {
    let mut log = ScopeLog::default();
    log.begin_batch(0);
    add(&mut log, Taken::Record(0), record);
    log.begin_batch(1);
    add(&mut log, Taken::Query(0), first);
    log
}

/// The handle of the id `id`.
fn form(id: &str) -> Vec<u8> {
    super::form_of(&believed(id).best).unwrap()
}

// What a report of a batch before may have looked up is not known: the `-subject` record's own id,
// and an id of an earlier query that is not its Seq-loc's. The finds that a report told are.
#[test]
fn a_synonym_that_a_report_may_have_resolved_before_is_untold() {
    let (record, named, bare) = ("gb|KCW99999.1|KCNB", "gb|KCW99999.1|KCNA", "gb|KCW99999.1|");
    let query = |log: &mut ScopeLog, number: usize, ids: &str| {
        add(log, Taken::Query(number), ids);
        log.look_up(&believed(ids).best);
        log.ask_synonyms(Taken::Query(number));
    };
    let mut log = beside(record, "lcl|o");
    query(&mut log, 1, named);
    assert_eq!(
        (log.takes(&form(record)), log.takes(&form(bare))),
        (Some(1), Some(1))
    );
    // Past the first batch; the id without its name exists only from the synonyms on.
    let mut log = beside(record, "lcl|o");
    log.begin_batch(2);
    query(&mut log, 1, named);
    assert_eq!(
        (log.takes(&form(record)), log.takes(&form(bare))),
        (None, Some(1))
    );
    assert!(log.may_be_bound(&form(record)));
    assert_eq!(shown(log.look_up(&believed(record).best)), "?");
    assert!(!log.take_asked().unexplained);
    // A find told is kept, whatever comes after it.
    let mut log = beside(record, bare);
    log.look_up(&believed(bare).best);
    log.tell(form(record), 0);
    log.begin_batch(2);
    query(&mut log, 1, named);
    assert_eq!(log.takes(&form(record)), Some(0));
    assert_eq!(log.told().collect::<Vec<_>>(), [(&form(record)[..], 0)]);
    // Another id of an earlier query.
    let mut log = beside(record, "gi|5|gb|KCW99999.1|KCNC");
    log.look_up(&believed("gi|5").best);
    log.begin_batch(2);
    query(&mut log, 1, named);
    assert!(log.take_asked().unexplained);
}

// The accession alone (`gb|X|`) exists once an accession with its prefix and number of digits was
// read without a version, in any record of the process: not known where a loaded database sequence
// or an earlier call of the run may have made it.
#[test]
fn the_accession_alone_exists_by_another_of_its_prefix_and_digits() {
    let bare = form("gb|KCW99999|");
    let asked = |others: bool, loads: bool, batch: usize, made: &str| {
        let mut log = ScopeLog::default();
        log.of_run(others, loads);
        log.note_made(&form(made), 0);
        log.begin_batch(batch);
        add(&mut log, Taken::Query(0), "gb|KCW99999.1|KCNA");
        log.ask_synonyms(Taken::Query(0));
        assert_eq!(log.takes(&bare), None, "not told");
        (log.resolved_by(&bare, batch), log.may_be_bound(&bare))
    };
    assert_eq!(asked(false, false, 1, "emb|KCW55555|"), (Some(0), true));
    for unlike in [
        "gb|KCW55555.1|",
        "gb|KCW55555|A",
        "gb|KCW555555|",
        "ref|KCW55555|",
    ] {
        assert_eq!(asked(false, false, 1, unlike), (None, false), "{unlike}");
    }
    assert_eq!(asked(false, true, 1, "gb|KCW55555|"), (Some(0), true));
    for (others, loads, batch) in [(false, true, 2), (true, false, 1)] {
        for made in ["gb|KCW55555|", "lcl|o"] {
            assert_eq!(asked(others, loads, batch, made), (None, true));
        }
    }
}

// A query of a batch before that is not at hand but for its handles: what its synonyms bound, if
// any, is not known; an id that it holds is that query.
#[test]
fn a_query_that_is_not_at_hand_leaves_its_synonyms_untold() {
    let named = "gb|KCW99999.1|KCNA";
    let mut log = ScopeLog::default();
    let key = AccessionForm::of(&form(named)).unwrap().accession_key();
    assert!(log.cover(&key) && !log.cover(&key) && log.covers(&key));
    log.begin_batch(1);
    log.add_unknown(Taken::Query(0), &[form(named)]);
    log.begin_batch(2);
    assert_eq!(shown(log.look_up(&believed(named).best)), "q0");
    for id in ["gb|KCW99999.1|", "gb|KCW99999|", "gb|KCW99999.1|KCNB"] {
        assert_eq!(shown(log.peek(&believed(id).best)), "?", "{id}");
    }
}

#[test]
fn the_id_of_a_handle_is_its_first_records() {
    let mut log = ScopeLog::default();
    log.begin_batch(1);
    // GenBank, EMBL and DDBJ ids of one accession, version and name have one handle.
    add(&mut log, Taken::Query(3), "gi|5|emb|KCW91010.1|KCNA");
    add(&mut log, Taken::Query(1), "gb|KCW91010.1|KCNA");
    log.add_unknown(Taken::Query(0), &[form("gb|KCW91010.1|KCNA")]);
    let first = |log: &ScopeLog, id: &str| log.first_id_of(&form(id)).cloned();
    let id = |id: &str| Some(believed(id).best.clone());
    assert_eq!(first(&log, "gb|KCW91010.1|KCNA"), id("gb|KCW91010.1|KCNA"));
    add(&mut log, Taken::Record(0), "gi|7|dbj|KCW91010.1|KCNA");
    assert_eq!(first(&log, "gb|KCW91010.1|KCNA"), id("dbj|KCW91010.1|KCNA"));
    assert_eq!(first(&log, "gi|7"), id("gi|7"));
    assert_eq!(first(&log, "gb|KCW91010.1|"), None);
}
