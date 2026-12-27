use super::{EarlierRecords, Keep};
use std::sync::atomic::{AtomicUsize, Ordering};

#[test]
fn listed_keeps_only_the_listed_records_and_a_run_without_them_keeps_nothing() {
    let earlier = EarlierRecords::held(Keep::Listed(vec![1, 3]));
    assert!(!earlier.keeps_named_only());
    let made = AtomicUsize::new(0);
    for input in 0..5 {
        earlier.keep(input, false, || {
            made.fetch_add(1, Ordering::Relaxed);
            Some(format!("r{input}"))
        });
    }
    // Only the listed records are made (copied or moved) at all.
    assert_eq!(made.load(Ordering::Relaxed), 2);
    assert_eq!(
        earlier.records(&[0, 1, 3]).unwrap(),
        vec![None, Some("r1".to_string()), Some("r3".to_string())]
    );
    let none = EarlierRecords::<String>::held(Keep::Listed(Vec::new()));
    assert!(none.keeps_named_only());
    none.keep(0, false, || {
        panic!("a run without repeated ids makes no record")
    });
    // A record the caller names (a repeat the scopes knew ahead) is kept in any case.
    none.keep(2, true, || Some("r2".to_string()));
    assert_eq!(none.records(&[2]).unwrap(), vec![Some("r2".to_string())]);
}

#[test]
fn every_keeps_each_record_once() {
    let earlier = EarlierRecords::held(Keep::Every);
    earlier.keep(0, false, || Some("first".to_string()));
    earlier.keep(0, false, || Some("second".to_string()));
    earlier.keep(1, false, || None);
    assert_eq!(
        earlier.records(&[0, 1]).unwrap(),
        vec![Some("first".to_string()), None]
    );
}

#[test]
fn an_input_read_again_reads_each_record_once_and_leaves_out_what_it_no_longer_holds() {
    let reads = AtomicUsize::new(0);
    let earlier = EarlierRecords::read_again(Box::new(|wanted: &[usize]| {
        reads.fetch_add(1, Ordering::Relaxed);
        Ok(wanted
            .iter()
            .filter(|&&input| input < 4)
            .map(|&input| (input, format!("r{input}")))
            .collect())
    }));
    assert!(earlier.keeps_named_only());
    earlier.keep(0, false, || {
        panic!("an input read again keeps nothing ahead")
    });
    assert_eq!(
        earlier.records(&[1, 6]).unwrap(),
        vec![Some("r1".to_string()), None]
    );
    // The record read again is kept: a second repeat of it reads nothing; the one missing is
    // asked again.
    assert_eq!(earlier.records(&[1]).unwrap(), vec![Some("r1".to_string())]);
    assert_eq!(reads.load(Ordering::Relaxed), 1);
    assert_eq!(earlier.records(&[6]).unwrap(), vec![None]);
    assert_eq!(reads.load(Ordering::Relaxed), 2);
}

// The records found as queries are asked once, each by its own batch's report: a run keeps none of
// those that it reads again, and what it keeps for a repeat stays.
#[test]
fn a_record_asked_once_is_not_kept() {
    let reads = AtomicUsize::new(0);
    let earlier = EarlierRecords::read_again(Box::new(|wanted: &[usize]| {
        reads.fetch_add(wanted.len(), Ordering::Relaxed);
        Ok(wanted.iter().map(|&input| (input, input * 10)).collect())
    }));
    assert_eq!(earlier.records(&[2]).unwrap(), vec![Some(20)]);
    assert_eq!(
        earlier.records_once(&[1, 2, 5]).unwrap(),
        vec![Some(10), Some(20), Some(50)]
    );
    assert_eq!(reads.load(Ordering::Relaxed), 3);
    assert_eq!(*earlier.held.lock().unwrap(), vec![(2, 20)]);
}

#[test]
fn a_reader_error_is_the_callers() {
    let earlier = EarlierRecords::<String>::read_again(Box::new(|_: &[usize]| {
        anyhow::bail!("cannot read the query file again")
    }));
    let error = earlier.records(&[0]).unwrap_err();
    assert_eq!(error.to_string(), "cannot read the query file again");
}
