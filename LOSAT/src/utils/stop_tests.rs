//! The caller's stop signal (`utils/stop.rs`): the looks, the slot and the writer.
use super::*;
use std::io::Write;

#[test]
fn without_a_signal_every_unit_works() {
    assert!(!Stop::NONE.asked());
    assert_eq!(Stop::NONE.unit(|| 0, || 1), 1);
    assert!(Stop::NONE.check().is_ok());
    assert!(!Stop::of(&None).asked());
}

#[test]
fn a_set_signal_empties_the_later_units_and_stays_set() {
    let signal = Some(StopSignal::at_look(3));
    let stop = Stop::of(&signal);
    assert_eq!(stop.unit(|| 0, || 1), 1);
    assert!(stop.check().is_ok());
    assert_eq!(stop.unit(|| 0, || 1), 0);
    assert_eq!(stop.unit(|| 0, || 1), 0);
    assert!(stop.check().unwrap_err().is::<Stopped>());
    let signal = signal.unwrap();
    assert!(signal.is_stopped() && signal.clone().is_stopped());
    assert_eq!(signal.looks(), 5);
    assert!(!StopSignal::new().is_stopped());
}

#[test]
fn the_slot_is_of_its_thread_and_its_guard_restores_it() {
    let (outer, inner) = (StopSignal::new(), StopSignal::new());
    let same = |a: &Option<StopSignal>, b: &StopSignal| Arc::ptr_eq(&a.as_ref().unwrap().0, &b.0);
    assert!(current().is_none());
    let guard = enter(Some(outer.clone()));
    {
        let _inner = enter(Some(inner.clone()));
        assert!(same(&current(), &inner));
        std::thread::scope(|scope| {
            scope.spawn(|| assert!(current().is_none()));
        });
    }
    assert!(same(&current(), &outer));
    {
        let _none = enter(None);
        assert!(current().is_none());
    }
    assert!(same(&current(), &outer));
    drop(guard);
    assert!(current().is_none());
}

#[test]
fn every_pool_of_a_search_carries_the_signal_of_its_call() {
    use crate::utils::threading::{with_run_pool, with_search_pool, SearchPool};
    let signal = StopSignal::new();
    signal.stop();
    for threads in [1, 2] {
        let asked = || {
            with_search_pool(threads, "test", |pool| {
                let serial = SearchPool::x_serial(pool.stop());
                Ok([
                    pool.stop().asked(),
                    pool.install(|| pool.stop().asked()),
                    pool.x_with_ext(&()).stop().asked(),
                    serial.stop().asked(),
                ])
            })
            .unwrap()
        };
        assert_eq!(asked(), [false; 4]);
        // The run's pool is built before a call enters its signal.
        with_run_pool(threads, "test", || {
            assert_eq!(asked(), [false; 4]);
            let _signal = enter(Some(signal.clone()));
            assert_eq!(asked(), [true; 4]);
        });
        assert_eq!(asked(), [false; 4]);
    }
}

#[test]
fn a_stopping_writer_fails_once_asked_and_not_as_interrupted() {
    let signal = StopSignal::new();
    let mut bytes = Vec::new();
    let mut writer = StoppingWriter::new(&mut bytes, signal.clone());
    writer.write_all(b"before").unwrap();
    signal.stop();
    let error = writer.write_all(b"after").unwrap_err();
    assert_ne!(error.kind(), std::io::ErrorKind::Interrupted);
    assert_eq!(error.to_string(), Stopped::MESSAGE);
    assert_eq!(bytes, b"before");
}

#[test]
fn the_message_is_ncbis_and_losats_words_leave_it() {
    let text = "BLAST search interrupted at user's request";
    assert_eq!(Stopped.to_string(), text);
    assert_eq!(crate::wording::losat_text(text), text);
}
