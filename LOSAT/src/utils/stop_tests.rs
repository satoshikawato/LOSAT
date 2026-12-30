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
    let signal = StopSignal::at_look(3);
    let held = Some(signal.clone());
    let stop = Stop::of(&held);
    assert_eq!(stop.unit(|| 0, || 1), 1);
    assert!(stop.check().is_ok());
    assert_eq!(stop.unit(|| 0, || 1), 0);
    assert_eq!(stop.unit(|| 0, || 1), 0);
    assert!(stop.check().unwrap_err().is::<Stopped>());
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
fn stopping_lines_end_at_the_line_that_the_stop_met() {
    let signal = StopSignal::new();
    let mut bytes = Vec::new();
    let mut lines = StoppingLines::new(&mut bytes, signal.clone());
    lines.write_all(b"one\ntw").unwrap();
    signal.stop();
    lines.write_all(b"").unwrap();
    lines.write_all(b"o").unwrap();
    lines.write_all(b" and\nthree\n").unwrap();
    lines.write_all(b"four\n").unwrap();
    assert_eq!(bytes, b"one\ntwo and\n");

    let signal = StopSignal::new();
    let mut bytes = Vec::new();
    let mut lines = StoppingLines::new(&mut bytes, signal.clone());
    lines.write_all(b"one\n").unwrap();
    signal.stop();
    lines.write_all(b"two\n").unwrap();
    assert_eq!(bytes, b"one\n");
}

#[test]
fn parts_give_what_one_piece_gives_until_the_stop() {
    let items: Vec<usize> = (0..10).collect();
    let numbered = |from: usize, items: &[usize]| -> Vec<(usize, usize)> {
        items
            .iter()
            .enumerate()
            .map(|(at, &item)| (from + at, item))
            .collect()
    };
    let whole = Stop::NONE.parts(&items, 4, numbered);
    assert_eq!(whole, numbered(0, &items));
    assert_eq!(
        Stop::NONE
            .owned_parts(items.clone(), 4, |items| Ok(items))
            .unwrap(),
        items
    );
    for (look, made) in [(0, 10), (3, 8), (1, 0)] {
        let signal = Some(StopSignal::at_look(look));
        let parts = Stop::of(&signal).parts(&items, 4, numbered);
        assert_eq!(parts, whole[..made], "look {look}");
        let signal = Some(StopSignal::at_look(look));
        let parts = Stop::of(&signal).owned_parts(items.clone(), 4, |items| Ok(items));
        match look {
            0 => assert_eq!(parts.unwrap(), items),
            _ => assert!(parts.unwrap_err().is::<Stopped>(), "look {look}"),
        }
    }
}

#[test]
fn the_message_is_ncbis_and_losats_words_leave_it() {
    let text = "BLAST search interrupted at user's request";
    assert_eq!(Stopped.to_string(), text);
    assert_eq!(crate::wording::losat_text(text), text);
}
