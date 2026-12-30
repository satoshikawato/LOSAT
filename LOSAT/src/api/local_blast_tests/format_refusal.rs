//! `FormatRefusal` by itself: the error that a format failed alone with, the place of that
//! refusal in the order of the process's refusals, and the size of the value that every format of
//! every program carries.

use crate::api::local_blast::FormatRefusal;

/// An error type that a format's refusal keeps, found again by its type.
#[derive(Debug)]
struct Stop;

impl std::fmt::Display for Stop {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("stop")
    }
}

impl std::error::Error for Stop {}

// The refusal holds its error alone, as the variant that a caller builds does: the place of the
// refusal rides inside the error, so every format of every program moves no more than the error
// and the variant's tag.
#[test]
fn a_refusal_keeps_the_size_of_its_error_and_tag() {
    assert!(
        std::mem::size_of::<FormatRefusal>() <= std::mem::size_of::<[usize; 2]>(),
        "FormatRefusal is {} bytes",
        std::mem::size_of::<FormatRefusal>()
    );
}

// Formats that fail alone keep the first error, found by its type, and take it with the place of
// the refusal: the format that refused first has the least.
#[test]
fn the_refusals_of_the_check_keep_their_errors_in_order() {
    let (mut first, mut second) = (FormatRefusal::FailsAlone, FormatRefusal::FailsAlone);
    assert!(!first.check(Err(Stop.into())).unwrap());
    assert!(!second.check(Err(anyhow::anyhow!("second"))).unwrap());
    assert!(!first.check(Err(anyhow::anyhow!("later"))).unwrap());
    assert!(!first.check(Ok(())).unwrap());
    assert!(first.refused() && second.refused());
    assert!(first
        .refused_error()
        .unwrap()
        .downcast_ref::<Stop>()
        .is_some());
    assert_eq!(format!("{:#}", second.refused_error().unwrap()), "second");
    let (first_order, first_error) = first.take_refusal().unwrap();
    let (second_order, second_error) = second.take_refusal().unwrap();
    assert!(0 < first_order && first_order < second_order);
    assert!(first_error.downcast_ref::<Stop>().is_some());
    assert_eq!(second_error.to_string(), "second");
    assert!(first.take_refusal().is_none() && !first.refused());
}

// Once the caller of a library call asked to stop, the error of a format that fails alone (a write
// that the stop failed) ends the call, and the format is not refused: no other format is written.
#[test]
fn an_error_after_a_stop_ends_the_call_and_refuses_no_format() {
    use crate::utils::stop::{enter, StopSignal, Stopped};
    let signal = StopSignal::new();
    let _signal = enter(Some(signal.clone()));
    let mut format = FormatRefusal::FailsAlone;
    signal.stop();
    let error = format.check(Err(Stop.into())).unwrap_err();
    assert!(error.is::<Stopped>() && !format.refused());
    assert!(format.check(Ok(())).unwrap());
}

// A refusal that the caller builds before the call (`Refused` of its error) gives that error back,
// as the first of the call's refusals; a format that fails the call gives its error to the call.
#[test]
fn a_refusal_the_caller_builds_gives_its_error_first() {
    let mut built = FormatRefusal::Refused(Stop.into());
    assert!(!built.check(Err(anyhow::anyhow!("later"))).unwrap());
    assert!(built
        .refused_error()
        .unwrap()
        .downcast_ref::<Stop>()
        .is_some());
    let (order, error) = built.take_refusal().unwrap();
    assert_eq!(order, 0);
    assert!(error.downcast_ref::<Stop>().is_some());
    let mut built = FormatRefusal::Refused(Stop.into());
    assert!(built
        .take_refused()
        .unwrap()
        .downcast_ref::<Stop>()
        .is_some());
    let mut call = FormatRefusal::FailsCall;
    assert!(call.check(Ok(())).unwrap());
    let error = call.check(Err(Stop.into())).unwrap_err();
    assert!(error.downcast_ref::<Stop>().is_some() && !call.refused());
}

// A refusal that a walk made and held (`query_bioseq::HeldRefusals`), given to its format's check
// after the walk (`apply_alone`), keeps its error, found by its type, and its place before the
// refusals made after it. The merge of X7-2h PR 2 with dev's order of the refusals (#2097) ordered
// a held refusal again: its error was the order's.
#[test]
fn a_held_refusal_keeps_its_error_and_its_place() {
    let mut walk = FormatRefusal::FailsAlone;
    assert!(!walk.check(Err(Stop.into())).unwrap());
    let FormatRefusal::Refused(held) = walk else {
        panic!("the walk's refusal")
    };
    let mut later = FormatRefusal::FailsAlone;
    assert!(!later.check(Err(anyhow::anyhow!("later"))).unwrap());
    let mut format = FormatRefusal::FailsAlone;
    assert!(!format.check(Err(held)).unwrap());
    assert!(format
        .refused_error()
        .unwrap()
        .downcast_ref::<Stop>()
        .is_some());
    let (order, error) = format.take_refusal().unwrap();
    let (later_order, _) = later.take_refusal().unwrap();
    assert!(0 < order && order < later_order);
    assert!(error.downcast_ref::<Stop>().is_some());
}

// A format that another line of a query's rounds writes (`psi_round::LineMask`) writes nothing in
// the running line and takes no error, but its run goes on.
#[test]
fn a_format_of_another_line_writes_nothing_and_takes_no_error() {
    let mut other = FormatRefusal::OtherLine;
    assert!(other.refused() && !other.fails_call());
    assert!(!other.check(Ok(())).unwrap());
    assert!(!other.check(Err(Stop.into())).unwrap());
    assert!(other.refused_error().is_none() && other.take_refusal().is_none());
    assert!(matches!(other, FormatRefusal::OtherLine));
}
