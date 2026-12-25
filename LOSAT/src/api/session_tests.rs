use super::*;
use crate::api::validate;

#[test]
fn limits_admit_one_and_keep_close_to_budget() {
    let s = validate(Program::Blastp, &[]).unwrap();
    let records = vec![FastaRecord::new("a", b"", b"AGHI"); 6];
    let cost = estimate(Program::Blastp, 4, 0);
    with_search_session(&s, "unused", None, Limits {
        max_queries: 3, estimated_bytes: 2 * cost,
    }, |session| {
        assert_eq!(session.next(&records), (2, 2 * cost));
        session.output_per_query = 1;
        assert_eq!(session.next(&records).0, 1);
        session.limits.estimated_bytes = 1;
        assert_eq!(session.next(&records).0, 1);
        session.limits.estimated_bytes = usize::MAX;
        assert_eq!(session.next(&records).0, 3);
        session.run_ready(&[], &["6"], |_, _| unreachable!())?;
        assert_eq!(session.schedule().groups, 0);
        Ok(())
    }).unwrap();
}

#[test]
fn rejects_zero_and_saturates() {
    assert_eq!(estimate(Program::Blastx, usize::MAX, 0), usize::MAX);
    let s = validate(Program::Blastn, &[]).unwrap();
    let bad = Limits { max_queries: 0, estimated_bytes: 1 };
    assert!(with_search_session(&s, "unused", None, bad, |_| Ok(())).is_err());
}
