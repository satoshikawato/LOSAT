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

#[test]
fn respect_known_request_boundaries() {
    for (program, options) in [
        (Program::Blastn, vec!["-task", "blastn"]),
        (Program::Rpsblast, Vec::new()),
        (Program::Rpstblastn, Vec::new()),
        (Program::Blastp, vec!["-parse_deflines"]),
    ] {
        let search = validate(program, &options).unwrap();
        let limits = Limits { max_queries: 8, estimated_bytes: 64 << 20 };
        with_search_session(&search, "unused", None, limits, |session| {
            let q = vec![FastaRecord::new("a", b"", b"ACGT"); 8];
            assert_eq!(session.next(&q).0, 1);
            Ok(())
        }).unwrap();
    }
}

#[test]
fn independent_submissions_keep_session_indices_and_a_failed_sink_stops() {
    let search = validate(Program::Blastp, &["-num_threads", "2"]).unwrap();
    let limits = Limits { max_queries: 2, estimated_bytes: 64 << 20 };
    let fasta = std::fs::read("tests/db_search/delta/q_dbfirst.faa").unwrap();
    let (q, _) = crate::api::read_inputs(&search, &fasta, b"").unwrap();
    with_search_session(&search, "tests/db_search/delta/dbs", None, limits, |session| {
        let request = session.run_request(&q, &["6"])?;
        assert!(!request.hsps.is_empty());
        let offset = q.len();
        let mut called = 0;
        let ready: Vec<_> = (0..3).map(|i| FastaRecord::new(
            format!("Query_{}", i+1), format!("record{i}").as_bytes(), &q[0].sequence
        )).collect();
        let failed = session.run_ready(&ready, &["6"], |ids, _| {
            called += 1;
            assert_eq!(ids, offset..offset+2);
            Err(Error::Search(b"stop".to_vec()))
        });
        assert!(failed.is_err());
        assert_eq!(called, 1);
        assert_eq!(session.schedule().queries, offset+2);
        assert_eq!(session.schedule().groups, 2);
        Ok(())
    }).unwrap();
}
