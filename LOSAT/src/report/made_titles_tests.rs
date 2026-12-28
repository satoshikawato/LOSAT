//! The probes of NCBI BLAST+ 2.17.0 in `blastdb-ids-20261021/R/ad158/s7v/f15/b2/p/` (a.txt to d.txt),
//! each named with its files.

use super::*;
use crate::report::archive::bioseq::SeqLocStrand;

impl MadeTitles {
    /// The refusal of the first find of `MadeTitles::batch_finds`.
    fn refuse_batch<'r>(
        &mut self,
        by: TitledBy,
        queries: impl IntoIterator<Item = (Option<&'r BelievedIds>, &'r [u8])>,
        loads: impl IntoIterator<Item = usize>,
        titled: Vec<Vec<Titled>>,
        last: bool,
        program: &str,
    ) -> anyhow::Result<()> {
        let finds = self.batch_finds(by, queries, loads, titled, last);
        match finds.first() {
            Some(&find) => Err(self.refusal(find, program)),
            None => Ok(()),
        }
    }
}

fn text(accession: Option<&str>, name: Option<&str>, version: Option<i32>) -> TextseqId {
    TextseqId {
        accession: accession.map(|text| text.as_bytes().to_vec()),
        name: name.map(|text| text.as_bytes().to_vec()),
        version,
        ..TextseqId::default()
    }
}

fn gb(accession: &str, version: Option<i32>) -> ParsedSeqId {
    ParsedSeqId::Genbank(text(Some(accession), None, version))
}

fn ids(id: ParsedSeqId) -> BelievedIds {
    BelievedIds::new(vec![id], SeqLocStrand::Unknown)
}

/// The title of a record that has one (`titled`) or none.
fn title(titled: bool) -> &'static [u8] {
    if titled {
        b"part A"
    } else {
        b""
    }
}

fn scope(records: &[(ParsedSeqId, bool)]) -> Option<MadeTitles> {
    let records: Vec<_> = records
        .iter()
        .map(|(id, titled)| (ids(id.clone()), *titled))
        .collect();
    let titled = records
        .iter()
        .map(|(ids, titled)| (Some(ids), title(*titled)));
    MadeTitles::of(titled, true)
}

const X: &str = "AAA00001";
use Holder::{Query, Subject};

/// u_s1 with v_q2r, BATCH_SIZE=1: the title of `gb|X.1|` holds `gb|X|`, which batch 2 hits.
#[test]
fn a_made_title_holds_the_versionless_id() {
    let mut scope = scope(&[(gb(X, None), true), (gb(X, Some(1)), false)]).unwrap();
    assert_eq!(scope.load(Subject(1)), Subject(1));
    assert!(scope.title(Subject(1)).is_empty());
    assert_eq!(scope.load(Subject(0)), Subject(1));
    assert_eq!(scope.load(Subject(1)), Subject(1));
}

/// w_sh with q_3: an id looked up before stays, with one warning in the run.
#[test]
fn an_id_looked_up_before_is_warned_once() {
    let mut scope = scope(&[(gb(X, None), true), (gb(X, Some(1)), false)]).unwrap();
    scope.load(Subject(0));
    scope.load(Subject(1));
    assert!(scope.title(Subject(0)).is_empty());
    let warning = SynonymWarning {
        titled: Subject(1),
        id: gb(X, None),
        holder: Subject(0),
    };
    assert_eq!(scope.title(Subject(1)), [warning]);
    assert!(scope.title(Subject(1)).is_empty());
    assert_eq!(scope.load(Subject(0)), Subject(0));
}

/// u_s1r (`gb|X|` untitled), titled records, s_nm (a name) and s_pdb: nothing is kept for the run.
#[test]
fn a_run_whose_titles_hold_no_other_id_keeps_nothing() {
    assert!(scope(&[(gb(X, Some(1)), true), (gb(X, None), false)]).is_none());
    assert!(scope(&[(gb(X, Some(1)), true), (gb(X, None), true)]).is_none());
    assert!(scope(&[(gb(X, Some(1)), false), (gb("AAA0001", None), true)]).is_none());
    let name = |accession, version| ParsedSeqId::Genbank(text(accession, Some("NAMEX"), version));
    assert!(scope(&[
        (name(None, None), true),
        (name(Some("CCC00001"), None), false)
    ])
    .is_none());
    let pdb = |chain: Option<&str>| {
        ParsedSeqId::Pdb(crate::seqid::model::PdbSeqId {
            mol: b"1ABC".to_vec(),
            chain: None,
            rel: None,
            chain_id: chain.map(|chain| chain.as_bytes().to_vec()),
        })
    };
    assert!(scope(&[(pdb(None), true), (pdb(Some("A")), false)]).is_none());
}

/// s_v2 (an unrelated `gb|AAA00009|` makes `gb|X|` exist) and s_v2n (without it).
#[test]
fn an_accession_of_the_same_shape_makes_the_versionless_id() {
    let versions = [(gb(X, Some(1)), false), (gb(X, Some(2)), false)];
    assert!(scope(&versions).is_none());
    let [one, two] = versions;
    let mut scope = scope(&[(gb("AAA00009", None), true), one, two]).unwrap();
    assert!(scope.title(Subject(2)).is_empty());
    let warnings = scope.title(Subject(1));
    assert_eq!(warnings.len(), 1);
    assert_eq!(warnings[0].id, gb(X, None));
    assert_eq!(warnings[0].holder, Subject(2));
}

/// s_v2t: gb, emb and dbj share a tree; the warning writes `emb|X|`.
#[test]
fn genbank_and_embl_share_their_handles() {
    let emb = ParsedSeqId::Embl(text(Some(X), None, None));
    let mut scope = scope(&[(gb(X, Some(1)), false), (emb.clone(), true)]).unwrap();
    scope.load(Subject(1));
    assert_eq!(scope.title(Subject(0))[0].id, emb);
}

/// s_u with q_qv and s_nm with q_pair: the other Bioseq is a query, or both are.
#[test]
fn queries_are_in_the_scope() {
    let records = [(gb(X, None), true), (gb(X, Some(1)), false)];
    let mut run = scope(&records).unwrap();
    assert_eq!(run.add_query(&ids(gb(X, None)), b"part A"), Query(0));
    assert_eq!(run.title(Subject(1))[0].holder, Query(0));
    let mut run = scope(&records).unwrap();
    run.add_query(&ids(gb(X, None)), b"part A");
    run.add_query(&ids(gb(X, Some(1))), b"");
    assert_eq!(run.title(Query(1))[0].holder, Query(0));
}

/// One query's report of the `Hit`s `subjects`.
fn hits(subjects: &[usize]) -> Vec<Vec<Titled>> {
    vec![subjects.iter().copied().map(Titled::Hit).collect()]
}

/// The refusal comes where a later batch looks the held id up, never in the batch of the title.
#[test]
fn only_a_later_batch_is_refused() {
    let records = [(gb(X, None), true), (gb(X, Some(1)), false)];
    let mut run = scope(&records).unwrap();
    run.refuse_batch(TitledBy::Hits, [], [1, 0], hits(&[1, 0]), true, "BLASTP")
        .unwrap();
    run.refuse_batch(TitledBy::Hits, [], [0], hits(&[0]), true, "BLASTP")
        .unwrap();
    let mut run = scope(&records).unwrap();
    // deltablast: the batch's results, each a call, are looked up before the first title.
    run.refuse_batch(TitledBy::Hits, [], [1], hits(&[1]), false, "DELTABLAST")
        .unwrap();
    run.refuse_batch(TitledBy::Hits, [], [0], hits(&[0]), true, "DELTABLAST")
        .unwrap();
    let mut run = scope(&records).unwrap();
    run.refuse_batch(TitledBy::Hits, [], [1], hits(&[1]), true, "BLASTP")
        .unwrap();
    let error = run
        .refuse_batch(TitledBy::Hits, [], [0], hits(&[0]), true, "BLASTP")
        .unwrap_err();
    assert!(error
        .to_string()
        .contains("the subject records gb|AAA00001| and gb|AAA00001.1| have Seq-ids"));
}

/// u_s1 with v_q2r: the later batch finds `gb|X.1|` for `gb|X|`, once for all of its loads, and
/// titles it; a query of the same id is found in no record's place.
#[test]
fn a_batch_gives_the_record_found_in_anothers_place_once() {
    let records = [(gb(X, None), true), (gb(X, Some(1)), false)];
    let find = RecordFind {
        looked_up: Subject(0),
        found: Subject(1),
        read_by: ReadBy::Reports,
    };
    let by = TitledBy::Hits;
    let mut run = scope(&records).unwrap();
    assert!(run.batch_finds(by, [], [1], hits(&[1]), true).is_empty());
    assert_eq!(
        run.batch_finds(by, [], [0, 1, 0], hits(&[0, 1]), true),
        [find]
    );
    assert_eq!(run.batch_finds(by, [], [0], hits(&[0]), true), [find]);
    let mut run = scope(&records).unwrap();
    let query = ids(gb(X, None));
    let finds = run.batch_finds(by, [(Some(&query), title(true))], [1], hits(&[1]), true);
    assert!(finds.is_empty());
    assert!(run.batch_finds(by, [], [0], hits(&[0]), true).is_empty());
}

/// u_s1 with qxa (`gb|X|`, a query of the batch after the title of `gb|X.1|`): NCBI reads the
/// record found as the query, "cannot locate segment" past its end or a crash (psiblast).
#[test]
fn a_query_whose_id_a_title_holds_is_refused() {
    let mut run = scope(&[(gb(X, None), true), (gb(X, Some(1)), false)]).unwrap();
    let by = TitledBy::Hits;
    run.batch_finds(by, [], [1], hits(&[1]), true);
    let query = ids(gb(X, None));
    let error = run
        .refuse_batch(
            by,
            [(Some(&query), title(true))],
            [],
            vec![],
            true,
            "BLASTP",
        )
        .unwrap_err();
    assert!(error
        .to_string()
        .contains("the query gb|AAA00001| and the subject record gb|AAA00001.1| have Seq-ids"));
}

#[test]
fn each_format_titles_its_records() {
    let reads = |_| {
        Ok(PairwiseReads {
            hits: vec![vec![4], vec![5, 6], vec![7]],
            described: vec![1],
            aligned: 2,
        })
    };
    let titled = |number| {
        Some(
            TitledBy::of(number)?
                .records(0..1, |_| [4, 5, 6, 7], reads)
                .unwrap(),
        )
    };
    let (line, all) = (Titled::Line(5), hits(&[4, 5, 6, 7]));
    let aligned = [4, 5, 6].map(Titled::Hit);
    assert_eq!(titled(0), Some(vec![[&[line][..], &aligned].concat()]));
    assert_eq!(titled(3), Some(vec![vec![line]]));
    assert_eq!((titled(5), titled(15)), (Some(all.clone()), Some(all)));
    assert_eq!((titled(6), titled(18)), (None, None));
}

/// NCBI makes a query's XML2 report where the next query's result arrives (probe `u_s1` with the
/// queries `q3`, outfmt 15): the lookups of the next batch come before its titles.
#[test]
fn a_held_report_makes_its_titles_after_the_next_batch_is_looked_up() {
    let records = [(gb(X, None), true), (gb(X, Some(1)), false)];
    let batches = |third: usize| {
        let mut run = scope(&records).unwrap();
        for (query, hit) in [
            ("q1", Some(1)),
            ("q2", (third == 1).then_some(0)),
            ("q3", Some(0)),
        ] {
            let ids = ids(gb(query, None));
            let titled = hits(hit.as_slice());
            let by = TitledBy::HeldHits;
            run.refuse_batch(by, [(Some(&ids), title(true))], hit, titled, true, "BLASTP")?;
        }
        anyhow::Ok(())
    };
    // The results of one query, each a call that reads it again (deltablast's one for each subject,
    // probe `c2.deltablast.lo.q.15`), are one held report: no title before the next query's lookups.
    let mut run = scope(&records).unwrap();
    let mut result = |query: &str, hit: Option<usize>, last| {
        let (ids, titled) = (ids(gb(query, None)), hits(hit.as_slice()));
        let queries = [(Some(&ids), title(true))];
        run.batch_finds(TitledBy::HeldHits, queries, hit, titled, last)
    };
    assert!(result("q1", Some(1), false).is_empty());
    assert!(result("q1", None, true).is_empty());
    assert!(result("q2", Some(0), true).is_empty());
    batches(1).unwrap();
    let error = batches(2).unwrap_err().to_string();
    assert!(error.contains("gb|AAA00001| and gb|AAA00001.1|"), "{error}");
}

/// A description line looks its title up by the id that it shows, an accession before the gi of
/// the Seq-align (probes `s51_9`, `s51_37`, `s51_81`: `gi|6|gb|AAA00001| t` beside untitled ones).
#[test]
fn a_line_looks_its_title_up_by_the_id_it_shows() {
    let gi = ParsedSeqId::Gi(6);
    let with_gi = BelievedIds {
        ids: vec![gi.clone(), gb(X, None)],
        best: gi,
        ..ids(gb(X, None))
    };
    let untitled = ids(gb(X, Some(1)));
    let run = |by, first: Titled, first_title: &[u8]| {
        let records = [
            (Some(&with_gi), first_title),
            (Some(&untitled), title(false)),
        ];
        let mut run = MadeTitles::of(records.into_iter(), true).unwrap();
        run.refuse_batch(by, [], [1], hits(&[1]), true, "BLASTP")?;
        run.refuse_batch(by, [], [0], vec![vec![first]], true, "BLASTP")
    };
    run(TitledBy::Hits, Titled::Hit(0), b"t").unwrap();
    assert!(run(TitledBy::Lines, Titled::Line(0), b"t").is_err());
    let records = [(Some(&with_gi), &b"t"[..]), (Some(&untitled), b"")];
    let mut scope = MadeTitles::of(records.into_iter(), true).unwrap();
    // The third query's line, once for it: the record keeps its place in the report.
    let titled = vec![vec![], hits(&[1]).remove(0), vec![Titled::Line(0)]];
    let find = |at| RecordFind {
        looked_up: Subject(0),
        found: Subject(1),
        read_by: ReadBy::Line(at),
    };
    let by = TitledBy::Lines;
    assert_eq!(
        scope.batch_finds(by, [], [1, 0], titled, true),
        [find(Some(2))]
    );
    // The line of an earlier call's report, already written.
    let line = || vec![vec![Titled::Line(0)]];
    assert!(scope.batch_finds(by, [], [0], line(), false).is_empty());
    let finds = scope.batch_finds(by, [], [0], line(), true);
    assert_eq!(finds, [find(None), find(Some(0))]);
    // Two made titles are one text (`s51_53`: NCBI's line is LOSAT's).
    run(TitledBy::Lines, Titled::Line(0), b"").unwrap();
    // NCBI trims no title of `.,;~ ` alone (create_defline.cpp:3049-3055): it is a title.
    assert!(run(TitledBy::Lines, Titled::Line(0), b".").is_err());
}

/// The scope looks a subject's id up among the queries first (`b2/q/a.txt` 1, 2 and 7): the query
/// `gb|X.1|` is what `gb|X|` finds, by the Seq-align id and by a description line's, whatever its
/// title and beside a subject that is its copy; the reports write it themselves.
#[test]
fn a_subject_id_finds_a_query_before_the_subject() {
    let records = [(gb(X, None), true), (gb(X, Some(1)), false)];
    let query = ids(gb(X, Some(1)));
    for titled in [true, false] {
        let mut run = scope(&records).unwrap();
        let queries = [(Some(&query), title(titled))];
        for (queries, subject) in [(&queries[..], 1), (&[], 0)] {
            let lines = vec![vec![Titled::Line(subject)]];
            let queries = queries.iter().copied();
            run.refuse_batch(TitledBy::Lines, queries, [subject], lines, true, "BLASTP")
                .unwrap();
        }
        assert_eq!(run.load(Subject(0)), Query(0));
        assert_eq!(run.load(Subject(1)), Query(0));
    }
}

/// An id looked up before the query joined the scope stays its first find's.
#[test]
fn a_later_query_does_not_take_a_subject_id_looked_up_before() {
    let mut run = scope(&[(gb(X, None), true), (gb(X, Some(1)), false)]).unwrap();
    assert_eq!(run.load(Subject(0)), Subject(0));
    assert_eq!(run.add_query(&ids(gb(X, Some(1))), b"t"), Query(0));
    assert_eq!(run.load(Subject(0)), Subject(0));
}
