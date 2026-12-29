//! The probes of NCBI BLAST+ 2.17.0 in `blastdb-ids-20261021/R/ad158/s7v/f15/b2/p/` (a.txt to d.txt),
//! each named with its files.

use super::*;
use crate::report::archive::bioseq::SeqLocStrand;

/// [`MadeTitles::of_run`] of the `-subject` records `subjects` alone, without a query.
fn of_subjects<'r>(
    subjects: impl Iterator<Item = (Option<&'r BelievedIds>, &'r [u8])> + Clone,
    protein: bool,
) -> Option<MadeTitles> {
    MadeTitles::of_run(subjects, (std::iter::empty(), false), protein)
}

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
    of_subjects(titled, true)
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
            described: vec![(1, 0)],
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
    assert_eq!(
        (titled(5), titled(15), titled(18)),
        (Some(all.clone()), Some(all.clone()), Some(all))
    );
    assert_eq!(titled(6), None);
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
        let mut run = of_subjects(records.into_iter(), true).unwrap();
        run.refuse_batch(by, [], [1], hits(&[1]), true, "BLASTP")?;
        run.refuse_batch(by, [], [0], vec![vec![first]], true, "BLASTP")
    };
    run(TitledBy::Hits, Titled::Hit(0), b"t").unwrap();
    assert!(run(TitledBy::Lines, Titled::Line(0), b"t").is_err());
    let records = [(Some(&with_gi), &b"t"[..]), (Some(&untitled), b"")];
    let mut scope = of_subjects(records.into_iter(), true).unwrap();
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

/// The warnings of the calls `calls` (each its queries' ids, whether they are titled, and the
/// records of their hits) of a run of `gb|X| part A` and the untitled `gb|X.1|` in `-outfmt`
/// `outfmt`, and those of its epilog (a call of 9 queries).
fn call_warnings(outfmt: &str, calls: &[&[(&str, bool, &[usize])]]) -> Vec<Vec<TitleWarning>> {
    let records = [
        (ids(gb(X, None)), title(true)),
        (ids(gb(X, Some(1))), title(false)),
    ];
    let subjects = records.iter().map(|(ids, title)| (Some(ids), *title));
    let start = of_subjects(subjects, true);
    let mut run = RunTitles::default();
    let mut warnings: Vec<_> = calls
        .iter()
        .map(|call| {
            let queries: Vec<_> = call.iter().map(|(id, ..)| ids(gb(id, None))).collect();
            let hits = |query: usize| call[query].2.to_vec();
            let of_batch = 0..call.len();
            run.call_finds(
                (0, outfmt),
                || start.clone(),
                (std::iter::once(of_batch), |query: usize| {
                    (Some(&queries[query]), title(call[query].1))
                }),
                |queries| queries.flat_map(hits).collect::<Vec<_>>(),
                |query| {
                    Ok(PairwiseReads {
                        hits: hits(query).into_iter().map(|hit| vec![hit]).collect(),
                        described: (0..hits(query).len()).map(|hit| (hit, 0)).collect(),
                        aligned: hits(query).len(),
                    })
                },
                (true, "BLASTP"),
            )
            .unwrap()
            .warnings
        })
        .collect();
    warnings.push(run.epilog(0, 9, "BLASTP"));
    warnings
}

const X1_WARNS: &[u8] =
    b"Warning: (1202.17) [blastp] CScope::GetSynonyms: Bioseq[gb|AAA00001.1|]: \
    id gb|AAA00001| is resolved to another Bioseq[gb|AAA00001|]\n";

/// The line of `one.blastp.u_s1.q2r.{0,5}` where the report first reads the record, and at the
/// arrival that makes the held report of outfmt 15 (`query.blastp.u_s1.qxa.15`); once in a run.
#[test]
fn a_made_title_warns_where_its_report_is_made() {
    let warning = |at| {
        vec![TitleWarning {
            at,
            text: X1_WARNS.to_vec(),
        }]
    };
    let calls: &[&[(&str, bool, &[usize])]] = &[
        &[("q1", true, &[]), ("q2", true, &[0, 1])],
        &[("q3", true, &[1])],
    ];
    let read = TitledAt::Subject {
        query: 1,
        subject: 1,
    };
    for outfmt in ["0", "3", "5", "18"] {
        let expected = [warning(read), vec![], vec![]];
        assert_eq!(call_warnings(outfmt, calls), expected, "{outfmt}");
    }
    let expected = [vec![], warning(TitledAt::Arrival(0)), vec![]];
    assert_eq!(call_warnings("15", calls), expected);
    let expected = [vec![], warning(TitledAt::Arrival(9))];
    assert_eq!(call_warnings("15", &calls[..1]), expected);
    let in_one: &[&[(&str, bool, &[usize])]] = &[&[("q1", true, &[0, 1]), ("q2", true, &[])]];
    let expected = [warning(TitledAt::Arrival(1)), vec![]];
    assert_eq!(call_warnings("15", in_one), expected);
    assert_eq!(call_warnings("6", calls), [vec![], vec![], vec![]]);
}

/// A query's own title (probe `q_pair`: `gb|X|` and the untitled `gb|X.1|`), also with subjects
/// that make none, is asked for only where a format makes the queries' titles; a query read again
/// (psiblast's rounds) is one Bioseq.
#[test]
fn a_querys_own_title_warns_before_its_hits() {
    let (x, x1, other) = (ids(gb(X, None)), ids(gb(X, Some(1))), ids(gb("s1", None)));
    let queries = [(Some(&x), title(true)), (Some(&x1), title(false))];
    let of_run = |query_titles| {
        let subjects = [(Some(&other), title(true))].into_iter();
        MadeTitles::of_run(subjects, (queries.into_iter(), query_titles), true)
    };
    assert!(of_run(false).is_none());
    let mut scope = of_run(true).unwrap();
    let mut call = |queries: &[(Option<&BelievedIds>, &'static [u8])]| {
        let none = vec![Vec::new(); queries.len()];
        scope.batch_finds(TitledBy::Hits, queries.to_vec(), [], none, true);
        scope.take_warnings(3, "PSIBLAST")
    };
    let warnings = call(&queries);
    assert_eq!(warnings.len(), 1);
    assert_eq!(warnings[0].at, TitledAt::Query(4));
    assert!(warnings[0]
        .text
        .starts_with(b"Warning: (1202.17) [psiblast] "));
    assert!(call(&queries[1..]).is_empty());
}

/// A titled query with the id of an untitled record's accession (probe `q_qv`).
#[test]
fn a_records_title_warns_of_a_query() {
    let (x, x1) = (ids(gb(X, None)), ids(gb(X, Some(1))));
    let subjects = [(Some(&x1), title(false))];
    let queries = [(Some(&x), title(true))];
    assert!(of_subjects(subjects.into_iter(), true).is_none());
    let run = MadeTitles::of_run(subjects.into_iter(), (queries.into_iter(), false), true);
    let mut run = run.unwrap();
    run.batch_finds(
        TitledBy::Lines,
        queries,
        [0],
        vec![vec![Titled::Line(0)]],
        true,
    );
    let warnings = run.take_warnings(0, "BLASTP");
    assert_eq!(warnings.len(), 1);
    assert_eq!(warnings[0].text, X1_WARNS);
}

/// A run read batch by batch (blastx's command line) keeps the scope for what a later query may
/// make or hold: a record's made title, or a query's own where a format makes the queries'.
#[test]
fn a_run_with_queries_to_come_keeps_its_scope() {
    let (x1, other) = (ids(gb(X, Some(1))), ids(gb("s1", None)));
    let of_run = |ids, titled, query_titles, later_titles| {
        let subjects = [(Some(ids), title(titled))].into_iter();
        let queries = [(Some(&other), title(true))].into_iter();
        MadeTitles::of_open_run(subjects, (queries, query_titles, later_titles), true).is_some()
    };
    assert!(of_run(&x1, false, false, false));
    assert!(!of_run(&x1, true, true, false));
    assert!(of_run(&x1, true, true, true));
    assert!(!of_run(&x1, true, false, true));
    assert!(makes_title((Some(&x1), title(false))));
    assert!(!makes_title((Some(&x1), title(true))));
    assert!(!makes_title((None, title(false))));
}

/// The lines of the queries' own titles go after each query's other posts; none are copied where
/// no title warns.
#[test]
fn the_lines_of_the_queries_titles_follow_their_posts() {
    let at_query = |query| TitleWarning {
        at: TitledAt::Query(query),
        text: X1_WARNS.to_vec(),
    };
    let posts = [Posts::default()];
    assert!(TitleTexts::default().query_posts(&posts).is_none());
    let texts = TitleTexts::of(vec![at_query(0), at_query(2)], |_| None);
    let placed = texts.query_posts(&posts).unwrap();
    assert_eq!(placed.len(), 3);
    assert!(placed[1].is_empty());
    assert!(!placed[0].is_empty() && !placed[2].is_empty());
}

#[test]
fn the_texts_of_a_format_are_those_of_its_writers_places() {
    let warning = |at, text: &str| TitleWarning {
        at,
        text: text.as_bytes().to_vec(),
    };
    let read = |query, subject| TitledAt::Subject { query, subject };
    let warnings = vec![
        warning(TitledAt::Query(1), "a"),
        warning(read(1, 7), "b"),
        warning(read(1, 7), "c"),
        warning(read(1, 2), "d"),
        warning(TitledAt::Arrival(2), "e"),
        warning(TitledAt::Arrival(2), "f"),
    ];
    let texts = TitleTexts::of(warnings, |subject| Some(subject.checked_sub(5)? as u32));
    assert_eq!(texts.queries, [(1, b"ad".to_vec())]);
    let reads = [vec![], vec![SubjectRead::of_text(2, b"bc")]];
    assert_eq!(texts.reads.queries(), reads);
    let held = &texts.held[..];
    assert_eq!((held.len(), held[0].at), (1, 2));
    assert_eq!(held[0].reads, [SubjectRead::of_text(0, b"ef")]);
}
