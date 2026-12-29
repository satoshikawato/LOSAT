//! Unit tests for blast_formatter's structured reports (outfmt 5, 13, 14, 15, 16).

use super::*;
use crate::report::query_anchored::{Denseg, SeqKey};

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:653-671
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:637-654
#[test]
fn publication_reference_matches_ncbi_task_rules() {
    assert_eq!(
        xml_reference(EProgram::Megablast, false),
        REFERENCE_MEGABLAST
    );
    assert_eq!(
        xml_reference(EProgram::Megablast, true),
        REFERENCE_MEGABLAST
    );
    assert_eq!(xml_reference(EProgram::Mapper, false), REFERENCE_MEGABLAST);
    assert_eq!(
        xml_reference(EProgram::Mapper, true),
        REFERENCE_GAPPED_BLAST
    );
    assert_eq!(
        xml_reference(EProgram::PhiBlastp, false),
        REFERENCE_PHI_BLAST
    );
    assert_eq!(
        xml_reference(EProgram::PhiBlastp, true),
        REFERENCE_PHI_BLAST
    );
    assert_eq!(
        xml_reference(EProgram::PsiBlast, false),
        REFERENCE_COMP_BASED_STATS
    );
    assert_eq!(
        xml_reference(EProgram::PsiBlast, true),
        REFERENCE_COMP_BASED_STATS
    );
    assert_eq!(
        xml_reference(EProgram::DeltaBlast, false),
        REFERENCE_DELTA_BLAST
    );
    assert_eq!(
        xml_reference(EProgram::DeltaBlast, true),
        REFERENCE_DELTA_BLAST
    );
    assert_eq!(
        xml_reference(EProgram::Blastn, false),
        REFERENCE_GAPPED_BLAST
    );
    assert_eq!(
        xml_reference(EProgram::Blastp, true),
        REFERENCE_GAPPED_BLAST
    );
    assert_eq!(
        xml_reference(EProgram::RpsBlast, false),
        REFERENCE_GAPPED_BLAST
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:117-148
// Rule R1 + D4: XmlStats::of_archive picks gapped over ungapped by presence (not validity),
// returns -1 for psiblast (Psi slots) and ungapped blastn (gapped slot = -1), and 0 for Error
// objects (zero blocks).
#[test]
fn xml_stats_of_archive_follows_rule_r1_and_d4() {
    let ungapped = (1.28, 0.46, 0.85);
    let gapped_neg = (-1.0, -1.0, -1.0);
    // Ungapped blastn archive: gapped slot holds -1 -> XML stats emit -1, not ungapped values.
    let anc_ungap = Ancillary::of_archive(ungapped, gapped_neg, 1000, false, false);
    let stats_ungap = XmlStats::of_archive(&anc_ungap, 10);
    assert_eq!(
        stats_ungap,
        XmlStats {
            hsp_len: 10,
            eff_space: 1000,
            kappa: -1.0,
            lambda: -1.0,
            entropy: -1.0,
        }
    );

    // Normal gapped blastn/blastp archive.
    let gapped = (0.267, 0.041, 0.14);
    let anc_gap = Ancillary::of_archive(ungapped, gapped, 50000, false, false);
    let stats_gap = XmlStats::of_archive(&anc_gap, 15);
    assert_eq!(
        stats_gap,
        XmlStats {
            hsp_len: 15,
            eff_space: 50000,
            kappa: 0.041,
            lambda: 0.267,
            entropy: 0.14,
        }
    );

    // Error object in non-psiblast archive: no blocks -> 0.0.
    let anc_err = Ancillary::of_archive((0.0, 0.0, 0.0), (0.0, 0.0, 0.0), 0, false, false);
    assert_eq!(
        XmlStats::of_archive(&anc_err, 0),
        XmlStats {
            hsp_len: 0,
            eff_space: 0,
            kappa: 0.0,
            lambda: 0.0,
            entropy: 0.0,
        }
    );

    // Psiblast archive: non-Psi slots are NULL -> -1.0.
    let anc_psi = Ancillary::of_archive(ungapped, gapped, 12345, true, false);
    assert_eq!(
        XmlStats::of_archive(&anc_psi, 12),
        XmlStats {
            hsp_len: 12,
            eff_space: 12345,
            kappa: -1.0,
            lambda: -1.0,
            entropy: -1.0,
        }
    );
}

#[test]
fn structured_format_predicate_covers_5_and_13_to_16() {
    for f in [5, 13, 14, 15, 16] {
        assert!(is_structured(f), "{f}");
    }
    for f in [0, 1, 2, 3, 4, 6, 7, 8, 9, 10, 11, 12, 17, 18, 20] {
        assert!(!is_structured(f), "{f}");
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:165-238
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:228-259
/// The HSP's 1-based positions (`build_xml_hsp`: `AlnMap::seq_start` / `seq_stop` plus one) are
/// `CDense_seg::GetSeqStart` / `GetSeqStop`'s: on a minus row the last / first segment's.
#[test]
fn dense_seg_start_and_stop_match_ncbi_on_mixed_strands() {
    use crate::report::serial::seqalign::Strand;
    let positions = |ds: &PairDenseg| {
        let denseg = Denseg::pair(
            [SeqKey::Query, SeqKey::Subject(0)],
            ds.stored_starts(),
            ds.lens(),
            ds.strands,
            ds.widths,
            ds.first_minus,
        );
        let mut bufs = MapBuffers::default();
        let aln = AlnMap::new_in(&denseg, &mut bufs).expect("a two-row Dense-seg");
        [0, 1].map(|row| (aln.seq_start(row) + 1, aln.seq_stop(row) + 1))
    };
    // Mixed-strand Dense-seg (`strands_mp.asn`): seg 0 has (0, 100, len 60), seg 1 has
    // (60, 160, len 60), first-segment strands are (minus, minus).
    let mut ds = PairDenseg::new(
        &[0, 100, 60, 160],
        [60, 60],
        [Strand::Minus, Strand::Minus],
        [1, 1],
    );
    ds.first_minus = true;
    assert_eq!(positions(&ds), [(61, 60), (161, 160)]);

    // Standard minus-strand blastn alignment: starts decrease on minus query, increase on plus subject.
    let mut normal_minus = PairDenseg::new(
        &[60, 100, 0, 160],
        [60, 60],
        [Strand::Minus, Strand::Plus],
        [1, 1],
    );
    normal_minus.first_minus = true;
    assert_eq!(positions(&normal_minus), [(1, 120), (101, 220)]);
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:486-488
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1115-1126
/// Once the `-subject` Bioseqs were added again (`ScopeBindings::readded`), the report's lookup of
/// a `-subject` location conflicts unless an earlier lookup kept its handle (one handle for
/// `gb|X.1|` and `emb|X.1|`); before the re-add, or for an id that they do not hold, the query
/// rule alone decides (cells `Eb`, `Ea` of WKFL3-14h).
#[test]
fn xml2_readded_subject_scope_conflicts_for_a_location_no_lookup_kept() {
    use crate::seqid::model::TextseqId;
    use crate::seqid::relation::Finds;
    let text = |version| TextseqId {
        accession: Some(b"AB000003".to_vec()),
        version,
        ..TextseqId::default()
    };
    let gb3 = ParsedSeqId::Genbank(text(Some(1)));
    let emb3 = ParsedSeqId::Embl(text(Some(1)));
    let gb1 = ParsedSeqId::Genbank(TextseqId {
        accession: Some(b"AB000001".to_vec()),
        version: Some(1),
        ..TextseqId::default()
    });
    let ids = ScopeIds::default();
    let answered = |id: &ParsedSeqId| {
        let mut kept = KeptAnswers::default();
        kept.keep(&ScopeHandle::of(id).unwrap(), &Ok(Some(Finds::One(0))));
        kept
    };
    let table = Handles::default();
    let kept = answered(&gb1);
    let readded = QueryScope::new(None, &ids, &kept, true);
    assert!(
        readded
            .query_lookup(Some((None, &gb3)), |_| true, &table)
            .conflicted
    );
    assert!(
        !readded
            .query_lookup(Some((None, &gb1)), |_| true, &table)
            .conflicted
    );
    assert!(!readded.query_lookup(None, |_| true, &table).conflicted);
    // An id that the `-subject` Bioseqs do not hold is in no copy.
    let unheld = readded.query_lookup(Some((None, &gb3)), |_| false, &table);
    assert!(!unheld.conflicted);
    let kept = answered(&gb3);
    let readded = QueryScope::new(None, &ids, &kept, true);
    assert!(
        !readded
            .query_lookup(Some((None, &emb3)), |_| true, &table)
            .conflicted
    );
    let unbound = KeptAnswers::default();
    let before = QueryScope::new(None, &ids, &unbound, false);
    assert!(
        !before
            .query_lookup(Some((None, &gb3)), |_| true, &table)
            .conflicted
    );
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:149-166
// NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2076-2087
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2376-2391
/// Line RG-F3 item WKF-L3, WKFL3-17k4 (rows `wkfl3_L1RsP_*` and `wkfl3_L2Rsgs_*`, NCBI BLAST+
/// 2.17.0 rc 0, twice): an XML2/JSON object's query Bioseq \[`lcl|"5"`, `gb|AB000021.1|`\] that an
/// earlier lookup bound to an earlier object's Bioseq \[`gb|AB000021.1|`, `lcl|"5"`\] asks its own
/// request Bioseq's ids (the query vector's first id, the results' best id), not the bound
/// Bioseq's; its best id matches no query's first id, and its result, which joins the held
/// `-subject` report of the same query id, is not refused: each result that does not join starts
/// the held report, and one of those that shows no query is.
#[test]
fn a_bound_own_query_asks_its_own_ids_and_a_joining_result_is_not_refused() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named, view::V};
    let gb = "genbank { accession \"AB000021\", version 1 }";
    let local = "local str \"5\"";
    let values: Vec<_> = [[gb, local], [local, gb]]
        .iter()
        .map(|[first, second]| {
            let text = format!(
                "Bioseq ::= {{ id {{ {first}, {second} }}, inst {{ repr raw, mol na, length 4, \
                 seq-data iupacna \"ACGT\" }} }}"
            );
            let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
            assert!(posts.is_empty(), "{posts:?}");
            value.expect("a Bioseq")
        })
        .collect();
    let [earlier, own] = [0, 1].map(|at| Bioseq::of(V::new(named::BIOSEQ, &values[at])));
    let own_queries = OwnQueries::new(vec![own], 1);
    let bound = QueryEntry::new(earlier, true);
    let ids = own_queries.seq_ids(0, &bound);
    let [own_first, own_best] = QueryEntry::request_bioseq_ids(own);
    assert!(std::ptr::eq(ids[0].unwrap(), own_first.unwrap()));
    assert!(std::ptr::eq(ids[1].unwrap(), own_best.unwrap()));
    assert_eq!(own_queries.result_id(0, &bound), own_best);
    assert_ne!(ids[0], bound.seq_ids()[0]);
    // An entry of the own Bioseq asks the same ids; one past the object's own queries, its own.
    assert_eq!(own_queries.seq_ids(0, &QueryEntry::new(own, true)), ids);
    assert_eq!(own_queries.seq_ids(1, &bound), bound.seq_ids());
    let shown = shown_of(&[ids]);
    assert_eq!(shown, [None]);
    let held = own_best;
    let refuse = |held, holds| shown_or_refused(shown.clone(), [ids[1]], holds, held).is_err();
    assert_eq!(
        shown_or_refused(shown.clone(), [ids[1]], true, held).unwrap(),
        [0]
    );
    assert!(refuse(held, false) && refuse(None, true) && refuse(ids[0], true));
    // The results' ids `gb|AB000021.1|`, `lcl|"5"`, `gb|AB000021.1|`: the first joins the held
    // report, the second starts one (its query shown), the third does not join it.
    let three = [None, Some(1), None];
    let result_ids = [ids[1], ids[0], ids[1]];
    assert!(shown_or_refused(three.to_vec(), result_ids, true, held).is_err());
    assert_eq!(
        shown_or_refused(three[..2].to_vec(), result_ids, true, held).unwrap(),
        [0, 1]
    );
}

/// An object's table that holds `id`.
fn table_of(id: &ParsedSeqId) -> Handles {
    let mut table = Handles::default();
    table.entry(id);
    table
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-939
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2117-2157, 3280-3343
/// Line RG-F3 item WKF-L3, WKFL3-17k6 (NCBI BLAST+ 2.17.0 rc 0, twice): a query data source of
/// XML2/JSON's one scope answers a single lookup from the Bioseqs that an earlier lookup touched
/// there, and only where none of those has the id from all of its Bioseqs, which the prefetch
/// reads whatever was touched. Object 2 is \[`lcl|"5"`\]; `whole_finds` is each answer without the
/// rule.
#[test]
fn a_data_source_answers_from_the_bioseqs_that_the_scope_touched_first() {
    use super::super::tabular::LoaderRun;
    use crate::report::serial::asn_types::{table::named, view::V};
    fn sources_of<'v>(
        (store, earlier): (&EarlierStore, &EarlierQueries<'v>),
        own: &[Bioseq<'v>],
        touched: TouchedBioseqs,
    ) -> ScopeSources<'v> {
        let loaders = LoaderRun::default();
        ScopeSources::new(store, earlier, (own, 1), &loaders, [], touched, None)
    }
    const G: &str = "genbank { accession \"AB000021\", version 1 }";
    const UNVERSIONED: &str = "genbank { accession \"AB000021\" }";
    const S: &str = "local str \"5\"";
    const X: &str = "local str \"6\"";
    const Y: &str = "local str \"7\"";
    let bioseq_ids: [&[&str]; 9] = [
        &[S],
        &[G],
        &[S, G],
        &[X, G],
        &[UNVERSIONED],
        &[X],
        &[X, S],
        &[Y, G],
        &[Y],
    ];
    let values = bioseq_values(&bioseq_ids);
    let bioseq = |ids: &[&str]| {
        let at = bioseq_ids.iter().position(|&held| held == ids);
        Bioseq::of(V::new(
            named::BIOSEQ,
            &values[at.expect("a Bioseq of the test")],
        ))
    };
    let first_id = |id: &str| bioseq(&[id]).ids().next().expect("its Seq-id");
    let [g, unversioned, s, x, y] = [G, UNVERSIONED, S, X, Y].map(first_id);
    let mut store = EarlierStore::default();
    assert_eq!(store.add(&[bioseq(&[S])]), 0);
    let found = found_of(&store, &[s]);
    let earlier = found.queries(&[]);
    let finds = |sources: &ScopeSources<'_>, id| {
        let [first, second] = sources.single_finds(&OwnKeys::of(id), id);
        (
            first.map(|(_, found)| found),
            second.map(|(_, found)| found),
        )
    };
    let look_up = |sources: &ScopeSources<'_>, id| {
        let found = sources.look_up(&OwnKeys::of(id), id);
        found.map(|found| matches!(found, SourceFinds::Conflict { .. }))
    };
    let whole = |sources: &ScopeSources<'_>, id| {
        sources.whole_finds(&sources.sources[2], &OwnKeys::of(id), id)
    };
    let one = |at| Some(SourcePick::One(at));
    let tied = |of: &[usize], alike| {
        Some(SourcePick::ByAddress {
            of: of.to_vec(),
            lengths_differ: false,
            alike,
        })
    };
    // Of `gb|AB000021.1|`, whose holders a query's report shows alike (their best id).
    let tie = |of: &[usize]| tied(of, true);

    // Rows `wkfl3_p02_*`: NCBI's pick of two untouched ones is by address (D108-2), until the conflict of `lcl|"5"` touched the
    // second; a question of LOSAT's own touches nothing.
    let own = [bioseq(&[G]), bioseq(&[S, G])];
    let sources = sources_of((&store, &earlier), &own, TouchedBioseqs::default());
    assert_eq!(finds(&sources, g), (tie(&[1, 2]), None));
    assert_eq!(finds(&sources, s), (one(0), one(2)));
    assert_eq!(*sources.touched.borrow(), TouchedBioseqs::default());
    assert_eq!(look_up(&sources, s), Some(true));
    assert_eq!(finds(&sources, g), (one(2), None));
    assert_eq!(whole(&sources, g), tie(&[1, 2]));
    // The next object's lookups read what this one's touched.
    let touched = sources.touched.take();
    let conflict = [((1, 0), false), ((2, 2), false)];
    assert_eq!(touched.known, conflict.into_iter().collect());
    assert!(touched.one_of.is_empty());
    let sources = sources_of((&store, &earlier), &own, touched);
    assert_eq!(finds(&sources, g), (one(2), None));
    // The prefetch reads the whole data source, and touches and binds what it takes: here one of
    // the two, which decides no later lookup that both could answer.
    let prefetched = sources.prefetch_finds(&OwnKeys::of(g), g);
    assert_eq!(prefetched, Some(QueryPick::ByAddress { alike: Some(1) }));
    assert_eq!(finds(&sources, g), (tie(&[1, 2]), None));
    assert_eq!(finds(&sources, s), (one(0), one(2)));

    // Rows `wkfl3_p05_*`: a touched Bioseq without the id changes nothing.
    let own = [bioseq(&[G]), bioseq(&[X, S]), bioseq(&[Y, G])];
    let sources = sources_of((&store, &earlier), &own, TouchedBioseqs::default());
    assert_eq!(look_up(&sources, s), Some(true));
    assert_eq!(finds(&sources, g), (tie(&[1, 3]), None));

    // Equal Bioseqs write the same bytes, whichever NCBI takes.
    let own = [bioseq(&[G]), bioseq(&[Y]), bioseq(&[G])];
    let sources = sources_of((&store, &earlier), &own, TouchedBioseqs::default());
    assert_eq!(finds(&sources, g), (one(1), None));

    // A pick by address touches one unknown Bioseq: `lcl|"7"`, which one of the two holds, still
    // finds it or the untouched other holder.
    let own = [bioseq(&[G]), bioseq(&[Y, G]), bioseq(&[Y])];
    let sources = sources_of((&store, &earlier), &own, TouchedBioseqs::default());
    assert_eq!(look_up(&sources, g), Some(false));
    assert_eq!(finds(&sources, y), (tied(&[2, 3], false), None));

    // Rows `wkfl3_p12_*`: a touched Bioseq that the id matches weakly, before an untouched one
    // that holds the id itself.
    let own = [bioseq(&[UNVERSIONED]), bioseq(&[S, G])];
    let sources = sources_of((&store, &earlier), &own, TouchedBioseqs::default());
    assert_eq!(finds(&sources, unversioned), (one(1), None));
    assert_eq!(look_up(&sources, s), Some(true));
    assert_eq!(finds(&sources, unversioned), (one(2), None));
    assert_eq!(whole(&sources, unversioned), one(1));

    // Rows `wkfl3_q05_*`: of two touched ones, the one that a lookup bound.
    let own = [bioseq(&[G]), bioseq(&[S, G]), bioseq(&[X, G])];
    let sources = sources_of((&store, &earlier), &own, TouchedBioseqs::default());
    assert_eq!(look_up(&sources, s), Some(true));
    assert_eq!(finds(&sources, g), (one(2), None));
    assert_eq!(look_up(&sources, x), Some(false));
    assert_eq!(finds(&sources, g), (one(3), None));
}

/// What the Seq-ids `ids` find in `store`, with a table of their own.
fn found_of(store: &EarlierStore, ids: &[&ParsedSeqId]) -> EarlierFound {
    let mut table = Handles::default();
    let new = table.note_new(ids.iter().copied());
    store.found(&table, new, [], None)
}

/// The values of one Bioseq for each list of Seq-ids (in the archive's text).
fn bioseq_values(ids: &[&[&str]]) -> Vec<crate::report::serial::asn_types::Value> {
    let bioseqs: Vec<_> = ids.iter().map(|&ids| (ids, "", "ACGT")).collect();
    titled_bioseq_values(&bioseqs)
}

/// The values of one Bioseq for each list of Seq-ids, its descriptors and its letters (in
/// the archive's text).
fn titled_bioseq_values(
    bioseqs: &[(&[&str], &str, &str)],
) -> Vec<crate::report::serial::asn_types::Value> {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let value = |&(ids, descr, letters): &(&[&str], &str, &str)| {
        let descr = if descr.is_empty() {
            String::new()
        } else {
            format!("descr {{ {descr} }}, ")
        };
        let text = format!(
            "Bioseq ::= {{ id {{ {} }}, {descr}inst {{ repr raw, mol na, length {}, \
             seq-data iupacna \"{letters}\" }} }}",
            ids.join(", "),
            letters.len()
        );
        let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
        assert!(posts.is_empty(), "{posts:?}");
        value.expect("a Bioseq")
    };
    bioseqs.iter().map(value).collect()
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1769-1784, 2117-2157
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1438-1489
/// Rows `wkfl3_M2_*`: `pir|AB12|` matches `gb||AB12` and `prf||AB12` of one object weakly alike,
/// so NCBI's pick is by address, not a miss: the scope binds the handle to it, and a report of
/// it is refused.
#[test]
fn a_weak_tie_of_a_later_object_is_bound_by_address_and_refused() {
    use super::super::tabular::LoaderRun;
    use crate::report::serial::asn_types::{table::named, view::V};
    let gb = "genbank { name \"AB12\" }";
    let values = bioseq_values(&[
        &[gb],
        &["prf { name \"AB12\" }"],
        &["pir { name \"AB12\" }"],
    ]);
    let [gb, prf, pir] = [0, 1, 2].map(|at| Bioseq::of(V::new(named::BIOSEQ, &values[at])));
    let id = pir.ids().next().unwrap();
    let key = ScopeHandle::of(id).unwrap();
    let store = EarlierStore::default();
    let (earlier, loaders) = (EarlierQueries::default(), LoaderRun::default());
    let own = [gb, prf];
    let touched = TouchedBioseqs::default();
    let sources = ScopeSources::new(&store, &earlier, (&own, 0), &loaders, [], touched, None);
    let (ids, mut kept) = (ScopeIds::default(), KeptAnswers::default());
    let refused = |kept: &KeptAnswers| {
        let scope = QueryScope::new(Some(&sources), &ids, kept, true);
        let table = table_of(id);
        let binds = scope.binds(&table, &[], [(None, id)]);
        let answer = binds.answer(table.read(id).handle);
        assert_eq!(answer, Some(BindAnswer::ByAddress(None)));
        scope
            .query_lookup(Some((None, id)), |_| false, &table)
            .shown()
            .is_err()
    };
    assert!(refused(&kept));
    let pick = sources.look_up(&OwnKeys::of(id), id);
    let by_address = QueryPick::ByAddress { alike: None };
    assert_eq!(pick, Some(SourceFinds::One(by_address)));
    kept.bind_query(key.clone(), by_address);
    assert!(refused(&kept));
}

// NCBI reference (598d8ae6): c++/src/objmgr/priority.cpp:155-168
/// Rows `wkfl3_eqD_*` and `wkfl3_eqE_*` (NCBI BLAST+ 2.17.0 rc 0, the same bytes under every
/// setting of the allocator): of several Bioseqs of which NCBI picks one by address, a query's
/// report is refused only where it shows them differently (its best id, title, length and
/// letters). The other Seq-ids of the one picked still decide later lookups, so the pick stays
/// open; Bioseqs that a `Hit` shows alike too are one.
#[test]
fn a_tie_is_refused_only_where_the_report_shows_the_bioseqs_differently() {
    use super::super::tabular::LoaderRun;
    use crate::report::serial::asn_types::{table::named, view::V};
    const G: &str = "genbank { accession \"AB000021\", version 1 }";
    const S: &str = "local str \"5\"";
    let title = |text: &str| format!("title \"{text}\"");
    let values = titled_bioseq_values(&[
        (&[G], &title("one"), "ACGT"),
        (&[S, G], &title("one"), "ACGT"),
        (&[S, G], &title("two"), "ACGT"),
        (&[S, G], &title("one"), "ACGA"),
        (&[G], &format!("{}, comment \"c\"", title("one")), "ACGT"),
        (&[G, S], &title("one"), "ACGT"),
    ]);
    let bioseqs: Vec<_> = (values.iter())
        .map(|value| Bioseq::of(V::new(named::BIOSEQ, value)))
        .collect();
    let id = bioseqs[0].ids().next().unwrap();
    let key = ScopeHandle::of(id).unwrap();
    let (store, earlier) = (EarlierStore::default(), EarlierQueries::default());
    let loaders = LoaderRun::default();
    // What a lookup of the id picks of the two Bioseqs, whether the report of a query is refused,
    // before the lookup and after it, and what the object's scope takes.
    let pick_of = |own: [usize; 2]| {
        let own = own.map(|at| bioseqs[at]);
        let touched = TouchedBioseqs::default();
        let sources = ScopeSources::new(&store, &earlier, (&own, 0), &loaders, [], touched, None);
        let (ids, mut kept) = (ScopeIds::default(), KeptAnswers::default());
        let reads = |kept: &KeptAnswers| {
            let scope = QueryScope::new(Some(&sources), &ids, kept, true);
            let positions = [Some(0), Some(1)];
            // Every id that the binds read is in the table.
            let mut table = table_of(id);
            for held in own.iter().flat_map(|bioseq| bioseq.ids()) {
                table.entry(held);
            }
            let binds = scope.binds(&table, &positions, [(None, id)]);
            let refused = scope
                .query_lookup(Some((None, id)), |_| false, &table)
                .shown()
                .is_err();
            // One Bioseq's query is `Bound` once a lookup bound it: no tie.
            let answer = binds.answer(table.read(id).handle);
            let tie = answer.filter(|answer| matches!(answer, BindAnswer::ByAddress(_)));
            (refused, tie)
        };
        let before = reads(&kept);
        let Some(SourceFinds::One(pick)) = sources.look_up(&OwnKeys::of(id), id) else {
            panic!("one data source finds the id");
        };
        kept.bind_query(key.clone(), pick);
        assert_eq!(before, reads(&kept));
        (pick, before)
    };
    let tie = |alike: Option<usize>| (alike.is_none(), Some(BindAnswer::ByAddress(alike)));
    let by_address = |alike| (QueryPick::ByAddress { alike }, tie(alike));
    // Other Seq-ids alone, in either order: the report shows the same.
    assert_eq!(pick_of([0, 1]), by_address(Some(0)));
    assert_eq!(pick_of([1, 0]), by_address(Some(0)));
    assert_eq!(pick_of([1, 5]), by_address(Some(0)));
    // The title; the letters.
    assert_eq!(pick_of([0, 2]), by_address(None));
    assert_eq!(pick_of([1, 3]), by_address(None));
    // A descriptor that no report shows.
    assert_eq!(pick_of([0, 4]), (QueryPick::One(0), (false, None)));
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1437-1468
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-939
/// WKFL3-17k10 (probe cells `Z1`, `Z3`, `Z4` and `Z5`, NCBI BLAST+ 2.17.0 rc 0 under five settings
/// of the allocator): the candidates of a pick by address are the Bioseqs that hold a handle at
/// which NCBI's walk may end, not those of another handle that the id matches, and all of them.
#[test]
fn a_tie_is_among_the_holders_of_the_handles_that_the_walk_ends_at() {
    use super::super::tabular::LoaderRun;
    use crate::report::serial::asn_types::{table::named, view::V};
    const X: &str = "local str \"6\"";
    const Y: &str = "local str \"7\"";
    const G1: &str = "genbank { accession \"AB000021\", version 1 }";
    const G2: &str = "genbank { accession \"AB000021\", version 2 }";
    const V0: &str = "genbank { accession \"AB000021\" }";
    const V0_NAMED: &str = "genbank { name \"NAMEX\", accession \"AB000021\" }";
    const PIR: &str = "pir { accession \"AB12\" }";
    const PIR_NAMED: &str = "pir { name \"NAMEP\", accession \"AB12\" }";
    const GB_NAME: &str = "genbank { name \"AB12\" }";
    let (store, earlier) = (EarlierStore::default(), EarlierQueries::default());
    let loaders = LoaderRun::default();
    // The positions of the Bioseqs that a lookup of `asked` in the data source of the Bioseqs of
    // the Seq-ids `one` and `other` may take, where the scope touched `touched` of them.
    let among = |asked: &str, one: &[&str], other: &[&str], touched: &[(usize, bool)]| {
        let values = bioseq_values(&[one, other, &[asked]]);
        let [one, other, asked] =
            [0, 1, 2].map(|at| Bioseq::of(V::new(named::BIOSEQ, &values[at])));
        let own = [one, other];
        let id = asked.ids().next().expect("its Seq-id");
        let untouched = TouchedBioseqs::default();
        let sources = ScopeSources::new(&store, &earlier, (&own, 0), &loaders, [], untouched, None);
        let source = sources.sources.last().expect("the object's data source");
        match sources.touched_finds(source, touched.to_vec(), &OwnKeys::of(id), id) {
            None => Vec::new(),
            Some(SourcePick::One(at)) => vec![at],
            Some(SourcePick::ByAddress { of, .. }) => of,
        }
    };
    // `Z1`, reversed, and `Z3`: the best handle is one Bioseq's alone.
    assert_eq!(among(V0, &[X, G1, G2], &[Y, G1], &[]), [0]);
    assert_eq!(among(V0, &[Y, G1], &[X, G1, G2], &[]), [1]);
    assert_eq!(among(V0_NAMED, &[X, G1, V0], &[Y, V0], &[]), [0]);
    // `Z5`: one handle of both.
    assert_eq!(among(V0, &[X, G1], &[Y, G1], &[]), [0, 1]);
    // `Z4`, in either order: the walk may end at a name that both hold.
    assert_eq!(
        among(PIR, &[X, PIR_NAMED, GB_NAME], &[Y, GB_NAME], &[]),
        [0, 1]
    );
    assert_eq!(
        among(PIR, &[Y, GB_NAME], &[X, PIR_NAMED, GB_NAME], &[]),
        [0, 1]
    );
    // Of touched Bioseqs, a bound one goes before the others that hold the same handle, not
    // before one that holds another handle at which the walk may end.
    let touched = [(0, false), (1, true)];
    assert_eq!(among(V0, &[X, G1], &[Y, G1], &touched), [1]);
    assert_eq!(among(PIR, &[X, PIR_NAMED], &[Y, GB_NAME], &touched), [0, 1]);
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3330
/// Rows `wkfl3_ds7_*` (NCBI BLAST+ 2.17.0 rc 0, twice): XML2/JSON's one scope looks up a handle
/// again after a lookup that found nothing, and keeps the first Bioseq found.
#[test]
fn a_lookup_that_found_nothing_leaves_its_handle_unresolved() {
    use crate::seqid::relation::Finds;
    let id = ParsedSeqId::Local(crate::seqid::model::ObjectId::Str(b"5".to_vec()));
    let key = ScopeHandle::of(&id).unwrap();
    let mut kept = KeptAnswers::default();
    kept.keep(&key, &Ok(None));
    assert!(!kept.contains(&key) && kept.is_empty());
    kept.keep(&key, &Ok(Some(Finds::One(2))));
    kept.keep(&key, &Ok(Some(Finds::One(1))));
    kept.bind_query(key.clone(), QueryPick::One(0));
    assert_eq!((kept.subject(&key), kept.query(&key)), (Some(2), None));
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1769-1784, 3280-3330
/// Rows `wkfl3_ds1_*` to `wkfl3_ds4_*` (NCBI BLAST+ 2.17.0 rc 0, twice): a Seq-id that a
/// `-subject` Bioseq answered first stays that Bioseq's in XML2/JSON's one scope. The query
/// Bioseqs of two later objects that hold it make no conflict, and none of them answers it.
#[test]
fn a_seq_id_that_a_subject_answered_finds_no_later_query() {
    use super::super::tabular::LoaderRun;
    use crate::report::serial::asn_types::{table::named, view::V};
    use crate::seqid::relation::Finds;
    let values = bioseq_values(&[&["local str \"5\""]]);
    let query = Bioseq::of(V::new(named::BIOSEQ, &values[0]));
    let id = query.ids().next().unwrap();
    let key = ScopeHandle::of(id).unwrap();
    let mut store = EarlierStore::default();
    store.add(&[query]);
    let found = found_of(&store, &[id]);
    let loaders = LoaderRun::default();
    let sources = ScopeSources::new(
        &store,
        &found.queries(&[]),
        (&[query], 1),
        &loaders,
        [],
        TouchedBioseqs::default(),
        None,
    );
    let ids = ScopeIds::default();
    let binds = |kept: &KeptAnswers| {
        let scope = QueryScope::new(Some(&sources), &ids, kept, true);
        let table = table_of(id);
        let binds = scope.binds(&table, &[Some(0)], [(None, id)]);
        let conflicted = scope
            .query_lookup(Some((None, id)), |_| false, &table)
            .conflicted;
        (conflicted, binds.answer(table.read(id).handle))
    };
    let mut kept = KeptAnswers::default();
    let conflict = BindAnswer::Conflict {
        at: 0,
        by_address: false,
    };
    assert_eq!(binds(&kept), (true, Some(conflict)));
    kept.keep(&key, &Ok(Some(Finds::One(0))));
    assert_eq!(binds(&kept), (false, Some(BindAnswer::Elsewhere)));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1657-1706
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:478-488
/// Rows `wkfl3_e1_*` to `wkfl3_e6_*` (NCBI BLAST+ 2.17.0 rc 0, twice): an Error object adds the
/// query Bioseqs of the object before it once more, so a single lookup of their Seq-ids
/// conflicts; no value is copied, and object 1's (rows `wkfl3_e4_*`) are not added again.
#[test]
fn an_error_object_adds_the_queries_of_the_object_before_it_again() {
    use super::super::tabular::LoaderRun;
    use crate::report::serial::asn_types::{table::named, view::V};
    let values = bioseq_values(&[&["local str \"5\""], &["local str \"6\""]]);
    let [five, six] = [0, 1].map(|at| Bioseq::of(V::new(named::BIOSEQ, &values[at])));
    let [id5, id6] = [five, six].map(|bioseq| bioseq.ids().next().unwrap());
    let look_up = |store: &EarlierStore, id: &ParsedSeqId| {
        let found = found_of(store, &[id]);
        let loaders = LoaderRun::default();
        let own = (&[][..], store.len());
        let touched = TouchedBioseqs::default();
        let earlier = found.queries(&[]);
        let sources = ScopeSources::new(store, &earlier, own, &loaders, [], touched, None);
        match sources.look_up(&OwnKeys::of(id), id).unwrap() {
            SourceFinds::One(QueryPick::One(at)) => (at, false),
            SourceFinds::Conflict {
                first,
                by_address: false,
            } => (first, true),
            found => panic!("{found:?}"),
        }
    };
    let mut store = EarlierStore::default();
    store.readd();
    assert!(store.starts.is_empty());
    store.add(&[five]);
    store.add(&[six]);
    assert_eq!(look_up(&store, id6), (1, false));
    store.readd();
    assert_eq!(look_up(&store, id6), (1, true));
    assert_eq!(look_up(&store, id5), (0, false));
    assert_eq!(store.values.len(), 2);
    // An object without query Bioseqs leaves nothing to add again.
    store.add(&[]);
    store.readd();
    assert_eq!(store.starts, [0, 1, 1]);
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2935-2969
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1473-1486, 1629-1635
/// Review 9 M-1, cells `c4a` and `c1a` (NCBI BLAST+ 2.17.0 rc 0; the length changes with the
/// heap's settings): of an id that two objects hold, the `catch` shows the length that the whole
/// first data source gives, here by address, not that of the Bioseq that a lookup touched there.
#[test]
fn the_length_of_a_conflict_is_the_whole_first_data_sources() {
    use super::super::tabular::LoaderRun;
    use crate::report::serial::asn_types::{table::named, view::V};
    let [v, w, x] = ["local str \"V\"", "local str \"W\"", "local str \"X\""];
    let values = titled_bioseq_values(&[
        (&[w, x], "", "ACGT"),
        (&[v, x], "", "ACGTACGT"),
        (&[x], "", "ACGT"),
    ]);
    let [a, b, own] = [0, 1, 2].map(|at| Bioseq::of(V::new(named::BIOSEQ, &values[at])));
    let [id_v, id_x] = [b, own].map(|bioseq| bioseq.ids().next().unwrap());
    let mut store = EarlierStore::default();
    store.add(&[a, b]);
    let found = found_of(&store, &[id_v, id_x]);
    let (earlier, loaders) = (found.queries(&[]), LoaderRun::default());
    let (own, touched) = ([own], TouchedBioseqs::default());
    let sources = ScopeSources::new(&store, &earlier, (&own, 2), &loaders, [], touched, None);
    let touching = sources.look_up(&OwnKeys::of(id_v), id_v);
    assert_eq!(touching, Some(SourceFinds::One(QueryPick::One(1))));
    let keys = OwnKeys::of(id_x);
    let [first, _] = sources.single_finds(&keys, id_x);
    assert_eq!(first, Some((1, SourcePick::One(1))));
    let conflict = SourceFinds::Conflict {
        first: 0,
        by_address: true,
    };
    assert_eq!(sources.later_finds(&keys, id_x), Some(conflict));
    let (ids, kept) = (ScopeIds::default(), KeptAnswers::default());
    let scope = QueryScope::new(Some(&sources), &ids, &kept, true);
    let table = table_of(id_x);
    assert!(scope
        .query_lookup(Some((None, id_x)), |_| false, &table)
        .shown()
        .is_err());
    assert!(
        scope
            .query_lookup(Some((None, id_x)), |_| true, &table)
            .conflicted
    );
    // The object's scope reads both facts of the one handle: the conflict and the pick by address.
    let binds = scope.binds(&table, &[Some(0), Some(1)], [(None, id_x)]);
    let conflict = BindAnswer::Conflict {
        at: 0,
        by_address: true,
    };
    assert_eq!(binds.answer(table.read(id_x).handle), Some(conflict));
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1438-1489
/// Two handles that share an own key keep an answer each (`Handles`; rows `wkfl3_K1IIS_15p0`,
/// `wkfl3_K2ISS_15` and `wkfl3_K3IIS_15`, NCBI BLAST+ 2.17.0 rc 0, twice): a local `id 5` and
/// `str "5"`, and `gb|X.1|` and `gb|X.1|NAME`.
#[test]
fn two_handles_of_one_own_key_keep_two_answers() {
    use crate::report::serial::asn_types::{table::named, view::V};
    let pairs = [
        ["local id 5", "local str \"5\""],
        [
            "genbank { accession \"AB000021\", version 1 }",
            "genbank { name \"NAME\", accession \"AB000021\", version 1 }",
        ],
    ];
    for [one, other] in pairs {
        let values = bioseq_values(&[&[one, other]]);
        let bioseq = Bioseq::of(V::new(named::BIOSEQ, &values[0]));
        let mut table = Handles::default();
        let entries: Vec<_> = bioseq.ids().map(|id| table.entry(id)).collect();
        assert_eq!(entries[0].own.keys(), entries[1].own.keys());
        let [first, second] = [0, 1].map(|at| entries[at].handle);
        let mut binds = QueryBinds::default();
        binds.bind(first.unwrap(), BindAnswer::Bound(3));
        let answers = |binds: &QueryBinds| [first, second].map(|handle| binds.answer(handle));
        assert_eq!(answers(&binds), [Some(BindAnswer::Bound(3)), None]);
        binds.bind(second.unwrap(), BindAnswer::Elsewhere);
        let both = [BindAnswer::Bound(3), BindAnswer::Elsewhere].map(Some);
        assert_eq!(answers(&binds), both);
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1437-1468
/// The Bioseqs of a data source that a lookup of a Seq-id can find are those with one of its keys,
/// own or weak, each once and in order (`SourceBioseqs::holders`).
#[test]
fn the_holders_of_a_contested_id_are_every_bioseq_with_a_key_of_it() {
    use crate::report::serial::asn_types::{table::named, view::V};
    const G: &str = "genbank { accession \"AB000021\", version 1 }";
    const UNVERSIONED: &str = "genbank { accession \"AB000021\" }";
    const S: &str = "local str \"5\"";
    let values = bioseq_values(&[&[S, G], &[G], &[S], &[UNVERSIONED], &["local str \"6\""]]);
    let bioseqs: Vec<_> = (values.iter())
        .map(|value| Bioseq::of(V::new(named::BIOSEQ, value)))
        .collect();
    let mut source = SourceBioseqs::default();
    for (at, &bioseq) in (10..).zip(&bioseqs[..3]) {
        source.add(at, bioseq);
    }
    let holders = |at: usize| {
        let id = bioseqs[at].ids().next().unwrap();
        source.holders(&OwnKeys::of(id), id)
    };
    assert_eq!(holders(1), [0, 1]);
    assert_eq!(holders(2), [0, 2]);
    // By a weak match.
    assert_eq!(holders(3), [0, 1]);
    assert!(holders(4).is_empty());
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:206-216, 1115-1126, 2117-2157
/// Review 9 M-9, cells `m9a` and `f_l82_142_min` (NCBI BLAST+ 2.17.0 rc 0, twice): the lookup of
/// a held report's `-subject` location asks the later objects' query Bioseqs before the two
/// copies of the `-subject` Bioseqs, and reads what the scope bound its handle to.
#[test]
fn a_held_location_is_looked_up_as_any_seq_id_at_its_flush() {
    use super::super::tabular::LoaderRun;
    use crate::report::serial::asn_types::{table::named, view::V};
    use crate::seqid::relation::Finds;
    let [w, x, y] = ["local str \"W\"", "local str \"X\"", "local str \"Y\""];
    let values = bioseq_values(&[&[w, x], &[x], &[y]]);
    let [own, id_x, id_y] = [0, 1, 2].map(|at| Bioseq::of(V::new(named::BIOSEQ, &values[at])));
    let [id_x, id_y] = [id_x, id_y].map(|bioseq| bioseq.ids().next().unwrap());
    let store = EarlierStore::default();
    let (earlier, loaders) = (EarlierQueries::default(), LoaderRun::default());
    let (own, touched) = ([own], TouchedBioseqs::default());
    let sources = ScopeSources::new(&store, &earlier, (&own, 0), &loaders, [], touched, None);
    let (ids, mut bindings) = (ScopeIds::default(), ScopeBindings::default());
    let (unbound, table) = (KeptAnswers::default(), Handles::default());
    let scope = QueryScope::new(Some(&sources), &ids, &unbound, true);
    assert!(
        !scope
            .query_lookup(Some((None, id_x)), |_| true, &table)
            .conflicted
    );
    assert!(
        scope
            .query_lookup(Some((None, id_y)), |_| true, &table)
            .conflicted
    );
    assert_eq!(scope.answer((None, id_y), &table), None);
    let binds = ScopeBindings::single_binds([(None, id_x), (None, id_y)], &scope, &table);
    bindings.bind(binds);
    let key = ScopeHandle::of(id_y).unwrap();
    bindings.answers.keep(&key, &Ok(Some(Finds::One(1))));
    let scope = QueryScope::new(Some(&sources), &ids, &bindings.answers, true);
    let bound = FlushedQuery::Query(SourceFinds::One(QueryPick::One(0)));
    assert_eq!(scope.answer((None, id_x), &table), Some(bound));
    assert_eq!(
        scope.answer((None, id_y), &table),
        Some(FlushedQuery::Subject(Some(1)))
    );
    assert!(
        !scope
            .query_lookup(Some((None, id_y)), |_| true, &table)
            .conflicted
    );
}

/// XML2/JSON's one scope over the objects 2..N of a document, as `Document::object` makes it.
/// `whole`: without verdicts, every query Bioseq found in the data sources and each lookup made.
#[derive(Default)]
struct ObjectScopes {
    store: EarlierStore,
    bindings: ScopeBindings,
    whole: bool,
}

impl ObjectScopes {
    /// The verdict on each of `ids`, and what the scope gives it, once an object of the query
    /// Bioseqs `own` looked them up in that order.
    fn object(
        &mut self,
        own: &[Bioseq<'_>],
        ids: &[&ParsedSeqId],
    ) -> Vec<(Holder, Option<FlushedQuery>)> {
        let ObjectScopes {
            store,
            bindings,
            whole,
        } = self;
        let loaders = super::super::tabular::LoaderRun::default();
        let located = ScopeIds::default();
        let mut table = Handles::default();
        let new = table.note_new(ids.iter().copied());
        let own = OwnQueries::new(own.to_vec(), store.len());
        store.index_own(&own.bioseqs);
        let mut found = store.found(&table, new.iter().copied(), [], None);
        let holders = std::mem::take(&mut found.holders);
        let earlier = found.queries(&[]);
        let of_own = (&own.bioseqs[..], own.base);
        let sources = if *whole {
            let touched = std::mem::take(&mut bindings.touched);
            ScopeSources::new(store, &earlier, of_own, &loaders, [], touched, None)
        } else {
            let new = new.iter().copied();
            let kept = (&bindings.answers, &located);
            let holders = holders.decide(store, &table, new, (&earlier, Some(&own)), kept);
            bindings.sources(store, (&earlier, holders), of_own, (&loaders, None), [])
        };
        let scope = QueryScope::new(Some(&sources), &located, &bindings.answers, true);
        let asked = ids.iter().map(|&id| (None, id));
        let binds = ScopeBindings::single_binds(asked, &scope, &table);
        bindings.bind(binds);
        let scope = QueryScope::new(Some(&sources), &located, &bindings.answers, true);
        let answers = (ids.iter())
            .map(|&id| {
                (
                    scope.holder(None, id, &table),
                    scope.answer((None, id), &table),
                )
            })
            .collect();
        bindings.touched = sources.touched.take();
        store.add(&own.bioseqs);
        answers
    }

    /// [`Self::object`] of an Error object, which adds the queries of the object before it again.
    fn error_object(&mut self, ids: &[&ParsedSeqId]) -> Vec<(Holder, Option<FlushedQuery>)> {
        self.store.readd();
        self.object(&[], ids)
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1769-1784, 2117-2157
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-939
/// The verdicts on the handles ([`Holders`]) and what is moved late to the scope's history
/// ([`ScopeBindings::carry_over`]) give each lookup NCBI's answer: a resolved handle stays, a
/// data source answers from its touched Bioseqs first (a bound one before the others), and two
/// data sources conflict.
#[test]
fn a_sole_holder_decides_a_lookup_and_its_history_is_kept_for_the_objects_after_it() {
    use crate::report::serial::asn_types::{table::named, view::V};
    const S: &str = "local str \"5\"";
    const X: &str = "local str \"6\"";
    const N5: &str = "local id 5";
    const G: &str = "genbank { accession \"AB000021\", version 1 }";
    const EMBL: &str = "embl { accession \"AB000021\", version 1 }";
    const G2: &str = "genbank { accession \"AB000021\", version 2 }";
    const V0: &str = "genbank { accession \"AB000021\" }";
    const GIIM: &str = "giim { id 5 }";
    let bioseq_ids: [&[&str]; 14] = [
        &[S],
        &[X],
        &[N5],
        &[G],
        &[EMBL],
        &[G2],
        &[V0],
        &[GIIM],
        &[S, G],
        &[X, G],
        &[X, S],
        &[G, S],
        &[GIIM, S],
        &[S, G2],
    ];
    let values = bioseq_values(&bioseq_ids);
    let bioseq = |ids: &[&str]| {
        let at = bioseq_ids.iter().position(|&held| held == ids);
        Bioseq::of(V::new(
            named::BIOSEQ,
            &values[at.expect("a Bioseq of the test")],
        ))
    };
    let first_id = |id: &str| bioseq(&[id]).ids().next().expect("its Seq-id");
    let [s, x, g, embl, v0, giim] = [S, X, G, EMBL, V0, GIIM].map(first_id);
    let one = |at| Some(FlushedQuery::Query(SourceFinds::One(QueryPick::One(at))));
    let conflict = |first| {
        let by_address = false;
        Some(FlushedQuery::Query(SourceFinds::Conflict {
            first,
            by_address,
        }))
    };
    let sole = |at, slot| Holder::Sole { at, slot };
    let known = |doc: &ObjectScopes, of: &[((usize, usize), bool)]| {
        assert_eq!(doc.bindings.touched.known, of.iter().copied().collect());
    };

    // A sole holder's lookup is one bit; the next object, which several can answer, reads it as
    // the first data source's bound Bioseq. `gb|AB000021.1|`, never asked before, conflicts.
    let mut doc = ObjectScopes::default();
    let answers = doc.object(&[bioseq(&[S, G])], &[s, x]);
    assert_eq!(answers, [(sole(0, 0), one(0)), (Holder::None, None)]);
    assert!(doc.bindings.answers.is_empty());
    known(&doc, &[]);
    let answers = doc.object(&[bioseq(&[G])], &[g]);
    assert_eq!(answers, [(Holder::Several, conflict(0))]);
    known(&doc, &[((1, 0), true), ((2, 1), false)]);
    assert!(doc.bindings.answers.contains(&ScopeHandle::of(s).unwrap()));

    // The handle asked before stays bound to its Bioseq; not asked before, it conflicts.
    for (asked, answer) in [(&[s][..], one(1)), (&[][..], conflict(1))] {
        let mut doc = ObjectScopes::default();
        doc.object(&[bioseq(&[X]), bioseq(&[X, S])], asked);
        let answers = doc.object(&[bioseq(&[S])], &[s]);
        assert_eq!(answers, [(Holder::Several, answer)]);
    }

    // Of two touched Bioseqs, the one that a sole lookup bound: `lcl|"6"` only conflicts.
    let mut doc = ObjectScopes::default();
    doc.object(&[bioseq(&[S, G]), bioseq(&[X, G])], &[s]);
    let answers = doc.object(&[bioseq(&[X])], &[x, g]);
    assert_eq!(
        answers,
        [(Holder::Several, conflict(1)), (Holder::Several, one(0))]
    );

    // A lookup that several can answer prefers the touched Bioseq, so the other handles of its
    // holders are no sole one's: of a holder of the handle itself, and of a weak match, where
    // the untouched Bioseqs would give the later version.
    let mut doc = ObjectScopes::default();
    let answers = doc.object(&[bioseq(&[S, G]), bioseq(&[X, G])], &[s, g]);
    assert_eq!(
        answers,
        [(Holder::Several, one(0)), (Holder::Several, one(0))]
    );
    let own = [bioseq(&[S, G]), bioseq(&[G2])];
    let answers = ObjectScopes::default().object(&own, &[s, v0]);
    assert_eq!(
        answers,
        [(Holder::Several, one(0)), (Holder::Several, one(0))]
    );
    let answers = ObjectScopes::default().object(&own, &[v0]);
    assert_eq!(answers, [(Holder::Several, one(1))]);

    // An Error object adds the object's Bioseqs again: a handle looked up before stays bound.
    let mut doc = ObjectScopes::default();
    doc.object(&[bioseq(&[S]), bioseq(&[X])], &[s]);
    let answers = doc.error_object(&[s, x]);
    assert_eq!(
        answers,
        [(Holder::Several, one(0)), (Holder::Several, conflict(1))]
    );

    // C1: a packed GenBank and EMBL accession are one handle, whichever Seq-id the Bioseq has.
    // `lcl|"5"` and `lcl|5` are two: a Bioseq that has only the other is no sole holder.
    let answers = ObjectScopes::default().object(&[bioseq(&[G])], &[embl]);
    assert_eq!(answers, [(sole(0, 0), one(0))]);
    let answers = ObjectScopes::default().object(&[bioseq(&[N5])], &[s]);
    assert_eq!(answers[0].0, Holder::Several);
    // The verdict is that of all the Seq-ids of a handle.
    let mut holders = Holders::default();
    holders.note(Some(1), &[3, 3]);
    assert_eq!(holders.of_handle(1), sole(3, 0));
    assert_eq!(holders.of_handle(0), Holder::Undecided);
    holders.note(Some(1), &[]);
    assert_eq!(holders.of_handle(1), Holder::Several);
    assert_eq!(holders.contested, [3]);

    // C2: a `giim` id has no handle: each lookup asks the data sources, which hold its Bioseq.
    let answers = ObjectScopes::default().object(&[bioseq(&[GIIM, S])], &[giim, s]);
    assert_eq!(
        answers,
        [(Holder::Undecided, one(0)), (Holder::Several, one(0))]
    );

    // Every document of two objects of these Bioseqs, against the lookups made one by one.
    let pool: Vec<_> = [&[S][..], &[G], &[V0], &[S, G], &[X, G], &[S, G2]]
        .map(bioseq)
        .into();
    let ids = [s, g, v0, x];
    for one in &pool {
        for other in &pool {
            for later in &pool {
                for asked in ids.iter().flat_map(|&a| ids.map(|b| [a, b])) {
                    let answers = |whole: bool| {
                        let mut doc = ObjectScopes {
                            whole,
                            ..Default::default()
                        };
                        let first = doc.object(&[*one, *other], &asked);
                        let rest = doc.object(&[*later], &[g, s, v0, x]);
                        let answers = first.into_iter().chain(rest);
                        answers.map(|(_, answer)| answer).collect::<Vec<_>>()
                    };
                    assert_eq!(answers(false), answers(true), "{asked:?}");
                }
            }
        }
    }
}

/// A query's summary keeps the results' query id only where it is another id than its best id:
/// an id equal to the best id in every field (a location's id, a separate object) keeps no copy
/// and reads as that id; an id that differs in any field (here only the version) is kept.
#[test]
fn stale_query_keeps_the_results_id_only_where_it_differs_from_the_best_id() {
    use crate::seqid::model::TextseqId;
    let gb = |version| {
        ParsedSeqId::Genbank(TextseqId {
            accession: Some(b"AB000011".to_vec()),
            version,
            ..TextseqId::default()
        })
    };
    let identity = |seq_id| (Vec::new(), Vec::new(), Vec::new(), seq_id);
    let best = gb(Some(1));
    let equal = gb(Some(1));
    let other = gb(None);
    for result in [&best, &equal] {
        let query = StaleQuery::new(identity(Some(&best)), 1, Some(result), None, false);
        assert!(query.result_id.is_none());
        assert_eq!(query.result_id(), Some(&equal));
    }
    let query = StaleQuery::new(identity(Some(&best)), 1, Some(&other), None, false);
    assert_eq!(query.result_id.as_deref(), Some(&other));
    assert_eq!(query.result_id(), Some(&other));
    let query = StaleQuery::new(identity(None), 1, Some(&other), None, false);
    assert_eq!(query.result_id(), Some(&other));
    let query = StaleQuery::new(identity(Some(&best)), 1, None, None, false);
    assert_eq!(query.result_id(), Some(&best));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:209-259
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:197-247
/// An archive's HSP whose subject row starts past 2^31 or 2^32 (`build_xml_hsp`, outfmt 5 and
/// 13-16): `Hsp_hit-from` / `Hsp_hit-to` are its true 1-based positions, the minus subject's
/// swapped (line RG-D2 item ls, Owner 2026-11-30 Q-LS-OUT=A), and the subject's letters are those
/// of its positions (the minus strand's for a reversed Dense-seg, whose query row is plus); the
/// query's row, ending past 2^31, keeps NCBI's `TSeqPos` in an `int` (`Hsp_query-to` wraps
/// negative).
#[test]
fn hit_positions_past_int4_are_their_values() {
    use crate::report::serial::seqalign::Strand;
    use crate::report::tabular_seqalign::{RowLetters, RowSequence, RowSource};
    const QUERY: &[u8] = b"ACGTTGCAACGT";
    const SUBJECT: &[u8] = b"ACGTAGCAACGT";
    let q0: u64 = (1 << 31) - 6;
    let codes = GeneticCodes::new(1, 0);
    let scores = HspScores {
        score: 20,
        bit_score: 24.5,
        evalue: 1e-3,
        alignment_identities: 11,
    };
    for s0 in [1u64 << 31, (1 << 32) - 12, (1 << 32) + 5, (1 << 33) + 5] {
        for first_minus in [false, true] {
            let strands = if first_minus {
                [Strand::Minus, Strand::Plus]
            } else {
                [Strand::Plus, Strand::Plus]
            };
            let mut ds =
                PairDenseg::new(&[q0 as SubjectPos, s0 as SubjectPos], [12], strands, [1, 1]);
            ds.first_minus = first_minus;
            let denseg = Denseg::pair(
                [SeqKey::Query, SeqKey::Subject(0)],
                ds.stored_starts(),
                ds.lens(),
                ds.strands,
                ds.widths,
                ds.first_minus,
            );
            let mut bufs = MapBuffers::default();
            let aln = AlnMap::new_in(&denseg, &mut bufs).expect("a two-row Dense-seg");
            let letters = RowLetters {
                query: RowSequence {
                    letters: RowSource::Held(QUERY, q0),
                    size: q0 + 12,
                    protein: false,
                    gap_letters: false,
                },
                subject: RowSequence {
                    letters: RowSource::Held(SUBJECT, s0),
                    size: s0 + 12,
                    protein: false,
                    gap_letters: false,
                },
                codes: codes.display_for_widths(ds.widths),
            };
            let mut data = HitData::default();
            let rows = [0, 1].map(|row| {
                let start = data.rows.len();
                aln.aln_letters_into(row, &letters, &mut data.rows)
                    .expect("the row's letters");
                start..data.rows.len()
            });
            let hsp = build_xml_hsp(&ds, &aln, None, scores, true, rows, Some(&mut data.ops))
                .expect("an HSP");
            let (first, last) = ((s0 + 1) as SubjectPos, (s0 + 12) as SubjectPos);
            let expected = if first_minus {
                (last, first, -1)
            } else {
                (first, last, 1)
            };
            assert_eq!((hsp.hit_from, hsp.hit_to, hsp.hit_frame), expected, "{s0}");
            // The query's 1-based stop 2^31 + 6 is NCBI's `int` of it.
            assert_eq!(
                (hsp.query_from, hsp.query_to, hsp.query_first),
                (2_147_483_643, -2_147_483_642, 2_147_483_642),
                "{s0}"
            );
            assert_eq!((hsp.query_frame, data.ops.len()), (1, 1), "{s0}");
            let xml = hsp.as_xml_hsp(&data);
            assert_eq!(xml.qrow, QUERY, "{s0}");
            // SUBJECT's reverse complement on the minus strand.
            let srow: &[u8] = if first_minus {
                b"ACGTTGCTACGT"
            } else {
                SUBJECT
            };
            assert_eq!(xml.srow, srow, "{s0}");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:410-412
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:433-435
/// No mask position lies in a query row (`query_row_holds_no_position`, `XmlHsp::query_step` 0)
/// whose `GetSeqStart` is past its `GetSeqStop` as NCBI's `TSignedSeqPos`: a row that ends at
/// 2^31 or past it (its stop as an `int` is negative; at 2^32 or more, below its start) and a row
/// whose segments run from its high end without a minus strand. A row that ends at 2^31 - 1
/// holds its positions.
#[test]
fn a_query_row_ending_at_2_31_or_past_holds_no_position() {
    use crate::report::serial::seqalign::Strand;
    // The query row's `GetSeqStop` and whether it holds no position.
    let holds_none = |starts: &[SubjectPos], lens: &[u32], query_width: u32| {
        let ds = PairDenseg::new(
            starts,
            lens.iter().copied(),
            [Strand::Plus; 2],
            [query_width, 1],
        );
        let denseg = Denseg::pair(
            [SeqKey::Query, SeqKey::Subject(0)],
            ds.stored_starts(),
            ds.lens(),
            ds.strands,
            ds.widths,
            ds.first_minus,
        );
        let mut bufs = MapBuffers::default();
        let aln = AlnMap::new_in(&denseg, &mut bufs).expect("a two-row Dense-seg");
        (aln.seq_stop(0), query_row_holds_no_position(&aln))
    };
    let edge: SubjectPos = 1 << 31;
    assert_eq!(
        holds_none(&[edge - 12, 0], &[12], 1),
        ((1 << 31) - 1, false)
    );
    // NCBI's `int` of the stop 2^31 is -2^31.
    assert_eq!(holds_none(&[edge - 12, 0], &[13], 1), (1 << 31, true));
    // A row of codons from 2^31 - 1 whose stop is 2^32 + 2^30 - 2: NCBI's `TSeqPos` of it,
    // 2^30 - 2, is below the start.
    assert_eq!(
        holds_none(&[edge - 1, 0], &[1 << 30], 3),
        ((1 << 32) + (1 << 30) - 2, true)
    );
    // Segments from the high end on the plus strand: it starts at 100 and stops at 14.
    assert_eq!(holds_none(&[100, 0, 10, 5], &[5, 5], 1), (14, true));
}

// A made HSP (`OwnedHsp`, one per HSP of a query's `HitData`) keeps dev's 120 bytes with its
// 64-bit subject range: its frames, -3 to 3, take a byte each (120 bytes at dev 3ad3acff8f, whose
// HSP holds its rows and edit operations as ranges of its `HitData`; 112 at dev 12dceeba79).
#[test]
fn an_owned_hsp_keeps_dev_size_with_its_wide_range() {
    if cfg!(target_pointer_width = "64") {
        assert_eq!(std::mem::size_of::<OwnedHsp>(), 120);
    }
    let mut hsp = OwnedHsp::unaligned(HspScores {
        score: 1,
        bit_score: 2.0,
        evalue: 0.5,
        alignment_identities: 4,
    });
    (hsp.hit_from, hsp.hit_to) = ((1 << 33) + 1, (1 << 32) + 15);
    (hsp.query_frame, hsp.hit_frame) = (-3, 3);
    let data = HitData::default();
    let xml = hsp.as_xml_hsp(&data);
    assert_eq!((xml.hit_from, xml.hit_to), ((1 << 33) + 1, (1 << 32) + 15));
    assert_eq!((xml.query_frame, xml.hit_frame), (-3, 3));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:85-97, 254-268
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:247-259
/// A translated HSP's frames come from each nucleotide row's strand, positions and the length
/// the HSP read (a minus-strand frame from the length: the query's NCBI `int`, a subject's true
/// length); only a nucleotide row's frame is set; a query row of codons walks its residues from
/// its lower position on the plus strand and from its higher one on the minus strand.
#[test]
fn translated_hsp_frames_follow_strand_length_and_query_width() {
    use crate::report::serial::seqalign::Strand;
    let hsp = |query: (i32, i32), hit: (SubjectPos, SubjectPos)| {
        let mut hsp = OwnedHsp::unaligned(HspScores {
            score: 50,
            bit_score: 23.5,
            evalue: 1e-3,
            alignment_identities: 7,
        });
        (hsp.query_from, hsp.query_to) = query;
        (hsp.hit_from, hsp.hit_to) = hit;
        hsp
    };
    let frames = |hsp: &OwnedHsp| (hsp.query_frame, hsp.hit_frame, hsp.framed);
    let walk = |hsp: &OwnedHsp| (hsp.query_first, hsp.query_step);
    // BLASTX, plus strand: frame of the start, codons from the lower position.
    let mut bx = hsp((5, 31), (2, 10));
    bx.set_translated([true, false], [Strand::Plus; 2], 3, [100, 40]);
    assert_eq!(frames(&bx), (2, 0, [true, false]));
    assert_eq!(walk(&bx), (4, 3));
    // BLASTX, minus strand: frame of the length less the end, codons from the higher position.
    let mut bx = hsp((5, 31), (2, 10));
    bx.set_translated([true, false], [Strand::Minus, Strand::Plus], 3, [100, 40]);
    assert_eq!(frames(&bx), (-1, 0, [true, false]));
    assert_eq!(walk(&bx), (30, -3));
    // The length the HSP read decides a minus-strand frame: 101 letters, or 4294967295 letters
    // declared where no map gives the length, the query's NCBI `int` -1.
    let mut bx = hsp((5, 31), (2, 10));
    bx.set_translated([true, false], [Strand::Minus, Strand::Plus], 3, [101, 40]);
    assert_eq!(frames(&bx).0, -2);
    let mut bx = hsp((5, 31), (2, 10));
    bx.set_translated(
        [true, false],
        [Strand::Minus, Strand::Plus],
        3,
        [u32::MAX.into(), 40],
    );
    assert_eq!(frames(&bx).0, 1);
    // TBLASTN: the subject's frame only; a protein query row walks one residue at a time.
    let mut tn = hsp((3, 12), (20, 49));
    tn.set_translated([false, true], [Strand::Plus, Strand::Minus], 1, [12, 60]);
    assert_eq!(frames(&tn), (0, -3, [false, true]));
    assert_eq!(walk(&tn), (0, 1));
    // A subject row past 2^31 has the frame of its true positions (line RG-D2 item ls): the
    // start 2^32 + 1 is in frame 2 (a 32-bit wrap would give frame 1).
    let mut tn = hsp((3, 12), ((1 << 32) + 1, (1 << 32) + 30));
    tn.set_translated([false, true], [Strand::Plus, Strand::Plus], 1, [12, 60]);
    assert_eq!(frames(&tn), (0, 2, [false, true]));
    // A minus-strand subject of 2^31 + 10 letters counts its frame from that true length, as the
    // searches' frames do (line RG-D2 item ls): -2; NCBI's `int` of the length, -2^31 + 10, would
    // give -1.
    let long: SubjectPos = (1 << 31) + 10;
    let mut tn = hsp((3, 12), (long - 29, long - 1));
    tn.set_translated([false, true], [Strand::Plus, Strand::Minus], 1, [12, long]);
    assert_eq!(frames(&tn), (0, -2, [false, true]));
    assert_eq!(
        i32::from(frames(&tn).1),
        translation_frame(false, long - 29, long - 1, long)
    );
    // TBLASTX: both frames.
    let mut tx = hsp((7, 33), (20, 46));
    tx.set_translated([true, true], [Strand::Plus, Strand::Minus], 3, [90, 60]);
    assert_eq!(frames(&tx), (1, -3, [true, true]));
}

// A made XML2/JSON hit (`HeldHit`, one per subject group of a query's report) keeps dev's size,
// 456 bytes at dev 3ad3acff8f (440 at dev 12dceeba79, before dev's `HeldHit` held its HSPs as a
// range of its query's `HitData` and its names in a `Cow`; 456 at dev 5330d822d7, before dev's
// `NcbiException` held its extra text in one pointer, `Extra`): its `slen` (`SubjectPos`) takes
// the padding after dev's `i32` (the other fields are 8-byte multiples, 448 bytes; dev's `i32`
// after them rounds to 456, as the `SubjectPos` here does, measured by `size_of` 2026-12-07,
// dev's of a copy of its fields). The subjects' lengths of an object keep dev's 4 bytes per
// subject (`SubjectLengths`, core/subject_pos_tests.rs).
#[cfg(target_pointer_width = "64")]
#[test]
fn a_held_hit_keeps_dev_size() {
    assert_eq!(std::mem::size_of::<HeldHit>(), 456);
}

/// `bytes` with every `from` replaced by `to`.
fn swapped(bytes: &[u8], from: &[u8], to: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(bytes.len());
    let mut rest = bytes;
    while let Some(at) = rest.windows(from.len()).position(|window| window == from) {
        out.extend_from_slice(&rest[..at]);
        out.extend_from_slice(to);
        rest = &rest[at + from.len()..];
    }
    out.extend_from_slice(rest);
    out
}

/// `losat blast_formatter -archive - -outfmt <format>` over the fixture archive `in/<archive>.asn`
/// on the standard input, against the frozen NCBI BLAST+ 2.17.0 row `row` of
/// tests/blast_formatter/cases.tsv: its exit status, standard output and standard error. The rows
/// run in tests/blast_formatter, so the archive's database `db` (and every byte that names it) is
/// made absolute here (an archive of a `-subject` search names none: `db` is empty).
fn assert_database_row(archive: &str, db: &str, format: &str, row: &str) {
    assert_database_row_with(archive, db, format, &[], row);
}

/// `assert_database_row` of a run with the further options `options`.
fn assert_database_row_with(archive: &str, db: &str, format: &str, options: &[&str], row: &str) {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/blast_formatter/");
    let absolute = format!("{dir}{db}");
    // A JSON report (`-outfmt 13`, `15`) writes the name as a JSON string, where each `\` of the
    // directory (Windows: `D:\a\...`) is `\\` and a `"` is `\"`; standard error and XML write it
    // as it is.
    let absolute_out = if matches!(format, "13" | "15") {
        absolute.replace('\\', r"\\").replace('"', r#"\""#)
    } else {
        absolute.clone()
    };
    let swap_to = |bytes: Vec<u8>, to: &str| {
        if db.is_empty() {
            bytes
        } else {
            swapped(&bytes, db.as_bytes(), to.as_bytes())
        }
    };
    let swap = |bytes: Vec<u8>| swap_to(bytes, &absolute);
    let read = |path: String| std::fs::read(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let input = swap(read(format!("{dir}in/{archive}.asn")));
    let line: Vec<std::ffi::OsString> = ["-archive", "-", "-outfmt", format]
        .iter()
        .chain(options)
        .map(std::ffi::OsString::from)
        .collect();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let status = super::super::run_with(&line, &mut &input[..], &mut out, &mut err);
    // NCBI's bytes in LOSAT's words, as the fixture rows compare them (tests/masker_fixtures.rs
    // `expected_row`).
    let want_out = swap_to(
        crate::wording::losat_output_bytes(&read(format!("{dir}ncbi/{row}.out"))).into_owned(),
        &absolute_out,
    );
    let want_err =
        swap(crate::wording::losat_bytes(&read(format!("{dir}ncbi/{row}.err"))).into_owned());
    let want_status: i32 = String::from_utf8(read(format!("{dir}ncbi/{row}.rc")))
        .unwrap()
        .trim()
        .parse()
        .unwrap();
    let first_difference = out
        .iter()
        .zip(&want_out)
        .position(|(a, b)| a != b)
        .unwrap_or(out.len().min(want_out.len()));
    assert!(
        status == want_status && out == want_out && err == want_err,
        "{row}: exit status {status} (NCBI {want_status}); standard output {} bytes (NCBI {}), \
         first difference at {first_difference}; standard error:\n{}\nNCBI's:\n{}",
        out.len(),
        want_out.len(),
        String::from_utf8_lossy(&err),
        String::from_utf8_lossy(&want_err),
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:750-760, 877-890
/// XML2 and JSON make a database search's whole report (every `Hit`, loading its subject) before
/// they write any of it (`HspMaker::fill_hits`, then `write_held`), as NCBI fills its report
/// object before it serializes it: the lines of the first load of a subject at the report's
/// start (rows `aff_g4n_15`, `aff_g4n_16`), and a report whose making throws (`Unable to find
/// genetic code number 0`, caught by NCBI's report function) writes nothing of it while the run
/// goes on (rows `of15_mix_bx_tn`, `of16_mix_bx_tn`).
#[test]
fn xml2_and_json_reports_made_before_they_are_written_give_ncbis_bytes_and_posts() {
    for format in ["15", "16"] {
        assert_database_row(
            "aff_g4n",
            "../db_search/idlist/g4_sqffn",
            format,
            &format!("aff_g4n_{format}"),
        );
        assert_database_row(
            "mix_bx_tn",
            "../db_search/paja",
            format,
            &format!("of{format}_mix_bx_tn"),
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2358-2403
/// XML2 and JSON hold the report of a `-subject` or iterative search until NCBI makes it
/// (`flush_held_iters`; each held iteration owns its query's names, as the query's object is gone
/// by then), while any other report is written at once on names borrowed from the object's query
/// (`write_held`; the database rows of
/// `xml2_and_json_reports_made_before_they_are_written_give_ncbis_bytes_and_posts`): a held
/// report gives NCBI's bytes too (rows `of15_ps`, `of16_ps`: psiblast iterations of one query;
/// `of15_bp_subject`, `of16_bp_subject`: a `-subject` search).
#[test]
fn xml2_and_json_reports_held_for_later_iterations_give_ncbis_bytes() {
    for format in ["15", "16"] {
        assert_database_row("ps", "../db_search/paja", format, &format!("of{format}_ps"));
        assert_database_row("bp_subject", "", format, &format!("of{format}_bp_subject"));
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:236-246
// NCBI reference (598d8ae6): c++/src/algo/blast/format/data4xml2format.cpp:174-185
/// XML2 and JSON name each `-subject` Bioseq of an archive by the `BestRank` best of its ids
/// (`xml2_subject_names`), the id of its Seq-loc, as NCBI's searches do: a gi before an
/// accession (`gi|123` of `gi|123|gb|AAA00001.1|`, rows `xsub_bp_gA_*`), before a local id
/// (`xsub_bp_gL_*`) and a general one (`xsub_tn_gG_*`); a GenBank accession before a RefSeq one
/// (`xsub_bp_rA_*`); each Bioseq of a set alone (`xsub_bn_two_*`).
#[test]
fn xml2_and_json_name_subject_bioseqs_by_their_best_rank_id() {
    for format in ["15", "16"] {
        for archive in ["bp_gA", "bp_gL", "tn_gG", "bp_rA", "bn_two"] {
            let row = format!("xsub_{archive}_{format}");
            assert_database_row(&format!("xsub_{archive}"), "", format, &row);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1950-1981
/// A psiblast archive of a PSSM query of the molecule `other` (in/ps_other.asn), whose protein
/// letters NCBI's alignment display reads in IUPACna and cannot convert (`LetterCache::
/// display_end`): the display catches the throw at each alignment, so the pairwise report
/// writes one line in place of each (row `psother_0`) and each query-anchored section is a line
/// feed (`psother_1` to `psother_4`); without hits (in/ps_other_none.asn) the query-anchored
/// report reads none of the query's letters (`psothern_1`). LOSAT refused them before.
#[test]
fn a_pssm_query_of_the_molecule_other_is_reported_without_its_letters() {
    for format in ["0", "1", "2", "3", "4"] {
        let row = format!("psother_{format}");
        assert_database_row("ps_other", "../db_search/paja", format, &row);
    }
    assert_database_row("ps_other_none", "../db_search/paja", "1", "psothern_1");
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:251-258
/// A blastp archive whose query rows are of two query Bioseqs, one of the molecule `other` and one
/// a protein (in/mix_oa.asn, in/mix_ao1.asn: AAA00001 and AAA00001.1), the first Bioseq the
/// block's query. `CAlnMix` reads the `other` one as not a protein, whichever row it is: the merge
/// of the three HSPs throws (`Proper row not found for the match`, exit status 255), which LOSAT
/// refused. With `-num_alignments 1` the section has one query row: another query's of the
/// molecule `other`, whose letters do not read (`mix_ao1_1a1`, a line feed), and one whose
/// letters are nucleotides, a row of the width 3 (`mix_na_1a1`).
#[test]
fn a_query_row_of_the_molecule_other_is_no_protein_whichever_query_it_is() {
    for (archive, one) in [("mix_oa", false), ("mix_ao1", true), ("mix_na", true)] {
        assert_database_row(archive, "../db_search/paja", "1", &format!("{archive}_1"));
        if one {
            assert_database_row_with(
                archive,
                "../db_search/paja",
                "1",
                &["-num_alignments", "1"],
                &format!("{archive}_1a1"),
            );
        }
    }
}

// Review round 9 M-6 and M-7: a `Hit`'s Seq-align whose own lookups answer otherwise than the
// `Hit`'s first has its own subject, or none (the `catch`'s HSP), also of a `Hit` without one.
#[test]
fn a_seq_align_reads_its_own_subject_or_none() {
    let (first, second) = (SubjectSource::Bioseq(0), SubjectSource::Bioseq(1));
    let subject = |source| OwnSubject {
        source,
        length: 7,
        na: false,
    };
    let own = [(1, None), (2, Some(subject(&second)))];
    let bioseq = |at, hit| match own_source(&own, at, hit).map(|found| found.source) {
        Some(SubjectSource::Bioseq(at)) => Some(*at),
        _ => None,
    };
    let hit = Some(subject(&first));
    assert_eq!(
        [0, 1, 2, 3].map(|at| bioseq(at, hit)),
        [Some(0), None, Some(1), Some(0)]
    );
    assert_eq!(
        [0, 1, 2, 3].map(|at| bioseq(at, None)),
        [None, None, Some(1), None]
    );
}
