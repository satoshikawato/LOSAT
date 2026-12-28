use super::*;

fn collection(ranges: &[(u32, u32)]) -> RangeCollection {
    let mut out = RangeCollection::default();
    for &(from, to) in ranges {
        out.combine_with(SeqRange::new(from, to));
    }
    out
}

fn pairs(collection: &RangeCollection) -> Vec<(u32, u32)> {
    collection.0.iter().map(|r| (r.from, r.to())).collect()
}

#[test]
fn range_collection_merges_overlapping_and_touching_ranges() {
    let merged = collection(&[(10, 19), (30, 39), (20, 25), (0, 3)]);
    assert_eq!(pairs(&merged), [(0, 3), (10, 25), (30, 39)]);
    assert_eq!(merged.covered_length(), 4 + 16 + 10);
    let spanning = collection(&[(10, 19), (30, 39), (5, 50)]);
    assert_eq!(pairs(&spanning), [(5, 50)]);
    let zero = collection(&[(5, 9), (0, 4)]);
    assert_eq!(pairs(&zero), [(0, 9)]);
}

// Ranges out of the order of `to_open` (a range whose `to_open` wrapped to 0 after larger
// ones): the positions that `std::lower_bound` returned for them (`observe_lower_bound one`,
// `LOSAT/tests/unit/lower_bound_observed/README.md`). The first five are not the first range
// not less than the value (at 1, 1, 1, 0 and 2). The last two also tell the observed search
// from other searches that give the first five: `slice::partition_point`, for one, returns 3
// for 15.
#[test]
fn lower_bound_of_unordered_ranges_is_the_observed_one() {
    let ranges = |to_opens: &[u32]| {
        RangeCollection(
            to_opens
                .iter()
                .map(|&to_open| SeqRange {
                    from: to_open,
                    to_open,
                })
                .collect(),
        )
    };
    assert_eq!(ranges(&[40, 50, 0, 60]).lower_bound(0, 45), 3);
    assert_eq!(ranges(&[10, 30, 0, 40, 50]).lower_bound(0, 25), 3);
    assert_eq!(ranges(&[10, 30, 0, 40, 50]).lower_bound(1, 25), 3);
    assert_eq!(ranges(&[100, 0, 0, 0, 0, 0, 0, 0]).lower_bound(0, 50), 8);
    assert_eq!(ranges(&[50, 0, 120, 4, 90, 200]).lower_bound(1, 100), 5);
    assert_eq!(ranges(&[0, 0, 10, 20, 0]).lower_bound(0, 5), 2);
    assert_eq!(ranges(&[0, 0, 10, 20, 0]).lower_bound(0, 15), 5);
}

#[test]
fn range_collection_subtracts_as_ncbi() {
    let mut parts = RangeCollection(vec![SeqRange::new(0, 99)]);
    parts.subtract(SeqRange::new(10, 19));
    assert_eq!(pairs(&parts), [(0, 9), (20, 99)]);
    parts.subtract(SeqRange::new(90, 120));
    assert_eq!(pairs(&parts), [(0, 9), (20, 89)]);
    parts.subtract(SeqRange::new(0, 30));
    assert_eq!(pairs(&parts), [(31, 89)]);
    parts.subtract(SeqRange::new(0, 200));
    assert!(parts.0.is_empty());
    // A subject's ranges past 2^32 (line RG-D2 item ls): the parts of their values, not of the
    // values wrapped to 32 bits (where the second range would meet the first).
    let far = 1u64 << 32;
    let mut parts = RangeCollection(vec![SeqRange::new(far, far + 99)]);
    parts.subtract(SeqRange::new(far + 10, far + 19));
    parts.subtract(SeqRange::new(20, 29));
    let got: Vec<(u64, u64)> = parts.0.iter().map(|r| (r.from, r.to())).collect();
    assert_eq!(got, [(far, far + 9), (far + 20, far + 99)]);
}

fn hsp(
    q: (usize, usize),
    s: (usize, usize),
    minus: bool,
    ops: Option<Vec<GapEditOp>>,
) -> BlastnHsp {
    BlastnHsp {
        identity: 0.0,
        length: 0,
        mismatch: 0,
        gapopen: 0,
        q_start: q.0,
        q_end: q.1,
        s_start: s.0,
        s_end: s.1,
        e_value: 0.0,
        bit_score: 0.0,
        num_ident: 0,
        query_frame: if minus { -1 } else { 1 },
        query_length: 1000,
        q_idx: 0,
        s_idx: 0,
        raw_score: 0,
        internal_q_offset_0: 0,
        internal_q_end_0: (q.1 - q.0 + 1) as i32,
        internal_s_offset_0: 0,
        internal_s_end_0: s.0.max(s.1) - s.0.min(s.1) + 1,
        internal_query_context_offset: 0,
        gap_info: ops,
        num_positives: 0,
    }
}

#[test]
fn query_positions_follow_the_columns() {
    // Query 11..=20 against subject 101..=111 with a query gap after 4 columns.
    let gapped = hsp(
        (11, 20),
        (101, 111),
        false,
        Some(vec![
            GapEditOp::Sub(4),
            GapEditOp::Del(1),
            GapEditOp::Sub(6),
        ]),
    );
    assert_eq!(query_position(&gapped, 100, 0, false), 10);
    assert_eq!(query_position(&gapped, 103, 0, false), 13);
    assert_eq!(query_position(&gapped, 104, 0, false), -1);
    assert_eq!(query_position(&gapped, 105, 0, false), 14);
    assert_eq!(query_position(&gapped, 110, 0, false), 19);
    // A minus-strand HSP: the query descends along the subject.
    let minus = hsp((11, 20), (110, 101), true, None);
    assert_eq!(query_position(&minus, 100, 0, true), 19);
    assert_eq!(query_position(&minus, 109, 0, true), 10);
}

#[test]
fn uniq_coverage_skips_subject_letters_covered_before() {
    // Two HSPs on disjoint subject ranges: both query ranges count.
    let a = hsp((1, 100), (1, 100), false, None);
    let b = hsp((201, 300), (201, 300), false, None);
    assert_eq!(uniq_seq_coverage(&[a.clone(), b], 0, true).unwrap(), 200);
    // The same subject letters 2^32 apart are not the same (a subject of 2^32 letters or more,
    // line RG-D2 item ls): both query ranges count.
    #[cfg(target_pointer_width = "64")]
    {
        let far = hsp((201, 300), (1 + (1 << 32), 100 + (1 << 32)), false, None);
        assert_eq!(uniq_seq_coverage(&[a.clone(), far], 0, true).unwrap(), 200);
    }
    // A repeat of the query on the same subject letters counts once.
    let repeat = hsp((401, 500), (1, 100), false, None);
    assert_eq!(
        uniq_seq_coverage(&[a.clone(), repeat], 0, true).unwrap(),
        100
    );
    // A partly covered HSP: only its uncovered subject part maps to query letters.
    let partial = hsp((501, 600), (51, 150), false, None);
    assert_eq!(uniq_seq_coverage(&[a, partial], 0, true).unwrap(), 100 + 50);
    // No HSP covers no letter (`N/A`), and a query without lists has no coverage to show.
    assert_eq!(uniq_seq_coverage(&[] as &[BlastnHsp], 0, true), Ok(0));
    assert_eq!(coverage_percent(0, 100), -1);
    let scores = InsertedScores::of_text(b"qcovus");
    assert_eq!(
        list_coverages(&[], &[], scores, 0, 100, true, &mut Vec::new()),
        Ok(vec![])
    );
}

#[test]
fn list_coverages_throw_matches_qcovs_and_qcovus_per_group() {
    let make = |q_off: i32, q_end: i32, s_start: usize, s_end: usize| BlastnHsp {
        identity: 100.0,
        length: (q_end - q_off) as usize,
        mismatch: 0,
        gapopen: 0,
        q_start: 1,
        q_end: 100,
        s_start,
        s_end,
        e_value: 1e-20,
        bit_score: 200.0,
        num_ident: (q_end - q_off) as usize,
        query_frame: 1,
        query_length: 300,
        q_idx: 0,
        s_idx: 0,
        raw_score: 200,
        internal_q_offset_0: q_off,
        internal_q_end_0: q_end,
        internal_s_offset_0: s_start - 1,
        internal_s_end_0: s_end,
        internal_query_context_offset: 0,
        gap_info: None,
        num_positives: 0,
    };
    let list = |hsps: Vec<BlastnHsp>| BlastnHspList {
        oid: 0,
        query_index: 0,
        hsps,
        best_evalue: 1e-20,
    };
    let qcovs = InsertedScores {
        qcovs: true,
        qcovus: false,
    };
    let qcovus = InsertedScores {
        qcovs: false,
        qcovus: true,
    };
    let both = InsertedScores {
        qcovs: true,
        qcovus: true,
    };
    // A gapped search's query of 300 letters at offset 0.
    let coverages =
        |lists: &[BlastnHspList], groups: &[SubjectCoverage], scores: InsertedScores| {
            list_coverages(lists, groups, scores, 0, 300, false, &mut Vec::new())
        };
    let thrown_line = |coverage: QueryCoverage| coverage.expect_err("throws").site().line;
    // `qcovus` of query letters 0..=99 (every normal HSP of `make`) in a query of 300.
    let normal = ListCoverage {
        qcovs: -1,
        qcovus: 33,
    };
    let one = [SubjectCoverage::Group(0..1)];

    // One list: a normal HSP first covering subject 1..=200, then a class N HSP over subject
    // 50..=150: qcovs reads every HSP -> throws Dense_seg.cpp:235; qcovus skips the second
    // HSP, whose subject letters the first covers -> does not throw. A query of no letters
    // throws nothing and shows neither coverage.
    let covered = [list(vec![make(0, 200, 1, 200), make(-500, -400, 50, 150)])];
    assert_eq!(thrown_line(coverages(&covered, &one, qcovs)), 235);
    assert_eq!(coverages(&covered, &one, qcovus), Ok(vec![normal]));
    assert_eq!(
        list_coverages(&covered, &one, both, 0, 0, false, &mut Vec::new()),
        Ok(vec![ListCoverage::UNSET])
    );

    // A disjoint class N second HSP throws for qcovus too.
    let disjoint = [list(vec![make(0, 200, 1, 200), make(-500, -400, 300, 400)])];
    assert_eq!(thrown_line(coverages(&disjoint, &one, qcovus)), 235);

    // Partially covered B (51..=150) adds its uncovered subject range (101..=150) to
    // `subj_rng_coll`, so class N C (121..=200) is partly covered and goes through `CAlnMap`
    // without calling `GetSeqRange` on row 0 -> does not throw for `qcovus` (still throws for
    // `qcovs`).
    let chained_partial = [list(vec![
        make(0, 100, 1, 100),
        make(100, 200, 51, 150),
        make(-500, -420, 121, 200),
    ])];
    assert!(coverages(&chained_partial, &one, qcovus).is_ok());
    assert_eq!(thrown_line(coverages(&chained_partial, &one, qcovs)), 235);

    // Class N as the first HSP calls `GetSeqRange` on row 0 at once -> throws for `qcovus`.
    let first_class_n = [list(vec![make(-500, -400, 1, 100), make(0, 100, 1, 100)])];
    assert_eq!(thrown_line(coverages(&first_class_n, &one, qcovus)), 235);

    // Two lists of one group (the copies of a record in two databases): the group's HSPs are
    // those of both lists in order, as in NCBI's `InsertSubjectScores`. A second list whose
    // class N HSP lies inside the first list's subject range does not throw for `qcovus`, and
    // both lists' rows show the group's coverage (the second keeps it); `qcovs` throws.
    let group = [SubjectCoverage::Group(0..2), SubjectCoverage::Kept];
    let copies = [
        list(vec![make(0, 200, 1, 200)]),
        list(vec![make(-500, -400, 50, 150)]),
    ];
    assert_eq!(coverages(&copies, &group, qcovus), Ok(vec![normal, normal]));
    assert_eq!(thrown_line(coverages(&copies, &group, qcovs)), 235);
    assert_eq!(thrown_line(coverages(&copies, &group, both)), 235);
    // A later list of the group that forgets the coverage shows `N/A`.
    let forgotten = [SubjectCoverage::Group(0..2), SubjectCoverage::Unset];
    assert_eq!(
        coverages(&copies, &forgotten, qcovus),
        Ok(vec![normal, ListCoverage::UNSET])
    );

    // The second list's class N HSP partly inside the first's subject range: no throw.
    let partial = [
        list(vec![make(0, 200, 1, 200)]),
        list(vec![make(-500, -400, 150, 250)]),
    ];
    assert!(coverages(&partial, &group, qcovus).is_ok());

    // The group's first list starts with a class N HSP -> throws for `qcovus`.
    let first_list_class_n = [
        list(vec![make(-500, -400, 1, 100)]),
        list(vec![make(0, 100, 1, 100)]),
    ];
    assert_eq!(
        thrown_line(coverages(&first_list_class_n, &group, qcovus)),
        235
    );

    // Each list its own group: the second group's class N HSP, outside the first group, is its
    // first HSP -> the pass throws there, after the first group's coverage.
    let own_groups = [SubjectCoverage::Group(0..1), SubjectCoverage::Group(1..2)];
    assert_eq!(thrown_line(coverages(&copies, &own_groups, qcovus)), 235);
    assert_eq!(coverages(&copies[..1], &one, qcovus), Ok(vec![normal]));

    // A query of no letters throws nothing for any group and shows `N/A`.
    assert_eq!(
        list_coverages(
            &first_list_class_n,
            &group,
            both,
            0,
            0,
            false,
            &mut Vec::new()
        ),
        Ok(vec![ListCoverage::UNSET, ListCoverage::UNSET])
    );
}

/// One write, flush or NCBI flush of the report (`r`) or of the warnings' standard error (`e`),
/// in the order made.
#[derive(Clone, Debug, PartialEq, Eq)]
enum Event {
    Write(char, Vec<u8>),
    Flush(char),
    NcbiFlush(char),
}

/// A side of one log of events.
struct Side(std::rc::Rc<std::cell::RefCell<Vec<Event>>>, char);

impl Write for Side {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        self.0
            .borrow_mut()
            .push(Event::Write(self.1, bytes.to_vec()));
        Ok(bytes.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.0.borrow_mut().push(Event::Flush(self.1));
        Ok(())
    }
}

impl crate::report::ostream::ReportWrite for Side {
    fn ncbi_flush(&mut self) -> std::io::Result<()> {
        self.0.borrow_mut().push(Event::NcbiFlush(self.1));
        Ok(())
    }
}

/// The posts of one read of a title, which name `name`, and their text (`TitleDecodes`; as
/// `report::query_warnings`' tests make them).
fn title_posts(name: &str) -> (crate::report::serial::encoder::ReplacedPosts, String) {
    use crate::report::serial::encoder::{ReplacedChar, ReplacedPosts, StreamPosition};
    let posts = ReplacedPosts::new(
        "blastn",
        vec![ReplacedChar {
            trace: name.to_string(),
            byte: 1,
            position: StreamPosition::Byte(0),
            string: std::sync::Arc::from(&[][..]),
            fixed: 0,
        }],
    );
    let text = String::from_utf8(posts.text()).unwrap();
    (posts, text)
}

/// The events of `parts` of the report of query 0 of `tab` with the hit list `hit_list`, its
/// lists' coverages `coverage` (`None`: the query's own), after the query's warnings, where the
/// reads of subjects 1 and 2 have texts and those of the title of subject 0 post.
fn part_events(
    tab: &BlastnTabular<'_>,
    hit_list: &BlastnHitList,
    coverage: Option<&QueryCoverage>,
    parts: &[QueryPart],
) -> Vec<Event> {
    let log = std::rc::Rc::new(std::cell::RefCell::new(Vec::new()));
    let (mut report, mut sink) = (Side(log.clone(), 'r'), Side(log.clone(), 'e'));
    let before = vec![crate::report::diag_log::Posts::of_lines(b"W0\n".to_vec())];
    let reads: Vec<crate::report::query_warnings::QueryReads> = vec![vec![
        crate::report::query_warnings::SubjectRead::of_text(1, b"T1\n"),
        crate::report::query_warnings::SubjectRead::of_text(2, b"T2\n"),
    ]];
    let mut decodes = crate::report::query_warnings::TitleDecodes::default();
    decodes.insert(0, title_posts("D0").0);
    let mut warnings = QueryWarnings::of_posts(&before, None, &mut sink)
        .with_subject_reads(&reads)
        .with_title_decodes(Some(&decodes));
    let mut lines = TabularLines::new(tab, "BLASTN 2.17.0+");
    let mut serial = SerialLines {
        writer: &mut report,
        warnings: Some(&mut warnings),
        probe: None,
        hsp_index: 0,
    };
    serial.before_query(&lines, 0).unwrap();
    for &part in parts {
        lines
            .write_query_lines(0, Some(hit_list), part, coverage, &mut serial)
            .unwrap();
    }
    drop(warnings);
    log.take()
}

/// The parts of a query whose lists hold `sizes` HSPs that start at its rows `cuts` (in order,
/// after row 0), the last to the query's end.
fn parts_at(sizes: &[usize], cuts: &[usize]) -> Vec<QueryPart> {
    let position = |row: usize| {
        let mut left = row;
        for (list, &size) in sizes.iter().enumerate() {
            if left < size {
                return (list, left);
            }
            left -= size;
        }
        (sizes.len(), 0)
    };
    let starts: Vec<usize> = std::iter::once(0).chain(cuts.iter().copied()).collect();
    starts
        .iter()
        .enumerate()
        .map(|(n, &start)| {
            let (list, hsp) = position(start);
            QueryPart {
                header: n == 0,
                list,
                hsp,
                rows: starts.get(n + 1).map_or(usize::MAX, |end| end - start),
            }
        })
        .collect()
}

// A query's report written in parts makes the writes, flushes and posts of the report written
// whole, in the same order: parts that start at a list's first row or within a list, in a group
// of lists after its first (`SubjectCoverage::Kept`), and a last part that ends at the query's
// last row (which flushes the query's end).
#[test]
fn a_query_written_in_parts_makes_the_writes_of_the_whole_query() {
    let queries = vec![FastaRecord::new("Query_1", b"query one", &[b'A'; 1000])];
    let query_input = crate::blastinput::seq_range::QueryInput::default();
    let subjects: Vec<FastaRecord> = (0..3)
        .map(|s| FastaRecord::new(format!("Subject_{}", s + 1), b"a subject", &[b'A'; 400]))
        .collect();
    let ids: Vec<crate::algorithm::common::tabular::SubjectId> = (0..3)
        .map(|s| Some(Arc::from(format!("s{s}").as_bytes())))
        .collect();
    let length = |s_idx: usize| 400 + s_idx;
    let spec = TabularSpec {
        kind: TabularKind::Commented,
        fields: crate::report::tabular::parse_fields(
            "qseqid sseqid qstart qend sstart send evalue bitscore qcovs qcovus qcovhsp stitle",
        ),
        delimiter: b"\t".to_vec(),
        scores: crate::report::tabular::InsertedScores::of_text(
            "qseqid sseqid qstart qend sstart send evalue bitscore qcovs qcovus qcovhsp stitle"
                .as_bytes(),
        ),
    };
    let query_ids: Vec<Arc<[u8]>> = vec![Arc::from(&b"Query_1"[..])];
    let query_titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"Query_1 query one"[..])];
    let tab = BlastnTabular {
        spec: &spec,
        queries: &queries,
        query_records: super::super::pairwise::QueryRecords::new(
            &queries,
            &query_input,
            &queries,
            0,
        ),
        query_ids: &query_ids,
        query_titles: &query_titles,
        searched_lengths: &[1000],
        range_length: None,
        shown_lengths: &[1000],
        ungapped: true,
        database: b"subjects",
        subjects: TabularSubjects::Records {
            ids: &ids,
            length: &length,
            parsed: &[],
            records: &subjects,
            seen: Default::default(),
        },
        letters: SubjectLetters::new(&subjects, None),
        unsearched: &[false],
        epilog: Some(1),
        taxdb_found: false,
        app: crate::blastinput::app::Program::Blastn,
        names: None,
    };
    // Subject 0 with 2 HSPs, 1 with 1, 2 with 3: rows 0-1, 2, 3-5.
    let sizes = [2, 1, 3];
    let list =
        |s_idx: u32, hsps: &[((usize, usize), (usize, usize))]| super::super::hsp::BlastnHspList {
            oid: s_idx,
            query_index: 0,
            hsps: hsps
                .iter()
                .enumerate()
                .map(|(n, &(q, s))| BlastnHsp {
                    s_idx,
                    e_value: 1e-10 * (n + 1) as f64,
                    bit_score: 100.0 - n as f64,
                    ..hsp(q, s, false, None)
                })
                .collect(),
            best_evalue: 1e-10,
        };
    let lists = vec![
        list(0, &[((1, 100), (1, 100)), ((201, 260), (301, 360))]),
        list(1, &[((51, 150), (11, 110))]),
        list(
            2,
            &[
                ((1, 50), (1, 50)),
                ((301, 400), (101, 200)),
                ((601, 700), (101, 200)),
            ],
        ),
    ];
    let hit_list = BlastnHitList {
        hsplist_count: lists.len(),
        hsplist_max: lists.len(),
        worst_evalue: 1e-10,
        low_score: 0,
        heapified: false,
        hsplist_array: lists,
        hsplist_current: 0,
    };
    // The query's own coverages (one group per list), and lists 0 and 1 as one group whose
    // second list keeps the first's coverages, or shows none (another sequence of the hit).
    let joined: QueryCoverage = list_coverages(
        &hit_list.hsplist_array,
        &[
            SubjectCoverage::Group(0..2),
            SubjectCoverage::Kept,
            SubjectCoverage::Group(2..3),
        ],
        spec.scores,
        tab.query_offset(0),
        tab.query_length(0),
        tab.ungapped,
        &mut Vec::new(),
    );
    let unset: QueryCoverage = list_coverages(
        &hit_list.hsplist_array,
        &[
            SubjectCoverage::Group(0..2),
            SubjectCoverage::Unset,
            SubjectCoverage::Group(2..3),
        ],
        spec.scores,
        tab.query_offset(0),
        tab.query_length(0),
        tab.ungapped,
        &mut Vec::new(),
    );
    let d0 = title_posts("D0").1;
    for coverage in [None, Some(&joined), Some(&unset)] {
        let whole = part_events(&tab, &hit_list, coverage, &[QueryPart::WHOLE]);
        let report: Vec<u8> = whole
            .iter()
            .filter_map(|event| match event {
                Event::Write(_, bytes) => Some(&bytes[..]),
                _ => None,
            })
            .flatten()
            .copied()
            .collect();
        let report = String::from_utf8(report).unwrap();
        // The warnings, the header, the posts and the 6 rows, then the query's last flush.
        assert!(report.starts_with("W0\n# BLASTN 2.17.0+\n"), "{report}");
        assert_eq!(
            report.matches("\ns0\t").count() + report.matches(&format!("{d0}Query_1\ts0")).count(),
            2
        );
        assert_eq!(report.matches("Query_1\t").count(), 6, "{report}");
        assert!(report.contains("T1\nQuery_1\ts1\t"), "{report}");
        assert!(report.contains("T2\nQuery_1\ts2\t"), "{report}");
        assert_eq!(report.matches(&d0).count(), 2, "{report}");
        assert_eq!(whole.last(), Some(&Event::NcbiFlush('r')));
        let mut cuts_seen = 0;
        for cuts in [
            &[][..],
            &[1],
            &[2],
            &[3],
            &[5],
            &[1, 2],
            &[2, 3],
            &[3, 4],
            &[1, 3, 5],
        ] {
            let mut parts = parts_at(&sizes, cuts);
            assert_eq!(
                part_events(&tab, &hit_list, coverage, &parts),
                whole,
                "{cuts:?} {coverage:?}"
            );
            // A last part that ends at the query's last row reaches its end, as one to the end.
            if let Some(last) = parts.last_mut() {
                last.rows = 6 - cuts.last().copied().unwrap_or(0);
            }
            assert_eq!(
                part_events(&tab, &hit_list, coverage, &parts),
                whole,
                "{cuts:?} {coverage:?} exact"
            );
            cuts_seen += 1;
        }
        assert_eq!(cuts_seen, 9);
    }
    // A part that ends before the query's end does not flush its end.
    let first = part_events(&tab, &hit_list, None, &parts_at(&sizes, &[3])[..1]);
    assert_ne!(first.last(), Some(&Event::NcbiFlush('r')));
}
