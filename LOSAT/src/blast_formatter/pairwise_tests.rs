use super::*;

// A stored gap residue is a `-` at a column where the row has letters; a gap column's `-` is
// not one.
#[test]
fn stored_gap_columns_are_letters_shown_as_gaps() {
    let ds = PairDenseg {
        starts: vec![0, 0, -1, 3, 3, 5],
        lens: vec![3, 2, 2],
        strands: [Strand::Unknown, Strand::Unknown],
        widths: [1, 1],
        first_minus: false,
        translated: false,
    };
    // Query row: letters, then a gap of 2, then letters; its `-` at column 1 is a residue.
    assert_eq!(stored_gap_columns(&ds, b"A-C--DE", 0), vec![1]);
    // Subject row: letters everywhere; its `-` at columns 3 and 6 are residues.
    assert_eq!(stored_gap_columns(&ds, b"ACD-EF-", 1), vec![3, 6]);
    assert!(stored_gap_columns(&ds, b"ACDEFGH", 1).is_empty());
}

// The subject letters that the rows read (`row_extent` of row 1): from the first to the last
// letter of row 1.
#[test]
fn row_extent_spans_row_one() {
    let ds = PairDenseg {
        starts: vec![10, 20, 13, -1, 15, 23],
        lens: vec![3, 2, 4],
        strands: [Strand::Plus, Strand::Plus],
        widths: [1, 1],
        first_minus: false,
        translated: false,
    };
    assert_eq!(row_extent(&ds, 1), Some((20, 26)));
}

/// A sink whose writes fail from the `fail_at`th on, recording the regions (`Site`) and flushes
/// that `StreamOut` declares before the failure.
struct FailingSink {
    writes: usize,
    fail_at: usize,
    events: Vec<&'static str>,
}

impl ReportSink for FailingSink {
    fn write(&mut self, _bytes: &[u8]) -> Result<()> {
        self.writes += 1;
        self.events.push("write");
        if self.writes >= self.fail_at {
            return Err(anyhow::anyhow!("write failed"));
        }
        Ok(())
    }

    fn lookup(&mut self, _pending: &mut Vec<u8>) -> Result<()> {
        Ok(())
    }

    fn flush(&mut self) -> Result<()> {
        self.writes += 1;
        self.events.push("flush");
        if self.writes >= self.fail_at {
            return Err(anyhow::anyhow!("flush failed"));
        }
        Ok(())
    }

    fn site(&mut self, site: Site) -> Result<()> {
        self.events.push(match site {
            Site::Alignments => "site:alignments",
            Site::Report => "site:report",
            _ => "site:other",
        });
        Ok(())
    }

    fn post(&mut self, _lines: &[u8]) {}

    fn badbit(&mut self) -> Result<()> {
        self.events.push("badbit");
        Err(anyhow::anyhow!("badbit"))
    }

    fn sam_records(&mut self, _document: crate::report::sam::SamDocument) {
        unreachable!("a pairwise report has no SAM records")
    }
}

#[test]
fn stream_out_forwards_regions_flushes_and_badbit_to_the_sink() {
    use crate::report::ostream::DisplaySeqalign;
    // Entering and leaving `DisplaySeqalign` declares `Site::Alignments` around the alignment
    // writes and flush, then returns to `Site::Report`; a failure stops in that region.
    let mut sink = FailingSink {
        writes: 0,
        fail_at: 3,
        events: Vec::new(),
    };
    {
        let cell = SinkCell {
            sink: RefCell::new(&mut sink),
            failed: RefCell::new(None),
        };
        let mut out = StreamOut(&cell);
        let mut display = DisplaySeqalign::default();
        out.write_all(b"heading\n").unwrap();
        display.enter(&mut out).unwrap();
        let written = out
            .write_all(b"alignment\n")
            .and_then(|()| display.leave(&mut out));
        assert!(written.is_err());
        assert!(cell.failed.borrow().is_some());
    }
    assert_eq!(
        sink.events,
        vec!["write", "site:alignments", "write", "flush"]
    );

    // A full pass leaves the alignments region and forwards `badbit`.
    let mut sink = FailingSink {
        writes: 0,
        fail_at: usize::MAX,
        events: Vec::new(),
    };
    {
        let cell = SinkCell {
            sink: RefCell::new(&mut sink),
            failed: RefCell::new(None),
        };
        let mut out = StreamOut(&cell);
        let mut display = DisplaySeqalign::default();
        display.enter(&mut out).unwrap();
        out.write_all(b"alignment\n").unwrap();
        display.leave(&mut out).unwrap();
        assert!(out.badbit().is_err());
        assert!(cell.failed.borrow().is_some());
    }
    assert_eq!(
        sink.events,
        vec!["site:alignments", "write", "flush", "site:report", "badbit"]
    );
}

fn translated_query_hit(row: &str, ends: (usize, usize), frame: i8) -> PairwiseHit {
    PairwiseHit {
        hit: crate::common::Hit {
            identity: 100.0,
            length: row.len(),
            mismatch: 0,
            gapopen: 0,
            q_start: ends.0,
            q_end: ends.1,
            s_start: 1,
            s_end: row.len(),
            e_value: 1e-5,
            bit_score: 30.0,
            num_ident: row.len(),
            query_frame: i32::from(frame),
            query_length: 30,
            q_idx: 0,
            s_idx: 0,
            raw_score: 60,
            sort_query_offset: 0,
            sort_query_end: 0,
            sort_subject_offset: 0,
            sort_subject_end: 0,
            has_sort_offsets: false,
            gap_info: None,
            num_positives: row.len(),
        },
        query_seq: Some(row.to_string()),
        subject_seq: Some(row.to_string()),
        query_frame: Some(frame),
        subject_frame: None,
        positives: Some(row.len()),
        gaps: Some(0),
        subject_length: Some(row.len()),
        subject_title: None,
        comp_adjust_method: None,
        sum_n: None,
        subject_stored_gaps: Vec::new(),
        query_stored_gaps: Vec::new(),
        query_case: Default::default(),
        seqalign_num_ident: 0,
        edge: crate::report::pairwise::PairwiseEdge::Normal,
    }
}

// A translated query's row shows the masks of its own frame (record nucleotides, three a
// residue), as the searches' rows do; a mask of another frame never shows. Under `-html` every
// row's masks are kept, in the rows' order.
#[test]
fn translated_rows_show_the_masks_of_their_frame() {
    // Nucleotides 3..=8 (0-based) of frame 1 are residues 1 and 2 of the row of 1..=30.
    let masks = [(3, 8, 1), (0, 29, 2)];
    let mut hits = vec![
        translated_query_hit("ACDEFGHIKL", (1, 30), 1),
        translated_query_hit("ACDEFGHIK", (2, 28), 2),
    ];
    let mut html = Vec::new();
    blastx_row_masks(
        &mut hits,
        &masks,
        &crate::seqid::relation::RowPairs::default(),
        Some(&mut html),
    );
    assert_eq!(hits[0].query_seq.as_deref(), Some("AcdEFGHIKL"));
    assert_eq!(hits[1].query_seq.as_deref(), Some("acdefghik"));
    assert_eq!(html.len(), 2);

    let mut hits = vec![
        translated_query_hit("ACDEFGHIKL", (1, 30), 1),
        translated_query_hit("ACDEFGHIKL", (1, 30), 3),
    ];
    tblastx_row_masks(
        &mut hits,
        &masks,
        &crate::seqid::relation::RowPairs::default(),
        None,
    );
    assert_eq!(hits[0].query_seq.as_deref(), Some("AcdEFGHIKL"));
    assert_eq!(hits[1].query_seq.as_deref(), Some("ACDEFGHIKL"));
}

/// A plan of one query whose Seq-aligns are in the runs `align_s_idx`, the sources of `runs` (the
/// first `hits` the runs'), and the `joined_aligns`.
fn plan_of(
    align_s_idx: Vec<u32>,
    runs: Vec<u32>,
    hits: usize,
    joined_aligns: Vec<(usize, usize)>,
) -> PlannedQuery<'static> {
    PlannedQuery {
        aligns: Vec::new(),
        align_s_idx,
        runs,
        rows: Vec::new(),
        q: 0,
        block: 0,
        self_runs: Vec::new(),
        hsp_queries: Vec::new(),
        hits,
        joined_aligns,
        end: None,
        unread_from: usize::MAX,
        placeholders: Vec::new(),
        query_id: None,
        run_ids: Vec::new(),
        ids_shared: false,
        table_unchecked: false,
        sort_unchecked: false,
        table_rows: 0,
        sorted_table: false,
        seq_scores: Vec::new(),
        sort_failures: None,
        sources_before: 0,
        row_ids: std::collections::HashMap::new(),
        mask_mismatch: false,
    }
}

#[test]
fn subject_of_gives_joined_bioseqs_their_own_subject() {
    // Two runs; the run 0 shows a second `-subject` Bioseq (source 7) at its Seq-aligns 1 and 2.
    let pq = plan_of(vec![0, 0, 0, 1], vec![4, 5, 7], 2, vec![(1, 0), (2, 0)]);
    let subjects: Vec<u32> = (0..4).map(|i| pq.subject_of(i)).collect();
    assert_eq!(subjects, vec![0, 2, 2, 1]);
}

#[test]
fn joined_bioseqs_note_each_bioseq_once_per_run_with_its_first_id() {
    // Run 0 shows the Bioseq of source 7 at its Seq-aligns 1 and 2 (ids 11, then 12, which
    // match), run 1 the same Bioseq at its Seq-align 4: two joined subjects.
    let ids = [
        ParsedSeqId::Gi(11),
        ParsedSeqId::Gi(12),
        ParsedSeqId::Gi(13),
    ];
    let mut joined = JoinedBioseqs::default();
    assert_eq!(joined.note(0, 7, &ids[0], 1), &ids[0]);
    assert_eq!(joined.note(0, 7, &ids[1], 2), &ids[0]);
    assert_eq!(joined.note(1, 7, &ids[2], 4), &ids[2]);
    let (mut runs, mut run_ids) = (vec![4, 5], vec![&ids[2], &ids[2]]);
    let aligns = joined.append_to(&mut runs, &mut run_ids);
    assert_eq!(aligns, vec![(1, 0), (2, 0), (4, 1)]);
    assert_eq!(runs, vec![4, 5, 7, 7]);
    assert_eq!(run_ids, vec![&ids[2], &ids[2], &ids[0], &ids[2]]);
}

#[test]
fn matching_runs_tell_a_query_whose_ids_can_match_an_earlier_one() {
    // CSeq_id::Match of text ids: `X` (no version) matches `X.1` and `X.2`, which do not match
    // each other but share their key; a gi matches no text id. The plan notes each run's first
    // id and each later id of a run that is not equal to the one before it.
    let text = |name: Option<&[u8]>, accession: Option<&[u8]>, version: Option<i32>| {
        ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
            name: name.map(<[u8]>::to_vec),
            accession: accession.map(<[u8]>::to_vec),
            release: None,
            version,
        })
    };
    let (x, x1, x2) = (
        text(None, Some(b"X"), None),
        text(None, Some(b"X"), Some(1)),
        text(None, Some(b"X"), Some(2)),
    );
    let (g5, g6) = (ParsedSeqId::Gi(5), ParsedSeqId::Gi(6));
    let mut matching = MatchingRuns::default();
    // Runs of distinct ids: nothing shared.
    for id in [&x1, &g5, &g6] {
        matching.note(id);
    }
    assert!(!matching.take());
    // A later run of `X.2` after one of `X.1`: shared (the writer compares them).
    for id in [&x1, &g5, &x2] {
        matching.note(id);
    }
    assert!(matching.take());
    // The next query starts without the ids of this one's runs.
    matching.note(&x1);
    assert!(!matching.take());
    // Two ids: one run (`X`, then `X.1`: no run before it to continue), or two runs of one id
    // each, which do not `Match` (`X.1`, then `X.2`; the plan makes one run of ids that do).
    matching.note(&x);
    matching.note(&x1);
    assert!(!matching.take());
    matching.note(&x1);
    matching.note(&x2);
    assert!(!matching.take());
    // A run `gb||NAME`, `gb|X.1|NAME`, `gb||NAME` and a later run `gb|X.1`: only the run's inner
    // id `Match`es the later one (by accession; its neighbours by name), which the display
    // compares where the run's last alignment is skipped or `-sorthsps` or `-sorthits 1` shows the
    // inner one last.
    let (name, x1_name) = (
        text(Some(b"NAME"), None, None),
        text(Some(b"NAME"), Some(b"X"), Some(1)),
    );
    for id in [&name, &x1_name, &name, &g5, &x1] {
        matching.note(id);
    }
    assert!(matching.take());
    for id in [&name, &g5, &x1] {
        matching.note(id);
    }
    assert!(!matching.take(), "without the inner id no key is shared");
}

#[test]
fn seq_align_ids_match_compares_each_hsp_s_own_id() {
    // NCBI's display compares each alignment's id with that of the alignment it showed last:
    // stretches of HSPs by their first index (`PairwiseConfig::seq_align_ids`).
    let text = |version: Option<i32>| {
        ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
            name: None,
            accession: Some(b"X".to_vec()),
            release: None,
            version,
        })
    };
    let config = crate::report::pairwise::PairwiseConfig {
        seq_align_ids: vec![(0, text(Some(1))), (2, text(None)), (3, text(Some(2)))],
        ..Default::default()
    };
    // HSPs 0 and 1 are `X.1`, 2 `X`, 3 and on `X.2`.
    assert!(config.seq_align_ids_match(0, 1));
    assert!(config.seq_align_ids_match(1, 2));
    assert!(config.seq_align_ids_match(2, 5));
    assert!(!config.seq_align_ids_match(1, 3));
    assert!(!config.seq_align_ids_match(5, 0));
    // No ids (every search, and a query whose ids cannot match): no HSP continues another.
    assert!(!crate::report::pairwise::PairwiseConfig::default().seq_align_ids_match(0, 0));
}

#[test]
fn refuse_writer_groups_refuses_runs_the_writer_joins() {
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    let make = |acc: &[u8]| {
        let id = ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
            name: None,
            accession: Some(acc.to_vec()),
            release: None,
            version: Some(1),
        });
        let defline = BlastDefline {
            ids: vec![id],
            ..BlastDefline::default()
        };
        Arc::new(
            ParsedSubject::new(DeflineSet {
                deflines: vec![defline],
                utf8: false,
            })
            .unwrap(),
        )
    };
    let shown_of = |parsed: Arc<ParsedSubject>| SourceShown {
        title: Arc::from(&b""[..]),
        parsed: Some(parsed),
        source: SourceTaxname::default(),
        length: 0,
        oid: None,
    };
    let copy = make(b"AB000011");
    let other = make(b"AB000012");
    // Sources 0 and 1 are copies of one database record, which the writer shows in one hit.
    let shown = vec![shown_of(Arc::clone(&copy)), shown_of(copy), shown_of(other)];
    // Runs of the sources 0 and 2: two hits, as NCBI's.
    let apart = plan_of(vec![0, 0, 1], vec![0, 2], 2, Vec::new());
    assert!(refuse_writer_groups(&[apart], &shown).is_ok());
    // Runs of the copies 0 and 1 follow each other: the writer joins them, NCBI does not.
    let copies = plan_of(vec![0, 1], vec![0, 1], 2, Vec::new());
    assert!(refuse_writer_groups(&[copies], &shown).is_err());
}

fn kcd8_gi_subject() -> Arc<ParsedSubject> {
    use crate::seqid::{model::ObjectId, BlastDefline, DeflineSet};
    let set = DeflineSet {
        deflines: vec![BlastDefline {
            title: Some(b"db own title".to_vec()),
            ids: vec![
                ParsedSeqId::Gi(91008),
                ParsedSeqId::Local(ObjectId::Str(b"kcd8".to_vec())),
            ],
            ..BlastDefline::default()
        }],
        utf8: false,
    };
    Arc::new(ParsedSubject::of_seq_align_id(set, None).unwrap())
}

fn query_seq(id: &str, title: &str, protein: bool) -> String {
    let inst = if protein {
        "repr raw, mol aa, length 4, seq-data iupacaa \"ACDE\""
    } else {
        "repr raw, mol na, length 4, seq-data iupacna \"ACGT\""
    };
    format!(
        "seq {{ id {{ local str \"{id}\" }}, descr {{ title \"{title}\" }}, inst {{ {inst} }} }}"
    )
}

fn parse_query_bioseqs(seqs: &[String]) -> (crate::report::serial::asn_types::Value, usize) {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    (value.unwrap(), seqs.len())
}

fn query_entries_of<'a>(
    value: &'a crate::report::serial::asn_types::Value,
    count: usize,
) -> Vec<QueryEntry<'a>> {
    use crate::report::archive::read::request::Bioseq;
    use crate::report::serial::asn_types::table::{member, named};
    use crate::report::serial::asn_types::view::V;
    let set = V::new(named::BIOSEQ_SET, value);
    (0..count)
        .map(|n| {
            let bioseq = Bioseq::of(
                set.field(member::bioseq_set::SEQ_SET)
                    .item(n)
                    .unwrap()
                    .choice()
                    .1,
            );
            QueryEntry::new(bioseq, true)
        })
        .collect()
}

// In a blastn archive, a database sequence whose display id names a nucleotide query with a
// punctuation-only title `, ,` is not refused and stops at the end of the title (`, `,
// PD-LOSAT-NCBI-DEFECTS exception 2); the same punctuation title on a protein query is refused.
#[test]
fn blastn_described_punctuation_query_title_stops_at_end_without_refusal() {
    let oid = || crate::seqdb::Oid::of_unrestricted(0);
    let (nucl_value, nucl_count) = parse_query_bioseqs(&[query_seq("kcd8", ", ,", false)]);
    let nucl_queries = query_entries_of(&nucl_value, nucl_count);
    let nucl_scope = ScopeBioseqs::new(&nucl_queries, &[]);
    let mut nucl_subject = kcd8_gi_subject();
    described_by_query(&mut nucl_subject, &nucl_scope).unwrap();
    assert!(nucl_subject.described_by_other());
    assert!(!nucl_subject.description_protein(false));
    check_pairwise_parsed(&nucl_subject, HitLoad::Loaded, false, false, oid, PROGRAM).unwrap();
    let (_, title, caught) = nucl_subject.description_line(false);
    assert!(!caught);
    assert_eq!(title.text, b", ");

    let (prot_value, prot_count) = parse_query_bioseqs(&[query_seq("kcd8", ", ,", true)]);
    let prot_queries = query_entries_of(&prot_value, prot_count);
    let prot_scope = ScopeBioseqs::new(&prot_queries, &[]);
    let mut prot_subject = kcd8_gi_subject();
    described_by_query(&mut prot_subject, &prot_scope).unwrap();
    let err = check_pairwise_parsed(&prot_subject, HitLoad::Loaded, true, false, oid, PROGRAM)
        .unwrap_err();
    let message = format!("{err:#}");
    assert!(
        message.contains("definition line generator reads past the end of"),
        "{message}"
    );
}

// Where two query Bioseqs of the request share the handle of a database sequence's display id
// (for example `lcl|kcd8` and `lcl|KCD8`), the scope finds the first added (`x_FindBestTSE`
// keeps the static TSE of the lowest blob order; item L2Q of line RG-F3, 2026-12-05: NCBI BLAST+
// 2.17.0 shows query 1 for two query Bioseqs of one id), whose title describes the subject. NCBI's
// bytes: the rows `l2q_disp_b_pd_0` and `l2q_disp_b_0` of tests/blast_formatter/cases.tsv
// (`lcl|KCD8` added first describes the subject `kcd8`).
#[test]
fn described_by_query_takes_the_first_query_bioseq_of_a_display_id() {
    let (value, count) = parse_query_bioseqs(&[
        query_seq("kcd8", "first", true),
        query_seq("KCD8", "second", true),
    ]);
    let queries = query_entries_of(&value, count);
    let scope = ScopeBioseqs::new(&queries, &[]);
    let mut subject = kcd8_gi_subject();
    described_by_query(&mut subject, &scope).unwrap();
    assert!(subject.described_by_other());
    let (_, title, _) = subject.description_line(true);
    assert_eq!(title.text, b"first");
}

// The writer reads the other rows that the pre-pass kept (`OtherRows`, by query index, in the
// queries' order): a query that has some reads its own, every other query none.
#[test]
fn the_writer_reads_the_other_rows_kept_for_its_query() {
    let other_rows: OtherRows = vec![
        (1, vec![(SeqKey::Query, true)]),
        (4, vec![(SeqKey::Row(2), false), (SeqKey::Row(7), true)]),
    ];
    for q in [0, 2, 3, 5, 9] {
        assert!(other_rows_of(&other_rows, q).is_empty(), "query {q}");
    }
    assert_eq!(other_rows_of(&other_rows, 1), &[(SeqKey::Query, true)]);
    assert_eq!(
        other_rows_of(&other_rows, 4),
        &[(SeqKey::Row(2), false), (SeqKey::Row(7), true)]
    );
    assert!(other_rows_of(&Vec::new(), 0).is_empty());
}

/// The query rows of the other molecule than the subjects' that the pre-pass keeps for a query
/// (`validate_object_hits`) reach its section's writer (`other_rows_of`): the query-anchored
/// report of a BLASTP archive whose Seq-align's query id names a nucleotide query sequence, and of
/// a BLASTN archive whose names a protein one, gives NCBI's bytes (the rows `l2q_bpng2_1` and
/// `l2q_bnpg1_1` of tests/blast_formatter/cases.tsv, with LOSAT's version statement; NCBI BLAST+
/// 2.17.0, line RG-F3 item L2Q).
#[test]
fn the_rows_of_the_other_molecule_kept_for_a_query_reach_its_section() {
    let rows = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/blast_formatter");
    for (archive, row) in [("l2q_bpng2", "l2q_bpng2_1"), ("l2q_bnpg1", "l2q_bnpg1_1")] {
        let bytes = std::fs::read(format!("{rows}/in/{archive}.asn")).unwrap();
        let line: Vec<std::ffi::OsString> = ["-archive", "-", "-outfmt", "1"]
            .iter()
            .map(Into::into)
            .collect();
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let status = super::super::run_with(&line, &mut &bytes[..], &mut out, &mut err);
        assert_eq!((status, err.as_slice()), (0, &b""[..]), "{row}");
        // NCBI's bytes with LOSAT's version statement (`crate::wording`).
        let ncbi = std::fs::read(format!("{rows}/ncbi/{row}.out")).unwrap();
        let ncbi = crate::wording::losat_output_bytes(&ncbi);
        assert!(out == *ncbi, "{row}:\n{}", String::from_utf8_lossy(&out));
    }
}
