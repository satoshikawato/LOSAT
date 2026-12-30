//! psiblast's PHI-BLAST search (`-phi_pattern`; line PS item PS8b) in process: the HSP numbers
//! that its formats give the observer, and what the search tells it of the whole hit list.

use super::support::{
    assert_tabular_ranges, field, reader_records, run_formats, search_database_alone, TempFasta,
};
use crate::api::local_blast::{
    run_local_blastp, FormatObserver, FormatOutput, FormatRefusal, HspIndex, OutputSink,
    PhiOccurrence, ReportOutputs,
};
use crate::api::QueryEnd;
use crate::blastinput::fasta_reader::ReaderConfig;
use crate::cli::{try_parse_from, Cli, Commands};

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:3572-3632
// The search gives a result set per pattern occurrence, and the call's hit list holds them one
// after the other, the query batches' in order (`ps8_q3.faa`: three batches, the second with three
// occurrences). A batch's report and an occurrence's table number their HSPs from 0; the observer
// gets each HSP by its index in the hit list (`FormatProbe::from_hsp`).
#[test]
fn a_phi_search_reports_each_hsp_by_its_index_in_the_hit_list() {
    let manifest = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let query = manifest.join("tests/fasta/psiblast/ps8_q3.faa");
    let [query_name, database, pattern] = [
        &query,
        &manifest.join("tests/db_search/paja"),
        &manifest.join("tests/fixtures/phi/c2c.pat"),
    ]
    .map(|path| path.display().to_string());
    let records = reader_records(&query, ReaderConfig::query("PSIBLAST", true, true));
    let run = run_formats(&["6", "7", "0"], true, |outputs| {
        let argv = [
            "losat",
            "psiblast",
            "-query",
            &query_name,
            "-db",
            &database,
            "-phi_pattern",
            &pattern,
        ];
        let cli: Cli = try_parse_from(argv).expect("argv");
        let Commands::Psiblast(args) = cli.command else {
            unreachable!("psiblast's arguments")
        };
        search_database_alone(
            Commands::Blastp(args.into_blastp_args()?),
            &records,
            &QueryEnd::Input,
            outputs,
        )
    });
    let hits = &run.hits;
    assert_eq!(
        hits.len(),
        66,
        "the HSPs of the three queries' five occurrences"
    );
    // outfmt 6 and 7: the rows in hit-list order, with the coordinates of their HSP.
    let rows = assert_tabular_ranges(&run, 0, Some(1), "psiblast -phi_pattern");
    assert_eq!(rows, hits.len(), "outfmt 6 rows");
    for &(hsp, start, end) in &run.ranges[0] {
        let (hit, row) = (&hits[hsp].hit, &run.outputs[0][start..end]);
        assert_eq!(
            [6, 7, 8, 9].map(|index| field(row, index)),
            [hit.q_start, hit.q_end, hit.s_start, hit.s_end].map(|value| value.to_string()),
            "outfmt 6 HSP {hsp} coordinates"
        );
    }
    // outfmt 0: the section of each HSP once, with its raw score.
    let mut seen = vec![false; hits.len()];
    for &(hsp, start, end) in &run.ranges[2] {
        assert!(
            !std::mem::replace(&mut seen[hsp], true),
            "outfmt 0: HSP {hsp} twice"
        );
        let section = std::str::from_utf8(&run.outputs[2][start..end]).expect("utf-8 section");
        assert!(
            section.contains(&format!("bits ({}),", hits[hsp].hit.raw_score)),
            "outfmt 0: the raw score of HSP {hsp}"
        );
    }
    assert!(seen.iter().all(|&seen| seen), "outfmt 0: a section per HSP");
}

/// What a call tells its observer of the whole hit list.
#[derive(Debug, Default, PartialEq)]
struct ListEvents {
    /// `phi_pattern_positions`, in the order of the calls.
    positions: Vec<(usize, Vec<u64>)>,
    /// `phi_occurrences`, a list for each call.
    occurrences: Vec<Vec<PhiOccurrence>>,
    /// `subject_scores`, a list for each call.
    scores: Vec<Vec<crate::report::subject_scores::SubjectScores>>,
    /// Whether a query's statistics came before the occurrences, as from a search in blocks.
    reports_first: bool,
}

impl FormatObserver for ListEvents {
    fn hsp_begin(&mut self, _format: usize, _hsp: HspIndex) {}
    fn hsp_end(&mut self, _format: usize, _hsp: HspIndex) {}
    fn query_stats(&mut self, _q_idx: usize, _stats: crate::report::blast_xml::XmlStats) {
        self.reports_first |= self.occurrences.is_empty();
    }
    fn wants_subject_scores(&self) -> bool {
        true
    }
    fn subject_scores(&mut self, scores: Vec<crate::report::subject_scores::SubjectScores>) {
        self.scores.push(scores);
    }
    fn phi_occurrences(&mut self, occurrences: Vec<PhiOccurrence>) {
        self.occurrences.push(occurrences);
    }
    fn phi_pattern_positions(&mut self, query: usize, positions: Vec<u64>) {
        self.positions.push((query, positions));
    }
}

// No NCBI counterpart: a `-phi_pattern` search with `-subject` over queries that make several
// blocks (`x_query_blocks.rs`) tells the observer what the search of all queries tells it: the
// result of each hit record once, before the records, and the pattern's positions in each query
// batch. The queries are copies of `ps8_e1_q3.faa`, whose record without letters names the hits of
// the query after it, so that a record's query and its result's differ. The reference is the same
// search with outfmt 10 too, which the block search declines (`x_query_block_plan`; not the BLAST
// archive: with a pattern it is a search of its own, `BlastpArgs::archive_joins`).
#[test]
fn a_phi_search_in_blocks_gives_each_hsp_its_pattern_occurrence() {
    let tests = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let config = || ReaderConfig::query("PSIBLAST", true, true);
    let fixture = |name: &str| reader_records(&tests.join("fasta/psiblast").join(name), config());
    let with_empty = fixture("ps8_e1_q3.faa");
    let named: Vec<(String, &[u8])> = (0..100)
        .flat_map(|copy| {
            (with_empty.iter().enumerate())
                .map(move |(index, record)| (format!("c{copy}q{index}"), record.seq()))
        })
        .collect();
    let letters: usize = named.iter().map(|(_, seq)| seq.len()).sum();
    // A block closes at the first batch end that reaches 50,000 letters.
    assert!(letters >= 2 * 60_000, "{letters} letters make two blocks");
    let records: Vec<(&str, &[u8])> = named.iter().map(|(id, seq)| (id.as_str(), *seq)).collect();
    let query = TempFasta::new("phi_blocks_query.faa", &records);
    let subject = tests.join("fasta/psiblast/ps8_q3.faa");
    let queries = reader_records(&query.0, config());
    let subjects = reader_records(&subject, ReaderConfig::subject("PSIBLAST", true, true));
    let [query_name, subject_name, pattern] =
        [&query.0, &subject, &tests.join("fixtures/phi/c2c.pat")]
            .map(|path| path.display().to_string());

    let call = |formats: &[&str]| {
        let argv = [
            "losat",
            "psiblast",
            "-query",
            &query_name,
            "-subject",
            &subject_name,
            "-phi_pattern",
            &pattern,
        ];
        let cli: Cli = try_parse_from(argv).expect("argv");
        let Commands::Psiblast(args) = cli.command else {
            unreachable!("psiblast's arguments")
        };
        let mut events = ListEvents::default();
        let mut hits: Vec<crate::report::PairwiseHit> = Vec::new();
        let mut on_hits = |all: std::sync::Arc<Vec<crate::report::PairwiseHit>>| {
            hits.extend_from_slice(&all);
        };
        let mut written = vec![Vec::new(); formats.len()];
        let mut diagnostics = Vec::new();
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: formats
                .iter()
                .zip(&mut written)
                .map(|(outfmt, bytes)| FormatOutput {
                    outfmt: outfmt.as_bytes(),
                    refusal: FormatRefusal::FailsCall,
                    sink: OutputSink::Writer(bytes),
                })
                .collect(),
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: Some(&mut on_hits),
            observer: Some(&mut events),
        };
        run_local_blastp(
            args.into_blastp_args().expect("arguments"),
            &queries,
            &QueryEnd::Input,
            &subjects,
            "",
            "",
            &mut outputs,
        )
        .expect("run_local");
        drop(outputs);
        (events, hits, written.swap_remove(0))
    };
    let (mut events, hits, rows) = call(&["6"]);
    assert!(
        std::mem::take(&mut events.reports_first),
        "a search in blocks"
    );
    assert_eq!(events.occurrences.len(), 1, "one call of phi_occurrences");
    let occurrences = &events.occurrences[0];
    assert!(!hits.is_empty(), "the fixture must produce hits");
    assert_eq!(occurrences.len(), hits.len(), "a result for each record");
    assert!(
        (hits.iter().zip(occurrences)).any(|(hit, result)| hit.hit.q_idx != result.query),
        "hits that the reports name by the record without letters"
    );
    let (all_events, all_hits, all_rows) = call(&["6", "10"]);
    assert_eq!(events, all_events);
    assert_eq!(format!("{hits:?}"), format!("{all_hits:?}"));
    assert!(rows == all_rows, "outfmt 6");
}
