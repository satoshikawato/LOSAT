//! The records of deltablast's rounds (`RangeRecorder`, `Parts`) against the rows of its report.
//! The library has no entry for deltablast yet, so the driver is `collect_one`'s in small.

use super::*;
use crate::api::local_blast::FormatRefusal;
use crate::api::read_fasta;
use crate::api::view::query_hits;
use crate::report::outfmt6::{format_bitscore_ncbi, format_evalue_ncbi_tabular};

/// The report's columns, those of `row_of`.
const COLUMNS: &str = "6 qaccver saccver length nident positive mismatch gapopen gaps qlen slen \
                       qstart qend sstart send score bitscore evalue pident";

/// The row of `hsp` in the report.
fn row_of(hsp: &HspRecord) -> String {
    let ids = [&hsp.query_id, &hsp.subject_id].map(|id| id.to_str().expect("an ASCII id"));
    let numbers = [
        hsp.length as i64,
        hsp.num_ident as i64,
        hsp.num_positives as i64,
        hsp.mismatch,
        hsp.gap_open as i64,
        hsp.gaps as i64,
        hsp.query_length as i64,
        hsp.subject_length as i64,
        hsp.q_start as i64,
        hsp.q_end as i64,
        hsp.s_start as i64,
        hsp.s_end as i64,
        i64::from(hsp.raw_score),
    ]
    .map(|number| number.to_string());
    format!(
        "{}\t{}\t{}\t{}\t{:.3}\n",
        ids.join("\t"),
        numbers.join("\t"),
        format_bitscore_ncbi(hsp.bit_score),
        format_evalue_ncbi_tabular(hsp.e_value),
        hsp.percent_identity()
    )
}

/// The report of deltablast's search `argv` of `inputs`, and with `recorded` what the library's
/// records are made of: the recorder and the hit lists.
fn search(
    argv: &[&str],
    inputs: Inputs<'_>,
    recorded: bool,
) -> (Vec<u8>, RangeRecorder, Vec<Arc<Vec<PairwiseHit>>>) {
    let command = crate::cli::try_parse_from(argv.iter().copied()).expect("argv");
    let Commands::Deltablast(args) = command.command else {
        unreachable!("deltablast's arguments");
    };
    let args = args.into_blastp_args().expect("deltablast's arguments");
    let mut writer = CountingWriter::new();
    let mut recorder = RangeRecorder::new(vec![writer.position.clone()], true);
    let mut lists: Vec<Arc<Vec<PairwiseHit>>> = Vec::new();
    {
        let mut on_hits = |hits| lists.push(hits);
        let mut diagnostics = io::sink();
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            formats: vec![FormatOutput {
                outfmt: COLUMNS.as_bytes(),
                refusal: FormatRefusal::FailsCall,
                sink: OutputSink::Writer(&mut writer),
            }],
            diagnostics: &mut diagnostics,
            later_warnings: None,
            html_posts: None,
            hits: None,
            observer: None,
        };
        if recorded {
            outputs.hits = Some(&mut on_hits);
            outputs.observer = Some(&mut recorder);
        }
        let (query, end) = (inputs.query, inputs.end());
        let result = if args.db.is_some() {
            let mut databases = HeldDatabases::default();
            let settings = ApplicationSettings::default();
            run_local_database_blastp(
                args,
                query,
                end,
                settings,
                &mut databases.blastp,
                &mut outputs,
            )
        } else {
            // `run_local_blastp` gives the domain search no application settings yet.
            crate::algorithm::blastp::blast_engine::run_delta_subjects(
                args,
                query,
                end,
                inputs.subject,
                &mut outputs,
            )
        };
        result.expect("the search");
    }
    (writer.bytes, recorder, lists)
}

/// The searches, `<query> <-db or -subject> <its name> [options]`, of the files of
/// `tests/db_search/delta`, and whether they have hits.
const CASES: &[(&str, bool)] = &[
    ("q_serpin.faa -db dbs", true),
    ("q_serpin.faa -db dbs -show_domain_hits", true),
    ("q_serpin.faa -db dbs -num_iterations 3", true),
    ("q_three.faa -db dbs -num_iterations 0", true),
    (
        "q_three.faa -db dbs -num_iterations 0 -show_domain_hits",
        true,
    ),
    // Two query batches.
    ("q_batch2.faa -db dbs -show_domain_hits", true),
    // A query without domain hits, and one without any hit.
    ("q_rnd.faa -db dbs -show_domain_hits", true),
    ("q_none.faa -db dbs -show_domain_hits", false),
    // One record, a few, twelve. (`-show_domain_hits` takes no `-subject`.)
    ("q_serpin.faa -subject subj_nohit.faa", true),
    ("q_serpin.faa -subject subj_nohit.faa -evalue 1e-100", false),
    // The second of the three records has no hit.
    ("q_serpin.faa -subject subj_mix.faa -evalue 1e-10", true),
    ("q_three.faa -subject subj_win12.faa", true),
    ("q_three.faa -subject subj_mix.faa -num_iterations 0", true),
    (
        "q_serpin.faa -subject subj_serpin.faa -num_iterations 3",
        true,
    ),
];

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-417
#[test]
fn the_records_are_the_rows_of_every_round_and_no_row_of_a_domain_section() {
    let mut later_rounds = Vec::new();
    for &(case, has_hits) in CASES {
        let words: Vec<&str> = case.split(' ').collect();
        let (query_name, against, options) = (words[0], words[1], &words[3..]);
        let path = |name: &str| format!("tests/db_search/delta/{name}");
        let (query, target) = (path(query_name), path(words[2]));
        let rpsdb = path("deltatest");
        let mut argv = vec!["losat", "deltablast", "-query", &query, against, &target];
        argv.extend(["-rpsdb", &rpsdb, "-outfmt", COLUMNS]);
        argv.extend(options);
        let read = |role: Role, file: &str| {
            let bytes = std::fs::read(file).expect(file);
            read_fasta(Program::Psiblast, role, &bytes).expect(file)
        };
        let queries = read(Role::Query, &query);
        let subjects = match against {
            "-subject" => read(Role::Subject, &target),
            _ => Vec::new(),
        };
        let inputs = match against {
            "-subject" => Inputs::new(&queries, &subjects),
            _ => Inputs::database(&queries, &target),
        };

        let (report, mut recorder, lists) = search(&argv, inputs, true);
        assert_eq!(recorder.fault, None, "{case}");
        let (finished, rows) = recorder
            .parts
            .finish_with_rows(Program::Psiblast, inputs, lists, None, None, 0)
            .expect(case);
        let hsps = &finished.hsps;
        assert_eq!(!hsps.is_empty(), has_hits, "{case}");

        // Each record has the values of its own row.
        let mut places = Vec::new();
        for &(part, length) in &finished.lengths {
            places.extend(RangeRecorder::places(&mut recorder.spans, part, 0, length));
        }
        assert_eq!(places.len(), hsps.len(), "{case}");
        for (hsp, place) in hsps.iter().zip(places) {
            let row = &report[place.expect("a row of the record")];
            let row = std::str::from_utf8(row).expect("a row of ASCII letters");
            assert_eq!(row, row_of(hsp), "{case}: record {}", hsp.index);
        }

        // By query, round and, in round 1, `-subject` record; ranks count in the round.
        let round_of = |hsp: &HspRecord| (hsp.q_idx, hsp.round);
        for (at, hsp) in hsps.iter().enumerate() {
            let before = &hsps[..at];
            let rank = before
                .iter()
                .filter(|hsp_before| round_of(hsp_before) == round_of(hsp));
            assert_eq!((hsp.index, hsp.rank), (at, rank.count()), "{case}");
            let Some(last) = before.last() else { continue };
            assert!(round_of(last) <= round_of(hsp), "{case}: record {at}");
            if against == "-subject" && hsp.round == 1 && round_of(last) == round_of(hsp) {
                assert!(last.s_idx <= hsp.s_idx, "{case}: record {at}");
            }
        }

        // The views by query, the rounds and the rows of the description table.
        let by_query = (0..queries.len()).map(|query| query_hits(hsps, query, None, None).hsps);
        let by_query: usize = by_query.map(<[HspRecord]>::len).sum();
        assert_eq!(by_query, hsps.len(), "{case}");
        assert_eq!(finished.rounds.len(), queries.len(), "{case}");
        for (query, rounds) in finished.rounds.iter().enumerate() {
            let found = hsps.iter().filter(|hsp| hsp.q_idx == query);
            let last = found.map(|hsp| hsp.round as usize).max().unwrap_or(1);
            assert!(rounds.stats.len() >= last, "{case}: query {query}");
            match options
                .iter()
                .position(|option| *option == "-num_iterations")
            {
                None => assert_eq!(rounds.stats.len(), 1, "{case}: query {query}"),
                Some(at) if last > 1 => later_rounds.push((against, options[at + 1])),
                Some(_) => {}
            }
        }
        let subjects = hsps
            .chunk_by(|left, right| (round_of(left), left.s_idx) == (round_of(right), right.s_idx));
        let subjects: Vec<usize> = subjects.map(|hsps| hsps[0].index).collect();
        let rows: Vec<usize> = rows.iter().map(|row| row.first).collect();
        assert_eq!(rows, subjects, "{case}");

        // The rows of no record are those of the domain sections.
        let lines = report.split(|&byte| byte == b'\n');
        let written = lines.filter(|line| line.contains(&b'\t')).count();
        let sections = options.contains(&"-show_domain_hits")
            && !["q_rnd.faa", "q_none.faa"].contains(&query_name);
        assert_eq!(written > hsps.len(), sections, "{case}");

        // The records change no byte of the report.
        let (plain, ..) = search(&argv, inputs, false);
        assert!(plain == report, "{case}: the report without the records");
    }
    for rounds in [
        ("-db", "0"),
        ("-db", "3"),
        ("-subject", "0"),
        ("-subject", "3"),
    ] {
        assert!(later_rounds.contains(&rounds), "{rounds:?}: a later round");
    }
}
