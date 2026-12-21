//! The values of NCBI's description table on stream 15 (`emit_subject_scores`,
//! docs/web/abi_v2.md §8).

use std::collections::BTreeMap;

use super::psiblast_xml2_tests::{database_run, read};
use super::tests::{manifest_rows_with, registered_streams};
use super::*;

/// The lines of the JSON Lines stream `stream`.
fn lines(streams: &BTreeMap<u32, Vec<u8>>, stream: u32) -> Vec<String> {
    let bytes = streams.get(&stream).map_or(&[][..], Vec::as_slice);
    std::str::from_utf8(bytes)
        .unwrap()
        .lines()
        .map(str::to_string)
        .collect()
}

/// The value of the first field `name` of the JSON object `object`, a string without its quotes
/// (no string read here holds an escape).
fn field<'a>(object: &'a str, name: &str) -> &'a str {
    let name = format!("\"{name}\":");
    let at = object
        .find(&name)
        .unwrap_or_else(|| panic!("{name} in {object}"))
        + name.len();
    let value = &object[at..];
    match value.strip_prefix('"') {
        Some(string) => &string[..string.find('"').unwrap()],
        None => &value[..value.find([',', '}']).unwrap()],
    }
}

/// The pair of a record of stream 1 or 15: `q_idx`, `s_idx` and `round` (0 without one).
fn pair(record: &str) -> (usize, u32, u32) {
    let round = if record.contains("\"round\":") {
        field(record, "round").parse().unwrap()
    } else {
        0
    };
    (
        field(record, "q_idx").parse().unwrap(),
        field(record, "s_idx").parse().unwrap(),
        round,
    )
}

/// Stream 15 of a run has one object for each pair of its HSP records, in the order of the pairs'
/// first records. The tests of the adapter's runs ask this of every run.
pub(super) fn assert_the_scores_follow_the_records(streams: &BTreeMap<u32, Vec<u8>>) {
    let mut seen = std::collections::HashSet::new();
    let pairs: Vec<_> = lines(streams, STREAM_HITS)
        .iter()
        .map(|record| pair(record))
        .filter(|pair| seen.insert(*pair))
        .collect();
    let scored: Vec<_> = lines(streams, STREAM_SUBJECT_SCORES)
        .iter()
        .map(|object| pair(object))
        .collect();
    assert_eq!(scored, pairs, "the pairs of stream 15");
}

/// The rows of the `-sorthits` tables of NCBI's outfmt 0 report `report`, by query: the first word
/// of the title, then Max Score, Total Score, Query cover, E value and Max Ident.
fn table_rows(report: &str) -> Vec<Vec<[String; 6]>> {
    let mut queries: Vec<Vec<[String; 6]>> = Vec::new();
    let mut table = false;
    let mut report = report.lines();
    while let Some(line) = report.next() {
        if line.starts_with("Query= ") {
            queries.push(Vec::new());
        } else if line.starts_with("Sequences producing significant alignments:") {
            assert!(line.trim_end().ends_with("Ident"), "{line}");
            assert_eq!(report.next(), Some(""));
            table = true;
        } else if table && line.is_empty() {
            table = false;
        } else if table {
            let words: Vec<&str> = line.split_whitespace().collect();
            let cover = words.iter().rposition(|word| word.ends_with('%')).unwrap();
            let cover = words[..cover]
                .iter()
                .rposition(|word| word.ends_with('%'))
                .unwrap();
            queries.last_mut().unwrap().push(
                [
                    words[0],
                    words[cover - 2],
                    words[cover - 1],
                    words[cover],
                    words[cover + 1],
                    words[words.len() - 1],
                ]
                .map(str::to_string),
            );
        }
    }
    queries
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4261-4309
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:947-973
/// The values of every subject are those of NCBI BLAST+ 2.17.0's `-sorthits` table of the same
/// argv: the frozen outputs of the five programs (LOSAT/tests/outfmt0_manifest.tsv, the rows
/// `t1.*` of outfmt 0 with `-sorthits` 0 to 4 and `-sorthsps`), whose subjects have several HSPs,
/// both strands and exact copies. BLAST+ writes the identity as a whole number.
#[test]
fn the_values_are_those_of_ncbis_table() {
    // `psiblast` takes -sorthits and writes its table without the columns.
    let rows = manifest_rows_with(|program, number, files, extra| {
        program != "psiblast"
            && number.is_empty()
            && files.is_empty()
            && extra.contains("-sorthits")
    });
    let programs: std::collections::BTreeSet<&str> =
        rows.iter().map(|(_, argv)| argv[0].as_str()).collect();
    assert_eq!(programs.len(), 5, "{programs:?}");
    let mut compared = 0;
    for (id, argv) in &rows {
        // The rows' -num_alignments leaves their table as it is, and gives formats 6 and 7, whose
        // hit list the values follow, a shorter one than outfmt 0's.
        let mut words: Vec<&str> = argv.iter().map(String::as_str).collect();
        let alignments = words.iter().position(|w| *w == "-num_alignments").unwrap();
        words.drain(alignments..alignments + 2);
        let at = |flag: &str| words[words.iter().position(|w| *w == flag).unwrap() + 1];
        let subject = read(at("-subject"));
        let titles: Vec<String> = String::from_utf8(subject.clone())
            .unwrap()
            .lines()
            .filter_map(|line| line.strip_prefix('>'))
            .map(|title| title.split_whitespace().next().unwrap().to_string())
            .collect();
        let streams = registered_streams(&words, &read(at("-query")), &subject);
        let report = String::from_utf8(read(&format!("tests/fixtures/outfmt0/{id}.out"))).unwrap();
        let mut ncbi: Vec<(usize, [String; 6])> = table_rows(&report)
            .into_iter()
            .enumerate()
            .flat_map(|(query, rows)| rows.into_iter().map(move |row| (query, row)))
            .collect();
        let mut ours: Vec<(usize, [String; 6])> = lines(&streams, STREAM_SUBJECT_SCORES)
            .iter()
            .map(|object| {
                let (q_idx, s_idx, _) = pair(object);
                let texts = &object[object.find("\"text\":").unwrap() + 7..];
                let identity: f64 = field(object, "percent_identity").parse().unwrap();
                assert_eq!(
                    field(texts, "percent_identity"),
                    format!("{identity:.2}%"),
                    "{id}: {object}"
                );
                assert_eq!(
                    field(texts, "query_cover"),
                    format!("{}%", field(object, "query_cover")),
                    "{id}: {object}"
                );
                (
                    q_idx,
                    [
                        titles[s_idx as usize].clone(),
                        field(texts, "max_score").to_string(),
                        field(texts, "total_score").to_string(),
                        field(texts, "query_cover").to_string(),
                        field(texts, "e_value").to_string(),
                        format!("{}%", (0.5 + identity) as i64),
                    ],
                )
            })
            .collect();
        ncbi.sort();
        ours.sort();
        assert_eq!(ours, ncbi, "{id}");
        compared += ours.len();
    }
    assert!(compared > 500, "{compared} rows of {} tables", rows.len());
}

/// Each round of `psiblast` has the values of its own hit list, with the round: the highest and
/// the total bit score of the round's HSP records of the subject.
#[test]
fn psiblast_gives_the_values_of_each_round() {
    let (result, streams) = database_run(
        &[
            "psiblast",
            "-query",
            "tests/fasta/psiblast/two.faa",
            "-db",
            "tests/db_search/paja",
            "-num_iterations",
            "3",
        ],
        "tests/fasta/psiblast/two.faa",
    );
    result.unwrap();
    let mut bits: BTreeMap<(usize, u32, u32), Vec<f64>> = BTreeMap::new();
    for record in lines(&streams, STREAM_HITS) {
        bits.entry(pair(&record))
            .or_default()
            .push(field(&record, "bit_score").parse().unwrap());
    }
    let scores = lines(&streams, STREAM_SUBJECT_SCORES);
    for object in &scores {
        let bits = &bits[&pair(object)];
        let max = bits.iter().copied().fold(0.0, f64::max);
        let total: f64 = bits.iter().sum();
        assert_eq!(field(object, "max_score"), format!("{max:?}"), "{object}");
        assert_eq!(
            field(object, "total_score"),
            format!("{total:?}"),
            "{object}"
        );
    }
    let rounds: std::collections::BTreeSet<u32> =
        scores.iter().map(|object| pair(object).2).collect();
    assert!(rounds.len() > 1, "{rounds:?}");
}

/// A subject for which NCBI's table has no row (its reads throw) has its pair with every value
/// null, and a number that is not finite is null as in the HSP records, with NCBI's text.
#[test]
fn a_subject_without_a_row_has_nulls() {
    use losat::web_adapter::{SubjectScores, TableRow};
    let mut recorder = RangeRecorder::new(vec![6], vec![Arc::new(AtomicU64::new(0))]);
    assert!(recorder.wants_subject_scores());
    recorder.subject_scores(vec![
        SubjectScores {
            q_idx: 1,
            s_idx: 4,
            row: None,
        },
        SubjectScores {
            q_idx: 1,
            s_idx: 2,
            row: Some(TableRow {
                max_score: f64::INFINITY,
                total_score: 1234.5,
                query_cover: 7,
                e_value: 1e-200,
                percent_identity: 99.895,
            }),
        },
    ]);
    crate::emit::EMITTED.with(|emitted| emitted.borrow_mut().clear());
    // The second searched query is the third registered one. The scores above 99999 are C's
    // `%5.3le`, five characters wide.
    emit_subject_scores(&recorder, Some(&[0, 2]));
    let emitted = crate::emit::EMITTED.with(|emitted| emitted.borrow().clone());
    assert_eq!(emitted.len(), 1);
    assert_eq!(emitted[0].0, STREAM_SUBJECT_SCORES);
    assert_eq!(
        std::str::from_utf8(&emitted[0].1).unwrap(),
        concat!(
            "{\"q_idx\":2,\"s_idx\":4,\"max_score\":null,\"total_score\":null,\"e_value\":null,",
            "\"percent_identity\":null,\"query_cover\":null,\"text\":null}\n",
            "{\"q_idx\":2,\"s_idx\":2,\"max_score\":null,\"total_score\":1234.5,\"e_value\":1e-200,",
            "\"percent_identity\":99.895,\"query_cover\":7,\"text\":{\"max_score\":\"  inf\",",
            "\"total_score\":\"1234\",\"query_cover\":\"7%\",\"e_value\":\"0.0\",",
            "\"percent_identity\":\"99.89%\"}}\n",
        )
    );
    // The search that writes outfmt 0 alone has no HSP records, and asks for no values.
    assert!(!RangeRecorder::new(vec![0], vec![Arc::new(AtomicU64::new(0))]).wants_subject_scores());
}
