//! The values of NCBI's description table on stream 15 (`emit_subject_scores`,
//! docs/web/abi_v2.md §8).

use std::collections::BTreeMap;

use super::psiblast_xml2_tests::{database_run, database_run_of, read};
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

/// The table of a record of stream 1 or 15: its pair (`pair`) and its PHI-BLAST pattern occurrence
/// (0 without one).
fn table_of(record: &str) -> ((usize, u32, u32), u32) {
    let occurrence = if record.contains("\"occurrence\":") {
        field(record, "occurrence").parse().unwrap()
    } else {
        0
    };
    (pair(record), occurrence)
}

/// Stream 15 of a run has one object for each pair of its HSP records, and in PHI-BLAST's round for
/// each pair and pattern occurrence, with the occurrence of the records, in the order of the first
/// records. The tests of the adapter's runs ask this of every run.
pub(super) fn assert_the_scores_follow_the_records(streams: &BTreeMap<u32, Vec<u8>>) {
    let mut seen = std::collections::HashSet::new();
    let pairs: Vec<_> = lines(streams, STREAM_HITS)
        .iter()
        .map(|record| table_of(record))
        .filter(|table| seen.insert(*table))
        .collect();
    let scored: Vec<_> = lines(streams, STREAM_SUBJECT_SCORES)
        .iter()
        .map(|object| table_of(object))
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

/// The objects of stream 15: the query, the subject, and what NCBI's `-sorthits` table of the
/// report writes for them (Max Score, Total Score, Query cover, E value, and Max Ident, which is
/// the identity as a whole number). The texts of an object are those of its numbers.
fn value_rows(streams: &BTreeMap<u32, Vec<u8>>) -> Vec<(usize, u32, [String; 5])> {
    lines(streams, STREAM_SUBJECT_SCORES)
        .iter()
        .map(|object| {
            let (q_idx, s_idx, _) = pair(object);
            let texts = &object[object.find("\"text\":").unwrap() + 7..];
            let identity: f64 = field(object, "percent_identity").parse().unwrap();
            assert_eq!(
                field(texts, "percent_identity"),
                format!("{identity:.2}%"),
                "{object}"
            );
            assert_eq!(
                field(texts, "query_cover"),
                format!("{}%", field(object, "query_cover")),
                "{object}"
            );
            let text = |name: &str| field(texts, name).to_string();
            (
                q_idx,
                s_idx,
                [
                    text("max_score"),
                    text("total_score"),
                    text("query_cover"),
                    text("e_value"),
                    format!("{}%", (0.5 + identity) as i64),
                ],
            )
        })
        .collect()
}

/// The rows of the table that a run of `words` with `-outfmt 0 -sorthits 0` writes, one query
/// after the other, without the titles.
fn own_table(words: &[&str], run: impl Fn(&[&str]) -> BTreeMap<u32, Vec<u8>>) -> Vec<[String; 5]> {
    let streams = run(&[words, &["-outfmt", "0", "-sorthits", "0"]].concat());
    table_rows(std::str::from_utf8(&streams[&0]).unwrap())
        .into_iter()
        .flatten()
        .map(
            |[_, max_score, total_score, query_cover, e_value, identity]| {
                [max_score, total_score, query_cover, e_value, identity]
            },
        )
        .collect()
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4261-4309
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:947-973
/// The values of every subject are those of NCBI BLAST+ 2.17.0's `-sorthits` table of the same
/// argv: the frozen outputs of the five programs (LOSAT/tests/outfmt0_manifest.tsv, the rows
/// `t1.*` of outfmt 0 with `-sorthits` 0 to 4 and `-sorthsps`), whose subjects have several HSPs,
/// both strands and exact copies, and `d63.bp.join.adjn.s3`, whose two subjects of one name
/// `-sorthits 3` puts next to each other: two rows, one for each record (blastp writes each hit as
/// its own record, #2709). BLAST+ writes the identity as a whole number.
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
        // A row's -num_alignments leaves its table as it is, and gives formats 6 and 7, whose
        // hit list the values follow, a shorter one than outfmt 0's.
        let mut words: Vec<&str> = argv.iter().map(String::as_str).collect();
        if let Some(alignments) = words.iter().position(|w| *w == "-num_alignments") {
            words.drain(alignments..alignments + 2);
        }
        let at = |flag: &str| words[words.iter().position(|w| *w == flag).unwrap() + 1];
        let subject = read(at("-subject"));
        // With -parse_deflines the table names a subject by the last part of its Seq-id
        // (`emb||LOCUSY` as LOCUSY), and two subjects whose ids NCBI takes for one share a row,
        // whose values stream 15 gives for each of them.
        let parsed = words.contains(&"-parse_deflines");
        let titles: Vec<String> = String::from_utf8(subject.clone())
            .unwrap()
            .lines()
            .filter_map(|line| line.strip_prefix('>'))
            .map(|title| title.split_whitespace().next().unwrap())
            .map(|id| match id.rsplit_once('|') {
                Some((_, name)) if parsed => name.to_string(),
                _ => id.to_string(),
            })
            .collect();
        let streams = registered_streams(&words, &read(at("-query")), &subject);
        let report = String::from_utf8(read(&format!("tests/fixtures/outfmt0/{id}.out"))).unwrap();
        let mut ncbi: Vec<(usize, [String; 6])> = table_rows(&report)
            .into_iter()
            .enumerate()
            .flat_map(|(query, rows)| rows.into_iter().map(move |row| (query, row)))
            .collect();
        let mut ours: Vec<(usize, [String; 6])> = value_rows(&streams)
            .into_iter()
            .map(|(q_idx, s_idx, values)| {
                let title = titles[s_idx as usize].clone();
                let [max_score, total_score, query_cover, e_value, identity] = values;
                (
                    q_idx,
                    [
                        title,
                        max_score,
                        total_score,
                        query_cover,
                        e_value,
                        identity,
                    ],
                )
            })
            .collect();
        ncbi.sort();
        ours.sort();
        if parsed {
            ours.dedup();
        }
        assert_eq!(ours, ncbi, "{id}");
        compared += ours.len();
    }
    assert!(compared > 500, "{compared} rows of {} tables", rows.len());
}

/// The runs of LOSAT Web have no `-sorthits`: their values are those of the table that the same
/// argv writes with `-sorthits 0` (`the_values_are_those_of_ncbis_table` holds the tables), in its
/// order. With `-query_loc`, too, whose cover is a part of the whole query.
#[test]
fn a_run_without_sorthits_has_the_values_of_the_table() {
    let rows = manifest_rows_with(|program, number, files, extra| {
        program != "psiblast"
            && number.is_empty()
            && files.is_empty()
            && extra.contains("-sorthits 0")
    });
    let programs: std::collections::BTreeSet<&str> =
        rows.iter().map(|(_, argv)| argv[0].as_str()).collect();
    assert_eq!(programs.len(), 5, "{programs:?}");
    for (id, argv) in &rows {
        let mut words: Vec<&str> = argv.iter().map(String::as_str).collect();
        for flag in ["-num_alignments", "-sorthits", "-outfmt"] {
            if let Some(at) = words.iter().position(|w| *w == flag) {
                words.drain(at..at + 2);
            }
        }
        let at = |flag: &str| read(words[words.iter().position(|w| *w == flag).unwrap() + 1]);
        let (query, subject) = (at("-query"), at("-subject"));
        let run = |words: &[&str]| registered_streams(words, &query, &subject);
        let whole = own_table(&words, run);
        words.extend(["-query_loc", "5-250"]);
        let part = own_table(&words, run);
        assert!(!part.is_empty() && part != whole, "{id}: the range");
        for (words, table) in [(&words[..words.len() - 2], whole), (&words[..], part)] {
            let values: Vec<[String; 5]> = value_rows(&run(words))
                .into_iter()
                .map(|(_, _, values)| values)
                .collect();
            assert_eq!(values, table, "{id}: {words:?}");
        }
    }
}

/// TBLASTX's identity is that of the letters that the search compared, also in a run without
/// `-sorthits`: two codons (AAY or GAY of the query, NNN of the subject) are X and X there, 41
/// identities of 41 (33%: the length counts in nucleotides), and B and X in the alignment, 39 of
/// 41 (32%). NCBI BLAST+ 2.17.0 writes 33% in the table of `-sorthits 0` and 39 of 41 (95%) over
/// the alignment.
#[test]
fn tblastx_has_the_identity_of_the_searched_letters() {
    let record = |name: &str, codons: &str| {
        let left = "ATGAAATGGCATTGCAACGATGAATACTTCCAGTGGCACCGTCTGCCGGGTACCGCTGTT";
        let right = "TCTAAATGGATCTGCCACTTCTACGAAATGCGTAACCAGGGTACCCTGCCGTGGTGC";
        format!(">{name}\n{left}{codons}{right}\n").into_bytes()
    };
    let (query, subject) = (record("q", "RAYRAY"), record("s", "NNNNNN"));
    let words = ["tblastx", "-query", "q", "-subject", "s", "-seg", "no"];
    let run = |words: &[&str]| registered_streams(words, &query, &subject);
    let table = own_table(&words, run);
    let values: Vec<[String; 5]> = value_rows(&run(&words))
        .into_iter()
        .map(|(_, _, values)| values)
        .collect();
    assert_eq!(values, table);
    assert_eq!(values.len(), 1);
    assert_eq!(values[0][4], "33%");
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:2200-2202
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4271-4274
/// With `-parse_deflines`, a query whose id repeats an earlier record's of its batch has that
/// record's length (`Length=`), and its cover is of that length: `q1 b` of 100 letters after
/// `q1 a` of 400 (tests/db_search/q1c/pf1r_bn.fna) is searched in the first 100 letters of `q1 a`,
/// and NCBI BLAST+ 2.17.0's table of `-outfmt 0 -sorthits 0` (with this `-subject`, and with
/// `-db tests/db_search/nslice`) writes 25% for both of its subjects, where its own 100 letters
/// would give 100% and 98%.
#[test]
fn a_repeated_query_id_has_the_cover_of_its_first_records_length() {
    let (query, subject) = (
        read("tests/db_search/q1c/pf1r_bn.fna"),
        read("tests/db_search/nslice.fna"),
    );
    let titles: Vec<String> = String::from_utf8(subject.clone())
        .unwrap()
        .lines()
        .filter_map(|line| line.strip_prefix('>'))
        .map(|title| title.split_whitespace().next().unwrap().to_string())
        .collect();
    let words = ["blastn", "-query", "q", "-subject", "s", "-parse_deflines"];
    let streams = registered_streams(&words, &query, &subject);
    let values: Vec<(usize, String, [String; 5])> = value_rows(&streams)
        .into_iter()
        .map(|(q_idx, s_idx, values)| (q_idx, titles[s_idx as usize].clone(), values))
        .collect();
    let ncbi = [
        (0, "a_l6k", ["739", "739", "100%", "0.0", "100%"]),
        (0, "a_mut_8pct", ["538", "538", "100%", "8e-156", "91%"]),
        (0, "b_p6k", ["516", "516", "100%", "4e-149", "91%"]),
        (1, "a_l6k", ["185", "185", "25%", "3e-50", "100%"]),
        (1, "a_mut_8pct", ["132", "132", "25%", "4e-34", "91%"]),
    ]
    .map(|(q_idx, title, values)| (q_idx, title.to_string(), values.map(str::to_string)));
    assert_eq!(values, ncbi);
}

/// Copies of one database record that follow each other in the hit list have one row in the
/// table, of the HSPs of all of them: each of the copies has its values. The rows are those of
/// NCBI BLAST+ 2.17.0 (`db.id.join.*.sh0.0` of LOSAT/tests/db_search_manifest, `-sorthits 0`), in
/// the five programs, which give the subjects' Seq-ids to the values each on its own.
#[test]
fn the_copies_of_a_record_have_the_values_of_their_row() {
    for (program, db, query) in [
        ("blastn", "njoin_abc", "njoin_q.fna"),
        ("blastp", "pjoin_abc", "pjoin_q.faa"),
        ("blastx", "pjoin_abc", "njoin_q.fna"),
        ("tblastn", "njoin_abc", "pjoin_q.faa"),
        ("tblastx", "njoin_abc", "njoin_q.fna"),
    ] {
        let db = format!("tests/db_search/ids/{db}");
        let query = format!("tests/db_search/ids/{query}");
        let (result, streams) = database_run(&[program, "-query", &query, "-db", &db], &query);
        result.unwrap();
        // Format 6 has a line for each HSP record, with the subject's name.
        let (named, records) = (lines(&streams, 6), lines(&streams, STREAM_HITS));
        assert_eq!(named.len(), records.len(), "{program}");
        let names: BTreeMap<u32, &str> = records
            .iter()
            .zip(&named)
            .map(|(record, line)| (pair(record).1, line.split('\t').nth(1).unwrap()))
            .collect();
        let values: Vec<(&str, [String; 5])> = value_rows(&streams)
            .into_iter()
            .map(|(_, s_idx, values)| (names[&s_idx], values))
            .collect();
        let rows: Vec<&[(&str, [String; 5])]> = values.chunk_by(|a, b| a.0 == b.0).collect();
        let report = format!("tests/fixtures/db_search/db.id.join.{program}.sh0.0.out");
        let ncbi = table_rows(&String::from_utf8(read(&report)).unwrap()).concat();
        assert_eq!(rows.len(), ncbi.len(), "{program}");
        for (copies, row) in rows.iter().zip(&ncbi) {
            for (name, values) in *copies {
                assert_eq!((*name, &values[..]), (&*row[0], &row[1..]), "{program}");
            }
        }
        // The databases hold JHA00001 three times, one of them before its twin JHA00006, and
        // JHA00003 twice, in two pieces of the query (tests/db_search/README.md,
        // `db.id.join.*`).
        let mut joined: Vec<(&str, usize)> = rows
            .iter()
            .filter(|copies| copies.len() > 1)
            .map(|copies| (copies[0].0, copies.len()))
            .collect();
        joined.sort_unstable();
        assert_eq!(joined, [("JHA00001.1", 2), ("JHA00003.1", 2)], "{program}");
    }
}

/// Copies of one database record that only `-sorthits` puts next to each other have one row in
/// the table, of the HSPs of both: each copy has that row's values. The rows are those of NCBI
/// BLAST+ 2.17.0 (`db.sortjoin.*.sh2.0` of LOSAT/tests/db_search_manifest, `-sorthits 2`), in the
/// five programs. Stream 15 is in the order of the search, the table in that of the sort, so the
/// two are compared by the subjects' names.
#[test]
fn the_copies_that_the_sort_puts_together_have_the_values_of_their_row() {
    for (program, db, query) in [
        ("blastn", "nsort_ab", "nsort_q.fna"),
        ("blastp", "psort_ab", "psort_q.faa"),
        ("blastx", "psort_ab", "nsort_q.fna"),
        ("tblastn", "nsort_ab", "psort_q.faa"),
        ("tblastx", "nsort_ab", "nsort_q.fna"),
    ] {
        let db = format!("tests/db_search/ids/{db}");
        let query = format!("tests/db_search/ids/{query}");
        let words = [program, "-query", &query, "-db", &db, "-sorthits", "2"];
        let (result, streams) = database_run(&words, &query);
        result.unwrap();
        // Format 6 has a line for each HSP record, with the subject's name.
        let (named, records) = (lines(&streams, 6), lines(&streams, STREAM_HITS));
        assert_eq!(named.len(), records.len(), "{program}");
        let names: BTreeMap<u32, String> = records
            .iter()
            .zip(&named)
            .map(|(record, line)| (pair(record).1, line.split('\t').nth(1).unwrap().to_string()))
            .collect();
        let report = format!("tests/fixtures/db_search/db.sortjoin.{program}.sh2.0.out");
        let ncbi: BTreeMap<String, Vec<String>> =
            table_rows(&String::from_utf8(read(&report)).unwrap())
                .concat()
                .into_iter()
                .map(|[name, values @ ..]| (name, values.to_vec()))
                .collect();
        let mut copies = BTreeMap::new();
        for (_, s_idx, values) in value_rows(&streams) {
            let name = &names[&s_idx];
            assert_eq!(Some(&values.to_vec()), ncbi.get(name), "{program} {name}");
            *copies.entry(name.clone()).or_insert(0) += 1;
        }
        // The databases hold JHS00001 twice, apart in the search, next to each other in the
        // sort (tests/db_search/README.md, `db.sortjoin.*`).
        assert_eq!(
            copies.keys().collect::<Vec<_>>(),
            ncbi.keys().collect::<Vec<_>>()
        );
        assert_eq!(copies["JHS00001.1"], 2, "{program}");
    }
}

/// BLASTX searches a database for one batch of queries (10,002 letters) after the other: the
/// subjects of a later batch's values are counted as those of its HSP records
/// (`assert_the_scores_follow_the_records`), also where they are not the first batch's.
#[test]
fn the_values_of_a_later_batch_of_queries_name_the_runs_subjects() {
    let queries = read("tests/db_search/bslice_q.fna");
    let second = 1 + queries[1..].iter().position(|byte| *byte == b'>').unwrap();
    // The two queries fill the first batch; the second batch searches the second query again.
    let queries = [&queries[..], &queries[second..]].concat();
    let words = ["blastx", "-query", "q", "-db", "tests/db_search/bslice"];
    let (result, streams) = database_run_of(&words, &queries);
    result.unwrap();
    let mut found: BTreeMap<usize, Vec<(u32, [String; 5])>> = BTreeMap::new();
    for (q_idx, s_idx, values) in value_rows(&streams) {
        found.entry(q_idx).or_default().push((s_idx, values));
    }
    assert_eq!(found[&1], found[&2]);
    assert_ne!(found[&0][0].0, found[&2][0].0, "the first subjects");
}

/// A subject whose read throws in NCBI's table (BLASTX's ungapped HSPs of no length) has nulls.
#[test]
fn a_subject_whose_row_is_refused_has_nulls() {
    let query = "tests/fasta/outfmt0/x2g_f0616_q.fna";
    let (result, streams) = database_run(
        &[
            "blastx",
            "-query",
            query,
            "-db",
            "tests/db_search/x2g_f0616",
            "-ungapped",
            "-window_size",
            "0",
            "-comp_based_stats",
            "0",
            "-seg",
            "no",
            "-word_size",
            "5",
            "-threshold",
            "2",
            "-evalue",
            "1e5",
            "-outfmt",
            "6",
        ],
        query,
    );
    result.unwrap();
    assert_eq!(
        lines(&streams, STREAM_SUBJECT_SCORES),
        [concat!(
            "{\"q_idx\":0,\"s_idx\":0,\"max_score\":null,\"total_score\":null,\"e_value\":null,",
            "\"percent_identity\":null,\"query_cover\":null,\"text\":null}",
        )]
    );
}

/// Database sequences whose Seq-align ids NCBI BLAST+ takes for one sequence but that are not
/// copies of one record (gb|AF000040.1| and gb|AF000040| of njoined) are one row of NCBI's table:
/// each has that row's values, those of NCBI BLAST+ 2.17.0 (`joined.blastn` of
/// LOSAT/tests/fixtures/db_search/joined_rows.ncbi.txt), also where format 0 has a search of its
/// own: `-num_descriptions` and `-num_alignments` give it a hit list size other than the tabular
/// formats' (`search_groups`). The run writes its tabular streams. A run whose own format is 0
/// writes the names and the letters of the two and is refused, as outfmt 5 is (manifest row
/// db.id.blastn.joined.5.reject's `expect:`).
#[test]
fn database_sequences_joined_but_not_copies_have_the_values_of_their_row() {
    let query = "tests/seqid/fasta/qnucl.fa";
    let words = |outfmt| {
        let db = "tests/db_search/ids/njoined";
        ["blastn", "-query", query, "-db", db, "-outfmt", outfmt]
    };
    let frozen = read("tests/fixtures/db_search/joined_rows.ncbi.txt");
    let frozen = std::str::from_utf8(&frozen).unwrap();
    let (_, section) = frozen.split_once("[joined.blastn]\n").unwrap();
    let (section, _) = section.split_once("\n[").unwrap();
    let ncbi = table_rows(section).concat();
    let [[_, cells @ ..]] = &ncbi[..] else {
        panic!("{ncbi:?}");
    };
    let sizes = ["-num_descriptions", "10", "-num_alignments", "10"];
    for sizes in [&[][..], &sizes] {
        let (result, streams) = database_run(&[&words("6")[..], sizes].concat(), query);
        result.unwrap();
        assert_eq!(
            value_rows(&streams),
            [(0, 1, cells.clone()), (0, 0, cells.clone())],
            "{sizes:?}"
        );
        let records = lines(&streams, STREAM_HITS).len();
        assert!(records > 0, "{sizes:?}");
        for tabular in [6, 7] {
            let hits = lines(&streams, tabular)
                .iter()
                .filter(|line| !line.starts_with('#'))
                .count();
            assert_eq!(hits, records, "{sizes:?}: stream {tabular}");
        }
        assert!(!streams[&STREAM_ARCHIVE].is_empty(), "{sizes:?}");
        let error = database_run(&[&words("0")[..], sizes].concat(), query)
            .0
            .unwrap_err();
        assert!(
            error.contains("have Seq-align ids that NCBI BLAST+ takes for one sequence"),
            "{error}"
        );
    }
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
/// null, and a number that is not finite is null as in the HSP records, with NCBI's text; a cover
/// of a query without letters is null, with the text `N/A`.
#[test]
fn a_subject_without_a_row_has_nulls() {
    use losat::web_adapter::{SubjectScores, TableRow};
    let mut recorder = RangeRecorder::new(vec![6], vec![Arc::new(AtomicU64::new(0))]);
    assert!(recorder.wants_subject_scores());
    recorder.subject_scores(vec![
        SubjectScores {
            q_idx: 1,
            s_idx: 4,
            occurrence: None,
            row: None,
        },
        SubjectScores {
            q_idx: 1,
            s_idx: 2,
            occurrence: None,
            row: Some(TableRow::from_parts(
                f64::INFINITY,
                1234.5,
                Some(7),
                1e-200,
                99.895,
            )),
        },
        // A PHI-BLAST table under a query without letters (decision D-78-Q2): no cover, whose
        // text is NCBI's tabular `qcovs` there.
        SubjectScores {
            q_idx: 1,
            s_idx: 5,
            occurrence: Some(1),
            row: Some(TableRow::from_parts(60.5, 110.5, None, 1e-7, 99.0)),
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
            "{\"q_idx\":2,\"s_idx\":5,\"occurrence\":1,\"max_score\":60.5,\"total_score\":110.5,",
            "\"e_value\":1e-7,\"percent_identity\":99.0,\"query_cover\":null,\"text\":{",
            "\"max_score\":\"60.5\",\"total_score\":\"110\",\"query_cover\":\"N/A\",",
            "\"e_value\":\"1e-07\",\"percent_identity\":\"99.00%\"}}\n",
        )
    );
    // The search that writes outfmt 0 alone has no HSP records, and asks for no values.
    assert!(!RangeRecorder::new(vec![0], vec![Arc::new(AtomicU64::new(0))]).wants_subject_scores());
}
