//! Refusals of `-db` library calls that every program makes alike:
//! - `run_local` refuses `-db` with one text (`RUN_LOCAL_DB_REFUSAL`) before it writes anything:
//!   it searches the caller's subject records, and a `-db` search runs through the program's
//!   `run_local_database`. No NCBI counterpart: the caller contract of LOSAT's entries.
//! - the description tables' refusal of a database sequence whose display id finds a query, beside
//!   outfmt 5, whose scope holds the queries of every batch (line RG item X7-2h).
//! - outfmt 5's find of a later query batch's query by a database sequence's own Seq-align id,
//!   refused only where that query is not the sequence's own record (a self-search, line RG-XT
//!   item X7-2h-V3), also in psiblast's and deltablast's one query a batch (line RG-XT item
//!   x2d-f4-psi-round-scope-refusal).

use super::blastp::{command_line_error, drawn_protein};
use super::support::{
    assert_formats_as_alone, assert_formats_as_alone_with, assert_owned_formats_as_alone,
    assert_receivers_as_alone, call_with_receivers_as_alone, search_refusing, temp_path, TempFasta,
};
use crate::api::local_blast::{
    run_local_blastn, run_local_blastp, run_local_blastx, run_local_tblastn, run_local_tblastx,
    OutputSink, ReportOutputs,
};
use crate::api::QueryEnd;
use crate::cli::{try_parse_from, Cli, Commands};
use crate::lib_child_support;

#[test]
fn every_program_refuses_db_in_run_local_with_one_text() {
    for program in ["blastn", "blastp", "blastx", "tblastn", "tblastx"] {
        for outfmt in ["6", "11"] {
            let label = format!("{program} outfmt {outfmt}");
            let cli: Cli = try_parse_from(["losat", program, "-query", "q", "-db", "nt"])
                .unwrap_or_else(|error| panic!("{label}: {error}"));
            let (mut sink, mut diagnostics) = (Vec::new(), Vec::new());
            let result = {
                let mut outputs =
                    ReportOutputs::single(outfmt, OutputSink::Writer(&mut sink), &mut diagnostics);
                let end = QueryEnd::Input;
                match cli.command {
                    Commands::Blastn(args) => run_local_blastn(args, &[], &end, &[], &mut outputs),
                    Commands::Blastp(args) => {
                        run_local_blastp(args, &[], &end, &[], "", "", &mut outputs)
                    }
                    Commands::Blastx(args) => run_local_blastx(args, &[], &end, &[], &mut outputs),
                    Commands::Tblastn(args) => {
                        run_local_tblastn(args, &[], &end, &[], &mut outputs)
                    }
                    Commands::Tblastx(args) => {
                        run_local_tblastx(args, &[], &end, &[], &mut outputs)
                    }
                    _ => unreachable!("a search program"),
                }
            };
            assert_eq!(
                format!("{:#}", result.expect_err(&label)),
                "-db (a database search) is run by run_local_database, not run_local",
                "{label}"
            );
            assert!(sink.is_empty() && diagnostics.is_empty(), "{label}");
        }
    }
}

/// A `-db` search of each program whose query of the sequence `hit` finds one database sequence,
/// whose only other id than its GI is its display id (`gi|91|<id>`): a protein, or its codons
/// (`codons`), as the program's query and database are.
struct DisplayIdSearch {
    program: &'static str,
    /// Whether the query and the database sequence are nucleotide sequences.
    nucleotide: (bool, bool),
    /// The letters that fill the program's first query batch after a first record's sequence
    /// (`with_padded_first_record`).
    pad: (u8, usize),
}

const DISPLAY_ID_SEARCHES: [DisplayIdSearch; 5] = [
    DisplayIdSearch {
        program: "blastp",
        nucleotide: (false, false),
        pad: (b'X', 10_000),
    },
    DisplayIdSearch {
        program: "blastn",
        nucleotide: (true, true),
        pad: (b'N', 5_000),
    },
    DisplayIdSearch {
        program: "blastx",
        nucleotide: (true, false),
        pad: (b'N', 10_002),
    },
    DisplayIdSearch {
        program: "tblastn",
        nucleotide: (false, true),
        pad: (b'X', 20_000),
    },
    DisplayIdSearch {
        program: "tblastx",
        nucleotide: (true, true),
        pad: (b'N', 10_002),
    },
];

/// A codon of each letter of `protein` (of `drawn_protein`'s 20 amino acids, standard code).
fn codons(protein: &[u8]) -> Vec<u8> {
    let codon = |letter: &u8| match letter {
        b'A' => b"GCT",
        b'C' => b"TGC",
        b'D' => b"GAT",
        b'E' => b"GAA",
        b'F' => b"TTC",
        b'G' => b"GGT",
        b'H' => b"CAC",
        b'I' => b"ATC",
        b'K' => b"AAG",
        b'L' => b"CTG",
        b'M' => b"ATG",
        b'N' => b"AAC",
        b'P' => b"CCG",
        b'Q' => b"CAG",
        b'R' => b"CGT",
        b'S' => b"TCA",
        b'T' => b"ACC",
        b'V' => b"GTT",
        b'W' => b"TGG",
        b'Y' => b"TAC",
        letter => unreachable!("amino acid {letter}"),
    };
    protein.iter().flat_map(codon).copied().collect()
}

/// The 120 letters of `drawn_protein`'s protein of `seed`, or its codons (`codons`) where
/// `nucleotide`.
fn drawn(nucleotide: bool, seed: u64) -> Vec<u8> {
    match nucleotide {
        true => codons(&drawn_protein(seed, 120)),
        false => drawn_protein(seed, 120),
    }
}

impl DisplayIdSearch {
    /// Gives `judge` the command line of the search, with the options `options`, of the queries
    /// `queries` against a database of the one sequence `gi|91|<display_id>`. A query is its id,
    /// whether its sequence is the database sequence's (`true`) or one that finds nothing, and
    /// whether it ends its query batch (the first batch's last query: `pad`).
    fn judged(
        &self,
        display_id: &str,
        queries: &[(&str, bool, bool)],
        options: &[&str],
        judge: impl FnOnce(&[&str]),
    ) {
        self.judged_with(&format!("gi|91|{display_id}"), queries, options, judge);
    }

    /// [`Self::judged`] of the one database sequence of the ids `subject_id` (its Seq-align id and
    /// its display id where it has one id alone).
    fn judged_with(
        &self,
        subject_id: &str,
        queries: &[(&str, bool, bool)],
        options: &[&str],
        judge: impl FnOnce(&[&str]),
    ) {
        let query_nucleotide = self.nucleotide.0;
        let records: Vec<(&str, Vec<u8>)> = queries
            .iter()
            .zip(41..)
            .map(|(&(id, hits, ends_batch), other)| {
                let mut sequence = drawn(query_nucleotide, if hits { 11 } else { other });
                let (letter, pad) = self.pad;
                sequence.extend(std::iter::repeat_n(
                    letter,
                    if ends_batch { pad } else { 0 },
                ));
                (id, sequence)
            })
            .collect();
        self.judged_of_records(subject_id, &records, options, judge);
    }

    /// [`Self::judged_with`] of the queries `records` (id and title, letters) as given.
    fn judged_of_records(
        &self,
        subject_id: &str,
        records: &[(&str, Vec<u8>)],
        options: &[&str],
        judge: impl FnOnce(&[&str]),
    ) {
        self.judged_of_database(&[(subject_id, 11)], records, options, judge);
    }

    /// [`Self::judged_of_records`] against a database of the sequences `subjects` (the ids of
    /// each, titled `database sequence` where no title follows them, and the seed of its letters,
    /// `drawn`).
    fn judged_of_database(
        &self,
        subjects: &[(&str, u64)],
        records: &[(&str, Vec<u8>)],
        options: &[&str],
        judge: impl FnOnce(&[&str]),
    ) {
        let subject_nucleotide = self.nucleotide.1;
        let fasta = |name: &str, records: &[(&str, Vec<u8>)]| {
            let records: Vec<(&str, &[u8])> = records
                .iter()
                .map(|(id, sequence)| (*id, &sequence[..]))
                .collect();
            TempFasta::new(name, &records)
        };
        let queries = fasta("display_id_queries.fa", records);
        let titled: Vec<(String, Vec<u8>)> = subjects
            .iter()
            .map(|&(id, seed)| {
                let title = if id.contains(' ') {
                    ""
                } else {
                    " database sequence"
                };
                (format!("{id}{title}"), drawn(subject_nucleotide, seed))
            })
            .collect();
        let subjects: Vec<(&str, Vec<u8>)> = titled
            .iter()
            .map(|(title, sequence)| (title.as_str(), sequence.clone()))
            .collect();
        let subject = fasta("display_id_subject.fa", &subjects);
        let folder = temp_path("display_id_db");
        std::fs::create_dir_all(&folder).expect("database folder");
        let database = folder.join("db").display().to_string();
        let (query, subject) = (
            queries.0.display().to_string(),
            subject.0.display().to_string(),
        );
        crate::api::run_makeblastdb(
            &[
                "-in",
                &subject,
                "-dbtype",
                if subject_nucleotide { "nucl" } else { "prot" },
                "-parse_seqids",
                "-out",
                &database,
            ],
            &mut std::io::empty(),
            &mut Vec::new(),
            &mut Vec::new(),
        )
        .unwrap_or_else(|error| panic!("makeblastdb: {error}"));
        let mut argv = vec!["losat", self.program, "-query", &query, "-db", &database];
        argv.extend(["-evalue", "1e-10"]);
        argv.extend(options);
        judge(&argv);
        let _ = std::fs::remove_dir_all(&folder);
    }
}

// A database sequence `gi|91|<id>` whose display id, the id of its description line (outfmt 0 to
// 4), is the id of a query of another query batch than the one that reports it, read with
// `-parse_deflines`: NCBI BLAST+ 2.17.0 keeps the run's scope for outfmt 5 alone and one batch's
// for the description lines, so outfmt 0 and 5 both write alone, each with the sequence's own
// title (line RG item X7-2h, review RV2H-1 B2-1). One call of both, in every program:
// - of a later or an earlier batch's query: each format as its command line alone (outfmt 5 looks no
//   display id up, and the description lines ask the scope of the reporting batch; until line RG-XT
//   item X7-2g-R3 outfmt 0 refused the earlier batch's beside outfmt 5);
// - of several queries of one earlier batch, whose batches the run's scope does not tell: each
//   format as its command line alone, outfmt 0 writing the sequence, as NCBI's description lines
//   do: they ask the scope of the reporting batch, which holds none of them (LOSAT looks the id
//   up in that batch's keys; review rv2011b M2 of line RG-KB, decision KB-65-PERFMT).
#[test]
fn a_display_id_of_another_batchs_query_beside_outfmt_5() {
    const PARSE: &[&str] = &["-parse_deflines"];
    for search in &DISPLAY_ID_SEARCHES {
        eprintln!("{}", search.program);
        search.judged(
            "lcl|qz",
            &[("lcl|qh", true, true), ("lcl|qz later", false, false)],
            PARSE,
            |argv| {
                for formats in [["0", "5"], ["5", "0"]] {
                    assert_formats_as_alone(argv, &formats.map(|outfmt| (outfmt, false)));
                }
            },
        );
        search.judged(
            "lcl|qz",
            &[("lcl|qz earlier", false, true), ("lcl|qh", true, false)],
            PARSE,
            |argv| {
                for formats in [["0", "5"], ["5", "0"]] {
                    assert_formats_as_alone(argv, &formats.map(|outfmt| (outfmt, false)));
                }
            },
        );
        search.judged(
            "gb|AAQ00001|",
            &[
                ("gb|AAQ00001.1| earlier", false, false),
                ("gb|AAQ00001.2| earlier too", false, true),
                ("lcl|qh", true, false),
            ],
            PARSE,
            |argv| {
                // Outfmt 0 alone writes the sequence (the reporting batch holds none of the
                // queries); outfmt 5 alone is as its run alone (the run's scope).
                let xml = ("5", search_refusing(argv, &[("5", false)]).0.is_err());
                for formats in [[("0", false), xml], [xml, ("0", false)]] {
                    assert_formats_as_alone(argv, &formats);
                }
            },
        );
    }
}

// The test above where queries of several batches match the display id, one by the id itself
// (`pir|KCPIR7|`, which finds `pir||KCPIR7` weakly) or all weakly (the versions of
// `gb|AAQ00001|`), in BLASTP and BLASTN, whose description lines write the title of the query that
// the scope finds (`FoundShown::note_described`). Outfmt 0 alone asks the scope of the reporting
// batch; beside outfmt 5 it writes the same line, never the title of another batch's query (line
// RG item X7-2h, review RV2H-1 B2-1), also where the run's scope does not tell the batches of
// several weak queries and the reporting batch holds none: the description lines look the id up
// in the reporting batch's keys and write the sequence's own title (review rv2011b M2 of line
// RG-KB, decision KB-65-PERFMT).
#[test]
fn a_display_id_of_queries_of_several_batches_beside_outfmt_5() {
    const ARGS: &[&str] = &["-parse_deflines"];
    const PIR: &str = "pir|KCPIR7|";
    const GB: &str = "gb|AAQ00001|";
    // The display id, the queries and the title in outfmt 0's description line alone.
    let cases = [
        // The id itself in an earlier batch, a weak query in the reporting one.
        (
            PIR,
            vec![
                ("pir|KCPIR7| earlier", false, true),
                ("pir||KCPIR7 reporting", true, false),
            ],
            "reporting",
        ),
        // The id itself in a later batch, a weak query in the reporting one.
        (
            PIR,
            vec![
                ("pir||KCPIR7 reporting", true, true),
                ("pir|KCPIR7| later", false, false),
            ],
            "reporting",
        ),
        // The id itself in a later batch, a weak query in an earlier one.
        (
            PIR,
            vec![
                ("pir||KCPIR7 earlier", false, true),
                ("lcl|qh", true, true),
                ("pir|KCPIR7| later", false, false),
            ],
            "database sequence",
        ),
        // Weak queries in an earlier batch and in the reporting one.
        (
            GB,
            vec![
                ("gb|AAQ00001.1| earlier", false, true),
                ("gb|AAQ00001.2| reporting", true, false),
            ],
            "reporting",
        ),
        // Weak queries in the reporting batch and in a later one.
        (
            GB,
            vec![
                ("gb|AAQ00001.1| reporting", true, true),
                ("gb|AAQ00001.2| later", false, false),
            ],
            "reporting",
        ),
        // Weak queries in an earlier batch and in a later one.
        (
            GB,
            vec![
                ("gb|AAQ00001.1| earlier", false, true),
                ("lcl|qh", true, true),
                ("gb|AAQ00001.2| later", false, false),
            ],
            "database sequence",
        ),
    ];
    for search in DISPLAY_ID_SEARCHES
        .iter()
        .filter(|search| ["blastp", "blastn"].contains(&search.program))
    {
        for (display_id, queries, title) in &cases {
            eprintln!("{} {queries:?}", search.program);
            search.judged(display_id, queries, ARGS, |argv| {
                let (result, sinks, _) = search_refusing(argv, &[("0", false)]);
                assert_eq!(result, Ok(()), "outfmt 0 alone");
                let report = String::from_utf8_lossy(&sinks[0]);
                let line = report
                    .lines()
                    .skip_while(|line| !line.starts_with("Sequences producing"))
                    .nth(2)
                    .expect("outfmt 0's description line");
                assert!(line.contains(title), "outfmt 0 alone: {line}");
                for formats in [["0", "5"], ["5", "0"]] {
                    assert_formats_as_alone(argv, &formats.map(|outfmt| (outfmt, false)));
                }
            });
        }
    }
}

// The test above without `-parse_deflines`, whose queries have the generated ids `lcl|Query_N`:
// every program's description lines ask them of the batch that reports the sequence alone
// (`common::database::refuse_display_ids_of_queries`, `generated`), so a display id that is the
// generated id of an earlier or of a later batch's query leaves each format as alone.
#[test]
fn a_display_id_of_another_batchs_generated_query_id_beside_outfmt_5() {
    for search in &DISPLAY_ID_SEARCHES {
        eprintln!("{}", search.program);
        for (display_id, queries) in [
            (
                "lcl|Query_1",
                [("earlier", false, true), ("hit", true, false)],
            ),
            (
                "lcl|Query_2",
                [("hit", true, true), ("later", false, false)],
            ),
        ] {
            search.judged(display_id, &queries, &[], |argv| {
                for formats in [["0", "5"], ["5", "0"]] {
                    assert_formats_as_alone(argv, &formats.map(|outfmt| (outfmt, false)));
                }
            });
        }
    }
}

/// PSIBLAST's search, whose query batches hold one query each (no padding).
const PSIBLAST: DisplayIdSearch = DisplayIdSearch {
    program: "psiblast",
    nucleotide: (false, false),
    pad: (b'X', 0),
};

// A database sequence whose Seq-align id, its one id, is the id of a query of a later query batch
// than the one that reports it, read with `-parse_deflines` (by the id itself, `lcl|qz`, or by an id
// that NCBI BLAST+'s scope takes first, `pir|KCPIR7|`, where the reporting batch's query
// `pir||KCPIR7` matches it weakly). Outfmt 5 alone keeps the run's scope, which keeps what the
// sequence's first lookup took for that id (the sequence itself, decision XT-X7-2c-6, or the
// reporting batch's `pir||KCPIR7`) and searches it in that later query's place (NCBI BLAST+
// 2.17.0 probe `pir_blastp_b1_f5` of `m87/fx2011x`, also blastn, tblastx and psiblast: the later
// query is written as `pir||KCPIR7 reporting`), and LOSAT refuses it; the other formats
// alone keep one batch's scope, which does not hold that query, and write or refuse as that batch
// alone finds the sequence. A call of outfmt 5 and another format, in either order, judges each
// format as its run alone (line RG item X7-2h, review RV2H-1 B2-1, F3i). Psiblast reads one query
// a batch, and searches outfmt 0 and 6 apart from outfmt 5 (`api::run::search_groups`): its other
// formats here are 15 and 16, whose reports keep one batch's scope; where its reporting query is
// found weakly (`pir||KCPIR7`) the formats write or refuse as alone as well.
#[test]
fn a_seq_align_id_of_a_later_batchs_query_beside_outfmt_5() {
    for search in DISPLAY_ID_SEARCHES.iter().chain([&PSIBLAST]) {
        eprintln!("{}", search.program);
        let others: [&str; 2] = match search.program {
            "psiblast" => ["15", "16"],
            _ => ["0", "6"],
        };
        search.judged_with(
            "lcl|qz",
            &[("lcl|qh", true, true), ("lcl|qz later", false, false)],
            &["-parse_deflines"],
            |argv| {
                for other in others {
                    for formats in [[(other, false), ("5", true)], [("5", true), (other, false)]] {
                        assert_formats_as_alone(argv, &formats);
                    }
                }
            },
        );
        search.judged_with(
            "pir|KCPIR7|",
            &[
                ("pir||KCPIR7 reporting", true, true),
                ("pir|KCPIR7| later", false, false),
            ],
            &["-parse_deflines"],
            |argv| {
                let refuses = |outfmt| search_refusing(argv, &[(outfmt, false)]).0.is_err();
                assert!(refuses("5"), "outfmt 5 alone");
                for other in others {
                    let other = (other, refuses(other));
                    for formats in [[other, ("5", true)], [("5", true), other]] {
                        assert_formats_as_alone(argv, &formats);
                    }
                }
            },
        );
    }
    // The shape of NCBI BLAST+ 2.17.0 probes `p9_v12u_it2` and `p10_v12u_it1` of `m85/fx2011v`
    // (psiblast, one query a batch, `-num_iterations` 2 and 1): the database sequence
    // `gb|KCW91004|` is first reported by the query `gb|KCW91004.1|`, at whose first lookup the
    // scope holds that query alone and resolves the id to it (weakly); the later query of the id
    // itself, the sequence's own record (its id, its title `database sequence` and its letters),
    // is then read through the kept scope as `gb|KCW91004.1|` (NCBI writes its iterations with
    // Iteration_query-ID `KCW91004.1`, that query's title and length) and searched in its place.
    // Outfmt 5 alone refuses, though the later query is the own record, which passes only where
    // no query held at the first lookup finds it (review rv2011q R4-7); 15 and 16 keep one batch's
    // scope and are judged as alone.
    for iterations in ["1", "2"] {
        PSIBLAST.judged_with(
            "gb|KCW91004|",
            &[
                ("gb|KCW91004.1| reporting", true, true),
                ("gb|KCW91004| database sequence", true, false),
            ],
            &["-parse_deflines", "-num_iterations", iterations],
            |argv| {
                let refused = |outfmt| search_refusing(argv, &[(outfmt, false)]).0.err();
                let refusal = refused("5").expect("outfmt 5 alone");
                assert!(
                    refusal.contains("in the query batch that reports it"),
                    "-num_iterations {iterations}: {refusal}"
                );
                for other in ["15", "16"] {
                    let other = (other, refused(other).is_some());
                    for formats in [[other, ("5", true)], [("5", true), other]] {
                        assert_formats_as_alone(argv, &formats);
                    }
                }
            },
        );
    }
    // The NCBI BLAST+ 2.17.0 row `db.ps15b7.lk.q1N.it1.pf.16` (`psiblast.ps15b7.tsv`): the first
    // query finds `ref|NP_200001.1|` of the database lkT, the id of the second query, which outfmt
    // 15 and 16 alone write and outfmt 5 alone refuses.
    let argv = [
        "losat",
        "psiblast",
        "-query",
        "tests/db_search/multidb/lk_q1N.faa",
        "-db",
        "tests/db_search/multidb/lkH tests/db_search/multidb/lkS tests/db_search/multidb/lkT",
        "-parse_deflines",
        "-num_iterations",
        "1",
    ];
    for other in ["15", "16"] {
        for formats in [[(other, false), ("5", true)], [("5", true), (other, false)]] {
            assert_formats_as_alone(&argv, &formats);
        }
    }
}

// Line RG-XT item X7-2g-R3, reviews RVR3FY Y3 and RVR3G G1 (NCBI BLAST+ 2.17.0, 2026-12-28): a
// `-subject` record that several queries match where LOSAT does not show the ids that NCBI's scope
// shows, which wrote another query's id, exit status 0. Such a record stays refused, in every
// format, also where the ids tell NCBI's choice of the queries. Each record has a title of its own:
// a query with the record's ids, title and letters is the record itself, whose run is not refused.
// - A query has the accession and version of an earlier one but is another handle (another name,
//   database type or none): NCBI's scope holds both; LOSAT reads the second as a repeat of the
//   first. In the first six inputs the record matches both queries, in the next five only the first
//   (its name or GI).
// - A query and a record have one handle in two spellings (`gb|X.1|` and `emb|X.1|`, a name in
//   another letter case): NCBI shows the record's, which it reads first, for the queries too, those
//   that do not match it included. It keeps the letter case of an accession and of a local id.
#[test]
fn a_subject_record_of_queries_that_repeat_an_accession_with_another_handle_is_refused() {
    let nucleotide_or_protein: [(&[&str], &str); 12] = [
        (
            &["gb|AAQ00002.1|NAMEA", "gb|AAQ00002.1|NAMEB"],
            "gb|AAQ00002|",
        ),
        (&["gb|AAQ00002.1|", "tpe|AAQ00002.1|"], "gb|AAQ00002.1|"),
        (&["gb|AAQ00002.1|NA", "gb|AAQ00002.1|"], "gb|AAQ00002.1|"),
        (&["emb|AAQ00002.1|", "gb|AAQ00002.1|NA"], "emb|AAQ00002|NA"),
        (&["gb|AAQ00002.1|NA", "gb|AAQ00002.1|NB"], "gb||NA"),
        (&["gb|AAQ00002.1|NA", "gb|AAQ00002.1|"], "gb||NA"),
        (&["gb|AAQ00002.1|NA", "emb|AAQ00002.1|"], "gb||NA"),
        (&["gb|AAQ00002.1|", "gb|AAQ00002.1|"], "emb|AAQ00002.1|"),
        (&["emb|AAQ00002.2|", "gb|AAQ00002.2|"], "gb|AAQ00002.2|"),
        (&["gi|5|emb|AAQ00002.1|", "gi|5|"], "gb|AAQ00002.1|"),
        (
            &["gi|5|", "gb|AAQ00002.1|", "gi|5|"],
            "gi|5|emb|AAQ00002.1|",
        ),
        (&["gb||NAMEA", "gb||NAMEA"], "gb||namea"),
    ];
    let protein: [(&[&str], &str); 5] = [
        (&["sp|P12345|", "sp|P12345|OTH_X"], "sp|P12345|"),
        (
            &["gi|7|ref|NP_000001.1|", "ref|NP_000001.1|NAMA"],
            "gi|7|ref|NP_000001.1|",
        ),
        (&["sp|P12345|NAM_X", "sp|P12345|"], "sp||NAM_X"),
        (&["sp|P12345|NAM_X", "sp|P12345|OTH_X"], "sp||NAM_X"),
        (&["pir|AB1234|NAM12", "pir|AB1234|"], "pir||NAM12"),
    ];
    // Repeats of one id, which the record has too, or in another letter case that NCBI keeps:
    // written. A repeat in another spelling of the first one's handle: written but in the formats
    // of the Seq-aligns, where NCBI names the query's row by the first one's id too.
    const SPELLED: &[&str] = &["gb|AAQ00002.1|", "emb|AAQ00002.1|"];
    let written: [(&[&str], &str); 4] = [
        (SPELLED, "gb|AAQ00002.1|"),
        (&["gb|AAQ00002.1|", "gb|AAQ00002.1|"], "gb|AAQ00002.1|"),
        (&["gb|AAQ00002.1|", "gb|AAQ00002.1|"], "gb|aaq00002.1|"),
        (&["lcl|abc", "lcl|abc"], "lcl|ABC"),
    ];
    // Not BLASTX and TBLASTN, where NCBI stops at the alignment and LOSAT writes its error.
    for search in (DISPLAY_ID_SEARCHES.iter())
        .filter(|search| matches!(search.program, "blastp" | "blastn" | "tblastx"))
    {
        let (query, subject) = search.nucleotide;
        let letters = (drawn(query, 11), drawn(subject, 11));
        let more: &[(&[&str], &str)] = if query { &[] } else { &protein };
        let refused = nucleotide_or_protein.iter().chain(more);
        for ((ids, record), is_refused) in
            (refused.map(|input| (input, true))).chain(written.iter().map(|input| (input, false)))
        {
            let titled: Vec<String> = (ids.iter().zip(1..))
                .map(|(id, number)| format!("{id} query {number}"))
                .collect();
            let queries: Vec<(&str, &[u8])> = titled
                .iter()
                .map(|title| (title.as_str(), &letters.0[..]))
                .collect();
            let queries = TempFasta::new("other_handles_queries.fa", &queries);
            let title = format!("{record} subject");
            let subject = TempFasta::new(
                "other_handles_subject.fa",
                &[(title.as_str(), &letters.1[..])],
            );
            let paths = [&queries, &subject].map(|file| file.0.display().to_string());
            let argv = [
                "losat",
                search.program,
                "-query",
                &paths[0],
                "-subject",
                &paths[1],
                "-evalue",
                "1e-10",
                "-parse_deflines",
            ];
            for outfmt in ["0", "5", "6", "15", "8", "11"] {
                let refusal = search_refusing(&argv, &[(outfmt, false)]).0.err();
                let words = "a query and a subject record have the Seq-id";
                // TBLASTX writes no found `-subject` record in its pairwise report.
                let refuses = is_refused
                    || (search.program, outfmt) == ("tblastx", "0")
                    || (*ids == SPELLED && ["8", "11"].contains(&outfmt));
                assert_eq!(
                    refusal.as_ref().map(|refusal| refusal.contains(words)),
                    refuses.then_some(true),
                    "{} {ids:?} {record} {outfmt}: {refusal:?}",
                    search.program
                );
            }
        }
    }
}

// Line RG-XT item X7-2g-R3, review RVR3FY Y4: the first batch's query `gb|AAQ00002.2|`, which finds
// nothing, and the second's `gb|AAQ00002.1|` match the `-subject` record weakly. Without the
// prefetch the one that NCBI BLAST+ 2.17.0 shows changes with the length of a title, not with the
// ids or their order (12 lengths of the first query's title: 11 times the second, once the first):
// LOSAT refuses the record, as before; with the prefetch it writes the first.
#[test]
fn a_subject_record_of_queries_of_two_batches_is_refused_without_the_prefetch() {
    let test = "a_subject_record_of_queries_of_two_batches_is_refused_without_the_prefetch";
    let variables = [("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")];
    if !lib_child_support::in_child(module_path!(), test, &variables) {
        return;
    }
    for search in (DISPLAY_ID_SEARCHES.iter())
        .filter(|search| matches!(search.program, "blastp" | "blastn" | "tblastx"))
    {
        let (query, subject) = search.nucleotide;
        let (none, hit, record) = (drawn(query, 41), drawn(query, 11), drawn(subject, 11));
        let queries = [
            ("gb|AAQ00002.2| none", &none[..]),
            ("gb|AAQ00002.1| hit", &hit[..]),
        ];
        let queries = TempFasta::new("two_batches_queries.fa", &queries);
        let record = TempFasta::new("two_batches_subject.fa", &[("gb|AAQ00002|", &record[..])]);
        let paths = [&queries, &record].map(|file| file.0.display().to_string());
        let argv = [
            "losat",
            search.program,
            "-query",
            &paths[0],
            "-subject",
            &paths[1],
            "-evalue",
            "1e-10",
            "-parse_deflines",
        ];
        for outfmt in ["5", "6"] {
            let refusal = search_refusing(&argv, &[(outfmt, false)]).0.err();
            let refusal = refusal.unwrap_or_else(|| panic!("{} {outfmt}", search.program));
            assert!(
                refusal.contains("a query and a subject record have the Seq-id"),
                "{refusal}"
            );
        }
    }
}

// Line RG-XT item X7-2g-R3, the ruling of 2026-12-28 on the queries of a later batch (NCBI BLAST+
// 2.17.0 probe `late.py`, one query a batch): BLASTN, TBLASTX and BLASTX read their batches one by
// one, so a run that has written a `-subject` record as the first of the two queries `several` that
// find it learns only at a later batch that a query has the accession version of an earlier one and
// another handle (`other`), which LOSAT shows by the earlier one's id. That batch is refused, after
// NCBI's reports of the batches before it, wherever the two queries stand. Without the other handle
// the run is written as NCBI writes it. With one query that finds the record it stays as before the
// item, exit status 0 and other rows than NCBI's: LOSAT searches the letters of `gb|AAQ00009.1|` for
// `gb|AAQ00009.1|NAMEC`, whose rows are then missing (dev's too, line RG-XT item
// query-repeat-other-handle). BLASTP reads its queries before the search and refuses the record at
// its first batch of two.
#[test]
fn a_later_query_of_another_handle_beside_a_record_of_several_queries_is_refused() {
    let test = "a_later_query_of_another_handle_beside_a_record_of_several_queries_is_refused";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    for search in (DISPLAY_ID_SEARCHES.iter()).filter(|search| search.program != "tblastn") {
        let (query, subject) = search.nucleotide;
        // BLASTX's archive (its tables read the queries of the batch alone, and refuse the record
        // where a batch before holds the first query).
        let (several, record, formats): (_, _, &[&str]) = match search.program {
            "blastx" => ("sp|P12345.1|", "sp|P12345|", &["11"]),
            _ => ("gb|AAQ00002.1|", "gb|AAQ00002.1|", &["6", "5", "11"]),
        };
        let records = [
            (format!("{record} subject"), drawn(subject, 11)),
            ("lcl|z other subject".to_string(), drawn(subject, 12)),
        ];
        let records = TempFasta::new(
            "later_handles_subject.fa",
            &records
                .each_ref()
                .map(|(id, letters)| (&id[..], &letters[..])),
        );
        let spelled = (several.replace("gb|", "emb|"), drawn(query, 41));
        let spelled = (&spelled.0[..], spelled.1);
        let (hit, none, later) = (
            (several, drawn(query, 11)),
            ("gb|AAQ00009.1|", drawn(query, 41)),
            ("gb|AAQ00009.1|NAMEC", drawn(query, 12)),
        );
        // The search of the queries `queries` in outfmt `outfmt`: its refusal and its output.
        let run = |queries: &[&(&str, Vec<u8>)], outfmt: &str| {
            let titled: Vec<String> = (queries.iter().zip(1..))
                .map(|((id, _), number)| format!("{id} query {number}"))
                .collect();
            let queries: Vec<(&str, &[u8])> = (titled.iter().zip(queries))
                .map(|(title, (_, letters))| (title.as_str(), &letters[..]))
                .collect();
            let queries = TempFasta::new("later_handles_queries.fa", &queries);
            let paths = [&queries, &records].map(|file| file.0.display().to_string());
            let argv = [
                "losat",
                search.program,
                "-query",
                &paths[0],
                "-subject",
                &paths[1],
                "-evalue",
                "1e-10",
                "-parse_deflines",
            ];
            let (result, mut sinks, _) = search_refusing(&argv, &[(outfmt, false)]);
            (result.err(), sinks.swap_remove(0))
        };
        for outfmt in formats {
            let label = format!("{} {outfmt}", search.program);
            for queries in [
                [&hit, &hit, &none, &later],
                [&none, &later, &hit, &hit],
                [&hit, &none, &later, &hit],
            ] {
                let (refusal, _) = run(&queries, outfmt);
                let refusal = refusal.unwrap_or_else(|| panic!("{label}: written"));
                assert!(
                    [
                        "a query and a subject record have the Seq-id",
                        SHOWN_OTHERWISE
                    ]
                    .iter()
                    .any(|words| refusal.contains(words)),
                    "{label}: {refusal}"
                );
            }
            assert_eq!(run(&[&hit, &none, &later], outfmt).0, None, "{label}");
            assert_eq!(run(&[&hit, &hit, &none], outfmt).0, None, "{label}");
            // A repeat in another spelling of the record's own handle: the Seq-aligns alone.
            if search.program != "blastx" {
                let refusal = run(&[&hit, &hit, &spelled], outfmt).0;
                assert_eq!(refusal.is_some(), *outfmt == "11", "{label}: {refusal:?}");
            }
        }
        // The batches before are written.
        if matches!(search.program, "blastn" | "tblastx") {
            let (_, written) = run(&[&hit, &hit, &none, &later], "6");
            assert_eq!(written, run(&[&hit, &hit, &none], "6").1);
        }
    }
}

/// The words of a refusal at the batch that brings the second of a find and an id that NCBI shows
/// otherwise (`query_batch::ShownRefusal`).
const SHOWN_OTHERWISE: &str = "a query batch under -parse_deflines comes in a run that reports a";

/// Searches `queries` against the `-subject` records `records` (ids, each with whether it has the
/// letters that the first of the others has) in `program`, in each of `formats`; the refusals.
fn refusals_of(
    program: &DisplayIdSearch,
    [records, queries]: [&[(&str, bool)]; 2],
    formats: &[&str],
) -> Vec<bool> {
    let (query, subject) = program.nucleotide;
    let file = |name, ids: &[(&str, bool)], nucleotide, other| {
        let titled = |&(id, hits): &(&str, bool)| {
            let letters = drawn(nucleotide, if hits { 11 } else { other });
            (format!("{id} {name}"), letters)
        };
        let records: Vec<(String, Vec<u8>)> = ids.iter().map(titled).collect();
        let records: Vec<(&str, &[u8])> = (records.iter())
            .map(|(title, letters)| (title.as_str(), &letters[..]))
            .collect();
        TempFasta::new(&format!("shown_otherwise_{name}.fa"), &records)
    };
    let queries = file("query", queries, query, 41);
    let records = file("subject", records, subject, 12);
    let paths = [&queries, &records].map(|file| file.0.display().to_string());
    let argv = [
        "losat",
        program.program,
        "-query",
        &paths[0],
        "-subject",
        &paths[1],
        "-evalue",
        "1e-10",
        "-parse_deflines",
    ];
    let refused = |outfmt: &&str| {
        let refusal = search_refusing(&argv, &[(*outfmt, false)]).0.err()?;
        // BLASTN's read refuses two versions of an accession first, as a pair of queries.
        let words = ["a query and a subject record", "two query records"];
        assert!(
            words
                .iter()
                .any(|words| refusal.contains(&format!("{words} have the Seq-id")))
                || refusal.contains(SHOWN_OTHERWISE),
            "{refusal}"
        );
        Some(refusal)
    };
    (formats.iter())
        .map(|outfmt| refused(outfmt).is_some())
        .collect()
}

/// A `-subject` record that several queries find beside an id that NCBI BLAST+ 2.17.0 shows
/// otherwise than LOSAT (2026-12-28, review RVR3H H1 and H2), in the batches of this process:
/// - another accession of a prefix, number of digits and version that NCBI first read with another
///   type (`emb|Y.1|` shows as `gb|Y.1|`), a query's or a record's: refused in every format;
/// - another record found as the query of its accession and version, where NCBI's scope takes one that
///   its id matches better (review RVR3I I1): refused in every format;
/// - a repeat that spells a patent in other letters: refused in SAM alone, with the subject as the
///   reference too. A repeat that the first query's Bioseq names in SAM is written (all seven cases below
///   run beside NCBI BLAST+ 2.17.0 on 2026-12-30: the bytes but the `@PG` line).
fn refuses_beside_ids_shown_otherwise() {
    let own = ("gb|AAQ00002.1|", true);
    let types: [(&[(&str, bool)], &[(&str, bool)], bool); 6] = [
        (&[own], &[own, own, ("emb|AAQ00009.1|", false)], true),
        (&[("emb|AAQ00009.1|", false), own], &[own, own], true),
        (&[own], &[own, own, ("emb|AAQ00009.2|", false)], false),
        (&[own], &[own, own, ("emb|CAA00009.1|", false)], false),
        (
            &[own, ("emb|AAQ00009|NAMEA", false)],
            &[own, own, ("gb|AAQ00009|", false), ("gb|AAQ00009.1|", false)],
            true,
        ),
        (
            &[own, ("pir|AB1234|NAM12", false)],
            &[own, own, ("pir|AB1234|", false), ("prf||NAM12", false)],
            true,
        ),
    ];
    for search in (DISPLAY_ID_SEARCHES.iter())
        .filter(|search| matches!(search.program, "blastp" | "blastn" | "tblastx"))
    {
        for (records, queries, refused) in types {
            let refusals = refusals_of(search, [records, queries], &["6", "11"]);
            let label = search.program;
            assert_eq!(refusals, [refused; 2], "{label} {records:?} {queries:?}");
        }
    }
    // One query that finds the record by its own ids, and one that the reports show with that one's
    // (review RVR3J K1).
    let repeated = [("gi|5|gb|AAQ00002.1|", true), ("gi|5|", true)];
    let others: [(&(&str, bool), [(&str, bool); 2]); 2] = [
        (
            &("emb|AAQ00009|NAMEA", false),
            [("gb|AAQ00009|", false), ("gb|AAQ00009.1|", false)],
        ),
        (
            &("pir|AB1234|NAM12", false),
            [("pir|AB1234|", false), ("prf||NAM12", false)],
        ),
    ];
    for at in [0, 1, 4] {
        let search = &DISPLAY_ID_SEARCHES[at];
        let refusals = refusals_of(search, [&[own], &repeated], &["6"]);
        assert_eq!(refusals, [false], "{}", search.program);
        for (record, queries) in others {
            let queries = [repeated, queries].concat();
            let refusals = refusals_of(search, [&[own, *record], &queries], &["6"]);
            assert_eq!(refusals, [true], "{} {record:?}", search.program);
        }
    }
    // (One query that finds the record, and `gi|5|` after it: LOSAT's library writes the find as dev
    // does, line RG-XT item sam-repeat-best-id.)
    let names: [(&str, &[&str], bool); 7] = [
        (
            "gb|AAQ00002.1|",
            &["gi|5|gb|AAQ00002.1|", "gi|5|gb|AAQ00002.1|", "gi|5|"],
            false,
        ),
        ("gi|5|", &["gi|5|gb|AAQ00002.1|", "gi|5|"], false),
        (
            "pat|US|RE33188|1",
            &["pat|US|RE33188|1", "pat|US|RE33188|1", "pat|us|RE33188|1"],
            true,
        ),
        ("pir|AB1234|NAM12", &["pir||nam12", "pir||NAM12"], false),
        (
            "gb|AAQ00002.1|",
            &["gb|AAQ00002.1|", "emb|AAQ00002.1|"],
            false,
        ),
        ("gi|5|", &["gi|5|gb|AAQ00002.1|", "gb|AAQ00002.1|"], false),
        ("lcl|abc", &["lcl|abc", "lcl|ABC"], false),
    ];
    let blastn = &DISPLAY_ID_SEARCHES[1];
    for (record, queries, refused) in names {
        let queries: Vec<(&str, bool)> = queries.iter().map(|&id| (id, true)).collect();
        let refusals = refusals_of(blastn, [&[(record, true)], &queries], &["17", "17 SR", "6"]);
        assert_eq!(refusals, [refused, refused, false], "{record} {queries:?}");
    }
}

/// The same in BLASTX's formats that read no alignment (NCBI throws at the alignment of such a find,
/// where the remap's mapper takes the two ids for one sequence; review RVR3I I2), of queries
/// whose first two are in one batch.
fn refuses_beside_ids_shown_otherwise_in_blastx() {
    let (own, record) = (("sp|P12345.1|", true), ("sp|P12345|", true));
    let [other, embl] = ["gb|AAQ00009.1|", "emb|AAQ00009.1|"].map(|id| (id, false));
    let records = [("gb|AAQ00002.1|", false), record];
    for (records, queries, refused) in [
        (&records[..], &[own, own, embl][..], [true; 3]),
        (&records[..], &[own, own, other][..], [false; 3]),
        (
            &[record][..],
            &[own, own, other, embl][..],
            [false, true, true],
        ),
    ] {
        let formats = ["6 qseqid sseqid evalue", "8", "11"];
        let refusals = refusals_of(&DISPLAY_ID_SEARCHES[2], [records, queries], &formats);
        assert_eq!(refusals, refused, "blastx {records:?} {queries:?}");
    }
}

#[test]
fn a_record_of_several_queries_is_refused_beside_an_id_that_ncbi_shows_otherwise() {
    refuses_beside_ids_shown_otherwise();
    refuses_beside_ids_shown_otherwise_in_blastx();
    // Another record found as the query that NCBI's scope takes.
    let own = ("gb|AAQ00002.1|", true);
    let records = [own, ("emb|AAQ00009|NAMEA", false)];
    let queries = [own, own, ("gb|AAQ00009|", false)];
    let refusals = refusals_of(&DISPLAY_ID_SEARCHES[0], [&records, &queries], &["6", "5"]);
    assert_eq!(refusals, [false; 2]);
}

// Review RVR3I I4 (NCBI BLAST+ 2.17.0, 2026-12-28), two queries a batch: the first batch looks up a
// record that the two queries of the second one hold the id of, and NCBI shows that record for them.
#[test]
fn a_record_of_several_queries_is_refused_beside_one_that_a_later_batch_finds() {
    let test = "a_record_of_several_queries_is_refused_beside_one_that_a_later_batch_finds";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "361")]) {
        return;
    }
    let (own, later) = (("gb|AAQ00002.1|", true), ("gb|AAQ00009.1|", false));
    let queries = [own, own, later, later];
    for search in [&DISPLAY_ID_SEARCHES[1], &DISPLAY_ID_SEARCHES[4]] {
        for (records, refused) in [
            (&[own, ("gb|AAQ00009.1|", true)][..], true),
            (&[own][..], false),
        ] {
            let refusals = refusals_of(search, [records, &queries], &["6", "11"]);
            assert_eq!(refusals, [refused; 2], "{} {records:?}", search.program);
        }
    }
    refuses_beside_ids_shown_otherwise_in_blastx();
}

#[test]
fn a_record_of_several_queries_is_refused_at_a_later_batch_of_an_id_shown_otherwise() {
    let test = "a_record_of_several_queries_is_refused_at_a_later_batch_of_an_id_shown_otherwise";
    if lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        refuses_beside_ids_shown_otherwise();
    }
}

// Line RG-XT item X7-2g-R3, review RVR3FY Y1 (NCBI BLAST+ 2.17.0, psiblast's outfmt 15 and 16):
// the report of a query is held until the next query's result makes it, in the scope of that
// result's batch alone, also in a library call that writes outfmt 5 too, whose scope is the run's.
// A query of a batch before or after with the id of a reported sequence, by the id itself, weakly
// or as a generated id, is not found there (the call wrote its title and length for the
// sequence, exit status 0); one of the making batch is.
#[test]
fn a_held_report_finds_the_queries_of_the_batch_that_makes_it_alone_beside_outfmt_5() {
    const ID: &str = "gb|AAQ00002.1|";
    const PARSE: &str = "-parse_deflines";
    let hit = ("lcl|q hit", true, false);
    let none = ("lcl|k none", false, false);
    let own = ("gb|AAQ00002.1| plain", false, false);
    let generated = [("a", false, false), ("b", true, false), ("c", false, false)];
    let later = [("a", true, false), ("b", false, false), ("c", false, false)];
    // The sequence's id, the queries, their reading and the title of the sequence in outfmt 15.
    let cases: [(&str, [(&str, bool, bool); 3], &[&str], &str); 6] = [
        (ID, [own, hit, none], &[PARSE], "database sequence"),
        (ID, [hit, none, own], &[PARSE], "database sequence"),
        (
            "gb|AAQ00002|",
            [own, hit, none],
            &[PARSE],
            "database sequence",
        ),
        ("lcl|Query_1", generated, &[], "database sequence"),
        ("lcl|Query_3", later, &[], "database sequence"),
        (ID, [hit, own, none], &[PARSE], "plain"),
    ];
    for (id, queries, reading, title) in cases {
        for iterations in ["1", "2"] {
            eprintln!("{id} {queries:?} -num_iterations {iterations}");
            let options = [reading, &["-num_iterations", iterations]].concat();
            PSIBLAST.judged_with(id, &queries, &options, |argv| {
                let (alone, sinks, _) = search_refusing(argv, &[("15", false)]);
                assert_eq!(alone, Ok(()), "outfmt 15 alone");
                let report = String::from_utf8_lossy(&sinks[0]);
                assert!(
                    report.contains(&format!("\"title\": \"{title}\"")),
                    "{report}"
                );
                let refuses = |outfmt| search_refusing(argv, &[(outfmt, false)]).0.is_err();
                let xml = ("5", refuses("5"));
                for other in [("15", false), ("16", refuses("16"))] {
                    for formats in [[other, xml], [xml, other]] {
                        // Two rounds: the scopes of the two formats can give the next round's PSSM
                        // other letters, for which the shared search refuses the call
                        // (`scopes_pssm_refusal`); so it does for a generated id of an earlier
                        // batch (`EarlierFind::Generated`), both on dev too. The library's and
                        // LOSAT Web's calls then give each format its run alone.
                        match (iterations, reading) {
                            ("1", [_, ..]) => assert_formats_as_alone(argv, &formats),
                            _ => assert_owned_formats_as_alone(argv, &formats),
                        }
                    }
                }
                let formats = [xml, ("0", refuses("0")), ("15", false)];
                assert_owned_formats_as_alone(argv, &formats);
            });
        }
    }
}

/// The command line of a search of `program` against `kb12c/kcp` with `-parse_deflines` of the
/// query file `query` of `tests/db_search/x2df4/` (rows `db.x2df4.*`) and the options `options`.
fn later_round_argv<'a>(program: &'a str, query: &'a str, options: &[&'a str]) -> Vec<&'a str> {
    let mut argv = vec![
        "losat",
        program,
        "-db",
        "tests/db_search/kb12c/kcp",
        "-query",
        query,
        "-evalue",
        "1e-10",
        "-parse_deflines",
    ];
    argv.extend(options);
    argv
}

/// The error of the search `later_round_argv(program, query, options)` that writes outfmt
/// `outfmt` alone: psiblast's as the library calls it (`search_refusing`), deltablast's, which the
/// library does not run (`api::program`), as its command line runs it (`command_line_error`).
fn later_round_error<'a>(
    program: &'a str,
    query: &'a str,
    options: &[&'a str],
    outfmt: &'a str,
) -> Option<String> {
    let mut argv = later_round_argv(program, query, options);
    match program {
        "deltablast" => {
            argv.extend(["-outfmt", outfmt]);
            command_line_error(&argv)
        }
        _ => search_refusing(&argv, &[(outfmt, false)]).0.err(),
    }
}

/// The words of `check`'s refusal (`common::database::refuse_id_of_a_query`) of the find of a
/// later query batch's query that a report does not take (decision XT-X7-2c-6).
const LATER_QUERY_REFUSAL: &str = "has the Seq-id of a query read with -parse_deflines";

/// deltablast's options of the rows `db.x2df4.dl.*`: the domain database of its PSSM.
const DELTA_RPSDB: [&str; 2] = ["-rpsdb", "tests/db_search/delta/deltatest"];

/// The later query that is the database sequence's own record (rows `db.x2df4.*.later_rec.*`).
const LATER_RECORD: &str = "tests/db_search/x2df4/q_later_rec.faa";

// Line RG-XT item x2d-f4-psi-round-scope-refusal (rows `db.x2df4.*`, NCBI BLAST+ 2.17.0,
// 2026-12-24): psiblast's and deltablast's rounds (`-num_iterations 2`) search one query a call,
// one query a batch. The first query `lcl|zz` reports the database sequence `lcl|kco1`; the second
// has the id `lcl|kco1`. NCBI's scope of outfmt 5, which its formatter keeps for the run, looks the
// id up at the first query's report, when it holds that query alone: the report shows the sequence
// itself, and the scope keeps that lookup and reads the second query as the sequence (its title,
// and its search the sequence's letters). LOSAT's run index holds the second query, which the first
// query's report does not take, a later batch's query being no holder
// (`blast_engine::resolve_seen_queries`; from #2022 until #2011 dev wrote that query's Bioseq there,
// exit 0, where LOSAT 0.2.0 refused these rounds): outfmt 5 alone refuses it (decision
// XT-X7-2c-6), whether the second query's own letters find the sequence or nothing
// (`q_later_nohit.faa`); outfmt 6, whose scope holds one batch, writes. Where the second
// query is the sequence's own record (`q_later_rec.faa`), NCBI's reading of it is the same record
// and outfmt 5 writes. Psiblast's call of outfmt 5 and 15 judges each format as its command line
// alone (line RG item X7-2h). Deltablast runs as its command line runs it (the library does not
// run it). Every case is checked before the test fails, so that a failure names each.
#[test]
fn a_later_rounds_query_of_the_id_of_a_sequence_that_an_earlier_report_shows() {
    let delta = [DELTA_RPSDB[0], DELTA_RPSDB[1], "-num_iterations", "2"];
    let rounds: [(&str, &[&str]); 2] = [
        ("psiblast", &["-num_iterations", "2"]),
        ("deltablast", &delta),
    ];
    let mut differ = Vec::new();
    for (program, options) in rounds {
        for query in ["q_later_own.faa", "q_later_nohit.faa"] {
            let query = format!("tests/db_search/x2df4/{query}");
            match later_round_error(program, &query, options, "5") {
                Some(refusal) if refusal.contains(LATER_QUERY_REFUSAL) => {}
                other => differ.push(format!("{program} {query}: outfmt 5 alone: {other:?}")),
            }
            if let Some(error) = later_round_error(program, &query, options, "6") {
                differ.push(format!("{program} {query}: outfmt 6 alone: {error}"));
            }
        }
        if let Some(error) = later_round_error(program, LATER_RECORD, options, "5") {
            differ.push(format!(
                "{program}: the later query is the sequence's own record: {error}"
            ));
        }
    }
    assert!(differ.is_empty(), "{differ:#?}");
    let argv = later_round_argv(
        "psiblast",
        "tests/db_search/x2df4/q_later_own.faa",
        &["-num_iterations", "2"],
    );
    for formats in [[("15", false), ("5", true)], [("5", true), ("15", false)]] {
        assert_formats_as_alone(&argv, &formats);
    }
}

// The test above in deltablast's one round with `BATCH_SIZE=1` (row
// `db.x2df4.dl.later_own.b1.f5.reject`): one query a batch, as in its rounds; LOSAT 0.2.0 and dev
// until #2011 wrote the second query's Bioseq in the first query's report there. Without
// `BATCH_SIZE` both queries are one batch, whose scope holds the second query at the first report,
// and outfmt 5 writes it there, as NCBI does (row `db.x2df4.dl.later_own.f5`).
#[test]
fn a_later_one_query_batchs_query_of_the_id_of_a_sequence_that_an_earlier_report_shows() {
    let test =
        "a_later_one_query_batchs_query_of_the_id_of_a_sequence_that_an_earlier_report_shows";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let later_own = "tests/db_search/x2df4/q_later_own.faa";
    let refusal = later_round_error("deltablast", later_own, &DELTA_RPSDB, "5")
        .expect("BATCH_SIZE=1, outfmt 5 alone refuses");
    assert!(refusal.contains(LATER_QUERY_REFUSAL), "{refusal}");
    assert_eq!(
        later_round_error("deltablast", LATER_RECORD, &DELTA_RPSDB, "5"),
        None,
        "BATCH_SIZE=1: the later query is the sequence's own record"
    );
}

// The NCBI BLAST+ 2.17.0 row `db.x72c.ps.gen_maker.f15` (`psiblast.x72c.tsv`) beside outfmt 5:
// psiblast's two queries without `-parse_deflines` (generated ids `lcl|Query_1` and `lcl|Query_2`,
// one query a batch) against the database g2, whose sequence `lcl|Query_2`, reported by the first
// query, has the generated id of the later batch's query. Outfmt 15 alone writes the record of the
// query that the report's later making finds (line PS item PS15b-7), outfmt 5 alone refuses the
// find; a call of both writes or refuses each format as its run alone.
#[test]
fn a_generated_id_of_a_later_batchs_query_beside_outfmt_5() {
    let argv = [
        "losat",
        "psiblast",
        "-query",
        "tests/db_search/x72c/g_serp_lig.faa",
        "-db",
        "tests/db_search/x72c/g2",
    ];
    for formats in [[("15", false), ("5", true)], [("5", true), ("15", false)]] {
        assert_formats_as_alone(&argv, &formats);
    }
}

// A database sequence whose Seq-align id, `gb|AAQ00001|`, NCBI BLAST+'s scope matches weakly to
// the ids of several queries read with `-parse_deflines` (two versions of it), in every program.
// Outfmt 5 alone keeps the run's scope, which holds them all: BLASTP and BLASTN write the first
// added of them (item b5-2 of line RG-KB); the other formats alone keep one batch's scope and
// write or refuse as that batch alone finds it (line RG item X7-2h, review RV2H-2 N2): both
// versions in the reporting batch, one in it and one in an earlier batch (its one query), none
// in it (nothing found). A call of outfmt 5 and outfmt 6, in either order, writes or refuses each
// format as its run alone: the call keeps the finds of the two scopes apart (decision
// KB-65-PERFMT).
#[test]
fn a_seq_align_id_of_several_queries_beside_outfmt_5() {
    const CASES: [&[(&str, bool, bool)]; 3] = [
        &[
            ("gb|AAQ00001.1| one", true, false),
            ("gb|AAQ00001.2| two", false, true),
            ("lcl|qz later", false, false),
        ],
        &[
            ("gb|AAQ00001.1| earlier", false, true),
            ("gb|AAQ00001.2| reporting", true, false),
        ],
        &[
            ("gb|AAQ00001.1| one", false, false),
            ("gb|AAQ00001.2| two", false, true),
            ("lcl|qh", true, false),
        ],
    ];
    for search in &DISPLAY_ID_SEARCHES {
        for (case, queries) in CASES.iter().enumerate() {
            eprintln!("{} case {case}", search.program);
            search.judged_with("gb|AAQ00001|", queries, &["-parse_deflines"], |argv| {
                let refuses = |outfmt| search_refusing(argv, &[(outfmt, false)]).0.is_err();
                let xml = ("5", refuses("5"));
                if matches!(search.program, "blastp" | "blastn") {
                    assert!(!xml.1, "outfmt 5 alone writes the first added");
                }
                // Beside the table (one batch's scope) and the pairwise report (one batch's scope,
                // its own walk's verdict: review rv2011b H1 and M2).
                for other in [("6", refuses("6")), ("0", refuses("0"))] {
                    for formats in [[other, xml], [xml, other]] {
                        assert_formats_as_alone(argv, &formats);
                    }
                }
            });
        }
    }
}

// Line RG-XT item x72h-earlier-batch-own-record (NCBI BLAST+ 2.17.0, probes KBE1 to KBE3,
// 2026-12-24): the database sequence `gb|AAQ00009|` and, in two query batches, its own record (the
// same id, title and letters) and a query `gb|AAQ00009.1|` that the id matches weakly, in BLASTP
// and TBLASTX (BLASTN's reader refuses the two ids in one scope of the run), and in outfmt 0 of
// BLASTX and TBLASTN, whose other formats refuse a find in any batch:
// - the own record first (class A1): outfmt 5 alone shows the own record, the sequence's own bytes,
//   and outfmt 6 and 0 alone the weak query of the reporting batch; a call of both writes each
//   format as its run alone (it wrote the sequence itself in both), as the call keeps the finds of
//   the two scopes apart;
// - the weak query first (class A3), which reports the sequence: NCBI's scope keeps that lookup for
//   the run and searches the own record as the weak query in outfmt 5, which LOSAT refuses.
#[test]
fn an_own_record_query_of_another_batch_beside_a_weak_query_of_the_reporting_batch() {
    const OWN: &str = "gb|AAQ00009| database sequence";
    for search in &DISPLAY_ID_SEARCHES {
        if search.program == "blastn" {
            continue;
        }
        eprintln!("{}", search.program);
        let other_molecule = matches!(search.program, "blastx" | "tblastn");
        let judged = |queries: &[(&str, bool, bool)], xml: bool, weak_first: bool| {
            search.judged_with("gb|AAQ00009|", queries, &["-parse_deflines"], |argv| {
                let (alone, sinks, _) = search_refusing(argv, &[("0", false)]);
                assert_eq!(alone, Ok(()), "outfmt 0 alone");
                let report = String::from_utf8_lossy(&sinks[0]).into_owned();
                assert!(report.contains(">AAQ00009.1 weak"), "{report}");
                for other in [("6", other_molecule), ("0", false)] {
                    for formats in [[other, ("5", xml)], [("5", xml), other]] {
                        // BLASTX's and TBLASTN's shared search ends with the error of a refused
                        // outfmt 5 where the weak query comes first; the calls of the library and
                        // LOSAT Web give each format its run alone there. With the own record first
                        // it judges both formats itself.
                        if other_molecule && weak_first {
                            assert_owned_formats_as_alone(argv, &formats);
                        } else {
                            assert_formats_as_alone(argv, &formats);
                        }
                    }
                }
            });
        };
        let own_first = [
            (OWN, true, false),
            ("lcl|kfill", false, true),
            ("gb|AAQ00009.1| weak", true, false),
        ];
        judged(&own_first, other_molecule, false);
        judged(
            &[("gb|AAQ00009.1| weak", true, true), (OWN, true, false)],
            true,
            true,
        );
    }
}

// Line RG-XT item X7-2g-R3, review RV_R3FE F1 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`): a call of
// outfmt 5 and another format in which one database sequence, `gb|AAQ00001|`, is found by several
// queries of the run (so the walks note each scope's finds apart) and another, `lcl|s1`, is an
// earlier batch's query, its own record: the part of the call that keeps one batch's scope writes
// the second as the sequence itself, as its command line alone, in the description lines and in the
// fields that a query's Bioseq shows otherwise (`stitle`, outfmt 15) too.
#[test]
fn an_own_record_query_of_another_batch_beside_a_sequence_that_several_queries_find() {
    for search in &DISPLAY_ID_SEARCHES[..2] {
        eprintln!("{}", search.program);
        let drawn = |seed| drawn(search.nucleotide.0, seed);
        let (letter, pad) = search.pad;
        let ends_batch = [drawn(44), vec![letter; pad]].concat();
        let queries = [
            ("lcl|s1 database sequence", drawn(12)),
            ("gb|AAQ00001.1| one", drawn(43)),
            ("gb|AAQ00001.2| two", ends_batch),
            ("lcl|q both", [drawn(11), drawn(12)].concat()),
        ];
        let subjects = [("gb|AAQ00001|", 11), ("lcl|s1", 12)];
        search.judged_of_database(&subjects, &queries, &["-parse_deflines"], |argv| {
            for other in ["0", "1", "6", "6 qseqid stitle", "15"] {
                for formats in [
                    [(other, false), ("5", false)],
                    [("5", false), (other, false)],
                ] {
                    assert_formats_as_alone(argv, &formats);
                }
            }
        });
    }
}

// Line RG-XT item X7-2g-R3, review RV_R3FG G2 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`, `own2.faa`,
// `own2l.faa` and `pu.faa` of `h/lead137/R3FI/pb`): an ordinary self-search of two query batches,
// whose second batch reports the first's query, the sequence's own record. Outfmt 5 shows that
// query's Bioseq, which has no Blast-def-line, and the formats of one batch's scope the sequence
// itself: they differ in `stitle` and `staxids` (`N/A` for a query), in the `accession` of outfmt
// 15 and 16 (none for a query `lcl|s1`) and in outfmt 0's heading (a query's title without its last
// period). A call of both wrote the query in both, exit status 0; each format is now written as its
// command line alone. The same of a query with another title, which a call of both refused.
#[test]
fn an_earlier_batchs_query_with_the_id_of_a_sequence_beside_outfmt_5() {
    for search in &DISPLAY_ID_SEARCHES {
        let wide = matches!(search.program, "blastp" | "blastn");
        if !wide && search.program != "tblastx" {
            continue;
        }
        eprintln!("{}", search.program);
        for (stored, query) in [
            ("lcl|s1 a title.", "lcl|s1 a title."),
            ("gb|AAQ00001| a title.", "gb|AAQ00001| a title."),
            ("gb|AAQ00001| a title.", "gb|AAQ00001| another title"),
        ] {
            let whole = drawn(search.nucleotide.0, 11);
            let (letter, pad) = search.pad;
            let filler = [drawn(search.nucleotide.0, 42), vec![letter; pad]].concat();
            let queries = [
                (query, whole.clone()),
                ("lcl|kfill", filler),
                ("lcl|q plain", whole),
            ];
            search.judged_of_records(stored, &queries, &["-parse_deflines"], |argv| {
                let others: &[&str] = match wide {
                    true => &["0", "6", "6 qseqid stitle", "6 qseqid staxids", "15", "16"],
                    false => &["0", "6", "6 qseqid stitle", "15"],
                };
                for &other in others {
                    for formats in [
                        [(other, false), ("5", false)],
                        [("5", false), (other, false)],
                    ] {
                        assert_formats_as_alone(argv, &formats);
                    }
                }
                let formats = [("5", false), ("6", false), ("6 qseqid stitle", false)];
                assert_formats_as_alone(argv, &formats);
            });
        }
    }
}

// Line RG-XT item X7-2g-R3, review RV_R3FG G6 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`, `nn1.faa`):
// the first batch's query `gb|AF123456.1|LOCN` has the handle of the database sequence
// `gb|AF123456.1|` and another name, and the second batch's query reports that sequence. Outfmt 5
// shows the first query for it and the tables the sequence, the same `saccver`; `sseqid` tells the
// two apart. Each format as its command line alone (a call with outfmt 6 or 7 was refused).
#[test]
fn an_earlier_batchs_query_of_the_same_accession_and_another_name_beside_outfmt_5_in_blastn() {
    let search = &DISPLAY_ID_SEARCHES[1];
    let queries = [
        ("gb|AF123456.1|LOCN named", true, true),
        ("lcl|q plain", true, false),
    ];
    let subject = "gb|AF123456.1|";
    search.judged_with(subject, &queries, &["-parse_deflines"], |argv| {
        for other in ["6", "7", "6 qseqid sseqid"] {
            assert_formats_as_alone(argv, &[("5", false), (other, false)]);
        }
    });
}

/// The records of a FASTA file: each its id and title, and its letters.
type Records<'a> = [(&'a str, Vec<u8>)];

/// A `-db` search of `program`, each query a batch (the tests run it in a child with
/// `BATCH_SIZE=1`): gives `judge` the command line with `options` of the queries `queries` (id and
/// title, letters)
/// under `-parse_deflines` against the databases `databases`, each made of its sequences (as
/// `queries`; a definition line's further lines after `\x01`) with `-parse_seqids` and the options
/// of the second element.
fn one_query_batches(
    program: &str,
    queries: &Records<'_>,
    databases: &[(&Records<'_>, &[&str])],
    options: &[&str],
    judge: impl FnOnce(&[&str]),
) {
    let fasta = |name: &str, records: &Records<'_>| {
        let records: Vec<(&str, &[u8])> = (records.iter())
            .map(|(id, sequence)| (*id, &sequence[..]))
            .collect();
        TempFasta::new(name, &records)
    };
    let folder = temp_path("one_query_batches");
    std::fs::create_dir_all(&folder).expect("database folder");
    let names: Vec<String> = (databases.iter().enumerate())
        .map(|(number, &(records, make))| {
            let input = fasta("one_query_batches_db.fa", records);
            let input = input.0.display().to_string();
            let name = folder.join(format!("db{number}")).display().to_string();
            let kind = if program == "blastp" { "prot" } else { "nucl" };
            let mut words = vec![
                "-in",
                &input,
                "-dbtype",
                kind,
                "-parse_seqids",
                "-out",
                &name,
            ];
            words.extend(make);
            let (mut out, mut diagnostics) = (Vec::new(), Vec::new());
            crate::api::run_makeblastdb(&words, &mut std::io::empty(), &mut out, &mut diagnostics)
                .unwrap_or_else(|error| panic!("makeblastdb: {error}"));
            name
        })
        .collect();
    let queries = fasta("one_query_batches.fa", queries);
    let (query, database) = (queries.0.display().to_string(), names.join(" "));
    let mut argv = vec!["losat", program, "-query", &query, "-db", &database];
    argv.extend(["-parse_deflines", "-evalue", "1e-10"]);
    argv.extend(options);
    judge(&argv);
    let _ = std::fs::remove_dir_all(&folder);
}

/// Each format of `others` beside outfmt 5, in either order, writes as its command line alone
/// (`assert_formats_as_alone`), and its own bytes hold the text beside it, NCBI's.
fn assert_beside_outfmt_5(argv: &[&str], others: &[(&str, &str)]) {
    for &(other, text) in others {
        for formats in [["5", other], [other, "5"]] {
            assert_formats_as_alone(argv, &formats.map(|outfmt| (outfmt, false)));
        }
        assert_report_holds(argv, other, text);
    }
}

/// The report of `outfmt` alone of the command line `argv` holds `text`.
fn assert_report_holds(argv: &[&str], outfmt: &str, text: &str) {
    let report = search_refusing(argv, &[(outfmt, false)]).1.remove(0);
    let report = String::from_utf8_lossy(&report);
    assert!(report.contains(text), "{outfmt}: {text}: {report}");
}

/// [`assert_beside_outfmt_5`] of `program` where outfmt 5's scope alone finds a query for a
/// sequence that another one may answer for: BLASTP makes each format's loads apart, and the other
/// programs' formats get a run each (`assert_each_beside_outfmt_5`).
fn assert_found_beside_outfmt_5(program: &str, argv: &[&str], others: &[(&str, &str)]) {
    if program == "blastp" {
        return assert_beside_outfmt_5(argv, others);
    }
    for &(other, text) in others {
        assert_each_beside_outfmt_5(argv, other);
        assert_report_holds(argv, other, text);
    }
}

// Line RG-XT item X7-2g-R3, review RV_R3FI H1 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`, `w1.fna` and
// `g1.fna` of `h/lead137/RVR3FI/probe`): SAM (outfmt 17) names the sequence by an id of the Bioseq
// that its scope finds: beside outfmt 5, whose scope finds the first batch's query, the sequence's
// own (`gb|AF123456|` and the query `gb|AF123456.1|`; `gi|5|gb|AF123456.1|` and the query `gi|5|`),
// and with SR one `@SQ` line for each name.
#[test]
fn sam_beside_outfmt_5_names_a_sequence_that_an_earlier_batchs_query_finds() {
    let test = "sam_beside_outfmt_5_names_a_sequence_that_an_earlier_batchs_query_finds";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let whole = drawn(true, 11);
    for (stored, query, others) in [
        (
            "gb|AF123456| database sequence",
            "gb|AF123456.1| earlier",
            &[
                ("17", "\nAF123456\t0\tq\t"),
                ("17 SQ", "\nAF123456\t0\tq\t"),
            ][..],
        ),
        (
            "gi|5|gb|AF123456.1| database sequence",
            "gi|5| earlier",
            &[
                ("17", "\nAF123456.1\t0\tq\t"),
                ("17 SR", "SN:5\t"),
                ("17 SR", "SN:AF123456.1\t"),
            ][..],
        ),
    ] {
        let queries = [(query, whole.clone()), ("lcl|q plain", whole.clone())];
        let database = [(stored, whole.clone())];
        one_query_batches("blastn", &queries, &[(&database, &[])], &[], |argv| {
            assert_beside_outfmt_5(argv, others);
        });
    }
}

// Line RG-XT item X7-2g-R3, review RV_R3FI H2 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`, `tp.faa` and
// `tn.fna`): a self-search of a database whose sequences have a taxid, with a taxonomy database: the
// names of the taxid beside outfmt 5 are the sequence's in the second batch's rows, where the first
// batch's query, its own record, has none (LOSAT's BLASTP wrote `N/A` there, exit status 0).
#[test]
fn a_taxids_names_beside_outfmt_5_are_the_sequences() {
    let test = "a_taxids_names_beside_outfmt_5_are_the_sequences";
    let taxdb = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let taxdb = taxdb.join("tests/blast_formatter/in/taxdb_good");
    let taxdb = taxdb.display().to_string();
    let environment = [("BATCH_SIZE", "1"), ("BLASTDB", taxdb.as_str())];
    if !lib_child_support::in_child(module_path!(), test, &environment) {
        return;
    }
    for program in ["blastp", "blastn", "tblastx"] {
        eprintln!("{program}");
        let whole = drawn(program != "blastp", 11);
        let own = "gb|AAQ00001.1| database sequence";
        let queries = [(own, whole.clone()), ("lcl|q plain", whole.clone())];
        let database = [(own, whole)];
        let databases = [(&database[..], &["-taxid", "9606"][..])];
        one_query_batches(program, &queries, &databases, &[], |argv| {
            let others = [
                ("6 qseqid ssciname", "\nq\tHomo sapiens\n"),
                ("6 qseqid staxid saccver", "\nq\t9606\tAAQ00001.1\n"),
                ("18", "Homo sapiens"),
            ];
            assert_beside_outfmt_5(argv, &others);
        });
    }
    // A query of the reporting batch that NCBI's weak rule may take for the sequence, which its own
    // record of the first batch hides in outfmt 5's scope: refused where a field of the taxid's names
    // tells the two apart, as the table alone.
    for program in ["blastp", "blastn"] {
        eprintln!("{program}: a hidden query");
        let whole = drawn(program != "blastp", 11);
        let own = "pir|AB12| database sequence";
        let queries = [(own, whole.clone()), ("pir||AB12 weak", whole.clone())];
        let database = [(own, whole)];
        let databases = [(&database[..], &["-taxid", "9606"][..])];
        one_query_batches(program, &queries, &databases, &[], |argv| {
            assert_formats_as_alone(argv, &[("5", false), ("6 qseqid ssciname", true)]);
        });
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313
// Outfmt 5 after outfmt 8, which prefetches nothing: the prefetch of its own run loads no sequence
// that its scope, which keeps the first batch's query, finds weakly by the id (`gb|AF123456|` and
// the query `gb|AF123456.1|`), so its receiver holds no offset error of the taxonomy database;
// outfmt 6's scope holds the second batch alone, whose prefetch loads the sequence. The same in the
// prefetch of the call's first format, before outfmt 8 (review RVG F4: BLASTN's and TBLASTX's read
// one batch's scope for outfmt 5). Beside outfmt 5 the prefetch of outfmt 6 asks its own scope too,
// where the first batch's query has the id itself (`gb|AF123456.1|`): in one search with outfmt 5
// it holds the second batch's queries alone, before or after outfmt 5.
#[test]
fn a_later_outfmt_5_loads_no_sequence_that_an_earlier_batchs_query_finds_weakly() {
    let test = "a_later_outfmt_5_loads_no_sequence_that_an_earlier_batchs_query_finds_weakly";
    let taxdb = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let taxdb = taxdb.join("tests/seqdb/taxdb/offset_last_past_end");
    let taxdb = taxdb.display().to_string();
    let environment = [("BATCH_SIZE", "1"), ("BLASTDB", taxdb.as_str())];
    if !lib_child_support::in_child(module_path!(), test, &environment) {
        return;
    }
    let offsets = |posts: &[u8]| {
        String::from_utf8_lossy(posts)
            .matches("Offset error at end of taxdb file")
            .count()
    };
    for program in ["blastp", "blastn", "tblastx"] {
        let whole = drawn(program != "blastp", 11);
        let queries = [
            ("gb|AF123456.1| earlier", whole.clone()),
            ("lcl|q plain", whole.clone()),
        ];
        let database = [("gb|AF123456| database sequence", whole)];
        let databases = [(&database[..], &["-taxid", "99990"][..])];
        one_query_batches(program, &queries, &databases, &[], |argv| {
            for (outfmt, errors) in [("5", 0), ("6", 1)] {
                // TBLASTX gives a later format no text of its own reads yet (line WQA's item
                // WALK-F2-tx).
                if program != "tblastx" {
                    let (refused, later) = assert_receivers_as_alone(argv, &["8", outfmt]);
                    assert_eq!(refused, [None, None], "{program}, outfmt {outfmt}");
                    let what = String::from_utf8_lossy(&later[1]);
                    assert_eq!(offsets(&later[1]), errors, "{program}, {outfmt}: {what}");
                }
                let (called, _) =
                    call_with_receivers_as_alone(argv, &[(outfmt, false), ("8", true)]);
                assert_eq!(called.refused, [None, None], "{program}, {outfmt} first");
                let what = String::from_utf8_lossy(&called.posts);
                assert_eq!(
                    offsets(&called.posts),
                    errors,
                    "{program}, {outfmt} first: {what}"
                );
            }
        });
        let own = [("gb|AF123456.1| database sequence", queries[0].1.clone())];
        let databases = [(&own[..], &["-taxid", "99990"][..])];
        one_query_batches(program, &queries, &databases, &[], |argv| {
            for (first, later, errors) in [("6", "5", 1), ("0", "5", 1), ("5", "6", 0)] {
                let (called, _) =
                    call_with_receivers_as_alone(argv, &[(first, false), (later, true)]);
                assert_eq!(called.refused, [None, None], "{program}, {first}, {later}");
                let what = String::from_utf8_lossy(&called.posts);
                assert_eq!(
                    offsets(&called.posts),
                    errors,
                    "{program}, {first}, {later}: {what}"
                );
            }
        });
    }
}

// The prefetch of a later outfmt 5 stops at no sequence that its scope, which keeps the first batch's
// query, finds weakly by the id: beside a database without an accession table the lookup of the id fails
// on a file. A later table's scope holds the second batch alone, whose prefetch stops, so the call ends
// (`shared::later_stop_refusal`) and each format gets a run of its own.
#[test]
fn a_later_outfmt_5_stops_at_no_sequence_that_an_earlier_batchs_query_finds_weakly_in_tblastx() {
    let test =
        "a_later_outfmt_5_stops_at_no_sequence_that_an_earlier_batchs_query_finds_weakly_in_tblastx";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let whole = drawn(true, 11);
    let queries = [
        ("gb|AF123456.1| earlier", whole.clone()),
        ("lcl|q plain", whole.clone()),
    ];
    let database = [("gb|AF123456| database sequence", whole)];
    one_query_batches(
        "tblastx",
        &queries,
        &[(&database[..], &[][..])],
        &[],
        |argv| {
            let mut argv = argv.to_vec();
            let at = argv.iter().position(|&word| word == "-db").unwrap() + 1;
            let databases = format!("tests/db_search/multidb/ldan {}", argv[at]);
            argv[at] = &databases;
            let (result, sinks, _) = search_refusing(&argv, &[("8", false), ("5", false)]);
            assert_eq!(result, Ok(()));
            assert_eq!(sinks[1], search_refusing(&argv, &[("5", false)]).1[0]);
            let (result, ..) = search_refusing(&argv, &[("8", false), ("6", false)]);
            let refusal = result.expect_err("outfmt 6 stops");
            let words = "in a call whose first format reads no subject before its report";
            assert!(refusal.contains(words), "{refusal}");
        },
    );
}

// Line RG-XT item X7-2g-R3, review RVG's cell 133 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`): two databases
// hold `lcl|s1`, so the second one's sequence is written with the first one's record where a report
// loads its subjects one by one (`PRE_FETCH_SEQS_LIMIT`). In outfmt 5's scope the first batch's query
// of that id answers for both; the table's scope of the second batch holds no query of it. Both are
// written, alone and in one call.
#[test]
fn a_shared_id_that_an_earlier_batchs_query_has_is_written_beside_outfmt_5_in_blastp() {
    let test = "a_shared_id_that_an_earlier_batchs_query_has_is_written_beside_outfmt_5_in_blastp";
    let environment = [("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")];
    if !lib_child_support::in_child(module_path!(), test, &environment) {
        return;
    }
    let whole = drawn(false, 11);
    let mut other = whole.clone();
    other[1] = if other[1] == b'A' { b'C' } else { b'A' };
    let queries = [
        ("lcl|s1 earlier", whole.clone()),
        ("lcl|q plain", whole.clone()),
    ];
    let first = [("lcl|s1 one title", whole)];
    let second = [("lcl|s1 one title", other)];
    let databases = [(&first[..], &[][..]), (&second[..], &[][..])];
    one_query_batches("blastp", &queries, &databases, &["-seg", "no"], |argv| {
        for formats in [&["6 sacc"][..], &["6 sacc", "5"], &["5", "6 sacc"]] {
            let call: Vec<_> = formats.iter().map(|&outfmt| (outfmt, false)).collect();
            let (result, sinks, _) = search_refusing(argv, &call);
            assert_eq!(result, Ok(()), "{formats:?}");
            for (outfmt, sink) in formats.iter().zip(&sinks) {
                let report = String::from_utf8_lossy(sink);
                match *outfmt {
                    // (One `Hit` a batch: NCBI joins the two sequences of one id.)
                    "5" => assert_eq!(report.matches("<Hit_id>").count(), 2, "{report}"),
                    _ => assert_eq!(report, "s1\n".repeat(4), "{formats:?}"),
                }
            }
        }
    });
}

// Line RG-XT item X7-2g-R3, review RV_R3FI H3 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`, `tx1.fna`):
// TBLASTX's HSPs of the second batch's query and the sequence lie in two parts of it, of which the
// first batch's query of its id has the first part's letters and not the second's. Beside outfmt 5
// every row of the table reads the sequence's letters.
#[test]
fn every_hsp_of_a_pair_reads_the_sequence_beside_outfmt_5_in_tblastx() {
    let test = "every_hsp_of_a_pair_reads_the_sequence_beside_outfmt_5_in_tblastx";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let part = |seed, length| codons(&drawn_protein(seed, length));
    let (one, gap, two) = (part(5, 90), part(9, 33), part(6, 60));
    let changed: Vec<u8> = (two.iter().enumerate())
        .map(|(at, &letter)| match (at % 6, letter) {
            (1, b'A') => b'C',
            (1, _) => b'A',
            _ => letter,
        })
        .collect();
    let database = [(
        "gb|AF123456.1| database sequence",
        [&one[..], &gap, &two].concat(),
    )];
    let queries = [
        (
            "gb|AF123456.1| earlier",
            [&one[..], &gap, &changed].concat(),
        ),
        ("lcl|q plain", [&one[..], &[b'N'; 30], &two].concat()),
    ];
    let databases = [(&database[..], &[][..])];
    one_query_batches("tblastx", &queries, &databases, &["-seg", "no"], |argv| {
        assert_beside_outfmt_5(
            argv,
            &[
                ("6", "\nq\tAF123456.1\t100.000\t"),
                ("6 qseqid saccver nident sframe", "\nq\tAF123456.1\t"),
            ],
        );
        let table = search_refusing(argv, &[("5", false), ("6", false)])
            .1
            .remove(1);
        let table = String::from_utf8_lossy(&table);
        let rows: Vec<&str> = table.lines().filter(|row| row.starts_with("q\t")).collect();
        let starts: std::collections::BTreeSet<bool> = (rows.iter())
            .filter_map(|row| row.split('\t').nth(8)?.parse::<usize>().ok())
            .map(|start| start <= one.len())
            .collect();
        assert_eq!(starts.len(), 2, "HSPs in both parts: {table}");
        assert!(
            rows.iter().all(|row| row.contains("\t100.000\t")),
            "{table}"
        );
    });
}

// Line RG-XT item X7-2g-R3, review RV_R3FI H4 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`, `hc.faa` and
// `hd.faa`): two databases, of which the second's sequence `lcl|hq7` has a second line `lcl|x9`, the
// id of the first's sequence. The table's scope of one batch loads `lcl|hq7` for the second query,
// and its record then answers `lcl|x9` for the third (`slen` 120); outfmt 5's scope of the run finds
// the first query for `lcl|hq7`, loads nothing, and shows `lcl|x9` itself (`Hit_len` 110). BLASTP
// makes the loads of each apart, each with the finds of its own scope, so the call writes both, with
// the first query of `lcl|hq7`'s letters (`hc.faa`) too.
#[test]
fn a_sequence_that_another_ones_line_answers_in_one_batchs_scope_alone_beside_outfmt_5() {
    let test =
        "a_sequence_that_another_ones_line_answers_in_one_batchs_scope_alone_beside_outfmt_5";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let (holder, other) = (drawn(false, 11), drawn(false, 12));
    let own: Vec<u8> = (other[..110].iter().enumerate())
        .map(|(at, &letter)| match (at % 9, letter) {
            (4, b'A') => b'W',
            (4, _) => b'A',
            _ => letter,
        })
        .collect();
    let first = [
        ("lcl|x9 own x9", own),
        ("lcl|big one", drawn_protein(77, 900)),
        ("lcl|big2 one", drawn_protein(78, 900)),
    ];
    let second = [
        (
            "lcl|hq7 holder own\x01lcl|x9 line holding x9",
            holder.clone(),
        ),
        ("lcl|s2 second", drawn(false, 13)),
    ];
    let databases = [(&first[..], &[][..]), (&second[..], &[][..])];
    const TABLE: &str = "6 qseqid saccver slen";
    for (title, letters) in [
        ("lcl|hq7 other letters", drawn(false, 99)),
        ("lcl|hq7 holder own", holder.clone()),
    ] {
        let queries = [
            (title, letters),
            ("lcl|k plain", holder.clone()),
            ("lcl|q plain", other.clone()),
        ];
        one_query_batches("blastp", &queries, &databases, &[], |argv| {
            let (xml, xml_sinks, _) = search_refusing(argv, &[("5", false)]);
            assert_eq!(xml, Ok(()), "{title}: outfmt 5 alone");
            let xml = String::from_utf8_lossy(&xml_sinks[0]);
            assert!(xml.contains("<Hit_len>110</Hit_len>"), "{title}: {xml}");
            let (table, _, _) = search_refusing(argv, &[(TABLE, false)]);
            assert_eq!(table, Ok(()), "{title}: the table alone");
            for formats in [["5", TABLE], [TABLE, "5"]] {
                assert_formats_as_alone(argv, &formats.map(|outfmt| (outfmt, false)));
            }
        });
    }
}

// Line RG-XT item X7-2g-R3, review RV_R3FI J1 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`, `n1.faa` of
// `h/lead137/RVR3FI/probe`): a self-search of a merged database beside unmerged ones. The first
// query is found for `sp|P0C001.1|AAA_HUMAN` in outfmt 5's scope alone, and the merged record, which
// holds that id too, answers `gb|AAQ00001.1|`: by that sequence's own lookup, in every scope.
#[test]
fn a_merged_record_that_a_sequences_own_lookup_gives_is_written_beside_outfmt_5() {
    let test = "a_merged_record_that_a_sequences_own_lookup_gives_is_written_beside_outfmt_5";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let (two, three) = ("sp|P0C001.1|AAA_HUMAN two", "gb|AAQ00001.1| three");
    for program in ["blastp", "blastn", "tblastx"] {
        eprintln!("{program}");
        let whole = drawn(program != "blastp", 11);
        let own = if program == "blastp" { "XP" } else { "NM" };
        let merged = format!("ref|{own}_000001.1| merged record\x01{two}\x01{three}");
        let queries = [(two, whole.clone()), ("lcl|q plain", whole.clone())];
        let merged = [(merged.as_str(), whole.clone())];
        let (second, third) = ([(two, whole.clone())], [(three, whole.clone())]);
        let both = [second[0].clone(), third[0].clone()];
        let unmerged = [
            vec![(&second[..], &[][..]), (&third[..], &[][..])],
            vec![(&both[..], &[][..])],
        ];
        for unmerged in unmerged {
            let mut databases = vec![(&merged[..], &[][..])];
            databases.extend(unmerged);
            one_query_batches(program, &queries, &databases, &[], |argv| {
                let mut others = vec![
                    ("6 qseqid sseqid slen stitle", "\tmerged record\n"),
                    ("7", "\nq\t"),
                ];
                if program == "blastp" {
                    others.push(("11", "AAQ00001"));
                }
                let table = search_refusing(argv, &[(others[0].0, false)]).1.remove(0);
                let table = String::from_utf8_lossy(&table);
                let mut rows = table.lines().filter(|row| row.starts_with("q\t"));
                assert!(rows.all(|row| row.ends_with("\tmerged record")), "{table}");
                assert_found_beside_outfmt_5(program, argv, &others);
            });
        }
    }
}

/// The table of the tests of the loads of two scopes.
const HOLDER_TABLE: &str = "6 qseqid sseqid slen stitle";

/// Outfmt 5 and the table `HOLDER_TABLE` of the command line `argv` (`program`), whose own scopes
/// show other records for one sequence: each alone writes NCBI's bytes, which hold `xml` and
/// `table`, and the call of both writes each as alone (`assert_each_beside_outfmt_5`).
fn assert_apart_beside_outfmt_5(program: &str, argv: &[&str], xml: &str, table: &str) {
    for (outfmt, text) in [("5", xml), (HOLDER_TABLE, table)] {
        let (alone, sinks, _) = search_refusing(argv, &[(outfmt, false)]);
        // TBLASTX's table refuses some of these holders alone too.
        if program == "tblastx" && outfmt == HOLDER_TABLE && alone.is_err() {
            continue;
        }
        assert_eq!(alone, Ok(()), "{program}: {outfmt} alone");
        let report = String::from_utf8_lossy(&sinks[0]);
        assert!(report.contains(text), "{program}: {text}: {report}");
    }
    assert_each_beside_outfmt_5(argv, HOLDER_TABLE);
    // BLASTP makes each format's loads apart; the programs of one walk refuse their one search
    // (`FormatThrow::over_batches`), and the formats' runs alone write them (`api::alone`).
    if program != "blastp" {
        let call = search_refusing(argv, &[("5", false), (HOLDER_TABLE, false)]).0;
        assert!(call.is_err(), "{program}: one search");
    }
}

/// A call of outfmt 5 and `other`, in either order, through the owner of the formats' runs alone
/// (`ReportOutputs::search_formats_alone`, as the library's and LOSAT Web's calls): each as its
/// command line alone, its error where that fails.
fn assert_each_beside_outfmt_5(argv: &[&str], other: &str) {
    let fails = search_refusing(argv, &[(other, false)]).0.is_err();
    for formats in [
        [("5", false), (other, fails)],
        [(other, fails), ("5", false)],
    ] {
        assert_owned_formats_as_alone(argv, &formats);
    }
}

// Line RG-XT item X7-2g-R3, J1's fix and review RV_R3FK L1 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`,
// `h/lead137/R3FK/probe`, inputs `T` and `U`, and `one.py blastp "7.5 3.7 5" "5o p"`): the first
// query has an id of a record that the table's scope loads for `gb|AAQ00007.1|` or for
// `gb|AAQ00005.1|`, and outfmt 5's scope of the run gives that query for it and loads nothing: it
// shows another sequence of the id, or the sequence itself, where the table shows that record; in
// the third case the table shows the sequence itself and outfmt 5 another one.
#[test]
fn a_holder_that_one_scope_alone_loads_beside_outfmt_5() {
    let test = "a_holder_that_one_scope_alone_loads_beside_outfmt_5";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let (five, seven) = ("gb|AAQ00005.1| five", "gb|AAQ00007.1| seven");
    let (three, tee) = ("gb|AAQ00003.1| three", "gb|AAQ00003.1| tee");
    let two = |first: &str, second: &str| format!("{first}\x01{second}");
    for (titles, xml, table) in [
        (
            [two(five, seven), two(tee, seven), seven.to_string()],
            "<Hit_def>tee &gt;gb|AAQ00007.1| seven</Hit_def>",
            "\tfive\n",
        ),
        // Outfmt 5 alone, which shows the second record itself, refuses it in every program.
        (
            [two(five, seven), two(seven, three), three.to_string()],
            "",
            "\tfive\n",
        ),
        (
            [two(seven, five), two(tee, seven), five.to_string()],
            "<Hit_def>tee &gt;gb|AAQ00007.1| seven</Hit_def>",
            "\tseven\n",
        ),
    ] {
        for program in ["blastp", "blastn", "tblastx"] {
            eprintln!("{program} {titles:?}");
            let nucleotide = program != "blastp";
            let whole = drawn(nucleotide, 11);
            let records = titles.each_ref().map(|title| [(&title[..], whole.clone())]);
            let databases = records.each_ref().map(|record| (&record[..], &[][..]));
            let queries = [
                ("gb|AAQ00005.1| other letters", drawn(nucleotide, 99)),
                ("lcl|q plain", whole.clone()),
            ];
            one_query_batches(program, &queries, &databases, &[], |argv| {
                if !xml.is_empty() {
                    assert_apart_beside_outfmt_5(program, argv, xml, table);
                    // Outfmt 8 loads nothing: the one walk is outfmt 5's, with its scope's finds.
                    for formats in [["8", "5"], ["5", "8"]] {
                        assert_formats_as_alone(argv, &formats.map(|outfmt| (outfmt, false)));
                    }
                    return;
                }
                for formats in [&["5"][..], &["5", HOLDER_TABLE], &[HOLDER_TABLE, "5"]] {
                    let formats: Vec<_> = formats.iter().map(|&outfmt| (outfmt, false)).collect();
                    assert!(search_refusing(argv, &formats).0.is_err(), "{program}");
                }
            });
        }
    }
}

// Line RG-XT item X7-2g-R3 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`, `h/lead137/R3FL/probe`): no query has
// a sequence's id. The scope that outfmt 5 keeps for the run shows, for `gb|AAQ00007.1|` of the
// second batch, the record that the first batch loaded, and the table's, emptied after each batch,
// the record that the data loader holds now: LOSAT wrote outfmt 5's in the table too, exit status 0.
#[test]
fn a_record_of_an_earlier_batch_is_kept_in_outfmt_5s_scope_alone() {
    let test = "a_record_of_an_earlier_batch_is_kept_in_outfmt_5s_scope_alone";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let titles = [
        "gb|AAQ00007.1| seven",
        "gb|AAQ00009.1| nine\x01gb|AAQ00007.1| seven",
    ];
    for program in ["blastp", "blastn", "tblastx"] {
        let whole = drawn(program != "blastp", 11);
        let records = titles.map(|title| [(title, whole.clone())]);
        let databases = records.each_ref().map(|record| (&record[..], &[][..]));
        let queries = [("lcl|q1 plain", whole.clone()), ("lcl|q plain", whole)];
        one_query_batches(program, &queries, &databases, &[], |argv| {
            let table = "\tnine\n";
            assert_apart_beside_outfmt_5(program, argv, "<Hit_def>seven</Hit_def>", table);
        });
    }
}

// Line RG-XT item X7-2g-R3, review RV_R3FM M1 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`, `m1.py` of
// `h/lead138/RVR3FM/probe`): the same search with formats that write nothing of the difference (the
// Seq-align's id, the scores, the length and the letters, which both records have). One search
// writes the call of two of them, and TBLASTX's tables alone, which LOSAT refused; the two queries
// have the same letters, so the same rows. Beside outfmt 5, and where a field shows the other
// record (`stitle`: `nine`; `sallseqid`) or in outfmt 0, each format is its command line's.
// `-parse_deflines` changes nothing: no query has an id of a sequence. A positive list
// (`-taxids`) changes no byte of NCBI's rows (review RVR3FQ N2, `pf.py` and `list18.py` of
// `h/lead140/R3FQ/pr`), so its calls of two formats, of one walk, write those without it. A table
// alone that is written batch by batch (BLASTN's, TBLASTX's `6` and `7`) is refused there: the
// second batch's walk knows the other record, which `ShownHolders::shown` refuses under a list.
#[test]
fn a_record_that_no_other_format_shows_apart_is_written_beside_outfmt_5() {
    let test = "a_record_that_no_other_format_shows_apart_is_written_beside_outfmt_5";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let titles = [
        "gb|AAQ00007.1| seven",
        "gb|AAQ00009.1| nine\x01gb|AAQ00007.1| seven",
    ];
    let one_title = [
        "gb|AAQ00007.1| same",
        "gb|AAQ00009.1| same\x01gb|AAQ00007.1| same",
    ];
    for program in ["blastn", "tblastx"] {
        let whole = drawn(true, 11);
        let list = &["-taxids", "9606", "-no_taxid_expansion"][..];
        for (titles, options) in [
            (titles, &[][..]),
            (one_title, &[][..]),
            (titles, list),
            (one_title, list),
        ] {
            let taxid: &[&str] = match options.is_empty() {
                true => &[],
                false => &["-taxid", "9606"],
            };
            let records = titles.map(|title| [(title, whole.clone())]);
            let databases = records.each_ref().map(|record| (&record[..], taxid));
            let queries = [
                ("lcl|q1 plain", whole.clone()),
                ("lcl|q2 plain", whole.clone()),
            ];
            one_query_batches(program, &queries, &databases, options, |argv| {
                let mut written = vec![
                    "6",
                    "7",
                    "10",
                    "6 qseqid sseqid",
                    "6 qseqid saccver evalue",
                    "6 qseqid sseqid slen",
                ];
                let mut apart = vec!["6 qseqid sallseqid", "0"];
                // The organism report of a taxid depends on the taxonomy database of the machine.
                if options.is_empty() {
                    written.push("18");
                }
                if titles == one_title {
                    written.push("6 qseqid sseqid stitle");
                } else {
                    apart.push("6 qseqid sseqid stitle");
                }
                if !options.is_empty() {
                    let plain = &argv[..argv.len() - options.len()];
                    let same = |formats: &[&str]| {
                        let formats: Vec<_> = formats.iter().map(|&x| (x, false)).collect();
                        let [listed, plain] = [argv, plain].map(|argv| {
                            let (call, sinks, _) = search_refusing(argv, &formats);
                            assert_eq!(call, Ok(()), "{program}: {argv:?}: {formats:?}");
                            sinks
                        });
                        for ((outfmt, _), (listed, plain)) in
                            formats.iter().zip(listed.iter().zip(&plain))
                        {
                            assert!(!listed.is_empty());
                            assert!(listed == plain, "{program}: {outfmt} of {formats:?}");
                        }
                    };
                    for outfmt in written {
                        same(&[outfmt, "7"]);
                        assert_each_beside_outfmt_5(argv, outfmt);
                        if program == "tblastx" && !["6", "7"].contains(&outfmt) {
                            same(&[outfmt]);
                        }
                    }
                    for outfmt in apart {
                        assert_each_beside_outfmt_5(argv, outfmt);
                    }
                    return;
                }
                for outfmt in written {
                    let (alone, bytes, _) = search_refusing(argv, &[(outfmt, false)]);
                    assert_eq!(alone, Ok(()), "{program}: {outfmt} alone");
                    let table = String::from_utf8_lossy(&bytes[0]);
                    let rows = |query: &str| -> Vec<&str> {
                        (table.lines())
                            .filter_map(|row| row.strip_prefix(query))
                            .collect()
                    };
                    if outfmt != "18" {
                        assert!(!rows("q1").is_empty(), "{program}: {outfmt}: {table}");
                        assert_eq!(rows("q1"), rows("q2"), "{program}: {outfmt}");
                    }
                    assert_formats_as_alone(argv, &[(outfmt, false), ("7", false)]);
                    assert_each_beside_outfmt_5(argv, outfmt);
                }
                for outfmt in apart {
                    assert_each_beside_outfmt_5(argv, outfmt);
                }
            });
        }
    }
}

// Line RG-XT item X7-2g-R3, review RV_R3FM N1 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`, `big.py` of
// `h/lead138/RVR3FM/probe`, 12 sequences of three databases, two of them merged): NCBI's object
// manager keeps ten blobs, so a sequence loaded again registers its ids again, and LOSAT does not
// know which record the scope of a later batch gives for an id. Every one writes the same rows, so
// the table alone, and a call of two, are written from one search, and beside outfmt 5 each format
// is its command line's.
#[test]
fn a_record_whose_order_is_not_known_is_written_where_no_format_shows_it_apart() {
    let test = "a_record_whose_order_is_not_known_is_written_where_no_format_shows_it_apart";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let letters: Vec<Vec<u8>> = (0..12)
        .map(|at| drawn(true, 100 + at)[..90].to_vec())
        .collect();
    let single = |at: usize| format!("gb|AAQ{}.1| s{at}", 10000 + at);
    let merged = |at: usize, first: usize| {
        let own = |line: usize| format!("gb|AAR{}.1| m{at}", first + at * 40 + line);
        let more: Vec<String> = (1..4).map(|line| format!("\x01{}", own(line))).collect();
        format!("{}\x01{}{}", own(0), single(at), more.concat())
    };
    let titles: Vec<Vec<String>> = vec![
        (0..12).map(single).collect(),
        (0..12).map(|at| merged(at, 30000)).collect(),
        (0..12).map(|at| merged(at, 60000)).collect(),
    ];
    let records: Vec<Vec<(&str, Vec<u8>)>> = (titles.iter())
        .map(|titles| {
            (titles.iter().zip(&letters))
                .map(|(title, letters)| (title.as_str(), letters.clone()))
                .collect()
        })
        .collect();
    let databases: Vec<_> = (records.iter())
        .map(|records| (&records[..], &[][..]))
        .collect();
    let queries = ["q0 plain", "q1 plain", "q2 plain"].map(|title| (title, letters.concat()));
    for (program, options) in [
        ("blastn", &["-task", "blastn", "-dust", "no"][..]),
        ("tblastx", &["-seg", "no"][..]),
    ] {
        one_query_batches(program, &queries, &databases, options, |argv| {
            for formats in [["6", "7"], ["10", "6 qseqid sseqid"]] {
                assert_formats_as_alone(argv, &formats.map(|outfmt| (outfmt, false)));
            }
            for outfmt in ["6", "7", "6 qseqid sallseqid"] {
                assert_each_beside_outfmt_5(argv, outfmt);
            }
        });
    }
}

// Line RG-XT item X7-2g-R3, review RV_R3FM N2 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`, `fo.py` of
// `h/lead138/RVR3FM/probe`): outfmt 5 finds the first query, the sequence's own record, for the
// sequence in every report (it is masked, so that it reports nothing itself), and the scopes of
// the two other batches give the sequence itself and then the merged record, which the tables do
// not show apart.
#[test]
fn a_sequence_that_outfmt_5_shows_as_a_query_alone_is_written_beside_it() {
    let test = "a_sequence_that_outfmt_5_shows_as_a_query_alone_is_written_beside_it";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let seven = "gb|AAQ00007.1| seven";
    let nine = format!("gb|AAQ00009.1| nine\x01{seven}");
    let whole = drawn(true, 11);
    let (first, second) = ([(seven, whole.clone())], [(&nine[..], whole.clone())]);
    let databases = [(&first[..], &[][..]), (&second[..], &[][..])];
    let queries = [
        (seven, whole.to_ascii_lowercase()),
        ("lcl|q2 plain", whole.clone()),
        ("lcl|q3 plain", whole.clone()),
    ];
    for program in ["blastn", "tblastx"] {
        one_query_batches(program, &queries, &databases, &["-lcase_masking"], |argv| {
            for outfmt in ["6", "7", HOLDER_TABLE] {
                assert_each_beside_outfmt_5(argv, outfmt);
            }
        });
    }
}

/// Gives `judge`, for BLASTN and TBLASTX, the program and its command line (`one_query_batches`) of
/// three queries against a merged record H of the definition lines `holder` and a sequence S of
/// `subject`, each a database of its own, H's first where `holder_first`: the second query finds H
/// and then S, the others S alone.
fn holder_and_subject(
    (holder, subject): (&str, &str),
    holder_first: bool,
    judge: impl Fn(&str, &[&str]),
) {
    let [one, two, three] = [11, 12, 13].map(|seed| drawn(true, seed));
    let changed = (two.iter().enumerate()).map(|(at, &letter)| match (at % 20, letter) {
        (1, b'A') => b'C',
        (1, _) => b'A',
        _ => letter,
    });
    let sequence: Vec<u8> = one.iter().copied().chain(changed).collect();
    let holders = [(holder, [two.clone(), three].concat())];
    let subjects = [(subject, sequence)];
    let queries = [
        ("lcl|q1 plain", one.clone()),
        ("lcl|q2 plain", two),
        ("lcl|q3 plain", one),
    ];
    let mut databases = [(&holders[..], &[][..]), (&subjects[..], &[][..])];
    if !holder_first {
        databases.reverse();
    }
    for (program, options) in [
        ("blastn", &["-task", "blastn", "-dust", "no"][..]),
        ("tblastx", &["-seg", "no"][..]),
    ] {
        one_query_batches(program, &queries, &databases, options, |argv| {
            judge(program, argv);
        });
    }
}

// Line RG-XT item X7-2g-R3, review RVR3FP O1, O2 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`,
// `PRE_FETCH_SEQS_LIMIT=0`, `line2.py` and `null.py` of `h/lead139/RVR3FP/probe`): the search of
// `holder_and_subject`, whose H holds S's id twice:
// - in its first line, and weakly in its second, by which its own load puts it into the scope: NCBI
//   writes `gb|AAQ00007|` for the first query and `gi|5|gb|AAQ00007.1|` for the second (`same` for
//   both, the one title, which LOSAT writes);
// - with the version, after a line without it, of which the loader builds the Bioseq, S's database
//   first: the scope finds S for the first query and none for the third (`N/A`).
// LOSAT took S's own record for all of them. Refused, as before; BLASTN writes the table alone.
#[test]
fn a_record_that_a_load_may_not_give_is_not_taken_for_one() {
    let test = "a_record_that_a_load_may_not_give_is_not_taken_for_one";
    let variables = [("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")];
    if !lib_child_support::in_child(module_path!(), test, &variables) {
        return;
    }
    let holder = "gb|AAQ00007| same\x01gi|5|gb|AAQ00007.1| same";
    let titles = "6 qseqid stitle";
    for (subject, holder_first, table) in [
        ("gb|AAQ00007| same", true, "6 qseqid sseqid"),
        ("gb|AAQ00007.1| same", false, titles),
    ] {
        holder_and_subject((holder, subject), holder_first, |program, argv| {
            let both = [(table, false), ("7 qseqid sseqid stitle", false)];
            let refused = search_refusing(argv, &both).0;
            assert!(refused.is_err(), "{program}: {subject}: {table}");
            if program == "tblastx" {
                let refused = search_refusing(argv, &both[..1]).0;
                assert!(refused.is_err(), "{subject}: {table} alone");
            }
            if table != titles {
                let (written, report, _) = search_refusing(argv, &[(titles, false)]);
                assert_eq!(written, Ok(()), "{program}: {titles}");
                let report = String::from_utf8_lossy(&report[0]);
                for query in ["q1", "q2", "q3"] {
                    assert!(report.contains(&format!("{query}\tsame\n")), "{report}");
                }
                assert!(report.lines().all(|row| row.ends_with("\tsame")));
            }
        });
    }
}

// Line RG-XT item X7-2g-R3, review RVR3FS S2 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`,
// `PRE_FETCH_SEQS_LIMIT=0`, `t5.py` of `h/lead143/R3FS/probe`): the search of `holder_and_subject`
// whose lookup of S's id gives H first, of whose first line, without that id, the loader builds the
// Bioseq: the scope finds none for S in any batch. Every table writes the empty handle as NCBI does
// (#2239; LOSAT refused it): `Unknown` and `N/A`, after H's row the title that H's left. Two tables of
// one call are each as alone. Outfmt 5 refuses the second query, whose two hits follow each other with
// matching ids, alone and beside a table.
#[test]
fn a_sequence_for_which_every_batchs_scope_finds_none_is_written_with_the_empty_handle() {
    let test =
        "a_sequence_for_which_every_batchs_scope_finds_none_is_written_with_the_empty_handle";
    let variables = [("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")];
    if !lib_child_support::in_child(module_path!(), test, &variables) {
        return;
    }
    let holder = "gb|AAQ00007| same\x01gb|AAQ00007.1| same";
    let titles = "6 qseqid stitle";
    let ids = "7 qseqid sseqid stitle";
    holder_and_subject((holder, "gb|AAQ00007.1| same"), true, |program, argv| {
        for (table, expected) in [
            (titles, &["q1\tN/A", "q2\tsame", "q3\tN/A"][..]),
            (
                ids,
                &[
                    "q1\tUnknown\tN/A",
                    "q2\tgb|AAQ00007|\tsame",
                    "q2\tUnknown\tsame",
                    "q3\tUnknown\tN/A",
                ],
            ),
        ] {
            let (written, report, _) = search_refusing(argv, &[(table, false)]);
            assert_eq!(written, Ok(()), "{program}: {table}");
            let report = String::from_utf8_lossy(&report[0]);
            let mut rows: Vec<&str> = report.lines().filter(|row| !row.starts_with('#')).collect();
            // TBLASTX's HSPs of a pair show the same names.
            rows.dedup();
            assert_eq!(rows, expected, "{program}: {table}");
            for formats in [[("5", true), (table, false)], [(table, false), ("5", true)]] {
                assert_owned_formats_as_alone(argv, &formats);
            }
        }
        assert_formats_as_alone(argv, &[(titles, false), (ids, false)]);
    });
}

// Line RG-XT item X7-2g-R3, review RVR3FQ N1 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`,
// `PRE_FETCH_SEQS_LIMIT=0`, `sr.py` of `h/lead140/RVR3FQ/probe`): the query finds H and then S,
// whose id H's one line holds beside a name or after another id. NCBI's scope gives H's Bioseq for
// both, and SAM with `SR` lists a Bioseq once a query: one `@SQ` line, H's (`AAQ00007.1`,
// `NM_000005.1`). LOSAT wrote S's own record with a line of its own. Refused, as before.
#[test]
fn sam_with_sr_is_refused_where_the_record_of_a_sequence_is_not_told() {
    let test = "sam_with_sr_is_refused_where_the_record_of_a_sequence_is_not_told";
    let variables = [("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")];
    if !lib_child_support::in_child(module_path!(), test, &variables) {
        return;
    }
    let [one, two] = [11, 12].map(|seed| drawn(true, seed));
    let changed = (one.iter().enumerate()).map(|(at, &letter)| match (at % 20, letter) {
        (1, b'A') => b'C',
        (1, _) => b'A',
        _ => letter,
    });
    let sequence: Vec<u8> = changed.chain(two.iter().copied()).collect();
    let other = [one.clone(), drawn(true, 13)].concat();
    let queries = [("lcl|q1 plain", one)];
    let subjects = [("gb|AAQ00007.1| same", sequence)];
    for holder in [
        "gi|5|gb|AAQ00007.1|LOC7 same",
        "ref|NM_000005.1||gb|AAQ00007.1| same",
    ] {
        let holders = [(holder, other.clone())];
        let databases = [(&subjects[..], &[][..]), (&holders[..], &[][..])];
        let options = ["-task", "blastn", "-dust", "no"];
        one_query_batches("blastn", &queries, &databases, &options, |argv| {
            for formats in [&["17 SR"][..], &["17 SR", "6 qseqid evalue"][..]] {
                let formats: Vec<_> = formats.iter().map(|&outfmt| (outfmt, false)).collect();
                let refused = search_refusing(argv, &formats).0;
                assert!(refused.is_err(), "{holder}: {formats:?}");
            }
        });
    }
}

// The same in ONE database (`wk0.py` of `h/lead137/R3FL/probe`): `sp|P00001.1|NAME_B` and
// `sp||NAME_B`, which NCBI's scope takes for one another weakly where it reads the subjects one by
// one (`PRE_FETCH_SEQS_LIMIT=0`).
#[test]
fn a_weak_match_of_an_earlier_batch_is_kept_in_outfmt_5s_scope_alone() {
    let test = "a_weak_match_of_an_earlier_batch_is_kept_in_outfmt_5s_scope_alone";
    let settings = [("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")];
    if !lib_child_support::in_child(module_path!(), test, &settings) {
        return;
    }
    for program in ["blastp", "blastn"] {
        let nucleotide = program != "blastp";
        let (one, two) = (drawn(nucleotide, 11), drawn(nucleotide, 12));
        let records = [
            ("sp|P00001.1|NAME_B one", one.clone()),
            ("sp||NAME_B two", two.clone()),
        ];
        let queries = [("lcl|q1 plain", one), ("lcl|q plain", two)];
        one_query_batches(program, &queries, &[(&records, &[])], &[], |argv| {
            let xml = search_refusing(argv, &[("5", false)]).1.remove(0);
            let xml = String::from_utf8_lossy(&xml);
            assert_eq!(xml.matches("<Hit_def>one</Hit_def>").count(), 2, "{xml}");
            let table = "\ttwo\n";
            assert_apart_beside_outfmt_5(program, argv, "<Hit_def>one</Hit_def>", table);
        });
    }
}

// Line RG-XT item X7-2g-R3, review RV_R3FK L2 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`, `a.py` and `k3.py`
// of `h/lead137/RVR3FK/probe`): self-searches of a merged database beside unmerged ones whose record
// both scopes show: a PDB entry of two chains, one id in three databases, and the merged database
// after the unmerged one.
#[test]
fn a_merged_record_that_both_scopes_show_beside_outfmt_5() {
    let test = "a_merged_record_that_both_scopes_show_beside_outfmt_5";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let (two, three) = ("sp|P0C001.1|AAA_HUMAN two", "gb|AAQ00001.1| three");
    let (a, b) = ("pdb|1ABC|A Chain A, three", "pdb|1ABC|B Chain B, other");
    for program in ["blastp", "blastn", "tblastx"] {
        let nucleotide = program != "blastp";
        let own = if nucleotide { "NM" } else { "XP" };
        let (whole, other) = (drawn(nucleotide, 11), drawn(nucleotide, 12));
        let merged = |third: &str| format!("ref|{own}_000001.1| merged record\x01{two}\x01{third}");
        let second = format!("{b}\x01ref|{own}_000002.1| second");
        let (chains, whole_ids) = (merged(a), merged(three));
        let (w, o) = (|| whole.clone(), || other.clone());
        for (query, databases) in [
            (
                two,
                vec![
                    vec![(&chains[..], w()), (&second[..], o())],
                    vec![(a, w()), (b, o())],
                    vec![(two, w())],
                ],
            ),
            (
                two,
                vec![
                    vec![(&whole_ids[..], w())],
                    vec![(three, w())],
                    vec![(three, w())],
                    vec![(two, w())],
                ],
            ),
            (
                three,
                vec![vec![(two, w()), (three, w())], vec![(&whole_ids[..], w())]],
            ),
        ] {
            eprintln!("{program} {databases:?}");
            let databases: Vec<_> = (databases.iter())
                .map(|records| (&records[..], &[][..]))
                .collect();
            let queries = [(query, w()), ("lcl|q plain", w())];
            one_query_batches(program, &queries, &databases, &[], |argv| {
                let others = [(HOLDER_TABLE, "\tmerged record\n"), ("7", "\nq\t")];
                assert_found_beside_outfmt_5(program, argv, &others);
            });
        }
    }
}

// Line RG-XT item X7-2g-R3, review RV_R3FI J2 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`, `m1.faa`): the
// first query reports a sequence whose lookup gives a merged record, and the second query is that
// sequence's own record. NCBI's scope of outfmt 5 keeps the merged record for the id in the second
// and third batches; LOSAT wrote the query there, exit status 0. Refused, in outfmt 5 alone and
// beside a table, which finds the query in its batch alone.
#[test]
fn a_later_batchs_own_record_that_a_merged_record_answers_is_refused_in_outfmt_5() {
    let test = "a_later_batchs_own_record_that_a_merged_record_answers_is_refused_in_outfmt_5";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let two = "sp|P0C001.1|AAA_HUMAN two";
    for program in ["blastp", "blastn", "tblastx"] {
        eprintln!("{program}");
        let whole = drawn(program != "blastp", 11);
        let own = if program == "blastp" { "XP" } else { "NM" };
        let merged = format!("ref|{own}_000001.1| merged record\x01{two}");
        let merged = [(merged.as_str(), whole.clone())];
        let second = [(two, whole.clone())];
        let queries = [
            ("lcl|q0 earlier", whole.clone()),
            (two, whole.clone()),
            ("lcl|q plain", whole.clone()),
        ];
        let databases = [(&merged[..], &[][..]), (&second[..], &[][..])];
        one_query_batches(program, &queries, &databases, &[], |argv| {
            let table = "6 qseqid sseqid slen stitle";
            assert_eq!(search_refusing(argv, &[(table, false)]).0, Ok(()));
            let refusal = search_refusing(argv, &[("5", false)]).0;
            let refusal = refusal.expect_err("the kept lookup");
            assert!(
                refusal.contains("in outfmt 5 where a later query batch"),
                "{refusal}"
            );
            for formats in [[("5", true), (table, false)], [(table, false), ("5", true)]] {
                assert_owned_formats_as_alone(argv, &formats);
                let formats = formats.map(|(outfmt, _)| (outfmt, false));
                assert!(search_refusing(argv, &formats).0.is_err(), "{program}");
            }
        });
        // Where no later batch reports the sequence, outfmt 5 shows the merged record once (review
        // RV_R3FK L4): the first query is the reverse complement.
        if program == "blastn" {
            let complement = |letter: &u8| match letter {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            };
            let mut queries = queries.clone();
            queries[0].1 = whole.iter().rev().map(complement).collect();
            let minus = ["-strand", "minus"];
            one_query_batches(program, &queries, &databases, &minus, |argv| {
                let (xml, sinks, _) = search_refusing(argv, &[("5", false)]);
                assert_eq!(xml, Ok(()), "no later batch reports the sequence");
                let xml = String::from_utf8_lossy(&sinks[0]);
                assert_eq!(xml.matches("<Hit_def>merged record").count(), 2, "{xml}");
            });
        }
        // Without the merged record the later query is the sequence that outfmt 5 shows.
        one_query_batches(program, &queries, &databases[1..], &[], |argv| {
            assert_beside_outfmt_5(argv, &[("6 qseqid sseqid", "\nq\tsp|P0C001.1|")]);
        });
    }
}

// Line RG-XT item X7-2g-R3, review RV_R3FI H6 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`, `lc.faa`):
// outfmt 5 under `-query_loc` shows an earlier batch's query that is the sequence's own record as
// that query's Bioseq, whose title has no last period, as without the range. (The first query is
// masked, so that it does not report the sequence in its own batch, which LOSAT refuses under a
// range.)
#[test]
fn an_earlier_batchs_own_record_under_query_loc_in_outfmt_5() {
    let test = "an_earlier_batchs_own_record_under_query_loc_in_outfmt_5";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    for program in ["blastp", "blastn", "tblastx"] {
        eprintln!("{program}");
        let whole = drawn(program != "blastp", 11);
        let own = "gb|AAQ00100.1| a title.";
        let queries = [
            (own, whole.to_ascii_lowercase()),
            ("lcl|q plain", whole.clone()),
        ];
        let range = if program == "blastp" { "1-90" } else { "1-300" };
        let database = [(own, whole)];
        let databases = [(&database[..], &[][..])];
        for located in [true, false] {
            let options = ["-lcase_masking", "-query_loc", range];
            let options = &options[..if located { 3 } else { 1 }];
            one_query_batches(program, &queries, &databases, options, |argv| {
                let (xml, sinks, _) = search_refusing(argv, &[("5", false)]);
                assert_eq!(xml, Ok(()), "{program}");
                let xml = String::from_utf8_lossy(&sinks[0]);
                assert_eq!(
                    xml.matches("<Hit_def>a title</Hit_def>").count(),
                    1,
                    "{xml}"
                );
                assert!(!xml.contains("<Hit_def>a title.</Hit_def>"), "{xml}");
                assert_beside_outfmt_5(argv, &[("6 qseqid stitle", "q\ta title.\n")]);
            });
        }
    }
}

// Line RG-XT item X7-2g-R3, review RV_R3FE F2 (NCBI BLAST+ 2.17.0, `BATCH_SIZE=1`): the database
// sequence `pir|AB12|`, its own record in the first batch, and in the second the query `pir||AB12`,
// which reports it and which LOSAT cannot tell whether NCBI's weak rule takes for it
// (`relation::weak_match_may_hold`; outfmt 0 and 6 alone refuse it). In a call with outfmt 5 the
// formats that write the same bytes for both write them: the default table, whose `saccver` is
// `AB12` for both and whose counted letters are those of the query's 100, `sallacc` and the
// archive. Those that show the two apart (the description line, `sseqid`) are refused as alone, and
// so is BLASTN's outfmt 17 with SR of a query of the sequence's letters (review RV_R3FG G3: NCBI
// writes `@SQ SN:AB12 LN:300` twice, one line for each Seq-id; LOSAT wrote one, exit status 0).
// Where an id of the batch surely blocks NCBI's rule (`pir|AB34|NAMEX`, review RV_R3FG G1), the
// sequence itself is written in the formats that show the two apart too, in TBLASTX as well, whose
// outfmt 0 writes a found query since #2070: the description line's lookup by the display id, which
// is the same id, is not refused there.
#[test]
fn a_query_of_the_batch_that_may_match_beside_an_earlier_own_record_and_outfmt_5() {
    for search in DISPLAY_ID_SEARCHES[..2]
        .iter()
        .chain(&DISPLAY_ID_SEARCHES[4..])
    {
        eprintln!("{}", search.program);
        let whole = drawn(search.nucleotide.0, 11);
        let (letter, pad) = search.pad;
        let queries = [
            ("pir|AB12| database sequence", whole.clone()),
            (
                "lcl|kfill",
                [drawn(search.nucleotide.0, 42), vec![letter; pad]].concat(),
            ),
            ("pir||AB12 weak", whole[..whole.len() * 5 / 6].to_vec()),
        ];
        // TBLASTX reports an HSP a frame, so that its table has several rows a query.
        let one_row = search.program != "tblastx";
        if one_row {
            search.judged_of_records("pir|AB12|", &queries, &["-parse_deflines"], |argv| {
                for formats in [[("11", false), ("5", false)], [("5", false), ("11", false)]] {
                    assert_formats_as_alone(argv, &formats);
                }
                let xml = search_refusing(argv, &[("5", false)]).1.remove(0);
                for (at, other, start) in [
                    (0, "6", "AB12\tAB12\t100.000\t"),
                    (1, "6", "AB12\tAB12\t100.000\t"),
                    (1, "6 qaccver sallacc", "AB12\tAB12"),
                ] {
                    let mut formats = [("5", false); 2];
                    formats[at] = (other, false);
                    let (call, sinks, _) = search_refusing(argv, &formats);
                    assert_eq!(call, Ok(()), "{formats:?}");
                    assert!(sinks[1 - at] == xml, "outfmt 5 as alone");
                    let table = String::from_utf8_lossy(&sinks[at]);
                    let rows: Vec<&str> = table.lines().collect();
                    let same = |row: &&str| row.starts_with(start);
                    assert!(rows.len() == 2 && rows.iter().all(same), "{table}");
                }
                for other in ["0", "6 qseqid sseqid"] {
                    for formats in [[(other, true), ("5", false)], [("5", false), (other, true)]] {
                        assert_formats_as_alone(argv, &formats);
                    }
                }
            });
        }
        let mut queries = queries;
        queries[2].1 = whole.clone();
        if search.program == "blastn" {
            search.judged_of_records("pir|AB12|", &queries, &["-parse_deflines"], |argv| {
                assert_formats_as_alone(argv, &[("5", false), ("17 SR", true)]);
            });
        }
        let blocked = [
            queries[0].clone(),
            queries[1].clone(),
            // Short: BLASTN, whose batch sizes adapt, ends the second batch at a longer query.
            (
                "pir|AB34|NAMEX other",
                drawn(search.nucleotide.0, 43)[..40].to_vec(),
            ),
            ("pir||AB12 weak", whole[..whole.len() * 5 / 6].to_vec()),
        ];
        let heading = format!(">pir|AB12| database sequence\nLength={}\n", whole.len());
        search.judged_of_records("pir|AB12|", &blocked, &["-parse_deflines"], |argv| {
            let xml = search_refusing(argv, &[("5", false)]).1.remove(0);
            for (other, shown, times) in [
                ("0", heading.as_str(), 2),
                ("6 qseqid sseqid", "pir||AB12\tpir|AB12|\n", 1),
            ] {
                let (call, sinks, _) = search_refusing(argv, &[("5", false), (other, false)]);
                assert_eq!(call, Ok(()), "{other}");
                assert!(sinks[0] == xml, "outfmt 5 as alone");
                let report = String::from_utf8_lossy(&sinks[1]);
                let count = report.matches(shown).count();
                let rows = other != "0" && !one_row;
                assert!(count == times || rows && count > times, "{other}: {report}");
            }
        });
    }
}

// The third case of `a_seq_align_id_of_several_queries_beside_outfmt_5` in PSIBLAST (one query a
// batch), beside outfmt 15, which shares a search with outfmt 5: the run's scope finds
// `gb|AAQ00001.2|`, whose letters are not the sequence's, and the batch's scope none. NCBI BLAST+
// makes each format's next PSSM of its own scope's find and LOSAT one for the call, so a round that
// makes a PSSM refuses the sequence (`query_bioseq::scopes_pssm_refusal`, which
// `FoundWriters::search_reads` tells of the PSSM); a round that makes none writes each format as
// its run alone.
#[test]
fn a_psiblast_round_refuses_a_sequence_whose_pssm_letters_two_scopes_take_apart() {
    const QUERIES: [(&str, bool, bool); 3] = [
        ("gb|AAQ00001.1| one", false, true),
        ("gb|AAQ00001.2| two", false, true),
        ("lcl|qh", true, true),
    ];
    fn search(iterations: &str, judge: impl FnOnce(&[&str])) {
        let options = ["-parse_deflines", "-num_iterations", iterations];
        PSIBLAST.judged_with("gb|AAQ00001|", &QUERIES, &options, judge);
    }
    let orders = [["5", "15"], ["15", "5"]].map(|order| order.map(|outfmt| (outfmt, false)));
    search("1", |argv| {
        for formats in &orders {
            assert_formats_as_alone(argv, formats);
        }
    });
    search("2", |argv| {
        for (outfmt, hit) in [("5", "gb|AAQ00001.2|"), ("15", "gb|AAQ00001|")] {
            let (alone, sinks, _) = search_refusing(argv, &[(outfmt, false)]);
            assert_eq!(alone, Ok(()), "outfmt {outfmt} alone");
            assert!(
                String::from_utf8_lossy(&sinks[0]).contains(hit),
                "outfmt {outfmt} alone finds {hit}"
            );
        }
        for formats in &orders {
            let refusal = search_refusing(argv, formats)
                .0
                .expect_err("one PSSM for two scopes");
            assert!(
                refusal.contains("which the run's scope (outfmt 5) and the scope of")
                    && refusal.contains("(psiblast)"),
                "{formats:?}: {refusal}"
            );
        }
    });
}

// TBLASTX's rows of a found query that ends inside a plus-strand HSP's subject row
// (`query_bioseq::tblastx_rows_throw`, review rv2011b M1): the queries `gb|AAQ00001.1| one` and
// `gb|AAQ00001.2| two` of 200 nucleotides and `lcl|pad` (unknown bases that end the first query
// batch, which finds nothing), then `lcl|qh` (the database sequence's letters, a later batch),
// against the one sequence `gb|AAQ00001|` of 360 nucleotides. Outfmt 5 alone keeps the run's scope,
// whose weak find of `gb|AAQ00001|` is the better version, `.2` (`seqid::relation::better_handle`),
// shorter than the HSP's subject row: its rows throw, NCBI BLAST+ 2.17.0 writes
// `CAlnVec::TranslateNAToAA`'s error and leaves the query's iteration open without hits, and LOSAT
// refuses the sequence (`refuse_rows_past_found_query_len`). Outfmt 6 alone keeps the reporting
// batch's scope, which finds none, and writes NCBI's six rows of the sequence. Where `.2` itself
// ends the first batch (10,202 nucleotides, no `lcl|pad`), outfmt 5 alone writes NCBI's hit of it
// and outfmt 6 alone the same rows. A call of both, in either order, checks each format's rows in
// the finds of its own scope (the call keeps the two scopes' finds apart, decision KB-65-PERFMT)
// and writes or refuses each format as its command line alone (review rv2011d N1 of line RG-KB).
#[test]
fn tblastx_checks_each_formats_rows_in_the_finds_of_its_own_scope() {
    // NCBI BLAST+ 2.17.0's outfmt 6 of both inputs.
    const ROWS: &str = concat!(
        "qh\tAAQ00001\t100.000\t120\t0\t0\t1\t360\t1\t360\t2.99e-89\t308\n",
        "qh\tAAQ00001\t100.000\t119\t0\t0\t358\t2\t358\t2\t1.07e-76\t266\n",
        "qh\tAAQ00001\t100.000\t120\t0\t0\t360\t1\t360\t1\t2.02e-72\t252\n",
        "qh\tAAQ00001\t100.000\t119\t0\t0\t3\t359\t3\t359\t6.63e-71\t247\n",
        "qh\tAAQ00001\t100.000\t119\t0\t0\t359\t3\t359\t3\t2.77e-68\t238\n",
        "qh\tAAQ00001\t100.000\t119\t0\t0\t2\t358\t2\t358\t3.00e-57\t202\n",
    );
    let search = &DISPLAY_ID_SEARCHES[4];
    assert_eq!(search.program, "tblastx");
    let short = |seed: u64| {
        let mut letters = codons(&drawn_protein(seed, 66));
        letters.extend(b"AC");
        letters
    };
    let padded = |mut letters: Vec<u8>| {
        letters.extend(std::iter::repeat_n(search.pad.0, search.pad.1));
        letters
    };
    let qh = ("lcl|qh", codons(&drawn_protein(11, 120)));
    // The queries, and whether outfmt 5 alone refuses.
    let inputs = [
        (
            vec![
                ("gb|AAQ00001.1| one", short(41)),
                ("gb|AAQ00001.2| two", short(42)),
                ("lcl|pad", padded(Vec::new())),
                qh.clone(),
            ],
            true,
        ),
        (
            vec![
                ("gb|AAQ00001.1| one", short(41)),
                ("gb|AAQ00001.2| two", padded(short(42))),
                qh,
            ],
            false,
        ),
    ];
    for (records, throws) in inputs {
        search.judged_of_records("gb|AAQ00001|", &records, &["-parse_deflines"], |argv| {
            let (xml, sinks, _) = search_refusing(argv, &[("5", false)]);
            assert_eq!(
                xml.is_err(),
                throws,
                "outfmt 5 alone: the run's find `.2` ends inside the HSP where it is short"
            );
            if !throws {
                let xml = String::from_utf8_lossy(&sinks[0]);
                for line in [
                    "<Hit_id>gb|AAQ00001.2|</Hit_id>",
                    "<Hit_def>two</Hit_def>",
                    "<Hit_len>10202</Hit_len>",
                ] {
                    assert!(xml.contains(line), "outfmt 5 alone: NCBI's hit, {line}");
                }
            }
            let (table, sinks, _) = search_refusing(argv, &[("6", false)]);
            assert_eq!(
                table,
                Ok(()),
                "outfmt 6 alone: the batch's scope finds none"
            );
            assert_eq!(
                String::from_utf8_lossy(&sinks[0]),
                ROWS,
                "outfmt 6 alone: NCBI's rows"
            );
            for formats in [[("5", throws), ("6", false)], [("6", false), ("5", throws)]] {
                assert_formats_as_alone(argv, &formats);
            }
        });
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:707-740, 2295-2314
// A self-search (line RG-XT item X7-2h-V3, probe `self3` of h/lead90/SELF.md): the queries of
// `tests/db_search/x72h/` against the database made of the same file (`makeblastdb -parse_seqids`
// of NCBI BLAST+ 2.17.0), `-parse_deflines`, `BATCH_SIZE=1` (each query a batch). The first
// query `v3p1` (`v3n1`) finds the third, `v3p3` (`v3n3`), a later batch's query that outfmt 5's
// scope of the run finds by the database sequence's own Seq-align id: NCBI writes the reporting
// batch's XML with the sequence itself and searches that query as the sequence; the third query
// finds the first, an earlier batch's query, which outfmt 5 shows as that query's Bioseq and the
// formats whose scope holds one batch as the sequence itself. Where the query is the sequence's own
// record (the same ids, title and letters: LOSAT's own rule for `-db`, Owner-delegated, the
// criterion of Owner decision 15, which X7-6 superseded for `-subject`, Q-X76-15=A) both are the
// same bytes, and every format of LOSAT Web's call (outfmt 5 its own, then 6, 7, 11 and 0) writes
// as its command line alone, in BLASTP, BLASTN and TBLASTX (rows `db.x72h.*` hold NCBI's outfmt 5,
// and TBLASTX's pairwise report, which writes each query's self-hit in its own batch from the
// found query's record since line RG item X7-3 PR-D, `db.x72h.tx.self.f0`;
// PSIBLAST's outfmt 5, which cuts the hit lists before each round's PSSM, is searched apart from
// its other formats by LOSAT Web and the library, `BlastpApp::search_cuts`: its row
// `db.x72h.ps.self.f5` checks it alone). Where the later query's title is another
// (`self_p_title.faa`), outfmt 5 keeps LOSAT's refusal with its words and the other formats write.
#[test]
fn a_self_search_writes_each_format_where_a_later_batchs_query_is_the_sequences_own_record() {
    let test =
        "a_self_search_writes_each_format_where_a_later_batchs_query_is_the_sequences_own_record";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    const FIXTURES: &str = "tests/db_search/x72h";
    // The formats of the call, each with whether its command line alone refuses.
    let web = |xml: bool| {
        [
            ("5", xml),
            ("6", false),
            ("7", false),
            ("11", false),
            ("0", false),
        ]
    };
    for (program, query, database) in [
        ("blastp", "self_p.faa", "self_p"),
        ("blastn", "self_n.fna", "self_n"),
        ("tblastx", "self_n.fna", "self_n"),
    ] {
        eprintln!("{program}");
        let (query, database) = (
            format!("{FIXTURES}/{query}"),
            format!("{FIXTURES}/{database}"),
        );
        let argv = [
            "losat",
            program,
            "-query",
            &query,
            "-db",
            &database,
            "-parse_deflines",
        ];
        assert_formats_as_alone_with(&argv, &web(false), true);
    }
    let query = format!("{FIXTURES}/self_p_title.faa");
    let database = format!("{FIXTURES}/self_p");
    let argv = [
        "losat",
        "blastp",
        "-query",
        &query,
        "-db",
        &database,
        "-parse_deflines",
    ];
    let refusal = search_refusing(&argv, &[("5", false)])
        .0
        .expect_err("outfmt 5 alone of another title");
    assert!(
        refusal.contains(
            "database sequence 2 has the Seq-id of a query read with -parse_deflines (or of the \
             PSSM query of -in_pssm) in the query batch that reports it"
        ),
        "{refusal}"
    );
    assert_formats_as_alone_with(&argv, &web(true), true);
}
