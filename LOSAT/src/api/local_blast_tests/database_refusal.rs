//! Refusals of `-db` library calls that every program makes alike:
//! - `run_local` refuses `-db` with one text (`RUN_LOCAL_DB_REFUSAL`) before it writes anything:
//!   it searches the caller's subject records, and a `-db` search runs through the program's
//!   `run_local_database`. No NCBI counterpart: the caller contract of LOSAT's entries.
//! - the description tables' refusal of a database sequence whose display id finds a query, beside
//!   outfmt 5, whose scope holds the queries of every batch (line RG item X7-2h).
//! - outfmt 5's find of a later query batch's query by a database sequence's own Seq-align id,
//!   refused only where that query is not the sequence's own record (a self-search, line RG-XT
//!   item X7-2h-V3).

use super::blastp::drawn_protein;
use super::support::{
    assert_formats_as_alone, assert_formats_as_alone_with, assert_owned_formats_as_alone,
    assert_refused_beside_outfmt_5, assert_rows_show_their_records, fasta_own_records,
    search_refusing, shows_own_records, temp_path, OwnRecord, TempFasta,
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
        let subject_nucleotide = self.nucleotide.1;
        let records: Vec<(&str, &[u8])> = records
            .iter()
            .map(|(id, sequence)| (*id, &sequence[..]))
            .collect();
        let queries = TempFasta::new("display_id_queries.fa", &records);
        let subject = TempFasta::new(
            "display_id_subject.fa",
            &[(
                &format!("{subject_id} database sequence"),
                &drawn(subject_nucleotide, 11),
            )],
        );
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
// - of a later batch's query: each format as its command line alone;
// - of an earlier batch's query: each format as its command line alone too (no display id is looked
//   up among the queries: the title is the hit's own);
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
// `gb|AAQ00001|`), in PSIBLAST, whose description lines write the title of the query that the scope
// finds (`FoundShown::note_described`), and in BLASTN and BLASTP, whose lines write the hit's own.
// Outfmt 0 alone asks the scope of the reporting batch; beside outfmt 5 (not in PSIBLAST, which refuses
// the two in one search) it writes the same line, never the title of another batch's query (line
// RG item X7-2h, review RV2H-1 B2-1), also where the run's scope does not tell the batches of
// several weak queries and the reporting batch holds none: the description lines look the id up
// in the reporting batch's keys and write the sequence's own title (review rv2011b M2 of line
// RG-KB, decision KB-65-PERFMT).
#[test]
fn a_display_id_of_queries_of_several_batches_beside_outfmt_5() {
    const ARGS: &[&str] = &["-parse_deflines"];
    const PIR: &str = "pir|KCPIR7|";
    const GB: &str = "gb|AAQ00001|";
    // The display id, the queries and the title in PSIBLAST's outfmt 0's description line alone.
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
        .chain([&PSIBLAST])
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
                let title = match shows_own_records(search.program) {
                    true => "database sequence",
                    false => title,
                };
                assert!(line.contains(title), "outfmt 0 alone: {line}");
                // PSIBLAST refuses outfmt 0 and 5 in one search.
                let beside: &[[&str; 2]] = match search.program {
                    "psiblast" => &[],
                    _ => &[["0", "5"], ["5", "0"]],
                };
                for formats in beside {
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

/// The rows and outfmt 5 of the search `argv`, BLASTN's, BLASTP's, BLASTX's, TBLASTN's or
/// TBLASTX's, of two queries, a hit of the one database sequence `id` (`DisplayIdSearch::judged_with`) and a later
/// batch's query `later` that has its id, show that sequence with its own title and letters, and
/// the later query with its own name and length.
fn assert_seq_align_id_shown_as_itself(argv: &[&str], id: &str) {
    let letters = drawn(!matches!(argv[1], "blastp" | "blastx"), 11);
    let query_length = drawn(!matches!(argv[1], "blastp" | "tblastn"), 11)
        .len()
        .to_string();
    let length = letters.len().to_string();
    let own = OwnRecord::new(&format!("{id} database sequence"), &letters);
    assert_rows_show_their_records(argv, &[own], &[id]);
    let (result, sinks, _) = search_refusing(argv, &[("5", false)]);
    assert_eq!(result, Ok(()), "outfmt 5 alone");
    let xml = String::from_utf8_lossy(&sinks[0]);
    let values = |tag: &str| -> Vec<&str> {
        xml.lines()
            .filter_map(|line| line.trim().strip_prefix(&format!("<{tag}>")))
            .map(|line| line.split('<').next().unwrap_or_default())
            .collect()
    };
    assert_eq!(values("Hit_def"), ["database sequence"], "{id}");
    assert_eq!(values("Hit_len"), [length], "{id}");
    assert_eq!(values("Iteration_query-def")[1..], ["later"], "{id}");
    assert_eq!(values("Iteration_query-len")[1..], [query_length], "{id}");
}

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
// found weakly (`pir||KCPIR7`) the formats write or refuse as alone as well. BLASTN, BLASTP, BLASTX,
// TBLASTN and TBLASTX look no sequence up by its id: every format writes the database sequence
// itself, and the later query is searched and written as itself
// (`assert_seq_align_id_shown_as_itself`).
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
                let xml = ("5", !shows_own_records(search.program));
                for other in others {
                    for formats in [[(other, false), xml], [xml, (other, false)]] {
                        assert_formats_as_alone(argv, &formats);
                    }
                }
                if shows_own_records(search.program) {
                    assert_seq_align_id_shown_as_itself(argv, "lcl|qz");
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
                let xml = ("5", !shows_own_records(search.program));
                assert_eq!(refuses("5"), xml.1, "{}: outfmt 5 alone", search.program);
                for other in others {
                    let other = (other, refuses(other));
                    for formats in [[other, xml], [xml, other]] {
                        assert_formats_as_alone(argv, &formats);
                    }
                }
                if shows_own_records(search.program) {
                    assert_seq_align_id_shown_as_itself(argv, "pir|KCPIR7|");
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

// A database sequence, the hit of the second of two queries, whose Seq-align id is the first
// query's, an earlier batch's: PSIBLAST, which reads one query a batch. Outfmt 5 keeps the run's
// scope, which finds that query, and shows it; 15 and 16, which share its search
// (`BlastpApp::list_cut`), keep one batch's, which does not hold it, and show the sequence itself.
// By the id itself and by one that it matches weakly, both read with `-parse_deflines`, and by a
// generated id without it. One search of outfmt 5 and another format refuses the other
// (`query_bioseq::earlier_batch_refusal`), and the owner of a format's run alone then gives each
// format its run alone (`api::alone`), as the library does.
#[test]
fn a_seq_align_id_of_an_earlier_batchs_query_beside_outfmt_5() {
    for (subject, earlier, shown, parse, refusal) in [
        (
            "lcl|qz",
            "lcl|qz earlier",
            "earlier",
            true,
            "has the Seq-align id lcl|qz, the id of an earlier query batch's query read with \
             -parse_deflines: NCBI BLAST+ keeps the run's scope",
        ),
        (
            "gb|AAQ00001|",
            "gb|AAQ00001.1| earlier",
            "earlier",
            true,
            "has the Seq-align id gb|AAQ00001|, which NCBI BLAST+'s scope can match weakly to the \
             id of an earlier query batch's query read with -parse_deflines: NCBI BLAST+ keeps",
        ),
        (
            "lcl|Query_1",
            "one earlier",
            "one earlier",
            false,
            "has the Seq-align id lcl|Query_1, the generated id of an earlier query batch's query: \
             NCBI BLAST+ keeps the run's scope",
        ),
    ] {
        let options: &[&str] = if parse { &["-parse_deflines"] } else { &[] };
        let queries = [(earlier, false, true), ("lcl|qh reporting", true, true)];
        PSIBLAST.judged_with(subject, &queries, options, |argv| {
            let report = |outfmt| {
                let (result, sinks, _) = search_refusing(argv, &[(outfmt, false)]);
                assert_eq!(result, Ok(()), "{subject}: outfmt {outfmt} alone");
                String::from_utf8_lossy(&sinks[0]).into_owned()
            };
            let (xml, json) = (report("5"), report("15"));
            let shown = format!("<Hit_def>{shown}</Hit_def>");
            assert!(xml.contains(&shown), "{subject}: {xml}");
            assert!(json.contains("\"title\": \"database sequence\""), "{subject}: {json}");
            for other in ["15", "16"] {
                for formats in [[other, "5"], ["5", other]] {
                    assert_refused_beside_outfmt_5(argv, &formats, refusal);
                    assert_owned_formats_as_alone(argv, &formats.map(|outfmt| (outfmt, false)));
                }
            }
        });
    }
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
// the ids of several queries read with `-parse_deflines` (two versions of it): both versions in the
// reporting batch, one in it and one in an earlier batch (its one query), none in it (line RG item
// X7-2h, review RV2H-2 N2). BLASTN, BLASTP, BLASTX, TBLASTN and TBLASTX write the sequence itself in
// every format, and a call of outfmt 5 and another format, in either order, writes each as its run
// alone. PSIBLAST, whose outfmt 5 alone keeps the run's scope, which holds them all: the next test.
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
                let (result, sinks, _) = search_refusing(argv, &[("5", false)]);
                assert_eq!(result, Ok(()), "outfmt 5 alone");
                let report = String::from_utf8_lossy(&sinks[0]);
                assert!(report.contains("<Hit_def>database sequence</Hit_def>"));
                // Beside the table and the pairwise report.
                for other in [("6", refuses("6")), ("0", refuses("0"))] {
                    for formats in [[other, xml], [xml, other]] {
                        assert_formats_as_alone(argv, &formats);
                    }
                }
            });
        }
    }
}

// The third case above in PSIBLAST (one query a batch), beside outfmt 15, which shares a search
// with outfmt 5: the run's scope finds `gb|AAQ00001.2|`, whose letters are not the sequence's, and
// the batch's scope none. NCBI BLAST+ makes each format's next PSSM of its own scope's find and
// LOSAT one for the call, so a round that makes a PSSM refuses the sequence
// (`query_bioseq::scopes_pssm_refusal`, which `FoundWriters::search_reads` tells of the PSSM); a
// round that makes none writes each format as its run alone.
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

// TBLASTX writes a hit as the sequence that it is aligned to, also where NCBI's scope finds a query
// by the sequence's Seq-align id (PD-LOSAT-NCBI-DEFECTS): the queries `gb|AAQ00001.1| one` and
// `gb|AAQ00001.2| two` of 200 nucleotides and `lcl|pad` (unknown bases that end the first query
// batch, which finds nothing), then `lcl|qh` (the database sequence's letters, a later batch),
// against the one sequence `gb|AAQ00001|` of 360 nucleotides. Outfmt 5 keeps the run's scope, whose
// weak find of `gb|AAQ00001|` is the query `.2`: NCBI BLAST+ 2.17.0 writes that query as the hit
// where it is long (10,202 nucleotides, no `lcl|pad`), and where it is short
// `CAlnVec::TranslateNAToAA`'s error and an open iteration without hits. LOSAT writes
// `gb|AAQ00001|` in both, as NCBI's outfmt 6 (the reporting batch's scope, which finds none), and a
// call of both formats, in either order, writes each as its command line alone.
#[test]
fn tblastx_writes_the_hit_itself_where_a_formats_scope_finds_a_query() {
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
    let inputs = [
        vec![
            ("gb|AAQ00001.1| one", short(41)),
            ("gb|AAQ00001.2| two", short(42)),
            ("lcl|pad", padded(Vec::new())),
            qh.clone(),
        ],
        vec![
            ("gb|AAQ00001.1| one", short(41)),
            ("gb|AAQ00001.2| two", padded(short(42))),
            qh,
        ],
    ];
    for records in inputs {
        search.judged_of_records("gb|AAQ00001|", &records, &["-parse_deflines"], |argv| {
            let (xml, sinks, _) = search_refusing(argv, &[("5", false)]);
            assert_eq!(xml, Ok(()), "outfmt 5 alone");
            let xml = String::from_utf8_lossy(&sinks[0]);
            for line in ["<Hit_id>gb|AAQ00001|</Hit_id>", "<Hit_len>360</Hit_len>"] {
                assert!(xml.contains(line), "outfmt 5 alone: the hit itself, {line}");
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
            for formats in [[("5", false), ("6", false)], [("6", false), ("5", false)]] {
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
// and TBLASTX's pairwise report, `db.x72h.tx.self.f0`; BLASTN's, BLASTP's and TBLASTX's hits
// are the database's own records;
// PSIBLAST's outfmt 5, which cuts the hit lists before each round's PSSM, is searched apart from
// its other formats by LOSAT Web and the library, `BlastpApp::search_cuts`: its row
// `db.x72h.ps.self.f5` checks it alone). Where the later query's title is another
// (`self_p_title.faa`), every format shows the hit's own.
#[test]
fn a_self_search_writes_each_format_where_a_later_batchs_query_is_the_sequences_own_record() {
    let test =
        "a_self_search_writes_each_format_where_a_later_batchs_query_is_the_sequences_own_record";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    const FIXTURES: &str = "tests/db_search/x72h";
    // The formats of the call, each with whether its command line alone refuses.
    let web = ["5", "6", "7", "11", "0"].map(|outfmt| (outfmt, false));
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
        assert_formats_as_alone_with(&argv, &web, true);
        if shows_own_records(program) {
            let own = fasta_own_records(&[&query]);
            let argv = [&argv[..], &["-evalue", "1e-10"]].concat();
            assert_rows_show_their_records(&argv, &own, &[]);
        }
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
    // The queries' titles are not the hits': each hit shows its own.
    let own = fasta_own_records(&["tests/db_search/x72h/self_p.faa"]);
    assert_rows_show_their_records(&argv, &own, &[]);
    assert_formats_as_alone_with(&argv, &web, true);
}
