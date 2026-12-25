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
use super::lib_child_support;
use super::support::{
    assert_formats_as_alone, assert_formats_as_alone_with, assert_refused_beside_outfmt_5,
    search_refusing, temp_path, TempFasta,
};
use crate::api::local_blast::{
    run_local_blastn, run_local_blastp, run_local_blastx, run_local_tblastn, run_local_tblastx,
    OutputSink, ReportOutputs,
};
use crate::api::QueryEnd;
use crate::cli::{try_parse_from, Cli, Commands};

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
        let of = |nucleotide: bool, seed: u64| match nucleotide {
            true => codons(&drawn_protein(seed, 120)),
            false => drawn_protein(seed, 120),
        };
        let (query_nucleotide, subject_nucleotide) = self.nucleotide;
        let records: Vec<(&str, Vec<u8>)> = queries
            .iter()
            .zip(41..)
            .map(|(&(id, hits, ends_batch), other)| {
                let mut sequence = of(query_nucleotide, if hits { 11 } else { other });
                let (letter, pad) = self.pad;
                sequence.extend(std::iter::repeat_n(
                    letter,
                    if ends_batch { pad } else { 0 },
                ));
                (id, sequence)
            })
            .collect();
        let records: Vec<(&str, &[u8])> = records
            .iter()
            .map(|(id, sequence)| (*id, &sequence[..]))
            .collect();
        let queries = TempFasta::new("display_id_queries.fa", &records);
        let subject = TempFasta::new(
            "display_id_subject.fa",
            &[(
                &format!("{subject_id} database sequence"),
                &of(subject_nucleotide, 11),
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
// - of an earlier batch's query, and of several queries, whose batches the run's scope does not
//   tell: outfmt 0 refuses it (kept case 2 of that item) with words that say so, not those of a
//   query of the batch that reports it.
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
                assert_refused_beside_outfmt_5(
                    argv,
                    &["0", "5"],
                    "has the display id lcl|qz (the id of its description line), the id of an \
                     earlier query batch's query read with -parse_deflines: NCBI BLAST+ keeps the \
                     run's scope, which holds that query, only for outfmt 5, and shows the \
                     sequence itself in the formats whose scope holds one batch",
                );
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
                assert_refused_beside_outfmt_5(
                    argv,
                    &["0", "5"],
                    "has the display id gb|AAQ00001| (the id of its description line), which NCBI \
                     BLAST+'s scope can match weakly to the ids of several queries of the run read \
                     with -parse_deflines: NCBI BLAST+ keeps the run's scope, which holds them, \
                     only for outfmt 5, and in the description lines (outfmt 0 to 4), whose scope \
                     holds one batch, can show the title of one of them where the query batch that \
                     reports it holds one, else shows the sequence's own title",
                );
            },
        );
    }
}

// The test above where queries of several batches match the display id, one by the id itself
// (`pir|KCPIR7|`, which finds `pir||KCPIR7` weakly) or all weakly (the versions of
// `gb|AAQ00001|`), in BLASTP and BLASTN, whose description lines write the title of the query that
// the scope finds (`FoundShown::note_described`). Outfmt 0 alone asks the scope of the reporting
// batch; beside outfmt 5 it writes the same line, never the title of another batch's query. Where
// the run's scope does not tell the batches of several weak queries and the reporting batch holds
// none, outfmt 0 refuses the sequence (line RG item X7-2h, review RV2H-1 B2-1).
#[test]
fn a_display_id_of_queries_of_several_batches_beside_outfmt_5() {
    const ARGS: &[&str] = &["-parse_deflines"];
    const PIR: &str = "pir|KCPIR7|";
    const GB: &str = "gb|AAQ00001|";
    // The display id, the queries, the title in outfmt 0's description line alone, and whether
    // outfmt 0 refuses the sequence beside outfmt 5.
    let cases = [
        // The id itself in an earlier batch, a weak query in the reporting one.
        (
            PIR,
            vec![
                ("pir|KCPIR7| earlier", false, true),
                ("pir||KCPIR7 reporting", true, false),
            ],
            "reporting",
            false,
        ),
        // The id itself in a later batch, a weak query in the reporting one.
        (
            PIR,
            vec![
                ("pir||KCPIR7 reporting", true, true),
                ("pir|KCPIR7| later", false, false),
            ],
            "reporting",
            false,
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
            false,
        ),
        // Weak queries in an earlier batch and in the reporting one.
        (
            GB,
            vec![
                ("gb|AAQ00001.1| earlier", false, true),
                ("gb|AAQ00001.2| reporting", true, false),
            ],
            "reporting",
            false,
        ),
        // Weak queries in the reporting batch and in a later one.
        (
            GB,
            vec![
                ("gb|AAQ00001.1| reporting", true, true),
                ("gb|AAQ00001.2| later", false, false),
            ],
            "reporting",
            false,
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
            true,
        ),
    ];
    for search in DISPLAY_ID_SEARCHES
        .iter()
        .filter(|search| ["blastp", "blastn"].contains(&search.program))
    {
        for (display_id, queries, title, refused) in &cases {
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
                    if *refused {
                        assert_refused_beside_outfmt_5(
                            argv,
                            &formats,
                            "has the display id gb|AAQ00001| (the id of its description line), \
                             which NCBI BLAST+'s scope can match weakly to the ids of several \
                             queries of the run read with -parse_deflines",
                        );
                    } else {
                        assert_formats_as_alone(argv, &formats.map(|outfmt| (outfmt, false)));
                    }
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

// A database sequence whose Seq-align id, its one id, is the id of a query of a later query batch
// than the one that reports it, read with `-parse_deflines` (by the id itself, `lcl|qz`, or by an id
// that NCBI BLAST+'s scope takes first, `pir|KCPIR7|`, where the reporting batch's query
// `pir||KCPIR7` matches it weakly). Outfmt 5 alone keeps the run's scope, which then takes the
// sequence for that later query, and LOSAT refuses it (decision XT-X7-2c-6); the other formats
// alone keep one batch's scope, which does not hold that query, and write or refuse as that batch
// alone finds the sequence. A call of outfmt 5 and another format, in either order, judges each
// format as its run alone (line RG item X7-2h, review RV2H-1 B2-1, F3i). Psiblast reads one query
// a batch, and searches outfmt 0 and 6 apart from outfmt 5 (`api::run::search_groups`): its other
// formats here are 15 and 16, whose reports keep one batch's scope; where its reporting query is
// found weakly (`pir||KCPIR7`) the formats write or refuse as alone as well.
#[test]
fn a_seq_align_id_of_a_later_batchs_query_beside_outfmt_5() {
    const PSIBLAST: DisplayIdSearch = DisplayIdSearch {
        program: "psiblast",
        nucleotide: (false, false),
        pad: (b'X', 0),
    };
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
// (`blast_engine::each_holders_span`; from #2022 until #2258 dev wrote that query's Bioseq there,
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
// until #2258 wrote the second query's Bioseq in the first query's report there. Without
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

// A database sequence whose Seq-align id, `gb|AAQ00001|`, NCBI BLAST+'s scope matches weakly to the
// ids of several queries read with `-parse_deflines` (two versions of it), in every program. Outfmt
// 5 alone keeps the run's scope, which holds them all: where the reporting batch is the run's first
// (case 0), BLASTP, BLASTN and TBLASTX write the query that NCBI's scope takes by the queries' ids
// there, the later version (line RG-XT item X7-2g-R3); in a later batch an earlier batch's lookup of
// the id can decide what that scope finds, which LOSAT does not follow (`QueryScopes::several_told`,
// also where the scope of BLASTN's and TBLASTX's outfmt 5 holds every query's ids from the start,
// `QueryScopes::with_whole_run_of`: NCBI BLAST+ 2.17.0 shows the first batch's version in both
// batches of `BATCH_SIZE=1`, row `db.x72g.tx.wver_12.b1.f5.reject`, line RG-XT item
// x72h-earlier-batch-own-record), and they refuse the sequence, as BLASTX and TBLASTN, which refuse
// a database sequence found as a query by its Seq-align id in any batch, do in every case. The
// other formats alone keep one batch's scope and write or refuse as that batch alone finds it (line
// RG item X7-2h, review RV2H-2 N2): both versions in the reporting batch (the later one), one in it
// and one in an earlier batch (its one query), none in it (nothing found). A call of outfmt 5 and
// outfmt 6, in either order, judges each format as its run alone.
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
            let xml = match search.program {
                "blastx" | "tblastn" => true,
                _ => case != 0,
            };
            search.judged_with("gb|AAQ00001|", queries, &["-parse_deflines"], |argv| {
                let refuses = |outfmt| search_refusing(argv, &[(outfmt, false)]).0.is_err();
                assert_eq!(refuses("5"), xml, "outfmt 5 alone");
                let table = ("6", refuses("6"));
                for formats in [[table, ("5", xml)], [("5", xml), table]] {
                    assert_formats_as_alone(argv, &formats);
                }
            });
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1768-1785
// Line RG-XT item x72h-earlier-batch-own-record (h/lead119/KBE1/DESIGN.md; NCBI BLAST+ 2.17.0,
// probes KBE1 to KBE3, 2026-12-24): the database sequence `gb|AAQ00009|` and, in two query batches,
// its own record (the same id, title and letters) and a query `gb|AAQ00009.1|` of its letters that
// the id matches weakly, in BLASTP and TBLASTX, whose reports write such finds, and BLASTN in the
// A3 order (BLASTN's reader refuses two queries of an accession with and without a version in the
// run's scope of outfmt 5 when it reads the later batch: the A1 order there; in the A3 order its
// outfmt 5 alone refuses at the earlier report, before that read, as below and in the rows
// `db.x72g.bn.own_later.b1.*`; BLASTX and TBLASTN refuse a find in any batch,
// `a_seq_align_id_of_several_queries_beside_outfmt_5`):
// - the own record in the earlier batch, the weak query in the reporting one (class A1): outfmt 5
//   alone shows the own record, the sequence's own bytes, and outfmt 6 alone the weak query, which
//   a call of both, one record a pair, refuses beside outfmt 5 (interim: each format alone writes);
// - the weak query in the earlier batch, which reports the sequence, the own record in the later
//   one (class A3): outfmt 5's scope at the report holds the weak query alone, shows it for the
//   sequence, keeps that lookup and searches the own record as that query, so outfmt 5 alone
//   refuses it, where it wrote the sequence itself before (in BLASTN too); outfmt 6 alone writes
//   the weak query, and a call of both judges each format as its run alone (BLASTP, TBLASTX).
#[test]
fn an_own_record_query_of_another_batch_beside_a_weak_query_of_the_reporting_batch() {
    const PARSE: &[&str] = &["-parse_deflines"];
    for search in DISPLAY_ID_SEARCHES
        .iter()
        .filter(|search| ["blastp", "blastn", "tblastx"].contains(&search.program))
    {
        eprintln!("{}", search.program);
        // BLASTN: outfmt 5 alone of the A3 order (its reader refuses the A1 order, above).
        let calls = search.program != "blastn";
        if calls {
            search.judged_with(
                "gb|AAQ00009|",
                &[
                    ("gb|AAQ00009| database sequence", true, false),
                    ("lcl|kfill", false, true),
                    ("gb|AAQ00009.1| weak", true, false),
                ],
                PARSE,
                |argv| {
                    for formats in [["5", "6"], ["6", "5"]] {
                        assert_refused_beside_outfmt_5(
                            argv,
                            &formats,
                            "has the Seq-align id gb|AAQ00009|, the id of several queries of the run \
                             read with -parse_deflines: NCBI BLAST+ keeps the run's scope, which holds \
                             them, only for outfmt 5, and in the formats whose scope holds one batch \
                             can take one of them for it where the query batch that reports it holds \
                             one, else shows the sequence itself",
                        );
                    }
                },
            );
        }
        search.judged_with(
            "gb|AAQ00009|",
            &[
                ("gb|AAQ00009.1| weak", true, true),
                ("gb|AAQ00009| database sequence", true, false),
            ],
            PARSE,
            |argv| {
                let refusal = search_refusing(argv, &[("5", false)])
                    .0
                    .expect_err("outfmt 5 alone");
                assert!(
                    refusal.contains(
                        "has the Seq-align id gb|AAQ00009|, which NCBI BLAST+'s scope can match \
                         weakly to the id of a query read with -parse_deflines"
                    ) && refusal.contains(crate::report::query_bioseq::KEPT_LOOKUP_EFFECT),
                    "{refusal}"
                );
                if !calls {
                    return;
                }
                for formats in [[("5", true), ("6", false)], [("6", false), ("5", true)]] {
                    assert_formats_as_alone(argv, &formats);
                }
            },
        );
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
// as its command line alone, in BLASTP, BLASTN and TBLASTX (rows `db.x72h.*` hold NCBI's outfmt 5;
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
    let web = |xml: bool, pairwise: bool| {
        [
            ("5", xml),
            ("6", false),
            ("7", false),
            ("11", false),
            ("0", pairwise),
        ]
    };
    // TBLASTX's pairwise report alone refuses the self-hit of each query in its own batch, which
    // NCBI writes (Owner decision 19, a known difference that this item leaves).
    for (program, query, database, pairwise) in [
        ("blastp", "self_p.faa", "self_p", false),
        ("blastn", "self_n.fna", "self_n", false),
        ("tblastx", "self_n.fna", "self_n", true),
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
        assert_formats_as_alone_with(&argv, &web(false, pairwise), true);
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
    assert_formats_as_alone_with(&argv, &web(true, false), true);
}
