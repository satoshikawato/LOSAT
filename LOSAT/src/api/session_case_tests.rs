//! More of a session's calls against the one-shot entries (`super`, whose tables and comparisons
//! these tests use): options that only some calls refuse, which the opening leaves to them
//! (`search::leave_to_the_calls`); lists, masks and the repeats' database; calls that end before
//! or in the search; and sessions on other threads.

use std::sync::Barrier;

use super::*;
use crate::api::local_blast::local_blast_tests::stop_support::{step, watched};
use crate::api::{run_batches, run_makeblastdb};

/// The records of the file `name` under `tests`, as queries of `program`.
fn records(program: Program, name: &str) -> Vec<FastaRecord> {
    let bytes = std::fs::read(tests_path(name)).unwrap();
    read_fasta(program, Role::Query, &bytes).unwrap()
}

/// The error of a call that was refused.
fn refusal(gave: &Gave) -> Option<&Error> {
    match gave {
        Gave::Collected(Err(failed)) | Gave::Batches(Err(failed)) => Some(&failed.error),
        Gave::Written {
            end: Err(error), ..
        } => Some(error),
        Gave::Batches(Ok(batches)) => batches.iter().find_map(|batch| batch.as_ref().err()),
        Gave::Collected(Ok(_)) | Gave::Written { end: Ok(()), .. } => None,
    }
}

/// Every call of the query `n` in `steps` was refused with an error that has `text`.
fn assert_refused(steps: &[Step], n: usize, text: &str) {
    let query = format!("query {n},");
    let calls: Vec<_> = steps.iter().filter(|s| s.what.contains(&query)).collect();
    assert!(!calls.is_empty());
    for step in calls {
        let error = refusal(&step.gave).map(ToString::to_string);
        assert!(
            error.as_ref().is_some_and(|error| error.contains(text)),
            "{}: {error:?}, not {text:?}",
            step.what
        );
    }
}

/// One `run_collect` of `session` is that of `search` alone, made at the same moment; what it
/// gave, and the databases that the session's call and the call alone opened.
fn call_as_alone(
    session: &mut Session,
    search: &Search,
    database: &str,
    ask: Ask<'_>,
    formats: &[&str],
) -> (Result<Outcome, Failed>, [usize; 2]) {
    let [before, _] = counts();
    let call = session.run_collect_written(ask.queries(), formats);
    let [between, _] = counts();
    let alone = run_collect_written(search, ask.inputs(database), formats);
    let [after, _] = counts();
    assert_eq!(call, alone, "{search:?} {database} {formats:?}");
    (alone, [between - before, after - between])
}

// PHI-BLAST checks neither the word size, the threshold nor the ungapped X-drop of psiblast: a
// session with a value that other queries refuse searches with a pattern, and refuses records as
// `run` does.
#[test]
fn options_that_phi_blast_does_not_check_are_left_to_the_calls() {
    let test = "options_that_phi_blast_does_not_check_are_left_to_the_calls";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let _dir = scratch("api-session-phi");
    let database = tests_path("db_search/paja");
    let query = records(Program::Psiblast, "fasta/psiblast/tk.faa");
    let pattern = std::fs::read(tests_path("fixtures/phi/ploop.pat")).unwrap();
    for (option, value, message) in [
        ("-word_size", "5", "Word-size must be less than 5"),
        ("-threshold", "0", "Non-zero threshold required"),
        ("-xdrop_ungap", "0", "x_dropoff must be greater than zero"),
    ] {
        let search = validate(Program::Psiblast, &[option, value]).unwrap();
        let with_pattern = Ask::Pattern(&query, &pattern);
        let asks = [with_pattern, Ask::Records(&query), with_pattern];
        let steps = assert_calls_as_alone(&search, text(&database), &asks, &FORMATS);
        assert!(!outcome(&steps, 0).hsps.is_empty(), "{option}: hits");
        assert_eq!(outcome(&steps, 0), outcome(&steps, 2), "{option}");
        assert_refused(&steps, 1, message);
    }
}

// With `-html`, the formats up to 4 read the formatter's registry file (`FMTCFG`), here one that
// LOSAT refuses: the session of each program opens, a call of another format searches, and one of
// `-outfmt 0` is refused as `run` is.
#[test]
fn the_registry_file_of_html_is_left_to_the_calls_that_read_it() {
    let test = "the_registry_file_of_html_is_left_to_the_calls_that_read_it";
    if !in_child(module_path!(), test, &[("FMTCFG", "fmt.cfg")]) {
        return;
    }
    let _dir = scratch("api-session-html");
    std::fs::write("fmt.cfg", "[NCBI]\n.Inherits=other\n").unwrap();
    for program in PROGRAMS {
        let search = validate(program, &["-html"]).unwrap();
        let database = header_database(program);
        let database = text(&database);
        let queries = header_queries(program);
        let one = Ask::Records(&queries[..1]);
        let steps = assert_calls_as_alone(&search, database, &[one, one], &["6", "5"]);
        assert!(!outcome(&steps, 0).hsps.is_empty(), "{program:?}: hits");
        let mut session = open_session(&search, database, &mut Vec::<u8>::new()).unwrap();
        for format in ["0", "6"] {
            let (alone, _) = call_as_alone(&mut session, &search, database, one, &[format]);
            assert_eq!(alone.is_err(), format == "0", "{program:?} {format}");
        }
    }
}

// Options that every kind of query refuses fail in the opening: tblastn's `-ungapped` with
// composition-based statistics, its default (a PSSM's ungapped search LOSAT refuses too), and
// psiblast's `-word_size`, `-threshold` and `-xdrop_ungap` with an option that only an alignment
// query takes, with which PHI-BLAST's pattern does not go.
#[test]
fn options_that_every_query_refuses_fail_in_the_opening() {
    let test = "options_that_every_query_refuses_fail_in_the_opening";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let _dir = scratch("api-session-refused-options");
    let database = tests_path("db_search/tslice");
    let queries = records(Program::Tblastn, "db_search/tslice_q.faa");
    let queries = Ask::Records(&queries[..2]);
    let search = validate(Program::Tblastn, &["-ungapped"]).unwrap();
    assert_opening_fails_as_alone(&search, text(&database), queries);
    let pssm = pssm_file("ps4_tk_paja");
    let of_pssm = Inputs::pssm_database(&pssm, text(&database));
    assert!(run_collect_written(&search, of_pssm, &["6"]).is_err());

    let search = validate(Program::Tblastn, &["-ungapped", "-comp_based_stats", "0"]).unwrap();
    let asks = [queries, Ask::Pssm(&pssm), queries];
    // LOSAT refuses the archive of a PSSM query of tblastn.
    let steps = assert_calls_as_alone(&search, text(&database), &asks, &FORMATS[..3]);
    assert!(!outcome(&steps, 0).hsps.is_empty(), "hits");
    assert_refused(&steps, 1, "");

    let database = tests_path("db_search/paja");
    let alignment = tests_path("fixtures/msa/ps6_b_db_0.aln");
    for of_alignment in [&["-msa_master_idx", "2"][..], &["-ignore_msa_master"]] {
        for option in [
            ["-word_size", "5"],
            ["-threshold", "0"],
            ["-xdrop_ungap", "0"],
        ] {
            let argv = [of_alignment, &option].concat();
            let search = validate(Program::Psiblast, &argv).unwrap();
            assert_opening_fails_as_alone(&search, text(&database), Ask::Msa(&alignment));
        }
    }
}

// The calls search the database with the mask (`-db_soft_mask`, `-db_hard_mask`) or the GI list
// that the session opened it with.
#[test]
fn calls_with_a_database_mask_or_a_gi_list_are_as_alone() {
    let test = "calls_with_a_database_mask_or_a_gi_list_are_as_alone";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let _dir = scratch("api-session-masks");
    let [of_proteins, of_nucleotides] = ["a", "n"]
        .map(|name| tests_path(&format!("db_search/idlist/gi_{name}.txt")))
        .map(|list| text(&list).to_string());
    let [proteins, nucleotides] =
        [&of_proteins, &of_nucleotides].map(|list| ["-gilist", list.as_str()]);
    let evalue = &["-evalue", "1e-10"][..];
    for (program, database, queries, options, restricts) in [
        (
            Program::Blastp,
            "dbmaskp/ps5",
            "dbmaskp/qp.faa",
            &[][..],
            &[["-db_soft_mask", "21"], ["-db_hard_mask", "21"]][..],
        ),
        (
            Program::Psiblast,
            "idlist/g",
            "idlist/q.faa",
            evalue,
            &[proteins],
        ),
        (
            Program::Blastn,
            "dbmask/edge1",
            "dbmask/q5.fna",
            &["-dust", "no"],
            &[["-db_soft_mask", "13"], ["-db_hard_mask", "13"]],
        ),
        (
            Program::Tblastn,
            "dbmaskt/tm5",
            "dbmaskt/qn.faa",
            &["-use_sw_tback"],
            &[["-db_soft_mask", "11"], ["-db_hard_mask", "11"]],
        ),
        (
            Program::Blastp,
            "idlist/g",
            "idlist/q.faa",
            evalue,
            &[proteins],
        ),
        (
            Program::Blastn,
            "idlist/n",
            "idlist/nq.fna",
            &[],
            &[nucleotides],
        ),
        (
            Program::Tblastn,
            "idlist/n",
            "idlist/q.faa",
            &[],
            &[nucleotides],
        ),
        (
            Program::Tblastx,
            "idlist/n",
            "idlist/nq.fna",
            evalue,
            &[nucleotides],
        ),
    ] {
        let database = tests_path(&format!("db_search/{database}"));
        let database = text(&database);
        let queries = records(program, &format!("db_search/{queries}"));
        let all = Ask::Records(&queries);
        let formats = ["0", "6"];
        let search = validate(program, options).unwrap();
        let whole = run_collect(&search, all.inputs(database), &formats).unwrap();
        for restrict in restricts {
            let argv = [options, &restrict[..]].concat();
            let search = validate(program, &argv).unwrap();
            let steps = assert_calls_as_alone(&search, database, &[all, all], &formats);
            let restricted = outcome(&steps, 0);
            assert!(!restricted.hsps.is_empty(), "{search:?}: hits");
            assert_ne!(restricted.reports, whole.reports, "{search:?}");
        }
    }
}

// A call whose formats need searches of their own (`-num_alignments` limits outfmt 0 alone) reads
// its list once, as it opens its database once.
#[test]
fn a_call_of_several_searches_reads_its_list_once() {
    use crate::blastinput::db_filter::LIST_READS;
    let test = "a_call_of_several_searches_reads_its_list_once";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let list = tests_path("db_search/seqidlist/sl_tfp.txt");
    let database = tests_path("db_search/taxfilter/tfp");
    let queries = records(Program::Blastp, "db_search/seqidlist/q_multi.faa");
    let argv = ["-num_alignments", "1", "-seqidlist", text(&list)];
    let search = validate(Program::Blastp, &argv).unwrap();
    let counts = || [&SEARCH_OPENINGS, &HELD_SEARCHES, &LIST_READS].map(|n| n.load(Relaxed));
    let inputs = Inputs::database(&queries, text(&database));
    let call = run_collect(&search, inputs, &["0", "6"]).unwrap();
    assert!(!call.hsps.is_empty(), "hits");
    let [openings, held, lists] = counts();
    assert!(held > 0, "several searches");
    assert_eq!([openings, lists], [1, 1]);
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:223
// psiblast with a pattern and rounds runs its option handlers a second time, the list's too, whose
// messages come again: also in the calls that find the list in the open database.
#[test]
fn the_second_options_of_a_phi_search_write_the_lists_messages_again() {
    let test = "the_second_options_of_a_phi_search_write_the_lists_messages_again";
    if !in_child(module_path!(), test, &[("BLASTDB", "")]) {
        return;
    }
    let _dir = scratch("api-session-phi-list");
    let database = tests_path("db_search/taxfilter/tfp");
    let query = records(Program::Psiblast, "db_search/aliaskeys/q_hba_long.faa");
    let pattern = std::fs::read(tests_path("fixtures/phi/gkvg.pat")).unwrap();
    // No taxonomy file is on the search path: the read of the list warns.
    let argv = ["-num_iterations", "2", "-taxids", "9443"];
    let search = validate(Program::Psiblast, &argv).unwrap();
    // One query: LOSAT refuses rounds with a pattern for several.
    let ask = Ask::Pattern(&query[..1], &pattern);
    let steps = assert_calls_as_alone(&search, text(&database), &[ask, ask], &FORMATS);
    for step in [0, 1] {
        let diagnostics = String::from_utf8_lossy(&outcome(&steps, step).diagnostics);
        let warnings = diagnostics.matches("requires additional data files");
        assert!(warnings.count() > 1, "{diagnostics}");
    }
}

// blastn's `-filtering_db`: each call searches the repeats' database, which it opens itself, as
// alone; the searched database is opened by the session alone.
#[test]
fn calls_with_a_database_of_repeats_are_as_alone() {
    let test = "calls_with_a_database_of_repeats_are_as_alone";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let _dir = scratch("api-session-repeats");
    let database = tests_path("db_search/wm_s60k");
    let database = text(&database);
    let repeats = tests_path("db_search/rpt_d4");
    let query = records(
        Program::Blastn,
        "fixtures/blastn_regression/inputs/wm_query.fa",
    );
    let query = Ask::Records(&query);
    let search = validate(Program::Blastn, &["-soft_masking", "false"]).unwrap();
    let unmasked = run_collect(&search, query.inputs(database), &["6"]).unwrap();
    let argv = ["-soft_masking", "false", "-filtering_db", text(&repeats)];
    let search = validate(Program::Blastn, &argv).unwrap();
    let mut session = open_session(&search, database, &mut Vec::<u8>::new()).unwrap();
    for _ in 0..2 {
        let (alone, opened) = call_as_alone(&mut session, &search, database, query, &["6"]);
        assert_ne!(alone.unwrap().hsps, unmasked.hsps, "the repeats are masked");
        let [in_session, by_alone] = opened;
        assert!(in_session > 0, "the repeats' database");
        assert_eq!(in_session + 1, by_alone, "the searched database");
    }
    let over_session = steps(&mut Entries::Session(&mut session), &[query; 2], &FORMATS);
    let alone = steps(
        &mut Entries::Alone(&search, database),
        &[query; 2],
        &FORMATS,
    );
    for (step, alone) in over_session.iter().zip(&alone) {
        step.assert_as(alone, "-filtering_db");
    }
}

// `-outfmt 8` of a database named `SRA` is refused between the opening and the search: with the
// error of `run`, and the next call opens the database again.
#[test]
fn a_call_refused_between_the_opening_and_the_search_costs_an_opening() {
    let test = "a_call_refused_between_the_opening_and_the_search_costs_an_opening";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let _dir = scratch("api-session-sra");
    let bytes = std::fs::read(tests_path("seqdb/nucl.fna")).unwrap();
    let argv = ["-dbtype", "nucl", "-out", "SRA", "-title", "t"];
    let mut messages = Vec::<u8>::new();
    run_makeblastdb(&argv, &mut &bytes[..], &mut std::io::sink(), &mut messages).unwrap();
    let query = read_fasta(Program::Blastn, Role::Query, &bytes).unwrap();
    let query = Ask::Records(&query);
    let search = validate(Program::Blastn, &[]).unwrap();
    let mut session = open_session(&search, "SRA", &mut Vec::<u8>::new()).unwrap();
    for (format, openings) in [("6", 0), ("8", 0), ("6", 1), ("6", 0)] {
        let (alone, opened) = call_as_alone(&mut session, &search, "SRA", query, &[format]);
        match alone {
            Ok(alone) => assert!(format == "6" && !alone.hsps.is_empty()),
            Err(failed) => assert!(format == "8", "{failed:?}"),
        }
        assert_eq!(opened, [openings, 1], "-outfmt {format}");
    }
}

// A call whose search ends without a message (NCBI's `CEofException` of a header record cut after
// its first byte) succeeds with what it wrote, as alone, and the next call reads the open
// database. (An opening cannot end so: it reads no header record, `open_restricted`.)
#[test]
fn a_call_that_ends_silently_leaves_the_database_open() {
    let test = "a_call_that_ends_silently_leaves_the_database_open";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let _dir = scratch("api-session-silent");
    for (program, database) in [
        (Program::Blastp, "phd_eof"),
        (Program::Blastn, "nhd_eof"),
        (Program::Blastx, "phd_eof"),
        (Program::Tblastn, "nhd_eof"),
        (Program::Tblastx, "nhd_eof"),
    ] {
        let database = tests_path(&format!("db_search/t5/{database}"));
        let queries = header_queries(program);
        // The n-th query hits the n-th sequence; the record of the second is cut.
        let [good, cut] = [0, 1].map(|n| Ask::Records(&queries[n..=n]));
        let asks = [good, cut, good, Ask::Records(&queries), good];
        let search = validate(program, &["-evalue", "1e-5"]).unwrap();
        let steps = assert_calls_as_alone(&search, text(&database), &asks, &["6"]);
        assert!(!outcome(&steps, 0).hsps.is_empty(), "{program:?}: hits");
        assert_eq!(outcome(&steps, 0), outcome(&steps, 4), "{program:?}");
        let silent = outcome(&steps, 1);
        assert_eq!(silent.reports[0].bytes, b"", "{program:?}");
        assert_eq!(silent.diagnostics, b"", "{program:?}");
    }
}

/// A session of `program` with its database, its queries and what the search alone gives for them.
struct Expected {
    program: Program,
    search: Search,
    database: String,
    queries: Vec<FastaRecord>,
    alone: Outcome,
}

impl Expected {
    fn new(program: Program) -> Self {
        let search = validate(program, &["-evalue", "1e-5", "-num_threads", "2"]).unwrap();
        let database = text(&globins(program)).to_string();
        let queries = globin_queries(program);
        let inputs = Inputs::database(&queries, &database);
        let alone = run_collect(&search, inputs, &FORMATS).unwrap();
        assert!(!alone.hsps.is_empty(), "{program:?}: hits");
        Self {
            program,
            search,
            database,
            queries,
            alone,
        }
    }

    fn open(&self) -> Session {
        open_session(&self.search, &self.database, &mut Vec::<u8>::new()).unwrap()
    }

    fn call(&self, session: &mut Session) -> Result<Outcome, Error> {
        session.run_collect(Queries::new(&self.queries), &FORMATS)
    }

    fn assert_call(&self, call: Result<Outcome, Error>) {
        assert_eq!(call.as_ref(), Ok(&self.alone), "{:?}", self.program);
    }
}

// A session that moves to another thread and back reads its one opening on each.
#[test]
fn a_session_searches_on_the_thread_it_was_moved_to() {
    let test = "a_session_searches_on_the_thread_it_was_moved_to";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    for program in PROGRAMS {
        let expected = Expected::new(program);
        let [before, _] = counts();
        let mut session = expected.open();
        session = std::thread::scope(|scope| {
            let calls = scope.spawn(|| {
                expected.assert_call(expected.call(&mut session));
                expected.assert_call(expected.call(&mut session));
                session
            });
            calls.join().unwrap()
        });
        expected.assert_call(expected.call(&mut session));
        assert_eq!(counts()[0] - before, 1, "{program:?}: one opening");
    }
}

// Two sessions search at the same time, of one database or of two programs, each as alone and
// over its one opening.
#[test]
fn two_sessions_search_at_the_same_time() {
    let test = "two_sessions_search_at_the_same_time";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let [blastp, psiblast, tblastn] =
        [Program::Blastp, Program::Psiblast, Program::Tblastn].map(Expected::new);
    for pair in [
        [&blastp, &blastp],
        [&blastp, &psiblast],
        [&psiblast, &tblastn],
    ] {
        let [before, _] = counts();
        let start = Barrier::new(2);
        std::thread::scope(|scope| {
            let threads = pair.map(|expected| {
                let start = &start;
                scope.spawn(move || {
                    let mut session = expected.open();
                    // Compared after the last: a thread that ends early leaves the other waiting.
                    let calls = (0..5).map(|_| {
                        start.wait();
                        expected.call(&mut session)
                    });
                    let calls: Vec<_> = calls.collect();
                    calls
                        .into_iter()
                        .for_each(|call| expected.assert_call(call));
                })
            });
            for thread in threads {
                thread.join().unwrap();
            }
        });
        assert_eq!(counts()[0] - before, 2, "an opening for each session");
    }
}

// A stop drops its call's result and nothing else: what the open database keeps from call to call
// (the reads at the formatter, the taxonomy names) never holds a part that a stopped call made.
/// The first call of a session of each program, stopped at looks spread over the whole call, ends
/// with `Stopped`, and the call after it is that of the search alone, over the database that the
/// opening opened. So is the call after batches that were stopped inside the second one.
#[test]
fn a_call_after_a_stopped_one_is_as_alone() {
    let test = "a_call_after_a_stopped_one_is_as_alone";
    // A run writes this taxonomy database's text once: a stopped call that took it gives it back.
    let taxdb = tests_path("seqdb/taxdb/bad_magic");
    if !in_child(module_path!(), test, &[("BLASTDB", text(&taxdb))]) {
        return;
    }
    watched(test, || {
        for program in PROGRAMS {
            for threads in ["1", "3"] {
                let search = validate(program, &["-num_threads", threads]).unwrap();
                let query = globin_queries(program);
                stop_first_calls(program, &search, text(&globins(program)), &query);
            }
        }
    });
}

// The profiles' parts that a stopped call has checked stay checked, and it marks no other one
// (`rps_search::volumes`).
/// `a_call_after_a_stopped_one_is_as_alone` of `program`, which searches profiles, with the queries
/// `query` over the three volumes of a database.
fn a_call_over_profiles_after_a_stopped_one(program: Program, query: &str, test: &'static str) {
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let volumes = profile_files_tests::profile_database("rps_mini3v");
    let database = volumes.join("rps_mini3v");
    let query = records(program, query);
    watched(test, || {
        for threads in ["1", "3"] {
            let argv = ["-num_threads", threads, "-evalue", "1000"];
            let search = validate(program, &argv).unwrap();
            stop_first_calls(program, &search, text(&database), &query);
        }
    });
}

#[test]
fn a_call_of_rpsblast_after_a_stopped_one_is_as_alone() {
    let test = "a_call_of_rpsblast_after_a_stopped_one_is_as_alone";
    a_call_over_profiles_after_a_stopped_one(Program::Rpsblast, "fasta/rps/mask.faa", test);
}

#[test]
fn a_call_of_rpstblastn_after_a_stopped_one_is_as_alone() {
    let test = "a_call_of_rpstblastn_after_a_stopped_one_is_as_alone";
    a_call_over_profiles_after_a_stopped_one(Program::Rpstblastn, "fasta/rps/ps15n.fna", test);
}

/// `a_call_after_a_stopped_one_is_as_alone` of deltablast, whose session also keeps the domain
/// database that a call opened (`DeltaRun`'s `drop`), whether the call was stopped or not.
#[test]
fn a_call_of_deltablast_after_a_stopped_one_is_as_alone() {
    let test = "a_call_of_deltablast_after_a_stopped_one_is_as_alone";
    if !in_child(module_path!(), test, &[]) {
        return;
    }
    let database = tests_path("db_search/delta/dbs");
    let domains = tests_path("db_search/delta/deltatest");
    let query = records(Program::Deltablast, "db_search/delta/q_two.faa");
    watched(test, || {
        for (rounds, threads) in [("1", "1"), ("2", "3")] {
            let argv = ["-rpsdb", text(&domains), "-num_iterations", rounds];
            let argv = [&argv[..], &["-show_domain_hits", "-num_threads", threads]].concat();
            let search = validate(Program::Deltablast, &argv).unwrap();
            stop_first_calls(Program::Deltablast, &search, text(&database), &query);
        }
    });
}

/// The stops of `a_call_after_a_stopped_one_is_as_alone` for `search` of `program`: `query`
/// against `database`.
fn stop_first_calls(program: Program, search: &Search, database: &str, query: &[FastaRecord]) {
    let case = format!("{search:?}");
    let inputs = Inputs::database(query, database);
    let open = || open_session(search, database, &mut Vec::<u8>::new()).unwrap();
    let whole = run_collect(search, inputs, &FORMATS).unwrap();
    step();
    assert!(!whole.hsps.is_empty(), "{case}: hits");
    if program == Program::Blastp {
        let written = String::from_utf8_lossy(&whole.diagnostics);
        assert!(written.contains("wrong magic number"), "{case}: {written}");
    }
    // The looks are counted without a session, so that a stopped call is the first of its session
    // and finds nothing that a whole call left there.
    let counting = StopSignal::at_look(0);
    let counted = run_collect(search, inputs.stop(&counting), &FORMATS);
    step();
    assert_eq!(counted.as_ref(), Ok(&whole), "{case}: nobody asks");
    let looks = counting.looks();
    // What two whole calls open: deltablast's first its domain database, which the session keeps,
    // and each the report of `-show_domain_hits`.
    let mut session = open();
    let [before, _] = counts();
    for _ in 0..2 {
        let call = session.run_collect(Queries::new(query), &FORMATS);
        step();
        assert_eq!(call.as_ref(), Ok(&whole), "{case}: a whole call");
    }
    let openings = counts()[0] - before;
    drop(session);
    assert!(
        openings == 0 || program == Program::Deltablast,
        "{case}: {openings} openings"
    );
    // Every look of a small call, else at most 60 of them, and the first two of each path.
    let mut at: Vec<_> = (1..=looks).step_by(looks.div_ceil(60)).collect();
    let took = counting.took();
    at.extend(took.values().flat_map(|before| [before + 1, before + 2]));
    at.sort_unstable();
    at.dedup();
    let mut stopped = 0;
    for at in at {
        let mut session = open();
        let [opened, _] = counts();
        let signal = StopSignal::at_look(at);
        let call = session.run_collect(Queries::new(query).stop(&signal), &FORMATS);
        step();
        // The number of looks may differ between two runs of several threads.
        if signal.is_stopped() {
            assert_eq!(call, Err(Error::Stopped), "{case}: look {at}");
            stopped += 1;
        } else {
            assert_eq!(call.as_ref(), Ok(&whole), "{case}: no look {at}");
        }
        let next = session.run_collect(Queries::new(query), &FORMATS);
        step();
        assert_eq!(next.as_ref(), Ok(&whole), "{case}: after look {at}");
        let opened = counts()[0] - opened;
        assert!(
            opened <= openings,
            "{case}: {opened} openings with a stop at look {at}, {openings} without"
        );
    }
    assert!(stopped > 2, "{case}: {stopped} stops of {looks} looks");

    // Batches of one query each, stopped inside the second.
    std::env::set_var("BATCH_SIZE", "1");
    let counting = StopSignal::at_look(0);
    let mut ends = Vec::new();
    for batch in run_batches(search, inputs.stop(&counting)).unwrap() {
        batch.unwrap();
        step();
        ends.push(counting.looks());
    }
    assert_eq!(ends.len(), query.len(), "{case}: batches");
    let mut inside = 0;
    for at in [ends[0] + 2, (ends[0] + ends[1]) / 2] {
        std::env::set_var("BATCH_SIZE", "1");
        let mut session = open();
        let signal = StopSignal::at_look(at);
        let mut batches = session.batches(Queries::new(query).stop(&signal)).unwrap();
        let mut whole_batches = 0;
        let end = loop {
            let batch = batches.next();
            step();
            match batch {
                Some(Ok(_)) => whole_batches += 1,
                end => break end,
            }
        };
        if signal.is_stopped() {
            assert_eq!(end, Some(Err(Error::Stopped)), "{case}: look {at}");
            assert_eq!(batches.next(), None, "{case}: look {at}");
            inside += usize::from(whole_batches == 1);
        }
        drop(batches);
        std::env::remove_var("BATCH_SIZE");
        let next = session.run_collect(Queries::new(query), &FORMATS);
        step();
        assert_eq!(
            next.as_ref(),
            Ok(&whole),
            "{case}: after batches, look {at}"
        );
    }
    std::env::remove_var("BATCH_SIZE");
    assert!(inside > 0, "{case}: a stop inside the second batch");
}
