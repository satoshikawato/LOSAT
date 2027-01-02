//! What the library's calls read of deltablast's arguments, the searches of its formats, and its
//! query batches against the one search of all of them, as the command line makes it. The records
//! of its rounds: `delta_records_tests`; against the `losat` binary: `tests/library_delta.rs`.

use super::tests::each_report_is_its_formats_alone;
use super::*;
use crate::algorithm::blastp::args::ListCut;
use crate::algorithm::psiblast::pssm::PssmCheckScope;
use crate::api::{read_fasta, read_input_records, run_batches, validate, Batch, SubjectHits};
use crate::lib_child_support::in_child;
use crate::utils::test_dir::TempDir;

/// The file `name` of `tests/db_search/delta`, where every file of these tests is.
fn file(name: &str) -> String {
    format!("tests/db_search/delta/{name}")
}

/// The text of the file `name`.
fn read(name: &str) -> String {
    std::fs::read_to_string(file(name)).expect(name)
}

/// The record of the file `name` with the title `title`.
fn named(title: &str, name: &str) -> String {
    let text = read(name);
    let (_, letters) = text.split_once('\n').expect("a title");
    format!(">{title}\n{letters}")
}

/// The records of the files `names`, in this order.
fn records(names: &[&str]) -> Vec<FastaRecord> {
    let read = |name: &&str| std::fs::read(file(name)).expect(name);
    let bytes = names.iter().flat_map(read).collect::<Vec<u8>>();
    read_fasta(Program::Deltablast, Role::Query, &bytes).expect("the records")
}

/// deltablast's search with `options` and the domain database `deltatest`.
fn search(options: &[&str]) -> Search {
    let domains = file("deltatest");
    let options = [&["-rpsdb", &domains], options].concat();
    validate(Program::Deltablast, &options).expect("the options")
}

/// The arguments of a call of deltablast with `options` against a database.
fn command(options: &[&str]) -> Commands {
    let inputs = Inputs::database(&[], "db");
    let command = search(options).command_alone(inputs);
    command.expect("the arguments")
}

/// The arguments of `command`, deltablast's.
fn arguments(command: &Commands) -> &crate::algorithm::deltablast::DeltablastArgs {
    match command {
        Commands::Deltablast(args) => args,
        other => panic!("not deltablast: {other:?}"),
    }
}

/// The options that the library's calls read, and the settings that they give.
#[test]
fn the_calls_read_and_set_the_arguments() {
    let given = command(&[
        "-query_loc",
        "5-90",
        "-num_threads",
        "2",
        "-num_descriptions",
        "7",
        "-num_alignments",
        "9",
        "-line_length",
        "70",
        "-parse_deflines",
    ]);
    let most = command(&["-max_target_seqs", "11"]);
    assert_eq!(query_loc(&given), Some("5-90".as_ref()));
    assert_eq!(num_threads(&given), 2);
    assert_eq!(count_options(&given), [None, Some(7), Some(9)]);
    assert_eq!(count_options(&most), [Some(11), None, None]);
    let formatting = formatting_of(&given).expect("the formatting options");
    assert!(std::ptr::eq(formatting, &arguments(&given).formatting));
    assert!(crate::api::input::parse_deflines_of(&given));
    assert!(!crate::api::input::parse_deflines_of(&most));

    let mut set = most.clone();
    assert!(arguments(&set).id_scope.is_none());
    let scope = Arc::new(crate::seqid::id_scope::IdScope::new());
    crate::api::input::set_id_scope(&mut set, Some(&scope));
    let kept = arguments(&set).id_scope.as_ref().expect("the scope");
    assert!(Arc::ptr_eq(kept, &scope));
    assert!(arguments(&set).taxdb_setting.is_none());
    crate::api::start::give_subject_taxdb(&mut set, &ApplicationSettings::default());
    assert!(arguments(&set).taxdb_setting.is_some());
    // Both reach the engine's arguments.
    let engine = arguments(&set).clone().into_blastp_args().unwrap();
    assert!(engine.id_scope.is_some() && engine.taxdb_setting.is_some());
}

/// `-html` is the calls' to refuse, not an opening's (`search::leave_to_the_calls`).
#[test]
fn an_opening_leaves_html_to_the_calls() {
    let html = search(&["-html"]);
    let of = |inputs| arguments(&html.command_alone(inputs).unwrap()).html;
    assert!(of(Inputs::database(&[], "db")));
    assert!(!of(html.opening("db")));
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:360-362,409-418
/// The formats that share a search: all but the XML ones, whose lists are cut apart, and the
/// archive, which has other domain sections than the organism report.
#[test]
fn the_searches_of_the_formats() {
    let groups = |options: &[&str], formats: &[&str]| {
        let numbers: Vec<i32> = formats
            .iter()
            .map(|format| format.parse().unwrap())
            .collect();
        call_groups(&command(options), formats, &numbers)
    };
    for options in [&[][..], &["-num_iterations", "3"]] {
        assert_eq!(groups(options, &["0", "6", "7"]), [vec![0, 1, 2]]);
        assert_eq!(groups(options, &["11", "18"]), [[0], [1]]);
        assert_eq!(groups(options, &["18", "11"]), [[0], [1]]);
        assert_eq!(groups(options, &["0", "5", "6"]), [vec![0, 2], vec![1]]);
        assert_eq!(groups(options, &["6", "11"]), [[0], [1]]);
    }
    let cuts = cuts_of(&command(&[]), &[0, 5, 11], true);
    assert!(cuts.iter().any(|cut| *cut != ListCut::Uncut), "{cuts:?}");
}

/// Formats of one search, and formats searched apart, with and without domain sections.
#[test]
fn each_report_of_a_call_is_its_formats_alone() {
    let query = records(&["q_serpin.faa"]);
    let database = file("dbs");
    let inputs = Inputs::database(&query, &database);
    for options in [
        &["-show_domain_hits"][..],
        &["-show_domain_hits", "-num_iterations", "2"],
        &[],
    ] {
        each_report_is_its_formats_alone(
            &search(options),
            inputs,
            &[&["0", "6", "7"], &["11", "18"], &["18", "11"], &["5", "0"]],
            &format!("{options:?}"),
        );
    }
    // The XML formats, which NCBI writes after it dropped the batch's queries from its scope.
    let query = records(&["q_two.faa"]);
    each_report_is_its_formats_alone(
        &search(&["-show_domain_hits"]),
        Inputs::database(&query, &database),
        &[&["5", "15", "16", "0"]],
        "two queries",
    );
}

/// The PSSM files are of one search, whose streams a call of its own ends.
#[test]
fn the_pssm_files_are_one_searchs() {
    for option in ["-out_pssm", "-out_ascii_pssm"] {
        let options = [option, "made/p", "-save_pssm_after_last_round"];
        let given = command(&options);
        assert_eq!(pssm_file_option(&given), Some(option));
        let refused = run_collect(
            &search(&options),
            Inputs::database(&records(&["q_serpin.faa"]), &file("dbs")),
            &["6", "5"],
        );
        let refused = refused.expect_err("two searches").to_string();
        assert!(refused.starts_with(option), "{refused}");
    }
    let mut call = command(&["-out_ascii_pssm", "made/p"]);
    assert_eq!(pssm_file_option(&command(&[])), None);
    assert!(own_pssm_streams(&call).is_some());
    if let Commands::Deltablast(args) = &mut call {
        args.pssm_check = PssmCheckScope::Checked;
    }
    assert!(own_pssm_streams(&call).is_none(), "a batch of a run");
}

/// The batches of the call of `search` on `inputs`, after checking that together they have the
/// records, the statistics and the messages of the whole search.
fn batches_of_the_whole(search: &Search, inputs: Inputs<'_>, case: &str) -> Vec<Batch> {
    let whole = run_collect(search, inputs, &["6"]).expect(case);
    let batches = run_batches(search, inputs).expect(case);
    let batches: Vec<Batch> = batches.map(|batch| batch.expect(case)).collect();
    let all = batches.iter();
    let hsps: Vec<&HspRecord> = all.clone().flat_map(|batch| &batch.hsps).collect();
    assert_eq!(hsps, whole.hsps.iter().collect::<Vec<_>>(), "{case}");
    let stats: Vec<_> = all.clone().flat_map(|batch| &batch.query_stats).collect();
    assert_eq!(
        stats,
        whole.query_stats.iter().collect::<Vec<_>>(),
        "{case}"
    );
    let messages: Vec<_> = all
        .clone()
        .flat_map(|batch| &batch.query_messages)
        .collect();
    assert_eq!(
        messages,
        whole.query_messages.iter().collect::<Vec<_>>(),
        "{case}"
    );
    let posts: Vec<u8> = all.flat_map(|batch| batch.diagnostics.clone()).collect();
    let [posts, whole_posts] = [posts, whole.diagnostics].map(String::from_utf8);
    assert_eq!(posts, whole_posts, "{case}");
    batches
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:236-242
/// The size of the batches: NCBI's 10000 letters with one round and with rounds to convergence,
/// one query with more rounds.
#[test]
fn the_batches_have_the_command_lines_sizes() {
    let query = records(&["q_three.faa"]);
    let database = file("dbs");
    for (rounds, count) in [("1", 1), ("0", 1), ("2", 3)] {
        let search = search(&["-num_iterations", rounds]);
        let inputs = Inputs::database(&query, &database);
        let batches = batches_of_the_whole(&search, inputs, rounds);
        assert_eq!(batches.len(), count, "-num_iterations {rounds}");
    }
}

/// An error of `BATCH_SIZE`'s value stops every run, also one whose batches have one query.
#[test]
fn a_batch_size_that_is_no_number_ends_the_batches() {
    let test = "a_batch_size_that_is_no_number_ends_the_batches";
    if !in_child(module_path!(), test, &[("BATCH_SIZE", "x")]) {
        return;
    }
    let query = records(&["q_serpin.faa"]);
    let database = file("dbs");
    for rounds in ["1", "3"] {
        let search = search(&["-num_iterations", rounds]);
        let inputs = Inputs::database(&query, &database);
        let whole = run_collect(&search, inputs, &["6"]).map(drop);
        assert!(whole.is_err(), "-num_iterations {rounds}");
        // The call itself fails, before a batch.
        let batches = run_batches(&search, inputs).map(drop);
        assert_eq!(batches, whole, "-num_iterations {rounds}");
    }
}

/// The last line of each ASCII PSSM of `directory`, by the file's name: the ungapped
/// Karlin-Altschul values, K and Lambda.
fn ascii_ends(directory: &TempDir) -> Vec<(String, String)> {
    let mut ends = Vec::new();
    for entry in std::fs::read_dir(directory.join("")).expect("the directory") {
        let path = entry.expect("an entry").path();
        let text = std::fs::read_to_string(&path).expect("an ASCII PSSM");
        let line = text.lines().find(|line| line.starts_with("PSI Ungapped"));
        let values = line
            .expect("the ungapped values")
            .split_whitespace()
            .skip(2);
        let name = path.file_name().expect("a name").to_string_lossy();
        ends.push((name.into_owned(), values.collect::<Vec<_>>().join(" ")));
    }
    ends.sort();
    ends
}

/// The files of the queries, the options, how many batches they are, how often the mode's warning
/// comes, and the ends of the ASCII PSSMs (`ascii_ends`).
type QueriesCase<'a> = (
    &'a [&'a str],
    &'a [&'a str],
    [usize; 2],
    &'a [(&'a str, &'a str)],
);

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:127-146
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:196-205
/// What a query batch leaves to the next one (`Carried`), in batches of one query: the mode that a
/// PSSM search reset, whose warning comes once, and the values that the next ASCII PSSM prints. The
/// counts and the values are those of runs of NCBI BLAST+ 2.17.0 with `BATCH_SIZE=1`, but the values
/// with `-query_loc`: a domain hit of `q_dd.faa` ends past the length of that part, where NCBI
/// writes outside its memory (PD-LOSAT-NCBI-DEFECTS, exception 37; it prints `0.1456 0.3215`, also
/// for `q_dd.faa` alone, or crashes). `q_tail.faa` alone has `0.1335 0.3187` there. `-query_loc
/// 400-1094` leaves `q_serpin.faa` (364 letters) out, which adds nothing to the size of its batch:
/// the first or the second batch reads the next record too.
#[test]
fn a_query_batch_goes_on_with_what_the_batches_before_left() {
    let test = "a_query_batch_goes_on_with_what_the_batches_before_left";
    if !in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let database = file("dbs");
    let reset = ["-comp_based_stats", "2"];
    let range = ["-comp_based_stats", "2", "-query_loc", "400-1094"];
    let each = ["-num_iterations", "2", "-save_each_pssm"];
    let [serpin, dd, tail] = ["q_serpin.faa", "q_dd.faa", "q_tail.faa"];
    let (serpins, dds) = ("0.2008 0.3177", "0.1630 0.3197");
    let cases: [QueriesCase<'_>; 6] = [
        (&[serpin, dd], &[], [2, 0], &[("p", serpins)]),
        (&[dd], &[], [1, 0], &[("p", dds)]),
        (&[serpin, dd], &reset, [2, 1], &[("p", serpins)]),
        (
            &[serpin, dd, tail],
            &range,
            [2, 1],
            &[("p", "0.1503 0.3185")],
        ),
        (
            &[dd, serpin, tail],
            &range,
            [2, 1],
            &[("p", "0.1503 0.3185")],
        ),
        // The numbers of the files go on over the batches; a run with rounds keeps no values.
        (
            &[serpin, dd],
            &each,
            [2, 0],
            &[
                ("p.1", serpins),
                ("p.2", serpins),
                ("p.3", dds),
                ("p.4", dds),
            ],
        ),
    ];
    for (names, options, [count, warnings], ends) in cases {
        let case = format!("{names:?} {options:?}");
        let query = records(names);
        let inputs = Inputs::database(&query, &database);
        let [whole, apart] = [0, 1].map(|_| TempDir::unique("delta-batches"));
        let to = |directory: &TempDir| {
            let path = directory.join("p");
            let path = path.to_str().expect("a path of text");
            search(&[options, &["-out_ascii_pssm", path]].concat())
        };
        run_collect(&to(&whole), inputs, &["6"]).expect(&case);
        let in_batches = to(&apart);
        let batches = run_batches(&in_batches, inputs).expect(&case);
        let batches: Vec<Batch> = batches.map(|batch| batch.expect(&case)).collect();
        assert_eq!(batches.len(), count, "{case}");
        let expected = ends
            .iter()
            .map(|(name, end)| (name.to_string(), end.to_string()));
        let expected: Vec<(String, String)> = expected.collect();
        assert_eq!(ascii_ends(&whole), expected, "{case}: one search");
        assert_eq!(ascii_ends(&apart), expected, "{case}: the batches");
        // Without the files, the records and the posts.
        let options = options.iter().copied();
        let options: Vec<&str> = options
            .filter(|option| *option != "-save_each_pssm")
            .collect();
        let batches = batches_of_the_whole(&search(&options), inputs, &case);
        let warned = |batch: &Batch| {
            let posts = String::from_utf8_lossy(&batch.diagnostics);
            posts
                .matches("is not supported with PSSMs, resetting")
                .count()
        };
        let warned: usize = batches.iter().map(warned).sum();
        assert_eq!(warned, warnings, "{case}");
    }
}

/// A last batch whose queries `-query_loc` all leaves out ends the batches as the command line's run
/// ends (NCBI BLAST+ 2.17.0: exit status 3 after the report of the first query).
#[test]
fn a_last_batch_without_a_query_ends_as_the_run() {
    let test = "a_last_batch_without_a_query_ends_as_the_run";
    if !in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let query = records(&["q_dd.faa", "q_serpin.faa"]);
    let database = file("dbs");
    let inputs = Inputs::database(&query, &database);
    let search = search(&["-query_loc", "400-1094"]);
    let whole = run_collect(&search, inputs, &["6"]).expect_err("the whole search");
    let batches: Vec<_> = run_batches(&search, inputs).expect("the batches").collect();
    let [first, last] = &batches[..] else {
        panic!("{} batches", batches.len());
    };
    assert!(first.as_ref().is_ok_and(|batch| !batch.hsps.is_empty()));
    assert_eq!(last.as_ref().err(), Some(&whole));
}

/// The PSSM stream is the run's: a device that takes nothing fails after the last batch, and the
/// whole search at its end.
#[cfg(target_os = "linux")]
#[test]
fn a_pssm_stream_that_fails_ends_the_run_after_its_batches() {
    let query = records(&["q_serpin.faa", "q_pk.faa"]);
    let database = file("dbs");
    let inputs = Inputs::database(&query, &database);
    let failure = "BLAST failed to write output\n";
    let search = search(&["-num_iterations", "2", "-out_ascii_pssm", "/dev/full"]);
    let whole = run_collect(&search, inputs, &["6"]).expect_err("the whole search");
    assert_eq!(whole.to_string(), failure);
    let batches: Vec<_> = run_batches(&search, inputs).expect("the batches").collect();
    let ends: Vec<Option<String>> = batches
        .into_iter()
        .map(|batch| batch.err().map(|error| error.to_string()))
        .collect();
    assert_eq!(ends, [None, None, Some(failure.to_owned())]);
}

/// A later batch resolves a query's id, which an earlier batch's query has too, in the run's scope
/// of the ids (`query_batch::BatchScope`), as the one search of the queries does.
#[test]
fn a_later_batch_knows_the_ids_of_the_queries_before_it() {
    let test = "a_later_batch_knows_the_ids_of_the_queries_before_it";
    if !in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let search = search(&["-parse_deflines"]);
    let subject = read("subj_serpin.faa");
    let [serpin, kinase, tail] = ["q_serpin.faa", "q_pk.faa", "q_tail.faa"];
    // The second `dup` is searched in the letters of the first: of 1094 letters the first 364, a
    // serpin too. Of 364 letters the second one's 1094 are not had, which ends the run.
    for (first, second, ends) in [(tail, serpin, false), (serpin, tail, true)] {
        let query = [
            named("dup", first),
            named("b", kinase),
            named("dup", second),
        ]
        .concat();
        let records = read_input_records(&search, query.as_bytes(), subject.as_bytes());
        let records = records.expect("the records");
        let whole = run_collect(&search, records.inputs(), &["6"]).map(|outcome| outcome.hsps);
        let batches = run_batches(&search, records.inputs()).expect("the batches");
        let batches: Result<Vec<Batch>, Error> = batches.collect();
        let batches = batches.map(|batches| batches.into_iter().flat_map(|batch| batch.hsps));
        let batches = batches.map(|hsps| hsps.collect::<Vec<_>>());
        assert_eq!(batches, whole, "{first}, {second}");
        assert_eq!(whole.is_err(), ends, "{first}, {second}");
        let of_last = |hsps: Vec<HspRecord>| hsps.iter().any(|hsp| hsp.q_idx == 2);
        assert!(ends || whole.is_ok_and(of_last), "{first}, {second}");
    }
}

/// The queries `a`, `b`, `a` again and `c`, and the subjects: with `BATCH_SIZE=400` two batches of
/// two queries. The second `a`, of 1094 letters, counts by the 364 of the first, which its batch's
/// call does not hold.
fn a_repeat_longer_than_its_batch() -> (String, String) {
    let titles = ["a", "b", "a", "c"];
    let files = ["q_serpin.faa", "q_pk.faa", "q_tail.faa", "q_dd.faa"];
    let query = titles
        .iter()
        .zip(files)
        .map(|(title, file)| named(title, file));
    (query.collect(), read("subj_serpin.faa"))
}

/// Of a later batch with `-num_iterations 0` the first query alone has later rounds: NCBI BLAST+
/// 2.17.0 has `c` in round 1 only (14 hits of all queries and rounds).
#[test]
fn a_later_batch_has_one_query_with_rounds() {
    let test = "a_later_batch_has_one_query_with_rounds";
    if !in_child(module_path!(), test, &[("BATCH_SIZE", "400")]) {
        return;
    }
    let (query, subject) = a_repeat_longer_than_its_batch();
    let range = ["-parse_deflines", "-query_loc", "1-364"];
    let search = search(&[&range[..], &["-num_iterations", "0"]].concat());
    let records = read_input_records(&search, query.as_bytes(), subject.as_bytes());
    let batches = batches_of_the_whole(&search, records.expect("the records").inputs(), "rounds");
    assert_eq!(batches.len(), 2);
    let hsps = || batches.iter().flat_map(|batch| &batch.hsps);
    assert_eq!(hsps().count(), 14);
    let last = |query| {
        hsps()
            .filter(|hsp| hsp.q_idx == query)
            .map(|hsp| hsp.round)
            .max()
    };
    assert!(last(2) > last(3), "{:?}, {:?}", last(2), last(3));
}

/// The PSSM file of one round is that of the batch's first query.
#[test]
fn a_later_batch_saves_the_pssm_of_its_first_query() {
    let test = "a_later_batch_saves_the_pssm_of_its_first_query";
    if !in_child(module_path!(), test, &[("BATCH_SIZE", "400")]) {
        return;
    }
    let (query, subject) = a_repeat_longer_than_its_batch();
    let directory = TempDir::new("one_first_query");
    let path = directory.join("p").to_string_lossy().into_owned();
    let range = ["-parse_deflines", "-query_loc", "20-300"];
    let search = search(&[&range[..], &["-out_ascii_pssm", &path]].concat());
    let records = read_input_records(&search, query.as_bytes(), subject.as_bytes());
    let records = records.expect("the records");
    let pssm = || std::fs::read_to_string(&path).expect("the PSSM");
    run_collect(&search, records.inputs(), &["6"]).expect("the whole search");
    let whole = pssm();
    std::fs::remove_file(&path).expect("the PSSM");
    batches_of_the_whole(&search, records.inputs(), "the PSSM");
    assert!(pssm() == whole, "another query's PSSM");
}

/// The letters of each record of `subj_serpin.faa`.
fn serpin_letters() -> Vec<String> {
    let records = read("subj_serpin.faa");
    (records.split('>').skip(1))
        .map(|record| record.split('\n').skip(1).collect())
        .collect()
}

/// The FASTA text of `records`: each a title and the number of its letters in `letters`.
fn records_of(letters: &[String], records: &[(&str, usize)]) -> String {
    (records.iter())
        .map(|(title, number)| format!(">{title}\n{}\n", letters[*number]))
        .collect()
}

/// The path of the database `name` of `fasta`, made in `directory` with parsed Seq-ids.
fn protein_database(directory: &TempDir, name: &str, fasta: &str) -> String {
    let path = directory.join(name).to_string_lossy().into_owned();
    let options = "-in - -dbtype prot -parse_seqids -title t -out";
    let argv: Vec<&str> = options.split(' ').chain([path.as_str()]).collect();
    crate::api::run_makeblastdb(
        &argv,
        &mut fasta.as_bytes(),
        &mut Vec::new(),
        &mut Vec::new(),
    )
    .expect(name);
    path
}

/// A later batch writes each hit as the record that it is aligned to, as the one search of all
/// queries does, in psiblast and deltablast, with rounds and without: a sequence of the database with
/// the id that the run makes for its third query (`lcl|Query_3`; the batch of the second and the
/// third query, and the third one's own, number their queries from 1), and two sequences of one id
/// in two databases, whose loads by the batches before a batch does not see.
#[test]
fn a_later_batch_writes_each_hit_as_its_own_record() {
    let test = "a_later_batch_writes_each_hit_as_its_own_record";
    if !in_child(module_path!(), test, &[("BATCH_SIZE", "150")]) {
        return;
    }
    let directory = TempDir::new("own_records_of_batches");
    let letters = serpin_letters();
    let made = |name: &str, records: &[(&str, usize)]| {
        protein_database(&directory, name, &records_of(&letters, records))
    };
    let generated = made("generated", &[("lcl|Query_3 a", 0), ("lcl|Query_2 b", 1)]);
    let first = made("first", &[("gb|DUP00009.1| a", 0)]);
    let pair = format!("{first} {}", made("second", &[("gb|DUP00009.1| b", 1)]));
    let serpin = read("q_serpin.faa");
    let (_, serpin) = serpin.split_once('\n').expect("a title");
    let query = format!(">q1\n{serpin}>q2\n{}\n>q3\n{serpin}", &serpin[..120]);
    let query = read_fasta(Program::Deltablast, Role::Query, query.as_bytes()).expect("queries");
    for rounds in ["1", "2"] {
        let options = ["-num_iterations", rounds];
        let psiblast = validate(Program::Psiblast, &options).expect("the options");
        for (program, search, count) in [
            ("psiblast", psiblast, 3),
            (
                "deltablast",
                search(&options),
                if rounds == "1" { 2 } else { 3 },
            ),
        ] {
            for (database, ids) in [
                (&generated, ["Query_3", "Query_2"]),
                (&pair, ["DUP00009.1"; 2]),
            ] {
                let case = format!("{program}, {rounds} rounds, {database}");
                let batches =
                    batches_of_the_whole(&search, Inputs::database(&query, database), &case);
                assert_eq!(batches.len(), count, "{case}");
                // The third query has each sequence, its id and its letters.
                for (id, letters) in ids.into_iter().zip(&letters) {
                    let of_sequence = |hsp: &&HspRecord| {
                        let row = hsp.subject_aligned.as_deref().expect("the letters");
                        hsp.q_idx == 2
                            && letters.contains(&row.replace('-', "").to_ascii_uppercase())
                    };
                    let hsps = batches.iter().flat_map(|batch| &batch.hsps);
                    let own: Vec<_> = hsps.filter(of_sequence).collect();
                    assert!(!own.is_empty(), "{case}: {id}");
                    for hsp in own {
                        assert_eq!(hsp.subject_id.to_string_lossy(), id, "{case}");
                        assert_eq!(hsp.subject_length, letters.len(), "{case}");
                    }
                }
            }
        }
    }
}

/// A subject's row of the description table (`Outcome::subject_row`) has the scores of its own HSPs
/// in every round of psiblast and deltablast, also where the sequence after it has a matching id:
/// two sequences of two databases, and two `-subject` records. Copies of one record that follow
/// each other have one row, as in NCBI.
#[test]
fn a_row_of_the_subjects_is_of_one_record() {
    let directory = TempDir::new("rows_of_own_records");
    let letters = serpin_letters();
    let made = |name: &str, title: &str, number: usize| {
        protein_database(&directory, name, &records_of(&letters, &[(title, number)]))
    };
    let id = "gb|DUP00009.1| a";
    let first = made("first", id, 0);
    let other = format!("{first} {}", made("other", "gb|DUP00009.1| b", 1));
    let copies = format!("{first} {}", made("copy", id, 0));
    let subjects = records_of(&letters, &[("emb||LOCUSW a", 0), ("gb||LOCUSW b", 1)]);
    let query = read("q_serpin.faa");
    for rounds in ["1", "2"] {
        let options = ["-num_iterations", rounds, "-parse_deflines"];
        let psiblast = validate(Program::Psiblast, &options).expect("the options");
        for (program, search) in [("psiblast", psiblast), ("deltablast", search(&options))] {
            let given = read_input_records(&search, query.as_bytes(), subjects.as_bytes());
            let given = given.expect("the records");
            for (door, inputs, one_row) in [
                ("two sequences", given.database(&other), false),
                ("copies", given.database(&copies), true),
                ("-subject", given.inputs(), false),
            ] {
                let case = format!("{program}, {rounds} rounds, {door}");
                let outcome = run_collect(&search, inputs.subject_rows(true), &["6"]);
                let outcome = outcome.expect(&case);
                let subjects: Vec<_> = (outcome.queries())
                    .flat_map(|query| query.subjects())
                    .collect();
                let mut last = 0;
                for round in subjects.chunk_by(|left, right| left.round == right.round) {
                    last = round[0].round;
                    let case = format!("{case}, round {last}");
                    assert_eq!(round.len(), 2, "{case}");
                    let bits = |subjects: &[SubjectHits<'_>]| -> f64 {
                        let hsps = subjects.iter().flat_map(|subject| subject.hsps);
                        hsps.map(|hsp| hsp.bit_score).sum()
                    };
                    for subject in round {
                        let row = outcome.subject_row(subject).expect(&case);
                        let total = bits(if one_row {
                            round
                        } else {
                            std::slice::from_ref(subject)
                        });
                        assert_eq!(row.total_score, total, "{case}");
                    }
                }
                assert_eq!(last.to_string(), rounds, "{case}");
            }
        }
    }
}
