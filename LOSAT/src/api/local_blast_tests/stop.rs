//! A search that its caller stops inside a query batch (`Inputs::stop`): the call ends at every
//! look of the engine, gives no part of a result, and leaves the `Search` and the thread as they
//! were.
//!
//! NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:347-354

use super::stop_support::{
    collect, part, step, stop_everywhere, stop_in_the_second_batch, stop_while_written,
    times_from_a_stop_at, watched, Case, FORMATS,
};
use super::support::{fixture_sequence, temp_path};
use crate::api::{
    run, run_collect, run_collect_written, validate, Error, Program, Search, StopSignal,
};

/// A TBLASTX case.
fn case(queries: &[&[u8]], subjects: &[&[u8]]) -> Case {
    Case::new(Program::Tblastx, queries, subjects)
}

/// One long pair; several queries and subjects in one batch; three batches of queries (more than
/// 10,002 letters each two).
fn cases() -> [(&'static str, Case); 3] {
    let a = fixture_sequence("LC738884.fasta");
    let b = fixture_sequence("LC741431.fasta");
    let half = a.len() / 2;
    [
        ("pair", case(&[part(&a, 0, 20_000)], &[part(&b, 0, 20_000)])),
        (
            "subjects",
            case(
                &[part(&a, 0, 3_000), part(&a, half, 3_000)],
                &[
                    part(&b, 0, 4_000),
                    part(&b, 4_000, 4_000),
                    part(&a, half, 4_000),
                    part(&a, 0, 2_000),
                ],
            ),
        ),
        (
            "batches",
            case(
                &[
                    part(&a, 0, 10_100),
                    part(&b, 0, 10_100),
                    part(&a, half, 10_100),
                ],
                &[part(&a, 0, 9_000), part(&b, 0, 9_000)],
            ),
        ),
    ]
}

fn search(threads: usize) -> Search {
    super::stop_support::search(Program::Tblastx, &[], threads)
}

#[test]
fn a_stop_at_any_look_ends_the_call_and_leaves_no_trace() {
    watched(
        "a_stop_at_any_look_ends_the_call_and_leaves_no_trace",
        || {
            for (name, case) in &cases() {
                for threads in [1, 2, 4] {
                    let name = &format!("{name} -num_threads {threads}");
                    let took = stop_everywhere(name, &search(threads), case);
                    // The waits between threads that a stop must not leave asleep: the board of
                    // units (one long subject is always cut into them), the pipe of batches.
                    if threads > 1 && case.subject.len() == 1 {
                        assert!(took.contains(&"board"), "{name}: {took:?}");
                    }
                    if threads > 1 && case.query.len() == 3 {
                        assert!(took.contains(&"pipe"), "{name}: {took:?}");
                    }
                }
            }
        },
    );
}

#[test]
fn a_stop_in_a_database_search_leaves_no_trace() {
    watched("a_stop_in_a_database_search_leaves_no_trace", || {
        let folder = temp_path("tblastx_stop_db");
        let [_, (_, subjects), (_, batches)] = cases();
        for (name, case) in [("subjects", subjects), ("batches", batches)] {
            let case = case.of_database(&folder.join(name));
            for threads in [1, 2, 4] {
                let name = &format!("-db {name} -num_threads {threads}");
                stop_everywhere(name, &search(threads), &case);
            }
        }
        let _ = std::fs::remove_dir_all(&folder);
    });
}

/// The hit lists that a batch's subjects left, put into report order after its last subject: NCBI's
/// collector, its culling writer and its best hit writer each stop at the first list. (Sorting 1.4
/// million HSPs there took more than a second.)
#[test]
fn a_stop_in_the_order_of_the_hit_lists_leaves_the_others() {
    watched("a_stop_in_the_order_of_the_hit_lists", || {
        let [_, (_, case), _] = cases();
        for options in [
            &[][..],
            &["-culling_limit", "2"],
            &["-best_hit_overhang", "0.1", "-best_hit_score_edge", "0.1"],
        ] {
            // At 1 thread the search's own thread orders them, at 2 the writer thread.
            for threads in [1, 2] {
                let search = super::stop_support::search(Program::Tblastx, options, threads);
                let [[all, ordered]] =
                    times_from_a_stop_at(&search, &case, "hit lists", ["hit lists"]);
                assert!(
                    all > 1 && ordered == 1,
                    "{options:?}, {threads} threads: {ordered} of {all} lists"
                );
                // Behind the threads that search, it drops what they still send.
                if threads == 2 {
                    let [[all, taken]] =
                        times_from_a_stop_at(&search, &case, "messages", ["messages"]);
                    assert!(
                        all > 1 && taken == 1,
                        "{options:?}: {taken} of {all} messages"
                    );
                }
            }
        }
    });
}

/// The word finders of the engine, each stopped in its scan. (`x_tbx_qslice_tests.rs` has the scan
/// in slices, which takes a query group of more letters than a test should search.)
#[test]
fn a_stop_in_each_word_finder_leaves_no_trace() {
    watched("a_stop_in_each_word_finder_leaves_no_trace", || {
        let a = fixture_sequence("LC738884.fasta");
        let b = fixture_sequence("LC741431.fasta");
        let short = case(&[part(&a, 0, 2_000)], &[part(&a, 0, 4_000)]);
        // Masked subject letters are ranges that only the reference scan reads.
        let mut masked = part(&a, 0, 4_000).to_vec();
        masked[3_000..3_100].make_ascii_lowercase();
        let masked = case(&[part(&a, 0, 2_000)], &[&masked]);
        let long = case(&[part(&a, 0, 20_000)], &[part(&b, 0, 20_000)]);
        // Batched extensions take a query of 262,144 letters or more in each frame.
        let genomes = [&a[..], &b, &a, &b].concat();
        let mut genomes = case(&[&genomes], &[part(&b, 0, 4_000)]);
        genomes.formats = &["6"];
        for (path, case, options) in [
            ("reference scan", &masked, &["-lcase_masking"][..]),
            ("one-hit scan", &short, &["-window_size", "0"][..]),
            ("scan", &long, &[][..]),
            #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
            ("scan with batched extensions", &genomes, &[][..]),
        ] {
            let search = validate(Program::Tblastx, options).expect("argv");
            let took = stop_everywhere(path, &search, case);
            assert!(took.contains(&path), "{path}: {took:?}");
        }
    });
}

#[test]
fn a_stopped_batch_gives_no_part_of_its_result() {
    watched("a_stopped_batch_gives_no_part_of_its_result", || {
        let [_, _, (_, case)] = cases();
        for threads in [1, 2] {
            stop_in_the_second_batch(&search(threads), &case, threads, 3);
        }
    });
}

#[test]
fn a_stopped_report_is_a_prefix_of_the_whole_one() {
    watched("a_stopped_report_is_a_prefix_of_the_whole_one", || {
        let [_, _, (_, case)] = cases();
        let path = temp_path("tblastx_stop.out");
        for threads in [1, 2] {
            stop_while_written(&search(threads), &case, &["0", "6"], &path);
        }
        let _ = std::fs::remove_file(&path);
    });
}

#[test]
fn a_stop_is_of_its_own_call() {
    watched("a_stop_is_of_its_own_call", || {
        let [(_, case), ..] = cases();
        let search = &search(2);
        let whole = collect(search, &case);
        // Set before the call: the search does not start.
        let set = StopSignal::new();
        set.stop();
        assert_eq!(
            run_collect(search, case.inputs().stop(&set), &FORMATS),
            Err(Error::Stopped)
        );
        // Two calls at once, one of them stopped.
        std::thread::scope(|scope| {
            let other = scope.spawn(|| {
                let signal = StopSignal::new();
                run_collect(search, case.inputs().stop(&signal), &FORMATS)
            });
            let signal = StopSignal::at_look(5);
            let stopped = run_collect(search, case.inputs().stop(&signal), &FORMATS);
            assert_eq!(stopped, Err(Error::Stopped));
            assert_eq!(other.join().expect("the other call"), Ok(whole));
        });
    });
}

/// `-num_descriptions` gives outfmt 0 and 6 a search each: a stop in the later one ends the call.
#[test]
fn a_stop_in_a_later_search_of_the_call_is_not_held() {
    watched("a_stop_in_a_later_search_of_the_call_is_not_held", || {
        let [_, (_, case), _] = cases();
        let search = &validate(Program::Tblastx, &["-num_descriptions", "3"]).expect("argv");
        let formats = ["0", "6"];
        let counting = StopSignal::at_look(0);
        run_collect(search, case.inputs().stop(&counting), &formats).expect("search");
        let n = counting.looks();
        for at in [n / 4, n / 2, 3 * n / 4, n - 2, n] {
            let signal = StopSignal::at_look(at);
            let result = run_collect(search, case.inputs().stop(&signal), &formats);
            step();
            assert_eq!(result, Err(Error::Stopped), "look {at} of {n}");
        }
    });
}

#[test]
fn a_stop_from_a_writer_ends_the_report() {
    struct StopsAt<'a>(&'a StopSignal, Vec<u8>);
    impl std::io::Write for StopsAt<'_> {
        fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
            self.0.stop();
            self.1.extend_from_slice(bytes);
            Ok(bytes.len())
        }

        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    watched("a_stop_from_a_writer_ends_the_report", || {
        let [_, (_, case), _] = cases();
        let search = &search(1);
        for outfmt in ["0", "5", "6", "11", "15"] {
            let signal = StopSignal::new();
            let mut writer = StopsAt(&signal, Vec::new());
            let result = run(
                search,
                case.inputs().stop(&signal),
                &mut [(outfmt, &mut writer)],
                &mut Vec::new(),
            );
            step();
            assert_eq!(result, Err(Error::Stopped), "outfmt {outfmt}");
            assert!(!writer.1.is_empty());
        }
    });
}

/// A stopped call keeps the diagnostics that its search wrote, with one format and with several.
#[test]
fn a_stopped_call_keeps_its_diagnostics() {
    watched("a_stopped_call_keeps_its_diagnostics", || {
        let a = fixture_sequence("LC738884.fasta");
        let b = fixture_sequence("LC741431.fasta");
        let case = case(&[part(&a, 0, 3_000), b""], &[part(&b, 0, 4_000)]);
        let search = &search(1);
        for formats in [&["6"][..], &["6", "0"], &["6", "0", "5"]] {
            let counting = StopSignal::at_look(0);
            let whole =
                run_collect(search, case.inputs().stop(&counting), formats).expect("search");
            let text = String::from_utf8_lossy(&whole.diagnostics);
            assert!(text.contains("contains no data"), "{text}");
            // The last look comes after the engine, which has written every message.
            let signal = StopSignal::at_look(counting.looks());
            let failed = run_collect_written(search, case.inputs().stop(&signal), formats)
                .expect_err("stopped");
            step();
            assert_eq!(failed.error, Error::Stopped, "{formats:?}");
            assert_eq!(failed.diagnostics, whole.diagnostics, "{formats:?}");
        }
    });
}
