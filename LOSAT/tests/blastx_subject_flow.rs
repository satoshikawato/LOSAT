//! BLASTX's subject loop searched as a flow of tasks (`LOSAT_X_BXSUBJFLOW`,
//! `src/algorithm/blastx/x_subject_flow.rs`) on whole searches.
//!
//! The switch is in the strict set (on unless `=0`). With `=0` and two or
//! more threads a query chunk's subjects are searched in waves of `threads x 64` and each wave is
//! handed to the sink after its slowest worker; with the switch the other threads search tasks of
//! `k` consecutive subjects ahead and the loop's thread hands them to the sink in subject order.
//! So the property under test is that the report does not depend on it: standard output equals
//! that of the same search with `=0`, for two, three and four threads, several `k` (64, the
//! default, and 2, 7 and 16), outfmt 0, 6 and 7, a database (`-db`) and a
//! FASTA subject set (`-subject`), and an ungapped search (whose subjects carry link cutoffs).
//! The shadow (`LOSAT_X_BXSUBJFLOWSHADOW`) searches every task again on another table and must
//! find the same subjects. The tasks are cut by residues as well (`LOSAT_X_BXTASKRES`, in the
//! strict set): a task ends after `k` subjects or before the subject that would take it past `k`
//! times the mean subject length; with `=0` they are the grid of `k` subjects. `LOSAT_TIMING`
//! shows that the flow ran (and the waves did not). The fallback to the waves where a diagonal offset could pass 2^30 (`-window_size` near 2^28, a
//! diagonal table of 1 GiB or more) is a unit test of the module. That the bytes equal NCBI's
//! is the business of the BLASTX fixtures and the campaign's comparison runs, but for the frozen
//! `-db_hard_mask` rows of `ov_m1`, whose bytes depend on what a worker's table holds when it
//! takes its next subject: they are run here with the waves and with the grid of 64.
//!
//! The query is 9,000 letters of AP027131 (one batch, one chunk, so the pool searches its
//! subjects); the subjects are the proteins of AP027131, AP027132 and AP027133 (1,711 records).

#![cfg(feature = "parallel")]

use std::path::{Path, PathBuf};

use crate::support::temp::{empty_home, expected_losat_bytes, InLosatWords};
use crate::support::{
    crate_dir, fasta, fixture, letters, losat, makeblastdb, scratch, test_file, unique_dir,
    write_fasta, LosatCommand, Reach, Run,
};

/// The query (letters 100,000-109,000 of AP027131) and the subject set (its proteins and those
/// of AP027132 and AP027133) as files, and the subject set's `losat makeblastdb` database.
fn inputs(dir: &Path) -> (PathBuf, PathBuf, String) {
    inputs_of(dir, 9_000, 1)
}

/// A query of `length` letters of AP027131 from position 100,000, and the three protein sets
/// (1,711 proteins) `copies` times, each copy after the first with its names prefixed by `cN_`, as
/// a FASTA file and as a database.
fn inputs_of(dir: &Path, length: usize, copies: usize) -> (PathBuf, PathBuf, String) {
    let genome = letters(&fasta("AP027131.fasta"));
    let record = (
        format!("piece AP027131 100000-{}", 100_000 + length),
        &genome[100_000..100_000 + length],
    );
    let query = write_fasta(dir.join("query.fna"), &[record], length);
    let set = dir.join("set.faa");
    let mut text = String::new();
    for copy in 0..copies {
        for name in ["AP027131.faa", "AP027132.faa", "AP027133.faa"] {
            let proteins = std::fs::read_to_string(fasta(name)).unwrap();
            if copy == 0 {
                text.push_str(&proteins);
            } else {
                text.push_str(&proteins.replace('>', &format!(">c{copy}_")));
            }
        }
    }
    std::fs::write(&set, text).unwrap();
    let db = makeblastdb(&set, "prot", &dir.join("set"), &[]);
    (query, set, db)
}

/// One search, which must succeed.
fn blastx(query: &Path, args: &[&str], threads: u32, env: &[(&str, &str)]) -> Run {
    losat()
        .arg("blastx")
        .query(query)
        .args(args)
        .threads(threads)
        .vars(env)
        .ok()
}

/// The numbers of a `[TIMING] blastx_subject_flow` or `blastx_subject_waves` line: `name=value`.
fn timing(run: &Run, line: &str, name: &str) -> u64 {
    run.number(&format!("[TIMING] {line}: "), name)
}

/// The same of an `[X_STATS]` line.
fn stats(run: &Run, line: &str, name: &str) -> u64 {
    run.number(&format!("[X_STATS] {line} "), name)
}

#[test]
fn the_report_does_not_depend_on_the_subject_flow() {
    let dir = scratch("blastx-subject-flow");
    let (query, set, db) = inputs(&dir);
    let set = set.to_str().unwrap();
    for (subjects, outfmts) in [
        (["-db", db.as_str()], &["6", "0", "7"][..]),
        (["-subject", set], &["6"][..]),
    ] {
        for &outfmt in outfmts {
            let args = [subjects[0], subjects[1], "-outfmt", outfmt];
            let reference = blastx(&query, &args, 3, &[("LOSAT_X_BXSUBJFLOW", "0")]).stdout;
            assert!(
                reference.iter().filter(|&&b| b == b'\n').count() > 20,
                "{args:?}: too few hits to test"
            );
            for threads in [2, 3, 4] {
                for (k, cut) in [("1", "1"), ("2", "1"), ("7", "1"), ("16", "1"), ("16", "0")] {
                    let env = [("LOSAT_X_BXSUBJFLOW", k), ("LOSAT_X_BXTASKRES", cut)];
                    let report = blastx(&query, &args, threads, &env).stdout;
                    assert!(
                        report == reference,
                        "{args:?} threads {threads} {env:?}: report differs"
                    );
                }
            }
        }
    }
}

#[test]
fn an_ungapped_search_and_the_shadow_give_the_same_report() {
    let dir = scratch("blastx-subject-flow-ungapped");
    let (query, _, db) = inputs(&dir);
    for extra in [&[][..], &["-ungapped", "-comp_based_stats", "0"][..]] {
        let mut args = vec!["-db", db.as_str(), "-outfmt", "6"];
        args.extend_from_slice(extra);
        let reference = blastx(&query, &args, 4, &[("LOSAT_X_BXSUBJFLOW", "0")]).stdout;
        let run = blastx(
            &query,
            &args,
            4,
            &[
                ("LOSAT_X_BXSUBJFLOW", "2"),
                ("LOSAT_X_BXSUBJFLOWSHADOW", "1"),
            ],
        );
        assert!(run.stdout == reference, "{extra:?}: report differs");
        // Tasks of at most 2 subjects and twice the mean length (LOSAT_X_BXTASKRES).
        let tasks = 1_143;
        assert!(
            run.stderr.contains(&format!(
                "[X_SHADOW] BXSUBJFLOW tasks_compared={tasks} (subject results identical)"
            )),
            "{extra:?}: {}",
            run.stderr
        );
    }
}

#[test]
fn the_flow_takes_the_subject_loop() {
    let dir = scratch("blastx-subject-flow-timing");
    let (query, subjects, db) = inputs(&dir);
    let args = ["-db", db.as_str(), "-outfmt", "6"];
    let off = [("LOSAT_X_BXSUBJFLOW", "0"), ("LOSAT_TIMING", "1")];
    let run = blastx(&query, &args, 2, &off);
    assert_eq!(timing(&run, "blastx_subject_flow", "loops"), 0);
    assert!(timing(&run, "blastx_subject_waves", "waves") > 0);
    let reference = run.stdout;
    // The default: the 1,711 subjects as 29 tasks of at most 64 subjects and 64 times the mean
    // length (LOSAT_X_BXTASKRES, the cut of every flow), and no wave; the grid of 64 with that
    // switch off: 27 tasks.
    let run = blastx(&query, &args, 2, &[("LOSAT_TIMING", "1")]);
    assert!(run.stdout == reference);
    assert_eq!(timing(&run, "blastx_subject_flow", "loops"), 1);
    assert_eq!(timing(&run, "blastx_subject_flow", "tasks"), 29);
    assert_eq!(timing(&run, "blastx_subject_waves", "waves"), 0);
    let run = blastx(
        &query,
        &args,
        2,
        &[("LOSAT_TIMING", "1"), ("LOSAT_X_BXTASKRES", "0")],
    );
    assert!(run.stdout == reference);
    assert_eq!(timing(&run, "blastx_subject_flow", "tasks"), 27);
    // A `-subject` file takes the same loop.
    let run = blastx(
        &query,
        &["-subject", subjects.to_str().unwrap(), "-outfmt", "6"],
        2,
        &[("LOSAT_TIMING", "1")],
    );
    let subject_reference = blastx(
        &query,
        &["-subject", subjects.to_str().unwrap(), "-outfmt", "6"],
        2,
        &[("LOSAT_X_BXSUBJFLOW", "0")],
    )
    .stdout;
    assert!(run.stdout == subject_reference);
    assert_eq!(timing(&run, "blastx_subject_flow", "loops"), 1);
    assert_eq!(timing(&run, "blastx_subject_flow", "tasks"), 29);
    assert_eq!(timing(&run, "blastx_subject_waves", "waves"), 0);
    // The helpers search: with 1,143 tasks of at most 2 subjects at 4 threads the loop takes tasks
    // that were searched ahead (only a helper, or the loop's thread while it waits for a helper's task,
    // searches ahead), so the helper tables are the ones under test above.
    let run = blastx(
        &query,
        &args,
        4,
        &[("LOSAT_X_BXSUBJFLOW", "2"), ("LOSAT_TIMING", "1")],
    );
    assert!(run.stdout == reference);
    assert_eq!(timing(&run, "blastx_subject_flow", "tasks"), 1_143);
    assert!(timing(&run, "blastx_subject_flow", "ahead") > 0);
    assert!(timing(&run, "blastx_subject_flow", "taken") > 0);
    // Each worker keeps its tree and DP memory of the gapped stage for all its tasks
    // (LOSAT_X_BXGAPKEEP): at most one scratch per thread in these 1,143 tasks.
    let run = blastx(
        &query,
        &args,
        4,
        &[("LOSAT_X_BXSUBJFLOW", "2"), ("LOSAT_X_STATS", "1")],
    );
    assert!(run.stdout == reference);
    let [started, made] = ["started", "made"].map(|name| stats(&run, "BXGAPKEEP", name));
    assert!(
        started > 4 && (1..=4).contains(&made),
        "{made} scratches for {started} starts"
    );
    // One thread: no pool, so the subject loop of the waves runs (on this thread).
    let run = blastx(&query, &args, 1, &[("LOSAT_TIMING", "1")]);
    assert!(run.stdout == reference);
    assert_eq!(timing(&run, "blastx_subject_flow", "loops"), 0);
}

#[test]
fn the_chunks_of_a_split_query_take_the_flow_one_after_another() {
    let dir = scratch("blastx-subject-flow-chunks");
    // 30,000 letters: three query chunks (blastx/split.rs), each against 3,422 subjects (the 1,711
    // proteins twice), 57 tasks of at most 64 (LOSAT_X_BXTASKRES; the grid's 54 with it off).
    // LOSAT_X_BXCHUNKFLOW needs at least 2,048 subjects and 256 per thread: up to 8 threads the
    // chunks run one after another as one flow of tasks across them; at 16 they run side by side.
    let (query, set, db) = inputs_of(&dir, 30_000, 2);
    let args = ["-db", db.as_str(), "-outfmt", "6"];
    let reference = blastx(&query, &args, 1, &[]).stdout;
    assert!(
        reference.iter().filter(|&&b| b == b'\n').count() > 20,
        "too few hits to test"
    );
    // (threads, environment, flow loops): in order at 2 and 8 threads, as one flow across the
    // three chunks (LOSAT_X_BXCHUNKFLOW's own path); side by side at 16 threads and with
    // LOSAT_X_BXCHUNKFLOW off (at 2 and 8 threads); with LOSAT_X_BXSUBJFLOW=0 the chunks run side
    // by side (2 threads) with the waves.
    for (threads, env, loops) in [
        (2, &[][..], 1),
        (8, &[][..], 1),
        (3, &[("LOSAT_X_BXBUILDPAR", "0")][..], 1),
        // The helpers' own diagonal tables; a new tree and DP memory for each gapped stage; the
        // batch inside the capped batch flow (K = 2 below the thread count), whose helpers leave
        // once every task is claimed.
        (2, &[("LOSAT_X_BXDIAGKEEP", "0")][..], 1),
        (2, &[("LOSAT_X_BXGAPKEEP", "0")][..], 1),
        (4, &[("LOSAT_X_BXUNITCAP", "2")][..], 1),
        (16, &[][..], 0),
        (2, &[("LOSAT_X_BXTASKRES", "0")][..], 1),
        (2, &[("LOSAT_X_BXCHUNKFLOW", "0")][..], 0),
        (8, &[("LOSAT_X_BXCHUNKFLOW", "0")][..], 0),
        (2, &[("LOSAT_X_BXSUBJFLOW", "0")][..], 0),
    ] {
        let mut env = env.to_vec();
        env.push(("LOSAT_TIMING", "1"));
        let run = blastx(&query, &args, threads, &env);
        assert!(
            run.stdout == reference,
            "threads {threads} {env:?}: report differs"
        );
        assert_eq!(
            timing(&run, "blastx_subject_flow", "loops"),
            loops,
            "threads {threads} {env:?}"
        );
        if loops > 0 {
            let grid = env.contains(&("LOSAT_X_BXTASKRES", "0"));
            let tasks = if grid { 162 } else { 171 };
            assert_eq!(timing(&run, "blastx_subject_flow", "tasks"), tasks);
        }
    }
    // The capped row runs inside the capped batch flow: the cap acted (`LOSAT_X_REACH`), which it
    // does not at 4 threads without `LOSAT_X_BXUNITCAP=2` (K = 8).
    for (cap, acted) in [(Some("2"), true), (None, false)] {
        let reach = Reach::new(&format!("blastx-subject-flow-cap-{acted}"));
        let mut env = vec![reach.var()];
        env.extend(cap.map(|k| ("LOSAT_X_BXUNITCAP", k)));
        let report = blastx(&query, &args, 4, &env).stdout;
        assert!(report == reference);
        assert_eq!(reach.sides("LOSAT_X_BXUNITCAP").0, acted);
    }
    // The flow's shadow compares every task of the three chunks across the chunks.
    let run = blastx(&query, &args, 3, &[("LOSAT_X_BXSUBJFLOWSHADOW", "1")]);
    assert!(run.stdout == reference);
    assert!(
        run.stderr
            .contains("[X_SHADOW] BXSUBJFLOW tasks_compared=171 (subject results identical)"),
        "{}",
        run.stderr
    );
    // Chunks without a valid context (all N): the loop gives them `chunk_start` only, in the flow
    // across chunks as in the serial loop (one thread) and the chunk waves. 10,000 letters,
    // 25,000 N, 10,000 letters: four chunks (blastx/split.rs), the third all N. The flow across
    // chunks counts the tasks of all four (228, the third chunk's skipped).
    let letters = letters(&query);
    let gapped = dir.join("gapped.fna");
    std::fs::write(
        &gapped,
        format!(
            ">gapped\n{}{}{}\n",
            &letters[..10_000],
            "N".repeat(25_000),
            &letters[10_000..20_000]
        ),
    )
    .unwrap();
    let reference = blastx(&gapped, &args, 1, &[]).stdout;
    for (threads, env, loops, tasks) in [
        (2, &[][..], 1, 228),
        (8, &[][..], 1, 228),
        (2, &[("LOSAT_X_BXCHUNKFLOW", "0")][..], 0, 0),
    ] {
        let mut env = env.to_vec();
        env.push(("LOSAT_TIMING", "1"));
        let run = blastx(&gapped, &args, threads, &env);
        assert!(
            run.stdout == reference,
            "N stretch, threads {threads} {env:?}: report differs"
        );
        assert_eq!(
            timing(&run, "blastx_subject_flow", "loops"),
            loops,
            "N stretch, threads {threads} {env:?}"
        );
        assert_eq!(
            timing(&run, "blastx_subject_flow", "tasks"),
            tasks,
            "N stretch, threads {threads} {env:?}"
        );
    }
    // A `-subject` file takes the same rule.
    let args = ["-subject", set.to_str().unwrap(), "-outfmt", "6"];
    let reference = blastx(&query, &args, 1, &[]).stdout;
    for (threads, loops) in [(4, 1), (16, 0)] {
        let run = blastx(&query, &args, threads, &[("LOSAT_TIMING", "1")]);
        assert!(
            run.stdout == reference,
            "-subject threads {threads}: report differs"
        );
        assert_eq!(timing(&run, "blastx_subject_flow", "loops"), loops);
    }
    // Fewer than 2,048 subjects: side by side.
    std::fs::create_dir_all(dir.join("few")).unwrap();
    let (query, _, db) = inputs_of(&dir.join("few"), 30_000, 1);
    let run = blastx(
        &query,
        &["-db", db.as_str(), "-outfmt", "6"],
        2,
        &[("LOSAT_TIMING", "1")],
    );
    assert_eq!(timing(&run, "blastx_subject_flow", "loops"), 0);
}

// Item M8-FIX-DPPX7 of line RG-X: the flow across chunks builds each chunk's lookup table when the
// loop's thread reaches the chunk, its parts taken by the helpers that wait for the chunk's setup
// (a build board, `x_clut_par.rs`). Six chunks at 2 to 16 threads and inside the capped batch flow
// (helpers that leave once every task is claimed), with the default word size (3: the standard
// table, its partitioned passes) and with `-word_size 5` (the compressed table: the bucket fill in
// parts, and with LOSAT_X_BPFFILL=0 the count-and-fill builder in parts), give the one-thread
// report of the same arguments and take one flow across the chunks, each search within a time
// bound, so that a deadlock fails the test instead of hanging it. Every chunk's setup posts on the
// board the pass of its contexts' Karlin blocks and the passes of its table's build in parts
// (`board=` of the flow's LOSAT_TIMING line: at least 12 for the 6 chunks, one Karlin pass and one
// or more build passes per chunk, so that the later chunks' tables built in one part or off the
// board fail it, as the Karlin passes alone would meet a bound of 6; each chunk is about 20,000
// letters, below `X_U16_LETTERS`: the compressed table's `u16` offsets); with
// LOSAT_X_BXBUILDPAR=0 (one part, the Karlin blocks on the loop's thread) none is posted.
#[test]
fn every_chunk_of_the_flow_builds_its_table_on_the_flows_threads() {
    let dir = scratch("blastx-subject-flow-board");
    // 60,000 letters: six query chunks (blastx/split.rs); 5,133 subjects (the 1,711 proteins three
    // times), enough for the chunks to run one after another at 16 threads (256 per thread).
    let (query, _, db) = inputs_of(&dir, 60_000, 3);
    let args = ["-db", db.as_str(), "-outfmt", "6"];
    let bounded = |threads: u32, words: &[&str], env: &[(&str, &str)]| -> Run {
        let (out, err) = (dir.join("out.txt"), dir.join("err.txt"));
        let mut child = losat()
            .arg("blastx")
            .query(&query)
            .args(args)
            .args(words)
            .threads(threads)
            .vars(env)
            .stdout(std::fs::File::create(&out).unwrap())
            .stderr(std::fs::File::create(&err).unwrap())
            .spawn()
            .expect("run LOSAT");
        let deadline = std::time::Instant::now() + std::time::Duration::from_secs(300);
        let status = loop {
            if let Some(status) = child.try_wait().unwrap() {
                break status;
            }
            if std::time::Instant::now() > deadline {
                let _ = child.kill();
                let _ = child.wait();
                panic!("threads {threads} {words:?} {env:?}: no end within 300 s (a deadlock?)");
            }
            std::thread::sleep(std::time::Duration::from_millis(100));
        };
        let stderr = std::fs::read_to_string(&err).unwrap();
        assert!(
            status.success(),
            "threads {threads} {words:?} {env:?}: {stderr}"
        );
        Run {
            code: status.code(),
            stdout: std::fs::read(&out).unwrap(),
            stderr,
        }
    };
    // The compressed table (`-word_size` above 4, blastx/args.rs).
    let word5: &[&str] = &["-word_size", "5"];
    let reference = bounded(1, &[], &[]).stdout;
    let reference5 = bounded(1, word5, &[]).stdout;
    for (words, reference) in [(&[][..], &reference), (word5, &reference5)] {
        assert!(
            reference.iter().filter(|&&b| b == b'\n').count() > 20,
            "{words:?}: too few hits to test"
        );
    }
    for (threads, words, env) in [
        (2, &[][..], &[][..]),
        (3, &[][..], &[][..]),
        (4, &[][..], &[][..]),
        (8, &[][..], &[][..]),
        (16, &[][..], &[][..]),
        (4, &[][..], &[("LOSAT_X_BXUNITCAP", "2")][..]),
        (4, word5, &[][..]),
        (4, word5, &[("LOSAT_X_BPFFILL", "0")][..]),
        (4, &[][..], &[("LOSAT_X_BXBUILDPAR", "0")][..]),
    ] {
        let reference = if words.is_empty() {
            &reference
        } else {
            &reference5
        };
        let one_part = env.contains(&("LOSAT_X_BXBUILDPAR", "0"));
        let mut env = env.to_vec();
        env.push(("LOSAT_TIMING", "1"));
        let run = bounded(threads, words, &env);
        assert!(
            run.stdout == *reference,
            "threads {threads} {words:?} {env:?}: report differs"
        );
        assert_eq!(
            timing(&run, "blastx_subject_flow", "loops"),
            1,
            "threads {threads} {words:?} {env:?}"
        );
        let passes = timing(&run, "blastx_subject_flow", "board");
        if one_part {
            assert_eq!(
                passes, 0,
                "threads {threads} {words:?} {env:?}: a pass on the board"
            );
        } else {
            assert!(
                passes >= 12,
                "threads {threads} {words:?} {env:?}: {passes} passes on the board for 6 chunks \
                 (one Karlin pass and at least one build pass per chunk)"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-173
// The frozen NCBI rows `db.pmask.bx.hard.ov_m1.*` (`tests/db_search_manifest/blastx.pmask.tsv`,
// two-hit and one-hit; review 4 of M4b-3b, L1). NCBI's one thread moves the diagonal offset by
// each subject's length and the window. In `ov_m1` the 64th subject, P (no masks), is one that
// NCBI's one-thread search starts on a new table below the entries that no sequence wrote, and the
// first subject of each later group of 64 is a copy of a subject with rows. With two threads or
// more the waves (`LOSAT_X_BXSUBJFLOW=0`) and the grid of 64 (`LOSAT_X_BXTASKRES=0`) give the worker
// that searched P one of those copies next, on P's table: the copy has NCBI's rows only where P's
// search leaves the offset past those entries (`DiagonalWalk::plain` and its end move), and the rows
// of one to four copies were lost before that. LOSAT_TIMING shows which loop ran.
#[test]
fn the_subject_after_a_sequence_on_a_new_table_has_ncbis_rows_in_waves_and_the_grid() {
    let manifest =
        std::fs::read_to_string(test_file("db_search_manifest/blastx.pmask.tsv")).unwrap();
    let mut lines = manifest.lines().filter(|line| !line.starts_with('#'));
    let columns: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let column = |name: &str| columns.iter().position(|c| *c == name).unwrap();
    let frozen = fixture("db_search");
    let mut rows = 0;
    for line in lines {
        let cells: Vec<&str> = line.split('\t').collect();
        let row = cells[column("row_id")];
        if !row.starts_with("db.pmask.bx.hard.ov_m1.") {
            continue;
        }
        let expected_out =
            expected_losat_bytes(std::fs::read(frozen.join(format!("{row}.out"))).unwrap());
        let expected_err = std::fs::read_to_string(frozen.join(format!("{row}.err")))
            .unwrap_or_default()
            .in_losat_words();
        let mut args: Vec<&str> = cells[column("extra_args")].split_whitespace().collect();
        assert!(
            args.iter().all(|arg| !arg.contains('=')),
            "{row}: a row without variables"
        );
        args.extend([
            "-db",
            cells[column("db")],
            "-outfmt",
            cells[column("outfmt")],
        ]);
        let query = Path::new(cells[column("query")]);
        for threads in [2, 4] {
            for switch in ["LOSAT_X_BXSUBJFLOW", "LOSAT_X_BXTASKRES"] {
                let what = format!("{row} threads {threads} {switch}=0");
                let env = [(switch, "0"), ("LOSAT_TIMING", "1")];
                let run = frozen_row_blastx(query, &args, threads, &env);
                assert_eq!(
                    run.code.map(|code| code.to_string()).as_deref(),
                    Some(cells[column("rc")]),
                    "{what}: {}",
                    run.stderr
                );
                assert!(
                    run.stdout == expected_out,
                    "{what}: the bytes of NCBI differ"
                );
                if switch == "LOSAT_X_BXSUBJFLOW" {
                    assert_eq!(timing(&run, "blastx_subject_flow", "loops"), 0, "{what}");
                    assert!(
                        timing(&run, "blastx_subject_waves", "waves") > 0,
                        "{what}: the waves did not run"
                    );
                } else {
                    // The grid of 64: the 600 subjects in 10 tasks.
                    assert_eq!(timing(&run, "blastx_subject_flow", "loops"), 1, "{what}");
                    assert_eq!(timing(&run, "blastx_subject_flow", "tasks"), 10, "{what}");
                }
                let stderr: String = run
                    .stderr
                    .split_inclusive('\n')
                    .filter(|line| !line.starts_with("[TIMING]"))
                    .collect();
                assert_eq!(stderr, expected_err, "{what}: standard error differs");
            }
        }
        rows += 1;
    }
    assert_eq!(rows, 2);
}

/// A frozen row's search from `LOSAT/` (the manifest's paths are relative to it) in the
/// environment of `db_search_fixtures.py check`: HOME an empty directory; then `env`.
fn frozen_row_blastx(query: &Path, args: &[&str], threads: u32, env: &[(&str, &str)]) -> Run {
    let mut command = losat();
    let home = unique_dir("losat-blastx-subject-flow-home");
    command.current_dir(crate_dir());
    empty_home(&mut command, home.path());
    command
        .arg("blastx")
        .query(query)
        .args(args)
        .threads(threads)
        .vars(env)
        .run()
}
