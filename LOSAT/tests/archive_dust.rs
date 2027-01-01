//! The DUST masks of the BLAST archive (outfmt 11, each query's `LCaseMask`) that the search of the
//! query's batch made (`LOSAT_X_ARCHDUST`, `src/algorithm/blastn/coordination.rs` `query_masks`,
//! `src/algorithm/blastn/archive.rs` `search_masks_serve`, `dust_again`, `DustMasks`).
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): it is on unless `LOSAT_X_ARCHDUST` is
//! `0`, which runs DUST again on every query when the reports are written (WindowMasker with
//! `-window_masker_db`). It acts on every BLASTN run that writes the archive, so each run below
//! takes its new path. The property under test is that the archive, the messages and the exit
//! status do not depend on the switch. BLASTN with `-subject`, queries with DUST's runs (in upper
//! and lower case), lower-case runs inside, across and outside them, ambiguity codes, a query all in
//! lower case, a query of one letter and a query that holds a repeat of `-filtering_db`: as they
//! are, with `-lcase_masking` (whose lower case joins the search's masks), `-strand minus`,
//! `-query_loc`, `-dust no` and other DUST parameters, several batches (`BATCH_SIZE`; with
//! `-soft_masking false` a batch whose only query has no valid context), a batch split into query
//! chunks (`CHUNK_SIZE`), two threads, `-soft_masking false`, `-ungapped`, `-window_masker_db` and
//! `-filtering_db` (whose repeat hits join the masks, also of the `-query_loc` parts and of several
//! batches); and `-parse_deflines -lcase_masking` with a query id that repeats an earlier record's
//! (whose search reads the earlier record's letters, so its DUST masks are made again,
//! `RecordSource::own_runs`). The batch cases run three ways: the archive written to standard
//! output and to `-out`, which both stream the reports batch by batch (`x_rpt_stream`: the command
//! line streams, `-out` included), and to `-out` with `LOSAT_X_RPTSTREAM=0`, which writes the
//! reports of every query after the batch loop (the run-wide path that the library's file sinks,
//! the Web adapter, two or more formats and `-verbose` take). These runs can show only that the
//! bytes are the same: with `-lcase_masking` the archive joins the record's lower case to the
//! DUST masks, so it may hide which masks it read. That the search's masks give the archive the
//! masks that DUST made again gives, query by query, are the unit tests of `archive_tests.rs`
//! (`the_search_masks_give_the_archive_masks_*`,
//! `the_archive_reads_the_search_masks_where_they_serve_and_dust_made_again_elsewhere`); that the
//! archive's bytes equal NCBI's is the business of the outfmt 11 fixtures. With the `xstats`
//! feature (`cargo test --all-features`) the `[X_STATS] ARCHDUST queries=N again=M` line shows
//! that the default took the search's masks (N > 0, and M > 0 only for the repeated id, whose DUST
//! masks the reports made again) and that `=0` did not (no line).

use std::ops::Range;
use std::path::Path;

use crate::support::nucl::random_bases;
use crate::support::{argument, losat, scratch, test_file, write_fasta, LosatCommand, Run};

const OFF: (&str, &str) = ("LOSAT_X_ARCHDUST", "0");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");
/// The reports of every query after the batch loop, not batch by batch (`x_rpt_stream`).
const RUN_WIDE: (&str, &str) = ("LOSAT_X_RPTSTREAM", "0");

/// Variables of a run (name, value).
type Env = [(&'static str, &'static str)];

fn repeat(unit: &[u8], length: usize) -> Vec<u8> {
    unit.iter().copied().cycle().take(length).collect()
}

fn lower(mut letters: Vec<u8>, ranges: &[Range<usize>]) -> Vec<u8> {
    for range in ranges {
        letters[range.clone()].make_ascii_lowercase();
    }
    letters
}

/// One `blastn -outfmt 11` run with `args` and the variables `env`. With `out`, the run's
/// `stdout` is that file's bytes (standard output must then be empty).
fn blastn(args: &[&str], env: &[(&str, &str)], out: Option<&Path>) -> Run {
    let mut command = losat();
    command
        .arg("blastn")
        .args(args)
        .args(["-outfmt", "11"])
        .vars(env);
    if let Some(out) = out {
        let _ = std::fs::remove_file(out);
        command.arg("-out").arg(out);
    }
    let mut run = command.run();
    if let Some(out) = out {
        assert!(run.stdout.is_empty(), "{args:?}: output beside -out");
        run.stdout = std::fs::read(out).unwrap_or_default();
    }
    run
}

/// The counts of the `[X_STATS] ARCHDUST queries=N again=M` line of `stderr`; `None` when it has
/// none.
fn archdust_counts(stderr: &str) -> Option<(u64, u64)> {
    stderr.lines().find_map(|line| {
        let counts = line.strip_prefix("[X_STATS] ARCHDUST queries=")?;
        let (queries, again) = counts.split_once(" again=")?;
        Some((queries.parse().ok()?, again.parse().ok()?))
    })
}

#[test]
fn the_archive_does_not_depend_on_the_switch() {
    let dir = scratch("losat-archdust");
    // The repeat of `-filtering_db`'s `rep`: the first 150 letters of `fdb_q.fna`
    // (`blastdbcheck_fixtures.rs`, `nonasc_filtering_db_repeat_search_runs_one_thread`).
    let fdb = test_file("fixtures/blastdbcheck/nonasc_xprog");
    let fdb_query = std::fs::read(fdb.join("fdb_q.fna")).expect("read fdb_q.fna");
    let in_repeat: Vec<u8> = fdb_query
        .split(|&byte| byte == b'\n')
        .skip(1)
        .flatten()
        .copied()
        .take(150)
        .collect();
    assert_eq!(in_repeat.len(), 150);
    let queries: Vec<(&str, Vec<u8>)> = vec![
        (
            "dust",
            [random_bases(1, 60), repeat(b"CA", 80), random_bases(2, 60)].concat(),
        ),
        (
            "lower",
            lower(
                [random_bases(3, 50), repeat(b"A", 70), random_bases(4, 50)].concat(),
                &[60..90],
            ),
        ),
        (
            "gat",
            lower(
                [random_bases(5, 40), repeat(b"GAT", 90), random_bases(6, 40)].concat(),
                &[0..20, 120..170],
            ),
        ),
        ("plain", lower(random_bases(7, 200), &[10..40])),
        (
            "ambiguous",
            [
                random_bases(8, 30),
                b"NNNNRYKM".to_vec(),
                repeat(b"AC", 60),
                random_bases(9, 80),
            ]
            .concat(),
        ),
        ("all_lower", random_bases(10, 160).to_ascii_lowercase()),
        (
            "repeat",
            lower(
                [
                    random_bases(11, 20),
                    in_repeat.clone(),
                    random_bases(12, 50),
                ]
                .concat(),
                &[0..10, 150..190],
            ),
        ),
        ("telomere", repeat(b"TTAGGG", 180)),
    ];
    let mut short = queries.clone();
    short.push(("one", b"a".to_vec()));
    short.push(("short", b"ACGTNacg".to_vec()));
    let big = lower(
        [
            random_bases(13, 3000),
            repeat(b"CA", 400),
            random_bases(14, 3000),
            repeat(b"A", 300),
            random_bases(15, 3000),
            random_bases(16, 5000),
        ]
        .concat(),
        &[100..900, 6500..7000],
    );
    // `-parse_deflines` with a repeated id (dev's RG-KB 7d shape, wux3a dust/in/mk_d2.py
    // `pdl_rep`): `q1` twice, the second with other letters and other lower case.
    let s2 = random_bases(13, 3000);
    let repeated = vec![
        ("q0 first", lower(s2[500..650].to_vec(), &[20..50])),
        (
            "q1 a",
            lower(
                [s2[..300].to_vec(), repeat(b"CA", 100)].concat(),
                &[50..80, 320..340],
            ),
        ),
        ("q1 b", lower(random_bases(14, 100), &[10..40])),
        (
            "q2 last",
            lower(
                [
                    s2[1000..1100].to_vec(),
                    repeat(b"A", 60),
                    s2[1100..1140].to_vec(),
                ]
                .concat(),
                &[90..120],
            ),
        ),
    ];
    let mut long = vec![("big", big)];
    long.extend(queries[..2].iter().cloned());
    let subjects = [
        (
            "s1",
            [
                (1..=12)
                    .map(|seed| random_bases(seed, 50))
                    .collect::<Vec<_>>(),
                vec![in_repeat],
            ]
            .concat()
            .concat(),
        ),
        (
            "s2",
            [
                random_bases(13, 3000),
                random_bases(14, 3000),
                random_bases(15, 3000),
            ]
            .concat(),
        ),
    ];
    let (query, short_query, long_query, repeated_query, subject) = (
        dir.join("q.fa"),
        dir.join("qs.fa"),
        dir.join("qbig.fa"),
        dir.join("qrep.fa"),
        dir.join("s.fa"),
    );
    write_fasta(query.clone(), &queries, 60);
    write_fasta(short_query.clone(), &short, 60);
    write_fasta(long_query.clone(), &long, 60);
    write_fasta(repeated_query.clone(), &repeated, 60);
    write_fasta(subject.clone(), &subjects, 60);
    let [query, short_query, long_query, repeated_query, subject] =
        [query, short_query, long_query, repeated_query, subject].map(|path| argument(&path));
    let (query, short_query, long_query, repeated_query, subject) = (
        query.as_str(),
        short_query.as_str(),
        long_query.as_str(),
        repeated_query.as_str(),
        subject.as_str(),
    );
    let window_masker = test_file("winmask/counts/mg1655_u9.obinary");
    let window_masker = window_masker.to_str().unwrap();
    let repeats = fdb.join("fdb/rep");
    let repeats = repeats.to_str().unwrap();
    let batches: &Env = &[("BATCH_SIZE", "150")];
    let chunks: &Env = &[("BATCH_SIZE", "1000000"), ("CHUNK_SIZE", "7000")];
    let lcase = "-lcase_masking";
    let cases: Vec<(&str, &str, Vec<&str>, &Env)> = vec![
        ("plain", query, vec![], &[]),
        ("lcase", query, vec![lcase], &[]),
        ("minus", query, vec![lcase, "-strand", "minus"], &[]),
        ("query_loc", query, vec![lcase, "-query_loc", "11-140"], &[]),
        ("dust_no", query, vec![lcase, "-dust", "no"], &[]),
        ("dust_10", query, vec![lcase, "-dust", "10 32 1"], &[]),
        ("short", short_query, vec![lcase], &[]),
        ("batches", query, vec![lcase], batches),
        (
            "batches_hard",
            query,
            vec![lcase, "-soft_masking", "false"],
            batches,
        ),
        ("chunks", long_query, vec![lcase], chunks),
        ("threads", query, vec![lcase, "-num_threads", "2"], &[]),
        (
            "soft_off",
            query,
            vec![lcase, "-soft_masking", "false"],
            &[],
        ),
        ("ungapped", query, vec![lcase, "-ungapped"], &[]),
        (
            "window_masker",
            query,
            vec!["-window_masker_db", window_masker],
            &[],
        ),
        (
            "window_masker_minus",
            query,
            vec![
                "-window_masker_db",
                window_masker,
                lcase,
                "-strand",
                "minus",
            ],
            batches,
        ),
        ("filtering_db", query, vec!["-filtering_db", repeats], &[]),
        (
            "filtering_db_ranged",
            query,
            vec!["-filtering_db", repeats, lcase, "-query_loc", "11-140"],
            &[],
        ),
        (
            "filtering_db_batches",
            query,
            vec!["-filtering_db", repeats, lcase],
            batches,
        ),
        (
            "repeated_id",
            repeated_query,
            vec![lcase, "-parse_deflines"],
            &[],
        ),
        (
            "repeated_id_batches",
            repeated_query,
            vec![lcase, "-parse_deflines"],
            &[("BATCH_SIZE", "450")],
        ),
    ];
    let out = dir.join("archive.asn");
    for (label, query, options, env) in cases {
        // The reports make DUST masks again only for a query whose letters are an earlier
        // record's (`-parse_deflines -lcase_masking`, `archive::search_masks_serve`).
        let again_expected = label.starts_with("repeated_id");
        let mut args = vec!["-query", query, "-subject", subject];
        args.extend(options);
        // (sink, run-wide): standard output; for the batch cases also `-out`, streamed and with
        // the reports after the batch loop.
        let mut sinks = vec![(None, false)];
        if !env.is_empty() {
            sinks.push((Some(out.as_path()), false));
            sinks.push((Some(out.as_path()), true));
        }
        for (sink, run_wide) in sinks {
            let env: Vec<(&str, &str)> = env
                .iter()
                .copied()
                .chain(run_wide.then_some(RUN_WIDE))
                .collect();
            let on = blastn(&args, &env, sink);
            let off_env: Vec<(&str, &str)> = env.iter().copied().chain([OFF]).collect();
            let off = blastn(&args, &off_env, sink);
            let what = format!(
                "{label} (-out: {}, LOSAT_X_RPTSTREAM=0: {run_wide})",
                sink.is_some()
            );
            assert_eq!(on.code, Some(0), "{what}: {}", on.stderr);
            let archive = on.text();
            assert!(archive.contains("LCaseMask"), "{what}: no masks");
            assert!(on == off, "{what}: the archive differs from =0's");
            if cfg!(feature = "xstats") {
                let stats_on: Vec<(&str, &str)> = env.iter().copied().chain([STATS]).collect();
                let stats_off: Vec<(&str, &str)> = off_env.iter().copied().chain([STATS]).collect();
                let (queries, again) = archdust_counts(&blastn(&args, &stats_on, sink).stderr)
                    .unwrap_or_else(|| panic!("{what}: no [X_STATS] ARCHDUST line"));
                assert!(queries > 0, "{what}: queries={queries}");
                assert_eq!(again > 0, again_expected, "{what}: again={again}");
                assert_eq!(
                    archdust_counts(&blastn(&args, &stats_off, sink).stderr),
                    None,
                    "{what}: =0 took the search's masks"
                );
            }
        }
    }
}
