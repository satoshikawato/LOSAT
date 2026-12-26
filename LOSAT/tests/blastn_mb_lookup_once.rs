//! The read-once pool fill of the megablast lookup table (`LOSAT_X_MBLUTONCE`,
//! `src/algorithm/blastn/x_mb_lookup_once.rs`) on whole searches.
//!
//! The switch is in the strict set since 2026-10-18 (on unless it is `0`). Where PAIRPAR (which has
//! no variable) fills the contiguous megablast table on a pool of two threads or more it chooses
//! between two LOSAT code paths with the same tables: each worker reads every word
//! (`x_mb_lookup_par.rs`), or each position is read once and each word applied by the owner of its
//! cell. So the property under test is that the report does not depend on it, and that the
//! read-once fill really runs where the switch says: with `LOSAT_TIMING`, `[TIMING]
//! x_mb_lookup_build` counts `once=` builds equal to its `parallel=` builds (more than
//! 0) at 4 threads with the switch, with `[TIMING] x_mb_lookup_once` giving as many fills, and so
//! without the variable (the default); 0 with `LOSAT_X_MBLUTONCE=0` and at one thread (no pool).
//! That the bytes equal NCBI's is the business of the blastn fixtures.
//!
//! The prefault round of the read-once fill (`LOSAT_X_MBLUTPREFAULT`, in the strict set since
//! 2026-10-19) touches every page of each 2 MiB region (512 pages) of the table that the fill
//! writes in full and, in the other regions (after the advice to keep them off huge pages where
//! glibc maps the table), the pages it writes: here megablast of LC738868 (306 kb, a table of 4^12
//! cells on 16,384 pages, 16,385 where the table starts inside a page; the query's words leave a
//! few pages unwritten, so some regions are written in part and the marks take every chunk) at 8
//! and 2 threads, counted by `prefault_rounds=` / `prefault_touches=` of `[TIMING]
//! x_mb_lookup_once`: a round in every fill, and nearly every page of the table touched, more than
//! the whole regions written in full hold (17 of them, 8,704 pages of the 3-byte table on the
//! workstation); none with `LOSAT_X_MBLUTPREFAULT=0`; the report is the same either way. With
//! `LOSAT_X_MB24` (the strict set, since 2026-10-26) the table's cells have 3 bytes: 12,289 pages
//! (12,290 where it starts inside a page); `LOSAT_X_MB24=0` gives the 4-byte table.
//!
//! The round's advice (`prefault_advised=`, the 2 MiB regions advised against huge pages) goes to
//! every fresh table: a query of 300 kb of one 60 bp unit writes far fewer than half of the pages
//! of every region, so its table is advised, whether or not another batch follows. The batch loop's
//! keep (`LOSAT_X_MBLUTKEEP`) then gives that table to a later build of fewer cells and frees it
//! for a build of as many, whose fresh table gets the round (`[TIMING] x_mb_lut_keep`). The count
//! is of the regions LOSAT asks for, whatever the host's huge page mode, and 0 where the allocator
//! is not 64-bit glibc's.
//!
//! The fill as one broadcast (`LOSAT_X_MBONCEBAR`, in the strict set: on unless it is `0`) runs the
//! read-once fill's phases as one `rayon::broadcast` whose threads pass a barrier between phases,
//! instead of one `rayon::scope` per phase and chunk: the same jobs in the same order. The report
//! is the same with it, with `=0` and at 1, 2 and 4 threads, megablast and blastn (chunks in
//! reverse); `LOSAT_X_REACH` shows the broadcast ran at 2 and 4 threads by default and that the
//! reference side (the loop) ran at one thread.

use std::path::{Path, PathBuf};
use std::process::Command;

mod reach_support;
mod temp_support;
use temp_support::{worker_log_if_unset, TempFile};

const SWITCH: (&str, &str) = ("LOSAT_X_MBLUTONCE", "1");
const OFF: (&str, &str) = ("LOSAT_X_MBLUTONCE", "0");
const TIMING: (&str, &str) = ("LOSAT_TIMING", "1");
const PREFAULT_OFF: (&str, &str) = ("LOSAT_X_MBLUTPREFAULT", "0");
const MB24_OFF: (&str, &str) = ("LOSAT_X_MB24", "0");
const BAR_OFF: (&str, &str) = ("LOSAT_X_MBONCEBAR", "0");

fn fasta(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

/// One search, `-outfmt 6` on standard output, with the given variables as its only `LOSAT_*`
/// variables. `LOSAT_BLASTX_WORKER_LOG` stays, or is set to a file of this test when the
/// environment has none: a binary built with the `blastx-worker-probe` feature (`cargo test
/// --all-features`, as in CI) needs that file name as soon as a search has more than one thread,
/// and it selects nothing. Returns the report and the standard error.
fn blastn(
    task: &str,
    query: &str,
    subject: &str,
    threads: u32,
    switches: &[(&str, &str)],
) -> (Vec<u8>, String, Option<TempFile>) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if (text.starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG")
            || matches!(&*text, "BATCH_SIZE" | "CHUNK_SIZE" | "OVERLAP_CHUNK_SIZE")
        {
            command.env_remove(name);
        }
    }
    let log = worker_log_if_unset(&mut command, "blastn_mb_lookup_once_worker");
    // LOSAT_X_BNCSRPACK lays out every contiguous table of 4^8 to 4^11 cells as CSR, with no
    // chains to fill: `-task blastn`'s tables keep the chains these tests are about with it off.
    command.env("LOSAT_X_BNCSRPACK", "0");
    let output = command
        .arg("blastn")
        .args(["-task", task])
        .arg("-query")
        .arg(fasta(query))
        .arg("-subject")
        .arg(fasta(subject))
        .args(["-outfmt", "6"])
        .args(["-num_threads", &threads.to_string()])
        .envs(switches.iter().copied())
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(
        output.status.success(),
        "{task} {switches:?} threads {threads}: {stderr}"
    );
    (output.stdout, stderr, log)
}

/// The value of `name` (`name=VALUE`) in the line of `stderr` that starts with `prefix`.
fn field(stderr: &str, prefix: &str, name: &str) -> u64 {
    let line = stderr
        .lines()
        .find(|line| line.starts_with(prefix))
        .unwrap_or_else(|| panic!("no {prefix} line:\n{stderr}"));
    line.split(|c: char| c.is_whitespace() || c == '(' || c == ')')
        .find_map(|word| word.strip_prefix(name))
        .and_then(|value| value.parse().ok())
        .unwrap_or_else(|| panic!("no {name} in: {line}"))
}

const BUILD: &str = "[TIMING] x_mb_lookup_build: ";
const ONCE: &str = "[TIMING] x_mb_lookup_once: ";

/// For one search: the same report with the switch off, with it, by default, with
/// `LOSAT_TIMING`, and at one thread; the read-once fill counted where
/// it ran.
fn check(task: &str, query: &str, subject: &str) {
    let (reference, stderr, _log) = blastn(task, query, subject, 4, &[OFF]);
    assert!(!reference.is_empty(), "{task}: no hits");
    assert_eq!(stderr, "", "{task}");
    for switches in [&[SWITCH][..], &[]] {
        let (report, stderr, _log) = blastn(task, query, subject, 4, switches);
        assert!(
            report == reference,
            "{task} {switches:?}: the report differs"
        );
        assert_eq!(stderr, "", "{task} {switches:?}: the switch writes nothing");
    }

    // With the switch off: the fill of `x_mb_lookup_par` makes every pool build.
    let (report, stderr, _log) = blastn(task, query, subject, 4, &[OFF, TIMING]);
    assert!(report == reference, "{task}");
    let parallel = field(&stderr, BUILD, "parallel=");
    assert!(parallel > 0, "{task}: no table on the pool:\n{stderr}");
    assert_eq!(field(&stderr, BUILD, "once="), 0, "{task}: {stderr}");
    assert!(!stderr.contains(ONCE), "{task}: {stderr}");

    for switches in [&[SWITCH, TIMING][..], &[TIMING]] {
        let (report, stderr, _log) = blastn(task, query, subject, 4, switches);
        assert!(report == reference, "{task} {switches:?}");
        assert_eq!(field(&stderr, BUILD, "parallel="), parallel, "{task}");
        assert_eq!(
            field(&stderr, BUILD, "once="),
            parallel,
            "{task} {switches:?}: every table on the pool read once:\n{stderr}"
        );
        assert_eq!(field(&stderr, ONCE, "fills="), parallel, "{task}: {stderr}");
        assert!(
            field(&stderr, ONCE, "chunks=") >= parallel,
            "{task}: {stderr}"
        );
    }

    let (report, stderr, _log) = blastn(task, query, subject, 1, &[SWITCH, TIMING]);
    assert!(report == reference, "{task} at one thread");
    assert_eq!(field(&stderr, BUILD, "parallel="), 0, "{task}: {stderr}");
    assert_eq!(field(&stderr, BUILD, "once="), 0, "{task}: {stderr}");
    assert!(!stderr.contains(ONCE), "{task}: {stderr}");
}

#[test]
fn megablast_gives_the_same_report_and_reads_its_table_once() {
    check("megablast", "LC738868.fasta", "LC738868.fasta");
}

#[test]
fn blastn_gives_the_same_report_and_reads_its_table_once() {
    check("blastn", "LC738868.fasta", "LC738869.fasta");
}

#[test]
fn megablast_prefaults_the_pages_the_fill_writes() {
    let (task, query) = ("megablast", "LC738868.fasta");
    let (reference, _, _log) = blastn(task, query, query, 8, &[OFF]);
    assert!(!reference.is_empty());
    let (report, stderr, _log) = blastn(task, query, query, 8, &[TIMING]);
    assert!(report == reference, "the report differs with the round");
    let fills = field(&stderr, ONCE, "fills=");
    assert!(fills > 0, "{stderr}");
    assert_eq!(field(&stderr, ONCE, "prefault_rounds="), fills, "{stderr}");
    let touches = field(&stderr, ONCE, "prefault_touches=");
    assert!(
        touches > 12_000 && touches <= 12_290,
        "nearly every page of the 4^12 table of 3-byte cells: {stderr}"
    );
    let (report, stderr, _log) = blastn(task, query, query, 8, &[MB24_OFF, TIMING]);
    assert!(report == reference, "the report differs with 4-byte cells");
    assert_eq!(field(&stderr, ONCE, "prefault_rounds="), fills, "{stderr}");
    let touches = field(&stderr, ONCE, "prefault_touches=");
    assert!(
        touches > 16_000 && touches <= 16_385,
        "nearly every page of the 4^12 table of 4-byte cells: {stderr}"
    );
    let (report, stderr, _log) = blastn(task, query, query, 8, &[PREFAULT_OFF, TIMING]);
    assert!(report == reference, "the report differs without the round");
    assert_eq!(field(&stderr, ONCE, "fills="), fills, "{stderr}");
    assert_eq!(field(&stderr, ONCE, "prefault_rounds="), 0, "{stderr}");
    assert_eq!(field(&stderr, ONCE, "prefault_touches="), 0, "{stderr}");
    // 2 threads: chunks of 65,536 positions; the marks of the later chunks take the pages the
    // first leaves unmarked, so the round again touches nearly every page of the table.
    let (report, stderr, _log) = blastn(task, query, query, 2, &[TIMING]);
    assert!(report == reference, "the report differs at 2 threads");
    let fills = field(&stderr, ONCE, "fills=");
    assert!(fills > 0, "{stderr}");
    assert_eq!(field(&stderr, ONCE, "prefault_rounds="), fills, "{stderr}");
    let touches = field(&stderr, ONCE, "prefault_touches=");
    assert!(
        touches > 12_000 && touches <= 12_290,
        "nearly every page of the 4^12 table of 3-byte cells at 2 threads: {stderr}"
    );
}

// The advice of the prefault round and the batch loop's keep (`Kept::serves` in
// `x_mb_lut_keep.rs`). The records: `repeat`, 5,000 copies of one 60 bp unit and then 300 letters
// of LC738868 (one alignment, so the reports are not empty): the unit has at most 120 distinct
// words on both strands and the 300 letters 578, so they mark a few hundred of the 12,289 pages of
// the 4^12 table (1,396 at most), scattered over its 24 regions or more where half a region is 256,
// and its regions are advised; `genome`, LC738868, which writes nearly every page of a table of
// 4^12 cells, so none is advised; `piece`, 100 kb of LC738869, a table of 4^11 cells (chains, or by
// default a packed CSR, `LOSAT_X_BNCSRPACK`: its `offsets` take the kept table and go back advised
// too). Each record is a batch of its own (`BATCH_SIZE=4000`; a batch holds whole records). The
// repeat's table is advised alone and before another batch; the piece's build takes it, and the
// genome's, of as many cells, finds it freed (also after the piece gave it back) and runs the round
// on a fresh one; the genome's table, not advised, serves the repeat's build. Without the advice
// (`LOSAT_X_MBLUTPREFAULT=0`, or another allocator than 64-bit glibc's) every build after the first
// is on the kept table, and with `LOSAT_X_MBLUTKEEP=0` none is. The report is the same with the
// round and without it.
#[test]
fn megablast_advises_every_fresh_table_and_frees_an_advised_one_for_a_full_build() {
    const UNIT: &str = "GATTCAGCCATGCTAACGTGGACTTACGCATAGGTCCTGAATCGCTGTACCAAGTGCTCG";
    const BATCH: (&str, &str) = ("BATCH_SIZE", "4000");
    const KEEP_OFF: (&str, &str) = ("LOSAT_X_MBLUTKEEP", "0");
    const PACK_ON: (&str, &str) = ("LOSAT_X_BNCSRPACK", "1");
    const KEEP: &str = "[TIMING] x_mb_lut_keep: ";
    // `utils::x_mapped::X_MAPPED_ALLOCATOR`.
    let mapped = cfg!(all(
        target_os = "linux",
        target_env = "gnu",
        target_pointer_width = "64"
    ));
    let subject = "LC738868.fasta";
    let letters = |name: &str| -> String {
        std::fs::read_to_string(fasta(name))
            .expect("read a genome")
            .lines()
            .filter(|line| !line.starts_with('>'))
            .collect()
    };
    let genome = letters(subject);
    let repeat = UNIT.repeat(5_000) + &genome[150_000..150_300];
    let piece = letters("LC738869.fasta")[..100_000].to_string();
    let (repeat, genome, piece) = (repeat.as_str(), genome.as_str(), piece.as_str());
    // The records, the variables, the fresh tables where the round advises, and whether it advises
    // the repeat's.
    for (records, switches, fresh, advised) in [
        (&[repeat][..], &[][..], 1u64, true),
        (&[repeat][..], &[BATCH][..], 1, true),
        (&[repeat, piece][..], &[BATCH][..], 1, true),
        (&[repeat, genome][..], &[BATCH][..], 2, true),
        (&[repeat, piece, genome][..], &[BATCH][..], 2, true),
        (&[repeat, piece, genome][..], &[BATCH, PACK_ON][..], 2, true),
        (&[genome, repeat][..], &[BATCH][..], 1, false),
        (&[repeat, genome][..], &[BATCH, KEEP_OFF][..], 2, true),
    ] {
        // The piece's build, laid out as packed CSR, and the others, each with a hashtable.
        let packed = u64::from(switches.contains(&PACK_ON));
        let builds = records.len() as u64 - packed;
        let keeps = !switches.contains(&KEEP_OFF);
        let what = format!("{} records {switches:?} fresh {fresh}", records.len());
        let file = TempFile::new("blastn_mb_lookup_once_repeat", "query.fasta");
        let text: String = (records.iter().enumerate())
            .map(|(i, letters)| format!(">record{i}\n{letters}\n"))
            .collect();
        std::fs::write(&*file, text).expect("write the query");
        let query = file.to_str().expect("a UTF-8 path");
        // The builds of a hashtable, all by the read-once fill, and of them the fresh ones; the
        // packed build is on the kept table.
        let check_tables = |stderr: &str, fresh: u64| {
            assert_eq!(field(stderr, ONCE, "fills="), builds, "{what}: {stderr}");
            if keeps {
                assert_eq!(field(stderr, KEEP, "fresh="), fresh, "{what}: {stderr}");
                let kept = field(stderr, KEEP, "kept=");
                assert_eq!(kept, builds - fresh, "{what}: {stderr}");
                assert_eq!(field(stderr, KEEP, "csr="), packed, "{what}: {stderr}");
            } else {
                assert!(!stderr.contains(KEEP), "{what}: {stderr}");
            }
        };
        let unadvised = if keeps { 1 } else { builds };
        let off = [switches, &[PREFAULT_OFF, TIMING]].concat();
        let (reference, stderr, _log) = blastn("megablast", query, subject, 4, &off);
        assert!(!reference.is_empty(), "{what}: no hits");
        check_tables(&stderr, unadvised);
        let timed = [switches, &[TIMING]].concat();
        let (report, stderr, _log) = blastn("megablast", query, subject, 4, &timed);
        assert!(report == reference, "{what}: the report differs");
        let fresh = if mapped { fresh } else { unadvised };
        check_tables(&stderr, fresh);
        // The round runs on every fresh table (each of 4^12 cells) and on no kept one.
        let rounds = field(&stderr, ONCE, "prefault_rounds=");
        assert_eq!(rounds, fresh, "{what}: {stderr}");
        let regions = field(&stderr, ONCE, "prefault_advised=");
        if advised && mapped {
            // At most the regions a table of 12,290 pages reaches into.
            assert!(regions > 0 && regions <= 26, "{what}: {stderr}");
        } else {
            assert_eq!(regions, 0, "{what}: {stderr}");
        }
    }
}

/// LOSAT_X_MBONCEBAR for one search: the report of `=0` at 4 threads, the same by default and with
/// `=0` at 1, 2 and 4 threads; the broadcast's side reached by default at 2 and 4 threads, only the
/// reference side at one thread; the switch writes nothing on standard error.
fn check_broadcast(task: &str, query: &str, subject: &str) {
    let (reference, stderr, _log) = blastn(task, query, subject, 4, &[BAR_OFF]);
    assert!(!reference.is_empty(), "{task}: no hits");
    assert_eq!(stderr, "", "{task}");
    for threads in [1u32, 2, 4] {
        let (report, stderr, _log) = blastn(task, query, subject, threads, &[BAR_OFF]);
        assert!(
            report == reference,
            "{task} =0 threads {threads}: the report differs"
        );
        assert_eq!(stderr, "", "{task} =0 threads {threads}");
        let reach = reach_support::Reach::new("mboncebar");
        let (report, stderr, _log) = blastn(task, query, subject, threads, &[reach.var()]);
        assert!(
            report == reference,
            "{task} threads {threads}: the report differs"
        );
        assert_eq!(
            stderr, "",
            "{task} threads {threads}: the switch writes nothing"
        );
        let (new, old) = reach.sides("LOSAT_X_MBONCEBAR");
        if threads == 1 {
            assert!(
                !new && old,
                "{task}: one thread runs the loop ({new}, {old})"
            );
        } else {
            assert!(new, "{task} threads {threads}: the broadcast did not run");
        }
    }
}

#[test]
fn megablast_gives_the_same_report_with_the_fill_as_one_broadcast() {
    check_broadcast("megablast", "LC738868.fasta", "LC738868.fasta");
}

#[test]
fn blastn_gives_the_same_report_with_the_fill_as_one_broadcast() {
    check_broadcast("blastn", "LC738868.fasta", "LC738869.fasta");
}
