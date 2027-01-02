use super::super::super::super::alignment::build_blastna_matrix;
use super::super::super::super::extension::build_nucl_score_table;
use super::super::diag_spec::{take_back, HandOver};
use super::super::{merge_prelim_hit_lists, sort_prelim_hits_by_score, HspListSplit};
use super::*;
use crate::api::held::HeldDatabases;
use crate::api::local_blast::{
    run_local_blastn, FormatObserver, FormatOutput, FormatRefusal, HspIndex, OutputSink,
    ReportOutputs,
};
use crate::api::{read_fasta, Program, QueryEnd, Role};
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::core::subject_split::{DBSEQ_CHUNK_OVERLAP, MAX_DBSEQ_LEN};
use std::sync::Mutex;

fn blastna(text: &str) -> Vec<u8> {
    text.bytes()
        .map(|letter| b"ACGT".iter().position(|&l| l == letter).unwrap() as u8)
        .collect()
}

fn packed(text: &str) -> Vec<u8> {
    blastna(text)
        .chunks(4)
        .map(|four| (0..4).fold(0, |byte, i| byte << 2 | four.get(i).copied().unwrap_or(0)))
        .collect()
}

fn context(query_offset: usize, len: usize) -> QueryContext {
    QueryContext {
        query_idx: query_offset as u32,
        frame: 1,
        query_offset: query_offset as i32,
        len,
        masks: Vec::new(),
    }
}

/// The approximate extension (score 2/-3) of a seed at `q_off` in the letters of `query`: the start
/// in the query, the start in the subject, the length and the score.
fn approx(
    query: BatchQuery<'_>,
    subject: &str,
    q_off: usize,
    s_off: usize,
    word: usize,
) -> (usize, usize, usize, i32) {
    let hit = query.extend_approx(
        &packed(subject),
        q_off,
        s_off,
        s_off + word,
        subject.len(),
        16,
        &build_nucl_score_table(2, -3),
        1000,
        &build_blastna_matrix(2, -3),
    );
    (hit.q_start, hit.s_start, hit.length, hit.score)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:286,315-316
// The approximate extension packs a sentinel's low bits as a T, so with the bounds of the whole
// table a hit near a batch's end or at a batch's start scores letters of the next or the previous
// batch (the last assertion of each case); a batch's own search has no letter there.
#[test]
fn a_hit_beside_another_batch_extends_as_in_its_own_batch() {
    // The start of the second batch, one context each.
    let (before, after) = ("ACGTACGTACGTACGT", "GACCGGTTAATTTTGGGG");
    let mut query = blastna(before);
    query.push(15);
    query.extend(blastna(after));
    let start = before.len() + 1;
    let contexts = [context(0, before.len()), context(start, after.len())];
    let batches = TableBatches::new(&contexts, &[1, 2], query.len());
    let own = |context| BatchQuery::of::<true>(&batches, &query, context);
    let alone = BatchQuery {
        letters: &blastna(after),
        start: 0,
    };
    let whole = BatchQuery {
        letters: &query,
        start: 0,
    };
    let subject = "GTACTTGACCGGTTAATTAA";
    let mut expected = approx(alone, subject, 0, 6, 8);
    expected.0 += start;
    assert_eq!(approx(own(1), subject, start, 6, 8), expected);
    assert_ne!(approx(whole, subject, start, 6, 8), expected);

    // The end of the first batch, 1 to 3 letters after the last block of four.
    for left in 1..4 {
        let first = format!("ACCGGTTAGGCA{}", &"CAT"[3 - left..]);
        let next = "TTTTGGGGCCCC";
        let mut query = blastna(&first);
        query.push(15);
        query.extend(blastna(next));
        let start = first.len() + 1;
        let contexts = [context(0, first.len()), context(start, next.len())];
        let batches = TableBatches::new(&contexts, &[1, 2], query.len());
        let own = |context| BatchQuery::of::<true>(&batches, &query, context);
        let subject = format!("{first}TTTTTTTT");
        let alone = BatchQuery {
            letters: &blastna(&first),
            start: 0,
        };
        let whole = BatchQuery {
            letters: &query,
            start: 0,
        };
        let expected = approx(alone, &subject, 0, 0, 8);
        assert_eq!(approx(own(0), &subject, 0, 0, 8), expected);
        assert_ne!(approx(whole, &subject, 0, 0, 8), expected, "{left} left");
    }
}

/// Letters of a linear congruential generator.
struct Letters(u64);

impl Letters {
    fn take(&mut self, n: usize) -> Vec<u8> {
        (0..n)
            .map(|_| {
                self.0 = self
                    .0
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                b"ACGT"[(self.0 >> 62) as usize]
            })
            .collect()
    }
}

#[derive(Default)]
struct Counts {
    tables: usize,
    batches: Vec<i32>,
}

impl FormatObserver for Counts {
    fn hsp_begin(&mut self, _format: usize, _hsp: HspIndex) {}

    fn hsp_end(&mut self, _format: usize, _hsp: HspIndex) {}

    fn batch_extensions(&mut self, extensions: i32) {
        self.batches.push(extensions);
    }

    fn batch_shape(&mut self, _shape: &super::super::BatchShape) {
        self.tables += 1;
    }
}

/// What the hand-overs of a search did with the batches whose checks did not pass, in their order
/// (`TableBatches::noted`).
#[derive(Default)]
pub(super) struct Noted(Mutex<Vec<(usize, Settled)>>);

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Settled {
    /// The second scan found the one-thread decisions.
    Stands,
    /// Searched again, with the same HSPs.
    Same,
    /// Searched again, with other HSPs.
    Changed,
}

impl Noted {
    /// `alone` was searched again: `again` are its HSPs now, `hits` all batches' before; `None` when
    /// its second scan passed.
    pub(super) fn settled(
        &self,
        batches: &TableBatches,
        alone: usize,
        hits: &[PrelimHit],
        again: Option<&[PrelimHit]>,
    ) {
        let settled = match again {
            None => Settled::Stands,
            Some(again) => {
                let own = hits
                    .iter()
                    .map(place)
                    .filter(|hit| batches.of(hit.0) == alone);
                if own.eq(again.iter().map(place)) {
                    Settled::Same
                } else {
                    Settled::Changed
                }
            }
        };
        self.0.lock().unwrap().push((alone, settled));
    }
}

/// An HSP's context, segment, score and gapped start.
fn place(hit: &PrelimHit) -> (usize, [i32; 2], [usize; 2], i32, (i32, usize)) {
    (
        hit.context_idx as usize,
        [hit.prelim_qs, hit.prelim_qe],
        [hit.prelim_ss, hit.prelim_se],
        hit.prelim_score,
        (hit.seed_qs, hit.seed_ss),
    )
}

fn fasta(records: &[(String, &[u8])]) -> Vec<u8> {
    records
        .iter()
        .flat_map(|(id, letters)| [b">", id.as_bytes(), b"\n", letters, b"\n"].concat())
        .collect()
}

/// Subjects `<name>_0`, `<name>_1`, ..., as FASTA and as a database titled `name` (the tests' splits
/// find a subject of either by that id: `StageBlock::test_id`).
struct Subjects {
    fasta: Vec<u8>,
    dir: std::path::PathBuf,
}

impl Subjects {
    fn new(name: &str, subjects: &[Vec<u8>]) -> Self {
        Self::with_masks(name, subjects, &[])
    }

    /// `new`, with `masks` (first and last letter) of the first subject in the database, stored in
    /// this order as those of algorithm 11.
    fn with_masks(name: &str, subjects: &[Vec<u8>], masks: &[(usize, usize)]) -> Self {
        let records: Vec<(String, &[u8])> = subjects
            .iter()
            .enumerate()
            .map(|(i, letters)| (format!("{name}_{i}"), &letters[..]))
            .collect();
        let fasta = fasta(&records);
        let process = crate::utils::test_dir::process_id();
        let dir = crate::utils::test_dir::temp_dir().join(format!("losat_{name}_{process}"));
        std::fs::create_dir_all(&dir).unwrap();
        let (records, db) = (dir.join("s.fa"), dir.join("db"));
        std::fs::write(&records, &fasta).unwrap();
        let mask_file = dir.join("masks.asnt");
        let mut arguments = vec![
            "-in",
            records.to_str().unwrap(),
            "-dbtype",
            "nucl",
            "-out",
            db.to_str().unwrap(),
            "-title",
            name,
        ];
        if !masks.is_empty() {
            let intervals: Vec<String> = masks
                .iter()
                .map(|(from, to)| format!("{{ from {from}, to {to}, id local id 1 }}"))
                .collect();
            let text = format!(
                "Blast-db-mask-info ::= {{ algo-id 2, algo-program dust, algo-options \"step back\", \
                 masks {{ masks {{ packed-int {{ {} }} }}, more FALSE }} }}\n",
                intervals.join(", ")
            );
            std::fs::write(&mask_file, text).unwrap();
            arguments.extend(["-mask_data", mask_file.to_str().unwrap()]);
        }
        crate::api::run_makeblastdb(
            &arguments,
            &mut std::io::empty(),
            &mut Vec::new(),
            &mut Vec::new(),
        )
        .unwrap_or_else(|error| panic!("makeblastdb: {error}"));
        Self { fasta, dir }
    }
}

impl Drop for Subjects {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

/// Whether searches have a pool: without one nothing is handed over.
const POOL: bool = cfg!(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
));

/// How a test searches.
#[derive(Clone, Copy, Debug)]
struct Way<'a> {
    /// The task and its options.
    options: &'a [&'a str],
    /// `-window_size`, also below 0, which only an imported search strategy gives.
    window: Option<i32>,
    threads: usize,
    /// `-db`, else `-subject`.
    db: bool,
}

struct Found {
    rows: String,
    /// Each NCBI batch's saved initial hits.
    counts: Vec<i32>,
    settled: Vec<(usize, Settled)>,
}

/// A search of `queries` in one lookup table, each query a batch of its own when `each_a_batch`,
/// else all of them one.
fn search(
    queries: &[(&str, &[u8])],
    subjects: &Subjects,
    way: Way<'_>,
    each_a_batch: bool,
) -> Found {
    let queries: Vec<_> = queries.iter().map(|&(id, l)| (id.to_string(), l)).collect();
    let queries = read_fasta(Program::Blastn, Role::Query, &fasta(&queries)).unwrap();
    let threads = way.threads.to_string();
    let db = subjects.dir.join("db");
    let (side, name) = if way.db {
        ("-db", db.to_str().unwrap())
    } else {
        ("-subject", "s")
    };
    let command = [
        "losat",
        "blastn",
        "-query",
        "q",
        side,
        name,
        "-num_threads",
        &threads,
        "-task",
    ];
    let cli = crate::cli::try_parse_from(command.iter().chain(way.options)).unwrap();
    let crate::cli::Commands::Blastn(mut args) = cli.command else {
        panic!("a BLASTN command")
    };
    args.one_query_batch = true;
    args.window_size = way.window;
    let (mut counts, mut report, mut diagnostics) = (Counts::default(), Vec::new(), Vec::new());
    let mut outputs = ReportOutputs {
        other_outfmts: &[],
        html_posts: None,
        formats: vec![FormatOutput {
            outfmt: b"6",
            refusal: FormatRefusal::FailsCall,
            sink: OutputSink::Writer(&mut report),
        }],
        diagnostics: &mut diagnostics,
        later_warnings: None,
        hits: None,
        observer: Some(&mut counts),
    };
    let noted = Arc::new(Noted::default());
    EACH_QUERY_A_BATCH.set(each_a_batch.then(|| Arc::clone(&noted)));
    let result = if way.db {
        crate::api::search_database(
            crate::cli::Commands::Blastn(args),
            &queries,
            None,
            &QueryEnd::Input,
            ApplicationSettings::default(),
            &mut HeldDatabases::default(),
            &mut outputs,
        )
    } else {
        let subjects = read_fasta(Program::Blastn, Role::Subject, &subjects.fasta).unwrap();
        run_local_blastn(args, &queries, &QueryEnd::Input, &subjects, &mut outputs)
    };
    EACH_QUERY_A_BATCH.set(None);
    drop(outputs);
    result.unwrap();
    assert_eq!(counts.tables, 1, "one lookup table: {way:?}");
    let settled = noted.0.lock().unwrap().clone();
    Found {
        rows: String::from_utf8(report).unwrap(),
        counts: counts.batches,
        settled,
    }
}

/// Searches `queries`, `a` to `d`, each as a batch of one table at each of `threads`, with `-subject`
/// and with `-db`; the rows and counts must be those of one-thread searches of each alone. Gives for
/// each search its way, the counts, and what its hand-overs settled.
fn as_each_alone<'w>(
    queries: &[&[u8]],
    subjects: &Subjects,
    (options, window): (&'w [&'w str], Option<i32>),
    threads: &[usize],
) -> Vec<(Way<'w>, Vec<i32>, Vec<(usize, Settled)>)> {
    let ids: [&str; PASS_BATCHES] = ["a", "b", "c", "d"];
    let queries: Vec<_> = ids.into_iter().zip(queries.iter().copied()).collect();
    let mut searches = Vec::new();
    for db in [false, true] {
        let one = Way {
            options,
            window,
            threads: 1,
            db,
        };
        let alone: Vec<Found> = (queries.iter())
            .map(|query| search(std::slice::from_ref(query), subjects, one, false))
            .collect();
        let counts: Vec<i32> = alone.iter().map(|found| found.counts[0]).collect();
        let rows: String = alone.iter().map(|found| &found.rows[..]).collect();
        for &threads in threads {
            let way = Way { threads, ..one };
            let together = search(&queries, subjects, way, true);
            assert_eq!(together.counts, counts, "{way:?} {:?}", together.settled);
            assert_eq!(together.rows, rows, "{way:?} {:?}", together.settled);
            searches.push((way, together.counts, together.settled));
        }
    }
    searches
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:396-449,939-941
// Two queries whose hits lie on diagonals of one bucket: `b`'s match starts in the last 26 letters
// of `a`'s, so with one hash for both, its insert takes over the cell of `a`'s diagonal (one-hit
// megablast: a cell is stale below the hit's offset plus 27), and `a`'s next seed inside its match is
// extended and saved again. Ten copies, whose ends lie at different places of the scan's stride.
///
/// The queries `a` and `b`, and the subjects: one a copy, `before` letters and more before it, or with
/// `joined` one subject of all copies; and one more with a match at the end of `a`'s minus strand and
/// one at the start of `b`.
fn matches_of_one_bucket(before: usize, joined: bool) -> ([Vec<u8>; 2], Vec<Vec<u8>>) {
    // Each query is above the 8,000 letters of a diagonal array with both its strands.
    const QUERY: usize = 7_000;
    let mut letters = Letters(7);
    let a = letters.take(QUERY);
    let mut b = letters.take(QUERY);
    let mut subjects: Vec<Vec<u8>> = Vec::new();
    // `b`'s first letter in the concatenated query: after both strands of `a` and their sentinels.
    let b_start = 2 * (QUERY + 1);
    for copy in 0..10 {
        let mut subject = if joined {
            subjects.pop().unwrap_or_default()
        } else {
            Vec::new()
        };
        subject.extend(letters.take(before + 7 * copy));
        let (a_from, s_from) = (670 * copy + 100, subject.len());
        let a_end = a_from + 300;
        subject.extend_from_slice(&a[a_from..a_end]);
        let shared = subject.len() - 26;
        subject.extend(letters.take(120));
        // The same diagonal modulo 512 (subject offset less query offset).
        let mut b_from = 670 * copy;
        while (shared as i64 - (b_start + b_from) as i64 - (s_from as i64 - a_from as i64)) % 512
            != 0
        {
            b_from += 1;
        }
        let b_letters = subject[shared..].to_vec();
        b[b_from..b_from + b_letters.len()].copy_from_slice(&b_letters);
        subject.extend(letters.take(90));
        subjects.push(subject);
    }
    let mut ends = letters.take(50);
    ends.extend_from_slice(&a[2..80]);
    ends.extend(letters.take(33));
    ends.extend_from_slice(&b[1..80]);
    ends.extend(letters.take(40));
    subjects.push(ends);
    ([a, b], subjects)
}

#[test]
fn batches_in_one_table_give_the_counts_and_rows_of_each_alone() {
    let ([a, b], subjects) = matches_of_one_bucket(100, false);
    let subjects = Subjects::new("batches_of_one_bucket", &subjects);
    let one_hit: (&[&str], _) = (&["megablast"], None);
    for options in [
        one_hit,
        (&["megablast", "-ungapped"], None),
        (&["megablast"], Some(40)),
        (&["megablast"], Some(-40)),
        (&["blastn"], None),
        (&["blastn", "-word_size", "10"], None),
        (&["dc-megablast"], None),
    ] {
        for (way, counts, _) in as_each_alone(&[&a, &b], &subjects, options, &[1, 2, 4]) {
            assert!(counts[0] >= 10 && counts[1] >= 10, "{way:?}");
            if options == one_hit && way.threads == 1 {
                // One batch of both queries, NCBI's search of the two: more saved hits.
                let both: &[(&str, &[u8])] = &[("a", &a), ("b", &b)];
                let one_hash = search(both, &subjects, way, false).counts;
                assert!(
                    one_hash[0] > counts[0] + counts[1],
                    "{one_hash:?} {counts:?}"
                );
            }
        }
    }
}

/// The splits of a long subject's scan (`TEST_SPLITS`) and where its stage then runs: in strips from
/// its start, from the check numbered `at` of the scan of the thread that has it, and by that thread
/// alone.
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn split_at(at: usize) -> Option<super::super::x_bnunits::TestSplit> {
    Some(super::super::x_bnunits::TestSplit {
        seg: 32,
        at,
        checks: 0,
    })
}

/// Searches `a` and `b` as two batches in one table at 4 threads, with the scan of the subject `key`
/// split so; the rows and counts must be those of one-thread searches of each alone, and the scan
/// one of `kernel` that ran as `splits` say (without a split only where `idle`: the threads can be
/// busy with other subjects when it starts).
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn strips_as_each_alone(
    [a, b]: [&[u8]; 2],
    (subjects, key, idle): (&Subjects, &str, bool),
    (options, kernel, db): (&[&str], &str, bool),
    splits: &[(
        Option<super::super::x_bnunits::TestSplit>,
        super::super::x_bnunits::ChunkStage,
    )],
) {
    use super::super::x_bnunits::{TestRecord, TEST_SPLITS};
    let one = Way {
        options,
        window: None,
        threads: 1,
        db,
    };
    let alone_a = search(&[("a", a)], subjects, one, false);
    let alone_b = search(&[("b", b)], subjects, one, false);
    for &(split, stage) in splits {
        let record = TestRecord {
            split,
            ..TestRecord::default()
        };
        TEST_SPLITS.lock().unwrap().push((key.to_string(), record));
        let way = Way { threads: 4, ..one };
        let both = search(&[("a", a), ("b", b)], subjects, way, true);
        let mut splits = TEST_SPLITS.lock().unwrap();
        let at = splits.iter().position(|(id, _)| id == key).unwrap();
        let (_, record) = splits.remove(at);
        drop(splits);
        let what = format!("{key} {way:?} {split:?} {:?}", both.settled);
        let alone = [alone_a.counts[0], alone_b.counts[0]];
        assert_eq!(both.counts, alone, "{what}");
        assert!(alone[0] >= 10 && alone[1] >= 10, "{what}");
        assert_eq!(
            both.rows,
            [&alone_a.rows[..], &alone_b.rows].concat(),
            "{what}"
        );
        if idle || split.is_some() {
            assert_eq!(record.stages.first(), Some(&stage), "{what}");
        }
        assert!(record.kinds.iter().all(|&kind| kind == kernel), "{what}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:396-449,939-941,1673-1684
// The same matches in one long subject, whose scan the threads share (`x_pair_seed.rs`), as the only
// subject and after others, where the hashes have no one-thread history.
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
#[test]
fn batches_in_one_table_fold_the_strips_of_a_long_subject_as_each_alone() {
    use super::super::x_bnunits::ChunkStage;
    let ([a, b], mut subjects) = matches_of_one_bucket(12_000, true);
    let long = subjects.swap_remove(0);
    let mut random = Letters(17);
    let mut others: Vec<Vec<u8>> = (0..12).map(|_| random.take(3_000)).collect();
    others.push(long.clone());
    for (name, subjects) in [("strips_alone", vec![long]), ("strips_after", others)] {
        let key = format!("{name}_{}", subjects.len() - 1);
        let subjects = Subjects::new(name, &subjects);
        for (options, kernel) in [
            (&["megablast"][..], "two_stage"),
            (&["megablast", "-ungapped"], "two_stage"),
            (&["blastn"], "two_stage"),
            (&["blastn", "-word_size", "7"], "na"),
            (&["dc-megablast"], "two_stage"),
        ] {
            for db in [false, true] {
                strips_as_each_alone(
                    [&a, &b],
                    (&subjects, &key, name == "strips_alone"),
                    (options, kernel, db),
                    &[
                        (None, ChunkStage::Start),
                        (split_at(0), ChunkStage::Split),
                        (split_at(9), ChunkStage::Split),
                        (split_at(usize::MAX), ChunkStage::Alone),
                    ],
                );
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:396-449,939-941,1673-1684
// A subject with stored soft masks, in their order and out of it. Out of it the scan ranges step back,
// so dc-megablast's strips fold into the diagonal hashes; else into the maps of their latest inserts
// (`x_dc_latest.rs`). The threads that come after a split (after three of the ten copies) go on from
// what the first thread left for each batch.
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
#[test]
fn a_stage_after_a_split_goes_on_from_the_table_of_each_batch() {
    use super::super::x_bnunits::ChunkStage;
    let ([a, b], mut subjects) = matches_of_one_bucket(12_000, true);
    let long = subjects.swap_remove(0);
    assert!(long.len() > 100_000);
    for (name, masks) in [
        ("strips_step_back", [(60_000, 60_099), (20_000, 20_099)]),
        ("strips_in_order", [(20_000, 20_099), (60_000, 60_099)]),
    ] {
        let subjects = Subjects::with_masks(name, &[long.clone()], &masks);
        for (options, kernel, at) in [
            (
                &["dc-megablast", "-db_soft_mask", "11"][..],
                "two_stage",
                1_300,
            ),
            (&["megablast", "-db_soft_mask", "11"], "two_stage", 70),
            (&["blastn", "-db_soft_mask", "11"], "two_stage", 300),
            (
                &["blastn", "-word_size", "7", "-db_soft_mask", "11"],
                "na",
                1_300,
            ),
        ] {
            strips_as_each_alone(
                [&a, &b],
                (&subjects, &format!("{name}_0"), true),
                (options, kernel, true),
                &[
                    (None, ChunkStage::Start),
                    (split_at(at), ChunkStage::Split),
                    (split_at(usize::MAX), ChunkStage::Alone),
                ],
            );
        }
    }
}

/// Three matches of a query with a piece of a subject whose diagonals share a bucket: the letters
/// of the piece that each matches. The insert of the third finds the cells of both others stale,
/// so it writes another one of them when the bucket had no two cells before.
type Three = [(usize, usize); 3];

/// The second match goes on where the third starts: whether its next seed is rejected depends on
/// the cell that the third took.
const DIFFERS: Three = [(10, 110), (50, 140), (114, 164)];

/// The first two end before a seed of theirs could follow the third's.
const ALIKE: Three = [(10, 100), (40, 120), (115, 160)];

/// What a planted subject has of a query.
#[derive(Clone, Copy)]
enum Part {
    /// One match, the same in every subject.
    Plain,
    /// The three matches of a slot.
    Whole(usize),
    /// The first two of them: two cells in the bucket, no question.
    FirstTwo(usize),
}

/// The letters of a planted piece.
const PIECE: usize = 200;

/// A query with `Three` matches planted in slots of its first 6,200 letters.
struct Planted {
    letters: Vec<u8>,
    pieces: Vec<Vec<u8>>,
}

impl Planted {
    fn new(random: &mut Letters, slots: &[Three]) -> Self {
        let mut letters = random.take(7_000);
        let mut pieces = Vec::new();
        for (slot, three) in slots.iter().enumerate() {
            let piece = random.take(PIECE);
            for (row, &(from, to)) in three.iter().enumerate() {
                let at = Self::base(slot) + 512 * row;
                letters[at + from..at + to].copy_from_slice(&piece[from..to]);
                for beside in (from - 8..from).chain(to..to + 8) {
                    letters[at + beside] = if piece[beside] == b'A' { b'C' } else { b'A' };
                }
            }
            pieces.push(piece);
        }
        Self { letters, pieces }
    }

    /// Where a slot's piece would start in the query on the diagonal of its first match.
    fn base(slot: usize) -> usize {
        assert!(slot < 12);
        slot / 3 * 1_536 + slot % 3 * 170
    }

    fn part(&self, part: Part, random: &mut Letters) -> Vec<u8> {
        match part {
            Part::Plain => {
                let mut piece = random.take(PIECE);
                piece[20..100].copy_from_slice(&self.letters[6_300..6_380]);
                piece
            }
            Part::Whole(slot) => self.pieces[slot].clone(),
            Part::FirstTwo(slot) => {
                let mut piece = self.pieces[slot].clone();
                piece.truncate(130);
                piece.extend(random.take(PIECE - 130));
                piece
            }
        }
    }
}

/// `before` letters, then the parts of the queries, `apart` letters between two of them.
fn planted_subject<const N: usize>(
    planted: [&Planted; N],
    random: &mut Letters,
    (before, parts, apart): (usize, [Part; N], usize),
) -> Vec<u8> {
    let mut subject = random.take(before);
    for (i, (planted, part)) in planted.into_iter().zip(parts).enumerate() {
        if i > 0 {
            subject.extend(random.take(apart));
        }
        subject.extend(planted.part(part, random));
    }
    subject.extend(random.take(50));
    subject
}

/// Numbers of letters before `parts` parts that are `apart` letters apart, each above the last, that
/// put no two slots of a query into one bucket and let a scan of 17 or 18 letters a step look a word
/// up in the first letters of the third match of every part's piece.
fn befores(parts: usize, apart: usize) -> impl Iterator<Item = usize> {
    let soon = |third: usize| {
        [17, 18]
            .iter()
            .all(|&step| third.next_multiple_of(step) - third < 11)
    };
    (40..).filter(move |before| (0..parts).all(|part| soon(before + part * (PIECE + apart) + 114)))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:396-449,939-941
// The hand-over in ordinal order of two batches in one table: subjects where one batch's check
// passes and the other's does not, either way round, and where both do not; whose second scan
// passes or finds a difference; and where a passing batch's lengths decide a later subject while the
// other batch is searched again.
#[test]
fn each_batch_in_one_table_is_handed_over_as_alone() {
    let mut random = Letters(11);
    let a = Planted::new(
        &mut random,
        &[DIFFERS, DIFFERS, DIFFERS, DIFFERS, ALIKE, ALIKE],
    );
    let b = Planted::new(
        &mut random,
        &[DIFFERS, DIFFERS, DIFFERS, DIFFERS, ALIKE, ALIKE],
    );
    use Part::{FirstTwo, Plain, Whole};
    let at: Vec<usize> = befores(2, 60).take(10).collect();
    let mut subjects = Vec::new();
    for (before, part_a, part_b) in [
        // Searched on the one-thread table: the first of the pass.
        (at[0], Plain, Plain),
        (at[1], Whole(0), Plain),
        (at[2], Plain, Whole(0)),
        (at[3], Whole(1), Whole(1)),
        (at[4], Whole(4), Plain),
        (at[5], Plain, Whole(4)),
        (at[6], Whole(5), Whole(2)),
        // Their buckets have two cells now.
        (at[1], Whole(0), Plain),
        (at[3], Whole(1), Whole(1)),
        // One batch makes two cells while the other is searched again; then both buckets pass.
        (at[7], Whole(2), FirstTwo(3)),
        (at[7], Plain, Whole(3)),
        (at[8], FirstTwo(3), Whole(5)),
        (at[8], Whole(3), Plain),
    ] {
        let planted = (before, [part_a, part_b], 60);
        subjects.push(planted_subject([&a, &b], &mut random, planted));
        // Letters for the blocks of a database, which have 4 KiB or more.
        subjects.extend((0..6).map(|_| random.take(3_000)));
    }
    let subjects = Subjects::new("batches_handed_over", &subjects);
    use Settled::{Changed, Same, Stands};
    for (options, differs) in [
        (&["megablast"][..], Same),
        (&["megablast", "-ungapped"], Changed),
    ] {
        let queries = [&a.letters[..], &b.letters];
        for (way, _, settled) in as_each_alone(&queries, &subjects, (options, None), &[1, 2, 4]) {
            let expected = [
                (0, differs),
                (1, differs),
                (0, differs),
                (1, differs),
                (0, Stands),
                (1, Stands),
                (0, Stands),
                (1, differs),
                (0, differs),
                (1, Stands),
            ];
            let expected = if POOL && way.threads > 1 {
                &expected[..]
            } else {
                &[]
            };
            assert_eq!(settled, expected, "{way:?}");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:396-449,939-941
// The same with as many batches as a table holds: each batch's check fails alone, then all of them do.
#[test]
fn as_many_batches_as_a_table_holds_are_handed_over_as_alone() {
    let mut random = Letters(19);
    let planted: [Planted; PASS_BATCHES] =
        std::array::from_fn(|_| Planted::new(&mut random, &[DIFFERS, DIFFERS]));
    let mut before = befores(PASS_BATCHES, 106);
    // The first is searched on the one-thread table.
    let mut parts = vec![[Part::Plain; PASS_BATCHES]];
    for batch in 0..PASS_BATCHES {
        parts.push([Part::Plain; PASS_BATCHES]);
        parts[batch + 1][batch] = Part::Whole(0);
    }
    parts.push([Part::Whole(1); PASS_BATCHES]);
    let mut subjects = Vec::new();
    for parts in parts {
        let one = (before.next().unwrap(), parts, 106);
        subjects.push(planted_subject(planted.each_ref(), &mut random, one));
        subjects.extend((0..6).map(|_| random.take(3_000)));
    }
    let subjects = Subjects::new("four_batches_handed_over", &subjects);
    let queries = planted.each_ref().map(|query| &query.letters[..]);
    for (options, differs) in [
        (&["megablast"][..], Settled::Same),
        (&["megablast", "-ungapped"], Settled::Changed),
    ] {
        for (way, _, settled) in as_each_alone(&queries, &subjects, (options, None), &[1, 2, 4]) {
            let mut expected = Vec::new();
            if POOL && way.threads > 1 {
                for _ in 0..2 {
                    expected.extend((0..PASS_BATCHES).map(|batch| (batch, differs)));
                }
            }
            assert_eq!(settled, expected, "{way:?}");
        }
    }
}

fn reverse_complement(letters: &[u8]) -> Vec<u8> {
    (letters.iter().rev())
        .map(|letter| b"TGCA"[b"ACGT".iter().position(|l| l == letter).unwrap()])
        .collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2890-2945
// The merge of two chunks' lists swaps the HSPs in the chunks' overlap to the front, which moves the
// others. `a` is its own reverse complement, so its middle gives a plus and a minus HSP that tie in the
// sort by score, and a filter keeps the first of them; the overlap has a match of `b` only, which must
// not turn them round.
#[test]
fn a_match_of_another_batch_in_two_chunks_leaves_the_ties_of_a_batch() {
    let mut random = Letters(23);
    let mut a = random.take(3_500);
    a.extend(reverse_complement(&a));
    let b = random.take(7_000);
    let filler = random.take(1_000_000);
    let mut long: Vec<u8> = (filler.iter().copied().cycle()).take(5_300_000).collect();
    let mut put = |at: usize, letters: &[u8]| long[at..at + letters.len()].copy_from_slice(letters);
    put(1_000_000, &a[1_000..1_100]);
    put(MAX_DBSEQ_LEN - DBSEQ_CHUNK_OVERLAP - 30, &b[500..570]);
    put(5_200_000, &a[3_450..3_550]);
    let mut others: Vec<Vec<u8>> = (0..12).map(|_| random.take(3_000)).collect();
    others.push(long.clone());
    let alone = Subjects::new("batches_ties_alone", &[long]);
    let after_others = Subjects::new("batches_ties_after", &others);
    for options in [
        &["megablast", "-subject_besthit"][..],
        &["megablast", "-culling_limit", "1"],
        &["megablast", "-ungapped"],
        &["megablast", "-ungapped", "-max_hsps", "1"],
        &["blastn", "-subject_besthit"],
        &["dc-megablast", "-subject_besthit"],
    ] {
        for subjects in [&alone, &after_others] {
            as_each_alone(&[&a, &b], subjects, (options, None), &[1, 4]);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-500,991-1041
// The same for the chunks of a long subject: as the only subject, whose chunks its owner checks,
// and after others, where the subject's search or its hand-over does.
#[test]
fn each_batch_in_one_table_takes_a_long_subjects_chunks_as_alone() {
    use Part::{Plain, Whole};
    let mut random = Letters(13);
    let a = Planted::new(&mut random, &[DIFFERS, DIFFERS]);
    let b = Planted::new(&mut random, &[DIFFERS]);
    let at: Vec<usize> = befores(2, 60).take(3).collect();
    let filler = random.take(1_000_000);
    let mut long = Vec::new();
    for (chunk, (before, part_a, part_b)) in [
        (at[0], Plain, Plain),
        (at[1], Whole(0), Plain),
        (at[2], Whole(1), Whole(0)),
    ]
    .into_iter()
    .enumerate()
    {
        let start = chunk * (MAX_DBSEQ_LEN - DBSEQ_CHUNK_OVERLAP);
        while long.len() < start {
            let more = filler.len().min(start - long.len());
            long.extend_from_slice(&filler[..more]);
        }
        let planted = (before, [part_a, part_b], 60);
        long.extend(planted_subject([&a, &b], &mut random, planted));
    }
    long.extend_from_slice(&filler[..200_000]);
    let queries = [&a.letters[..], &b.letters];
    use Settled::{Changed, Same};
    let mut others: Vec<Vec<u8>> = (0..12).map(|_| random.take(3_000)).collect();
    others.push(long.clone());
    let alone = Subjects::new("batches_long_alone", &[long]);
    let after_others = Subjects::new("batches_long_after", &others);
    for (options, differs) in [
        (&["megablast"][..], Same),
        (&["megablast", "-ungapped"], Changed),
    ] {
        // The search of a batch again from the subject's start takes the chunks by itself too.
        let whole = [
            (0, differs),
            (0, differs),
            (0, differs),
            (1, differs),
            (1, differs),
        ];
        let by_chunk = [(0, differs), (0, differs), (1, differs)];
        let (whole, by_chunk) = if POOL {
            (&whole[..], &by_chunk[..])
        } else {
            (&[][..], &[][..])
        };
        for (way, _, settled) in as_each_alone(&queries, &alone, (options, None), &[2, 4]) {
            assert_eq!(settled, by_chunk, "{way:?}");
        }
        for (way, _, settled) in as_each_alone(&queries, &after_others, (options, None), &[2, 4]) {
            assert!(
                settled == by_chunk || settled == whole,
                "{way:?} {settled:?}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2890-2945
// Whatever HSPs the other batches have in the chunks of a subject, also those that a search again
// will replace: a batch's list is the one that its own HSPs merge to. The HSPs have few places and
// scores, so that many tie, in the overlaps and outside.
#[test]
fn the_lists_of_a_batch_merge_as_in_its_own_search() {
    const STEP: usize = 900;
    const OVERLAP: usize = 100;
    let contexts: Vec<QueryContext> = (0..6).map(|c| context(51 * c, 50)).collect();
    let several = TableBatches::new(&contexts, &[2, 4, 6], 305);
    let one = TableBatches::new(&contexts, &[6], 305);
    let merged = |batches: &TableBatches, chunks: &[Vec<PrelimHit>]| {
        let mut combined = Vec::new();
        for (chunk, hits) in chunks.iter().enumerate() {
            let split = HspListSplit::Subject {
                offset: STEP * chunk,
            };
            if !hits.is_empty() {
                let left = batches.merge_apart(&mut combined, hits.clone(), |combined, hits| {
                    merge_prelim_hit_lists(combined, hits, split, OVERLAP, true)
                });
                assert!(left.unwrap().is_empty());
            }
        }
        combined
    };
    let mut random = Letters(29);
    let mut below = |n: usize| {
        let number = random.take(4).iter().fold(0, |number, &letter| {
            4 * number + b"ACGT".iter().position(|&l| l == letter).unwrap()
        });
        number % n
    };
    let (mut joined, mut turned) = (0, 0);
    for _ in 0..500 {
        let chunks: Vec<Vec<PrelimHit>> = (0..3)
            .map(|chunk| {
                let mut hits: Vec<PrelimHit> = (0..below(25))
                    .map(|_| {
                        let start = [0, 20, 400, 500, 880, 960][below(6)];
                        let q_start = [0, 20][below(2)];
                        PrelimHit {
                            prelim_qs: q_start,
                            prelim_qe: q_start + 30,
                            ..hsp(below(6) as u32, STEP * chunk + start, 25 + below(2) as i32)
                        }
                    })
                    .collect();
                sort_prelim_hits_by_score(&mut hits);
                hits
            })
            .collect();
        let of_batch = |hits: &[PrelimHit], batch: usize| -> Vec<PrelimHit> {
            (hits.iter())
                .filter(|hit| several.of_hit(hit) == batch)
                .cloned()
                .collect()
        };
        let places = |hits: &[PrelimHit]| hits.iter().map(place).collect::<Vec<_>>();
        let (apart, together) = (merged(&several, &chunks), merged(&one, &chunks));
        for batch in 0..3 {
            let own: Vec<_> = chunks.iter().map(|hits| of_batch(hits, batch)).collect();
            let alone = merged(&one, &own);
            assert_eq!(places(&of_batch(&apart, batch)), places(&alone), "{own:?}");
            joined += usize::from(alone.len() < own.iter().map(Vec::len).sum());
            turned += usize::from(places(&of_batch(&together, batch)) != places(&alone));
        }
    }
    // HSPs were joined, and one merge of all batches' HSPs would turn ties.
    assert!(joined > 50 && turned > 50, "{joined} {turned}");
}

/// An HSP of `context` at `place`, its subject start, with `score`.
fn hsp(context: u32, place: usize, score: i32) -> PrelimHit {
    PrelimHit {
        context_idx: context,
        query_idx: context,
        query_frame: 1,
        query_context_offset: 0,
        prelim_qs: 0,
        prelim_qe: 30,
        prelim_ss: place,
        prelim_se: place + 30,
        prelim_score: score,
        seed_qs: 0,
        seed_ss: place,
        prelim_evalue: 0.0,
    }
}

// No NCBI counterpart: a batch's HSPs from its search again take the place of its old ones, and each
// batch's own order stays.
#[test]
fn a_batchs_new_hsps_take_the_place_of_its_old_ones() {
    let contexts = [context(0, 50), context(51, 50), context(102, 50)];
    let batches = TableBatches::new(&contexts, &[1, 2, 3], 152);
    let of = |hits: &[PrelimHit]| -> Vec<(u32, usize, i32)> {
        hits.iter()
            .map(|hit| (hit.context_idx, hit.prelim_ss, hit.prelim_score))
            .collect()
    };
    let mut hits = vec![
        hsp(0, 5, 40),
        hsp(1, 5, 40),
        hsp(2, 5, 40),
        hsp(0, 9, 30),
        hsp(2, 1, 35),
    ];
    let again = vec![hsp(1, 1, 50), hsp(1, 5, 40), hsp(1, 7, 20)];
    batches.replace(&mut hits, 1, again);
    let expected = [
        (0, 5, 40),
        (2, 5, 40),
        (0, 9, 30),
        (2, 1, 35),
        (1, 1, 50),
        (1, 5, 40),
        (1, 7, 20),
    ];
    assert_eq!(of(&hits), expected);
    batches.replace(&mut hits, 1, Vec::new());
    assert_eq!(of(&hits), [(0, 5, 40), (2, 5, 40), (0, 9, 30), (2, 1, 35)]);

    // One batch: the list is its own.
    let one = TableBatches::new(&contexts, &[3], 152);
    one.replace(&mut hits, 0, vec![hsp(2, 3, 28)]);
    assert_eq!(of(&hits), [(2, 3, 28)]);
}

// No NCBI counterpart: a sequence's record of a table of one batch takes no more bytes than
// without batches.
#[test]
fn a_record_of_one_batch_is_as_small_as_before() {
    assert_eq!(size_of::<BatchHandOver>(), size_of::<HandOver>());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1686-1689
// The hits a chunk saved count for the batch of their context, whose hash keeps the number: what one
// batch's search takes back leaves the other batch's count.
#[test]
fn a_chunks_saved_hits_are_counted_and_taken_back_per_batch() {
    let contexts = [context(0, 50), context(51, 50), context(102, 50)];
    let batches = TableBatches::new(&contexts, &[2, 3], 152);
    let hit = |context_idx| UngappedHit {
        k1: 0,
        k2: 0,
        ordinal: 0,
        context_idx,
        seed_q_off: 0,
        seed_s_off: 0,
    };
    let hits: Vec<UngappedHit> = [2, 0, 1, 2, 2, 1, 2, 2].map(hit).to_vec();
    let extensions = BatchExtensions::new();
    // What an earlier chunk, whose search stands, counted.
    extensions.add(&[100, 200, 0, 0]);
    let mut hashes = BatchHashes::new(0, 2);
    hashes.first.begin_spec();
    hashes.rest[0].begin_spec();
    extensions.add_chunk(&hits, &batches, &mut hashes);
    assert_eq!(extensions.counts(), [103, 205, 0, 0]);
    let take_back = |batch: usize, table: &mut DiagHashTable| {
        table.spec_chunk_end(1_000);
        let HandOver::Searched(found) = table.hand_over(false) else {
            panic!("a chunk with saved hits")
        };
        take_back(found.counts(), extensions.of(batch), None);
        extensions.counts()
    };
    assert_eq!(take_back(1, &mut hashes.rest[0]), [103, 200, 0, 0]);
    assert_eq!(take_back(0, &mut hashes.first), [100, 200, 0, 0]);

    // One batch: all hits are its own.
    let one = TableBatches::new(&contexts, &[3], 152);
    extensions.add_chunk(&hits, &one, &mut BatchHashes::new(0, 1));
    assert_eq!(extensions.counts(), [108, 200, 0, 0]);
}
