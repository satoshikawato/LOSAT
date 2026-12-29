use super::super::super::super::alignment::build_blastna_matrix;
use super::super::super::super::extension::build_nucl_score_table;
use super::super::diag_spec::{take_back, HandOver};
use super::*;
use crate::api::local_blast::{
    run_local_blastn, FormatObserver, FormatOutput, FormatRefusal, HspIndex, OutputSink,
    ReportOutputs,
};
use crate::api::{read_fasta, Program, QueryEnd, Role};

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

/// The rows and each NCBI batch's saved initial hits of a one-thread search of `queries` in one
/// lookup table, each query a batch of its own when `each_a_batch`, else all of them one.
fn search(
    queries: &[(&str, &[u8])],
    subjects: &[Vec<u8>],
    options: &[&str],
    each_a_batch: bool,
) -> (String, Vec<i32>) {
    let fasta = |records: &mut dyn Iterator<Item = (String, &[u8])>| -> Vec<u8> {
        records
            .flat_map(|(id, letters)| [b">", id.as_bytes(), b"\n", letters, b"\n"].concat())
            .collect()
    };
    let query = fasta(&mut queries.iter().map(|&(id, l)| (id.to_string(), l)));
    let subject = fasta(
        &mut subjects
            .iter()
            .enumerate()
            .map(|(i, l)| (format!("s{i}"), &l[..])),
    );
    let queries = read_fasta(Program::Blastn, Role::Query, &query).unwrap();
    let subjects = read_fasta(Program::Blastn, Role::Subject, &subject).unwrap();
    let command = ["losat", "blastn", "-query", "q", "-subject", "s"];
    let cli = crate::cli::try_parse_from(command.iter().chain(options)).unwrap();
    let crate::cli::Commands::Blastn(args) = cli.command else {
        panic!("a BLASTN command")
    };
    let (mut counts, mut report, mut diagnostics) = (Counts::default(), Vec::new(), Vec::new());
    EACH_QUERY_A_BATCH.with(|split| split.set(each_a_batch));
    let result = run_local_blastn(
        args,
        &queries,
        &QueryEnd::Input,
        &subjects,
        &mut ReportOutputs {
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
        },
    );
    EACH_QUERY_A_BATCH.with(|split| split.set(false));
    result.unwrap();
    assert_eq!(counts.tables, 1, "one lookup table: {options:?}");
    (String::from_utf8(report).unwrap(), counts.batches)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:396-449,939-941
// Two queries whose hits lie on diagonals of one bucket: `b`'s match starts in the last 26 letters
// of `a`'s, so with one hash for both, its insert takes over the cell of `a`'s diagonal (one-hit
// megablast: a cell is stale below the hit's offset plus 27), and `a`'s next seed inside its match is
// extended and saved again. Ten copies, whose ends lie at different places of the scan's stride.
#[test]
fn batches_in_one_table_give_the_counts_and_rows_of_each_alone() {
    // Two queries below NCBI's first batch size (10,000 letters), each above the 8,000 letters of a
    // diagonal array with both its strands.
    const QUERY: usize = 7_000;
    let mut letters = Letters(7);
    let a = letters.take(QUERY);
    let mut b = letters.take(QUERY);
    let mut subjects = Vec::new();
    // `b`'s first letter in the concatenated query: after both strands of `a` and their sentinels.
    let b_start = 2 * (QUERY + 1);
    for copy in 0..10 {
        let mut subject = letters.take(100 + 7 * copy);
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
    // A match at the end of `a`'s minus strand and one at the start of `b`.
    let mut ends = letters.take(50);
    ends.extend_from_slice(&a[2..80]);
    ends.extend(letters.take(33));
    ends.extend_from_slice(&b[1..80]);
    ends.extend(letters.take(40));
    subjects.push(ends);

    let megablast: &[&str] = &["-task", "megablast", "-num_threads", "1"];
    for options in [
        megablast,
        &[
            "-task",
            "megablast",
            "-window_size",
            "40",
            "-num_threads",
            "1",
        ],
        &[
            "-task",
            "megablast",
            "-window_size",
            "-40",
            "-num_threads",
            "1",
        ],
        &["-task", "blastn", "-num_threads", "1"],
        &["-task", "blastn", "-word_size", "10", "-num_threads", "1"],
        &["-task", "dc-megablast", "-num_threads", "1"],
    ] {
        let (rows_a, count_a) = search(&[("a", &a)], &subjects, options, false);
        let (rows_b, count_b) = search(&[("b", &b)], &subjects, options, false);
        assert!(count_a[0] >= 10 && count_b[0] >= 10, "{options:?}");
        let both: &[(&str, &[u8])] = &[("a", &a), ("b", &b)];
        let (rows, counts) = search(both, &subjects, options, true);
        assert_eq!(counts, [count_a[0], count_b[0]], "{options:?}");
        assert_eq!(rows, rows_a + &rows_b, "{options:?}");
        if options == megablast {
            // One batch of both queries, NCBI's search of the two: more saved hits.
            let (_, one_hash) = search(both, &subjects, options, false);
            assert!(
                one_hash[0] > counts[0] + counts[1],
                "{one_hash:?} {counts:?}"
            );
        }
    }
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
