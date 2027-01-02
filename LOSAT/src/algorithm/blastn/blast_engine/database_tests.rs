use super::*;
use crate::algorithm::blastn::alignment::x_fence;
use crate::algorithm::blastn::hsp::{BlastnHsp, BlastnHspList};
use crate::blastinput::db_mask::MaskKind;
#[cfg(unix)]
use crate::cli::NativeError;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

/// No report as line RG item X7 sorts them (`reported_subjects`' `writers`).
fn no_writers() -> crate::report::query_bioseq::FoundWriters<'static> {
    crate::report::query_bioseq::FoundWriters {
        program: crate::blastinput::app::Program::Blastn,
        writers: Vec::new(),
        search_reads: crate::report::query_bioseq::SearchReads::None,
        finds: crate::report::query_bioseq::WrittenFinds::All,
        alone: false,
        split: false,
    }
}

fn fixture(name: &str) -> String {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/seqdb/db")
        .join(name)
        .to_str()
        .expect("fixture path is UTF-8")
        .to_string()
}

fn open(name: &str) -> BlastnDatabase {
    BlastnDatabase::open(fixture(name), &ApplicationSettings::default())
        .unwrap_or_else(|error| panic!("{name}: {error:#}"))
}

fn open_dbmask(name: &str) -> BlastnDatabase {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/db_search/dbmask")
        .join(name);
    BlastnDatabase::open(path.to_str().unwrap(), &ApplicationSettings::default())
        .unwrap_or_else(|error| panic!("{name}: {error:#}"))
}

// blast_util.c:197-218 and seqdb.hpp:286-306 (cited at `seq_ranges_into`): the soft ranges
// of a masked database sequence are the complement of its masks in stored order, inverted
// members included; a sequence without masks has the one range of its letters.
#[test]
fn soft_ranges_are_the_complement_of_the_masks_in_stored_order() {
    let mut ranges = vec![(5, 6)];
    for (masks, expected) in [
        (&[][..], &[(0, 1200)][..]),
        (
            &[(600, 700), (100, 200)],
            &[(0, 600), (700, 100), (200, 1200)],
        ),
        (
            &[(100, 300), (200, 400)],
            &[(0, 100), (300, 200), (400, 1200)],
        ),
        (
            &[(0, 100), (1100, 1200)],
            &[(0, 0), (100, 1100), (1200, 1200)],
        ),
        (&[(0, 1200)], &[(0, 0), (1200, 1200)]),
    ] {
        crate::core::subject_split::complement_masks(masks, 1200, &mut ranges);
        assert_eq!(ranges, expected, "{masks:?}");
    }
}

// The masks of the M4a-2 edge database `edge1` (NCBI's makeblastdb of hand-made maskinfo; NCBI's
// blastdbcmd `-outfmt "%o %m11"` reads `600-700;100-200;` for sequence 4): read with the masks
// of the block that holds the sequence (one read for all its sequences, review 1 F3 of
// M4a-2a), the soft ranges in stored order, the display masks as stored.
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1518-1538,
// 1665-1673, 1694-1700 (cited at `mask_hard_letters`)
// `-db_hard_mask`'s traceback letters (series NP, M4a-2b decision H2): after the decode, every
// masked position of a decoded part is BLASTNA 'B' (10), as `s_SeqDBMaskSequence` writes
// NCBI4na 14 before `SeqDB_ncbina8_to_blastna8`, on the whole sequence and on each slice of
// the partial decode; the other letters (and the fences, the sentinel bytes) stay. Against a
// model of the C loop per slice, for random sorted masks and slices, then on a5's s1 (masks
// 1000-1100 and 2000-2024) through `traceback_listed` (on the ranges of a span over the whole
// sequence, after a fence on the ranges of its reads, and whole after a second fence) and the
// ranged decode.
#[test]
fn hard_masked_letters_are_b_in_each_decoded_part() {
    let model = |letters: &[u8], masks: &[(u32, u32)], slices: &[(usize, usize)]| {
        let mut seq = letters.to_vec();
        for &(begin, end) in slices {
            let mut i = 0;
            while i < masks.len() && masks[i].1 as usize <= begin {
                i += 1;
            }
            while i < masks.len() && (masks[i].0 as usize) < end {
                for j in (masks[i].0 as usize).max(begin)..(masks[i].1 as usize).min(end) {
                    seq[1 + j] = 10;
                }
                i += 1;
            }
        }
        seq
    };
    let mut seed = 0x2545_F491_4F6C_DD1Du64;
    let mut next = |bound: u64| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed % bound) as usize
    };
    for _ in 0..500 {
        let length = 1 + next(400);
        let letters: Vec<u8> = (0..length + 2).map(|_| next(16) as u8).collect();
        let mut masks = Vec::new();
        let mut at = 0usize;
        while masks.len() < 5 {
            let start = at + next(80);
            let end = start + next(30);
            if end > length {
                break;
            }
            masks.push((start as u32, end as u32));
            at = end;
        }
        let mut slices = Vec::new();
        let mut at = 0usize;
        while at < length {
            let begin = at + next(60);
            let end = (begin + 1 + next(120)).min(length);
            if begin >= end {
                break;
            }
            slices.push((begin, end));
            at = end + 1;
        }
        for parts in [&[(0, length)][..], &slices] {
            let mut found = letters.clone();
            mask_hard_letters(&mut found, &masks, parts, |at| 1 + at);
            assert_eq!(found, model(&letters, &masks, parts), "{masks:?} {parts:?}");
        }
    }

    // Ranges that hold the first mask alone, the last alone, the letters between two masks, and
    // those that start at a mask's end or end at its start.
    let letters = vec![1u8; 102];
    let masks = [(0u32, 5u32), (20, 30), (40, 45), (90, 100)];
    for (part, want) in [
        ((0usize, 10usize), Some((0usize, 5usize))),
        ((3, 20), Some((3, 5))),
        ((5, 20), None),
        ((30, 40), None),
        ((30, 90), Some((40, 45))),
        ((44, 60), Some((44, 45))),
        ((50, 100), Some((90, 100))),
        ((99, 100), Some((99, 100))),
    ] {
        let mut expected = letters.clone();
        if let Some((from, to)) = want {
            expected[1 + from..1 + to].fill(10);
        }
        let mut found = letters.clone();
        mask_hard_letters(&mut found, &masks, &[part], |at| 1 + at);
        assert_eq!(found, expected, "{part:?}");
    }

    let database = open_dbmask("a5");
    let stored = database.db.read_sequence(0).unwrap();
    let length = stored.nucleotide_len(0).unwrap();
    let whole = stored.nucleotide_blastna(0).unwrap();
    let masked =
        |position: usize| (1000..1100).contains(&position) || (2000..2024).contains(&position);
    // The traceback's letters (EXPERIMENT LOSAT_X_BNTBRANGE: a sequence of at least
    // `x_tb_range_min` bases that is not damaged is decoded in the ranges of its kept HSPs first;
    // this one is shorter than the default 1 Mi, so its ranges run with `LOSAT_X_BNTBRANGEMIN=0`):
    // on the ranges of a span over the whole sequence, on those of its read after the traceback on
    // the ranges of an empty span met a fence, and on the whole sequence after the traceback on the
    // ranges of no read met one too. `calls` counts the tracebacks on the whole sequence and on the
    // ranges, the first `fences` of which meet a fence.
    for fences in [0, 1, 2] {
        let calls = [AtomicUsize::new(0), AtomicUsize::new(0)];
        let found = crate::utils::threading::with_search_pool(1, "blastn", |pool| {
            traceback_listed(
                &database,
                true,
                Some(11),
                pool,
                false,
                vec![(0u32, ())],
                &|| (),
                &|_: &mut (), _: u32, subject: BlastnSubjectRef<'_>, _: &()| {
                    let before =
                        calls[usize::from(subject.x_fenced.is_some())].fetch_add(1, Relaxed);
                    if let (true, Some(fenced)) = (before < fences, subject.x_fenced) {
                        fenced.store(true, Relaxed);
                        return None;
                    }
                    let blastna = subject.blastna.expect("the traceback's letters");
                    let (letters, first) = blastna.around(0, length).expect("held");
                    assert_eq!(first, 0);
                    Some(letters.to_vec())
                },
                &|_: &()| match fences {
                    0 => vec![(0, length)],
                    1 => vec![(0, 0)],
                    _ => Vec::new(),
                },
                &|_: &(), bases: usize| {
                    assert_eq!(bases, length);
                    match fences {
                        2 => Vec::new(),
                        _ => vec![(0, bases)],
                    }
                },
                &|kept: &()| vec![*kept],
            )
        })
        .unwrap();
        // The paths taken: the ranges (after a fence those of the reads, after a second one the
        // whole sequence), or below the minimum or with `LOSAT_X_BNTBRANGE=0` the whole sequence
        // only.
        let ranged = super::super::x_bn_tb_range() && length >= super::super::x_tb_range_min();
        let want = match (ranged, fences) {
            (true, 0) => [0, 1],
            (true, 1) => [0, 2],
            (true, _) => [1, 2],
            (false, _) => [1, 0],
        };
        assert_eq!(
            calls.each_ref().map(|c| c.load(Relaxed)),
            want,
            "{fences} fences"
        );
        assert_eq!(found.len(), 1, "{fences} fences");
        assert_eq!(found[0].len(), length, "{fences} fences");
        for (position, &code) in found[0].iter().enumerate() {
            let want = if masked(position) {
                10
            } else {
                whole[1 + position]
            };
            assert_eq!(code, want, "{fences} fences, position {position}");
        }
    }
    // The ranged decode: slices across both masks and between them, fences kept.
    let ranges = [(900usize, 1050usize), (1080, 1500), (1990, 2010)];
    let pieces = crate::seqdb::BasePieces::whole(length);
    let mut ranged = stored
        .x_nucleotide_blastna_ranges(0, &ranges, &pieces, true)
        .unwrap();
    let before = ranged.clone();
    mask_hard_letters(&mut ranged, &[(1000, 1100), (2000, 2024)], &ranges, |at| at);
    for position in 0..length {
        let decoded = ranges
            .iter()
            .any(|&(from, to)| (from..to).contains(&position));
        let want = if decoded && masked(position) {
            10
        } else {
            before[position]
        };
        assert_eq!(ranged[position], want, "position {position}");
    }
}

/// The nucleotide database that `losat makeblastdb` makes of `fasta` in `dir`.
fn made_database(dir: &std::path::Path, fasta: &[u8]) -> BlastnDatabase {
    let out = dir.join("made");
    let args = crate::writedb::makeblastdb::MakedbArgs {
        input: std::ffi::OsString::from("-"),
        input_type: "fasta".to_string(),
        dbtype: "nucl".to_string(),
        title: Some(std::ffi::OsString::from("made")),
        out: Some(out.as_os_str().to_os_string()),
        blastdb_version: 5,
        max_file_sz: std::ffi::OsString::from("1GB"),
        metadata_output_prefix: None,
        oid_masks: None,
        logfile: None,
        parse_seqids: false,
        hash_index: false,
        taxid: None,
        taxid_map: None,
        mask_data: None,
        mask_id: None,
        mask_desc: None,
        gi_mask: false,
        gi_mask_name: None,
        randomize: false,
    };
    let now = crate::writedb::time::LocalTime {
        year: 2026,
        month: 12,
        day: 26,
        hour: 12,
        minute: 0,
        second: 0,
        unix_seconds: 1_798_254_000,
    };
    let (mut input, mut log, mut messages) = (fasta, Vec::new(), Vec::new());
    let status = crate::writedb::makeblastdb::run_with(
        &args,
        &ApplicationSettings::default(),
        Some(&now),
        crate::writedb::Platform::host(),
        &mut input,
        &mut log,
        &mut messages,
    );
    assert_eq!(status, 0, "{}", String::from_utf8_lossy(&messages));
    BlastnDatabase::open(out.to_str().unwrap(), &ApplicationSettings::default()).unwrap()
}

/// The letters `read` of a traced sequence; `None` where a fence lies in them, or where no piece of
/// the sequence holds them all (a piece that ends inside the sequence ends with a fence).
fn read_without_fence(blastna: TracedLetters<'_>, read: (usize, usize)) -> Option<&[u8]> {
    let (letters, first) = blastna.around(read.0, read.1)?;
    let letters = &letters[read.0 - first..read.1 - first];
    (!letters.contains(&crate::seqdb::FENCE_SENTRY)).then_some(letters)
}

/// An item of the kept HSPs of `a_fenced_sequence_is_traced_again_on_its_read_spans_not_whole`:
/// its HSP's span, what its traceback reads, and what `reads` says that it reads.
struct FenceItem {
    span: (usize, usize),
    read: (usize, usize),
    claimed: (usize, usize),
}

// No NCBI counterpart (EXPERIMENT LOSAT_X_BNTBRANGE; NCBI reads the whole sequence again after a
// fence, blast_traceback.c:1640-1688): a sequence longer than the default minimum, with ambiguity
// codes inside and around the reads, is traced on the ranges of its HSPs' spans; when a read
// passes them it is traced again on the ranges of what its HSPs read, not on the whole sequence,
// and only where that is not all they read is it traced on the whole sequence. The letters read
// are those of the whole decode each time. `calls` counts the tracebacks on the whole sequence and
// on the ranges.
#[test]
fn a_fenced_sequence_is_traced_again_on_its_read_spans_not_whole() {
    const LENGTH: usize = 1_100_000;
    let mut seed = 0xFE9C_E4A9_2026_1226u64;
    let mut next = |bound: usize| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed % bound as u64) as usize
    };
    let mut letters: Vec<u8> = (0..LENGTH).map(|_| b"ACGT"[next(4)]).collect();
    // Runs of N inside the reads below (around the middle and at both ends) and elsewhere.
    let mut runs = vec![
        (0usize, 40usize),
        (3_000, 300),
        (8_900, 200),
        (490_900, 250),
        (495_000, 1_500),
        (500_700, 60),
        (505_000, 400),
        (511_900, 300),
        (LENGTH - 9_100, 200),
        (LENGTH - 5_000, 700),
        (LENGTH - 30, 30),
    ];
    runs.extend((0..10).map(|_| (20_000 + next(400_000), 1 + next(500))));
    for (from, bases) in runs {
        letters[from..from + bases].fill(b'N');
    }
    for from in [4_500, 498_000, 501_000, 509_000, 700_000, LENGTH - 7_000] {
        letters[from..from + 10].copy_from_slice(b"RYKMSWBDHV");
    }
    let mut fasta = b">long\n".to_vec();
    for line in letters.chunks(100) {
        fasta.extend_from_slice(line);
        fasta.push(b'\n');
    }
    let dir = temp_dir("fencerange");
    let database = made_database(&dir, &fasta);
    let whole = {
        let stored = database.db.read_sequence(0).unwrap();
        assert_eq!(stored.nucleotide_len(0).unwrap(), LENGTH);
        stored.nucleotide_blastna(0).unwrap()
    };

    let middle = (500_000usize, 502_000usize);
    let around = |bases: usize| (middle.0 - bases, middle.1 + bases);
    let item = |span, read, claimed| FenceItem {
        span,
        read,
        claimed,
    };
    let (first, last) = ((0, 9_000), (LENGTH - 9_000, LENGTH));
    let cases = [
        // A read inside NCBI's ranges, one past them, both ends' reads past them, and a read past
        // what `reads` says.
        vec![item(middle, around(10), around(10))],
        vec![item(middle, around(10_000), around(10_000))],
        vec![
            item((0, 2_000), first, first),
            item((LENGTH - 2_000, LENGTH), last, last),
        ],
        vec![item(middle, around(10_000), middle)],
    ];
    let ranged = super::super::x_bn_tb_range() && LENGTH >= super::super::x_tb_range_min();
    for (case, kept) in cases.into_iter().enumerate() {
        // Whether a read passes the ranges of `spans`.
        let fenced = |spans: Vec<(usize, usize)>| {
            let ranges = shared::x_partial_ranges(spans, LENGTH);
            kept.iter().any(|item| {
                !ranges
                    .iter()
                    .any(|range| range.0 <= item.read.0 && item.read.1 <= range.1)
            })
        };
        let first = fenced(kept.iter().map(|item| item.span).collect());
        let again = first && fenced(kept.iter().map(|item| item.claimed).collect());
        if case == 1 {
            assert!(first && !again, "the case of a second trace on the reads");
        }
        let want = match (ranged, first, again) {
            (false, ..) => [1, 0],
            (true, false, _) => [0, 1],
            (true, true, false) => [0, 2],
            (true, true, true) => [1, 2],
        };
        let read: Vec<Vec<u8>> = kept
            .iter()
            .map(|item| whole[1 + item.read.0..1 + item.read.1].to_vec())
            .collect();
        let calls = [AtomicUsize::new(0), AtomicUsize::new(0)];
        let found = crate::utils::threading::with_search_pool(1, "blastn", |pool| {
            traceback_listed(
                &database,
                true,
                None,
                pool,
                false,
                vec![(0u32, kept)],
                &|| (),
                &|_: &mut (), _: u32, subject: BlastnSubjectRef<'_>, kept: &Vec<FenceItem>| {
                    calls[usize::from(subject.x_fenced.is_some())].fetch_add(1, Relaxed);
                    let blastna = subject.blastna.expect("the traceback's letters");
                    let mut letters = Vec::new();
                    for item in kept {
                        let Some(read) = read_without_fence(blastna, item.read) else {
                            let fenced = subject.x_fenced.expect("a fence on ranges only");
                            fenced.store(true, Relaxed);
                            return None;
                        };
                        letters.push(read.to_vec());
                    }
                    Some(letters)
                },
                &|kept: &Vec<FenceItem>| kept.iter().map(|item| item.span).collect(),
                &|kept: &Vec<FenceItem>, length: usize| {
                    assert_eq!(length, LENGTH);
                    kept.iter().map(|item| item.claimed).collect()
                },
                // The lists: with none, or one, they are not traced in turn.
                &|_: &Vec<FenceItem>| Vec::new(),
            )
        })
        .unwrap();
        assert_eq!(
            calls.each_ref().map(|c| c.load(Relaxed)),
            want,
            "case {case}"
        );
        assert_eq!(found.len(), 1, "case {case}");
        assert!(found[0] == read, "case {case}: the letters read");
    }
}

/// The traceback in `a_fence_that_stops_an_extension_counts_where_ncbi_has_none` and
/// `lists_before_the_first_fenced_one_keep_ncbis_partial_fetch` of a kept HSP: its span, the
/// letters its alignment reads, those its extension reads, and what `reads` says.
#[derive(Clone)]
struct WalkItem {
    span: (usize, usize),
    aligned: (usize, usize),
    walked: (usize, usize),
    claimed: (usize, usize),
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:617-638
// A fence that stops the re-evaluation's extension counts on the second ranges, and on the first
// ones only where NCBI does not fetch in parts (a mean length below 2048): with NCBI's own partial
// fetch the first trace's result stands. `calls` lists the tracebacks: whether the subject has the
// flag of the alignments, and that of the extension.
#[test]
fn a_fence_that_stops_an_extension_counts_where_ncbi_has_none() {
    const LENGTH: usize = 1_100_000;
    let mut long = b">long\n".to_vec();
    long.extend((0..LENGTH).map(|at| b"ACGT"[(at / 5 + at / 7 + at) % 4]));
    long.push(b'\n');
    let mut many = long.clone();
    for i in 0..600 {
        many.extend_from_slice(format!(">short{i}\nACGTTGCAAC\n").as_bytes());
    }
    let ranged = super::super::x_bn_tb_range() && LENGTH >= super::super::x_tb_range_min();
    let middle = (500_000usize, 502_000usize);
    let around = |bases: usize| (middle.0 - bases, middle.1 + bases);
    let (first, first_walk) = ((true, false), (true, true));
    let (second, whole) = ((true, true), (false, false));
    // The bases that the alignment, the extension and `reads` pass the HSP's span by, and the
    // tracebacks with NCBI's partial fetch and without it.
    let cases = [
        // No fence met.
        ((10, 10, 10), vec![first], vec![first_walk]),
        // The extension meets one on the first ranges.
        ((10, 10_000, 10_000), vec![first], vec![first_walk, second]),
        // The alignment meets one there, and nothing meets one on the second ranges.
        (
            (10_000, 10_000, 10_000),
            vec![first, second],
            vec![first_walk, second],
        ),
        // The alignment meets one on the first ranges, the extension one on the second.
        (
            (10_000, 20_000, 10_000),
            vec![first, second, whole],
            vec![first_walk, second, whole],
        ),
    ];
    for (tag, fasta, partial) in [("walk-parts", long, true), ("walk-whole", many, false)] {
        let dir = temp_dir(tag);
        let database = made_database(&dir, &fasta);
        assert_eq!(database.db.supports_partial_fetching().unwrap(), partial);
        for ((aligned, walked, claimed), in_parts, at_once) in &cases {
            let kept = WalkItem {
                span: middle,
                aligned: around(*aligned),
                walked: around(*walked),
                claimed: around(*claimed),
            };
            let calls = std::sync::Mutex::new(Vec::new());
            let found = crate::utils::threading::with_search_pool(1, "blastn", |pool| {
                traceback_listed(
                    &database,
                    true,
                    None,
                    pool,
                    false,
                    vec![(0u32, kept)],
                    &|| (),
                    &|_: &mut (), _: u32, subject: BlastnSubjectRef<'_>, kept: &WalkItem| {
                        let flags = (subject.x_fenced.is_some(), subject.x_walk_fenced.is_some());
                        calls.lock().unwrap().push(flags);
                        assert!(subject.x_walk_ends.is_empty(), "one list has no such ends");
                        let blastna = subject.blastna.expect("the traceback's letters");
                        let fence = |read| read_without_fence(blastna, read).is_none();
                        if fence(kept.aligned) {
                            let fenced = subject.x_fenced.expect("a fence on ranges only");
                            fenced.store(true, Relaxed);
                            return None;
                        }
                        let stopped = fence(kept.walked);
                        if let (true, Some(fenced)) = (stopped, subject.x_walk_fenced) {
                            fenced.store(true, Relaxed);
                        }
                        Some(stopped)
                    },
                    &|kept: &WalkItem| vec![kept.span],
                    &|kept: &WalkItem, _: usize| vec![kept.claimed],
                    // The lists: with none, or one, they are not traced in turn.
                    &|_: &WalkItem| Vec::new(),
                )
            })
            .unwrap();
            let case = format!("{tag} {aligned} {walked} {claimed}");
            let unranged = vec![whole];
            let want = match (ranged, partial) {
                (false, _) => &unranged,
                (true, true) => in_parts,
                (true, false) => at_once,
            };
            assert_eq!(&*calls.lock().unwrap(), want, "{case}");
            // The result kept is that of an extension that a fence stopped only where NCBI's is.
            let ncbis = ranged && partial && *aligned == 10 && *walked > 10;
            assert_eq!(found, [ncbis], "{case}");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1640-1688
// NCBI traces the lists of a sequence in turn on its partial fetch; from the first list whose
// alignment meets a fence on, it traces them on the whole sequence, and a list before keeps an
// extension that the fence stopped. The kept HSPs are one per list, in NCBI's order; each result
// says whether a fence stopped its extension.
#[test]
fn lists_before_the_first_fenced_one_keep_ncbis_partial_fetch() {
    const LENGTH: usize = 1_100_000;
    let mut fasta = b">long\n".to_vec();
    fasta.extend((0..LENGTH).map(|at| b"ACGT"[(at / 5 + at / 7 + at) % 4]));
    fasta.push(b'\n');
    let dir = temp_dir("walk-lists");
    let database = made_database(&dir, &fasta);
    assert!(database.db.supports_partial_fetching().unwrap());
    let ranged = super::super::x_bn_tb_range() && LENGTH >= super::super::x_tb_range_min();
    // An HSP at `at`, and the bases that its alignment and its extension pass its span by; `reads`
    // says `claimed`.
    let item = |at: usize, aligned: usize, walked: usize, claimed: usize| {
        let around = |bases: usize| (at - bases, at + 2_000 + bases);
        WalkItem {
            span: around(0),
            aligned: around(aligned),
            walked: around(walked),
            claimed: around(claimed),
        }
    };
    // Its extension passes the first ranges, on the second ones only, or on neither.
    let walks = item(300_000, 10, 10_000, 10_000);
    let walks_far = item(300_000, 10, 20_000, 10_000);
    let stays = item(300_000, 10, 10, 10_000);
    // Its alignment passes the first ranges.
    let fenced = item(700_000, 10_000, 10_000, 10_000);
    // A traceback: the HSPs, and whether the subject has the flag of the alignments, that of the
    // extension, and the first ranges' ends.
    let first = |hsps: usize| (hsps, true, false, false);
    let second = |hsps: usize| (hsps, true, true, true);
    let whole = |hsps: usize| (hsps, false, false, false);
    let cases = [
        // The first list keeps NCBI's stop at the fence.
        (
            "walks, fenced",
            vec![walks.clone(), fenced.clone()],
            vec![first(2), second(2), first(1), first(1), whole(1)],
            vec![true, false],
        ),
        // So it does where a fence of the second ranges stops the extension there.
        (
            "walks far, fenced",
            vec![walks_far, fenced.clone()],
            vec![first(2), second(2), first(1), first(1), whole(1)],
            vec![true, false],
        ),
        // The list after the fenced one is traced on the whole sequence.
        (
            "fenced, walks",
            vec![fenced.clone(), walks.clone()],
            vec![first(2), second(2), first(1), whole(1), whole(1)],
            vec![false, false],
        ),
        // No extension passes the first ranges: the second trace stands.
        (
            "stays, stays, fenced",
            vec![stays.clone(), stays, item(700_000, 10_000, 10, 10_000)],
            vec![first(3), second(3)],
            vec![false, false, false],
        ),
        // No alignment meets a fence: NCBI's partial fetch stands for every list.
        (
            "walks, walks",
            vec![walks.clone(), walks],
            vec![first(2)],
            vec![true, true],
        ),
    ];
    for (case, kept, calls_wanted, stops) in cases {
        let hsps = kept.len();
        let calls = std::sync::Mutex::new(Vec::new());
        let found = crate::utils::threading::with_search_pool(1, "blastn", |pool| {
            traceback_listed(
                &database,
                true,
                None,
                pool,
                false,
                vec![(0u32, kept)],
                &|| (),
                &|_: &mut (), _: u32, subject: BlastnSubjectRef<'_>, kept: &Vec<WalkItem>| {
                    calls.lock().unwrap().push((
                        kept.len(),
                        subject.x_fenced.is_some(),
                        subject.x_walk_fenced.is_some(),
                        !subject.x_walk_ends.is_empty(),
                    ));
                    let blastna = subject.blastna.expect("the traceback's letters");
                    let fence = |read| read_without_fence(blastna, read).is_none();
                    if kept.iter().any(|item| fence(item.aligned)) {
                        let fenced = subject.x_fenced.expect("a fence on ranges only");
                        fenced.store(true, Relaxed);
                        return None;
                    }
                    let stopped = |item: &WalkItem| fence(item.walked);
                    // An extension that a fence stopped did not pass it.
                    let crosses = |item: &WalkItem| {
                        !stopped(item)
                            && x_fence::x_walk_crosses(
                                subject.x_walk_ends,
                                item.aligned,
                                item.walked,
                            )
                    };
                    if let Some(fenced) = subject.x_walk_fenced {
                        if kept.iter().any(|item| stopped(item) || crosses(item)) {
                            fenced.store(true, Relaxed);
                        }
                    }
                    Some(kept.iter().map(stopped).collect::<Vec<bool>>())
                },
                &|kept: &Vec<WalkItem>| kept.iter().map(|item| item.span).collect(),
                &|kept: &Vec<WalkItem>, _: usize| kept.iter().map(|item| item.claimed).collect(),
                &|kept: &Vec<WalkItem>| kept.iter().map(|item| vec![item.clone()]).collect(),
            )
        })
        .unwrap();
        let (calls_wanted, stops) = if ranged {
            (calls_wanted, stops)
        } else {
            (vec![whole(hsps)], vec![false; hsps])
        };
        assert_eq!(*calls.lock().unwrap(), calls_wanted, "{case}");
        assert_eq!(found.concat(), stops, "{case}");
    }
}

// No NCBI counterpart: the letter before a range or after it is the fence that an extension on the
// range alone stops at.
#[test]
fn an_extension_crosses_the_ends_of_ranges_that_hold_a_fence() {
    let ranges = [(100, 200), (300, 400), (500, 600)];
    let crosses = |before, after| x_fence::x_walk_crosses(&ranges, before, after);
    // Up to the end of its range on both sides, and no extension.
    assert!(!crosses((320, 380), (300, 400)));
    assert!(!crosses((300, 400), (300, 400)));
    // One letter past the start, and one past the end, also from the end itself.
    assert!(crosses((320, 380), (299, 380)));
    assert!(crosses((300, 380), (299, 380)));
    assert!(crosses((320, 380), (320, 401)));
    assert!(crosses((320, 400), (320, 401)));
    // The first and the last range, and a trimmed HSP that is extended on its other side.
    assert!(crosses((150, 160), (99, 160)));
    assert!(crosses((550, 560), (550, 601)));
    assert!(crosses((320, 380), (330, 401)));
    assert!(!crosses((320, 380), (330, 370)));
    // No ranges, no fence.
    assert!(!x_fence::x_walk_crosses(&[], (320, 380), (0, 1_000)));
}

#[test]
fn a_masked_search_reads_each_sequence_s_masks() {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/db_search/dbmask/edge1")
        .to_str()
        .unwrap()
        .to_string();
    let database = BlastnDatabase::open(&path, &ApplicationSettings::default()).unwrap();
    let block = database.db.x_block_range(0, 5).unwrap();
    assert_eq!((block.first, block.end), (0, 5));
    let mut masks = MaskBlock::default();
    let mut ranges = Vec::new();
    database
        .seq_ranges_into(block, 4, 11, MaskKind::Soft, 1200, &mut masks, &mut ranges)
        .unwrap();
    assert_eq!(ranges, [(0, 600), (700, 100), (200, 1200)]);
    // Sequence 0 has no masks of algorithm 11.
    database
        .seq_ranges_into(block, 0, 11, MaskKind::Soft, 3000, &mut masks, &mut ranges)
        .unwrap();
    assert_eq!(ranges, [(0, 3000)]);
    // Another algorithm reads the block again.
    database
        .seq_ranges_into(block, 4, 15, MaskKind::Soft, 1200, &mut masks, &mut ranges)
        .unwrap();
    assert_eq!(ranges, [(0, 301), (302, 500), (503, 703), (706, 1200)]);
    // A block of one sequence gives its masks alike.
    let one = database.db.x_block_range(4, 5).unwrap();
    database
        .seq_ranges_into(one, 4, 11, MaskKind::Hard, 1200, &mut masks, &mut ranges)
        .unwrap();
    // The hard ranges are the complement as it is (only soft ranges are clamped).
    assert_eq!(ranges, [(0, 600), (700, 100), (200, 1200)]);
    let shown = database.display_masks(4, 12, &mut masks).unwrap();
    assert_eq!(shown, [(100, 300), (200, 400)]);
}

// DECISIONS 3 Q8 of line DBID: NCBI's choice of the Seq-ids of a database with parsed
// Seq-ids depends on SEQ_ID_PREFER_ACCESSION_OVER_GI and SEQ_ID_AVOID_GI. The refusal comes where
// NCBI makes its formatter (`read_at_formatter`, line D35-E1): the opening reads no header.
#[test]
fn a_seq_id_variable_refuses_a_database_with_parsed_seqids_only() {
    let path = |name: &str| {
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join(name)
            .to_str()
            .expect("fixture path is UTF-8")
            .to_string()
    };
    let open_restricted = |name: &str, settings: &ApplicationSettings| {
        BlastnDatabase::open_restricted(
            name,
            settings,
            None,
            None,
            &mut crate::report::archive::RunDiagnostics::new(&mut std::io::sink(), None),
            crate::blastinput::app::Program::Blastn,
            None,
        )
    };
    let settings = ApplicationSettings {
        seq_id_rank_variable: Some("SEQ_ID_PREFER_ACCESSION_OVER_GI"),
        ..ApplicationSettings::default()
    };
    let parsed = path("tests/db_search/ids/nucl_v5");
    assert!(
        BlastnDatabase::open(&parsed, &ApplicationSettings::default())
            .expect("a database with parsed Seq-ids opens")
            .parsed_seqids()
    );
    let database = open_restricted(&parsed, &settings)
        .expect("the opening of a database with parsed Seq-ids reads no header");
    let Err(error) = database.read_at_formatter() else {
        panic!("a database with parsed Seq-ids was read with SEQ_ID_PREFER_ACCESSION_OVER_GI")
    };
    assert_eq!(
        format!("{error:#}"),
        "the environment variable SEQ_ID_PREFER_ACCESSION_OVER_GI, which changes the Seq-ids that NCBI BLAST+ chooses for a database with parsed Seq-ids, is not supported by LOSAT's BLASTN"
    );
    let unparsed = open_restricted(&path("tests/seqdb/db/nucl_v4"), &settings)
        .expect("a database without parsed Seq-ids opens with SEQ_ID_PREFER_ACCESSION_OVER_GI");
    unparsed
        .read_at_formatter()
        .expect("a database without parsed Seq-ids is read with SEQ_ID_PREFER_ACCESSION_OVER_GI");
    assert!(!unparsed.parsed_seqids());
}

/// LOSAT/tests/seqdb/expected/nucl_mv.entries.tsv (blastdbcmd): the lengths, letters and
/// titles in ordinal order.
fn entries() -> Vec<(usize, String, String)> {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/seqdb/expected/nucl_mv.entries.tsv");
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            (
                fields[1].parse().unwrap(),
                fields[3].to_string(),
                fields[4].to_string(),
            )
        })
        .collect()
}

/// A temporary directory of this test (removed by the test).
fn temp_dir(tag: &str) -> crate::utils::test_dir::TempDir {
    crate::utils::test_dir::TempDir::unique(&format!("blastn-db-{tag}"))
}

fn test_hsp(s_idx: u32, raw_score: i32) -> BlastnHsp {
    BlastnHsp {
        identity: 100.0,
        length: 10,
        mismatch: 0,
        gapopen: 0,
        q_start: 1,
        q_end: 10,
        s_start: 1,
        s_end: 10,
        e_value: 1e-5,
        bit_score: 30.0,
        num_ident: 10,
        query_frame: 1,
        query_length: 20,
        q_idx: 0,
        s_idx,
        raw_score,
        internal_q_offset_0: 0,
        internal_q_end_0: 10,
        internal_s_offset_0: 0,
        internal_s_end_0: 10,
        internal_query_context_offset: 0,
        gap_info: None,
        num_positives: 10,
    }
}

fn hit_list(lists: Vec<(u32, f64)>, count: usize) -> Option<BlastnHitList> {
    let mut hit_list = BlastnHitList::new(10);
    hit_list.hsplist_array = lists
        .into_iter()
        .map(|(oid, best_evalue)| BlastnHspList {
            oid,
            query_index: 0,
            hsps: vec![test_hsp(oid, 60)],
            best_evalue,
        })
        .collect();
    hit_list.hsplist_count = count;
    Some(hit_list)
}

// Review 2 of line DBID pfoff-3, L5: BLASTN's model of what one query's pairwise report reads
// (`pairwise_read_order` of its hit list) is the writer's group of the rows that
// `pairwise::pairwise_hits` makes of that list (`x_pairwise_par::writer_reads`), for every
// sort and count; the rows name each subject by its rank, here its ordinal id.
#[test]
fn the_pairwise_reads_are_those_of_the_writers_rows() {
    use crate::algorithm::blastn::pairwise::{pairwise_hits, DisplayMasks, Rows};
    use crate::blastinput::fasta_reader::FastaRecord;
    let hsp = |s_idx: u32, bits: f64, e_value: f64, num_ident: usize, from: usize| {
        let mut hsp = test_hsp(s_idx, (bits * 2.0) as i32);
        (hsp.bit_score, hsp.e_value, hsp.num_ident) = (bits, e_value, num_ident);
        (hsp.q_start, hsp.q_end) = (from + 1, from + 10);
        (hsp.internal_q_offset_0, hsp.internal_q_end_0) = (from as i32, from as i32 + 10);
        hsp
    };
    let list = |oid: u32, hsps: Vec<BlastnHsp>| BlastnHspList {
        oid,
        query_index: 0,
        best_evalue: hsps[0].e_value,
        hsps,
    };
    let mut hit_list = BlastnHitList::new(10);
    hit_list.hsplist_array = vec![
        list(0, vec![hsp(0, 40.0, 1e-9, 4, 6), hsp(0, 30.0, 1e-7, 9, 0)]),
        list(1, vec![hsp(1, 60.0, 1e-12, 2, 3)]),
        list(2, vec![hsp(2, 35.0, 1e-8, 10, 1), hsp(2, 20.0, 1e-3, 8, 9)]),
    ];
    hit_list.hsplist_count = 3;
    let hit_lists = [Some(hit_list)];
    let letters = b"ACGTACGTTGCAACGTTGCAAGGTCC";
    let queries = [FastaRecord::new("q", b"q", letters)];
    let subjects: Vec<FastaRecord> = (0..3)
        .map(|_| FastaRecord::new("s", b"s", letters))
        .collect();
    let placements = crate::blastinput::seq_range::Placements::default();
    let masks = DisplayMasks {
        query: &[Vec::new()],
        query_offsets: &placements,
        subject: None,
        database: None,
    };
    let query_input = crate::blastinput::seq_range::QueryInput::whole(&queries);
    let rows = Rows::new(
        crate::algorithm::blastn::pairwise::QueryRecords::new(&queries, &query_input, &queries, 0),
        crate::algorithm::blastn::x_subject_store::SubjectLetters::new(&subjects, None),
        &masks,
        crate::report::record::SubjectNames::Records(&subjects),
        false,
    );
    let rows = pairwise_hits(&hit_lists, &rows, None, None).unwrap();
    for hits in [None, Some(0), Some(1), Some(2), Some(3), Some(4)] {
        for hsps in [None, Some(0), Some(1), Some(2), Some(3), Some(4)] {
            for (descriptions, alignments) in [(0, 0), (1, 2), (2, 1), (500, 500)] {
                let reading = crate::report::pairwise::PairwiseReading {
                    sort: crate::report::hit_sort::ReportSort { hits, hsps },
                    joining_sorts: [None; 2],
                    shown: crate::report::db_subject::Shown {
                        descriptions,
                        alignments,
                    },
                };
                assert_eq!(
                    pairwise_read_order(&hit_lists, |_| 0, false, reading, |_| None),
                    crate::report::x_pairwise_par::writer_reads(
                        &rows,
                        (|_, _| false, |_, _| false),
                        reading,
                        false,
                        None
                    ),
                    "{reading:?}"
                );
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1743-1766
// Line DBID item s7sort, review 2 note a: BLASTN's model joins two `-subject` records whose
// Seq-align ids match (`db_subject::records_joined_in_hit`) in one hit, as NCBI and
// the writer do: the ids alone decide (`db_subject::read_joins`), whether copies or not.
#[test]
fn the_pairwise_reads_join_matching_subject_records_in_one_hit() {
    let parsed = crate::report::db_subject::records_joined_in_hit();
    let reading = crate::report::pairwise::PairwiseReading {
        sort: crate::report::hit_sort::ReportSort::default(),
        joining_sorts: [None; 2],
        shown: crate::report::db_subject::Shown {
            descriptions: 500,
            alignments: 250,
        },
    };
    let reads = pairwise_read_order(
        &[hit_list(vec![(0, 1e-10), (1, 1e-9)], 2)],
        |_| 0,
        false,
        reading,
        |key| parsed[key as usize].as_deref(),
    );
    assert_eq!(reads.hits, [vec![0, 1]]);
}

// Review R2 finding 1: for an ungapped `-query_loc` search with one HSP lifted to >= 0 by the
// `-query_loc` shift and one HSP still below 0 in record coordinates, `blastn_hsp_scores` equals
// `HspScores::of` of the writer's shifted rows and `pairwise_read_order` matches `writer_reads`
// across every sort (including `-sorthits 4` query coverage and `-sorthsps 2`) and count.
#[test]
fn ungapped_query_loc_read_order_matches_writer_for_lifted_and_class_n_hsps() {
    use crate::algorithm::blastn::left_of_query::blastn_hsp_scores;
    use crate::algorithm::blastn::pairwise::{pairwise_hits, DisplayMasks, QueryRecords, Rows};
    use crate::algorithm::blastn::x_subject_store::SubjectLetters;
    use crate::blastinput::fasta_reader::FastaRecord;
    use crate::blastinput::seq_range::{Placements, QueryInput, RecordPlacement};
    use crate::report::hit_sort::HspScores;

    // Query record of 400 letters searched on `-query_loc 101-400` (offset = 100, searched = 300).
    let full_letters = vec![b'A'; 400];
    let full_query = FastaRecord::new("q", b"q", &full_letters);
    let searched_query = FastaRecord::new("q", b"q", &full_letters[100..400]);
    let full_queries = [full_query];
    let searched_queries = [searched_query];
    let subject_letters = vec![b'A'; 300];
    let subjects: Vec<FastaRecord> = (0..3)
        .map(|_| FastaRecord::new("s", b"s", &subject_letters))
        .collect();

    let offset = 100usize;
    let placements = Placements(vec![RecordPlacement {
        offset,
        length: 400,
    }]);
    let query_input = QueryInput {
        placements: placements.clone(),
        ordinals: vec![0],
        input_lengths: vec![400],
        skipped: vec![false],
        range_length: Some(300),
    };

    let make_ungapped = |s_idx: u32, bits: f64, q_off: i32, q_end: i32| {
        let len = (q_end - q_off) as usize;
        let mut hsp = test_hsp(s_idx, (bits * 2.0) as i32);
        hsp.bit_score = bits;
        hsp.e_value = 1e-10;
        hsp.length = len;
        hsp.num_ident = len;
        hsp.query_length = 300;
        hsp.internal_q_offset_0 = q_off;
        hsp.internal_q_end_0 = q_end;
        hsp.q_start = (q_off + 1).max(0) as usize;
        hsp.q_end = q_end.max(0) as usize;
        hsp.s_start = 1;
        hsp.s_end = len;
        hsp.internal_s_offset_0 = 0;
        hsp.internal_s_end_0 = len;
        hsp.gap_info = None;
        hsp
    };

    // Subject 0: lifted HSP (start -5 -> +95 in record, len 60) + normal HSP (start 10 -> +110, len 40).
    // Subject 1: normal HSP (start 0 -> +100, len 50) + class N HSP (start -105 -> -5 in record, len 40, wraps -> empty).
    // Subject 2: class N HSP (start -250 -> -150 in record, len 30, non-wrapping unsigned range).
    let list = |oid: u32, hsps: Vec<BlastnHsp>| BlastnHspList {
        oid,
        query_index: 0,
        best_evalue: hsps[0].e_value,
        hsps,
    };
    let mut unshifted_hit_list = BlastnHitList::new(10);
    unshifted_hit_list.hsplist_array = vec![
        list(
            0,
            vec![
                make_ungapped(0, 50.0, -5, 55),
                make_ungapped(0, 45.0, 10, 50),
            ],
        ),
        list(
            1,
            vec![
                make_ungapped(1, 55.0, 0, 50),
                make_ungapped(1, 40.0, -105, -65),
            ],
        ),
        list(2, vec![make_ungapped(2, 48.0, -250, -220)]),
    ];
    unshifted_hit_list.hsplist_count = 3;
    let unshifted_lists = [Some(unshifted_hit_list.clone())];

    // Shift a copy as `run::shift_to_records` does before calling `pairwise_hits`.
    let mut shifted_hit_list = unshifted_hit_list;
    for hsp_list in &mut shifted_hit_list.hsplist_array {
        for hsp in &mut hsp_list.hsps {
            if hsp.seqalign_query_start() < 0 {
                let start = hsp.record_query_start(offset, true);
                let len = i64::from(hsp.internal_q_end_0) - i64::from(hsp.internal_q_offset_0);
                hsp.q_start = (start + 1).max(0) as usize;
                hsp.q_end = (start + len).max(0) as usize;
            } else {
                hsp.q_start += offset;
                hsp.q_end += offset;
            }
        }
    }
    let shifted_lists = [Some(shifted_hit_list)];
    let masks = DisplayMasks {
        query: &[Vec::new()],
        query_offsets: &placements,
        subject: None,
        database: None,
    };
    let rows_builder = Rows::new(
        QueryRecords::new(&searched_queries, &query_input, &full_queries, 0),
        SubjectLetters::new(&subjects, None),
        &masks,
        crate::report::record::SubjectNames::Records(&subjects),
        true,
    );
    let writer_rows = pairwise_hits(&shifted_lists, &rows_builder, None, None).unwrap();

    // Every HSP's model `HspScores` matches `HspScores::of` of the writer's row directly.
    let model_scores: Vec<HspScores> = unshifted_lists[0]
        .as_ref()
        .unwrap()
        .hsplist_array
        .iter()
        .flat_map(|list| &list.hsps)
        .map(|hsp| blastn_hsp_scores(hsp, offset, true))
        .collect();
    let writer_scores: Vec<HspScores> = writer_rows.iter().map(HspScores::of).collect();
    assert_eq!(model_scores, writer_scores);
    assert!(!writer_rows[0].query_left_of_record());
    assert!(writer_rows[3].query_left_of_record());
    assert!(writer_rows[4].query_left_of_record());

    for hits in [None, Some(0), Some(1), Some(2), Some(3), Some(4)] {
        for hsps in [None, Some(0), Some(1), Some(2), Some(3), Some(4)] {
            for (descriptions, alignments) in [(0, 0), (1, 2), (2, 1), (500, 500)] {
                let reading = crate::report::pairwise::PairwiseReading {
                    sort: crate::report::hit_sort::ReportSort { hits, hsps },
                    joining_sorts: [None; 2],
                    shown: crate::report::db_subject::Shown {
                        descriptions,
                        alignments,
                    },
                };
                assert_eq!(
                    pairwise_read_order(
                        &unshifted_lists,
                        |q| placements.offset(q),
                        true,
                        reading,
                        |_| None,
                    ),
                    crate::report::x_pairwise_par::writer_reads(
                        &writer_rows,
                        (|_, _| false, |_, _| false),
                        reading,
                        false,
                        None,
                    ),
                    "{reading:?}"
                );
            }
        }
    }
}

// NCBI BLAST+ 2.17.0 `blastdbcmd -info` of the fixture
// (LOSAT/tests/seqdb/expected/nucl_mv.info.tsv), and align_format_util.cpp:385-391.
#[test]
fn database_numbers_come_from_the_index_files() {
    let database = open("nucl_mv");
    assert_eq!(database.metadata().db_num_seqs, 12);
    assert_eq!(database.metadata().db_len_total, 850);
    let shown = database.pairwise_database();
    assert_eq!(shown.definition, b"nucleotide in volumes");
    assert_eq!(shown.databases[0].date, b"Oct 12, 2026  4:12 PM");
    assert_eq!((shown.num_sequences, shown.total_letters), (12, 850));
    assert_eq!(database.name(), fixture("nucl_mv").as_bytes());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:904-911
// An alias file's `LENGTH` of 2^32 letters or more over the 16 sequences of
// `tests/db_search/taxfilter/tfn` (`tests/db_search/dbcounts`, rows db.cnt.l4295.bn and
// db.cnt.avg2p32.bn) is NCBI's `Int8` on every target, wasm32's 32-bit `usize` included: the
// database opens and the statistics and the reports read the whole total.
#[test]
fn totals_of_2_to_the_32_letters_or_more_are_held_whole() {
    for (name, total) in [
        ("l4295", 4_294_967_296_000_000_000),
        ("l4294", 4_294_967_295_999_999_999),
        ("avg2p32", 68_719_476_736),
    ] {
        assert!(total > i64::from(u32::MAX), "{name}");
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/dbcounts")
            .join(name);
        let database =
            BlastnDatabase::open(path.to_str().unwrap(), &ApplicationSettings::default())
                .unwrap_or_else(|error| panic!("{name}: {error:#}"));
        let metadata = database.metadata();
        assert_eq!(
            (metadata.db_len_total, metadata.db_num_seqs),
            (total, 16),
            "{name}"
        );
        let shown = database.pairwise_database();
        assert_eq!(
            (shown.num_sequences, shown.total_letters),
            (16, total),
            "{name}"
        );
    }
}

// blast_app_util.hpp:185-203 and seqdb.cpp:155-165: NCBI's errors with exit status 2,
// LOSAT's refusals in LOSAT's wording, naming BLASTN.
// (A path in an error text: Unix spelling.)
#[cfg(unix)]
#[test]
fn open_errors_are_ncbis_database_errors_or_losats_refusals() {
    let native = |error: anyhow::Error| {
        let native = error
            .downcast_ref::<NativeError>()
            .unwrap_or_else(|| panic!("not a native error: {error:#}"));
        (
            native.exit,
            String::from_utf8(native.message.clone()).unwrap(),
        )
    };
    let settings = ApplicationSettings::default();
    let Err(error) = BlastnDatabase::open("", &settings) else {
        panic!("an empty name opened")
    };
    assert_eq!(
        native(error),
        (
            2,
            "LOSAT database error: Database name is required.\n".to_string()
        )
    );
    // A protein database is not found as a nucleotide one.
    for name in ["no_such_database", "prot_v4"] {
        let Err(error) = BlastnDatabase::open(fixture(name), &settings) else {
            panic!("{name} opened")
        };
        let (exit, message) = native(error);
        assert_eq!(exit, 2);
        assert!(
            message.starts_with(
                "LOSAT database error: No alias or index file found for nucleotide database ["
            ),
            "{message}"
        );
    }
    // The reader's refusals name the running application.
    let error = database_error(
        SeqDbError::Unsupported {
            path: "/data/db.nal".into(),
            message: "the alias file filters sequences".to_string(),
        },
        "BLASTN",
    );
    assert!(error.downcast_ref::<NativeError>().is_none());
    assert!(
        format!("{error:#}").ends_with("; this database is not supported by LOSAT's BLASTN"),
        "{error:#}"
    );
    let read = search_read_error(
        SeqDbError::Open {
            path: "/data/db.nsq".into(),
            source: std::io::Error::from_raw_os_error(13),
        },
        "BLASTN",
    )
    .downcast::<PreliminaryReadError>()
    .expect("NCBI's error of the search stage");
    assert_eq!(
        read.to_string(),
        "LOSAT engine error: Database memory map file error"
    );
}

/// A subject's whole stored bytes, as the preliminary stage reads them (`SubjectPacked::whole`).
fn whole_packed(subject: &BlastnSubjectRef<'_>) -> Vec<u8> {
    subject
        .packed
        .whole(&mut None)
        .expect("the subject's stored bytes")
        .to_vec()
}

/// A kernel that records what it is given and keeps every third sequence.
fn recording_kernel(
    seen: &std::sync::Mutex<Vec<(u32, usize, Vec<u8>)>>,
) -> impl Fn(&mut u32, u32, BlastnSubjectRef<'_>) -> Option<u32> + Sync + Send + '_ {
    move |calls, ordinal, subject| {
        *calls += 1;
        assert!(subject.letters.is_none() && subject.blastna.is_none());
        seen.lock()
            .unwrap()
            .push((ordinal, subject.length, whole_packed(&subject)));
        (ordinal % 3 == 0).then_some(ordinal)
    }
}

fn run_blocks(
    database: &BlastnDatabase,
    threads: usize,
    block_bytes: u64,
) -> (Vec<(u32, usize, Vec<u8>)>, Vec<u32>) {
    let seen = std::sync::Mutex::new(Vec::new());
    let mut merged = Vec::new();
    crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
        search_blocks_of(
            database,
            pool,
            threads > 1,
            BlockCut::all(block_bytes),
            2,
            &|_| 0u32,
            &recording_kernel(&seen),
            &mut |ordinal, kept| {
                assert_eq!(ordinal, kept);
                merged.push(ordinal);
            },
        )
    })
    .unwrap();
    let mut seen = seen.into_inner().unwrap();
    seen.sort_by_key(|entry| entry.0);
    (seen, merged)
}

// blast_engine.c:1407-1426 (the sequences in the order of their ordinal ids) and
// blast_engine.c:1401-1405 (the stored 2-bit data): the block driver gives the kernel
// every sequence once with its stored data, and merges what it keeps in ordinal order,
// whatever the block size and the thread count, across the six volumes of the fixture.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn blocks_give_every_sequence_once_and_merge_in_ordinal_order() {
    let database = open("nucl_mv");
    let single = open("nucl_v4");
    let entries = entries();
    let (reference, merged) = run_blocks(&database, 1, u64::MAX);
    assert_eq!(reference.len(), 12);
    for (ordinal, (seen_ordinal, length, packed)) in reference.iter().enumerate() {
        assert_eq!(*seen_ordinal as usize, ordinal);
        assert_eq!(*length, entries[ordinal].0, "sequence {ordinal}");
        // The stored layout of the subject set's packed letters: length / 4 + 1 bytes,
        // the count of the last byte's bases in its two low bits.
        assert_eq!(packed.len(), length / 4 + 1, "sequence {ordinal}");
        assert_eq!(usize::from(packed[length / 4] & 3), length % 4);
    }
    assert_eq!(merged, [0, 3, 6, 9]);
    assert_eq!(run_blocks(&single, 1, u64::MAX).0, reference);
    for threads in [1usize, 2, 4] {
        for block_bytes in [1u64, 16, 64, 1 << 20] {
            for db in [&database, &single] {
                let (seen, order) = run_blocks(db, threads, block_bytes);
                assert_eq!(
                    seen, reference,
                    "{threads} threads, blocks of {block_bytes}"
                );
                assert_eq!(order, merged, "{threads} threads, blocks of {block_bytes}");
            }
        }
    }
}

// blast_traceback.c:819-828 and 1567-1573: the traceback reads each listed sequence
// again by ordinal id, in BLASTNA with its ambiguity codes (on its ranges, after a fence on
// those of its reads, and whole after a second fence); the results come in the order of the listed
// ordinal ids at every thread count.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn listed_sequences_are_read_again_with_their_ambiguity_codes() {
    let database = open("nucl_mv");
    let entries = entries();
    // n02, n06 (every ambiguity code), n08 (all N), n12 (ambiguity at both ends).
    let listed: Vec<(u32, u32)> = vec![(1, 10), (5, 50), (7, 70), (11, 110)];
    // EXPERIMENT LOSAT_X_BNTBRANGE (a sequence of at least `x_tb_range_min` bases that is not
    // damaged is decoded in the ranges of its kept HSPs first; these are shorter than the default
    // 1 Mi, so their ranges run with `LOSAT_X_BNTBRANGEMIN=0`): on the ranges of a span over the
    // whole sequence, and on the whole sequence decoded again after the tracebacks on the ranges of
    // no span and of no read met a fence. `calls` counts the tracebacks on whole sequences and on
    // ranges.
    let span = |kept: &u32| vec![(0, entries[(*kept / 10) as usize].1.len())];
    for (threads, fence) in [1usize, 2, 4]
        .into_iter()
        .flat_map(|t| [(t, false), (t, true)])
    {
        let calls = [AtomicUsize::new(0), AtomicUsize::new(0)];
        let found = crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
            traceback_listed(
                &database,
                true,
                None,
                pool,
                threads > 1,
                listed.clone(),
                &|| (),
                &|_: &mut (), ordinal: u32, subject: BlastnSubjectRef<'_>, kept: &u32| {
                    assert_eq!(*kept, ordinal * 10);
                    calls[usize::from(subject.x_fenced.is_some())].fetch_add(1, Relaxed);
                    if let (true, Some(fenced)) = (fence, subject.x_fenced) {
                        fenced.store(true, std::sync::atomic::Ordering::Relaxed);
                        return None;
                    }
                    let blastna = subject.blastna.expect("the traceback's letters");
                    assert_eq!(blastna.len(), subject.length);
                    // The traceback is given no packed bytes (`x_listed_subject`).
                    assert_eq!(subject.packed.stored_len(), 0);
                    let (blastna, _) = blastna.around(0, subject.length).expect("held");
                    let letters: String = blastna
                        .iter()
                        .map(|&code| BLASTNA_TO_IUPACNA[usize::from(code)] as char)
                        .collect();
                    (ordinal != 7).then_some((ordinal, letters))
                },
                &|kept: &u32| if fence { Vec::new() } else { span(kept) },
                &|kept: &u32, _: usize| if fence { Vec::new() } else { span(kept) },
                &|kept: &u32| vec![*kept],
            )
        })
        .unwrap();
        let expected: Vec<(u32, String)> = [1u32, 5, 11]
            .iter()
            .map(|&ordinal| (ordinal, entries[ordinal as usize].1.clone()))
            .collect();
        assert_eq!(found, expected, "{threads} threads, fence {fence}");
        // None of the four is damaged: each of at least the minimum takes the ranges (after the
        // fence twice, then the whole sequence), a shorter one or each with `LOSAT_X_BNTBRANGE=0`
        // the whole sequence only.
        let n = listed.len();
        let ranged = if super::super::x_bn_tb_range() {
            let min = super::super::x_tb_range_min();
            listed
                .iter()
                .filter(|&&(ordinal, _)| entries[ordinal as usize].1.len() >= min)
                .count()
        } else {
            0
        };
        let want = if fence {
            [n, 2 * ranged]
        } else {
            [n - ranged, ranged]
        };
        assert_eq!(
            calls.each_ref().map(|c| c.load(Relaxed)),
            want,
            "{threads} threads, fence {fence}"
        );
    }
}

// What the preliminary stage kept of a listed sequence is dropped when the sequence is traced, and no
// sequence waits for the thread that has the run it is in: the first one's traceback goes on only
// when every other one is traced and dropped (a list cut into runs of a few sequences would leave
// its neighbours to its own thread).
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn a_traced_sequences_list_is_dropped_and_its_neighbours_go_to_other_threads() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    static LIVE: AtomicUsize = AtomicUsize::new(0);
    #[derive(Debug)]
    struct Kept(usize);
    impl Drop for Kept {
        fn drop(&mut self) {
            LIVE.fetch_sub(1, Ordering::SeqCst);
        }
    }
    let database = open("nucl_mv");
    let entries = 12 * 16;
    for threads in [1usize, 2, 4] {
        LIVE.store(entries, Ordering::SeqCst);
        let listed: Vec<(u32, Kept)> = (0..entries).map(|i| (i as u32 / 16, Kept(i))).collect();
        let found = crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
            traceback_listed(
                &database,
                true,
                None,
                pool,
                threads > 1,
                listed,
                &|| (),
                &|_: &mut (), _: u32, _: BlastnSubjectRef<'_>, kept: &Kept| {
                    if threads == 1 {
                        assert_eq!(LIVE.load(Ordering::SeqCst), entries - kept.0);
                    } else if kept.0 == 0 {
                        let start = std::time::Instant::now();
                        while LIVE.load(Ordering::SeqCst) > 1 {
                            assert!(start.elapsed().as_secs() < 120, "a neighbour waits");
                            std::thread::yield_now();
                        }
                    }
                    Some(kept.0)
                },
                &|_: &Kept| Vec::new(),
                &|_: &Kept, _: usize| Vec::new(),
                &|_: &Kept| Vec::new(),
            )
        })
        .unwrap();
        assert_eq!(found, (0..entries).collect::<Vec<_>>());
        assert_eq!(LIVE.load(Ordering::SeqCst), 0);
    }
}

// A traceback without nested parallel work makes a scratch per worker at most (a sequence
// takes an idle one; `map_init` made one per rayon task, at least twice the threads), and the
// results come in the order of `listed`: at 1 to 8 threads, uneven work per sequence so that
// the threads steal from each other.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn the_parallel_traceback_reuses_the_idle_scratches() {
    use std::sync::atomic::{AtomicU64, Ordering};
    let database = open("nucl_mv");
    let work = |entry: u32| -> u64 {
        let rounds = if entry % 37 == 5 {
            200_000
        } else {
            50 + (entry * 7919) % 3_000
        };
        (0..u64::from(rounds)).fold(u64::from(entry), |acc, x| {
            acc.wrapping_mul(31).wrapping_add(x)
        })
    };
    // Each sequence 50 times, in ascending ordinal order, numbered in `kept`.
    let listed: Vec<(u32, u32)> = (0..12u32 * 50).map(|i| (i / 50, i)).collect();
    let want: Vec<(u32, u64)> = listed
        .iter()
        .filter(|&&(ordinal, _)| ordinal % 3 != 2)
        .map(|&(_, entry)| (entry, work(entry)))
        .collect();
    for threads in 1..=8usize {
        let scratches = AtomicU64::new(0);
        let found = crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
            traceback_listed(
                &database,
                true,
                None,
                pool,
                threads > 1,
                listed.clone(),
                &|| {
                    scratches.fetch_add(1, Ordering::Relaxed);
                },
                &|_: &mut (), ordinal: u32, _: BlastnSubjectRef<'_>, kept: &u32| {
                    (ordinal % 3 != 2).then(|| (*kept, work(*kept)))
                },
                &|_: &u32| Vec::new(),
                &|_: &u32, _: usize| Vec::new(),
                &|kept: &u32| vec![*kept],
            )
        })
        .unwrap();
        assert_eq!(found, want, "{threads} threads");
        let made = scratches.load(Ordering::Relaxed);
        assert!(
            (1..=threads as u64).contains(&made),
            "{threads} threads: {made} scratches"
        );
    }
}

// No NCBI counterpart (scheduling only, LOSAT_X_BNQGANY): a listed sequence's per-query jobs run
// inside the parallel iterator's tasks, where a thread waiting for them traces no other listed
// sequence: the results are the serial loop's, in listed order, at 2 to 8 and 16 threads, with at
// most one scratch per thread. A wait that runs the pool's jobs starts a sequence on top of the
// one it holds, with a scratch of its own, and can make more.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn per_query_jobs_inside_the_parallel_traceback_give_the_listed_order() {
    use super::super::x_qgroup_par::{run, Stage};
    use std::sync::atomic::{AtomicU64, Ordering};
    let database = open("nucl_mv");
    // Each sequence 20 times, in ascending ordinal order, numbered in `kept`; one entry holds
    // most of the work.
    let listed: Vec<(u32, u32)> = (0..12u32 * 20).map(|i| (i / 20, i)).collect();
    let work = |entry: u32, query: u32| -> u64 {
        let rounds = if entry == 171 {
            20_000
        } else {
            50 + (entry * 7919 + query * 104_729) % 3_000
        };
        (0..u64::from(rounds)).fold(u64::from(entry + query), |acc, x| {
            acc.wrapping_mul(31).wrapping_add(x)
        })
    };
    let trace = |threads: usize| {
        let scratches = AtomicU64::new(0);
        let found = crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
            traceback_listed(
                &database,
                true,
                None,
                pool,
                threads > 1,
                listed.clone(),
                &|| {
                    scratches.fetch_add(1, Ordering::Relaxed);
                    u32::MAX
                },
                &|scratch: &mut u32, ordinal: u32, _: BlastnSubjectRef<'_>, kept: &u32| {
                    *scratch = *kept;
                    let queries = 1 + *kept % 9;
                    let order: Vec<u32> = (0..queries).rev().collect();
                    let parts = run(
                        pool,
                        Stage::Traceback,
                        &order,
                        queries as usize,
                        || (),
                        |_, query| work(*kept, query),
                    );
                    assert_eq!(*scratch, *kept, "a scratch of two sequences at a time");
                    (ordinal % 5 != 3).then_some((*kept, parts))
                },
                &|_: &u32| Vec::new(),
                &|_: &u32, _: usize| Vec::new(),
                &|kept: &u32| vec![*kept],
            )
        })
        .unwrap();
        let made = scratches.load(Ordering::Relaxed);
        assert!(
            (1..=threads as u64).contains(&made),
            "{threads} threads: {made} scratches"
        );
        found
    };
    let serial = trace(1);
    assert_eq!(serial.len(), listed.len() - 2 * 20);
    for threads in (2..=8usize).chain([16]) {
        assert_eq!(trace(threads), serial, "{threads} threads");
    }
}

// No NCBI counterpart (scheduling only): the walk of a parallel traceback's results in listed
// order gives the results in that order, a damaged sequence's lists in turn and nothing for a
// sequence without HSPs, or the first error in listed order, wherever the errors are.
#[test]
fn put_in_order_gives_the_first_error_in_listed_order() {
    let mut seed = 0x0BAD_5EED_0000_0001u64;
    let mut next = |bound: u64| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed % bound
    };
    for _ in 0..300 {
        let len = next(20) as usize;
        let errors = next(3) != 0;
        let mut results: Vec<u32> = Vec::new();
        let mut first_error: Option<String> = None;
        let found: Vec<Result<Option<Traced<u32>>>> = (0..len as u32)
            .map(|at| {
                let kind = next(if errors { 5 } else { 4 });
                let traced = match kind {
                    0 => Ok(None),
                    1 | 2 => Ok(Some(Traced::One(at * 10))),
                    3 => Ok(Some(Traced::Lists(vec![at * 10 + 1, at * 10 + 2]))),
                    _ => Err(anyhow::anyhow!("sequence {at}")),
                };
                if first_error.is_none() {
                    match &traced {
                        Ok(Some(Traced::One(result))) => results.push(*result),
                        Ok(Some(Traced::Lists(lists))) => results.extend(lists),
                        Ok(None) => {}
                        Err(error) => first_error = Some(error.to_string()),
                    }
                }
                traced
            })
            .collect();
        let want = match first_error {
            Some(error) => Err(error),
            None => Ok(results),
        };
        let got = put_in_order(found).map_err(|error| error.to_string());
        assert_eq!(got, want);
    }
}

// seqdbvol.cpp:1565-1595 (`GetAmbigPartialSeq`): the bases of the ranges as the whole
// decode gives them, a fence before and after each range inside the sequence, and nothing
// written elsewhere.
#[test]
fn blastna_in_ranges_is_the_whole_decode_inside_them() {
    let database = open("nucl_mv");
    let mut checked = 0;
    for ordinal in 0..12u32 {
        let block = database.db.read_sequence(ordinal).unwrap();
        let length = block.nucleotide_len(0).unwrap();
        let whole = block.nucleotide_blastna(0).unwrap();
        let mut lists: Vec<Vec<(usize, usize)>> = vec![
            vec![(0, length)],
            vec![(1, length.saturating_sub(1).max(1))],
        ];
        if length >= 3 {
            lists.push(vec![(0, 1), (length - 1, length)]);
        }
        if length >= 12 {
            lists.push(vec![(2, 5), (7, 9), (11, length)]);
            lists.push(vec![(0, 3), (length / 2, length / 2 + 2)]);
        }
        for ranges in lists {
            let ranges: Vec<(usize, usize)> = ranges.into_iter().filter(|r| r.0 < r.1).collect();
            let pieces = crate::seqdb::BasePieces::whole(length);
            let ranged = block.x_nucleotide_blastna_ranges(0, &ranges, &pieces, true);
            let ranged = ranged.unwrap();
            assert_eq!(ranged.len(), length);
            let mut expected = vec![0u8; length];
            for &(from, to) in &ranges {
                if from > 0 {
                    expected[from - 1] = crate::seqdb::FENCE_SENTRY;
                }
                if to < length {
                    expected[to] = crate::seqdb::FENCE_SENTRY;
                }
            }
            for &(from, to) in &ranges {
                expected[from..to].copy_from_slice(&whole[from + 1..=to]);
            }
            assert_eq!(ranged, expected, "sequence {ordinal}, ranges {ranges:?}");
            checked += 1;
        }
    }
    assert!(checked >= 36);
}

// blast_seqalign.cpp:1569-1582 and seqdbvol.cpp:2302-2310: NCBI opens a volume's
// header file when the Seq-aligns of a batch's final hit lists are made, query by query
// and in the order of each hit list; a list past the hit list's count is not read, and
// a title read before is not read again.
// (A path in the system's temporary directory: Unix spelling.)
#[cfg(unix)]
#[test]
fn titles_are_read_for_the_final_hit_lists_in_ncbis_order() {
    let source = open("nucl_mv");
    // The volume of each ordinal id.
    let mut volume_of = Vec::new();
    for (volume, vol) in source.db.volumes().iter().enumerate() {
        volume_of.extend(std::iter::repeat_n(volume, vol.num_oids() as usize));
    }
    assert_eq!(volume_of.len(), 12);
    let last = 11u32;
    let first_volume_ordinal = 0u32;
    assert_ne!(volume_of[last as usize], volume_of[0]);
    // A sequence of a third volume, read in the first batch.
    let middle = (0..12u32)
        .find(|&ordinal| {
            volume_of[ordinal as usize] != volume_of[0]
                && volume_of[ordinal as usize] != volume_of[last as usize]
        })
        .unwrap();
    let dir = temp_dir("nohdr");
    let missing = [
        format!("nucl_mv.{:02}.nhr", volume_of[0]),
        format!("nucl_mv.{:02}.nhr", volume_of[last as usize]),
    ];
    for entry in std::fs::read_dir(fixture("nucl_mv.nal").trim_end_matches("nucl_mv.nal")).unwrap()
    {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_str().unwrap().to_string();
        if name.starts_with("nucl_mv.") && !missing.contains(&name) {
            std::fs::copy(&path, dir.join(&name)).unwrap();
        }
    }
    let name = dir.join("nucl_mv").to_str().unwrap().to_string();
    let database = BlastnDatabase::open(&name, &ApplicationSettings::default()).unwrap();
    let mut titles = DatabaseTitles::new();
    // Query 1 reports `middle`; ordinal id 0 (no header file) is past the count.
    let batch = vec![
        None,
        hit_list(vec![(middle, 1e-9), (first_volume_ordinal, 1e-3)], 1),
    ];
    read_titles(
        &database,
        &batch,
        Default::default(),
        (&mut titles, &mut Default::default()),
        false,
    )
    .unwrap();
    assert_eq!(titles.keys().copied().collect::<Vec<_>>(), [middle]);
    assert_eq!(
        titles[&middle].stored().title,
        entries()[middle as usize].2.as_bytes()
    );
    // The next batch: query 0 names `middle` again (not read again), query 1 names the
    // last sequence before ordinal id 0: the first header file read is the last
    // volume's.
    let batch = vec![
        hit_list(vec![(middle, 1e-9)], 1),
        hit_list(vec![(last, 1e-9), (first_volume_ordinal, 1e-5)], 2),
    ];
    let error = read_titles(
        &database,
        &batch,
        Default::default(),
        (&mut titles, &mut Default::default()),
        false,
    )
    .expect_err("a missing header file")
    .downcast::<crate::blastinput::app::ErrorAfterBatchReports>()
    .expect("NCBI's error, with the query that reached it");
    assert_eq!(error.query, Some(1));
    let native = error
        .error
        .downcast_ref::<NativeError>()
        .expect("NCBI's error");
    assert_eq!(native.exit, 2);
    // The volume is recorded under its directory normalised with symbolic links
    // followed (seqdbalias.cpp:851-862), as in BLASTP's test.
    assert_eq!(
        String::from_utf8(native.message.clone()).unwrap(),
        format!(
            "LOSAT database error: Error: File ({}) not found.\n",
            dir.canonicalize().unwrap().join(&missing[1]).display()
        )
    );
    drop(database);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/repeats_filter_cxx.cpp:374-399
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:206-213
// PR #2201, review r21 F1: a subject whose HSPs all have score 0 is read and not listed for the
// batch's prefetch, unless a later query of the batch has a Seq-align of it.
#[test]
fn a_subject_with_score_0_alone_is_read_and_not_prefetched() {
    let database = open("nucl_v4");
    let list = |subjects: &[(u32, i32)]| {
        let lists = subjects.iter().map(|&(oid, _)| (oid, 1e-5)).collect();
        let mut list = hit_list(lists, subjects.len()).unwrap();
        for (hsp_list, &(oid, score)) in list.hsplist_array.iter_mut().zip(subjects) {
            hsp_list.hsps = vec![test_hsp(oid, score)];
        }
        Some(list)
    };
    let mut batch = vec![list(&[(1, 0), (0, 60)]), list(&[(0, 60)]), list(&[(1, 0)])];
    for expected in [&[0][..], &[0, 1]] {
        let mut titles = DatabaseTitles::new();
        let mut subjects = shared::BatchSubjects::default();
        let into = (&mut titles, &mut subjects);
        read_titles(&database, &batch, Default::default(), into, false).unwrap();
        assert_eq!(titles.len(), 2);
        assert_eq!(subjects.listed(), expected);
        batch.push(list(&[(1, 60)]));
    }
}

// The search of the repeats of `-filtering_db` (`hits_only`) has no formatter and no data loader:
// NCBI opens no id index (`.nsi`, `.nsd`, `.nni`, `.nnd`) of the repeats database (probe of
// 2026-12-07, line WQA D41), so its titles are read without the lookup of their Seq-ids that the
// reports' read of a database with parsed Seq-ids makes.
#[test]
fn the_repeat_search_reads_titles_without_the_seqid_lookup() {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/nz_n");
    let open =
        || BlastnDatabase::open(path.to_str().unwrap(), &ApplicationSettings::default()).unwrap();
    let batch = vec![hit_list(vec![(0, 1e-9), (1, 1e-5)], 2)];
    let repeats = open();
    let mut titles = DatabaseTitles::new();
    read_titles(
        &repeats,
        &batch,
        Default::default(),
        (&mut titles, &mut Default::default()),
        true,
    )
    .unwrap();
    assert_eq!(titles.len(), 2);
    assert!(
        !repeats.db.seqid_lookup_made(),
        "the repeat search looked a Seq-id up in the id indexes"
    );
    // The reports of a search with a formatter look them up (the check is not vacuous).
    let search = open();
    let mut titles = DatabaseTitles::new();
    read_titles(
        &search,
        &batch,
        Default::default(),
        (&mut titles, &mut Default::default()),
        false,
    )
    .unwrap();
    assert!(search.db.seqid_lookup_made());
}

// The reports name the reported sequences by rank (the order of the ordinal ids), with
// the stored title, the id `gnl|BL_ORD_ID|n` and the stored data, whose letters are the
// stored letters in upper case with their ambiguity codes (seqdbvol.cpp:1406-1414,
// blast_encoding.c:80-83), whole and in any range, and the tabular ids are the first
// words of the titles.
#[test]
fn reported_subjects_are_renamed_to_ranks_with_their_stored_records() {
    let database = open("nucl_mv");
    let entries = entries();
    let mut hit_lists = vec![
        hit_list(vec![(9, 1e-9), (5, 1e-5)], 2),
        None,
        hit_list(vec![(5, 1e-9), (11, 1e-5)], 2),
    ];
    let mut titles = DatabaseTitles::new();
    read_titles(
        &database,
        &hit_lists,
        Default::default(),
        (&mut titles, &mut Default::default()),
        false,
    )
    .unwrap();
    // A list left without HSPs (its HSPs had score 0) is not reported.
    hit_lists[2].as_mut().unwrap().hsplist_array[1].hsps.clear();
    let placements = crate::blastinput::seq_range::Placements::default();
    let reported = reported_subjects(
        &database,
        &titles,
        &mut hit_lists,
        true,
        (ParsedShown::default(), prefetch_format(&[]), &no_writers()),
        (crate::report::db_subject::FormatThrow::Unread, None),
        &placements,
        &[],
        0,
        true,
        Default::default(),
        None,
    )
    .unwrap();
    assert_eq!(reported.ordinals, [5, 9]);
    let ranks = |hit_list: &Option<BlastnHitList>| -> Vec<(u32, Vec<u32>)> {
        hit_list
            .as_ref()
            .unwrap()
            .hsplist_array
            .iter()
            .map(|list| (list.oid, list.hsps.iter().map(|hsp| hsp.s_idx).collect()))
            .collect()
    };
    assert_eq!(ranks(&hit_lists[0]), [(1, vec![1]), (0, vec![0])]);
    assert_eq!(ranks(&hit_lists[2]), [(0, vec![0]), (11, vec![])]);
    let letters = crate::algorithm::blastn::x_subject_store::SubjectLetters::new(
        &reported.records,
        reported.stores.as_deref(),
    );
    for (rank, &ordinal) in reported.ordinals.iter().enumerate() {
        let record = &reported.records[rank];
        assert_eq!(record.local_id, format!("gnl|BL_ORD_ID|{ordinal}"));
        assert_eq!(record.title, entries[ordinal as usize].2.as_bytes());
        assert!(record.seq().is_empty(), "the records keep no letters");
        let stored = entries[ordinal as usize].1.as_bytes();
        assert_eq!(letters.len(rank), stored.len());
        assert_eq!(letters.upper_letters(rank, 0, stored.len()), stored);
        let (from, to) = (stored.len() / 3, stored.len() - stored.len() / 4);
        assert_eq!(letters.upper_letters(rank, from, to), &stored[from..to]);
        assert!(letters.lowercase_masks(rank).is_empty());
    }
    // n10 was stored from lower case letters: the database has upper case only.
    assert!(letters
        .upper_letters(1, 0, letters.len(1))
        .iter()
        .all(|letter| !letter.is_ascii_lowercase()));
    assert_eq!(
        reported
            .tabular_subject_ids(&database, true)
            .unwrap()
            .iter()
            .map(|id| id.as_deref())
            .collect::<Vec<_>>(),
        [Some(&b"n06"[..]), Some(b"n10")]
    );
    // Without the letters (the tabular formats without alignment rows): no stored data.
    let mut hit_lists = vec![hit_list(vec![(9, 1e-9)], 1)];
    let reported = reported_subjects(
        &database,
        &titles,
        &mut hit_lists,
        false,
        (ParsedShown::default(), prefetch_format(&[]), &no_writers()),
        (crate::report::db_subject::FormatThrow::Unread, None),
        &placements,
        &[],
        0,
        true,
        Default::default(),
        None,
    )
    .unwrap();
    assert!(reported.records[0].seq().is_empty());
    assert!(reported.stores.is_none());
}

// NCBI writes an error message for a stored title byte outside ' ' ..= '~' each time
// its formatter reads the definition line (`check_reported_title`).
// (A path in the system's temporary directory: Unix spelling.)
#[cfg(unix)]
#[test]
fn a_reported_title_with_a_byte_outside_the_visible_range_is_rejected() {
    let dir = temp_dir("badtitle");
    for ext in ["nin", "nsq"] {
        std::fs::copy(fixture("nucl_v4") + "." + ext, dir.join(format!("b.{ext}"))).unwrap();
    }
    let mut header = std::fs::read(fixture("nucl_v4") + ".nhr").unwrap();
    let at = header
        .windows(13)
        .position(|window| window == b"n02 length 41")
        .expect("the title of n02");
    header[at + 5] = 0xE9;
    std::fs::write(dir.join("b.nhr"), header).unwrap();
    let name = dir.join("b").to_str().unwrap().to_string();
    let database = BlastnDatabase::open(&name, &ApplicationSettings::default()).unwrap();
    let mut titles = DatabaseTitles::new();
    let mut clean = vec![hit_list(vec![(0, 1e-9)], 1)];
    read_titles(
        &database,
        &clean,
        Default::default(),
        (&mut titles, &mut Default::default()),
        false,
    )
    .unwrap();
    let placements = crate::blastinput::seq_range::Placements::default();
    reported_subjects(
        &database,
        &titles,
        &mut clean,
        false,
        (ParsedShown::default(), prefetch_format(&[]), &no_writers()),
        (crate::report::db_subject::FormatThrow::Unread, None),
        &placements,
        &[],
        0,
        true,
        Default::default(),
        None,
    )
    .unwrap();
    let mut bad = vec![hit_list(vec![(1, 1e-9)], 1)];
    read_titles(
        &database,
        &bad,
        Default::default(),
        (&mut titles, &mut Default::default()),
        false,
    )
    .unwrap();
    assert_eq!(titles[&1].stored().title, b"n02 l#ngth 41");
    let error = reported_subjects(
        &database,
        &titles,
        &mut bad,
        false,
        (ParsedShown::default(), prefetch_format(&[]), &no_writers()),
        (crate::report::db_subject::FormatThrow::Unread, None),
        &placements,
        &[],
        0,
        true,
        Default::default(),
        None,
    )
    .err()
    .expect("the bad byte");
    assert!(
        format!("{error:#}")
            .starts_with("database sequence 1 has a stored title with a byte outside ' ' to '~'"),
        "{error:#}"
    );
    assert!(format!("{error:#}").ends_with("not supported by LOSAT's BLASTN"));
    drop(database);
}

// The records made on a pool are those made one at a time, and the error is the first one
// in the order of the ordinal ids.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn reported_records_on_a_pool_are_the_serial_ones() {
    let ordinals: Vec<u32> = (0..500).collect();
    let record = |&ordinal: &u32| -> Result<Reported> {
        if ordinal >= 300 && ordinal % 2 == 0 {
            anyhow::bail!("refused {ordinal}");
        }
        let record = FastaRecord {
            local_id: format!("gnl|BL_ORD_ID|{ordinal}"),
            title: Vec::new(),
            sequence: Vec::new(),
            warnings: Vec::new(),
            source: Default::default(),
        };
        Ok((record, None, None, Default::default()))
    };
    let ids = |made: Vec<Reported>| -> Vec<String> {
        made.into_iter()
            .map(|(record, _, _, _)| record.local_id)
            .collect()
    };
    let serial = x_reported_records(&ordinals[..300], None, &record).unwrap();
    crate::utils::threading::with_search_pool(4, "BLASTN", |pool| {
        let parallel = x_reported_records(&ordinals[..300], Some(pool), &record).unwrap();
        assert_eq!(ids(parallel), ids(serial));
        let error = x_reported_records(&ordinals, Some(pool), &record).expect_err("refused");
        assert_eq!(format!("{error}"), "refused 300");
        Ok(())
    })
    .unwrap();
    let error = x_reported_records(&ordinals, None, &record).expect_err("refused");
    assert_eq!(format!("{error}"), "refused 300");
}

/// The fixture database `name` of `tests/db_search`, with the taxonomy database variant
/// `taxdb` of `tests/seqdb/taxdb` (`None`: none) as `BLASTDB`, from the directory `cwd`.
fn open_with_taxdb(name: &str, taxdb: Option<&str>, cwd: &std::path::Path) -> BlastnDatabase {
    use crate::seqdb::alias::SearchPath;
    let tests = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let taxdb = taxdb.map(|variant| tests.join("seqdb/taxdb").join(variant));
    let search = SearchPath::new(cwd, taxdb.as_deref().map(std::path::Path::as_os_str), None);
    let path = tests.join("db_search").join(name);
    let db = SeqDb::open_in(
        path.to_str().unwrap().as_bytes(),
        SeqType::Nucleotide,
        &search,
    )
    .unwrap();
    db.read_name_records(path.to_str().unwrap().as_bytes(), false)
        .unwrap();
    let parsed_seqids = db.has_parsed_seqids().unwrap();
    BlastnDatabase {
        formatter_reads: shared::FormatterReads::filled(parsed_seqids, db.statistics().unwrap()),
        db,
        name: name.as_bytes().to_vec(),
        taxdb: shared::TaxdbRun::default(),
        written_batch: Default::default(),
        program: "BLASTN",
        mt_threads: 1,
        overruns: Default::default(),
    }
}

// DBID item T: a batch's prefetch looks up the sequences with HSPs in its final hit lists
// (within the hit list size), once per volume and taxid over the batches of a run, and opens
// the taxonomy database at the run's first lookup; nothing without `taxdb.bti`.
// `x16_ntaxid_99990` (two sequences of taxid 99990) with `offset_last_past_end` (the last
// entry, 99990, is past the end of `taxdb.btd`), `x16_ntaxid` (taxid 9606) with `bad_magic`.
#[test]
fn the_prefetch_looks_up_the_sequences_with_hsps_once_per_run() {
    let cwd = temp_dir("prefetch");
    let text = |database: &BlastnDatabase, hit_lists: &[Option<BlastnHitList>]| -> String {
        let titles = DatabaseTitles::new();
        String::from_utf8(
            database
                .prefetch_messages(&titles, hit_lists, &HitLoads::default())
                .unwrap(),
        )
        .unwrap()
    };
    let database = open_with_taxdb("x16_ntaxid_99990", Some("offset_last_past_end"), &cwd);
    assert!(database.taxdb_found());
    // Sequence 0 without HSPs (its HSPs of score 0 were dropped), sequence 1 past the hit
    // list size: nothing is fetched, the taxonomy database is not opened.
    let mut none = hit_list(vec![(0, 1e-9), (1, 1e-8)], 1);
    none.as_mut().unwrap().hsplist_array[0].hsps.clear();
    assert_eq!(text(&database, &[None, none]), "");
    let warned = crate::seqdb::taxdb::tests::short_btd_fixture("blastn");
    assert_eq!(text(&database, &[hit_list(vec![(1, 1e-9)], 1)]), warned);
    // The same volume and taxid in a later batch.
    assert_eq!(
        text(&database, &[hit_list(vec![(0, 1e-9), (1, 1e-8)], 2)]),
        ""
    );
    let database = open_with_taxdb("x16_ntaxid", Some("bad_magic"), &cwd);
    assert_eq!(
        text(&database, &[hit_list(vec![(0, 1e-9), (1, 1e-8)], 2)]),
        "Error: [blastn] Error: Tax database file has wrong magic number.\n"
    );
    let database = open_with_taxdb("x16_ntaxid", None, &cwd);
    assert!(!database.taxdb_found());
    assert_eq!(
        text(&database, &[hit_list(vec![(0, 1e-9), (1, 1e-8)], 2)]),
        ""
    );
}

// Line DBID hr2dl, D-11 and D-13 (NCBI reference at `pairwise::SubjectMasks`): a masked database
// search's rows show the masks of their Seq-id (`db_mask_search::DbRowMasks`), not each rank's
// own stored masks: two ranks of one Seq-id both show the later's; a rank whose Seq-align id is
// no sequence's first Seq-id shows none; a rank alone with its Seq-id shows its own, which the
// rows read by rank (no (query, rank) entry is kept for it).
#[test]
fn database_rows_show_the_masks_of_their_seq_id() {
    use crate::algorithm::blastn::pairwise::{pairwise_hits, DisplayMasks, Rows};
    use crate::algorithm::common::db_mask_search::DbRowMasks;
    use crate::blastinput::fasta_reader::FastaRecord;
    let list = |oid: u32| BlastnHspList {
        oid,
        query_index: 0,
        best_evalue: 1e-5,
        hsps: vec![test_hsp(oid, 60)],
    };
    let mut hit_list = BlastnHitList::new(10);
    hit_list.hsplist_array = vec![list(0), list(1), list(2), list(3)];
    hit_list.hsplist_count = 4;
    let hit_lists = [Some(hit_list)];
    let letters = b"ACGTACGTTGCAACGTTGCA";
    let queries = [FastaRecord::new("q", b"q", letters)];
    let subjects: Vec<FastaRecord> = (0..4)
        .map(|_| FastaRecord::new("s", b"s", letters))
        .collect();
    let placements = crate::blastinput::seq_range::Placements::default();
    // Ranks 0 and 1 share the Seq-id p5; rank 2's Seq-align id gi9 is not its first Seq-id p7;
    // rank 3 is alone with p8.
    let stored = vec![vec![(7, 9)], vec![(2, 6)], vec![(0, 4)], vec![(4, 5)]];
    let keys = |rank: u32| -> (Option<Vec<u8>>, Vec<u8>) {
        match rank {
            0 | 1 => (None, b"p5".to_vec()),
            2 => (Some(b"p7".to_vec()), b"gi9".to_vec()),
            _ => (None, b"p8".to_vec()),
        }
    };
    let ranges = hit_lists[0]
        .as_ref()
        .unwrap()
        .hsplist_array
        .iter()
        .flat_map(|list| &list.hsps)
        .map(|hsp| {
            let range = (hsp.internal_s_offset_0, hsp.internal_s_end_0);
            (hsp.q_idx, hsp.s_idx, range)
        });
    let shown = DbRowMasks::new(stored, ranges, keys);
    assert_eq!(shown.kept_by_seq_id(), 2);
    let masks = DisplayMasks {
        query: &[Vec::new()],
        query_offsets: &placements,
        subject: None,
        database: Some(&shown),
    };
    let query_input = crate::blastinput::seq_range::QueryInput::whole(&queries);
    let rows = Rows::new(
        crate::algorithm::blastn::pairwise::QueryRecords::new(&queries, &query_input, &queries, 0),
        crate::algorithm::blastn::x_subject_store::SubjectLetters::new(&subjects, None),
        &masks,
        crate::report::record::SubjectNames::Records(&subjects),
        false,
    );
    let lists = &hit_lists[0].as_ref().unwrap().hsplist_array;
    assert_eq!(
        rows.subject_masks(&lists[0].hsps),
        [crate::utils::dust::MaskedInterval::new(2, 6)]
    );
    assert!(rows.subject_masks(&lists[2].hsps).is_empty());
    let hits = pairwise_hits(&hit_lists, &rows, None, None).unwrap();
    let subject_rows: Vec<_> = hits.iter().map(|hit| hit.subject_seq.as_deref()).collect();
    assert_eq!(
        subject_rows,
        [
            Some("ACgtacGTTG"),
            Some("ACgtacGTTG"),
            Some("ACGTACGTTG"),
            Some("ACGTaCGTTG")
        ]
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:338-345 (cited at
// `shared::names_total_length`)
// The total that BLASTN's mixer reads for its first size from the opening that the search takes
// (`shared::open_for_total`, line RG-XT item X7-2h V1: one opening per call) is the
// reports' total of the database opened alone (`pairwise_database`, as `open` reads it), for each
// form: versions 4 and 5, volumes of an alias file, alias files of several databases, with
// `LENGTH`, `NSEQ`, OID ranges and id lists, a `-db` of two names; 0 where the database does not
// open.
#[test]
fn the_total_of_the_first_batch_size_is_the_reports_total_of_each_form() {
    let settings = ApplicationSettings::default();
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut names: Vec<String> = [
        "nucl_v4",
        "nucl_v5",
        "nucl_mv",
        "mask_nucl_v5",
        "mask_remap",
    ]
    .into_iter()
    .map(fixture)
    .collect();
    names.push(format!("{} {}", fixture("nucl_v4"), fixture("nucl_v5")));
    names.push(root.join("tests/db_search/nslice").display().to_string());
    names.push(root.join("tests/seqdb/db/missing_db").display().to_string());
    for dir in [
        "tests/db_search/aliaskeys",
        "tests/db_search/idlist",
        "tests/db_search/oidrange",
    ] {
        let mut aliases: Vec<String> = std::fs::read_dir(root.join(dir))
            .expect(dir)
            .map(|entry| entry.expect(dir).path())
            .filter(|path| path.extension().is_some_and(|extension| extension == "nal"))
            .map(|path| path.with_extension("").display().to_string())
            .collect();
        aliases.sort();
        names.extend(aliases);
    }
    let mut compared = 0;
    for name in &names {
        // The names' records read with their masks (a search with a database mask) or without.
        let [(total, opened), (masked, _)] = [false, true].map(|masks| {
            shared::open_for_total(name.as_bytes(), SeqType::Nucleotide, &settings, masks)
        });
        assert_eq!(masked, total, "{name}: the masks are not counted");
        if opened.is_err() {
            assert_eq!(total, 0, "{name}: does not open");
        }
        if let Ok(database) = BlastnDatabase::open(name, &settings) {
            assert_eq!(
                total,
                database.pairwise_database().total_letters,
                "{name}: the reports' total"
            );
            compared += 1;
        }
    }
    assert!(compared >= 20, "{compared} forms opened");
}

/// A search that ends at the ordinal id `end` (`BlockCut::end`) returns the read error of a
/// sequence before `end` alone, though one block holds the whole database: here sequence 8 ends
/// past the sequence file.
#[test]
fn a_read_error_past_the_end_of_the_search_is_not_its_error() {
    let dir = temp_dir("first-read-error");
    for extension in ["nhr", "nin", "nsq"] {
        let name = format!("nucl_v4.{extension}");
        std::fs::copy(fixture(&name), dir.join(&name)).unwrap();
    }
    let index = dir.join("nucl_v4.nin");
    let mut bytes = std::fs::read(&index).unwrap();
    // The 13 offsets of the ambiguity data end the index file.
    let at = bytes.len() - 13 * 4 + 8 * 4;
    bytes[at..at + 4].copy_from_slice(&0x00ff_ffffu32.to_be_bytes());
    std::fs::write(&index, bytes).unwrap();
    let database = BlastnDatabase::open(
        dir.join("nucl_v4").to_str().unwrap(),
        &ApplicationSettings::default(),
    )
    .unwrap();
    let search = |database: &BlastnDatabase, threads: usize, end: u32| {
        let mut merged = Vec::new();
        let searched = crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
            Ok(search_blocks(
                database,
                end,
                pool,
                threads > 1,
                &|_| (),
                &|_: &mut (), ordinal: u32, _: BlastnSubjectRef<'_>| Some(ordinal),
                &mut |ordinal, _: u32| merged.push(ordinal),
            ))
        })
        .unwrap();
        (searched.map_err(|error| format!("{error:#}")), merged)
    };
    let whole = open("nucl_v4");
    let threads: &[usize] = if cfg!(feature = "parallel") {
        &[1, 4]
    } else {
        &[1]
    };
    for &threads in threads {
        for end in [0, 1, 8] {
            let before = (Ok(ScanEnd::default()), (0..end).collect::<Vec<_>>());
            assert_eq!(search(&database, threads, end), before, "{threads} {end}");
            assert_eq!(search(&whole, threads, end), before, "{threads} {end}");
        }
        let first = search(&database, threads, u32::MAX).0;
        assert!(first.is_err(), "{threads}");
        assert_eq!(search(&database, threads, 9).0, first, "{threads}");
        assert_eq!(
            search(&whole, threads, u32::MAX).0,
            Ok(ScanEnd::default()),
            "{threads}"
        );
    }
}

// Line RG-XT item X7-2h-U12 (U10G's KNOWN 1 in BLASTN, row `db.runend.bn.src.0`): what NCBI's run
// reads of each reported subject (`run_reads`, `shared::RunReads::reads`), with the call's batches
// numbered from its first query in the run (none: the call is one batch), as the reads take them
// from the call's first hit list. Query 1's report ends the run at a load that throws; rank 2 only
// query 3 reports: its batch's Seq-aligns read it where query 3 is in the batch of the reports
// before (one batch of the call's four queries, given or not), nothing where it is in a later batch.
#[test]
fn the_run_reads_take_the_batches_numbered_from_the_calls_first_query() {
    use crate::report::db_subject::{FoundInstead, LookupFailure};
    use shared::RankReads::{Loaded, Never, SeqAligns};
    let set = |accession: &str| crate::seqid::DeflineSet {
        deflines: vec![crate::seqid::BlastDefline {
            title: Some(b"t".to_vec()),
            ids: vec![crate::seqid::ParsedSeqId::Genbank(
                crate::seqid::model::TextseqId {
                    accession: Some(accession.as_bytes().to_vec()),
                    version: Some(1),
                    ..Default::default()
                },
            )],
            ..Default::default()
        }],
        utf8: false,
    };
    let plain = |accession| ParsedSubject::new(set(accession)).unwrap();
    let failure = LookupFailure::ncbi(crate::seqdb::tax_files::NO_ACCESSION_INFO);
    let thrown = plain("AAA00006").found_instead(Some(FoundInstead::Failed(failure)));
    let (five, seven) = (plain("AAA00005"), plain("AAA00007"));
    let parsed = |ordinal: usize| match ordinal {
        5 => Some(&five),
        6 => Some(&thrown),
        7 => Some(&seven),
        _ => None,
    };
    // Ranks 0, 1, 2 are the ordinal ids 5, 6, 7; the hit lists name them by rank.
    let ordinals = [5u32, 6, 7];
    let hit_lists = [
        hit_list(vec![(0, 1e-5)], 1),
        hit_list(vec![(1, 1e-5)], 1),
        None,
        hit_list(vec![(2, 1e-5)], 1),
    ];
    let loads = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        Some(crate::report::db_subject::RunThrow::every_row(
            crate::report::db_subject::AfterThrow::EndsRun,
        )),
        [
            (true, vec![Some(5)]),
            (true, vec![Some(6)]),
            (true, vec![]),
            (true, vec![Some(7)]),
        ],
        parsed,
        |_, _| 0,
    );
    assert!(loads.leaves_unread());
    let reads = |batches: &[std::ops::Range<usize>]| {
        let prefetch = shared::BatchPrefetch::at(
            Some(0),
            shared::PrefetchFormat::of(6, false),
            hit_lists.len(),
            10,
            batches,
            (
                |_: std::ops::Range<usize>| 0,
                |_: std::ops::Range<usize>| false,
            ),
        );
        run_reads(&loads, &prefetch, (batches, 10), &hit_lists, &ordinals)
    };
    assert_eq!(reads(&[10..14]), Some(vec![Loaded, Loaded, SeqAligns]));
    assert_eq!(reads(&[]), Some(vec![Loaded, Loaded, SeqAligns]));
    assert_eq!(reads(&[10..12, 12..14]), Some(vec![Loaded, Loaded, Never]));
}

// EXPERIMENT (LOSAT_X_BNUNITS): the block loop says of its sequences whether they are several, so that
// a chunk of any of them, the last one too, takes no idle thread at its start (a stage for a last
// sequence of about 1 kb costs its tables and gains nothing), and says nothing once the block is
// done. A block of one sequence helps it from its start.
#[test]
fn a_block_says_whether_it_has_several_sequences() {
    use crate::utils::threading::{XHelpers, XIdle};
    let database = open("nucl_mv");
    let idle = XIdle::new(2);
    let _busy = idle.busy();
    let helped = || XHelpers::new(&idle).top_up(1) == 1;
    // (the whole volumes, then a block for each sequence)
    let (mut next, mut max_bytes) = (0u32, u64::MAX);
    let (mut waited, mut alone) = (0usize, 0usize);
    loop {
        let Some(range) = database.db.next_block(next, max_bytes) else {
            if max_bytes == 1 {
                break;
            }
            (next, max_bytes) = (0, 1);
            continue;
        };
        next = range.end_ordinal();
        let mut seen = Vec::new();
        let search = |_: &mut (), ordinal: u32, _: BlastnSubjectRef<'_>| Some((ordinal, helped()));
        search_block(
            &database,
            range,
            &mut Vec::new(),
            &mut (),
            &search,
            &mut |_, one| {
                seen.push(one);
            },
        )
        .unwrap();
        assert!(!seen.is_empty());
        let one = seen.len() == 1;
        for (ordinal, helped) in seen {
            assert_eq!(helped, one, "sequence {ordinal}");
            waited += usize::from(!helped);
            alone += usize::from(helped);
        }
        assert!(helped(), "after the block");
    }
    assert!(waited > 1 && alone > 1, "{waited} {alone}");
}
