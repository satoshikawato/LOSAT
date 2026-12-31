use super::*;
use crate::algorithm::tblastx::translation::generate_frames;
use crate::seqdb::volume::AmbiguityRun;

/// `f` on the pool of a one-thread search (the windows of `x_frames_on_pool` on this thread) and
/// on a pool of three threads.
fn on_pools(f: impl Fn(&SearchPool<'_>) + Sync) {
    f(&SearchPool::x_serial(crate::utils::stop::Stop::NONE));
    #[cfg(feature = "parallel")]
    crate::utils::threading::with_search_pool(3, "tblastx", |pool| {
        f(pool);
        Ok(())
    })
    .unwrap();
}

fn assert_same(got: &[OwnedFrame], expected: &[OwnedFrame], what: &str) {
    assert_eq!(got.len(), expected.len(), "{what}");
    for (g, e) in got.iter().zip(expected) {
        assert_eq!(
            (g.frame, &g.aa_seq, g.aa_len, g.orig_len),
            (e.frame, &e.aa_seq, e.aa_len, e.orig_len),
            "{what}"
        );
    }
}

/// The two methods against the frames of `with_search_bases` (the frames `process_subject`
/// made before its frames were made in windows), for the subjects of both arms, made on `pool`.
fn check(subjects: Subjects<'_>, table: &GeneticCode, pool: &SearchPool<'_>) {
    for oid in 0..subjects.count() {
        let (letters, preliminary) = subjects.with_search_bases(oid, |letters, bases| {
            (
                generate_frames(letters, table),
                bases.map(|bases| generate_frames(bases, table)),
            )
        });
        let (_, frames, of_letters, kept) = subjects
            .x_preliminary_frames(oid, table, 0, pool, &mut Vec::new())
            .unwrap()
            .unwrap();
        assert_eq!(of_letters, preliminary.is_none(), "oid {oid}");
        assert_same(
            &frames,
            preliminary.as_deref().unwrap_or(&letters),
            "preliminary",
        );
        assert_same(
            &subjects
                .x_letter_frames(oid, table, kept, pool, &mut Vec::new())
                .unwrap(),
            &letters,
            "letters",
        );
    }
}

fn letters(seed: u64, len: usize, alphabet: &[u8]) -> Vec<u8> {
    let mut state = seed | 1;
    (0..len)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            alphabet[(state % alphabet.len() as u64) as usize]
        })
        .collect()
}

#[test]
fn frames_of_records_are_those_of_their_letters_and_bases() {
    let mut records = Vec::new();
    for (i, len) in [0usize, 2, 3, 4, 50, 1000, 200_003].into_iter().enumerate() {
        records.push(FastaRecord::new(
            format!("a{i}"),
            b"",
            &letters(i as u64, len, b"ACGTacgt"),
        ));
        records.push(FastaRecord::new(
            format!("n{i}"),
            b"",
            &letters(i as u64 + 99, len, b"ACGTACGTacgtNNNRYKMSWBDHVnU-"),
        ));
    }
    // One N block across a window border.
    let mut block = letters(7, 400_000, b"ACGT");
    block[196_000..197_000].fill(b'N');
    records.push(FastaRecord::new("block", b"", &block));
    for id in [1, 4, 11] {
        on_pools(|pool| check(Subjects::Fasta(&records), &GeneticCode::from_id(id), pool));
    }
}

/// LOSAT_X_TBXRESOLVE: every cell of `ONE_BASE` against `ncbi4na_of` and `resolve_ncbi4na_base`:
/// a byte of the table gets the resolve's base without a draw, and every other byte has an
/// ncbi4na value of no base or of more than one.
#[test]
fn one_base_is_the_resolve_without_a_draw() {
    use crate::core::blast_encoding::resolve_ncbi4na_base;
    use crate::utils::random_gen::NcbiRandom;
    for byte in 0..=u8::MAX {
        let code = ncbi4na_of(byte);
        let known = ONE_BASE[usize::from(byte)];
        if known == 0 {
            assert_ne!(code.count_ones(), 1, "byte {byte}");
            continue;
        }
        let (mut drawn, mut fresh) = (NcbiRandom::new(7), NcbiRandom::new(7));
        let base = b"ACGT"[usize::from(resolve_ncbi4na_base(code, &mut drawn))];
        assert_eq!(known, base, "byte {byte}");
        assert_eq!(drawn.get_rand(), fresh.get_rand(), "byte {byte}: a draw");
    }
}

/// LOSAT_X_TBXRESOLVE: the table walk against the letter-by-letter walk (`=0`), every frame,
/// for records of every IUPAC letter in both cases, `U`, gaps and bytes without a code, with
/// one ambiguous letter, and with an N block across a window border.
#[test]
fn the_table_walk_gives_the_letter_walks_frames() {
    let mut records = vec![
        b"N".to_vec(),
        b"acgtN".to_vec(),
        b"uUuUaN".to_vec(),
        letters(5, 3, b"ACGTN"),
    ];
    for (i, len) in [1usize, 2, 3, 4, 7, 50, 1000, 200_003]
        .into_iter()
        .enumerate()
    {
        records.push(letters(
            i as u64 + 11,
            len,
            b"ACGTacgtNnRrYyKkMmSsWwBbDdHhVvUu-*0 ",
        ));
        let mut one = letters(i as u64 + 31, len, b"ACGTacgt");
        one[len / 2] = b'R';
        records.push(one);
    }
    let mut block = letters(17, 400_000, b"ACGTacgu");
    block[196_000..197_000].fill(b'N');
    records.push(block);
    for id in [1, 4, 11] {
        let table = GeneticCode::from_id(id);
        for (i, record) in records.iter().enumerate() {
            assert_same(
                &x_resolved_frames_one_pass(record, &table, true),
                &x_resolved_frames_one_pass(record, &table, false),
                &format!("record {i} code {id}"),
            );
        }
    }
}

/// LOSAT_X_TBXSTORE: a record searched from its store (`PackedNucleotide::from_subject_letters`,
/// as `x_read_packed_subjects` packs it) has the record's length, the frames the record's
/// preliminary stage translates (its letters, or the bases its ambiguous letters resolve to
/// from `CRandom` of its length) and the frames of its letters, for every IUPAC letter in both
/// cases and gaps, with one ambiguous letter, and with an N block across a window border. A
/// record with `U` has no store (`ncbi4na_of` reads it as `T`, the store would not).
#[test]
fn stored_records_give_the_frames_of_their_records() {
    let mut records = Vec::new();
    for (i, len) in [0usize, 1, 2, 3, 4, 7, 50, 1000, 200_003]
        .into_iter()
        .enumerate()
    {
        records.push(FastaRecord::new(
            format!("a{i}"),
            b"",
            &letters(i as u64, len, b"ACGTacgt"),
        ));
        records.push(FastaRecord::new(
            format!("n{i}"),
            b"",
            &letters(i as u64 + 41, len, b"ACGTacgtNnRrYyKkMmSsWwBbDdHhVv-"),
        ));
        let mut one = letters(i as u64 + 61, len, b"ACGTacgt");
        if len > 0 {
            one[len / 2] = b'r';
        }
        records.push(FastaRecord::new(format!("o{i}"), b"", &one));
    }
    let mut block = letters(17, 400_000, b"ACGTacgt");
    block[196_000..197_000].fill(b'N');
    records.push(FastaRecord::new("block", b"", &block));
    let stores: Vec<PackedNucleotide> = records
        .iter()
        .map(|record| PackedNucleotide::from_subject_letters(record.seq()).expect("IUPAC"))
        .collect();
    let (fasta, stored) = (Subjects::Fasta(&records), Subjects::Stored(&stores));
    on_pools(|pool| {
        for id in [1, 4, 11] {
            let table = GeneticCode::from_id(id);
            for oid in 0..records.len() {
                let what = format!("record {oid} code {id}");
                let (length, frames, of_letters, _) = fasta
                    .x_preliminary_frames(oid, &table, 0, pool, &mut Vec::new())
                    .unwrap()
                    .unwrap();
                let (got_length, got, got_of_letters, _) = stored
                    .x_preliminary_frames(oid, &table, 0, pool, &mut Vec::new())
                    .unwrap()
                    .unwrap();
                assert_eq!(length, records[oid].seq().len(), "{what}");
                assert_eq!(got_length, length, "{what}");
                assert_eq!(got_of_letters, of_letters, "{what}");
                assert_same(&got, &frames, &what);
                assert_same(
                    &stored
                        .x_letter_frames(oid, &table, None, pool, &mut Vec::new())
                        .unwrap(),
                    &fasta
                        .x_letter_frames(oid, &table, None, pool, &mut Vec::new())
                        .unwrap(),
                    &what,
                );
            }
        }
    });
    assert!(PackedNucleotide::from_subject_letters(b"ACGU").is_none());
    assert!(PackedNucleotide::from_subject_letters(b"ACGu").is_none());
}

/// A `-db` stream gives the frames of the copy of the database
/// (`common::database::read_nucleotide_stores`) for every fixture database of nucleotides
/// (ambiguity runs, stored bases flipped under them, several volumes, parsed ids), in blocks
/// of several sequences and alone, with genetic codes 1, 2, 4 and 11; the letters' frames
/// come from the kept block and from a read of the sequence alike.
#[test]
fn streamed_sequences_give_the_frames_of_the_copy() {
    use crate::algorithm::common::x_db_stream::XDbStream;
    use crate::seqdb::{SeqDb, SeqType};
    let tests = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let mut names: Vec<String> = ["seqdb/db/nucl_v4", "seqdb/db/nucl_v5", "seqdb/db/nucl_mv"]
        .map(String::from)
        .to_vec();
    for entry in std::fs::read_dir(tests.join("db_search")).unwrap() {
        let name = entry.unwrap().file_name().into_string().unwrap();
        if let Some(stem) = name.strip_suffix(".nsq") {
            names.push(format!("db_search/{stem}"));
        }
    }
    let mut ambiguous = 0;
    for name in &names {
        let path = tests.join(name);
        let db = SeqDb::open(path.to_str().unwrap(), SeqType::Nucleotide).unwrap();
        let (copy, faults) =
            crate::algorithm::common::database::read_nucleotide_stores(&db, "TBLASTX").unwrap();
        assert!(faults.is_empty(), "{name}");
        ambiguous += copy
            .iter()
            .filter(|store| !store.ambiguity_runs().is_empty())
            .count();
        for max_bytes in [0, 64, u64::MAX] {
            let stream = XDbStream::new(&db, 1, "TBLASTX")
                .unwrap()
                .x_regrid(max_bytes);
            let (streamed, stored) = (Subjects::Stream(&stream), Subjects::Stored(&copy));
            assert_eq!(streamed.count(), stored.count(), "{name}");
            // The stream's are the index's: 0 to 3 bases above the stored one for each sequence.
            let ((longest, total), (stored_longest, stored_total)) =
                (streamed.longest_and_total(), stored.longest_and_total());
            assert!((stored_longest..=stored_longest + 3).contains(&longest));
            assert!((stored_total..=stored_total + 3 * copy.len() as u64).contains(&total));
            on_pools(|pool| {
                for id in [1, 2, 4, 11] {
                    let table = GeneticCode::from_id(id);
                    check(streamed, &table, pool);
                    for oid in 0..copy.len() {
                        let (length, frames, of_letters, kept) = streamed
                            .x_preliminary_frames(oid, &table, 0, pool, &mut Vec::new())
                            .unwrap()
                            .unwrap();
                        let (want_length, want, want_of_letters, _) = stored
                            .x_preliminary_frames(oid, &table, 0, pool, &mut Vec::new())
                            .unwrap()
                            .unwrap();
                        assert_eq!(length, copy[oid].len(), "{name} {oid}");
                        assert_eq!(want_length, length, "{name} {oid}");
                        // A subject shorter than `shortest` gets no frame, with either side.
                        for subjects in [streamed, stored] {
                            let at = |shortest| {
                                subjects
                                    .x_preliminary_frames(
                                        oid,
                                        &table,
                                        shortest,
                                        pool,
                                        &mut Vec::new(),
                                    )
                                    .unwrap()
                                    .is_some()
                            };
                            assert!(at(length) && !at(length + 1), "{name} {oid}");
                        }
                        assert_eq!(of_letters, want_of_letters, "{name} {oid}");
                        assert_same(&frames, &want, "preliminary");
                        let want = stored
                            .x_letter_frames(oid, &table, None, pool, &mut Vec::new())
                            .unwrap();
                        assert_same(
                            &streamed
                                .x_letter_frames(oid, &table, None, pool, &mut Vec::new())
                                .unwrap(),
                            &want,
                            "letters read again",
                        );
                        assert_same(
                            &streamed
                                .x_letter_frames(oid, &table, kept, pool, &mut Vec::new())
                                .unwrap(),
                            &want,
                            "letters of the kept block",
                        );
                    }
                }
            });
        }
    }
    assert!(ambiguous > 0, "a fixture with ambiguity runs");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1403-1405
/// LOSAT_X_TBXPACKXLATE: with `-db_hard_mask` the preliminary frames are still those of the stored
/// bases, and no block is kept for the letters' frames, for the sequences of a database with
/// ambiguity runs and of one in several volumes.
#[test]
fn hard_masked_streams_give_the_frames_of_the_stored_bases() {
    use crate::algorithm::common::db_mask_search::SearchMask;
    use crate::algorithm::common::x_db_stream::XDbStream;
    use crate::blastinput::db_mask::MaskKind;
    use crate::seqdb::{SeqDb, SeqType};
    let tests = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db");
    let (mut ambiguous, mut masked) = (0, 0);
    for name in ["mask_nucl_v4", "mask_nucl_v5", "mask_nucl_mv"] {
        let db = SeqDb::open(tests.join(name).to_str().unwrap(), SeqType::Nucleotide).unwrap();
        let hard = Some(SearchMask {
            algo_id: 11,
            kind: MaskKind::Hard,
        });
        let stream = XDbStream::new(&db, 1, "TBLASTX").unwrap().with_mask(hard);
        let subjects = Subjects::Stream(&stream);
        on_pools(|pool| {
            for id in [1, 4, 11] {
                let table = GeneticCode::from_id(id);
                for oid in 0..subjects.count() {
                    let want = subjects.with_search_bases(oid, |letters, bases| {
                        generate_frames(bases.unwrap_or(letters), &table)
                    });
                    let (_, frames, of_letters, kept) = subjects
                        .x_preliminary_frames(oid, &table, 0, pool, &mut Vec::new())
                        .unwrap()
                        .unwrap();
                    assert_same(&frames, &want, &format!("{name} {oid} code {id}"));
                    assert!(!of_letters && kept.is_none(), "{name} {oid}");
                }
            }
        });
        ambiguous += (0..subjects.count())
            .filter(|&oid| subjects.with_search_bases(oid, |_, bases| bases.is_some()))
            .count();
        let runs = |store: &PackedNucleotide| store.ambiguity_runs().len();
        masked += (0..subjects.count())
            .filter(|&oid| {
                runs(&stream.read_stage(oid).unwrap()) > runs(&stream.read(oid).unwrap())
            })
            .count();
    }
    assert!(ambiguous > 0, "a sequence with ambiguity runs");
    assert!(masked > 0, "a sequence with stored masks");
}

/// A read of a `-db` stream that fails during the search (`XDbStream::x_failing`) is the
/// `XReadError` of its subject's frames, preliminary and of the letters read again. A query
/// batch's failure (`XReadFailure`) keeps the error of the smallest ordinal id whose read
/// fails, whichever fails first, and skips the subjects after it only, so every subject
/// before it is searched at any number of threads.
#[test]
#[cfg_attr(
    all(target_os = "wasi", not(target_feature = "atomics")),
    ignore = "needs threads: wasm32-wasip1 has none"
)]
fn a_failed_read_of_the_stream_fails_the_batch_at_its_smallest_subject() {
    use crate::algorithm::common::x_db_stream::{XDbStream, XReadError};
    use crate::seqdb::{SeqDb, SeqType};
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db/nucl_v4");
    let db = SeqDb::open(path.to_str().unwrap(), SeqType::Nucleotide).unwrap();
    let table = GeneticCode::from_id(1);
    let count = db.num_seqs() as usize;
    let (smallest, last) = (count / 2, count - 1);
    let stream = XDbStream::new(&db, 4, "TBLASTX")
        .unwrap()
        .x_regrid(0)
        .x_failing(&[last, smallest], true);
    let subjects = Subjects::Stream(&stream);
    for oid in 0..count {
        let failing = oid == smallest || oid == last;
        let preliminary = subjects.x_preliminary_frames(
            oid,
            &table,
            0,
            &SearchPool::x_serial(crate::utils::stop::Stop::NONE),
            &mut Vec::new(),
        );
        let letters = subjects.x_letter_frames(
            oid,
            &table,
            None,
            &SearchPool::x_serial(crate::utils::stop::Stop::NONE),
            &mut Vec::new(),
        );
        for error in [preliminary.err(), letters.err()] {
            assert_eq!(error.is_some(), failing, "{oid}");
            assert!(error.is_none_or(|error| error.is::<XReadError>()), "{oid}");
        }
    }
    let failure = XReadFailure::new();
    failure.fail(last, anyhow::anyhow!("last"));
    assert!(failure.skips(last + 1) && !failure.skips(last) && !failure.skips(smallest + 1));
    failure.fail(smallest, anyhow::anyhow!("smallest"));
    failure.fail(last, anyhow::anyhow!("last again"));
    assert!(failure.skips(smallest + 1) && !failure.skips(smallest));
    assert_eq!(failure.take().unwrap().to_string(), "smallest");
    assert!(failure.take().is_none());
    let message = format!("the read of database sequence {smallest} failed");
    for _ in 0..20 {
        let failure = XReadFailure::new();
        let next = AtomicUsize::new(0);
        let searched = Mutex::new(Vec::new());
        std::thread::scope(|scope| {
            for _ in 0..4 {
                scope.spawn(|| loop {
                    let oid = next.fetch_add(1, Ordering::Relaxed);
                    if oid >= count {
                        break;
                    }
                    if failure.skips(oid) {
                        continue;
                    }
                    match subjects.x_preliminary_frames(
                        oid,
                        &table,
                        0,
                        &SearchPool::x_serial(crate::utils::stop::Stop::NONE),
                        &mut Vec::new(),
                    ) {
                        Ok(_) => searched.lock().unwrap().push(oid),
                        Err(error) => failure.fail(oid, error),
                    }
                });
            }
        });
        let error = failure.take().expect("a read failed");
        assert!(error.to_string().contains(&message), "{error}");
        let searched = searched.into_inner().unwrap();
        assert!((0..smallest).all(|oid| searched.contains(&oid)));
    }
}

#[test]
fn frames_of_stored_sequences_are_those_of_their_codes_and_stored_bases() {
    let mut stores = Vec::new();
    for (i, len) in [3usize, 7, 64, 1001, 300_001].into_iter().enumerate() {
        let packed: Vec<u8> = letters(i as u64 + 5, len / 4 + 1, &(0..=255).collect::<Vec<u8>>());
        stores.push(PackedNucleotide::from_stored(&packed, len, &[]));
        // Runs of ambiguity codes, also of A/C/G/T codes other than the stored base, and
        // one across a window border; the stored bases under them are arbitrary (D2).
        let mut runs = vec![
            AmbiguityRun {
                offset: 0,
                length: 1,
                ncbi4na: 15,
            },
            AmbiguityRun {
                offset: 2,
                length: 1,
                ncbi4na: 5,
            },
        ];
        if len > 1000 {
            runs.push(AmbiguityRun {
                offset: 500,
                length: 3,
                ncbi4na: 1,
            });
            runs.push(AmbiguityRun {
                offset: 900,
                length: 40,
                ncbi4na: 14,
            });
        }
        if len > 200_000 {
            runs.push(AmbiguityRun {
                offset: 196_600,
                length: 50,
                ncbi4na: 15,
            });
        }
        stores.push(PackedNucleotide::from_stored(&packed, len, &runs));
    }
    for id in [1, 2, 11] {
        on_pools(|pool| check(Subjects::Stored(&stores), &GeneticCode::from_id(id), pool));
    }
}

/// LOSAT_X_TBXFRAMEPAR: the pool form (`x_frames_on_pool`, windows of `window` codon starts on
/// `pool`) against the one pass of `=0` (`x_generate_frames_in_windows`) of the bytes `fill`
/// writes.
fn assert_pool_is_one_pass(
    len: usize,
    fill: &(dyn Fn(usize, &mut [u8]) + Sync),
    window: usize,
    table: &GeneticCode,
    pool: &SearchPool<'_>,
    what: &str,
) {
    assert_same(
        &x_frames_on_pool(len, window, fill, table, pool, &mut Vec::new()),
        &x_generate_frames_in_windows(len, &mut |from, out| fill(from, out), table),
        &format!("{what} window {window}"),
    );
}

/// The windows of the pool form's tests: small ones, so that a sequence of a few hundred bases
/// has many, and `X_FRAME_WINDOW`.
const WINDOWS: [usize; 7] = [1, 2, 3, 5, 7, 33, X_FRAME_WINDOW];

/// Records of letters with and without ambiguous letters (runs of `N`, every IUPAC letter in both
/// cases, `U`, a gap, bytes without a code) of lengths 0 to 10, around the borders of windows of
/// 7 and 33 codon starts (w * window - 3 to w * window + 3 for one to three windows), and of
/// 2 * X_FRAME_WINDOW - 3 to 2 * X_FRAME_WINDOW + 3 bases with an N block across the windows'
/// border.
fn pool_records() -> Vec<Vec<u8>> {
    let mut lengths: Vec<usize> = (0..=10).collect();
    for window in [7, 33] {
        for w in 1..=3 {
            lengths.extend(w * window - 3..=w * window + 3);
        }
    }
    let mut records = Vec::new();
    for (i, &len) in lengths.iter().enumerate() {
        let seed = i as u64 * 7 + 1;
        records.push(letters(seed, len, b"ACGTacgt"));
        records.push(letters(
            seed + 3,
            len,
            b"ACGTACGTacgtNNNNNnRrYyKkMmSsWwBbDdHhVvUu-*0 ",
        ));
        let mut runs = letters(seed + 5, len, b"ACGTacgt");
        for at in (0..len).step_by(11) {
            let end = (at + 1 + at % 7).min(len);
            runs[at..end].fill(b'N');
        }
        records.push(runs);
    }
    for d in [-3isize, -1, 0, 2, 3] {
        let len = (2 * X_FRAME_WINDOW).saturating_add_signed(d);
        let mut block = letters(d.unsigned_abs() as u64 + 77, len, b"ACGTacgtRY");
        block[X_FRAME_WINDOW - 500..X_FRAME_WINDOW + 500].fill(b'N');
        records.push(block);
    }
    // Windows with more draws than one call of `x_skip_draws` takes.
    let mut mostly_n = letters(5, 2 * X_FRAME_WINDOW + 5, b"ACGT");
    mostly_n[100..X_FRAME_WINDOW + 90_000].fill(b'N');
    records.push(mostly_n);
    // `U` draws nothing, but its record's frames are not said to be those of its letters.
    records.push(b"U".repeat(100));
    records.push(letters(6, 100, b"ACGTUu"));
    records
}

/// LOSAT_X_TBXFRAMEPAR: the frames of a record made on the pool (`x_record_frames_on_pool`) are
/// those of the one pass that draws as it fills its windows (`x_resolved_frames_one_pass`, `=0`)
/// and those of the bases of `preliminary_subject_bases`, and are said to be the frames of its
/// letters when that has no bases to give; with either value of LOSAT_X_TBXRESOLVE, for small
/// windows and the search's own, on both pools.
#[test]
fn record_frames_on_the_pool_are_those_of_the_one_pass() {
    let records = pool_records();
    on_pools(|pool| {
        for id in [1, 4, 11] {
            let table = GeneticCode::from_id(id);
            for (i, record) in records.iter().enumerate() {
                // The long records with code 1 only.
                if record.len() > 1000 && id != 1 {
                    continue;
                }
                let bases = preliminary_subject_bases(record);
                let want = generate_frames(bases.as_deref().unwrap_or(record), &table);
                for by_table in [true, false] {
                    let what = format!("record {i} code {id} table {by_table}");
                    let one_pass = x_resolved_frames_one_pass(record, &table, by_table);
                    assert_same(&one_pass, &want, &what);
                    for window in WINDOWS {
                        // The long records only with the search's windows.
                        if record.len() > 1000 && window < X_FRAME_WINDOW {
                            continue;
                        }
                        let (got, of_letters) = x_record_frames_on_pool(
                            record,
                            &table,
                            by_table,
                            pool,
                            window,
                            &mut Vec::new(),
                        );
                        assert_eq!(of_letters, bases.is_none(), "{what} window {window}");
                        assert_same(&got, &want, &format!("{what} window {window}"));
                    }
                }
            }
        }
    });
}

/// What happens to a window of `x_frames_on_pool`: a thread takes it, or has filled it.
#[derive(Clone, Copy, Debug)]
enum Event {
    Start(usize),
    Fill(usize),
}

/// Every order of the starts and the fills of `windows` windows in which the windows start in
/// order and each is filled after its start.
fn orders(windows: usize) -> Vec<Vec<Event>> {
    fn extend(windows: usize, started: usize, open: &[usize], so_far: &[Event]) -> Vec<Vec<Event>> {
        if started == windows && open.is_empty() {
            return vec![so_far.to_vec()];
        }
        let mut all = Vec::new();
        let with = |event| [so_far, &[event]].concat();
        if started < windows {
            let open = [open, &[started]].concat();
            all.extend(extend(
                windows,
                started + 1,
                &open,
                &with(Event::Start(started)),
            ));
        }
        for (i, &w) in open.iter().enumerate() {
            let mut rest = open.to_vec();
            rest.remove(i);
            all.extend(extend(windows, started, &rest, &with(Event::Fill(w))));
        }
        all
    }
    extend(windows, 0, &[], &[])
}

/// LOSAT_X_TBXFRAMEPAR: `XResolvedWindows` gives every window the bases of
/// `preliminary_subject_bases`, in every order in which threads can take and fill four windows (a
/// window taken before the one before it is filled, and after): with ambiguous letters on both
/// sides of a window's end, in the last two letters and everywhere, and with `U` only. Where a
/// window is filled before the next one is taken, the next one starts from the state it hands on;
/// a window filled later hands nothing on.
#[test]
fn windows_resolve_the_same_bases_in_every_order() {
    const WINDOW: usize = 7;
    let with_n = |places: &[usize]| {
        let mut record = letters(3, 4 * WINDOW + 2, b"ACGTacgt");
        for &at in places {
            record[at] = b'N';
        }
        record
    };
    let records = [
        with_n(&[6, 7, 8, 13, 14]),
        with_n(&[5, 6, 9, 20, 21, 22, 23]),
        with_n(&[28, 29]),
        b"N".repeat(4 * WINDOW + 2),
        letters(4, 4 * WINDOW + 2, b"ACGTNRYKMSWBDHVnryUu-*"),
        letters(9, 3 * WINDOW + 3, b"ACGTNRYKMSWBDHVnryUu-*"),
        b"U".repeat(4 * WINDOW + 2),
    ];
    let orders = orders(4);
    assert_eq!(orders.len(), 105);
    for (i, record) in records.iter().enumerate() {
        let bases = preliminary_subject_bases(record).expect("a letter to resolve");
        let draws: Vec<AtomicUsize> = record
            .chunks(WINDOW)
            .map(|letters| AtomicUsize::new(x_count_letters(letters).0))
            .collect();
        for order in &orders {
            for by_table in [true, false] {
                let what = format!("record {i} order {order:?} table {by_table}");
                let resolved = XResolvedWindows::new(record, by_table, &draws);
                let mut starts = [const { None }; 4];
                let mut started = 0;
                for &event in order {
                    match event {
                        Event::Start(w) => {
                            starts[w] = Some(resolved.start(w));
                            started = w + 1;
                        }
                        Event::Fill(w) => {
                            let from = w * WINDOW;
                            let mut out = vec![0; (WINDOW + 2).min(record.len() - from)];
                            let before = resolved.taken().after.is_some();
                            resolved.fill(starts[w].take().unwrap(), from, &mut out);
                            assert_eq!(out, bases[from..from + out.len()], "window {w} {what}");
                            assert_eq!(
                                resolved.taken().after.is_some(),
                                before || started == w + 1,
                                "window {w} {what}"
                            );
                        }
                    }
                }
            }
        }
    }
}

/// `x_skip_draws` takes as many draws as it is asked for, also more than one call's block.
#[test]
fn skipped_draws_are_draws() {
    for draws in [
        0,
        1,
        34,
        X_COUNT_BLOCK - 1,
        X_COUNT_BLOCK,
        3 * X_COUNT_BLOCK + 5,
    ] {
        let (mut skipped, mut drawn) = (NcbiRandom::new(77), NcbiRandom::new(77));
        x_skip_draws(&mut skipped, draws);
        for _ in 0..draws {
            drawn.get_rand();
        }
        for _ in 0..40 {
            assert_eq!(skipped.get_rand(), drawn.get_rand(), "{draws} draws");
        }
    }
}

/// LOSAT_X_TBXFRAMEPAR: the fills of stored sequences (`bases_into`, the preliminary stage's with
/// `LOSAT_X_TBXPACKXLATE=0`, and `letters_to`, the letters') and of records (a copy of the letters) give the pool form the
/// frames of the one pass, with ambiguity runs (stored bases under them arbitrary) and without,
/// for small windows and `X_FRAME_WINDOW`, on both pools; and so do the views of a `-db` stream's
/// blocks of every fixture database.
#[test]
fn fills_give_the_pool_form_the_frames_of_the_one_pass() {
    use crate::algorithm::common::x_db_stream::XDbStream;
    use crate::seqdb::{SeqDb, SeqType};
    let records = pool_records();
    let mut stores: Vec<PackedNucleotide> = records
        .iter()
        .filter_map(|record| PackedNucleotide::from_subject_letters(record))
        .collect();
    for (i, len) in [3usize, 7, 64, 1001, 2 * X_FRAME_WINDOW + 1]
        .into_iter()
        .enumerate()
    {
        let packed: Vec<u8> = letters(i as u64 + 5, len / 4 + 1, &(0..=255).collect::<Vec<u8>>());
        let mut runs = vec![AmbiguityRun {
            offset: 0,
            length: 1,
            ncbi4na: 15,
        }];
        if len > 60 {
            runs.push(AmbiguityRun {
                offset: 30,
                length: 20,
                ncbi4na: 14,
            });
        }
        if len > X_FRAME_WINDOW {
            runs.push(AmbiguityRun {
                offset: X_FRAME_WINDOW as u32 - 40,
                length: 80,
                ncbi4na: 15,
            });
        }
        stores.push(PackedNucleotide::from_stored(&packed, len, &runs));
    }
    let table = GeneticCode::from_id(1);
    on_pools(|pool| {
        for (i, store) in stores.iter().enumerate() {
            let view = store.view();
            for window in WINDOWS {
                if store.len() > 2000 && window < X_FRAME_WINDOW {
                    continue;
                }
                let what = format!("store {i}");
                assert_pool_is_one_pass(
                    store.len(),
                    &|from, out| store.bases_into(from, out),
                    window,
                    &table,
                    pool,
                    &what,
                );
                assert_pool_is_one_pass(
                    view.len(),
                    &|from, out| view.letters_to(from, out),
                    window,
                    &table,
                    pool,
                    &what,
                );
            }
        }
        for (i, record) in records.iter().enumerate() {
            for window in WINDOWS {
                if record.len() > 2000 && window < X_FRAME_WINDOW {
                    continue;
                }
                assert_pool_is_one_pass(
                    record.len(),
                    &|from, out| out.copy_from_slice(&record[from..from + out.len()]),
                    window,
                    &table,
                    pool,
                    &format!("record {i}"),
                );
            }
        }
    });
    let tests = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    for name in ["seqdb/db/nucl_v4", "seqdb/db/nucl_v5", "seqdb/db/nucl_mv"] {
        let db = SeqDb::open(tests.join(name).to_str().unwrap(), SeqType::Nucleotide).unwrap();
        let stream = XDbStream::new(&db, 1, "TBLASTX")
            .unwrap()
            .x_regrid(u64::MAX);
        on_pools(|pool| {
            for oid in 0..db.num_seqs() as usize {
                stream
                    .with_block(oid, |sequence| {
                        sequence.with_view(|view| {
                            for window in [1, 7, 33, X_FRAME_WINDOW] {
                                let what = format!("{name} {oid}");
                                assert_pool_is_one_pass(
                                    view.len(),
                                    &|from, out| view.bases_into(from, out),
                                    window,
                                    &table,
                                    pool,
                                    &what,
                                );
                                assert_pool_is_one_pass(
                                    view.len(),
                                    &|from, out| view.letters_to(from, out),
                                    window,
                                    &table,
                                    pool,
                                    &what,
                                );
                            }
                        });
                        Ok(())
                    })
                    .unwrap();
            }
        });
    }
}

/// `x_count_letters` counts, for every byte, a draw exactly where `resolve_ncbi4na_base` takes one
/// from `CRandom` (where `ONE_BASE` has no base) and a `U` for both cases of it, and neither exactly
/// for the letters of `is_unambiguous`; and the counts of many letters are the sums of theirs, for
/// lengths around the 128 letters it adds at once.
#[test]
fn letters_are_counted_as_they_draw() {
    let mut each = Vec::new();
    for byte in 0..=u8::MAX {
        let (mut random, mut untouched) = (NcbiRandom::new(99), NcbiRandom::new(99));
        crate::core::blast_encoding::resolve_ncbi4na_base(ncbi4na_of(byte), &mut random);
        let undrawn = (0..40).all(|_| random.get_rand() == untouched.get_rand());
        let (draws, uracils) = x_count_letters(&[byte]);
        assert_eq!(draws, usize::from(!undrawn), "byte {byte}");
        assert_eq!(ONE_BASE[usize::from(byte)] == 0, draws == 1, "byte {byte}");
        assert_eq!(uracils, usize::from(b"Uu".contains(&byte)), "byte {byte}");
        assert_eq!(is_unambiguous(&[byte]), draws + uracils == 0, "byte {byte}");
        each.push((draws, uracils));
    }
    let bytes: Vec<u8> = (0..=u8::MAX).cycle().take(1000).collect();
    for sequence in [bytes, vec![b'A'; 300], vec![b'u'; 300], vec![b'N'; 300]] {
        for len in [0, 1, 127, 128, 129, 255, 256, 257, sequence.len()] {
            let letters = &sequence[..len];
            let sum = letters.iter().fold((0, 0), |(draws, uracils), &letter| {
                let (d, u) = each[usize::from(letter)];
                (draws + d, uracils + u)
            });
            assert_eq!(x_count_letters(letters), sum, "{len} letters");
        }
    }
}
