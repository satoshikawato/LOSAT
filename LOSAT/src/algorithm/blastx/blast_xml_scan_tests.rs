//! The read of the queries before the search (`scan_queries`): a title the documents cannot
//! write is refused where a report that they write holds it, and a `-subject` XML2 or JSON
//! document never writes the last query before a batch that stops the run.
use super::*;

/// A record of `letters` pseudo-random nucleotides (valid contexts, as `reader_batch`'s tests
/// make them) with the title `title`.
fn record(title: &str, letters: usize) -> FastaRecord {
    let mut state = letters as u64 + 12345;
    let sequence = (0..letters)
        .map(|_| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[(state >> 60) as usize & 3]
        })
        .collect();
    FastaRecord {
        internal_id: String::new(),
        title: title.as_bytes().to_vec(),
        sequence,
        lowercase_masks: Vec::new(),
        source: None,
        around: None,
        skipped: None,
    }
}

/// Scans the reader batches `batches`, then ends the read with an error (`stops`: a reader
/// error) or at the end of the queries.
fn scan(batches: &[Vec<FastaRecord>], stops: bool, holds_back: bool) -> Result<QueryScan> {
    let options = super::super::stage_c_tests::options();
    scan_queries(
        &options,
        holds_back,
        true,
        None,
        (None, None),
        &mut |deliver| {
            for batch in batches {
                deliver(batch)?;
            }
            if stops {
                anyhow::bail!("a reader error");
            }
            Ok(())
        },
    )
}

#[test]
fn the_last_query_before_a_stop_is_checked_only_where_its_report_is_written() {
    let plain = || record("plain", 300);
    let bad = || record(", ,", 300);
    let refused =
        |scanned: Result<QueryScan>| scanned.err().is_some_and(|error| error.is::<XmlRefusal>());
    // The last query of the batch before a reader error: held back and never written.
    let held = [vec![plain(), bad()]];
    let found = scan(&held, true, true).unwrap();
    assert_eq!(found.stops_after, Some(2));
    // BLAST XML and `-db` write it.
    assert!(refused(scan(&held, true, false)));
    // At the end of the queries the epilog writes it.
    assert!(refused(scan(&held, false, true)));
    // A later batch that NCBI writes: written when its first query arrives.
    assert!(refused(scan(
        &[vec![plain(), bad()], vec![plain()]],
        true,
        true
    )));
    // A later batch that NCBI fails at its set-up (no valid context, a query without
    // letters) stops the run before it, as a reader error does; its records are not read.
    let empty = [vec![plain(), bad()], vec![record(", ,", 0)]];
    let found = scan(&empty, false, true).unwrap();
    assert_eq!(found.stops_after, Some(2));
    assert!(refused(scan(&empty, false, false)));
    // A title before the last of its batch is written when the next query arrives.
    assert!(refused(scan(&[vec![bad(), plain()]], true, true)));
    // A run that stops at its first batch writes nothing.
    let found = scan(&[], true, true).unwrap();
    assert_eq!(found.stops_after, None);
    // A run whose XML format fails for its matrix name writes no report and no title
    // (`xml_matrix_failure`, probe K4f of line RG): its batches are read, no title is checked.
    let options = super::super::stage_c_tests::options();
    let found = scan_queries(&options, false, false, None, (None, None), &mut |deliver| {
        deliver(&[bad(), plain()])?;
        deliver(&[bad()])
    })
    .unwrap();
    assert_eq!(found.stops_after, None);
}

// Under `-parse_deflines` the read adds each batch that NCBI does not fail to the scopes of the
// queries, and LOSAT's refusal of two queries with one id stops it at the batch of the second
// (line WQA D10 round 4, 2026-11-20): the batch before is written, the refused batch's titles
// are not checked, and the search's add of that batch gives the refusal. A batch that NCBI fails
// at its set-up adds nothing (review M3, 2026-11-20). A record with every id of an earlier one
// is a repeat that LOSAT follows (`RepeatQuery`, line RG-KB item 7d): its batch is not refused,
// and its own title is not checked (its result shows the earlier record's); the refusal stays
// for a record with a new id and an earlier one (`>gi|5|lcl|q1` after `>q1`).
#[test]
fn a_refusal_of_two_queries_with_one_id_stops_the_read_at_its_batch() {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    use crate::blastinput::query_batch::{QueryScopeSpan, QueryScopes};
    let parsed = |names: &[&str], letters: &[u8]| -> Vec<FastaRecord> {
        let mut text = Vec::new();
        for name in names {
            text.extend_from_slice(format!(">{name}\n").as_bytes());
            text.extend_from_slice(letters);
            text.push(b'\n');
        }
        let config = ReaderConfig::query("BLASTX", false, false).with_parse_deflines(true);
        // The ids that the reader read (`FastaRecord::believed`), on BLASTX's records.
        read_all(
            &mut FastaInputSource::from_bytes(&text, config),
            &mut |_| Ok(()),
        )
        .unwrap()
        .into_iter()
        .map(|read| FastaRecord {
            internal_id: "Query_1".to_string(),
            title: read.title,
            sequence: letters.to_vec(),
            lowercase_masks: Vec::new(),
            source: read.source,
            around: None,
            skipped: None,
        })
        .collect()
    };
    let options = super::super::stage_c_tests::options();
    let letters = record("x", 300).sequence.clone();
    let first = parsed(&["q1", "q2"], &letters);
    // The second `q1`, with a title that the documents refuse: a repeat, read on.
    let mut repeat = parsed(&["q1"], &letters);
    repeat[0].title = b", ,".to_vec();
    let found = scan_queries(
        &options,
        false,
        true,
        Some(QueryScopes::new(QueryScopeSpan::Run, "BLASTX")),
        (None, None),
        &mut |deliver| {
            deliver(&first)?;
            deliver(&repeat)
        },
    )
    .unwrap();
    assert_eq!(found.stops_after, None);
    // `lcl|q1` with a new id, with a title that the documents refuse.
    let mut second = parsed(&["gi|5|lcl|q1"], &letters);
    second[0].title = b", ,".to_vec();
    let found = scan_queries(
        &options,
        false,
        true,
        Some(QueryScopes::new(QueryScopeSpan::Run, "BLASTX")),
        (None, None),
        &mut |deliver| {
            deliver(&first)?;
            deliver(&second)
        },
    )
    .unwrap();
    assert_eq!(found.stops_after, Some(2));
    let mut scopes = found.query_scopes.expect("the scopes read ahead");
    let ids = |batch: &[FastaRecord]| -> Vec<_> {
        batch
            .iter()
            .map(|record| (record.believed().cloned(), record.sequence.len()))
            .collect()
    };
    let add = |scopes: &mut QueryScopes, batch: &[FastaRecord], first: usize| {
        let ids = ids(batch);
        scopes.add_batch_ids(ids.iter().map(|(ids, len)| (ids.as_ref(), *len)), first)
    };
    add(&mut scopes, &first, 0).unwrap();
    let refusal = add(&mut scopes, &second, 2).unwrap_err().to_string();
    assert!(
        refusal.contains("two query records have the Seq-id lcl|q1"),
        "{refusal}"
    );
    // The second `q1` without letters: NCBI fails its batch, which adds nothing.
    let empty = parsed(&["q1"], &[]);
    let found = scan_queries(
        &options,
        false,
        true,
        Some(QueryScopes::new(QueryScopeSpan::Run, "BLASTX")),
        (None, None),
        &mut |deliver| {
            deliver(&first)?;
            deliver(&empty)
        },
    )
    .unwrap();
    assert_eq!(found.stops_after, Some(2));
    let mut scopes = found.query_scopes.expect("the scopes read ahead");
    add(&mut scopes, &first, 0).unwrap();
    add(&mut scopes, &empty, 2).unwrap();
}

/// The (title, letters) of every record that the search's stream of `file` reads.
fn search_reads(
    settings: &super::super::input_source::QueryStreamSettings,
    file: crate::blastinput::input_files::InputFile,
    batch_size: usize,
) -> Vec<(Vec<u8>, Vec<u8>)> {
    let mut read = Vec::new();
    settings
        .stream(file, Default::default())
        .read_batches(
            false,
            batch_size,
            None,
            &mut |batch| {
                read.extend(
                    batch
                        .iter()
                        .map(|record| (record.title.clone(), record.sequence.clone())),
                );
                Ok(())
            },
            &mut |_| Ok(()),
            &mut crate::algorithm::blastx::input_source::no_wait,
        )
        .unwrap();
    read
}

// The read before the search takes the open query file, reads it as the search does and gives
// the same open file back at the position it had (no second handle, which the WASI targets
// cannot make): the search then reads every record from there, as from a file nothing read.
#[test]
fn the_read_before_the_search_gives_the_open_file_back_where_it_was() {
    use std::io::{Seek, SeekFrom};
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-blastx-prescan-{}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("query.fna");
    let mut text = Vec::new();
    for (number, letters) in [(1, 300), (2, 450), (3, 120), (4, 300)] {
        let query = record("", letters);
        text.extend_from_slice(format!(">q{number} query {number}\n").as_bytes());
        for line in query.sequence.chunks(60) {
            text.extend_from_slice(line);
            text.push(b'\n');
        }
    }
    std::fs::write(&path, &text).unwrap();
    let second = text.windows(4).position(|w| w == b">q2 ").unwrap() as u64;
    let settings = super::super::input_source::QueryStreamSettings {
        program: super::super::args::ProgramName::BLASTX,
        parse_deflines: false,
        id_scope: None,
        strand: crate::report::archive::bioseq::SeqLocStrand::Both,
        data_loaders: false,
        batch_count: None,
    };
    let options = super::super::stage_c_tests::options();
    let open = |start: u64| {
        let mut file =
            crate::blastinput::input_files::InputFile::from(std::fs::File::open(&path).unwrap());
        file.seek(SeekFrom::Start(start)).unwrap();
        file
    };
    // A batch of every query, a batch per query (the reader's refills), and no batch.
    for batch_size in [100_000, 100, 0] {
        for start in [0, second] {
            let unread = search_reads(&settings, open(start), batch_size.max(1));
            assert_eq!(unread.len(), if start == 0 { 4 } else { 3 });
            let file = open(start);
            #[cfg(unix)]
            let descriptor = std::os::fd::AsRawFd::as_raw_fd(&*file);
            let (scan, mut file) = prescan_queries(
                file,
                &path,
                &settings,
                &options,
                false,
                batch_size,
                None,
                false,
                true,
                &|_| None,
                None,
            )
            .unwrap();
            assert_eq!(scan.stops_after, None);
            // The same open file, at the position it had.
            #[cfg(unix)]
            assert_eq!(std::os::fd::AsRawFd::as_raw_fd(&*file), descriptor);
            assert_eq!(file.stream_position().unwrap(), start, "{batch_size}");
            assert_eq!(
                search_reads(&settings, file, batch_size.max(1)),
                unread,
                "{batch_size} {start}"
            );
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// `prescan_queries` handles cross-batch exact and differing-letter full-id repeats in one pass
// (rewinding to `start`), refuses partial-id matches at their batch, and copies `IdScope` on
// `-subject` without mutating the search's original `IdScope`.
#[test]
fn prescan_queries_handles_cross_batch_repeats_and_isolates_subject_id_scope() {
    use crate::blastinput::query_batch::{BatchCount, QueryScopeSpan, QueryScopes};
    use std::io::Seek;
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-blastx-prescan-repeats-{}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let seq_a = record("", 300).sequence.clone();
    let seq_b: Vec<u8> = seq_a
        .iter()
        .map(|&b| if b == b'A' { b'C' } else { b'A' })
        .collect();
    let options = super::super::stage_c_tests::options();
    let write_fasta = |name: &str, entries: &[(&str, &[u8])]| {
        let path = dir.join(name);
        let mut text = Vec::new();
        for &(def, seq) in entries {
            text.extend_from_slice(format!(">{def}\n").as_bytes());
            text.extend_from_slice(seq);
            text.push(b'\n');
        }
        std::fs::write(&path, &text).unwrap();
        path
    };
    let make_settings = |id_scope: Option<std::sync::Arc<crate::seqid::id_scope::IdScope>>| {
        super::super::input_source::QueryStreamSettings {
            program: super::super::args::ProgramName::BLASTX,
            parse_deflines: true,
            id_scope,
            strand: crate::report::archive::bioseq::SeqLocStrand::Both,
            data_loaders: false,
            batch_count: BatchCount::of_search(true, false, true, "BLASTX"),
        }
    };
    let run_prescan =
        |path: &std::path::Path, settings: &super::super::input_source::QueryStreamSettings| {
            let file =
                crate::blastinput::input_files::InputFile::from(std::fs::File::open(path).unwrap());
            prescan_queries(
                file,
                path,
                settings,
                &options,
                false,
                100,
                None,
                false,
                true,
                &|_| Some(QueryScopes::new(QueryScopeSpan::Run, "BLASTX")),
                None,
            )
            .unwrap()
        };

    // 1. Distinct queries across batches (`-db -outfmt 5`).
    let distinct = write_fasta("distinct.fna", &[("q1 a", &seq_a), ("q2 b", &seq_b)]);
    let (scan, mut file) = run_prescan(&distinct, &make_settings(None));
    assert_eq!((scan.stops_after, scan.queries), (None, 2));
    assert_eq!(file.stream_position().unwrap(), 0);

    // 2. Cross-batch exact repeat (`-db -outfmt 5`): accepted in one pass and rewound.
    let repeat = write_fasta(
        "repeat.fna",
        &[("q1 a", &seq_a), ("q2 b", &seq_b), ("q1 a", &seq_a)],
    );
    let (scan, mut file) = run_prescan(&repeat, &make_settings(None));
    assert_eq!((scan.stops_after, scan.queries), (None, 3));
    assert_eq!(file.stream_position().unwrap(), 0);

    // 3. Cross-batch differing-letter full-id repeat (`-db -outfmt 5`): accepted; partial-id
    // match (`gi|5|lcl|q1`) stops at batch 1.
    let diff = write_fasta("diff.fna", &[("q1 a", &seq_a), ("q1 a", &seq_b)]);
    let (scan, mut file) = run_prescan(&diff, &make_settings(None));
    assert_eq!((scan.stops_after, scan.queries), (None, 2));
    assert_eq!(file.stream_position().unwrap(), 0);
    let partial = write_fasta(
        "partial.fna",
        &[("q1 a", &seq_a), ("gi|5|lcl|q1 a", &seq_b)],
    );
    let (scan, _) = run_prescan(&partial, &make_settings(None));
    assert_eq!(scan.stops_after, Some(1));

    // 4. `-subject` with `IdScope`: prescan uses its own copy and leaves the original `IdScope`
    // untouched for the main search stream.
    let orig_scope = std::sync::Arc::new(crate::seqid::id_scope::IdScope::default());
    let settings = make_settings(Some(orig_scope.clone()));
    let (scan, file) = run_prescan(&repeat, &settings);
    assert_eq!((scan.stops_after, scan.queries), (None, 3));
    let other_subject = |scope: &crate::seqid::id_scope::IdScope| {
        scope.add_record(
            &[crate::seqid::model::ParsedSeqId::Local(
                crate::seqid::model::ObjectId::Str(b"q1".to_vec()),
            )],
            None,
            "subject",
        )
    };
    // Original `IdScope` has seen no queries yet (subject q1 does not conflict until main stream).
    let differs =
        |collision| matches!(collision, crate::seqid::id_scope::Collision::Differs { .. });
    assert!(!differs(other_subject(&orig_scope.copy())));
    assert_eq!(search_reads(&settings, file, 100).len(), 3);
    assert!(differs(other_subject(&orig_scope.copy())));

    std::fs::remove_dir_all(&dir).unwrap();
}
