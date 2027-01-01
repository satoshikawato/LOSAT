use super::*;
use crate::blastinput::app::Program;

#[test]
fn archive_format_is_read_like_print_archive() {
    let of = |value: &str| ArchiveEncoding::of(Some(OsStr::new(value)));
    assert_eq!(ArchiveEncoding::of(None), ArchiveEncoding::Text);
    assert_eq!(of(""), ArchiveEncoding::Text);
    assert_eq!(of("xml"), ArchiveEncoding::Xml);
    assert_eq!(of("XML"), ArchiveEncoding::Xml);
    assert_eq!(of("Xml"), ArchiveEncoding::Xml);
    assert_eq!(of("bin"), ArchiveEncoding::Binary);
    assert_eq!(of("BIN"), ArchiveEncoding::Binary);
    assert_eq!(of("binary"), ArchiveEncoding::Binary);
    assert_eq!(of("bin foo"), ArchiveEncoding::Binary);
    assert_eq!(of(" bin"), ArchiveEncoding::Nothing);
    assert_eq!(of("asn"), ArchiveEncoding::Nothing);
    assert_eq!(of("text"), ArchiveEncoding::Nothing);
    assert_eq!(of("foo"), ArchiveEncoding::Nothing);
    assert_eq!(of("xmlx"), ArchiveEncoding::Nothing);
    assert_eq!(of("bi"), ArchiveEncoding::Nothing);
}

#[test]
fn the_search_space_option_carries_over_unsearched_batches() {
    let handle = ArchiveHandle::new(
        ArchiveEncoding::Text,
        ArchiveRequest {
            program: "blastp",
            application: "blastp",
            service: "plain",
            algorithm: Vec::new(),
            database: None,
            subjects: None,
            step_number: None,
        },
        OptionsHandle::default(),
    );
    let searched = |space| {
        Some(writer::SearchedContext0 {
            space,
            query_length: 142,
        })
    };
    let space = |handle: &ArchiveHandle, searched| search_space(&handle.request_sets(searched));
    assert_eq!(space(&handle, None), None);
    assert_eq!(space(&handle, searched(8738)), Some(8738));
    assert_eq!(space(&handle, None), Some(8738));
    assert_eq!(space(&handle, searched(0)), Some(0));
    assert_eq!(space(&handle, None), Some(0));
    // A statistics length of 0, and a negative one (probe run2 of line RG D1a-3: the query's
    // length, 142): the run's options handle is set once, so each case has its own.
    let with_length = |length| {
        let handle = ArchiveHandle::new(
            ArchiveEncoding::Text,
            ArchiveRequest {
                program: "blastp",
                application: "blastp",
                service: "plain",
                algorithm: Vec::new(),
                database: None,
                subjects: None,
                step_number: None,
            },
            OptionsHandle::default(),
        );
        handle
            .options()
            .set_database_filter(Vec::new(), length)
            .unwrap();
        handle
    };
    assert_eq!(
        space(&with_length(RequestLength::Lengths(None)), searched(8738)),
        Some(0)
    );
    assert_eq!(
        space(
            &with_length(RequestLength::Lengths(Some((i64::MIN + 1, 23)))),
            searched(15_876)
        ),
        Some(142)
    );
    assert_eq!(
        space(
            &with_length(RequestLength::Lengths(Some((-1, -5)))),
            Some(writer::SearchedContext0 {
                space: 0,
                query_length: 0,
            })
        ),
        Some(0)
    );
}

/// The `EffectiveSearchSpace` option among a request's sets.
pub(super) fn search_space(sets: &[options::Param]) -> Option<i64> {
    sets.iter()
        .find(|param| param.name() == "EffectiveSearchSpace")
        .map(|param| match param.value {
            options::ParamValue::BigInteger(space) => space,
            ref other => panic!("EffectiveSearchSpace {other:?}"),
        })
}

/// The application's parameters come first and each batch's set-up's before its search
/// space, by `x_AttachValue` (rpsblast's documents after the first, NCBI BLAST+ 2.17.0
/// `p9.rps.3v.q40.n1.f6`, `p9.rps.err.nofreq`).
#[test]
fn the_handle_sets_fold_in_ncbis_order() {
    use options::{Param, ParamValue};
    let handle = OptionsHandle::default();
    handle
        .set_search_sets(
            vec![Param::new(
                fields::COMPOSITION_BASED_STATS,
                ParamValue::Integer(0),
            )],
            vec![
                Param::new(fields::DB_LENGTH, ParamValue::BigInteger(560)),
                Param::new(fields::MATRIX_NAME, ParamValue::Str(b"BLOSUM62".to_vec())),
            ],
            Vec::new(),
        )
        .unwrap();
    assert!(handle
        .set_search_sets(Vec::new(), Vec::new(), Vec::new())
        .is_err());
    let mut carry = HandleCarry::default();
    let names = |carry: &HandleCarry| -> Vec<&'static str> {
        handle
            .request_sets(carry)
            .iter()
            .map(|param| param.name())
            .collect()
    };
    assert_eq!(names(&carry), ["CompositionBasedStats"]);
    handle.pass(&mut carry, None);
    assert_eq!(
        names(&carry),
        ["CompositionBasedStats", "DbLength", "MatrixName"]
    );
    let searched = |space| {
        Some(writer::SearchedContext0 {
            space,
            query_length: 142,
        })
    };
    handle.pass(&mut carry, searched(85_680));
    handle.pass(&mut carry, searched(96_628));
    assert_eq!(
        names(&carry),
        [
            "CompositionBasedStats",
            "DbLength",
            "MatrixName",
            "EffectiveSearchSpace"
        ]
    );
    assert_eq!(search_space(&handle.request_sets(&carry)), Some(96_628));
}

// psiblast `-phi_pattern` (PS8a fix round 1): psiblast resets the composition-based statistics
// after each batch, which PHI-BLAST's options never set: the reset comes after the batch's search
// space and stays there (NCBI BLAST+ 2.17.0 `st.multi`: requests 2 and 3 hold
// `EffectiveSearchSpace`, then `CompositionBasedStats 0`; `st.multi.p250`, a batch NCBI does not
// search, only the latter).
#[test]
fn the_after_batch_sets_follow_the_search_space() {
    use options::{Param, ParamValue};
    let handle = OptionsHandle::default();
    handle
        .set_search_sets(
            Vec::new(),
            Vec::new(),
            vec![Param::new(
                fields::COMPOSITION_BASED_STATS,
                ParamValue::Integer(0),
            )],
        )
        .unwrap();
    let names = |carry: &HandleCarry| -> Vec<&'static str> {
        handle
            .request_sets(carry)
            .iter()
            .map(|param| param.name())
            .collect()
    };
    let mut carry = HandleCarry::default();
    assert!(names(&carry).is_empty());
    let searched = |space| {
        Some(writer::SearchedContext0 {
            space,
            query_length: 104,
        })
    };
    handle.pass(&mut carry, searched(338_444));
    assert_eq!(
        names(&carry),
        ["EffectiveSearchSpace", "CompositionBasedStats"]
    );
    handle.pass(&mut carry, searched(338_000));
    assert_eq!(
        names(&carry),
        ["EffectiveSearchSpace", "CompositionBasedStats"]
    );
    assert_eq!(search_space(&handle.request_sets(&carry)), Some(338_000));
    let mut unsearched = HandleCarry::default();
    handle.pass(&mut unsearched, None);
    assert_eq!(names(&unsearched), ["CompositionBasedStats"]);
    // An archive's request is written within its batch, before the sets after it (NCBI BLAST+
    // 2.17.0 `r.it2.11` of item PS8b: the archive of a PHI-BLAST query's round 2 holds no
    // `CompositionBasedStats`).
    let mut archive = HandleCarry::default();
    handle.pass_search(&mut archive, searched(66_050));
    assert_eq!(names(&archive), ["EffectiveSearchSpace"]);
}

#[test]
fn the_tee_saves_lines_for_the_next_archive() {
    let handle = ArchiveHandle::new(
        ArchiveEncoding::Text,
        ArchiveRequest {
            program: "blastn",
            application: "blastn",
            service: "plain",
            algorithm: Vec::new(),
            database: None,
            subjects: None,
            step_number: None,
        },
        OptionsHandle::default(),
    );
    let mut seen: Vec<u8> = Vec::new();
    {
        let mut tee = DiagTee::new(&mut seen, handle.clone());
        tee.write_all(b"Warning: [blastn] a  b\n").unwrap();
    }
    assert_eq!(seen, b"Warning: [blastn] a  b\n");
    assert_eq!(
        handle.take_messages(),
        vec![(1, b"Warning: [blastn] a b".to_vec())]
    );
    assert!(handle.take_messages().is_empty());
}

/// NCBI 2.17.0 (`blastp -seqidlist` of a list with a token of form feeds, `-outfmt 11`; line RG-F3
/// item O-3): the `cerr` line of the dropped token is on standard error, before the posts after it,
/// and is no message of the archive; a post is one message of its severity, a post of several
/// lines too, also after a muted write; a handle muted before the writes saves neither.
#[test]
fn run_diagnostics_saves_a_post_once_and_never_a_cerr_text() {
    let handle = ArchiveHandle::new(
        ArchiveEncoding::Text,
        ArchiveRequest {
            program: "blastp",
            application: "blastp",
            service: "plain",
            algorithm: Vec::new(),
            database: None,
            subjects: None,
            step_number: None,
        },
        OptionsHandle::default(),
    );
    let mut seen: Vec<u8> = Vec::new();
    {
        let mut tee = DiagTee::new(&mut seen, handle.clone());
        let mut diagnostics = RunDiagnostics::new(&mut tee, Some(&handle));
        diagnostics
            .cerr(b"WARNING:  \x0c\x0c is not a valid seqid string.\n")
            .unwrap();
        diagnostics
            .post(WARNING, b"Warning: [blastp] a post\n")
            .unwrap();
        // A post of several lines (`STD_CATCH_ALL` of an exception's `what()`) is one message
        // of its severity, as NCBI's handler saves one `CBlast4_error` per post.
        diagnostics
            .post(ERROR, b"Error: [blastp] first\n    T0 second\n\n")
            .unwrap();
    }
    assert_eq!(
        seen,
        b"WARNING:  \x0c\x0c is not a valid seqid string.\nWarning: [blastp] a post\n\
          Error: [blastp] first\n    T0 second\n\n"
    );
    assert_eq!(
        handle.take_messages(),
        vec![
            (WARNING, b"Warning: [blastp] a post".to_vec()),
            (ERROR, b"Error: [blastp] first T0 second".to_vec()),
        ]
    );
    // A handle muted before the write stays muted after it, and saves neither text.
    handle.set_muted(true);
    {
        let mut tee = DiagTee::new(&mut seen, handle.clone());
        let mut diagnostics = RunDiagnostics::new(&mut tee, Some(&handle));
        diagnostics.cerr(b"c\n").unwrap();
        diagnostics.post(WARNING, b"p\n").unwrap();
        diagnostics.post(ERROR, b"e\n").unwrap();
    }
    assert!(handle.with_state(|state| state.muted));
    assert!(handle.take_messages().is_empty());
    // Without an archive both are written as they come.
    let mut plain: Vec<u8> = Vec::new();
    let mut diagnostics = RunDiagnostics::new(&mut plain, None);
    diagnostics.cerr(b"c\n").unwrap();
    diagnostics.post(WARNING, b"p\n").unwrap();
    assert_eq!(plain, b"c\np\n");
}

fn hold_test_handle() -> ArchiveHandle {
    ArchiveHandle::new(
        ArchiveEncoding::Text,
        ArchiveRequest {
            program: "blastp",
            application: "blastp",
            service: "plain",
            algorithm: Vec::new(),
            database: None,
            subjects: None,
            step_number: None,
        },
        OptionsHandle::default(),
    )
}

/// A search with several formats writes its queries' posts once, with its first format; where
/// that is not the archive (the handle muted), the archive saves each query's posts that a run
/// of the archive alone saves where it reaches the query (`ArchiveHandle::at_query`), each once,
/// in the archive of the query's own batch. The first format's own posts (`Posts::first_format`:
/// its prefetch, its result warnings) are not held, a cerr text stays unsaved, what a muted
/// format writes outside a query's posts stays the other format's, and the end of the formats
/// drops the posts of the queries that the archive did not reach (`SearchFormats`).
#[test]
fn the_archive_saves_the_held_posts_of_its_queries_once_in_their_batch() {
    use crate::report::diag_log::Posts;
    let handle = hold_test_handle();
    let mut seen: Vec<u8> = Vec::new();
    let formats = handle.formats();
    // The first format, muted: the posts of queries 0 and 1 (batch 1) and 2 (batch 2), each with
    // a post of its own after them, a text after the last query, and a post of its own report.
    handle.set_muted(true);
    {
        let mut tee = DiagTee::new(&mut seen, handle.clone());
        for (query, text) in [(0, &b"q0 line\n"[..]), (1, b"q1 line\n"), (2, b"q2 line\n")] {
            let mut posts = Posts::of_lines(text.to_vec());
            posts.first_format_lines(b"own result\n");
            handle.at_query(query, || {
                let mut diagnostics = RunDiagnostics::new(&mut tee, Some(&handle));
                diagnostics.cerr(b"c\n").unwrap();
                posts.write(&mut tee, Some(&handle)).unwrap();
            });
        }
        handle.at_query(3, || tee.write_all(b"after\n").unwrap());
        tee.write_all(b"own\n").unwrap();
    }
    assert!(handle.take_messages().is_empty());
    // The archive (unmuted) of batch 1 (queries 0 and 1), then of batch 2 (query 2).
    handle.set_muted(false);
    handle.at_query(0, || ());
    handle.at_query(1, || ());
    assert_eq!(
        handle.take_messages(),
        vec![
            (WARNING, b"q0 line".to_vec()),
            (WARNING, b"q1 line".to_vec())
        ]
    );
    // A query reached again saves nothing again.
    handle.at_query(1, || ());
    assert!(handle.take_messages().is_empty());
    handle.at_query(2, || ());
    assert_eq!(handle.take_messages(), vec![(WARNING, b"q2 line".to_vec())]);
    // The end of the formats: unmuted, and the posts after the archive's last query dropped.
    handle.set_muted(true);
    formats.end();
    assert!(!handle.with_state(|state| state.muted));
    assert!(handle.with_state(|state| state.held.is_empty()));
    assert!(handle.take_messages().is_empty());
    assert_eq!(
        seen,
        b"c\nq0 line\nown result\nc\nq1 line\nown result\nc\nq2 line\nown result\nafter\nown\n"
    );
    // In the archive's turn (unmuted), where the first format was refused before it wrote its
    // posts, its own are not saved either.
    let mut posts = Posts::of_lines(b"q4 line\n".to_vec());
    posts.first_format_lines(b"own result\n");
    let mut sink = std::io::sink();
    let mut tee = DiagTee::new(&mut sink, handle.clone());
    handle.at_query(4, || posts.write(&mut tee, Some(&handle)).unwrap());
    assert_eq!(handle.take_messages(), vec![(WARNING, b"q4 line".to_vec())]);
}

/// The archives of a call with several archive formats each take the messages of a run of that
/// archive alone: the same at each batch, without the posts made while another archive was
/// written; where the write of one of them fails, its error archive has its own messages until
/// then, and the other goes on.
#[test]
fn every_archive_of_a_call_takes_the_messages_of_a_run_of_it_alone() {
    let message = |text: &str| (1, format!("Warning: [blastn] {text}").into_bytes());
    for fails in [1, 2] {
        let handle = hold_test_handle().with_archives([1, 2]);
        let post = |text: &str| handle.feed(format!("Warning: [blastn] {text}\n").as_bytes());
        // A post after the first archive's write (after its reset, before the second archive
        // writes the copy of its turn): the log keeps it over the second archive's write, so it
        // opens the next batch's messages of both archives.
        let mut after_first: Option<String> = None;
        let mut failed_own = Vec::new();
        for batch in ["a", "b", "c"] {
            let opened: Vec<_> = after_first
                .take()
                .iter()
                .map(|text| message(text))
                .collect();
            post(batch);
            let formats = handle.formats();
            handle.set_format(0, false);
            post("another format's");
            for index in [1, 2] {
                if index == fails && batch == "c" {
                    continue;
                }
                let context = format!("{fails} fails, archive {index}, batch {batch}");
                handle.set_format(index, true);
                assert!(handle.has_messages(), "{context}");
                let messages = handle.archive_messages();
                let expected: Vec<_> = opened.iter().cloned().chain([message(batch)]).collect();
                assert_eq!(messages, expected, "{context}");
                post(&format!("written with {index}"));
                if index == fails && batch == "b" {
                    failed_own = expected;
                    failed_own.push(message(&format!("written with {fails}")));
                    handle.restore_messages(messages);
                    handle.end_run();
                } else {
                    handle.reset_messages();
                    if index == 1 {
                        let text = format!("after the first in {batch}");
                        post(&text);
                        after_first = Some(text);
                    }
                }
            }
            formats.end();
        }
        post("end");
        for index in [1, 2] {
            handle.set_format(index, true);
            assert!(handle.has_messages(), "{fails} fails, end of {index}");
            let own = match index == fails {
                true => failed_own.clone(),
                false => after_first
                    .iter()
                    .map(|text| message(text))
                    .chain([message("end")])
                    .collect(),
            };
            assert_eq!(
                handle.archive_messages(),
                own,
                "{fails} fails, end of {index}"
            );
        }
    }
}

/// Where an error returns before the end of the formats (`SearchFormats` dropped), the posts held
/// for the archive that it did not reach are dropped, in every program alike: the archive alone
/// saves a query's posts only where it reaches the query; and what is written after is the
/// archive's again, as after the end of the formats (`SearchFormats::end`).
#[test]
fn an_error_before_the_end_of_the_formats_drops_the_posts_held_for_the_archive() {
    use crate::report::diag_log::Posts;
    let handle = hold_test_handle();
    let mut seen: Vec<u8> = Vec::new();
    {
        let _formats = handle.formats();
        handle.set_muted(true);
        let mut tee = DiagTee::new(&mut seen, handle.clone());
        for query in 0..2 {
            let posts = Posts::of_lines(format!("q{query} line\n").into_bytes());
            handle.at_query(query, || posts.write(&mut tee, Some(&handle)).unwrap());
        }
        // The archive reaches query 0, then a later format (muted) fails the call.
        handle.set_muted(false);
        handle.at_query(0, || ());
        assert_eq!(handle.take_messages(), vec![(WARNING, b"q0 line".to_vec())]);
        handle.set_muted(true);
    }
    assert!(handle
        .with_state(|state| { !state.muted && state.held.is_empty() && state.holding.is_none() }));
    // A later archive of the same handle saves none of them.
    handle.at_query(1, || ());
    assert!(handle.take_messages().is_empty());
    assert_eq!(seen, b"q0 line\nq1 line\n");
}

/// Line RG-F3 item TAG-D (review R-TAGD-1 H1, deltablast row `db.device.dl.apost.close2.11`): a
/// post saved without being written again (`ArchiveHandle::post`: deltablast's 802.4 of a PSSM
/// round whose `Close` alone failed) holds the words that standard error showed for it, NCBI's
/// texts that name NCBI's C++ Toolkit in LOSAT's words, as `report::ostream` posts them; a post in
/// LOSAT's words and the input's bytes that a post quotes stay as they are. A written post
/// (`write_post`) is saved as its writer wrote it, not mapped a second time: a query's title that
/// a warning quotes stays.
#[test]
fn a_saved_post_holds_the_words_that_standard_error_shows() {
    let handle = ArchiveHandle::new(
        ArchiveEncoding::Text,
        ArchiveRequest {
            program: "blastp",
            application: "deltablast",
            service: "delta_blast",
            algorithm: Vec::new(),
            database: Some(b"in/db".to_vec()),
            subjects: None,
            step_number: None,
        },
        OptionsHandle::default(),
    );
    let ncbi = crate::report::ostream::cannot_close_post("deltablast");
    let shown = crate::wording::internal_names_text(&ncbi).into_owned();
    assert!(
        shown.ends_with("Exception: output stream error\n"),
        "{shown:?}"
    );
    handle.post(ERROR, ncbi.as_bytes());
    handle.post(ERROR, shown.as_bytes());
    let gap = b"Unknown gap-type: CFastaReader: x\n";
    handle.post(WARNING, gap);
    let title = b"Warning: [deltablast] Query_1 q basic_ios::clear: iostream error: a warning\n";
    let mut seen = Vec::new();
    handle.write_post(&mut seen, WARNING, title).unwrap();
    assert_eq!(seen, title);
    let close = crate::report::diag_log::sanitize(shown.as_bytes());
    assert_eq!(
        handle.take_messages(),
        vec![
            (ERROR, close.clone()),
            (ERROR, close),
            (WARNING, crate::report::diag_log::sanitize(gap)),
            (WARNING, crate::report::diag_log::sanitize(title)),
        ]
    );
}

/// The writes kept by `RunDiagnostics::keeping` (psiblast's database handler, which NCBI's second
/// `SetOptions` of a PHI-BLAST search with rounds runs again) are written again in their order,
/// each as its kind: the post is saved again, the standard error line never (PS8b, probe
/// `t.silff2.it2.11`: NCBI 2.17.0's round-2 archive has no seqid list line).
#[test]
fn kept_diagnostics_are_written_again_each_as_its_kind() {
    let handle = ArchiveHandle::new(
        ArchiveEncoding::Text,
        ArchiveRequest {
            program: "blastp",
            application: "psiblast",
            service: "psi",
            algorithm: Vec::new(),
            database: None,
            subjects: None,
            step_number: None,
        },
        OptionsHandle::default(),
    );
    let cerr: &[u8] = b"WARNING:  \x0c\x0c is not a valid seqid string.\n";
    let post: &[u8] = b"Warning: [psiblast] a post\n";
    let mut seen: Vec<u8> = Vec::new();
    let mut kept = DiagnosticWrites::default();
    {
        let mut tee = DiagTee::new(&mut seen, handle.clone());
        let mut diagnostics = RunDiagnostics::keeping(&mut tee, Some(&handle), &mut kept);
        diagnostics.cerr(cerr).unwrap();
        diagnostics.post(WARNING, post).unwrap();
    }
    assert_eq!(
        handle.take_messages(),
        vec![(WARNING, b"Warning: [psiblast] a post".to_vec())]
    );
    {
        let mut tee = DiagTee::new(&mut seen, handle.clone());
        kept.write_again(&mut RunDiagnostics::new(&mut tee, Some(&handle)))
            .unwrap();
    }
    assert_eq!(seen, [cerr, post, cerr, post].concat());
    assert_eq!(
        handle.take_messages(),
        vec![(WARNING, b"Warning: [psiblast] a post".to_vec())]
    );
}

/// NCBI 2.17.0 (`PrintErrorArchive`): each text below was run with a missing `-query` and
/// wrote the error archive (`true`) or nothing (`false`).
#[test]
fn the_error_archive_follows_the_outfmt_text_like_print_error_archive() {
    for (text, writes) in [
        ("11", true),
        (" 11", true),
        ("11 ", true),
        ("\t11\n", true),
        ("\x0b11\x0c", true),
        ("011", true),
        ("+11", true),
        ("00000000000011", true),
        ("11 qseqid", false),
        (" 11 qseqid", false),
        ("11qseqid", false),
        ("11.0", false),
        ("1 1", false),
        ("-11", false),
        ("0x0B", false),
        ("1_1", false),
        ("11,0", false),
        ("4294967307", false),
        ("2147483648", false),
        ("", false),
        (" ", false),
        ("+", false),
        ("6", false),
    ] {
        assert_eq!(writes_error_archive(text), writes, "{text:?}");
    }
}

#[test]
fn a_handle_tied_to_a_spec_writes_no_error_archive() {
    let make = || {
        ArchiveHandle::new(
            ArchiveEncoding::Text,
            ArchiveRequest {
                program: "tblastx",
                application: "tblastx",
                service: "plain",
                algorithm: Vec::new(),
                database: None,
                subjects: None,
                step_number: None,
            },
            OptionsHandle::default(),
        )
    };
    let lines = vec![(ERROR, b"Error: x".to_vec())];
    // No text (the API): the error archive is written.
    let mut sink = Vec::new();
    write_error_archive(&make(), &lines, &mut sink).unwrap();
    assert!(!sink.is_empty());
    // `11`: written; `11 qseqid`: nothing, and the messages stay unread.
    let mut sink = Vec::new();
    write_error_archive(&make().with_outfmt_text(" 11 "), &lines, &mut sink).unwrap();
    assert!(!sink.is_empty());
    let mut sink = Vec::new();
    let spec = make().with_outfmt_text("11 qseqid");
    assert!(!spec.error_archive_enabled());
    write_error_archive(&spec, &lines, &mut sink).unwrap();
    assert!(sink.is_empty());
}

/// PD-LOSAT-NCBI-DEFECTS approved exception 17, Int8 -2^63 written as digits (review C of
/// line RG D1a-4, SF1): an archive
/// whose request holds a big integer of -2^63 (`-dbsize -9223372036854775808`), which NCBI's
/// ASN.1 text and XML archives write as `-0` (probes q6, q10b of review C), is written with its
/// digits, not refused.
#[test]
fn an_archive_of_a_dbsize_of_minus_two_to_the_63_writes_its_digits() {
    struct NoAligns;
    impl AlignSource for NoAligns {
        fn write<E: crate::report::serial::encoder::Encoder>(
            &mut self,
            _enc: &mut E,
            _flush: &mut dyn FnMut(&mut E),
        ) -> anyhow::Result<()> {
            Ok(())
        }
    }
    let mut inputs = options::OptionInputs::new(Program::Blastp, "blastp");
    inputs.dbsize = Some(i64::MIN);
    for (encoding, written) in [
        (
            ArchiveEncoding::Text,
            "name \"DbLength\",\n          value big-integer -9223372036854775808\n",
        ),
        (
            ArchiveEncoding::Xml,
            "<Blast4-value_big-integer>-9223372036854775808</Blast4-value_big-integer>",
        ),
    ] {
        let handle = ArchiveHandle::new(
            encoding,
            ArchiveRequest::for_inputs(&inputs, Some(b"in/db/bp")),
            OptionsHandle::default(),
        );
        let batch = BatchArchive {
            request: writer::RequestInputs {
                queries: writer::RequestQueries::Bioseqs(&[]),
                subjects: None,
                listed_subjects: crate::report::db_subject::ArchiveListing::own(),
                found_subjects: &[],
                required: None,
                lcase_masks: &[],
            },
            masks: &[],
            ka_blocks: [KaBlock::missing(false), KaBlock::missing(true)],
            search_space: 0,
            length_adjustment: 0,
            searched_space: None,
            round: None,
        };
        let (mut sink, mut diagnostics) = (Vec::new(), Vec::new());
        write_archive(&handle, &batch, &mut NoAligns, &mut sink, &mut diagnostics).unwrap();
        let text = String::from_utf8(sink).unwrap();
        assert!(text.contains(written), "{encoding:?}: {text}");
        assert!(!text.contains("-0\n") && !text.contains(">-0<"), "{text}");
    }
}

/// The write fault that NCBI posts in the frozen standard error `ncbi` (its error archive's,
/// `CObjectOStream: error at byte <n>: stack is empty: write fault`), moved to LOSAT's by
/// `wording::losat_output_bytes`: LOSAT's error archive holds the same messages in LOSAT's words
/// (`output stream error` for NCBI's `basic_ios::clear: iostream error`).
fn losat_fault(ncbi: &[u8]) -> usize {
    let losat = crate::wording::losat_output_bytes(ncbi);
    let text = String::from_utf8_lossy(&losat);
    let at = text.rfind("error at byte ").expect("a write fault") + "error at byte ".len();
    text[at..]
        .split(':')
        .next()
        .and_then(|n| n.parse().ok())
        .expect("the fault's byte")
}

/// NCBI's frozen standard error `name` of `LOSAT/tests/fixtures/db_search`.
fn db_search_freeze(name: &str) -> Vec<u8> {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/db_search")
        .join(name);
    std::fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()))
}

/// The error archive after the report stream's failure in outfmt 11 (`error_lines` of
/// `ostream::ReportStream::finish`'s error: the 802.4 post of the archive's `Close` and
/// "BLAST failed to write output"). NCBI 2.17.0 writes it into the failed stream and posts its
/// write fault at byte 356 (blastn), its length (`T/t6/survey` blastn.f11.q1 full2; frozen as
/// `LOSAT/tests/fixtures/db_search/db.device.bn.half.11.err`). LOSAT's archive holds the 802.4
/// post in LOSAT's words, 13 bytes shorter on the same lines, so its fault is at byte 343, where
/// the mapping of NCBI's standard error moves NCBI's (`wording::losat_output_bytes`).
#[test]
fn the_error_archive_of_a_failed_report_has_ncbis_length_in_losats_words() {
    let ncbi = &db_search_freeze("db.device.bn.half.11.err");
    assert!(ncbi.ends_with(b"CObjectOStream: error at byte 356: stack is empty: write fault\n"));
    assert_eq!(losat_fault(ncbi), 356 - 13);
    let handle = ArchiveHandle::new(
        ArchiveEncoding::Text,
        ArchiveRequest {
            program: "blastn",
            application: "blastn",
            service: "plain",
            algorithm: Vec::new(),
            database: None,
            subjects: None,
            step_number: None,
        },
        OptionsHandle::default(),
    );
    let error: anyhow::Error = crate::cli::NativeError {
        exit: 6,
        message: "Error: (802.4) [blastn] [Cannot close serializing output stream] \
                  Exception: basic_ios::clear: iostream error\nBLAST failed to write output\n"
            .into(),
    }
    .into();
    let lines = error_lines(&error, false).expect("the output error's lines");
    // The fault is at the end of the buffer's first write: the document without the
    // separator, which is a write of its own (`WriteSeparator`).
    let (pieces, object) = writer::error_archive_pieces(ArchiveEncoding::Text, &lines);
    assert_eq!(pieces[0].size + pieces[0].leave, losat_fault(ncbi));
    assert_eq!(pieces.len(), 2);
    assert_eq!(object.len(), losat_fault(ncbi) + 1);
    let mut sink = Vec::new();
    write_error_archive(&handle, &lines, &mut sink).unwrap();
    assert_eq!(sink.len(), losat_fault(ncbi) + 1);
    assert!(sink.ends_with(b"}\n"));
}

/// Line RG item T8f: NCBI's handler saves the 803.7 posts of the bytes that the archive's stream
/// replaces (blast_aux.cpp:1155-1172) after the archive took its messages; the application's
/// `ResetMessages` drops them after a written archive (blastn_app.cpp:304-306), and where the
/// write throws they stay, after the archive's messages, for the error archive.
#[test]
fn the_posts_of_an_archive_s_replaced_bytes_are_dropped_after_it_or_kept_where_it_fails() {
    struct NoAligns;
    impl AlignSource for NoAligns {
        fn write<E: crate::report::serial::encoder::Encoder>(
            &mut self,
            _enc: &mut E,
            _flush: &mut dyn FnMut(&mut E),
        ) -> anyhow::Result<()> {
            Ok(())
        }
    }
    /// A device that takes nothing (`-out /dev/full`).
    struct Full;
    impl std::io::Write for Full {
        fn write(&mut self, _buf: &[u8]) -> std::io::Result<usize> {
            Err(std::io::Error::from_raw_os_error(28))
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    impl crate::report::ostream::ReportWrite for Full {}
    let handle = ArchiveHandle::new(
        ArchiveEncoding::Text,
        ArchiveRequest {
            program: "tblastx",
            application: "tblastx",
            service: "plain",
            algorithm: Vec::new(),
            database: Some(b"in/db".to_vec()),
            subjects: None,
            step_number: None,
        },
        OptionsHandle::default(),
    );
    let queries = [bioseq::BioseqInput {
        id: "Query_1",
        ids: None,
        seq_loc: None,
        defline: std::borrow::Cow::Borrowed(b">q1 bad x\x81y title"),
        title: b"q1 bad x\x81y title",
        letters: bioseq::BioseqLetters::Ascii(b"ACGTACGTACGT"),
        protein: false,
        hist: false,
    }];
    let batch = BatchArchive {
        request: writer::RequestInputs {
            queries: writer::RequestQueries::Bioseqs(&queries),
            subjects: None,
            listed_subjects: crate::report::db_subject::ArchiveListing::own(),
            found_subjects: &[],
            required: None,
            lcase_masks: &[],
        },
        masks: &[],
        ka_blocks: [KaBlock::missing(false), KaBlock::missing(true)],
        search_space: 0,
        length_adjustment: 0,
        searched_space: None,
        round: None,
    };
    let before = (
        WARNING,
        b"Warning: [tblastx] a warning of the batch".to_vec(),
    );
    // A written archive: it holds the message saved before it, not the post, and the post is
    // dropped after it.
    handle.post(before.0, &before.1);
    let (mut sink, mut diagnostics) = (Vec::new(), Vec::new());
    write_archive(&handle, &batch, &mut NoAligns, &mut sink, &mut diagnostics).unwrap();
    let post = String::from_utf8_lossy(&diagnostics).into_owned();
    assert!(
        post.starts_with(
            "Error: (803.7) [tblastx] Blast4-archive.request.body.queue-search.queries.bioseq-set.\
             seq-set.E.seq.descr.E.title\nBad char [0x81] in string at line "
        ),
        "{post}"
    );
    let text = String::from_utf8(sink).unwrap();
    assert!(
        text.contains("a warning of the batch") && !text.contains("803.7"),
        "{text}"
    );
    assert!(handle.take_messages().is_empty());
    // A write that fails: the batch's message, then the post, for the error archive.
    handle.post(before.0, &before.1);
    let mut failed_posts = Vec::new();
    write_archive(&handle, &batch, &mut NoAligns, &mut Full, &mut failed_posts).unwrap_err();
    assert_eq!(failed_posts, diagnostics);
    assert_eq!(
        handle.take_messages(),
        vec![
            before,
            (ERROR, crate::report::diag_log::sanitize(&diagnostics))
        ]
    );
}

/// Line RG item T8f (deltablast PSSM rounds): `CDeltaBlastApp::DoPsiBlastIterations` omits the
/// messages argument and skips `ResetMessages` for rounds 2+ (`deltablast_app.cpp:540-544`), so
/// the archive holds no messages while prior messages, 803.7 posts across rounds, and 802.4 when
/// only `Close` fails all remain in order for a later archive or end-of-run error archive.
#[test]
fn deltablast_pssm_round_keeps_saved_messages_and_posts_without_reset() {
    struct NoAligns;
    impl AlignSource for NoAligns {
        fn write<E: crate::report::serial::encoder::Encoder>(
            &mut self,
            _enc: &mut E,
            _flush: &mut dyn FnMut(&mut E),
        ) -> anyhow::Result<()> {
            Ok(())
        }
    }
    /// Simulates an archive whose `Close` flush alone fails (`undecided` resolved without error).
    struct CloseOnlyFail(Vec<u8>);
    impl std::io::Write for CloseOnlyFail {
        fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
            self.0.extend_from_slice(buf);
            Ok(buf.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    impl crate::report::ostream::ReportWrite for CloseOnlyFail {
        fn ncbi_flush(&mut self) -> std::io::Result<()> {
            Err(std::io::Error::other(
                crate::report::ostream::ReportWriteFailure::undecided(),
            ))
        }
        fn resolve_object(
            &mut self,
            _object: &mut dyn crate::report::ostream::ObjectPieces,
        ) -> std::io::Result<()> {
            Ok(())
        }
    }
    let handle = ArchiveHandle::new(
        ArchiveEncoding::Text,
        ArchiveRequest {
            program: "blastp",
            application: "deltablast",
            service: "delta_blast",
            algorithm: Vec::new(),
            database: Some(b"in/db".to_vec()),
            subjects: None,
            step_number: None,
        },
        OptionsHandle::default(),
    );
    let queries = [bioseq::BioseqInput {
        id: "Query_1",
        ids: None,
        seq_loc: None,
        defline: std::borrow::Cow::Borrowed(b">q1 bad x\x81y title"),
        title: b"q1 bad x\x81y title",
        letters: bioseq::BioseqLetters::Ascii(b"ACDEFGHIKLMNPQRSTVWY"),
        protein: true,
        hist: false,
    }];
    let make_batch = |number: i32, takes_messages: bool| BatchArchive {
        request: writer::RequestInputs {
            queries: writer::RequestQueries::Bioseqs(&queries),
            subjects: None,
            listed_subjects: crate::report::db_subject::ArchiveListing::own(),
            found_subjects: &[],
            required: None,
            lcase_masks: &[],
        },
        masks: &[],
        ka_blocks: [KaBlock::missing(false), KaBlock::missing(true)],
        search_space: 0,
        length_adjustment: 0,
        searched_space: None,
        round: Some(writer::ArchiveRound {
            number,
            comp_based_stats: Some(1),
            takes_messages,
        }),
    };
    let warning = (WARNING, b"Warning: [deltablast] a round 2 warning".to_vec());
    handle.post(warning.0, &warning.1);
    let (mut sink2, mut diag2) = (Vec::new(), Vec::new());
    write_archive(
        &handle,
        &make_batch(2, false),
        &mut NoAligns,
        &mut sink2,
        &mut diag2,
    )
    .unwrap();
    let text2 = String::from_utf8(sink2).unwrap();
    assert!(!text2.contains("messages {"), "{text2}");
    // Round 3: only `Close` fails, so both round 3's 803.7 post and 802.4 accumulate.
    let (mut sink3, mut diag3) = (CloseOnlyFail(Vec::new()), Vec::new());
    write_archive(
        &handle,
        &make_batch(3, false),
        &mut NoAligns,
        &mut sink3,
        &mut diag3,
    )
    .unwrap();
    let post2 = (ERROR, crate::report::diag_log::sanitize(&diag2));
    let post3 = (ERROR, crate::report::diag_log::sanitize(&diag3));
    // 802.4 in the words that standard error shows for it (`ArchiveHandle::post`).
    let close_post = (
        ERROR,
        crate::report::diag_log::sanitize(&crate::wording::internal_names_bytes(
            crate::report::ostream::cannot_close_post("deltablast").as_bytes(),
        )),
    );
    assert!(handle.has_messages());
    assert_eq!(
        handle.take_messages(),
        vec![warning, post2, post3, close_post]
    );
}

/// Every error exit of `write_archive` after `take_messages` (`sink.site` and `archive_pass`)
/// restores the archive's messages in front of any posts saved during the write.
#[test]
fn write_archive_restores_messages_on_site_and_pieces_errors() {
    struct FailSecondAlign(usize);
    impl AlignSource for FailSecondAlign {
        fn write<E: crate::report::serial::encoder::Encoder>(
            &mut self,
            _enc: &mut E,
            _flush: &mut dyn FnMut(&mut E),
        ) -> anyhow::Result<()> {
            self.0 += 1;
            if self.0 == 2 {
                anyhow::bail!("second pass failure");
            }
            Ok(())
        }
    }
    struct FailSite;
    impl std::io::Write for FailSite {
        fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
            Ok(buf.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    impl crate::report::ostream::ReportWrite for FailSite {
        fn site(&mut self, _site: crate::report::ostream::Site) -> std::io::Result<()> {
            Err(std::io::Error::from_raw_os_error(28))
        }
    }
    struct UndecidedFlush;
    impl std::io::Write for UndecidedFlush {
        fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
            Ok(buf.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    impl crate::report::ostream::ReportWrite for UndecidedFlush {
        fn ncbi_flush(&mut self) -> std::io::Result<()> {
            Err(std::io::Error::other(
                crate::report::ostream::ReportWriteFailure::undecided(),
            ))
        }
        // As the report's stream does (`ostream::Core::resolve_object`): a pass over the object.
        fn resolve_object(
            &mut self,
            object: &mut dyn crate::report::ostream::ObjectPieces,
        ) -> std::io::Result<()> {
            object.pass(&mut crate::report::serial::encoder::FailedWindow::whole())
        }
    }
    let handle = ArchiveHandle::new(
        ArchiveEncoding::Text,
        ArchiveRequest {
            program: "tblastx",
            application: "tblastx",
            service: "plain",
            algorithm: Vec::new(),
            database: Some(b"in/db".to_vec()),
            subjects: None,
            step_number: None,
        },
        OptionsHandle::default(),
    );
    let queries = [bioseq::BioseqInput {
        id: "Query_1",
        ids: None,
        seq_loc: None,
        defline: std::borrow::Cow::Borrowed(b">q1 bad x\x81y title"),
        title: b"q1 bad x\x81y title",
        letters: bioseq::BioseqLetters::Ascii(b"ACGTACGTACGT"),
        protein: false,
        hist: false,
    }];
    let batch = BatchArchive {
        request: writer::RequestInputs {
            queries: writer::RequestQueries::Bioseqs(&queries),
            subjects: None,
            listed_subjects: crate::report::db_subject::ArchiveListing::own(),
            found_subjects: &[],
            required: None,
            lcase_masks: &[],
        },
        masks: &[],
        ka_blocks: [KaBlock::missing(false), KaBlock::missing(true)],
        search_space: 0,
        length_adjustment: 0,
        searched_space: None,
        round: None,
    };
    let before = (WARNING, b"Warning: [tblastx] saved before write".to_vec());
    // Failure in `sink.site(Site::Serial)` restores `before`.
    handle.post(before.0, &before.1);
    write_archive(
        &handle,
        &batch,
        &mut FailSecondAlign(0),
        &mut FailSite,
        &mut Vec::new(),
    )
    .unwrap_err();
    assert_eq!(handle.take_messages(), vec![before.clone()]);
    // Failure in `archive_pass` restores `before` in front of the 803.7 post from the first pass.
    handle.post(before.0, &before.1);
    let mut diag = Vec::new();
    write_archive(
        &handle,
        &batch,
        &mut FailSecondAlign(0),
        &mut UndecidedFlush,
        &mut diag,
    )
    .unwrap_err();
    assert_eq!(
        handle.take_messages(),
        vec![before, (ERROR, crate::report::diag_log::sanitize(&diag))]
    );
}

/// The write fault of the error archive after a failed archive counts the saved posts of the
/// archive's replaced bytes (line RG item T8f; NCBI BLAST+ 2.17.0, frozen as
/// `LOSAT/tests/fixtures/db_search/db.device.tbx.apost.sbad.11.err`, 563, and
/// `db.device.bn.apost.ssqbad.11.err`, 891, the strategy's warnings first; LOSAT counted 357 and
/// 676 without the post). LOSAT's archive holds the 802.4 post in LOSAT's words: each fault is
/// NCBI's moved by the mapping of NCBI's standard error (`losat_fault`).
#[test]
fn the_error_archive_of_a_failed_archive_counts_its_saved_posts() {
    let failure = |program: &str| -> Vec<Message> {
        let error: anyhow::Error = crate::cli::NativeError {
            exit: 6,
            message: format!(
                "Error: (802.4) [{program}] [Cannot close serializing output stream] \
                 Exception: basic_ios::clear: iostream error\nBLAST failed to write output\n"
            )
            .into_bytes(),
        }
        .into();
        error_lines(&error, false).expect("the output error's lines")
    };
    let post = |text: &[u8]| (ERROR, crate::report::diag_log::sanitize(text));
    // The write fault's count: the first piece of NCBI's buffer and what it left there, where
    // `Close`'s write of them again fails (`ostream::Core::resolve_object` on the failed stream).
    let fault = |messages: &[Message]| {
        let (pieces, _) = writer::error_archive_pieces(ArchiveEncoding::Text, messages);
        pieces[0].size + pieces[0].leave
    };
    let mut tblastx = vec![post(
        b"Error: (803.7) [tblastx] Blast4-archive.request.body.queue-search.subject.sequences.E.\
          descr.E.title\nBad char [0x81] in string at line 55\nSubject_9 bad x\x81y title\n",
    )];
    let half = db_search_freeze("db.device.tbx.half.11.err");
    assert!(half.ends_with(b"error at byte 357: stack is empty: write fault\n"));
    assert_eq!(fault(&failure("tblastx")), losat_fault(&half));
    tblastx.extend(failure("tblastx"));
    let sbad = db_search_freeze("db.device.tbx.apost.sbad.11.err");
    assert!(sbad.ends_with(b"error at byte 563: stack is empty: write fault\n"));
    assert_eq!(fault(&tblastx), losat_fault(&sbad));
    let mut blastn: Vec<Message> = [
        "Warning: [blastn] Overriding database/subject in saved strategy",
        "Warning: [blastn] Overriding query in saved strategy",
        "Warning: [blastn] mt_mode cannot be overridden when using a search strategy",
    ]
    .iter()
    .map(|line| (WARNING, line.as_bytes().to_vec()))
    .collect();
    blastn.push(post(
        b"Error: (803.7) [blastn] Blast4-archive.request.body.queue-search.queries.bioseq-set.\
          seq-set.E.seq.descr.E.title\nBad char [0x81] in string at line 23\nq_a x\x81y 1500 of a\n",
    ));
    blastn.extend(failure("blastn"));
    let ssqbad = db_search_freeze("db.device.bn.apost.ssqbad.11.err");
    assert!(ssqbad.ends_with(b"error at byte 891: stack is empty: write fault\n"));
    assert_eq!(fault(&blastn), losat_fault(&ssqbad));
}

/// psiblast's archive of a round (`ArchiveRound`, psiblast_app.cpp:259-271): `Web_StepNumber` is
/// the round's number with `-db` (none with `-subject`), and a PSSM round records the
/// composition-based statistics of its set-up in place of the handle's.
#[test]
fn a_psiblast_round_writes_its_step_and_composition_mode() {
    struct NoAligns;
    impl AlignSource for NoAligns {
        fn write<E: crate::report::serial::encoder::Encoder>(
            &mut self,
            _enc: &mut E,
            _flush: &mut dyn FnMut(&mut E),
        ) -> anyhow::Result<()> {
            Ok(())
        }
    }
    let mut inputs = options::OptionInputs::new(options::RequestKind::Psiblast, "psiblast");
    inputs.num_iterations = Some(3);
    let archive = |database: Option<&str>, round: Option<writer::ArchiveRound>| {
        let handle = ArchiveHandle::new(
            ArchiveEncoding::Text,
            ArchiveRequest::for_inputs(&inputs, database.map(str::as_bytes)),
            OptionsHandle::default(),
        );
        let batch = BatchArchive {
            request: writer::RequestInputs {
                queries: writer::RequestQueries::Bioseqs(&[]),
                subjects: None,
                listed_subjects: crate::report::db_subject::ArchiveListing::own(),
                found_subjects: &[],
                required: None,
                lcase_masks: &[],
            },
            masks: &[],
            ka_blocks: [KaBlock::missing(false), KaBlock::missing(true)],
            search_space: 0,
            length_adjustment: 0,
            searched_space: None,
            round,
        };
        let (mut sink, mut diagnostics) = (Vec::new(), Vec::new());
        write_archive(&handle, &batch, &mut NoAligns, &mut sink, &mut diagnostics).unwrap();
        String::from_utf8(sink).unwrap()
    };
    let step =
        |number: i32| format!("name \"Web_StepNumber\",\n          value integer {number}\n");
    let cbs =
        |mode: i32| format!("name \"CompositionBasedStats\",\n          value integer {mode}\n");
    let fasta_round = writer::ArchiveRound {
        number: 1,
        comp_based_stats: None,
        takes_messages: true,
    };
    let pssm_round = writer::ArchiveRound {
        number: 2,
        comp_based_stats: Some(1),
        takes_messages: true,
    };
    let whole = archive(Some("in/db"), None);
    assert!(whole.contains(&step(3)), "{whole}");
    let first = archive(Some("in/db"), Some(fasta_round));
    assert!(
        first.contains(&step(1)) && !first.contains(&step(3)),
        "{first}"
    );
    let second = archive(Some("in/db"), Some(pssm_round));
    assert!(second.contains(&step(2)), "{second}");
    assert!(
        second.contains(&cbs(1)) && !second.contains(&cbs(2)),
        "{second}"
    );
    let subject = archive(None, Some(pssm_round));
    assert!(!subject.contains("Web_StepNumber"), "{subject}");
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:540-544
/// deltablast's later rounds write their archives without the messages saved since the last
/// archive (`ArchiveRound::takes_messages`): the PSSM reads' warnings before round 2 stay for
/// the error archive at the end of the run, as NCBI 2.17.0 writes them (line DBID hr-3's probe
/// `dx`, `-num_iterations 2 -outfmt 11` with a failed read).
#[test]
fn a_later_deltablast_round_leaves_the_messages_for_the_error_archive() {
    struct NoAligns;
    impl AlignSource for NoAligns {
        fn write<E: crate::report::serial::encoder::Encoder>(
            &mut self,
            _enc: &mut E,
            _flush: &mut dyn FnMut(&mut E),
        ) -> anyhow::Result<()> {
            Ok(())
        }
    }
    let inputs = options::OptionInputs::new(options::RequestKind::Deltablast, "deltablast");
    let handle = ArchiveHandle::new(
        ArchiveEncoding::Text,
        ArchiveRequest::for_inputs(&inputs, Some(b"in/db")),
        OptionsHandle::default(),
    );
    let write = |takes_messages: bool| {
        let batch = BatchArchive {
            request: writer::RequestInputs {
                queries: writer::RequestQueries::Bioseqs(&[]),
                subjects: None,
                listed_subjects: crate::report::db_subject::ArchiveListing::own(),
                found_subjects: &[],
                required: None,
                lcase_masks: &[],
            },
            masks: &[],
            ka_blocks: [KaBlock::missing(false), KaBlock::missing(true)],
            search_space: 0,
            length_adjustment: 0,
            searched_space: None,
            round: Some(writer::ArchiveRound {
                number: 2,
                comp_based_stats: Some(1),
                takes_messages,
            }),
        };
        let (mut sink, mut diagnostics) = (Vec::new(), Vec::new());
        write_archive(&handle, &batch, &mut NoAligns, &mut sink, &mut diagnostics).unwrap();
        String::from_utf8(sink).unwrap()
    };
    handle.post(
        1,
        b"Warning: [deltablast] Failed to retrieve sequence ref|NP_100001.1|",
    );
    let later = write(false);
    assert!(!later.contains("messages"), "{later}");
    assert!(handle.has_messages());
    let mut sink = Vec::new();
    write_error_archive(&handle, &[], &mut sink).unwrap();
    let error = String::from_utf8(sink).unwrap();
    assert!(
        error.contains("request-id \"Error\"") && error.contains("Failed to retrieve sequence"),
        "{error}"
    );
    assert!(!handle.has_messages());
    // psiblast's rounds and deltablast's round 1 take them.
    handle.post(
        1,
        b"Warning: [deltablast] Failed to retrieve sequence ref|NP_100001.1|",
    );
    let taking = write(true);
    assert!(taking.contains("Failed to retrieve sequence"), "{taking}");
    assert!(!handle.has_messages());
}

// Review fixes of line PS item PS15b-1, XA (2026-11-23), and line RG-F3's PR 2: what LOSAT's
// archives do not write yet of a PSSM file's members, which NCBI BLAST+ 2.17.0's psiblast writes
// with `-outfmt 11` (`pssm_unwritten`: the run is refused before any output). Since PR 2 every
// stream writes the anonymous types, NULLs, UTF8Strings and REAL specials of these files and a
// delayed member that it copies or reads again without a message or with a replaced byte's post;
// since item O-2 one whose read fails too.
/// The PSSM file `path` under tests/fixtures (gzipped when it ends with `.gz`) as psiblast's
/// `-in_pssm` reads it: ASN.1 binary for `.asnb`, XML for `.xml`, else ASN.1 text.
fn fixture_pssm(path: &str) -> crate::report::serial::pssm::PssmWithParameters {
    let mut bytes = std::fs::read(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures")
            .join(path),
    )
    .unwrap();
    if path.ends_with(".gz") {
        let mut inflated = Vec::new();
        std::io::Read::read_to_end(&mut flate2::read::GzDecoder::new(&bytes[..]), &mut inflated)
            .unwrap();
        bytes = inflated;
    }
    if path.ends_with(".asnb") {
        crate::blastinput::pssm_text::read_pssm_binary(&bytes)
            .result
            .unwrap()
    } else if path.contains(".xml") {
        crate::blastinput::pssm_text::read_pssm_xml(&bytes)
            .result
            .unwrap()
    } else {
        crate::blastinput::pssm_text::read_pssm_with_parameters(&bytes).unwrap()
    }
}

#[test]
fn the_archive_streams_gaps_of_a_pssm_files_members() {
    // (file, the gap of the XML, ASN.1 binary and ASN.1 text archives)
    for (path, xml, binary, text) in [
        // A title only.
        ("db_search/db.ps.asn.rnd.6.asn", None, None, None),
        // A User-object (`User-field.data`, an anonymous CHOICE; a UTF8String).
        ("pssm/d3a_c10_user.asn.gz", None, None, None),
        // A Pubdesc whose `Auth-list.names` the reader keeps in a delay buffer: read again
        // without a message in XML and ASN.1 binary, copied in ASN.1 text.
        ("pssm/d3a_c11_delay.asn.gz", None, None, None),
        // Seq-annot `locs` (`Seq-annot.data`, an anonymous CHOICE) with a NULL Seq-loc.
        ("pssm/d3a_c17_locs.asn.gz", None, None, None),
        // A frequency ratio of PLUS-INFINITY in a PSSM file in ASN.1 binary.
        ("pssm/ps9_ber_real_list_pinf.asnb", None, None, None),
        // A delayed `Auth-list.names` with a control byte in a name: copied by the stream of its
        // own format, read again with NCBI's post (803.7) by the others, which write it through
        // `Traced`.
        ("pssm/ps9_xml_bin_dl_ctrl.asnb", None, None, None),
        ("pssm/ps9_xml_dl_ctrl.xml", None, None, None),
        // One whose number is past its storage: read again with an error, NCBI's exception
        // after the part of the archive written before the member, through `Traced` (line RG-F3
        // item O-2: the XML read's `CUtilException`, the binary read's `CSerialException`).
        ("pssm/ps9_xml_dl_ovf.xml", None, None, None),
        ("pssm/ps9_ber_dl_ovf.asnb", None, None, None),
    ] {
        let pssm = fixture_pssm(path);
        assert_eq!(pssm_unwritten(ArchiveEncoding::Xml, &pssm), xml, "{path}");
        assert_eq!(
            pssm_unwritten(ArchiveEncoding::Binary, &pssm),
            binary,
            "{path}"
        );
        assert_eq!(pssm_unwritten(ArchiveEncoding::Text, &pssm), text, "{path}");
        assert_eq!(
            pssm_unwritten(ArchiveEncoding::Nothing, &pssm),
            None,
            "{path}"
        );
    }
    // An element stated as NULL (a Seq-descr element, a feature's dbxref element: the reader's
    // empty references, line RG item D3c-3b): NCBI's three streams throw at it in the middle of
    // the archive (`NULL element while writing container`), as LOSAT's do (line RG item D3c-3c,
    // `writer::write_archive`): no gap. (The XML stream writes the feature's anonymous SEQUENCE
    // before its dbxref, line RG-F3 PR 2.)
    for path in [
        "pssm/d3b_descr_elem_null.asn.gz",
        "pssm/d3b_f_dbxref_null.asn.gz",
    ] {
        let pssm = fixture_pssm(path);
        for encoding in [
            ArchiveEncoding::Xml,
            ArchiveEncoding::Binary,
            ArchiveEncoding::Text,
        ] {
            assert_eq!(pssm_unwritten(encoding, &pssm), None, "{path} {encoding:?}");
        }
    }
}

// Line PS item PS7c: the archive block of a Lambda the results do not keep (`stats::tables::ancillary_kept`).
#[test]
fn a_block_of_a_lambda_below_zero_or_not_a_number_is_the_missing_one() {
    let params = |lambda| KarlinParams {
        lambda,
        k: 0.041,
        h: 0.14,
        alpha: 0.0,
        beta: 0.0,
    };
    for lambda in [f64::NAN, f64::NEG_INFINITY, -0.5] {
        let block = ka_block(&params(lambda), true);
        assert_eq!(
            (block.lambda, block.k, block.h, block.gapped),
            (-1.0, -1.0, -1.0, true)
        );
    }
    let block = ka_block(&params(0.267), false);
    assert_eq!(
        (block.lambda, block.k, block.h, block.gapped),
        (0.267, 0.041, 0.14, false)
    );
    // +inf is kept, as NCBI's test keeps it.
    assert_eq!(ka_block(&params(f64::INFINITY), true).lambda, f64::INFINITY);
}

// NCBI reference (598d8ae6): c++/src/serial/delaybuf.cpp:63-84
/// NCBI's ASN.1 text write of a PSSM file's object (`-out_pssm`, the search strategy's request)
/// reads each delay buffer of another format into the object once (`CDelayBuffer::Update`):
/// `PssmWithParameters::update_delayed` leaves the object that later writes write, the same
/// text without the read's posts, with nothing left that an archive cannot write; a buffer of
/// text, and one whose read fails, stays.
#[test]
fn a_text_write_reads_a_pssm_files_delay_buffers_of_other_formats_into_it() {
    use crate::report::serial::asn_input::Encoding;
    use crate::report::serial::pssm::asn_text_posting;
    // (file, the posts of its first text write, whether the update keeps the object as read)
    for (path, posts, kept) in [
        ("pssm/d3a_c11_delay.asn.gz", 0, true),
        ("pssm/ps9_xml_dl_base.xml", 0, false),
        ("pssm/ps9_xml_dl_ctrl.xml", 1, false),
        ("pssm/ps9_xml_bin_dl_ctrl.asnb", 1, false),
    ] {
        let pssm = fixture_pssm(path);
        let (text, first) = asn_text_posting(&pssm).unwrap();
        assert_eq!(first.len(), posts, "{path}");
        let mut updated = pssm.clone();
        updated.update_delayed(Encoding::Text);
        assert_eq!(updated == pssm, kept, "{path}");
        let (again, second) = asn_text_posting(&updated).unwrap();
        assert!(again == text && second.is_empty(), "{path}");
        for encoding in [
            ArchiveEncoding::Text,
            ArchiveEncoding::Xml,
            ArchiveEncoding::Binary,
        ] {
            assert_eq!(pssm_unwritten(encoding, &updated), None, "{path}");
        }
    }
    // A write of the buffer's own format copies it, so the buffer stays.
    let pssm = fixture_pssm("pssm/ps9_xml_dl_base.xml");
    let mut updated = pssm.clone();
    updated.update_delayed(Encoding::Xml);
    assert!(updated == pssm);
    // A read that fails (an INTEGER past Int4): the buffer stays, which NCBI's text write
    // stops at with its exception.
    let pssm = fixture_pssm("pssm/ps9_xml_dl_ovf.xml");
    let mut updated = pssm.clone();
    updated.update_delayed(Encoding::Text);
    assert!(updated == pssm);
    assert!(asn_text_posting(&updated).is_err());
}

// Line RG-F3 item O-2: a delayed member of another format whose read fails ends NCBI's writer with
// the read's exception, which leaves each frame the writer has open, after the bytes written before
// the member (NCBI BLAST+ 2.17.0, rows db.xml.ps.dl_ovf.outpssm and db.xml.ps.bin.dl_ovf.outpssm:
// psiblast's `-out_pssm` file and standard error, frozen with the official Linux x64 build). The
// XML read's `CUtilException` is rethrown at each frame (`encoder::Traced::rethrown`), the binary
// read's `CSerialException` gets each frame's name (`add_frame_infos`); no post precedes either.
#[test]
fn a_failed_read_of_a_delay_buffer_ends_the_pssm_file_with_ncbis_exception() {
    use crate::report::serial::encoder::Thrown;
    let frozen = |name: &str| {
        std::fs::read(
            std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/db_search")
                .join(name),
        )
        .unwrap()
    };
    for (path, row) in [
        ("pssm/ps9_xml_dl_ovf.xml", "db.xml.ps.dl_ovf.outpssm"),
        ("pssm/ps9_ber_dl_ovf.asnb", "db.xml.ps.bin.dl_ovf.outpssm"),
    ] {
        let pssm = fixture_pssm(path);
        // The plain encoder stops there (`SerialError::DelayedRead`), so the file is written
        // through `Traced`.
        assert!(matches!(
            crate::report::serial::pssm::asn_text_with_karlin(&pssm, None),
            Err(crate::report::serial::encoder::SerialError::DelayedRead)
        ));
        let written = crate::report::serial::pssm::asn_text_written(&pssm, None).unwrap();
        assert_eq!(written.bytes, frozen(&format!("{row}.asn")), "{row}");
        assert!(written.bytes.ends_with(b"authors {"), "{row}");
        assert!(written.replaced.is_empty(), "{row}");
        let thrown = written.thrown.expect("the writer throws");
        assert!(matches!(*thrown, Thrown::DelayedRead(_)), "{row}");
        assert!(thrown.post(Some("psiblast")).is_empty(), "{row}");
        let stderr = [
            b"Error: ".as_slice(),
            &thrown.exception().ncbi_what(),
            b"\n",
        ]
        .concat();
        assert_eq!(
            String::from_utf8(stderr).unwrap(),
            String::from_utf8(frozen(&format!("{row}.err"))).unwrap(),
            "{row}"
        );
    }
}

/// The rule that `LOSAT/tests/losat_wording.py` `_error_archive_fault` follows (review R-TAGD-1
/// L1): an ASN.1 text error archive whose document (the archive without its separator) fits the
/// buffer's first 4096 bytes faults at the document's end, its buffer's first write; a larger
/// one's first write ends before it (`wording::error_archive_fault` takes that write; the Python
/// module places no fault there).
#[test]
fn an_error_archive_that_fits_the_buffer_faults_at_its_document() {
    let (mut fitting, mut near, mut larger) = (0, 0, 0);
    for length in 1500..4300 {
        // One long message (a string of 1024 bytes or more goes through the buffer's `Write`),
        // and messages of 40 bytes (each piece a call of its own).
        let long: Vec<Message> = vec![(ERROR, vec![b'x'; length])];
        let short: Vec<Message> = (0..length / 40).map(|_| (ERROR, vec![b'y'; 40])).collect();
        for messages in [long, short] {
            let (pieces, object) = writer::error_archive_pieces(ArchiveEncoding::Text, &messages);
            assert!(object.ends_with(b"}\n"));
            let document = object.len() - 1;
            let first = pieces[0].size + pieces[0].leave;
            if document <= 4096 {
                assert_eq!(first, document, "{length}");
                fitting += 1;
                near += usize::from(document > 4000);
            } else {
                assert!(first < document, "{length}: {first} of {document}");
                larger += 1;
            }
        }
    }
    assert!(near > 0 && larger > 0, "{fitting} {near} {larger}");
}

/// Seq-aligns written as the search programs write theirs (`AlignSource`): `count` copies of
/// `value`, `flush` after each, with the most bytes that the encoder held after one.
struct CopiedAligns<'v> {
    value: &'v crate::report::serial::asn_types::Value,
    count: usize,
    most: usize,
}

impl AlignSource for CopiedAligns<'_> {
    fn write<E: crate::report::serial::encoder::Encoder>(
        &mut self,
        enc: &mut E,
        flush: &mut dyn FnMut(&mut E),
    ) -> anyhow::Result<()> {
        use crate::report::serial::asn_types::table::named;
        let mut values = crate::report::serial::asn_types::write::ValueWriter::new();
        for _ in 0..self.count {
            enc.element();
            values.write(
                enc,
                named::SEQ_ALIGN,
                self.value,
                writer::FLUSH_BYTES,
                &mut *flush,
            );
            flush(enc);
            self.most = self.most.max(enc.buffered());
        }
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1074-1099
// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:880-898
/// Where the device's first write of a psiblast round's archive fails (a full disk), the rest of
/// it is encoded with as little memory as where it is written (`ArchiveOut::write_with`,
/// `Encoder::drop_final`), and the second encoding that decides NCBI's end (`archive_pass`) gives
/// the bytes that the first writes, the round's `Web_StepNumber` and composition-based
/// statistics included, holding as little. Before, the encoder held every byte after the failed
/// write, and the second encoding wrote the handle's request and parameters in place of the
/// round's.
#[test]
fn a_failed_write_of_a_round_s_archive_passes_its_bytes_in_small_steps() {
    use crate::report::ostream::FailedDevice;
    use crate::report::serial::asn_types::table::named;
    let mut inputs = options::OptionInputs::new(options::RequestKind::Psiblast, "psiblast");
    inputs.num_iterations = Some(3);
    let handle = ArchiveHandle::new(
        ArchiveEncoding::Text,
        ArchiveRequest::for_inputs(&inputs, Some(b"in/db")),
        OptionsHandle::default(),
    );
    let batch = BatchArchive {
        request: writer::RequestInputs {
            queries: writer::RequestQueries::Bioseqs(&[]),
            subjects: None,
            listed_subjects: crate::report::db_subject::ArchiveListing::own(),
            found_subjects: &[],
            required: None,
            lcase_masks: &[],
        },
        masks: &[],
        ka_blocks: [KaBlock::missing(false), KaBlock::missing(true)],
        search_space: 0,
        length_adjustment: 0,
        searched_space: None,
        round: Some(writer::ArchiveRound {
            number: 2,
            comp_based_stats: Some(1),
            takes_messages: true,
        }),
    };
    let text = "Seq-align ::= { type partial, dim 2, segs denseg { dim 2, numseg 1, \
                ids { local id 1, local id 2 }, starts { 0, 0 }, lens { 10 } } }";
    let (value, posts) = crate::report::serial::asn_types::read::read_document(
        text.as_bytes(),
        named::SEQ_ALIGN,
        crate::report::serial::asn_input::Names::TEST,
    );
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.expect("a Seq-align");
    let count = 2_000;
    let mut aligns = CopiedAligns {
        value: &value,
        count,
        most: 0,
    };
    let (mut archive, mut diagnostics) = (Vec::new(), Vec::new());
    write_archive(&handle, &batch, &mut aligns, &mut archive, &mut diagnostics).unwrap();
    let text = String::from_utf8_lossy(&archive);
    assert!(
        text.contains("name \"Web_StepNumber\",\n          value integer 2\n")
            && text.contains("name \"CompositionBasedStats\",\n          value integer 1\n"),
        "{text}"
    );

    let mut device = FailedDevice::default();
    let mut aligns = CopiedAligns {
        value: &value,
        count,
        most: 0,
    };
    write_archive(&handle, &batch, &mut aligns, &mut device, &mut diagnostics).unwrap();
    let [pass] = &device.passes[..] else {
        panic!("{} passes", device.passes.len());
    };
    assert!(
        pass.bytes == archive,
        "the second encoding's bytes differ from the archive's"
    );
    let bound = writer::FLUSH_BYTES + 4 * archive.len() / count;
    assert!(archive.len() > 4 * bound, "{} bytes", archive.len());
    assert!(aligns.most <= bound, "held {} > {bound}", aligns.most);
    assert!(pass.most <= bound, "the pass held {} > {bound}", pass.most);
}

/// The archive text that `handle` writes for the batch `queries` of `requests`, without Seq-aligns.
fn archive_text(
    handle: &ArchiveHandle,
    requests: &requests::RunRequests<'_>,
    queries: &[FastaRecord],
) -> String {
    let mut sink = Vec::new();
    write_batch(handle, requests, queries, &mut sink);
    String::from_utf8(sink).unwrap()
}

/// The archive of `archive_text` written to `sink`.
fn write_batch(
    handle: &ArchiveHandle,
    requests: &requests::RunRequests<'_>,
    queries: &[FastaRecord],
    sink: &mut dyn crate::report::ostream::ReportWrite,
) {
    struct NoAligns;
    impl AlignSource for NoAligns {
        fn write<E: crate::report::serial::encoder::Encoder>(
            &mut self,
            _enc: &mut E,
            _flush: &mut dyn FnMut(&mut E),
        ) -> anyhow::Result<()> {
            Ok(())
        }
    }
    requests.with_batch(queries, None, |request| {
        let batch = BatchArchive {
            request: *request,
            masks: &[],
            ka_blocks: [KaBlock::missing(false), KaBlock::missing(true)],
            search_space: 0,
            length_adjustment: 0,
            searched_space: None,
            round: None,
        };
        write_archive(handle, &batch, &mut NoAligns, sink, &mut Vec::new()).unwrap();
    })
}

// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:880-898
/// Where the device fails inside the `Seq-data` of a long subject or query, it has got the
/// insertions before that write as in a run that does not fail, and the second encoding that
/// decides NCBI's end (`archive_pass`) gives all of them and the archive's bytes, holding little:
/// in each encoding.
#[test]
fn a_write_that_fails_inside_a_long_subject_or_query_comes_after_the_same_insertions() {
    use crate::blastinput::fasta_reader::FastaRecord;
    use crate::report::archive::requests::{RequestPolicy, RunRequests};
    use crate::report::ostream::{FailedDevice, ObjectPieces, ReportWrite};

    /// A device that takes insertions until one goes past `room` bytes, and fails from there on.
    #[derive(Default)]
    struct Device {
        room: usize,
        bytes: Vec<u8>,
        insertions: Vec<usize>,
        failed: FailedDevice,
    }
    impl Write for Device {
        fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
            if self.bytes.len() + buf.len() > self.room {
                return self.failed.write(buf);
            }
            self.bytes.extend_from_slice(buf);
            self.insertions.push(buf.len());
            Ok(buf.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    impl ReportWrite for Device {
        fn resolve_object(&mut self, object: &mut dyn ObjectPieces) -> std::io::Result<()> {
            self.failed.resolve_object(object)
        }
    }

    let policy = RequestPolicy {
        query_protein: false,
        subject_protein: false,
        lcase: None,
    };
    let mut letters = b"ACGTTGCA".repeat(100_000);
    letters[5] = b'N';
    let subjects = [
        FastaRecord::new("Subject_1", b"long", &letters),
        FastaRecord::new("Subject_2", b"short", b"ACGT"),
    ];
    let queries = [FastaRecord::new("Query_1", b"query", b"ACGT")];
    let (long_first, short) = (&subjects[..], &queries[..]);
    for (encoding, queries, subjects) in [
        ArchiveEncoding::Text,
        ArchiveEncoding::Binary,
        ArchiveEncoding::Xml,
    ]
    .into_iter()
    .flat_map(|encoding| {
        [
            (encoding, short, long_first),
            (encoding, &long_first[..1], short),
        ]
    }) {
        let requests = RunRequests::new(policy, Some(subjects));
        let handle = ArchiveHandle::new(
            encoding,
            ArchiveRequest {
                program: "blastn",
                application: "blastn",
                service: "megablast",
                algorithm: Vec::new(),
                database: None,
                subjects: None,
                step_number: None,
            },
            OptionsHandle::default(),
        );
        let written = |room| {
            let mut device = Device {
                room,
                ..Device::default()
            };
            write_batch(&handle, &requests, queries, &mut device);
            device
        };
        let whole = written(usize::MAX);
        assert!(whole.failed.passes.is_empty(), "{encoding:?}");
        assert!(whole.bytes.len() > 400_000, "{encoding:?}");
        for room in [100_000, whole.bytes.len() / 2, whole.bytes.len() - 5000] {
            let failed = written(room);
            let took = failed.insertions.len();
            assert_eq!(failed.insertions, whole.insertions[..took], "{encoding:?}");
            assert!(
                failed.bytes.len() + whole.insertions[took] > room,
                "{encoding:?}: {room}"
            );
            let [pass] = &failed.failed.passes[..] else {
                panic!("{encoding:?}: {} passes", failed.failed.passes.len());
            };
            let pieces: Vec<usize> = pass.pieces.iter().map(|piece| piece.size).collect();
            assert_eq!(pieces, whole.insertions, "{encoding:?}");
            assert!(pass.bytes == whole.bytes, "{encoding:?}: the bytes differ");
            assert!(pass.most <= 80_000, "{encoding:?}: held {}", pass.most);
        }
    }
}

/// The archive of a `-subject` search writes the Bioseq of every subject record in its slot, and
/// where the scope finds a record as a query (`RunRequests::with_found`) that query's Bioseq in
/// that slot (line RG-XT item X7-6c); with none found the archive is the one of the records' own,
/// byte for byte, in every batch of the run.
#[test]
fn a_found_subject_slot_holds_the_found_querys_bioseq() {
    use crate::blastinput::fasta_reader::FastaRecord;
    use crate::report::archive::requests::{RequestPolicy, RunRequests};
    let policy = RequestPolicy {
        query_protein: true,
        subject_protein: true,
        lcase: None,
    };
    let subjects = [
        FastaRecord::new("Subject_1", b"sub zero", b"MKVL"),
        FastaRecord::new("Subject_2", b"sub one", b"MKVA"),
        FastaRecord::new("Subject_3", b"sub two", b"MKVG"),
    ];
    let queries = [
        FastaRecord::new("Query_1", b"query zero", b"MKVA"),
        FastaRecord::new("Query_2", b"query one", b"MKVT"),
    ];
    let handle = ArchiveHandle::new(
        ArchiveEncoding::Text,
        ArchiveRequest {
            program: "blastp",
            application: "blastp",
            service: "plain",
            algorithm: Vec::new(),
            database: None,
            subjects: None,
            step_number: None,
        },
        OptionsHandle::default(),
    );
    let written =
        |requests: &RunRequests<'_>, batch: &[FastaRecord]| archive_text(&handle, requests, batch);
    let own = written(
        &RunRequests::new(policy, Some(&subjects[..])),
        &queries[..1],
    );
    for title in ["sub zero", "sub one", "sub two"] {
        assert!(own.contains(title), "{own}");
    }
    // Record 1 is found as the second query: its slot holds that query, the others their own;
    // the query's slot among the queries is untouched, and a later batch's archive lists it too.
    let found = RunRequests::new(policy, Some(&subjects[..]))
        .with_found(&[(1, 1)], |item| queries.get(item));
    for batch in [&queries[..1], &queries[..2]] {
        let text = written(&found, batch);
        let at = |title: &str| {
            text.find(title)
                .unwrap_or_else(|| panic!("{title}: {text}"))
        };
        assert!(!text.contains("sub one"), "{text}");
        assert!(
            text[at("sub zero")..at("sub two")].contains("query one"),
            "{text}"
        );
    }
    // NCBI probe P1 (X7-6c): a record that the archive lists in an earlier record's place
    // (`gb|DUP01|` for `gb|DUP01.1|`) holds the found query's Bioseq where that earlier record is
    // found (slots 0 and 1), and its own where only it is found, the earlier keeping its own
    // (slot 1 alone).
    let believed = |text: &str| {
        crate::blastinput::fasta_reader::believed::BelievedIds::new(
            crate::seqid::parse::parse_ids(text.as_bytes(), 0, &mut |_| {})
                .unwrap()
                .into_iter()
                .flatten()
                .collect(),
            crate::report::archive::bioseq::SeqLocStrand::Unknown,
        )
    };
    let ids = [
        believed("gb|DUP01.1|"),
        believed("gb|DUP01|"),
        believed("lcl|dupz9"),
    ];
    let listing = crate::report::db_subject::ArchiveListing::of_run(
        ids.iter().map(Some),
        true,
        crate::report::db_subject::ArchiveQueries::Unknown,
    );
    assert_eq!(listing.listed(1), 0);
    // How often each title is written, in units of one Bioseq's (`sub two`'s); `query zero` is
    // also the batch's query, written once among the queries.
    let slots = |found: &[(u32, usize)]| {
        let requests = RunRequests::new(policy, Some(&subjects[..]))
            .with_listing(&listing)
            .with_found(found, |item| queries.get(item));
        let text = written(&requests, &queries[..1]);
        let unit = text.matches("sub two").count();
        assert!(unit > 0, "{text}");
        ["query zero", "query one", "sub zero", "sub one", "sub two"]
            .map(|title| text.matches(title).count() / unit)
    };
    // Subject 0 found: slots 0 and 1 are the query, 2 its own.
    assert_eq!(slots(&[(0, 1)]), [1, 2, 0, 0, 1]);
    // Subject 1 found: slot 0 its own, slot 1 the query, 2 its own.
    assert_eq!(slots(&[(1, 1)]), [1, 1, 1, 0, 1]);
    // Both found, as two queries: slot 1's own find wins over the record it lists (slot 0's), so
    // slot 0 is the first query and slot 1 the second.
    assert_eq!(slots(&[(0, 0), (1, 1)]), [2, 1, 0, 0, 1]);
    // No find: slot 1 lists the first record's Bioseq again.
    assert_eq!(slots(&[]), [1, 0, 2, 0, 1]);
    // No find: the archive is the records' own.
    let none =
        RunRequests::new(policy, Some(&subjects[..])).with_found(&[], |item| queries.get(item));
    assert_eq!(written(&none, &queries[..1]), own);
}

/// The subjects of an imported strategy (`ArchiveRequest::subjects`) are written as the file has
/// them, whatever the records that the search reads hold (the `lcl|Subject_N` line of
/// `-parse_deflines`), except where the scope finds a query under the subject's id
/// (`RunRequests::with_found`).
#[test]
fn an_imported_strategys_subjects_are_written_as_read() {
    use crate::report::archive::requests::{RequestPolicy, RunRequests};
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let policy = RequestPolicy {
        query_protein: true,
        subject_protein: true,
        lcase: None,
    };
    let bioseq = |text: &str| {
        let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
        assert!(posts.is_empty(), "{posts:?}");
        value.unwrap()
    };
    let inst = "inst { repr raw, mol aa, length 3, topology linear, seq-data iupacaa \"MKV\" }";
    let own = vec![
        bioseq(&format!(
            "Bioseq ::= {{ id {{ local str \"Subject_1\" }}, {inst} }}"
        )),
        bioseq(&format!(
            "Bioseq ::= {{ id {{ local str \"Subject_2\" }}, descr {{ title \"own\" }}, {inst} }}"
        )),
    ];
    let mut inputs = OptionInputs::new(Program::Blastp, "blastp");
    inputs.imported_subjects = Some(Arc::new(own));
    let options = OptionsHandle::default();
    let handle = ArchiveHandle::for_encoding(ArchiveEncoding::Text, &inputs, None, &options);
    let records = [
        FastaRecord::new("Subject_1", b"lcl|Subject_1 record", b"MKV"),
        FastaRecord::new("Subject_2", b"lcl|Subject_2 record", b"MKV"),
    ];
    let queries = [FastaRecord::new("Query_1", b"the query", b"MKT")];
    let subjects_of = |requests: RunRequests<'_>| {
        let text = archive_text(&handle, &requests, &queries);
        let (_, subjects) = text.split_once("subject sequences").expect("subjects");
        subjects.to_string()
    };
    let subjects = subjects_of(RunRequests::new(policy, Some(&records[..])));
    assert!(!subjects.contains("record"), "{subjects}");
    assert!(!subjects.contains("DefLine"), "{subjects}");
    assert_eq!(subjects.matches("title \"own\"").count(), 1, "{subjects}");
    assert_eq!(subjects.matches("topology linear").count(), 2, "{subjects}");
    assert_eq!(subjects.matches("iupacaa \"MKV\"").count(), 2, "{subjects}");
    let found = RunRequests::new(policy, Some(&records[..]))
        .with_found(&[(1, 0)], |item| queries.get(item));
    let subjects = subjects_of(found);
    assert!(subjects.contains("title \"the query\""), "{subjects}");
    assert!(!subjects.contains("title \"own\""), "{subjects}");
    assert_eq!(subjects.matches("topology linear").count(), 1, "{subjects}");
}
