use super::*;

/// A table, a Seq-annot and SAM: the formats of [`NamesIn`] and one that is none of them.
const WRITERS: [FoundWriter<'static>; 3] = [
    FoundWriter::Table(None),
    FoundWriter::Annots,
    FoundWriter::Sam {
        subject_reference: false,
        target_letters: false,
    },
];

/// Which of [`WRITERS`] `verdict` refuses.
fn by_format(verdict: ShownVerdict) -> [bool; 3] {
    WRITERS.map(|writer| verdict.refuses(&writer))
}

/// The formats in which a find is refused ([`refused`]): none, all, or those of [`NamesIn`].
const NONE: [bool; 3] = [false; 3];
const ALL: [bool; 3] = [true; 3];
const IN_ALIGNS: [bool; 3] = [false, true, false];
const IN_BOTH: [bool; 3] = [false, true, true];

fn query(text: &str) -> BelievedIds {
    let ids = crate::seqid::parse::parse_ids(text.as_bytes(), 0, &mut |_| {}).unwrap();
    BelievedIds::new(
        ids.into_iter().flatten().collect(),
        crate::report::archive::bioseq::SeqLocStrand::Unknown,
    )
}

/// The scope's keys of the ids of `query`.
fn keys_of(query: &BelievedIds) -> Vec<u64> {
    let own: Vec<OwnKeys> = query.ids.iter().map(OwnKeys::of).collect();
    own.iter().flat_map(OwnKeys::keys).copied().collect()
}

/// Notes the query of the ids `ids`, with the scope's keys of its ids.
fn note(shown: &ShownIds, ids: &str, read: ReadAs) {
    let query = query(ids);
    let keys = keys_of(&query);
    let item = shown.listed();
    let mut notes = shown.of_queries();
    notes.note_spellings(&query, read.repeats, &keys);
    notes.note(item, &query, read, &keys);
}

/// Notes the queries `queries` (ids, in the order read; after a `-` skipped by the range) of one
/// scope, each as the scope reads it: a repeat where every key of its ids is one of an earlier query.
fn note_all(shown: &ShownIds, queries: &str) {
    note_each(shown, queries, false);
}

/// [`note_all`]; with `batches`, each query is a batch of its own, of which those alone are read that have an
/// id of an earlier one, after the first ones with it given again, as `query_batch::MetQueries` does.
fn note_each(shown: &ShownIds, queries: &str, batches: bool) {
    let mut holders = std::collections::HashMap::new();
    let mut read: Vec<(BelievedIds, Vec<u64>)> = Vec::new();
    for (item, text) in queries.split_whitespace().enumerate() {
        let query = query(text.trim_start_matches('-'));
        let keys = keys_of(&query);
        let held = keys.iter().filter_map(|key| holders.get(key).copied());
        let mut firsts: Vec<usize> = held.collect();
        let read_as = ReadAs {
            contents: 0,
            searched: !text.starts_with('-'),
            repeats: firsts.len() == keys.len(),
        };
        let mut notes = shown.of_queries();
        notes.note_spellings(&query, read_as.repeats, &keys);
        if batches && !firsts.is_empty() {
            firsts.sort_unstable();
            firsts.dedup();
            for first in firsts {
                let (query, keys) = &read[first];
                let again = ReadAs {
                    contents: 0,
                    searched: false,
                    repeats: false,
                };
                notes.note(first, query, again, keys);
            }
            notes.note(item, &query, read_as, &keys);
            notes.end_batch();
        } else if !batches {
            notes.note(item, &query, read_as, &keys);
        }
        for &key in &keys {
            holders.entry(key).or_insert(item);
        }
        read.push((query, keys));
    }
}

/// Whether a run with a find is refused beside the queries `queries` ([`note_all`]) and, before them,
/// the sequences or records `sequences`: in a table, in a Seq-annot and in SAM.
fn refused(sequences: &str, queries: &str) -> [bool; 3] {
    let refused = [false, true].map(|batches| refused_where(sequences, queries, batches));
    assert_eq!(refused[0], refused[1], "{sequences}; {queries}");
    refused[0]
}

/// [`refused`] by the notes of [`note_each`].
fn refused_where(sequences: &str, queries: &str, batches: bool) -> [bool; 3] {
    let shown = ShownIds::default();
    for sequence in sequences.split_whitespace() {
        shown.note_record(&query(sequence).ids);
    }
    note_each(&shown, queries, batches);
    // Without a find no batch is refused.
    assert!(!shown.verdict().refuses_some());
    let refused = shown.note_find(RefusedFormats::Every);
    assert_eq!(shown.verdict(), refused);
    assert_eq!(refused.refuses_every(), by_format(refused) == ALL);
    assert_eq!(refused.refuses_some(), by_format(refused) != NONE);
    by_format(refused)
}

// Line RG-XT item qloc-ownid, reviews PN5 (D1) and PPOX (T): NCBI BLAST+ 2.17.0 holds two queries of
// one accession and version in two handles beside each other, and writes the type, or the name's
// letters, that a handle was first read with (probes `fz/c.plan` of h/lead148/PPOX and `q1.py` of
// h/lead148/PN5). A repeat of one handle shows as the first query, but in the formats of `NamesIn`
// (line RG-XT item X7-2g-R3, review RVR3H).
#[test]
fn a_find_is_refused_beside_ids_that_ncbi_shows_otherwise() {
    for (sequences, queries, wanted) in [
        ("", "gb|KCW91010.1| gb|KCW91010.1|", NONE),
        ("", "gb|KCW91010.1|KCNA gb|KCW91010.1|", ALL),
        ("", "gb|KCW91010.1|KCNA gb|KCW91010.1|KCNB", ALL),
        ("", "ref|KCW91010.1| gb|KCW91010.1|", ALL),
        ("", "pir|KCPIR7| pir|KCPIR7|NAME", ALL),
        // Another version, or a name and an accession: queries of their own.
        ("", "gb|KCW91010.1|KCNA gb|KCW91010.2|", NONE),
        // A record that the range skips is shown nowhere, but a query searched in its letters is.
        ("", "gb|KCW91010.1|KCNA -gb|KCW91010.1|", NONE),
        ("", "-gb|KCW91010.1|KCNA gb|KCW91010.1|", ALL),
        // One type for the accessions of a prefix, digit count and version.
        ("", "gb|KCW91010.1| emb|KCW91011.1|", ALL),
        ("", "gb|KCW91010.1| emb|KCW91011.2|", NONE),
        ("", "gb|KCW91010.1| emb|CAA00030.1|", NONE),
        ("gb|KCW91010.1|", "emb|KCW91010.1|", ALL),
        ("gb|KCW91010.1|", "gb|kcw91010.1|", NONE),
        ("gb|KCW91010.1|KCNA", "gb|KCW91010.1|kcna", ALL),
        ("gb|KCW91010.1|KCNA", "emb|KCW91010.1|", NONE),
        ("gb|KCW91010.1|KCNA", "emb|KCW91010.1|kcna", NONE),
        ("gb|KCW91010.1|KCNA", "gb|KCW91011.1|kcna", NONE),
        ("gb||KCNA", "emb||kcna", NONE),
        ("gb||KCNA gb||KCNB gb||KCNA", "gb||kcnb", ALL),
        ("pat|US|5|1", "pat|us|5|1", ALL),
        ("lcl|a", "lcl|A", NONE),
        // An id that the earlier query does not have, beside its best one.
        ("", "gb|KCW91010.1| gi|77|gb|KCW91010.1|", ALL),
        // ... and as its best one.
        ("", "gi|77|lcl|kcd8 gi|78|lcl|kcd8", ALL),
    ] {
        assert_eq!(
            refused(sequences, queries),
            wanted,
            "{sequences}; {queries}"
        );
    }
}

// Line RG-XT item X7-2g-R3, review RVR3H H2 (NCBI BLAST+ 2.17.0, 2026-12-28: blastp, blastn and
// tblastx): a packed GenBank, EMBL or DDBJ accession shows with the type first read of its prefix,
// number of digits and version, whatever its number, the records' before the queries'; a name or a
// patent with the letters first read of its handle.
#[test]
fn a_run_shows_an_id_as_its_handle_was_first_read() {
    let own = "gb|KCW91004.1|";
    for (records, queries, wanted) in [
        (own, "gb|KCW91004.1| gb|KCW91004.1|", NONE),
        (own, "gb|KCW91004.1| gb|KCW91004.1| emb|KCW91009.1|", ALL),
        (own, "gb|KCW91004.1| dbj|KCW91009.1|", ALL),
        (own, "gb|KCW91004.1| gi|5|emb|KCW91009.1|", ALL),
        ("emb|KCW91009.1| gb|KCW91004.1|", own, ALL),
        ("lcl|a", "gb|KCW91004.1| emb|KCW91009.1|", ALL),
        // Another prefix, number of digits or version, or a name: another type.
        (own, "gb|KCW91004.1| emb|CAA00009.1|", NONE),
        (own, "gb|KCW91004.1| emb|KCW091009.1|", NONE),
        (own, "gb|KCW91004.1| emb|KCW91009.2|", NONE),
        (own, "gb|KCW91004.1| emb|KCW91009|", NONE),
        (own, "gb|KCW91004.1| emb|KCW91009.1|NAMEC", NONE),
        ("ref|NP_000001.1|", "sp|P12345| pir|AB1234|", NONE),
        // One handle, two spellings.
        ("gb||namea", "gb||NAMEA", ALL),
        ("pat|US|RE33188|1", "pat|us|RE33188|1", ALL),
        ("lcl|abc gb|kcw91004.1|", "lcl|ABC gb|KCW91004.1|", NONE),
        // The queries of one key: a repeat of another handle, and of the first one's.
        (own, "gb|KCW91004.1| gb|KCW91004.1|NAMEA", ALL),
        (own, "gb|KCW91004.1| tpe|KCW91004.1|", ALL),
        (own, "gb|KCW91004.1| emb|KCW91004.1|", IN_ALIGNS),
        ("lcl|z", "gb|KCW91004.1| emb|KCW91004.1|", IN_ALIGNS),
    ] {
        assert_eq!(refused(records, queries), wanted, "{records}; {queries}");
    }
    let long = |end| format!("gnl|DB|{}{end}", "a".repeat(63));
    let (first, other) = (long("b"), long("B"));
    assert_eq!(refused(&first, &other), ALL);
    assert_eq!(refused("gnl|DB|ab", "gnl|db|AB"), NONE);
    // The first 64 letters are each id's own; the rest is that of the first id of the database, the
    // tag's letters and its number of digits (review RVR3I I3, blastp).
    let general = |end| format!("gnl|{}|{}{end}", "d".repeat(23), "p".repeat(44));
    for (other, wanted) in [
        ("ABC125", ALL),
        ("abc125", NONE),
        ("ABC1250", NONE),
        ("ABD125", NONE),
        ("ABC12", NONE),
    ] {
        let queries = format!("{0} {0} {1}", general("abc123"), general(other));
        assert_eq!(refused(&general("abc123"), &queries), wanted, "{other}");
    }
    let database = |end, tag| format!("gnl|{}{end}|{tag}", "d".repeat(64));
    assert_eq!(refused(&database("a", 7), &database("A", 9)), ALL);
    assert_eq!(refused(&database("a", 7), &database("a", 9)), NONE);
}

// Review RVR3H H1 (NCBI BLAST+ 2.17.0, 2026-12-28 and 2026-12-29, blastn -outfmt 17): SAM names a query
// that repeats an earlier one by the accession of that one's Bioseq, as LOSAT does, or by its spelling of
// the id.
#[test]
fn sam_names_a_repeat_by_the_first_ones_bioseq() {
    for (queries, wanted) in [
        ("gi|5|gb|KCW91004.1| gi|5|", NONE),
        ("gi|5|gb|KCW91004.1| gi|5|gb|KCW91004.1|", NONE),
        ("gi|5|gb|KCW91004.1| gb|KCW91004.1|", NONE),
        ("gi|5|gb|kcw91004.1| gi|5|gb|KCW91004.1|", NONE),
        ("gi|5|gb|KCW91004.1|NAMEA gi|5|", NONE),
        ("gi|5| gi|5|", NONE),
        ("pat|US|RE33188|1 pat|US|RE33188|1", NONE),
        ("pat|US|RE33188|1 pat|us|RE33188|1", IN_BOTH),
        ("pir||NAM12 pir||nam12", IN_ALIGNS),
        ("pir|AB1234|NAM12 pir|AB1234|nam12", IN_ALIGNS),
        ("lcl|abc lcl|ABC", NONE),
        ("gi|91014|lcl|kcd8 lcl|kcd8", NONE),
        // A type shows in no SAM name.
        ("gb|KCW91004.1| emb|KCW91004.1|", IN_ALIGNS),
    ] {
        assert_eq!(refused("lcl|z", queries), wanted, "{queries}");
    }
}

// A run notes its `-subject` records after the queries of its first batch (`SubjectFinds::resolve`), though
// NCBI reads them first (NCBI BLAST+ 2.17.0, blastp -outfmt 6, cells of `rvi2.py` of h/lead156/RVI).
#[test]
fn a_record_noted_after_the_queries_shows_in_the_letters_of_the_first() {
    for (record, queries, wanted) in [
        ("gb||NAM5", "gb||NAM5 gb||nam5", IN_ALIGNS),
        ("gb||NAM5", "gb||NAM5 gb||nam5 gb||NAM5 gb||Nam5", IN_ALIGNS),
        ("gb||NAM5", "gb||NAM5", NONE),
        ("gb||nam5", "gb||nam5 gb||nam5", NONE),
        // The second query is listed, since its first one is: the record is the first one's again.
        ("gb||nam5", "gb||nam5 gb||NAM5", IN_ALIGNS),
        ("gb||nam5", "gb||NAM5 gb||nam5", ALL),
        ("gb||NAM5", "gb||nam5", ALL),
    ] {
        let shown = ShownIds::default();
        note_all(&shown, queries);
        shown.note_record(&query(record).ids);
        let refused = by_format(shown.note_find(RefusedFormats::Every));
        assert_eq!(refused, wanted, "{queries}; {record}");
    }
}

// The find may come first: the batch or the sequence that brings the id is refused then.
#[test]
fn an_id_after_the_find_is_refused_where_it_comes() {
    let find = |shown: &ShownIds| by_format(shown.note_find(RefusedFormats::Every));
    let note_sequence = |shown: &ShownIds, id: &str, takes_query| {
        by_format(shown.note_shown_sequence(query(id).ids.iter(), takes_query))
    };
    let read = ReadAs {
        contents: 0,
        searched: true,
        repeats: false,
    };
    let shown = ShownIds::default();
    note(&shown, "gb|KCW91010.1|KCNA", read);
    assert_eq!(find(&shown), NONE);
    // One batch's scope ends with it: the accession's other handle is no repeat there.
    shown.end_scope();
    note(&shown, "gb|KCW91010.1|", read);
    assert!(!shown.verdict().refuses_some());
    assert_eq!(note_sequence(&shown, "emb|KCW91012.1|", false), ALL);
    assert!(shown.verdict().refuses_every());

    // A repeat in another spelling refuses the formats that name it so alone.
    let shown = ShownIds::default();
    note(&shown, "gb|KCW91010.1|", read);
    assert_eq!(find(&shown), NONE);
    let repeat = ReadAs {
        repeats: true,
        ..read
    };
    note(&shown, "emb|KCW91010.1|", repeat);
    assert_eq!(by_format(shown.verdict()), IN_ALIGNS);

    // A sequence that NCBI shows for a query that it dropped.
    let shown = ShownIds::default();
    assert_eq!(find(&shown), NONE);
    assert_eq!(note_sequence(&shown, "lcl|a", false), NONE);
    assert_eq!(note_sequence(&shown, "lcl|b", true), ALL);
}

// A find that every format but the `-subject` archive writes refuses the archive at no later batch: it
// shows the record as itself. One that the archive writes too, before or after, does.
#[test]
fn a_find_that_the_archive_does_not_write_does_not_refuse_it() {
    use RefusedFormats::{ButArchive, Every, Lines};
    for (finds, wanted) in [
        (&[ButArchive][..], false),
        (&[Lines, ButArchive], false),
        (&[Every, ButArchive], true),
        (&[ButArchive, Every], true),
    ] {
        let shown = ShownIds::default();
        for &find in finds {
            assert!(!shown.note_find(find).refuses_some());
        }
        for (id, repeats) in [("gb|KCW91010.1|KCNA", false), ("gb|KCW91010.1|", true)] {
            let read = ReadAs {
                contents: 0,
                searched: true,
                repeats,
            };
            note(&shown, id, read);
        }
        let verdict = shown.verdict();
        assert_eq!(by_format(verdict), ALL, "{finds:?}");
        let archive = verdict.refuses(&FoundWriter::SubjectArchive);
        assert_eq!(archive, wanted, "{finds:?}");
    }
}

// What one batch's scope met is kept for a find of a later batch, also of a query that met none.
#[test]
fn an_id_that_a_batch_shows_otherwise_is_refused_at_a_later_batchs_find() {
    for (queries, wanted) in [
        ("gb|KCW91010.1|KCNA gb|KCW91010.1|", true),
        ("gb|KCW91010.1|KCNA gb|KCW91010.1|KCNA", false),
        ("gb|KCW91010.1| emb|KCW91011.1|", true),
    ] {
        let shown = ShownIds::default();
        note_all(&shown, queries);
        shown.end_scope();
        assert!(!shown.verdict().refuses_some(), "{queries}");
        let refused = shown.note_find(RefusedFormats::Every).refuses_every();
        assert_eq!(refused, wanted, "{queries}");
    }
}

// A find of the description lines alone refuses no other format at a later batch, and theirs only beside an
// id that they show: not beside a type, nor the letters of a name, of an id with an accession, nor beside
// two queries of one title and one sequence.
#[test]
fn a_find_of_the_description_lines_refuses_their_formats_alone() {
    let refuses = |shown: &ShownIds, lines| {
        shown.verdict().refuses(match lines {
            true => &FoundWriter::Pairwise,
            false => &FoundWriter::Table(None),
        })
    };
    for (of, other) in [
        (RefusedFormats::Lines, false),
        (RefusedFormats::Every, true),
    ] {
        for (queries, lines) in [
            ("gb|KCW91010.1|KCNA gb|KCW91010.1|", true),
            ("gb|KCW91010.1| lcl|a", false),
            // Shown as the query that they repeat.
            ("pat|US|5|1 pat|us|5|1", false),
            ("gi|9|lcl|a lcl|a", false),
            ("gb|KCW91010.1| emb|KCW91011.1|", other),
        ] {
            let shown = ShownIds::default();
            assert!(!shown.note_find(of).refuses_some());
            note_all(&shown, queries);
            assert_eq!(refuses(&shown, true), lines, "{of:?} {queries}");
            let refused = refuses(&shown, false);
            assert_eq!(refused, other && lines, "{of:?} {queries}");
        }
        // A sequence and a query in two spellings of one handle.
        for (sequence, id, lines) in [
            ("pat|US|5|1", "pat|us|5|1", true),
            ("gb||KCNA", "gb||kcna", true),
            ("gb|KCW91010.1|KCNA", "gb|KCW91010.1|kcna", other),
        ] {
            let shown = ShownIds::default();
            shown.note_record(&query(sequence).ids);
            assert!(!shown.note_find(of).refuses_some());
            note_all(&shown, id);
            assert_eq!(refuses(&shown, true), lines, "{of:?} {id}");
            assert_eq!(refuses(&shown, false), other, "{of:?} {id}");
        }
        // The second after a record that the range skips, of the letters `skipped`.
        for (skipped, second, lines) in [
            ("MKV", "MKV", other),
            // NCBI shows a later query of a handle as the first one of it.
            ("MKV", "MKW", other),
            ("MKW", "MKV", true),
        ] {
            let shown = ShownIds::default();
            assert!(!shown.note_find(of).refuses_some());
            for (id, letters, searched, repeats) in [
                ("gb|KCW91010.1|KCNA", "MKV", true, false),
                ("gb|KCW91010.1|", skipped, false, true),
                ("gb|KCW91010.1|", second, true, true),
            ] {
                let read = ReadAs {
                    contents: contents_of(b"title", letters.as_bytes()),
                    searched,
                    repeats,
                };
                note(&shown, id, read);
            }
            let refused = refuses(&shown, true);
            assert_eq!(refused, lines, "{of:?} {skipped} {second}");
        }
    }
}

// One verdict of both questions: which reports wrote the find, and how each names a query. A find that the
// archive shows as the record itself (#2247) refuses every other format; a call is refused where one of its
// formats is, and one of no format, or of formats that are not known, by itself.
#[test]
fn a_verdict_joins_the_formats_of_the_find_and_of_the_names() {
    let archive = FoundWriter::SubjectArchive;
    let misread = "gb|KCW91010.1|KCNA gb|KCW91010.1|";
    let spelled = "gb|KCW91010.1| emb|KCW91010.1|";
    for (of, queries, formats, in_archive) in [
        (RefusedFormats::Every, misread, ALL, true),
        (RefusedFormats::ButArchive, misread, ALL, false),
        (RefusedFormats::Lines, misread, NONE, false),
        (RefusedFormats::Every, spelled, IN_ALIGNS, true),
        (RefusedFormats::ButArchive, spelled, IN_ALIGNS, false),
        (RefusedFormats::Lines, spelled, NONE, false),
    ] {
        let shown = ShownIds::default();
        note_all(&shown, queries);
        let verdict = shown.note_find(of);
        assert_eq!(by_format(verdict), formats, "{of:?} {queries}");
        assert_eq!(verdict.refuses(&archive), in_archive, "{of:?} {queries}");
        let shown = RefusedFormats::Shown(verdict);
        assert!(WRITERS
            .iter()
            .chain([&archive, &FoundWriter::Pairwise])
            .all(|writer| { shown.made_by(writer) == verdict.refuses(writer) }));
        let call = |writers: &[FoundWriter<'static>]| {
            verdict.refuses_call(Some(&FoundWriters {
                program: crate::blastinput::app::Program::Blastn,
                writers: writers.to_vec(),
                search_reads: crate::report::query_bioseq::SearchReads::None,
                finds: crate::report::query_bioseq::WrittenFinds::All,
                alone: false,
                split: false,
            }))
        };
        let every = of == RefusedFormats::Every && queries == misread;
        assert_eq!(call(&[]), every, "{of:?} {queries}");
        assert_eq!(
            call(&[FoundWriter::Table(None)]),
            formats[0],
            "{of:?} {queries}"
        );
        assert_eq!(call(&WRITERS), formats != NONE, "{of:?} {queries}");
        assert!(verdict.refuses_call(None) == verdict.refuses_some());
    }
}

// Of the queries' names those with a lower-case letter alone are kept, and of the others a bit of the key:
// the letter case of a name is told whichever id comes first, of queries and of sequences.
#[test]
fn a_name_in_two_letter_cases_is_told_in_either_order() {
    let (upper, lower) = ("gb|KCW91010.1|KCNA", "gb|KCW91010.1|kcna");
    let read = ReadAs {
        contents: 0,
        searched: true,
        repeats: false,
    };
    // `q`: a query of a scope of its own, `s`: a sequence.
    for (first, second, wanted) in [
        (('q', upper), ('q', lower), true),
        (('q', lower), ('q', upper), true),
        (('q', upper), ('s', lower), true),
        (('q', lower), ('s', upper), true),
        (('s', upper), ('q', lower), true),
        (('s', lower), ('q', upper), true),
        (('s', upper), ('s', lower), true),
        (('q', upper), ('s', upper), false),
        (('q', lower), ('s', lower), false),
        (('s', upper), ('q', upper), false),
        (('q', upper), ('q', upper), false),
        // Another handle: no name, another version.
        (('q', "gb|KCW91010.1|"), ('s', lower), false),
        (('q', "gb|KCW91010.2|KCNA"), ('s', lower), false),
        (('q', "pat|US|5|1"), ('s', "pat|us|5|1"), true),
        (('q', "pat|US|5|1"), ('s', "pat|US|5|1"), false),
    ] {
        let shown = ShownIds::default();
        for (of, id) in [first, second] {
            if of == 'q' {
                note(&shown, id, read);
                shown.end_scope();
            } else {
                shown.note_shown_sequence(query(id).ids.iter(), false);
            }
        }
        assert_eq!(
            shown.note_find(RefusedFormats::Every).refuses_every(),
            wanted,
            "{first:?} {second:?}"
        );
        let kept = shown.noted().named.first.len();
        let named = |(of, id): (char, &str)| usize::from(of == 'q' && id.contains("KCNA"));
        let named = named(first) + named(second);
        assert!(kept <= 2 - named, "{first:?} {second:?}: {kept}");
    }
}

// `Spelling::add_step`, every byte at every place: two steps that differ in the case of letters alone give one
// result, and one word where they are spelled alike alone.
#[test]
fn a_step_of_letters_tells_their_case() {
    let step = |letters: [u8; 8]| {
        let mut listed = Vec::new();
        let mut spelling = Spelling::new(&mut listed);
        let alike = spelling.add_step(u64::from_le_bytes(letters));
        assert_eq!(spelling.at, 8);
        (alike, spelling.word)
    };
    for byte in 0..=u8::MAX {
        for at in 0..8 {
            let mut letters = *b"aZz{@`[A";
            letters[at] = byte;
            let (alike, word) = step(letters);
            letters[at] = byte.to_ascii_uppercase();
            let (capital, unlike) = step(letters);
            assert_eq!(alike, capital, "{byte} {at}");
            let lower = u64::from(byte.is_ascii_lowercase());
            assert_eq!(word ^ unlike, lower << at, "{byte} {at}");
        }
    }
}

// Line RG-XT item qloc-ownid, review RVQR S4: two spellings of one handle are never taken for one, also where
// another handle has its hash (made here), in any order, nor is one spelling for two: of a long name, of a
// patent with a document type and of a tag past its first 64 letters too, whose spelling the bits number.
#[test]
fn two_spellings_of_a_name_are_told_whatever_the_hash() {
    /// How an id comes: as it is, a name after a query of its bit, a patent with a document type.
    #[derive(Clone, Copy, Debug, PartialEq)]
    enum Of {
        Id,
        AfterUpper,
        Typed,
    }
    use Of::{AfterUpper, Id, Typed};
    let list = |text: &str, of: Of, listed: &mut Vec<u64>| {
        let mut id = query(text).ids.swap_remove(0);
        if let (ParsedSeqId::Patent(patent), Typed) = (&mut id, of) {
            patent.cit.doc_type = Some(b"A1".to_vec());
        }
        let flags = u64::from(of == AfterUpper) * NamedId::AFTER_UPPER;
        let place = listed.len();
        assert!(NamedId::list(&id, 1, flags, listed));
        // One hash for every handle.
        listed[place] &= NamedId::BELOW_HANDLE;
    };
    let read = |unread: Vec<u64>| {
        let (mut ids, mut verdict) = (NamedIds::default(), ShownVerdict::default());
        ids.unread = unread;
        ids.read(&mut verdict);
        assert!(ids.unread.is_empty());
        verdict.misread
    };
    let misread = |ids: &[(&str, Of)]| {
        let mut unread = Vec::new();
        ids.iter().for_each(|&(id, of)| list(id, of, &mut unread));
        read(unread)
    };
    let name = "gb||abcdefghijklmnopqrstu";
    let last = "gb||abcdefghijklmnopqrstU";
    // The letter `other` of `count` is a capital.
    let of_letters = |count: usize, other: usize| -> String {
        let letter = |at| if at == other { 'A' } else { 'a' };
        "gb||".chars().chain((1..=count).map(letter)).collect()
    };
    let tag = |end| format!("gnl|DB|{}{end}", "a".repeat(80));
    let (tag, other_tag) = (tag("b"), tag("B"));
    for (ids, wanted) in [
        (&[("gb||nam5", Id), ("gb||nam5", Id)][..], false),
        (&[("gb||nam5", Id), ("gb||naM5", Id)], true),
        (&[("gb||nam5", Id), ("gb||NAM5", Id)], true),
        // Another handle of the hash between them, spelled as the first, or first of all.
        (
            &[("gb||nam5", Id), ("gb||nax5", Id), ("gb||naM5", Id)],
            true,
        ),
        (
            &[("gb||nax5", Id), ("gb||nam5", Id), ("gb||naM5", Id)],
            true,
        ),
        (&[("gb||nax5", Id), ("gb||nam5", AfterUpper)], true),
        (&[("pat|US|5|1", Id), ("pat|us|5|1", Id)], true),
        (&[("pat|US|5|1", Id), ("pat|US|5|1", Id)], false),
        (&[(name, Id), (name, Id)], false),
        (&[(name, Id), (last, Id)], true),
        (&[("pat|US|5|1", Typed), ("pat|US|5|1", Typed)], false),
        (&[("pat|US|5|1", Typed), ("pat|us|5|1", Typed)], true),
        (&[("pat|US|5|1", Typed), ("pat|US|5|1", Id)], true),
        (&[(&tag, Id), (&tag, Id)], false),
        (&[(&tag, Id), (&other_tag, Id)], true),
    ] {
        assert_eq!(misread(ids), wanted, "{ids:?}");
    }
    // Around the words of a spelling (56 letters) and the steps of 8, a letter of each or none a capital.
    for count in [8, 9, 20, 21, 55, 56, 57, 112, 113, 200] {
        let others = [0, 1, 8, 9, 20, 21, 56, 57, 112, 113, 200].into_iter();
        let others: Vec<usize> = others.filter(|&other| other <= count).collect();
        for (&first, &second) in others
            .iter()
            .flat_map(|a| others.iter().map(move |b| (a, b)))
        {
            let [a, b] = [first, second].map(|other| of_letters(count, other));
            let context = format!("{count} letters, capital {first} and {second}");
            let apart = misread(&[(&a, Id), (&b, Id)]);
            assert_eq!(apart, first != second, "{context}");
        }
    }
    // Two spellings of a name whose lower-case letters are among the first 20 differ in the bits, and names of
    // one form of others share a number.
    let mut numbers = LongSpellings::default();
    let mut of = |name: &str| {
        let mut listed = Vec::new();
        list(&format!("gb||{name}"), Id, &mut listed);
        let mut listed = listed.into_iter();
        let named = numbers.next(&mut listed).unwrap();
        assert!(listed.next().is_none());
        named.letters()
    };
    let (upper, mixed) = ("ABCDEFGHIJKLMNOPQRST", "ABCDEFGHIJKLMNOPQRSt");
    assert_eq!((of(upper), of(mixed)), (0, 1 << 19));
    let (upper, mixed) = ("ABCDEFGHIJKLMNOPQRSTUV", "aBCDEFGHIJKLMNOPQRSTUV");
    assert_eq!((of(upper), of(mixed)), (0, 1));
    assert_eq!(of(&"ABCDEFGH".repeat(15)), 0);
    let forms = [
        "hypothetical_locus_tag_number_1",
        "hypothetical_locus_tag_number_2",
        "Hypothetical_locus_tag_number_3",
    ];
    assert_eq!(
        forms.map(&mut of),
        [0, 0, 1].map(|form| NamedId::NUMBERED + form)
    );
    // Past the last number an id that comes twice is not told.
    let untold = u64::from(NamedId::UNTOLD) << NamedId::FLAGS;
    assert_eq!(NamedId(untold).letters(), NamedId::UNTOLD);
    for (times, wanted) in [(1, false), (2, true)] {
        assert_eq!(read(vec![untold; times]), wanted);
    }
}
