use super::*;

const ALIGNS: NamesIn = NamesIn {
    aligns: true,
    sam: false,
};
const SAM: NamesIn = NamesIn {
    aligns: false,
    sam: true,
};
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
    let mut notes = shown.of_queries();
    notes.note_spellings(&query, read.repeats, &keys);
    notes.note(&query, read, &keys);
}

/// Notes the queries `queries` (ids, in the order read; after a `-` skipped by the range) of one
/// scope, each as the scope reads it: a repeat where every key of its ids is one of an earlier query.
fn note_all(shown: &ShownIds, queries: &str) {
    note_each(shown, queries, false);
}

/// [`note_all`]; with `late`, the queries are listed once all are read, where one has an id of an earlier
/// one, as `query_batch::QueryScopes::add_records` lists them.
fn note_each(shown: &ShownIds, queries: &str, late: bool) {
    let mut held = std::collections::HashSet::new();
    let mut read = Vec::new();
    for text in queries.split_whitespace() {
        let query = query(text.trim_start_matches('-'));
        let keys = keys_of(&query);
        let known = keys.iter().filter(|key| held.contains(*key)).count();
        let read_as = ReadAs {
            contents: 0,
            searched: !text.starts_with('-'),
            met: known > 0,
            repeats: known == keys.len(),
        };
        let mut notes = shown.of_queries();
        notes.note_spellings(&query, read_as.repeats, &keys);
        if !late {
            notes.note(&query, read_as, &keys);
        }
        held.extend(keys.iter().copied());
        read.push((query, read_as, keys));
    }
    let any_met = read.iter().any(|(_, read_as, _)| read_as.met);
    for (query, read_as, keys) in read.iter().filter(|_| late && any_met) {
        shown.of_queries().note(query, *read_as, keys);
    }
}

/// Whether a run with a find is refused beside the queries `queries` ([`note_all`]) and, before them,
/// the sequences or records `sequences`: in a table, in a Seq-annot and in SAM.
fn refused(sequences: &str, queries: &str) -> [bool; 3] {
    let refused = [false, true].map(|late| refused_where(sequences, queries, late));
    assert_eq!(refused[0], refused[1], "{sequences}; {queries}");
    refused[0]
}

/// [`refused`] by the notes of [`note_each`].
fn refused_where(sequences: &str, queries: &str, late: bool) -> [bool; 3] {
    let shown = ShownIds::default();
    for sequence in sequences.split_whitespace() {
        shown.note_record(&query(sequence).ids);
    }
    note_each(&shown, queries, late);
    // Without a find no batch is refused.
    assert!(!shown.verdict().refuses(true, NamesIn::ALL));
    let refused =
        [NamesIn::default(), ALIGNS, SAM].map(|names| shown.refuses_find(FindOf::Reports, names));
    let verdict = shown.verdict();
    assert_eq!(
        [NamesIn::default(), ALIGNS, SAM].map(|names| verdict.refuses(false, names)),
        refused
    );
    refused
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
        ("gb||nam5", "gb||NAM5 gb||nam5", ALL),
        ("gb||NAM5", "gb||nam5", ALL),
    ] {
        let shown = ShownIds::default();
        note_all(&shown, queries);
        shown.note_record(&query(record).ids);
        let formats = [NamesIn::default(), ALIGNS, SAM];
        let refused = formats.map(|names| shown.refuses_find(FindOf::Reports, names));
        assert_eq!(refused, wanted, "{queries}; {record}");
    }
}

// The find may come first: the batch or the sequence that brings the id is refused then.
#[test]
fn an_id_after_the_find_is_refused_where_it_comes() {
    let names = NamesIn::default();
    let refuses_batch = |shown: &ShownIds, names| shown.verdict().refuses(false, names);
    let refuses_sequence = |shown: &ShownIds, id: &str, takes_query| {
        shown.refuses_sequence(query(id).ids.iter(), takes_query, names)
    };
    let read = ReadAs {
        contents: 0,
        searched: true,
        met: false,
        repeats: false,
    };
    let shown = ShownIds::default();
    note(&shown, "gb|KCW91010.1|KCNA", read);
    assert!(!shown.refuses_find(FindOf::Reports, names));
    // One batch's scope ends with it: the accession's other handle is no repeat there.
    shown.end_scope();
    note(&shown, "gb|KCW91010.1|", read);
    assert!(!refuses_batch(&shown, NamesIn::ALL));
    assert!(refuses_sequence(&shown, "emb|KCW91012.1|", false));
    assert!(refuses_batch(&shown, names));

    // A repeat in another spelling refuses the formats that name it so alone.
    let shown = ShownIds::default();
    note(&shown, "gb|KCW91010.1|", read);
    assert!(!shown.refuses_find(FindOf::Reports, NamesIn::ALL));
    let repeat = ReadAs {
        met: true,
        repeats: true,
        ..read
    };
    note(&shown, "emb|KCW91010.1|", repeat);
    assert_eq!(
        [names, ALIGNS, SAM].map(|names| refuses_batch(&shown, names)),
        IN_ALIGNS
    );

    // A sequence that NCBI shows for a query that it dropped.
    let shown = ShownIds::default();
    assert!(!shown.refuses_find(FindOf::Reports, names));
    assert!(!refuses_sequence(&shown, "lcl|a", false));
    assert!(refuses_sequence(&shown, "lcl|b", true));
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
        assert!(!shown.verdict().refuses(true, NamesIn::ALL), "{queries}");
        let refused = shown.refuses_find(FindOf::Reports, NamesIn::default());
        assert_eq!(refused, wanted, "{queries}");
    }
}

// A find of the description lines alone refuses no other format at a later batch, and theirs only beside an
// id that they show: not beside a type, nor the letters of a name, of an id with an accession, nor beside
// two queries of one title and one sequence.
#[test]
fn a_find_of_the_description_lines_refuses_their_formats_alone() {
    let refuses = |shown: &ShownIds, lines| shown.verdict().refuses(lines, NamesIn::default());
    for (of, other) in [(FindOf::Lines, false), (FindOf::Reports, true)] {
        for (queries, lines) in [
            ("gb|KCW91010.1|KCNA gb|KCW91010.1|", true),
            ("gb|KCW91010.1| lcl|a", false),
            // Shown as the query that they repeat.
            ("pat|US|5|1 pat|us|5|1", false),
            ("gi|9|lcl|a lcl|a", false),
            ("gb|KCW91010.1| emb|KCW91011.1|", other),
        ] {
            let shown = ShownIds::default();
            assert!(!shown.refuses_find(of, NamesIn::default()));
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
            assert!(!shown.refuses_find(of, NamesIn::default()));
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
            assert!(!shown.refuses_find(of, NamesIn::default()));
            for (id, letters, searched, repeats) in [
                ("gb|KCW91010.1|KCNA", "MKV", true, false),
                ("gb|KCW91010.1|", skipped, false, true),
                ("gb|KCW91010.1|", second, true, true),
            ] {
                let read = ReadAs {
                    contents: contents_of(b"title", letters.as_bytes()),
                    searched,
                    met: repeats,
                    repeats,
                };
                note(&shown, id, read);
            }
            let refused = refuses(&shown, true);
            assert_eq!(refused, lines, "{of:?} {skipped} {second}");
        }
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
        met: false,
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
                shown.refuses_sequence(query(id).ids.iter(), false, NamesIn::default());
            }
        }
        assert_eq!(
            shown.refuses_find(FindOf::Reports, NamesIn::default()),
            wanted,
            "{first:?} {second:?}"
        );
        let kept = shown.noted().named.first.len();
        let named = |(of, id): (char, &str)| usize::from(of == 'q' && id.contains("KCNA"));
        let named = named(first) + named(second);
        assert!(kept <= 2 - named, "{first:?} {second:?}: {kept}");
    }
}
