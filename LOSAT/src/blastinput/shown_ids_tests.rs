use super::*;

fn query(text: &str) -> BelievedIds {
    let ids = crate::seqid::parse::parse_ids(text.as_bytes(), 0, &mut |_| {}).unwrap();
    BelievedIds::new(
        ids.into_iter().flatten().collect(),
        crate::report::archive::bioseq::SeqLocStrand::Unknown,
    )
}

/// Notes the query of the ids `ids`, with the scope's keys of its ids.
fn note(shown: &ShownIds, ids: &str, read: ReadAs) {
    let query = query(ids);
    let own: Vec<OwnKeys> = query.ids.iter().map(OwnKeys::of).collect();
    let keys: Vec<u64> = own.iter().flat_map(OwnKeys::keys).copied().collect();
    let item = shown.listed();
    let mut notes = shown.of_queries();
    notes.note_spellings(&query, read.repeats, &keys);
    notes.note(item, &query, read, &keys);
}

/// Whether a run with a find is refused beside the queries `queries` (ids, in the order read; after
/// a `-` skipped by the range; `=`: a repeat of an earlier query) and, before them, the sequences or
/// records `sequences`.
fn refused(sequences: &str, queries: &str) -> bool {
    let shown = ShownIds::default();
    for sequence in sequences.split_whitespace() {
        assert!(!shown.refuses_sequence(query(sequence).ids.iter(), false));
    }
    for text in queries.split_whitespace() {
        let id = text.trim_start_matches(['-', '=']);
        let read = ReadAs {
            contents: 0,
            searched: !text.starts_with('-'),
            repeats: text.starts_with('='),
        };
        note(&shown, id, read);
    }
    // Without a find no batch is refused.
    assert!(shown.refused_at_batch().is_none());
    let refused = shown.refuses_find(RefusedFormats::Every);
    assert_eq!(shown.refused_at_batch().is_some(), refused);
    refused
}

// Line RG-XT item qloc-ownid, reviews PN5 (D1) and PPOX (T): NCBI BLAST+ 2.17.0 holds two queries of
// one accession and version in two handles beside each other, and writes the type, or the name's
// letters, that a handle was first read with (probes `fz/c.plan` of h/lead148/PPOX and `q1.py` of
// h/lead148/PN5).
#[test]
fn a_find_is_refused_beside_ids_that_ncbi_shows_otherwise() {
    for (sequences, queries, wanted) in [
        ("", "gb|KCW91010.1| =gb|KCW91010.1|", false),
        ("", "gb|KCW91010.1|KCNA =gb|KCW91010.1|", true),
        ("", "gb|KCW91010.1|KCNA =gb|KCW91010.1|KCNB", true),
        ("", "ref|KCW91010.1| =gb|KCW91010.1|", true),
        ("", "pir|KCPIR7| =pir|KCPIR7|NAME", true),
        // Another version, or a name and an accession: queries of their own.
        ("", "gb|KCW91010.1|KCNA gb|KCW91010.2|", false),
        // A record that the range skips is shown nowhere, but a query searched in its letters is.
        ("", "gb|KCW91010.1|KCNA -gb|KCW91010.1|", false),
        ("", "-gb|KCW91010.1|KCNA =gb|KCW91010.1|", true),
        // NCBI's messages show the best id of the query's own record.
        ("", "gi|91014|lcl|kcd8 =lcl|kcd8", true),
        ("", "lcl|kcd8 =lcl|KCD8", true),
        ("", "lcl|kcd8 =lcl|kcd8", false),
        // One type for the accessions of a prefix, digit count and version.
        ("", "gb|KCW91010.1| emb|KCW91011.1|", true),
        ("", "gb|KCW91010.1| emb|KCW91011.2|", false),
        ("", "gb|KCW91010.1| emb|CAA00030.1|", false),
        ("gb|KCW91010.1|", "emb|KCW91010.1|", true),
        ("gb|KCW91010.1|", "gb|kcw91010.1|", false),
        ("gb|KCW91010.1|KCNA", "gb|KCW91010.1|kcna", true),
        ("gb|KCW91010.1|KCNA", "emb|KCW91010.1|", false),
        ("gb|KCW91010.1|KCNA", "emb|KCW91010.1|kcna", false),
        ("gb|KCW91010.1|KCNA", "gb|KCW91011.1|kcna", false),
        ("gb||KCNA", "emb||kcna", false),
        ("gb||KCNA gb||KCNB gb||KCNA", "gb||kcnb", true),
        ("pat|US|5|1", "pat|us|5|1", true),
        ("lcl|a", "lcl|A", false),
        // An id that the earlier query does not have.
        ("", "gb|KCW91010.1| =gi|77|gb|KCW91010.1|", true),
    ] {
        assert_eq!(
            refused(sequences, queries),
            wanted,
            "{sequences}; {queries}"
        );
    }
}

// A run notes its `-subject` records after the queries of its first batch (`SubjectFinds::resolve`), though
// NCBI reads them first (NCBI BLAST+ 2.17.0, blastp -outfmt 6, cells of `rvi2.py` of h/lead156/RVI).
#[test]
fn a_record_noted_after_the_queries_shows_in_the_letters_of_the_first() {
    for (record, queries, wanted) in [
        // (Refused in every format, in the description lines.)
        ("gb||NAM5", "gb||NAM5 =gb||nam5", (true, false)),
        (
            "gb||NAM5",
            "gb||NAM5 =gb||nam5 =gb||NAM5 =gb||Nam5",
            (true, false),
        ),
        ("gb||NAM5", "gb||NAM5", (false, false)),
        ("gb||nam5", "gb||nam5 =gb||nam5", (false, false)),
        ("gb||nam5", "gb||NAM5 =gb||nam5", (true, true)),
        ("gb||NAM5", "gb||nam5", (true, true)),
    ] {
        let refused = |of| {
            let shown = ShownIds::default();
            for text in queries.split_whitespace() {
                let repeats = text.starts_with('=');
                let read = ReadAs {
                    contents: 1,
                    searched: true,
                    repeats,
                };
                note(&shown, text.trim_start_matches('='), read);
            }
            shown.note_record(&query(record).ids);
            shown.refuses_find(of)
        };
        let refused = (
            refused(RefusedFormats::Every),
            refused(RefusedFormats::Lines),
        );
        assert_eq!(refused, wanted, "{queries}; {record}");
    }
}

// The find may come first: the batch or the sequence that brings the id is refused then.
#[test]
fn an_id_after_the_find_is_refused_where_it_comes() {
    let read = ReadAs {
        contents: 0,
        searched: true,
        repeats: false,
    };
    let shown = ShownIds::default();
    note(&shown, "gb|KCW91010.1|KCNA", read);
    assert!(!shown.refuses_find(RefusedFormats::Every));
    // One batch's scope ends with it: the accession's other handle is no repeat there.
    shown.end_scope();
    note(&shown, "gb|KCW91010.1|", read);
    assert!(shown.refused_at_batch().is_none());
    assert!(shown.refuses_sequence(query("emb|KCW91012.1|").ids.iter(), false));
    assert!(shown.refused_at_batch().is_some());

    // A sequence that NCBI shows for a query that it dropped.
    let shown = ShownIds::default();
    assert!(!shown.refuses_find(RefusedFormats::Every));
    assert!(!shown.refuses_sequence(query("lcl|a").ids.iter(), false));
    assert!(shown.refuses_sequence(query("lcl|b").ids.iter(), true));
}

// A find that every format but the `-subject` archive writes refuses the archive at no later batch: it
// shows the record as itself. One that the archive writes too, before or after, does.
#[test]
fn a_find_that_the_archive_does_not_write_does_not_refuse_it() {
    use RefusedFormats::{ButArchive, Every, Lines};
    for (finds, wanted) in [
        (&[ButArchive][..], ButArchive),
        (&[Lines, ButArchive], ButArchive),
        (&[Every, ButArchive], Every),
        (&[ButArchive, Every], Every),
    ] {
        let shown = ShownIds::default();
        for &find in finds {
            assert!(!shown.refuses_find(find));
        }
        assert_eq!(shown.refused_at_batch(), None);
        for (id, repeats) in [("gb|KCW91010.1|KCNA", false), ("gb|KCW91010.1|", true)] {
            let read = ReadAs {
                contents: 0,
                searched: true,
                repeats,
            };
            note(&shown, id, read);
        }
        assert_eq!(shown.refused_at_batch(), Some(wanted), "{finds:?}");
    }
}

// What one batch's scope met is kept for a find of a later batch.
#[test]
fn an_id_that_a_batch_shows_otherwise_is_refused_at_a_later_batchs_find() {
    for (second, wanted) in [("gb|KCW91010.1|", true), ("gb|KCW91010.1|KCNA", false)] {
        let shown = ShownIds::default();
        for (id, repeats) in [("gb|KCW91010.1|KCNA", false), (second, true)] {
            let read = ReadAs {
                contents: 0,
                searched: true,
                repeats,
            };
            note(&shown, id, read);
        }
        shown.end_scope();
        assert!(shown.refused_at_batch().is_none(), "{second}");
        assert_eq!(
            shown.refuses_find(RefusedFormats::Every),
            wanted,
            "{second}"
        );
    }
}

// A find of the description lines alone refuses no other format at a later batch, and theirs only beside an
// id that they show: not beside a type, nor the letters of a name, of an id with an accession, nor beside
// two queries of one title and one sequence.
#[test]
fn a_find_of_the_description_lines_refuses_their_formats_alone() {
    let read = ReadAs {
        contents: 0,
        searched: true,
        repeats: false,
    };
    let repeat = ReadAs {
        repeats: true,
        ..read
    };
    for (of, other) in [
        (RefusedFormats::Lines, false),
        (RefusedFormats::Every, true),
    ] {
        for (first, second, second_read, lines) in [
            ("gb|KCW91010.1|KCNA", "gb|KCW91010.1|", repeat, true),
            ("pat|US|5|1", "pat|us|5|1", read, true),
            ("pat|US|5|1", "pat|us|5|1", repeat, other),
            ("gi|9|lcl|a", "lcl|a", repeat, other),
            ("gb||KCNA", "gb||kcna", read, true),
            ("gb|KCW91010.1|", "emb|KCW91011.1|", read, other),
            ("gb|KCW91010.1|KCNA", "gb|KCW91010.1|kcna", read, other),
        ] {
            let shown = ShownIds::default();
            assert!(!shown.refuses_find(of));
            note(&shown, first, read);
            note(&shown, second, second_read);
            assert_eq!(shown.refused_at_batch().is_some(), lines, "{of:?} {second}");
            assert_eq!(
                shown.refused_at_batch() == Some(RefusedFormats::Every),
                other,
                "{of:?} {second}"
            );
        }
        // The second after a record that the range skips, of the letters `skipped`.
        for (skipped, second, lines) in [
            ("MKV", "MKV", other),
            // NCBI shows a later query of a handle as the first one of it.
            ("MKV", "MKW", other),
            ("MKW", "MKV", true),
        ] {
            let shown = ShownIds::default();
            assert!(!shown.refuses_find(of));
            let searched = false;
            for (id, letters, read) in [
                ("gb|KCW91010.1|KCNA", "MKV", read),
                ("gb|KCW91010.1|", skipped, ReadAs { searched, ..repeat }),
                ("gb|KCW91010.1|", second, repeat),
            ] {
                let contents = contents_of(b"title", letters.as_bytes());
                note(&shown, id, ReadAs { contents, ..read });
            }
            assert_eq!(
                shown.refused_at_batch().is_some(),
                lines,
                "{of:?} {skipped} {second}"
            );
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
                shown.refuses_sequence(query(id).ids.iter(), false);
            }
        }
        assert_eq!(
            shown.refuses_find(RefusedFormats::Every),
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
// another handle has its hash (made here), in any order, nor is one spelling for two: of a name of more than
// 20 letters too, at any length, and of a patent with a document type, whose spelling the 21 bits number.
#[test]
fn two_spellings_of_a_name_are_told_whatever_the_hash() {
    let list = |id: &str, flags: u64, listed: &mut Vec<u64>| {
        let mut id = query(id).ids.swap_remove(0);
        if let (ParsedSeqId::Patent(patent), true) = (&mut id, flags & NamedId::LINES != 0) {
            patent.cit.doc_type = Some(b"A1".to_vec());
        }
        let place = listed.len();
        assert!(NamedId::list(&id, 1, flags, listed));
        // One hash for every handle.
        listed[place] &= NamedId::BELOW_HANDLE;
    };
    let misread = |ids: &[(&str, u64)]| {
        let mut named = NamedIds::default();
        for &(id, flags) in ids {
            list(id, flags, &mut named.unread);
        }
        let misread = named.read().0;
        assert!(named.unread.is_empty());
        misread
    };
    let long = "gb||abcdefghijklmnopqrstu";
    let last = "gb||abcdefghijklmnopqrstU";
    // The letter `other` of `count` is a capital.
    let of_letters = |count: usize, other: usize| -> String {
        let letter = |at| if at == other { 'A' } else { 'a' };
        "gb||".chars().chain((1..=count).map(letter)).collect()
    };
    let (lower, typed) = (NamedId::LOWER, NamedId::LINES);
    let after = NamedId::LOWER | NamedId::AFTER_UPPER;
    for (ids, wanted) in [
        (&[("gb||nam5", lower), ("gb||nam5", lower)][..], false),
        (&[("gb||nam5", lower), ("gb||naM5", lower)], true),
        (&[("gb||nam5", lower), ("gb||NAM5", 0)], true),
        // Another handle of the hash between them, spelled as the first, or first of all.
        (
            &[
                ("gb||nam5", lower),
                ("gb||nax5", lower),
                ("gb||naM5", lower),
            ],
            true,
        ),
        (
            &[
                ("gb||nax5", lower),
                ("gb||nam5", lower),
                ("gb||naM5", lower),
            ],
            true,
        ),
        (&[("gb||nax5", lower), ("gb||nam5", after)], true),
        (&[("pat|US|5|1", 0), ("pat|us|5|1", 0)], true),
        (&[("pat|US|5|1", 0), ("pat|US|5|1", 0)], false),
        (&[(long, lower), (long, lower)], false),
        (&[(long, lower), (last, lower)], true),
        (&[("pat|US|5|1", typed), ("pat|US|5|1", typed)], false),
        (&[("pat|US|5|1", typed), ("pat|us|5|1", typed)], true),
        (&[("pat|US|5|1", typed), ("pat|US|5|1", 0)], true),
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
            let apart = misread(&[(&a, lower), (&b, lower)]);
            assert_eq!(apart, first != second, "{context}");
        }
    }
    // Every two spellings of a name of at most 20 letters differ in the bits, and longer names of one form
    // share a number.
    let mut numbers = LongSpellings::default();
    let mut of = |name: &str| {
        let mut listed = Vec::new();
        list(&format!("gb||{name}"), 0, &mut listed);
        let mut listed = listed.into_iter();
        let named = numbers.next(&mut listed).unwrap();
        assert!(listed.next().is_none());
        named.letters()
    };
    let (upper, mixed) = ("ABCDEFGHIJKLMNOPQRST", "ABCDEFGHIJKLMNOPQRSt");
    assert_eq!((of(upper), of(mixed)), (0, 1 << 19));
    let forms = [
        "locus_tag_number_0000001",
        "locus_tag_number_0000002",
        "Locus_tag_number_0000003",
    ];
    assert_eq!(
        forms.map(&mut of),
        [0, 0, 1].map(|form| NamedId::NUMBERED + form)
    );
    // Past the last number an id that comes twice is not told.
    let untold = u64::from(NamedId::UNTOLD) << NamedId::FLAGS | lower;
    for (times, wanted) in [(1, false), (2, true)] {
        let mut ids = NamedIds {
            unread: vec![untold; times],
            ..Default::default()
        };
        assert_eq!(ids.read().0, wanted);
    }
}
