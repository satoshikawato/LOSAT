use super::*;

fn line(texts: &[&str]) -> BlastDefline {
    use crate::seqid::accguide::parse_flags;
    use crate::seqid::parse::seq_id_from_text;
    BlastDefline {
        ids: texts
            .iter()
            .map(|text| {
                seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {})
                    .expect("a Seq-id")
            })
            .collect(),
        ..BlastDefline::default()
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4601-4664
/// A string names a line by its GI (0 for none) or its best id's label with the version (a
/// `general` id's tag); an empty list shows every line.
#[test]
fn a_list_shows_the_lines_it_names() {
    let acc = line(&["ref|NP_000101.1|"]);
    let gi = line(&["gi|42", "ref|NP_000102.1|"]);
    let gnl = line(&["gnl|BL_ORD_ID|7"]);
    let cases: [(&[&str], &BlastDefline, Option<bool>); 13] = [
        (&[], &acc, Some(true)),
        (&["seqid:NP_000101.1"], &acc, Some(true)),
        (&["seqid:NP_000101"], &acc, Some(false)),
        (&["seqid:XP_000999.1"], &acc, Some(false)),
        (
            &["seqid:XP_000999.1", "seqid:NP_000101.1"],
            &acc,
            Some(true),
        ),
        (&["gi:42"], &gi, Some(true)),
        (&["seqid:NP_000102.1"], &gi, Some(true)),
        (&["gi:43"], &gi, Some(false)),
        (&["gi:0"], &acc, Some(true)),
        (&["seqid:7"], &gnl, Some(true)),
        (&["seqid:BL_ORD_ID:7"], &gnl, Some(false)),
        (&["gi:+42"], &gi, Some(true)),
        (&["gi:gi:42"], &gi, Some(true)),
    ];
    for (list, line, expected) in cases {
        assert_eq!(shows(list, line), expected, "{list:?}");
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4601-4664
/// A doubled prefix is removed whole; a word without a prefix names nothing; a string that is
/// no GI throws only where no string before it names the line.
#[test]
fn an_odd_string_names_nothing_or_throws() {
    let acc = line(&["ref|NP_000101.1|"]);
    let own = "seqid:NP_000101.1";
    assert_eq!(shows(&["seqid:seqid:NP_000101.1"], &acc), Some(true));
    for odd in ["other", "0", "", " 42"] {
        assert_eq!(shows(&[odd], &acc), Some(false), "{odd}");
        assert_eq!(shows(&[odd, own], &acc), Some(true), "{odd}");
        assert!(converts(&[odd, own]), "{odd}");
    }
    for odd in ["42", "gi:", "gi:4x"] {
        assert_eq!(shows(&[odd, own], &acc), None, "{odd}");
        assert_eq!(shows(&[own, odd], &acc), Some(true), "{odd}");
        assert!(!converts(&[own, odd]), "{odd}");
    }
}
