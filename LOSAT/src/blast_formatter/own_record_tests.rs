use super::*;
use crate::report::serial::asn_input::Names;
use crate::report::serial::asn_types::table::{member, named};
use crate::report::serial::asn_types::{read_document, Value};

fn read(text: &str, root: u16) -> Value {
    let (value, posts) = read_document(text.as_bytes(), root, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    value.unwrap()
}

fn set(seqs: &[(&str, &str)]) -> Value {
    let seq = |&(id, letters): &(&str, &str)| {
        format!(
            "seq {{ id {{ {id} }}, inst {{ repr raw, mol aa, length {}, seq-data ncbieaa \
             \"{letters}\" }} }}",
            letters.len()
        )
    };
    let seqs: Vec<String> = seqs.iter().map(seq).collect();
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    read(&text, named::BIOSEQ_SET)
}

fn bioseqs(value: &Value) -> Vec<Bioseq<'_>> {
    V::new(named::BIOSEQ_SET, value)
        .field(member::bioseq_set::SEQ_SET)
        .items()
        .map(|entry| Bioseq::of(entry.choice().1))
        .collect()
}

const A1: &str = "genbank { accession \"ABC12345\", version 1 }";
const A2: &str = "genbank { accession \"ABC12345\", version 2 }";
const A: &str = "genbank { accession \"ABC12345\" }";
const B: &str = "local str \"b\"";
const C: &str = "local str \"c\"";

/// The records of the queries `queries` and the subjects `subjects`, asked for the first id of each
/// record of `asked`: the record found, or `Err` where refused.
fn asked(
    queries: &[(&str, &str)],
    subjects: &[(&str, &str)],
    first_object: bool,
    ids: &[&str],
) -> Vec<Result<Option<Own>, String>> {
    let (queries, subjects) = (set(queries), set(subjects));
    let ids: Vec<(&str, &str)> = ids.iter().map(|&id| (id, "M")).collect();
    let ids = set(&ids);
    let queries = bioseqs(&queries).into_iter().map(Some).collect();
    let records = OwnRecords::new(queries, bioseqs(&subjects), first_object);
    let ask = |bioseq: Bioseq<'_>| {
        let id = bioseq.ids().next().unwrap();
        let found = records.subject(id).map_err(|error| error.to_string());
        let holds = records.holds(id).map_err(|error| error.to_string());
        if let Ok(found) = &found {
            assert_eq!(holds, Ok(found.is_some()));
        }
        found
    };
    bioseqs(&ids).into_iter().map(ask).collect()
}

#[test]
fn a_hit_takes_the_record_of_exactly_its_id() {
    let subjects = [(A1, "MK"), (A2, "MKV"), (B, "MKVL")];
    let found = asked(&[], &subjects, true, &[A2, A1, B, C, A]);
    assert_eq!(found[0], Ok(Some(Own::Subject(1))));
    assert_eq!(found[1], Ok(Some(Own::Subject(0))));
    assert_eq!(found[2], Ok(Some(Own::Subject(2))));
    assert_eq!(found[3], Ok(None));
    let refused = found[4].as_ref().unwrap_err();
    assert!(refused.contains("does not hold the sequence of gb|ABC12345| that was aligned"));
}

#[test]
fn equal_records_are_one_and_of_unlike_ones_the_first_object_takes_the_first() {
    let equal = [(C, "MK"), (B, "MKV"), (B, "MKV")];
    for first_object in [true, false] {
        let found = asked(&[], &equal, first_object, &[B]);
        assert_eq!(found, [Ok(Some(Own::Subject(1)))]);
    }
    let unlike = [(B, "MK"), (B, "MKV"), (B, "MK")];
    assert_eq!(asked(&[], &unlike, true, &[B]), [Ok(Some(Own::Subject(0)))]);
    assert!(asked(&[], &unlike, false, &[B])[0].is_err());
}

#[test]
fn a_subject_record_equal_to_a_query_of_its_id_is_that_query() {
    let queries = [(C, "MKVL"), (B, "MK"), (B, "MKV"), (A1, "MKVLA")];
    let subjects = [(B, "MKV"), (C, "MKV")];
    let found = asked(&queries, &subjects, true, &[B, C, A1]);
    assert_eq!(found[0], Ok(Some(Own::Query(2))));
    assert_eq!(found[1], Ok(Some(Own::Subject(1))));
    assert_eq!(found[2], Ok(Some(Own::Query(3))));
    assert!(asked(&queries, &subjects, true, &[A])[0].is_err());
}

#[test]
fn the_count_takes_ambiguous_letters_either_way() {
    let align = "Seq-align ::= { type partial, dim 2, segs denseg { dim 2, numseg 2, ids { local \
                 str \"q\", local str \"s\" }, starts { 0, 1, 3, -1 }, lens { 3, 1 } } }";
    let align = read(align, named::SEQ_ALIGN);
    let aligns = [V::new(named::SEQ_ALIGN, &align)];
    let align = iter_set(&aligns, false).next().unwrap();
    let codes = GeneticCodes::new(1, 0);
    let count = |query: &str, subject: &str| {
        let value = set(&[(B, query), (C, subject)]);
        let records = bioseqs(&value);
        identical(&align, [records[0], records[1]], &mut [None, None], &codes)
    };
    assert_eq!(count("MKVL", "AMKV"), Some((3, 3)));
    assert_eq!(count("MKVL", "AMWX"), Some((1, 2)));
    assert_eq!(count("UKVL", "ACKV"), Some((2, 3)));
    // A record that is shorter than the alignment is not the aligned one.
    assert!(count("MKVL", "AM").is_none_or(|(_, high)| high < 3));
}

#[test]
fn ids_that_match_are_one_hit_where_they_name_one_record() {
    let align = |subject: &str| {
        let text = format!(
            "Seq-align ::= {{ type partial, dim 2, segs denseg {{ dim 2, numseg 1, ids {{ {B}, \
             {subject} }}, starts {{ 0, 0 }}, lens {{ 2 }} }} }}"
        );
        read(&text, named::SEQ_ALIGN)
    };
    let aligns = [align(A), align(A1)];
    let aligns: Vec<V<'_>> = (aligns.iter())
        .map(|align| V::new(named::SEQ_ALIGN, align))
        .collect();
    let ids: Vec<&ParsedSeqId> = iter_set(&aligns, false)
        .map(|align| align.seq_id(1).unwrap())
        .collect();
    let one_hit = |subjects: &[(&str, &str)]| {
        let (queries, subjects) = (set(&[(B, "MK")]), set(subjects));
        let queries = bioseqs(&queries).into_iter().map(Some).collect();
        let records = OwnRecords::new(queries, bioseqs(&subjects), true);
        let hit_ids = HitIds::of(&records, &aligns);
        let same = hit_ids.same(ids[0], ids[1]);
        assert_eq!(hit_ids.same(ids[1], ids[0]), same);
        // The ids are held only where they do not tell.
        assert_eq!(hit_ids.tell(), same);
        same
    };
    let both = &format!("{A}, {A1}");
    assert!(!one_hit(&[(A, "MK"), (A1, "MKV")]));
    assert!(!one_hit(&[(A, "MK"), (A1, "MK")]));
    assert!(one_hit(&[(both, "MK")]));
    assert!(one_hit(&[(both, "MK"), (both, "MK")]));
    // With a database no record is held here: the ids tell.
    assert!(HitIds::default().same(ids[0], ids[1]));
}
