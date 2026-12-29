use super::*;
use crate::report::serial::asn_input::Names;
use crate::report::serial::asn_types::table::{member, named};
use crate::report::serial::asn_types::{read_document, Value};

fn id(text: &str) -> ParsedSeqId {
    let flags = crate::seqid::accguide::parse_flags::ANY_RAW;
    crate::seqid::parse::seq_id_from_text(text.as_bytes(), flags, &mut |_| {}).unwrap()
}

/// A Bioseq-set of proteins, each of the ids given in ASN.1 text and of letters of its own.
fn bioseq_set(ids: &[&str]) -> Value {
    let seqs: Vec<String> = (ids.iter().enumerate())
        .map(|(at, ids)| {
            let letters = format!("MK{}", "V".repeat(at + 1));
            format!(
                "seq {{ id {{ {ids} }}, inst {{ repr raw, mol aa, length {}, seq-data ncbieaa \
                 \"{letters}\" }} }}",
                letters.len()
            )
        })
        .collect();
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    value.unwrap()
}

fn bioseqs(set: &Value) -> Vec<Bioseq<'_>> {
    let set = V::new(named::BIOSEQ_SET, set);
    let seqs = set.field(member::bioseq_set::SEQ_SET);
    seqs.items()
        .map(|entry| Bioseq::of(entry.choice().1))
        .collect()
}

const GB_1: &str = "genbank { accession \"AB000001\", version 1 }";
const GB_2: &str = "genbank { accession \"AB000001\", version 2 }";
const NAMED: &str = "genbank { name \"NAMEX\", accession \"AB000001\", version 1 }";
const NAME: &str = "genbank { name \"NAMEX\" }";
const REF: &str = "other { accession \"XP_000002\", version 1 }";

// Line RG-F3 item WKF-L3: the order of the lookups is asked for only where one id can match two
// Bioseqs that are not equal.
#[test]
fn ids_meet_where_one_id_can_match_two_unequal_bioseqs() {
    let meet = |ids: &[&str], asked: &[ParsedSeqId]| {
        let set = bioseq_set(ids);
        ids_meet(&bioseqs(&set), asked.iter())
    };
    assert!(!meet(&[GB_1, REF], &[]));
    assert!(!meet(&[GB_1], &[]));
    assert!(meet(&[GB_1, REF, GB_1], &[]));
    // Two versions of one accession, an accession with a name and without, a name alone.
    assert!(meet(&[GB_1, GB_2], &[]));
    assert!(meet(&[GB_1, NAMED], &[]));
    assert!(meet(&[NAME, REF], &[]));
    // An id with an accession and a name can match a Bioseq by each.
    let named = [id("gb|XY000009.1|NAMEX")];
    assert!(meet(&[NAMED, REF], &named));
    assert!(!meet(&[GB_1, REF], &named));
    // Equal Bioseqs are one.
    let set = bioseq_set(&[GB_1, REF]);
    let one = bioseqs(&set)[0];
    assert!(!ids_meet(&[one, one], std::iter::empty()));
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:3552-3572
#[test]
fn a_date_matters_where_another_bioseq_holds_the_chain() {
    let dated = "pdb { mol \"1ABC\", chain 65, rel str \"y\" }";
    let mix = |ids: &[&str]| dates_mix(bioseqs(&bioseq_set(ids)).into_iter());
    assert!(!mix(&[dated, REF]));
    assert!(!mix(&["pdb { mol \"1ABC\", chain 65 }", REF]));
    assert!(mix(&[dated, "pdb { mol \"1ABC\", chain 65 }"]));
    assert!(!mix(&[dated, "pdb { mol \"1ABC\", chain 66 }"]));
}

// Line RG-F3 item WKF-L3 (rows `scope_*`): a handle keeps what it found; a new one asks the
// Bioseqs found before, then all; the prefetch asks all.
#[test]
fn a_lookup_asks_the_bioseqs_found_before_first() {
    let set = bioseq_set(&[GB_1, &format!("{NAMED}, {REF}"), REF]);
    let subjects = bioseqs(&set);
    let request = Request {
        subjects: &subjects,
        queries_answer: &|_, _| false,
    };
    let ids = || subjects.iter().map(|bioseq| bioseq.ids());
    let first = || RecordPlaces::of_request(std::iter::empty(), ids());
    let (gb, named, xp) = (
        id("gb|AB000001.1|"),
        id("gb|AB000001.1|NAMEX"),
        id("ref|XP_000002.1|"),
    );
    // The first added that holds the id.
    let mut scope = SubjectScope::new(&subjects, Some(first()), None);
    assert_eq!(scope.finds(&subjects, &gb), Some(Finds::One(0)));
    assert!(scope.look(&request, &xp, false));
    assert_eq!(scope.finds(&subjects, &xp), Some(Finds::One(1)));
    // Bioseq 1 was found: it answers `gb|AB000001.1|` by its other id, but not in the prefetch.
    assert_eq!(scope.finds(&subjects, &gb), Some(Finds::One(1)));
    assert!(scope.look(&request, &gb, true));
    assert_eq!(scope.finds(&subjects, &gb), Some(Finds::One(0)));
    assert_eq!(scope.finds(&subjects, &named), Some(Finds::One(1)));
    assert_eq!(scope.finds(&subjects, &id("gb|AB000009.1|")), None);
    // In a later object two unequal holders of one id are a pick by memory addresses, until one of
    // them alone was found.
    let mut later = SubjectScope::new(&subjects, None, None);
    assert_eq!(later.finds(&subjects, &xp), Some(Finds::Several));
    assert!(later.look(&request, &named, false));
    assert_eq!(later.finds(&subjects, &xp), Some(Finds::One(1)));
}
