use super::super::tabular::scope_index;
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
/// Every Bioseq as a member of the scope.
fn all(subjects: &[Bioseq<'_>]) -> Vec<usize> {
    (0..subjects.len()).collect()
}

const NAME: &str = "genbank { name \"NAMEX\" }";
const CHAIN_A: &str = "pdb { mol \"1ABC\", chain 65 }";
const CHAIN_B: &str = "pdb { mol \"1ABC\", chain 66 }";
const REF: &str = "other { accession \"XP_000002\", version 1 }";

// Line RG-F3 item WKF-L3: the order of the lookups is asked for only where one id can match two
// Bioseqs that are not equal.
#[test]
fn ids_meet_where_one_id_can_match_two_unequal_bioseqs() {
    let meet_asked = |ids: &[&str], names_asked: bool| {
        let set = bioseq_set(ids);
        let bioseqs = bioseqs(&set);
        ids_meet(&bioseqs, &scope_index(&bioseqs), || names_asked).is_some()
    };
    let meet = |ids: &[&str]| meet_asked(ids, false);
    assert!(!meet(&[GB_1, REF]));
    assert!(!meet(&[GB_1]));
    assert!(meet(&[GB_1, REF, GB_1]));
    // Two versions of one accession, one of them none, an accession with a name and without, a
    // name alone.
    assert!(meet(&[GB_1, GB_2]));
    assert!(meet(&[REF, GB_1, "embl { accession \"AB000001\" }"]));
    assert!(meet(&[GB_1, NAMED]));
    assert!(meet(&[NAME, REF]));
    assert!(!meet(&[NAMED, REF]));
    // A UniProt sequence and its isoform: only the name alone finds both.
    let isoforms =
        ["", "-2"].map(|of| format!("swissprot {{ name \"NAMEX\", accession \"P12345{of}\" }}"));
    let isoforms = isoforms.each_ref().map(String::as_str);
    assert!(!meet(&isoforms));
    assert!(meet_asked(&isoforms, true));
    // Also names of two kinds of release.
    let named = "other { name \"NAMEX\", accession \"XP_000001\" }";
    assert!(meet_asked(&[isoforms[0], named], true));
    assert!(!meet_asked(&[NAMED, REF], true));
    // The chains of one PDB molecule are apart.
    assert!(!meet(&[CHAIN_A, CHAIN_B, REF]));
    assert!(meet(&[CHAIN_A, CHAIN_B, CHAIN_B]));
    // A release date makes another handle, but not another match.
    assert!(meet(&[
        CHAIN_A,
        REF,
        "pdb { mol \"1ABC\", chain 65, rel str \"y\" }"
    ]));
    // NCBI has one handle for a molecule in either case.
    assert!(meet(&[CHAIN_A, CHAIN_B, "pdb { mol \"1abc\", chain 65 }"]));
    // Equal Bioseqs are one.
    let set = bioseq_set(&[GB_1, REF]);
    let one = bioseqs(&set)[0];
    assert_eq!(
        ids_meet(&[one, one], &scope_index(&[one, one]), || true),
        None
    );
    // Only the Bioseqs that meet are of the scope.
    let set = bioseq_set(&[REF, GB_1, CHAIN_A, GB_2]);
    let some = bioseqs(&set);
    assert_eq!(
        ids_meet(&some, &scope_index(&some), || true),
        Some(vec![1, 3])
    );
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:3552-3572
#[test]
fn a_date_matters_where_another_bioseq_holds_the_chain() {
    let dated = "pdb { mol \"1ABC\", chain 65, rel str \"y\" }";
    let mix = |ids: &[&str]| dates_mix(bioseqs(&bioseq_set(ids)).into_iter());
    assert!(!mix(&[dated, REF]));
    assert!(!mix(&[CHAIN_A, REF]));
    assert!(mix(&[dated, CHAIN_A]));
    assert!(!mix(&[dated, dated]));
    assert!(!mix(&[dated, CHAIN_B]));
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
        others_answer: &|_, _| None,
    };
    let (gb, named, xp) = (
        id("gb|AB000001.1|"),
        id("gb|AB000001.1|NAMEX"),
        id("ref|XP_000002.1|"),
    );
    // The first added that holds the id.
    let mut scope = SubjectScope::new(&subjects, all(&subjects), true, None);
    assert_eq!(scope.finds(&subjects, &gb), Some(Finds::One(0)));
    assert!(scope.look(&request, &xp, Read::Handle).is_some());
    assert_eq!(scope.finds(&subjects, &xp), Some(Finds::One(1)));
    // Bioseq 1 was found: it answers `gb|AB000001.1|` by its other id, but not in the prefetch.
    assert_eq!(scope.finds(&subjects, &gb), Some(Finds::One(1)));
    assert!(scope.look(&request, &gb, Read::Prefetch).is_some());
    assert_eq!(scope.finds(&subjects, &gb), Some(Finds::One(0)));
    assert_eq!(scope.finds(&subjects, &named), Some(Finds::One(1)));
    assert_eq!(scope.finds(&subjects, &id("gb|AB000009.1|")), None);
    // In a later object two unequal holders of one id are a pick by memory addresses, until one of
    // them alone was found.
    let mut later = SubjectScope::new(&subjects, all(&subjects), false, None);
    assert_eq!(later.finds(&subjects, &xp), Some(Finds::Several));
    assert!(later.look(&request, &named, Read::Handle).is_some());
    assert_eq!(later.finds(&subjects, &xp), Some(Finds::One(1)));
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2935-2969
// Row `scope_slen_6p`: a length is asked of all Bioseqs, whatever was found before, and the scope
// keeps nothing of it; a handle's Bioseq gives its own.
#[test]
fn a_length_read_asks_all_and_binds_nothing() {
    let set = bioseq_set(&[GB_1, &format!("{NAMED}, {REF}")]);
    let subjects = bioseqs(&set);
    let request = Request {
        subjects: &subjects,
        queries_answer: &|_, _| false,
        others_answer: &|_, _| None,
    };
    let mut scope = SubjectScope::new(&subjects, all(&subjects), true, None);
    let (gb, xp) = (id("gb|AB000001.1|"), id("ref|XP_000002.1|"));
    let one = |at| Some(Some(Finds::One(at)));
    assert_eq!(scope.look(&request, &xp, Read::Handle), one(1));
    assert_eq!(scope.look(&request, &gb, Read::Length(1)), one(0));
    assert_eq!(scope.look(&request, &gb, Read::Handle), one(1));
    assert_eq!(scope.look(&request, &gb, Read::Length(1)), one(1));
    // Nor does it keep a handle: an unpacked accession of a tree keeps `pir|AB12|` from the names
    // of that tree, which one lookup of a Bioseq brings and a length does not.
    let set = bioseq_set(&["genbank { name \"AB12\" }", "pir { accession \"AB12\" }"]);
    let subjects = bioseqs(&set);
    let request = Request {
        subjects: &subjects,
        queries_answer: &|_, _| false,
        others_answer: &|_, _| None,
    };
    let (gb, named, pir) = (id("gb||AB12"), id("gb|AB000004|AB12"), id("pir|AB12|"));
    for (read, found) in [(Read::Length(1), 0), (Read::Handle, 1)] {
        let kept = UnpackedAccessions::in_trees(u32::MAX, []);
        let mut scope = SubjectScope::new(&subjects, all(&subjects), false, Some(kept));
        assert_eq!(scope.look(&request, &gb, Read::Handle), one(0));
        assert_eq!(scope.look(&request, &named, read), one(0));
        assert_eq!(scope.look(&request, &pir, Read::Handle), one(found));
    }
}

// Rows `scope_unread_6` and `scope_later_tie_6`: a pick among several that no row shows is no
// refusal; equal Bioseqs are one.
#[test]
fn a_pick_that_no_row_shows_is_any_holder() {
    let set = bioseq_set(&[REF, GB_1, &format!("{GB_1}, {CHAIN_A}")]);
    let subjects = bioseqs(&set);
    let gb = id("gb|AB000001.1|");
    let mut later = SubjectScope::new(&subjects, all(&subjects), false, None);
    assert_eq!(later.finds(&subjects, &gb), Some(Finds::Several));
    later.pick_shows = false;
    assert_eq!(later.finds(&subjects, &gb), Some(Finds::One(1)));
    let copies = [subjects[0], subjects[1], subjects[1]];
    let later = SubjectScope::new(&copies, all(&copies), false, None);
    assert_eq!(later.finds(&copies, &gb), Some(Finds::One(1)));
}

// Review 7 of #2507 (NCBI BLAST+ 2.17.0, 2026-12-30): `number` and `app-number` of one patent are two
// handles that do not match, but one key of the report's index, whose find is then no find.
#[test]
fn a_bioseq_of_the_scope_is_none_of_the_others() {
    let set = bioseq_set(&[GB_1, REF, GB_2]);
    let subjects = bioseqs(&set);
    let scope = SubjectScope::new(&subjects, vec![0, 2], true, None);
    assert_eq!(scope.of_others(Some(Finds::One(2))), None);
    assert_eq!(scope.of_others(Some(Finds::One(1))), Some(Finds::One(1)));
    assert_eq!(scope.of_others(Some(Finds::Several)), Some(Finds::Several));
    assert_eq!(scope.of_others(None), None);
}

// Archive `p1b` of review 2 of #2507 (NCBI BLAST+ 2.17.0, 2026-12-29): the prefetch's pick among
// several is found, so a later lookup that can find it too depends on the pick.
#[test]
fn a_lookup_after_a_pick_by_address_depends_on_it() {
    let set = bioseq_set(&[GB_1, &format!("{GB_1}, {REF}"), NAMED]);
    let subjects = bioseqs(&set);
    let request = Request {
        subjects: &subjects,
        queries_answer: &|_, _| false,
        others_answer: &|_, _| None,
    };
    let mut later = SubjectScope::new(&subjects, all(&subjects), false, None);
    let several = Some(Some(Finds::Several));
    let gb = id("gb|AB000001.1|");
    assert_eq!(later.look(&request, &gb, Read::Prefetch), several);
    // `NAMED` is found by its own handle among all, but a picked Bioseq that it matches comes first.
    let named = id("gb|AB000001.1|NAMEX");
    assert_eq!(later.look(&request, &named, Read::Handle), several);
    // Only Bioseq 1 holds this id, picked or not.
    let xp = id("ref|XP_000002.1|");
    assert_eq!(
        later.look(&request, &xp, Read::Handle),
        Some(Some(Finds::One(1)))
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-908
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:86-130
// A row of `nident` alone whose Seq-align counts no identity, which NCBI reads no sequence for:
// LOSAT looks both rows up to count them, and a subject that no Bioseq holds leaves the row the
// Seq-align's count and the reads of the rows after it. Where NCBI reads the sequences (a count
// above 0, or another field of the alignment) that lookup throws and the object ends.
#[test]
fn a_row_counted_again_ends_no_report_where_its_subject_is_not_found() {
    use crate::blastinput::app::FormatChoice;
    let row = |num_ident: u32| {
        let text = format!(
            "Seq-align ::= {{ type partial, dim 2, score {{ {{ id str \"num_ident\", value int \
             {num_ident} }} }}, segs denseg {{ dim 2, numseg 1, ids {{ local str \"q1\", local \
             str \"s1\" }}, starts {{ 0, 10 }}, lens {{ 5 }} }} }}"
        );
        let (value, posts) = read_document(text.as_bytes(), named::SEQ_ALIGN, Names::TEST);
        assert!(posts.is_empty(), "{posts:?}");
        value.unwrap()
    };
    let walk = |fields: &str, num_ident: u32, subject_found: bool| {
        let choice = FormatChoice {
            number: 6,
            spec: fields.as_bytes().to_vec(),
            delimiter: Vec::new(),
        };
        let spec = TabularSpec::of_formatter(&choice).expect("a tabular format");
        let rows = RowLookups {
            spec: &spec,
            blastn: false,
            ungapped: false,
        };
        let value = row(num_ident);
        let mut found = vec![true, subject_found].into_iter();
        let aligns = [V::new(named::SEQ_ALIGN, &value)];
        let goes_on = iter_set(&aligns, false).all(|align| {
            rows.walk(&align, |_, read| {
                assert!(read == Read::Handle);
                found.next().expect("a lookup of each row")
            })
        });
        (goes_on, found.len())
    };
    // Whether the report goes on, and the lookups left of the two.
    assert_eq!(walk("nident", 0, true), (true, 0));
    assert_eq!(walk("nident", 0, false), (true, 0));
    assert_eq!(walk("nident", 4, false), (false, 0));
    assert_eq!(walk("nident length", 0, false), (false, 0));
}
