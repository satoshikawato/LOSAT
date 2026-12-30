use super::super::tabular::{found_alone, scope_index};
use super::*;
use crate::report::serial::asn_input::Names;
use crate::report::serial::asn_types::table::{member, named};
use crate::report::serial::asn_types::{read_document, Value};
use crate::seqid::relation::pdb_kind_bits;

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
    set_of(&seqs)
}

/// A Bioseq-set of the entries `seqs` in ASN.1 text.
fn set_of(seqs: &[String]) -> Value {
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
        ids_meet(&bioseqs, &scope_index(&bioseqs), || names_asked, |_| true).is_some()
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
    // NCBI has one handle for a molecule in either case.
    assert!(meet(&[CHAIN_A, CHAIN_B, "pdb { mol \"1abc\", chain 65 }"]));
    // Equal Bioseqs are one.
    let set = bioseq_set(&[GB_1, REF]);
    let one = bioseqs(&set)[0];
    assert_eq!(
        ids_meet(&[one, one], &scope_index(&[one, one]), || true, |_| true),
        None
    );
    // Only the Bioseqs that meet are of the scope.
    let set = bioseq_set(&[REF, GB_1, CHAIN_A, GB_2]);
    let some = bioseqs(&set);
    assert_eq!(
        ids_meet(&some, &scope_index(&some), || true, |_| true),
        Some(vec![1, 3])
    );
}

/// Ids of every kind of key, several of them alike in one part.
const ANY_IDS: [&str; 36] = [
    "genbank { accession \"AB000001\" }",
    GB_1,
    NAMED,
    NAME,
    "embl { accession \"ab000001\", version 2 }",
    "genbank { name \"NAMEX\", accession \"ABCDE1\" }",
    "genbank { accession \"ABCDE1\", version 1 }",
    "swissprot { accession \"ABCDE1\" }",
    "gpipe { name \"namex\", accession \"ABCDE1\" }",
    "other { name \"NAMEX\", accession \"AB000001\" }",
    "other { name \"NAMEY\", accession \"AB000001\", version 2 }",
    "swissprot { name \"NAMEX\", accession \"P12345\" }",
    "swissprot { name \"NAMEX\", accession \"P12345-2\" }",
    "swissprot { name \"NAMEX\", accession \"P12345\", release \"reviewed\" }",
    "swissprot { name \"NAMEY\", accession \"P12346\", release \"other\" }",
    "pir { accession \"NAMEX\" }",
    "local id 5",
    "local str \"5\"",
    "gi 3",
    "general { db \"DB\", tag id 5 }",
    "general { db \"db\", tag str \"5\" }",
    "patent { seqid 1, cit { country \"US\", id number \"7\" } }",
    "patent { seqid 1, cit { country \"US\", id app-number \"7\" } }",
    CHAIN_A,
    CHAIN_B,
    "pdb { mol \"1abc\", chain 65 }",
    "pdb { mol \"1ABC\", chain-id \"A\" }",
    "patent { seqid 1, cit { country \"us\", id app-number \"7\", doc-type \"A1\" } }",
    "general { db \"DB\", tag id -5 }",
    "general { db \"DB\", tag str \"-5\" }",
    "local id -5",
    "local str \"-5\"",
    "gibbsq 5",
    "gibbmt 5",
    "giim { id 5 }",
    "giim { id 5, db \"x\" }",
];

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1893-1909, 2038-2058, 2722-2766
/// Whether NCBI's `FindMatch` adds the handle of `held` to that of the local or general id `id`: a
/// number and the string of its digits, of a general id only where it is not below 0. The trees of
/// patents, GIs, gibbsq, gibbmt and giim ids match the handle alone.
fn find_match_adds(id: &ParsedSeqId, held: &ParsedSeqId) -> bool {
    use crate::seqid::model::ObjectId;
    let forms = |a: &ObjectId, b: &ObjectId, least: i32| match (a, b) {
        (ObjectId::Id(number), ObjectId::Str(text))
        | (ObjectId::Str(text), ObjectId::Id(number)) => {
            *number >= least && number.to_string().as_bytes() == &text[..]
        }
        _ => false,
    };
    match (id, held) {
        (ParsedSeqId::Local(a), ParsedSeqId::Local(b)) => forms(a, b, i32::MIN),
        (ParsedSeqId::General(a), ParsedSeqId::General(b)) => {
            a.db.eq_ignore_ascii_case(&b.db) && forms(&a.tag, &b.tag, 0)
        }
        _ => false,
    }
}

// Line RG-F3 item WKF-L3: whatever keys the index has for the Bioseqs, those that one id can find
// are all of the scope (the walk over all pairs says the same, `debug_assert` of `ids_meet`).
#[test]
fn no_id_finds_a_bioseq_that_ids_meet_leaves_out() {
    let asked = bioseq_set(&ANY_IDS);
    let asked: Vec<&ParsedSeqId> = (bioseqs(&asked).iter()).flat_map(|b| b.ids()).collect();
    let mut state = 1u32;
    let mut below = |end: usize| {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        (state >> 16) as usize % end
    };
    for _ in 0..3000 {
        let ids: Vec<String> = (0..2 + below(4))
            .map(|_| {
                let ids: Vec<&str> = (0..1 + below(3))
                    .map(|_| ANY_IDS[below(ANY_IDS.len())])
                    .collect();
                ids.join(", ")
            })
            .collect();
        let set = bioseq_set(&ids.iter().map(String::as_str).collect::<Vec<_>>());
        let mut subjects = bioseqs(&set);
        if below(4) == 0 {
            // One equal to the first.
            subjects.push(subjects[0]);
        }
        let value = |at: usize| subjects[at].value().value;
        let index = scope_index(&subjects);
        for &id in &asked {
            let name_alone = id.textseq().is_some_and(|text| text.accession.is_none());
            let met = ids_meet(&subjects, &index, || name_alone, |_| true).unwrap_or_default();
            // NCBI's scope finds an id's own handle and those that its tree matches.
            let handle = |id: &ParsedSeqId| {
                crate::seqid::mask_handle::mask_handle_key(id)
                    .ok()
                    .flatten()
            };
            let finds = |held: &ParsedSeqId| match (id, held) {
                (ParsedSeqId::Pdb(id), ParsedSeqId::Pdb(held)) => {
                    pdb_tree_key(id) == pdb_tree_key(held)
                }
                _ => {
                    handle(id).is_some_and(|own| handle(held) == Some(own))
                        || find_match_adds(id, held)
                        || weak_match_holds_with(id, held, NameBlockers::Unknown)
                }
            };
            let found: Vec<usize> = (0..subjects.len())
                .filter(|&at| subjects[at].ids().any(finds))
                .collect();
            if found.iter().any(|&at| value(at) != value(found[0])) {
                for at in found {
                    assert!(
                        met.iter().any(|&held| value(held) == value(at)),
                        "{id:?} finds {at} of {ids:?}, met {met:?}"
                    );
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:3466-3523, 3552-3572
// Line RG-F3 item WKF-L3 (rows `scope_dated_6`, `scope_chains_0`): NCBI's tree matches the PDB ids
// of one molecule and chain, which are several handles where a date, or a `chain` beside another
// `chain-id`, keeps them apart.
#[test]
fn a_pdb_chain_under_two_ids_is_told() {
    let pdb = |rest: &str| format!("pdb {{ mol \"1ABC\"{rest} }}");
    let [dated, other_date, both, differs, long, long_alone, no_chain, letter, low] = [
        ", chain 65, rel str \"y\"",
        ", chain 65, rel str \"z\"",
        ", chain 65, chain-id \"A\"",
        ", chain 66, chain-id \"A\"",
        ", chain 65, chain-id \"AA\"",
        ", chain-id \"AA\"",
        "",
        ", chain-id \"A\"",
        ", chain 321, chain-id \"A\"",
    ]
    .map(pdb);
    let of_mol = "pdb { mol \"1ABC_A\" }";
    let mix = |held: &[&str], asked: &[&str]| {
        let (held, asked) = (bioseq_set(held), bioseq_set(asked));
        let (held, asked) = (bioseqs(&held), bioseqs(&asked));
        let of = || held.iter().chain(&asked).flat_map(|bioseq| bioseq.ids());
        let mixed = pdb_keys_mix(
            held.iter().copied(),
            asked.iter().flat_map(|bioseq| bioseq.ids()),
        );
        // The bits alone tell where no two can mix.
        assert!(!mixed || of().any(|id| pdb_kind_bits(id) == 3));
        mixed
    };
    let one_key = [&dated, &other_date, &both, &differs, &low, of_mol];
    for (at, one) in one_key.iter().enumerate() {
        assert!(!mix(&[one, REF, CHAIN_B, &long, &no_chain], &[]), "{one}");
        assert!(!mix(&[one, one], &[one]), "{one}");
        for other in &one_key[at + 1..] {
            assert!(mix(&[one, REF, other], &[]), "{one} {other}");
            // Of one Bioseq it does not matter which.
            assert!(!mix(&[&format!("{one}, {other}")], &[one, other]));
        }
    }
    // One handle.
    assert!(!mix(&[CHAIN_A, &both, &letter], &[&letter]));
    assert!(mix(&[&long, &long_alone], &[]));
    // An id that no Bioseq holds finds one of its key; one with a date only that date.
    assert!(mix(&[&long], &[&long_alone]));
    assert!(mix(&[&dated], &[CHAIN_A]));
    assert!(!mix(&[CHAIN_A], &[&dated]));
    assert!(!mix(&[CHAIN_A], &[CHAIN_B, &no_chain, &long]));
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1494-1507, 3552-3572
#[test]
fn a_scope_matches_as_the_trees_of_ncbi_do() {
    let subjects: [Bioseq<'_>; 0] = [];
    let scope = SubjectScope::new(&subjects, Vec::new(), true, None);
    let set = bioseq_set(&[
        CHAIN_B,
        "pdb { mol \"1ABC\", chain-id \"A\" }",
        CHAIN_A,
        "genbank { accession \"AB000001\" }",
        GB_1,
    ]);
    let ids: Vec<&ParsedSeqId> = bioseqs(&set).iter().flat_map(|b| b.ids()).collect();
    // `CSeq_id::Match` takes both pairs.
    assert_eq!(compare(ids[0], ids[1]), Sic::Yes);
    assert_eq!(compare(ids[4], ids[3]), Sic::Yes);
    assert!(!scope.matches(ids[0], ids[1]));
    assert!(scope.matches(ids[2], ids[1]));
    assert!(!scope.matches(ids[4], ids[3]));
    assert!(scope.matches(ids[3], ids[4]));
}

// Line RG-F3 item WKF-L3 (rows `scope_*`): a handle keeps what it found; a new one asks the
// Bioseqs found before, then all; the prefetch asks all.
#[test]
fn a_lookup_asks_the_bioseqs_found_before_first() {
    let set = bioseq_set(&[GB_1, &format!("{NAMED}, {REF}"), REF]);
    let subjects = bioseqs(&set);
    let request = Request {
        subjects: &subjects,
        queries: &[],
        queries_answer: &|_, _| None,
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

// Review 3 of line RG-F3 item WKF-L3, M-2: each Bioseq shares an id with the next.
#[test]
fn a_chain_of_shared_ids_is_reached_to_its_end() {
    let gb = |at: usize| format!("genbank {{ accession \"AB{at:06}\", version 1 }}");
    let chain = |from: usize| (from..from + 200).map(|at| format!("{}, {}", gb(at), gb(at + 1)));
    // Two chains, one listed from its end; ten Bioseqs of one id beside the first.
    let mut ids: Vec<String> = chain(0).chain(chain(1000).rev()).collect();
    ids.extend((0..10).map(|at| format!("{}, {}", gb(150), gb(2000 + at))));
    let set = bioseq_set(&ids.iter().map(String::as_str).collect::<Vec<_>>());
    let subjects = bioseqs(&set);
    let index = scope_index(&subjects);
    for (asked, reached) in [("AB000000", true), ("AB001200", false)] {
        let asked = id(&format!("gb|{asked}.1|"));
        let found = reached_subjects(&[], (&subjects, &index), [&asked].into_iter());
        let found = found.expect("ids whose keys tell");
        for (at, &found) in found.iter().enumerate() {
            assert_eq!(found, reached != (200..400).contains(&at), "{asked:?} {at}");
        }
        let met = ids_meet(&subjects, &index, || false, |at| found[at]).expect("shared ids");
        assert_eq!(met.len(), if reached { 210 } else { 200 });
    }
}

// The lookups of an object, with those of its description lines and the ids that its titles bind,
// find the same Bioseqs in a scope of the members that they can reach (`ids_meet`,
// `reached_subjects`) as in one of all.
#[test]
fn lookups_find_the_same_in_a_scope_of_the_members() {
    let mut state = 1u32;
    let mut below = |end: usize| {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        (state >> 16) as usize % end
    };
    let (mut fewer, mut several, mut differ) = (0, 0, Vec::new());
    for _ in 0..3000 {
        let mut texts = |count: usize, most: usize| -> Vec<String> {
            let mut one = || {
                let ids = (0..1 + below(most)).map(|_| ANY_IDS[below(ANY_IDS.len())]);
                ids.collect::<Vec<_>>().join(", ")
            };
            (0..count).map(|_| one()).collect()
        };
        let (held, asked) = (texts(6, 2), texts(3, 1));
        let of =
            |texts: &[String]| bioseq_set(&texts.iter().map(String::as_str).collect::<Vec<_>>());
        let (set, asked) = (of(&held), of(&asked));
        let (subjects, asked) = (bioseqs(&set), bioseqs(&asked));
        let asked: Vec<&ParsedSeqId> = asked.iter().flat_map(|bioseq| bioseq.ids()).collect();
        let index = scope_index(&subjects);
        let reached = reached_subjects(&[], (&subjects, &index), asked.iter().copied());
        let reaches = |at: usize| reached.as_ref().is_none_or(|reached| reached[at]);
        let name_alone = |id: &&ParsedSeqId| {
            (id.textseq()).is_some_and(|text| text.accession.is_none() && text.name.is_some())
        };
        let mut met = ids_meet(&subjects, &index, || asked.iter().any(name_alone), reaches)
            .unwrap_or_default();
        met.retain(|&at| reaches(at));
        fewer += usize::from(!met.is_empty() && met.len() < subjects.len());
        let request = Request {
            subjects: &subjects,
            queries: &[],
            queries_answer: &|_, _| None,
            others_answer: &|id, blockers| found_alone(&index, &subjects, id, blockers),
        };
        let (first, prefetch) = (below(2) == 0, below(2) == 0);
        let finds = |members: Vec<usize>| {
            let mut scope = SubjectScope::new(&subjects, members, first, None);
            let mut found = Vec::new();
            for (at, &id) in asked.iter().enumerate() {
                let read = if prefetch && at == 0 {
                    Read::Prefetch
                } else {
                    Read::Handle
                };
                found.push(scope.look(&request, id, read));
                let Some(Some(Some(Finds::One(at)))) = found.last().copied() else {
                    continue;
                };
                let line = line_id(subjects[at], None).expect("a best id");
                found.push(scope.look(&request, &line, Read::Handle));
                scope.title(&request, TitleSource::Subject(at), true);
            }
            found.extend(asked.iter().map(|id| Some(scope.finds(&subjects, id))));
            (found, scope.find_unsure())
        };
        let of_all = finds(all(&subjects));
        several += usize::from(of_all.0.contains(&Some(Some(Finds::Several))));
        let of_met = finds(met.clone());
        if of_met != of_all {
            differ.push(format!(
                "{asked:?}\n  of {held:?}\n  met {met:?}: {of_met:?}\n  all: {of_all:?}"
            ));
        }
    }
    let shown = differ[..differ.len().min(12)].join("\n");
    assert!(differ.is_empty(), "{}:\n{shown}", differ.len());
    assert!(fewer > 300 && several > 10, "{fewer} {several}");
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
        queries: &[],
        queries_answer: &|_, _| None,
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
        queries: &[],
        queries_answer: &|_, _| None,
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
// handles that do not match, nor do the forms of a general tag below 0; those of 5 do. No lookup
// finds a giim id (NCBI: `Cannot resolve gim|5: unknown`, exit status 3).
#[test]
fn a_patent_number_does_not_find_the_application_number() {
    let general = |tag: &str| format!("general {{ db \"DB\", tag {tag} }}");
    let [five, five_text, below, below_text] =
        ["id 5", "str \"5\"", "id -5", "str \"-5\""].map(general);
    for (held, asked, found) in [
        (ANY_IDS[21], ANY_IDS[22], None),
        (ANY_IDS[22], ANY_IDS[21], None),
        (ANY_IDS[22], ANY_IDS[22], Some(Finds::One(1))),
        (&below, &below_text, None),
        (&below_text, &below, None),
        (&five, &five_text, Some(Finds::One(1))),
        (&five_text, &five, Some(Finds::One(1))),
        (ANY_IDS[34], ANY_IDS[34], None),
        (ANY_IDS[34], ANY_IDS[35], None),
    ] {
        let set = bioseq_set(&[REF, held, asked]);
        let [other, held, asked] = bioseqs(&set)[..] else {
            panic!("three Bioseqs");
        };
        let (subjects, asked) = ([other, held], asked.ids().next().expect("an id"));
        let index = scope_index(&subjects);
        assert_eq!(
            found_alone(&index, &subjects, asked, NameBlockers::Unknown),
            found
        );
        let scope = SubjectScope::new(&subjects, vec![0, 1], true, None);
        assert_eq!(scope.finds(&subjects, asked), found);
        assert_eq!(
            scope.matches(asked, held.ids().next().expect("an id")),
            found.is_some()
        );
    }
}

// Archive `p1b` of review 2 of #2507 (NCBI BLAST+ 2.17.0, 2026-12-29): the prefetch's pick among
// several is found, so a later lookup that can find it too depends on the pick.
#[test]
fn a_lookup_after_a_pick_by_address_depends_on_it() {
    let set = bioseq_set(&[GB_1, &format!("{GB_1}, {REF}"), NAMED]);
    let subjects = bioseqs(&set);
    let request = Request {
        subjects: &subjects,
        queries: &[],
        queries_answer: &|_, _| None,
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

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3138-3205
// `-outfmt 0` to `4`: a title that NCBI makes of a Bioseq's annotations binds to it each Seq-id that
// the Bioseq holds or that one of its ids matches in reverse, where no lookup bound it before.
#[test]
fn a_title_made_of_annotations_binds_the_ids_not_asked_before() {
    let set = bioseq_set(&[GB_1, &format!("{NAMED}, {REF}"), CHAIN_A]);
    let subjects = bioseqs(&set);
    let request = Request {
        subjects: &subjects,
        queries: &[],
        queries_answer: &|_, _| None,
        others_answer: &|_, _| None,
    };
    let (gb, bare) = (id("gb|AB000001.1|"), id("gb|AB000001|"));
    let one = |at| Some(Some(Finds::One(at)));
    for (asked_before, found) in [(false, 1), (true, 0)] {
        let mut scope = SubjectScope::new(&subjects, all(&subjects), true, None);
        if asked_before {
            assert_eq!(scope.look(&request, &gb, Read::Handle), one(0));
        }
        scope.title(&request, TitleSource::Subject(1), true);
        // The first Bioseq's own id too, where no lookup bound it before.
        assert_eq!(scope.look(&request, &gb, Read::Prefetch), one(found));
        assert!(!scope.find_unsure());
    }
    // An id that no Bioseq holds has no handle before its lookup, in a later object of the archive
    // neither: each has a scope of its own (`blast_formatter.cpp:553-557`, `357-359`).
    for first in [true, false] {
        let mut scope = SubjectScope::new(&subjects, all(&subjects), first, None);
        scope.title(&request, TitleSource::Subject(0), true);
        assert_eq!(scope.look(&request, &bare, Read::Prefetch), one(1));
        assert!(!scope.find_unsure());
    }
    // Accessions without a version that pack have one info: once `AB000009` has a handle, NCBI finds
    // one of `AB000001` (archive `min` of review 1, NCBI BLAST+ 2.17.0, 2026-12-30). `ABCDE1` does
    // not pack: its handle is there only where an id of the request is it.
    let packed = ["1", "9"].map(|last| format!("embl {{ accession \"AB00000{last}\" }}"));
    let [bare_1, bare_9] = packed.each_ref().map(String::as_str);
    let plain = "genbank { accession \"ABCDE1\", version 1 }";
    let bound_after = |first: &str, others: &[&str], asked: &str| {
        let set = bioseq_set(&[&[first], others].concat());
        let subjects = bioseqs(&set);
        let request = Request {
            subjects: &subjects,
            ..request
        };
        let mut scope = SubjectScope::new(&subjects, all(&subjects), true, None);
        scope.title(&request, TitleSource::Subject(0), true);
        scope.bound_to(&id(asked)).is_some()
    };
    assert!(!bound_after(GB_1, &[], "gb|AB000001|"));
    assert!(bound_after(GB_1, &[bare_9], "gb|AB000001|"));
    assert!(bound_after(NAMED, &[bare_1], "dbj|AB000001|"));
    assert!(!bound_after(GB_1, &[bare_9], "ref|AB000001|"));
    assert!(!bound_after(plain, &[bare_9], "gb|ABCDE1|"));
    assert!(bound_after(
        plain,
        &["embl { accession \"ABCDE1\" }"],
        "emb|ABCDE1|"
    ));
    // So does an id looked up before.
    let mut scope = SubjectScope::new(&subjects, all(&subjects), true, None);
    scope.look(&request, &id("gb|AB000009|"), Read::Handle);
    scope.title(&request, TitleSource::Subject(0), true);
    assert_eq!(scope.look(&request, &bare, Read::Handle), one(0));
    // A PDB id with a chain gives the title without the annotations.
    let mut scope = SubjectScope::new(&subjects, all(&subjects), true, None);
    scope.title(&request, TitleSource::Subject(2), true);
    assert!(scope.titled.is_empty());
}

// The title of a query Bioseq binds an id of a later query: NCBI's report shows the first of them
// for the second. An id that the report asked before keeps its query.
#[test]
fn a_title_of_a_query_takes_an_id_of_a_later_query() {
    let set = bioseq_set(&[NAMED, "genbank { accession \"AB000001\" }", REF]);
    let bioseqs = bioseqs(&set);
    let queries = [Some(bioseqs[0]), Some(bioseqs[1])];
    let (named, bare) = (id("gb|AB000001.1|NAMEX"), id("gb|AB000001|"));
    let request = Request {
        subjects: &bioseqs[2..],
        queries: &queries,
        queries_answer: &|asked, _| {
            let holds = |query: &Option<Bioseq<'_>>| query.unwrap().ids().any(|id| id == asked);
            queries.iter().position(holds).map(Finds::One)
        },
        others_answer: &|_, _| None,
    };
    for asked_before in [false, true] {
        let mut scope = SubjectScope::new(request.subjects, vec![0], true, None);
        if asked_before {
            assert_eq!(scope.look(&request, &bare, Read::Handle), Some(None));
        }
        assert_eq!(scope.look(&request, &named, Read::Handle), Some(None));
        scope.title(&request, TitleSource::Query(0), true);
        assert_eq!(scope.look(&request, &bare, Read::Handle), Some(None));
        let taken = (!asked_before).then_some(TitleSource::Query(0));
        assert_eq!(scope.taken(&bare), taken);
        assert_eq!(scope.taken(&named), None);
        assert!(!scope.find_unsure());
    }
}

// Archives `r24_gq835_386` and `r23_gp706_275` of the sweep (2026-12-30): a query and a `-subject`
// Bioseq without a title hold one local id, which the subject's title binds before the query's
// rows ask it.
#[test]
fn a_title_can_bind_an_id_of_a_query() {
    let meet_of = |queries: &[Bioseq<'_>], subjects: &[Bioseq<'_>]| {
        titles_meet(queries, (subjects, &scope_index(subjects)), true)
    };
    let set = bioseq_set(&[NAMED, REF, "genbank { accession \"AB000001\" }", CHAIN_A]);
    let all = bioseqs(&set);
    let meet = |queries: &[usize], subject: usize| {
        let queries: Vec<_> = queries.iter().map(|&at| all[at]).collect();
        meet_of(&queries, &[all[subject]])
    };
    let changed = bioseq_set(&[&format!("{REF}, {GB_1}")]);
    let other = bioseqs(&changed);
    assert_eq!(meet_of(&[all[1]], &other), Some(vec![0]));
    // Equal Bioseqs, no common id, and a subject whose PDB id gives its title.
    assert_eq!(meet(&[1], 1), None);
    assert_eq!(meet(&[0], 1), None);
    assert_eq!(meet_of(&[all[1]], &[all[3]]), None);
    // The title of `AB000001.1` binds `AB000001` of the other query, not the reverse.
    assert_eq!(meet(&[0, 2], 1), Some(Vec::new()));
    assert_eq!(meet(&[0, 1], 3), None);
}

// The keys of the index give every `-subject` Bioseq that shares a key with a query, whatever the
// ids: `titles_meet` says what the walk over all pairs says.
#[test]
fn titles_meet_as_the_walk_over_all_pairs_says() {
    const CHAINS: [&str; 5] = [
        "pdb { mol \"1ABC\", chain 66, chain-id \"A\" }",
        "pdb { mol \"1ABC\", chain-id \"\" }",
        "pdb { mol \"1ABC\" }",
        "pdb { mol \"1ABC\", chain 65, rel str \"y\" }",
        "swissprot { name \"NAMEX\", release \"unreviewed\" }",
    ];
    let mut state = 1u32;
    let mut below = |end: usize| {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        (state >> 16) as usize % end
    };
    let (mut some, mut by_query) = (0, 0);
    for _ in 0..3000 {
        let mut ids = || -> Vec<String> {
            let mut id = || *(ANY_IDS.iter().chain(&CHAINS)).nth(below(32)).unwrap();
            let mut bioseq = |more: bool| [id(), id()][..1 + usize::from(more)].join(", ");
            vec![bioseq(true), bioseq(false), bioseq(true), bioseq(false)]
        };
        let (queries, subjects) = (ids(), ids());
        let texts =
            |ids: &[String]| bioseq_set(&ids.iter().map(String::as_str).collect::<Vec<_>>());
        let (queries, subjects) = (texts(&queries[..1 + below(4)]), texts(&subjects));
        let (queries, mut subjects) = (bioseqs(&queries), bioseqs(&subjects));
        // One equal to the first, which the index leaves out.
        subjects.push(subjects[0]);
        let keys = |bioseq: Bioseq<'_>| {
            let mut keys = Vec::new();
            bioseq
                .ids()
                .for_each(|id| meeting_keys(id, |key| keys.push(key)));
            keys
        };
        let binds = |bioseq: &Bioseq<'_>| {
            let own = keys(*bioseq);
            title_asks(*bioseq, true) != TitleAsks::Nothing
                && (queries.iter()).any(|&query| {
                    query.value().value != bioseq.value().value
                        && keys(query).iter().any(|key| own.contains(key))
                })
        };
        let walked: Vec<usize> = (0..4).filter(|&at| binds(&subjects[at])).collect();
        let met = titles_meet(&queries, (&subjects, &scope_index(&subjects)), true);
        let meet = !walked.is_empty() || queries.iter().any(binds);
        some += usize::from(!walked.is_empty());
        by_query += usize::from(walked.is_empty() && meet);
        assert_eq!(met.is_some(), meet);
        // Of Bioseqs that are equal, the first stands for the others.
        let met = met.unwrap_or_default();
        let value = |at: usize| subjects[at].value().value;
        assert!(met.iter().all(|&at| binds(&subjects[at])));
        assert!((walked.iter()).all(|&at| met.iter().any(|&held| value(held) == value(at))));
    }
    assert!(some > 100 && by_query > 10, "{some} {by_query}");
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3928-4060
// Which titles ask the annotations, a description line's and a heading's (archives `A1_suffix`,
// `A2_nt_clone`, `A3_pdb_nochain` and `A4_htgs` of review 1, NCBI BLAST+ 2.17.0, 2026-12-30).
#[test]
fn the_title_maker_tells_what_it_asks() {
    let asks = |id: &str, descr: &str, mol: &str| {
        let letters = match mol {
            "aa" => "length 3, seq-data ncbieaa \"MKV\"",
            _ => "length 4, seq-data iupacna \"ACGT\"",
        };
        let descr = match descr {
            "" => String::new(),
            descr => format!("descr {{ {descr} }}, "),
        };
        let set = set_of(&[format!(
            "seq {{ id {{ {id} }}, {descr}inst {{ repr raw, mol {mol}, {letters} }} }}"
        )]);
        [true, false].map(|description| title_asks(bioseqs(&set)[0], description))
    };
    use TitleAsks::{Features, Nothing};
    let source = "source { org { taxname \"Homo sapiens\" } }";
    let clone =
        "source { org { taxname \"Homo sapiens\" }, subtype { { subtype clone, name \"c1\" } } }";
    assert_eq!(asks(GB_1, "", "aa"), [Features; 2]);
    assert_eq!(asks(GB_1, "title \"one\"", "aa"), [Nothing; 2]);
    assert_eq!(asks(CHAIN_A, "", "aa"), [Nothing; 2]);
    assert_eq!(asks("pdb { mol \"1ABC\" }", "", "aa"), [Features; 2]);
    assert_eq!(asks(GB_1, clone, "na"), [Nothing; 2]);
    assert_eq!(asks(GB_1, clone, "aa"), [Features; 2]);
    let suffixed = format!("title \"one [Homo sapiens]\", {source}");
    assert_eq!(asks(GB_1, &suffixed, "aa"), [Nothing, Features]);
}
