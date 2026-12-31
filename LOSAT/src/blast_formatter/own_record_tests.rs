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

// The located queries of an object with a database (`prove_located`): `e6_one_c`'s query
// `gb|AB000011.1|`, `gb|AB000011|` in its Seq-aligns, is the database's record of that id, as its
// counts of identities say. With another count the database's record is not the sequence that was
// aligned, and nothing is written.
#[test]
fn a_location_whose_database_record_was_not_aligned_is_refused() {
    let archive = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/blast_formatter/in/e6_one_c.asn"
    );
    let db = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/blast_formatter/in/db/s3gt"
    );
    let text = std::fs::read_to_string(archive).unwrap();
    let text = text.replace("\"in/db/s3gt\"", &format!("\"{db}\""));
    let run = |text: &str, format: &str| {
        let line = ["-archive", "-", "-outfmt", format].map(std::ffi::OsString::from);
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let status = super::super::run_with(&line, &mut text.as_bytes(), &mut out, &mut err);
        (status, out.len(), String::from_utf8(err).unwrap())
    };
    let recount = |text: &str| text.replacen("value int 390", "value int 389", 1);
    let other = recount(&text);
    assert_ne!(text, other);
    for format in ["0", "5", "6 qseqid", "11", "15", "17", "18"] {
        let (status, written, err) = run(&text, format);
        assert!(status == 0 && written > 0, "{format}: {err}");
        let (status, written, err) = run(&other, format);
        assert_eq!((status, written), (1, 0), "{format}: {err}");
        assert!(
            err.contains("does not hold the sequence of gb|AB000011| "),
            "{format}: {err}"
        );
    }
    // Where the rows name the query by the location's id, the first hit, the whole query with 400
    // letters alike, tells that the record is the query: no other count is read.
    let named = text.replace("\"AB000011\"\n", "\"AB000011\", version 1\n");
    assert_eq!(run(&named, "6"), run(&recount(&named), "6"));
    assert_eq!(run(&named, "6").0, 0);
    let (before, counts) = named.split_at(named.find("num_ident").unwrap());
    let first = before.to_owned() + &counts.replacen("value int 400", "value int 399", 1);
    let (status, written, err) = run(&first, "6");
    assert_eq!((status, written), (1, 0), "{err}");
}

/// The archive `name` of the frozen rows, written by NCBI BLAST+ 2.17.0.
fn archive(name: &str) -> String {
    let folder = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/blast_formatter/in/");
    std::fs::read_to_string(format!("{folder}{name}.asn")).unwrap()
}

/// The exit status, the bytes written and the messages of `-outfmt format` of the archive `text`.
fn formatted(text: &str, format: &str) -> (i32, usize, String) {
    let line = ["-archive", "-", "-outfmt", format].map(std::ffi::OsString::from);
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let status = super::super::run_with(&line, &mut text.as_bytes(), &mut out, &mut err);
    (status, out.len(), String::from_utf8(err).unwrap())
}

const FORMATS: [&str; 6] = ["0", "5", "6 evalue", "15", "16", "18"];

fn assert_refused(text: &str, formats: &[&str], message: &str) {
    for format in formats {
        let (status, written, err) = formatted(text, format);
        assert_eq!((status, written), (1, 0), "{format}: {err}");
        assert!(err.contains(message), "{format}: {err}");
    }
}

fn assert_written(text: &str, formats: &[&str]) {
    for format in formats {
        let (status, written, err) = formatted(text, format);
        assert!(status == 0 && written > 0, "{format}: {err}");
    }
}

// blastp -parse_deflines of one query against two unlike records named gb|AAA00001.1|: the archive
// holds the second record in both places, both counts are the first's.
#[test]
fn one_record_in_the_places_of_two_is_proved() {
    let lost = "does not hold the sequence of gb|AAA00001.1| ";
    assert_refused(&archive("own_h1"), &FORMATS, lost);
}

// blastp -parse_deflines of gb|AAA00001.1| and gb|AAA00003.1| (no hit) against the first query and
// another protein named gb|AAA00003.1|, in whose place the archive holds the second query.
#[test]
fn a_query_without_hits_proves_no_record() {
    let text = archive("own_h2");
    let lost = "does not hold the sequence of gb|AAA00003.1| ";
    assert_refused(&text, &FORMATS, lost);
    // With the first query's own hit alone the second query has none, and its record is as long as
    // its location; a longer location is of another sequence.
    let (before, second) = text.split_at(text.rfind("num_ident").unwrap());
    let second = second.replacen("value int 130", "value int 150", 1);
    let own_hit = before.to_owned() + &second.replacen("AAA00003", "AAA00001", 1);
    assert_written(&own_hit, &FORMATS);
    assert_refused(&own_hit.replacen("to 199", "to 200", 1), &FORMATS, lost);
    // So is a shorter one, but where the archive holds the `-query_loc`.
    let shorter = own_hit.replacen("to 199", "to 189", 1);
    assert_refused(&shorter, &FORMATS, lost);
    let ranged = |text: &str, end: i32| {
        let range = format!(
            "algorithm-options {{ {{ name \"RequiredStart\", value integer 0 }}, \
             {{ name \"RequiredEnd\", value integer {end} }},"
        );
        text.replacen("algorithm-options {", &range, 1)
    };
    // (As it cuts the first query, of 150 letters.)
    assert_written(&ranged(&shorter, 189), &FORMATS);
    assert_written(&ranged(&shorter, 149), &FORMATS);
    assert_refused(&ranged(&shorter, 194), &FORMATS, lost);
}

const UNTOLD: &str = "does not tell which query each hit or mask is of";

// blastp -parse_deflines. own_qdrop: the queries gi|2|gb|AAA00003|, gb|AAA00003| and lcl|3, of
// which the archive holds the first in the places of the first two. own_qtwice: one query twice.
// d75_pq3b: hits under an id that no query has. `-outfmt 11` copies the archive, each hit in its
// place.
#[test]
fn hits_that_no_one_query_is_told_for_are_refused() {
    for name in ["own_qdrop", "own_qtwice", "d75_pq3b"] {
        assert_refused(&archive(name), &FORMATS, UNTOLD);
        assert_written(&archive(name), &["11"]);
    }
}

// The record of `pir|AB12|` is named `gb||AB12` in the archive: the name alone matches.
#[test]
fn an_id_that_only_the_name_of_a_record_matches_is_lost_in_every_format() {
    let lost = "does not hold the sequence of pir|AB12| ";
    assert_refused(&archive("kb12id_n_s1"), &FORMATS, lost);
}

// tblastx -subject -parse_deflines -db_gencode: NCBI's search read the subjects by the standard code.
#[test]
fn a_subject_read_by_the_standard_code_is_proved() {
    assert_written(&archive("own_gencode"), &FORMATS);
}

// Two objects, the second with unlike -subject records of one id.
#[test]
fn unlike_records_of_one_id_in_a_later_object_are_not_written_as_an_archive() {
    let (status, _, err) = formatted(&archive("own_later"), "11");
    assert_eq!(status, 1, "{err}");
    assert!(err.contains("does not hold the sequence of "), "{err}");
}

#[test]
fn a_later_round_shows_the_record_of_the_users_query() {
    let queries = |letters: &str| Queries::BioseqSet(set(&[(B, letters)]));
    let pssm = |letters: &str| {
        let text = format!(
            "PssmWithParameters ::= {{ pssm {{ numRows 28, numColumns 4, query seq {{ id {{ {B} \
             }}, inst {{ repr raw, mol aa, length 4, seq-data ncbieaa \"{letters}\" }} }} }} }}"
        );
        Queries::Pssm(read(&text, named::PSSMWITHPARAMETERS))
    };
    let (first, other) = (queries("MKOL"), queries("MKVL"));
    let (round, set_round) = (pssm("MKXL"), queries("MKXL"));
    let shown = |first: &Queries, round: &Queries| {
        let bioseq = round.bioseqs()[0];
        round_query(Some(first), round, bioseq).value().value == first.bioseqs()[0].value().value
    };
    assert!(shown(&first, &round));
    // Another query of the id, and an object that is no later round.
    assert!(!shown(&other, &round));
    assert!(!shown(&first, &set_round));
}
