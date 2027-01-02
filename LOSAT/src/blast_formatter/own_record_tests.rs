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
        let status = super::super::APP.run_with(&line, &mut text.as_bytes(), &mut out, &mut err);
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
    let status = super::super::APP.run_with(&line, &mut text.as_bytes(), &mut out, &mut err);
    (status, out.len(), String::from_utf8(err).unwrap())
}

/// What `-outfmt format` of the archive `text` writes.
fn report_of(text: &str, format: &str) -> String {
    let line = ["-archive", "-", "-outfmt", format].map(std::ffi::OsString::from);
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let status = super::super::APP.run_with(&line, &mut text.as_bytes(), &mut out, &mut err);
    assert_eq!(status, 0, "{}", String::from_utf8_lossy(&err));
    String::from_utf8(out).unwrap()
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

/// `own_h2` with the hit of its first query on itself alone.
fn own_hit_alone() -> String {
    let text = archive("own_h2");
    let (before, second) = text.split_at(text.rfind("num_ident").unwrap());
    let second = second.replacen("value int 130", "value int 150", 1);
    before.to_owned() + &second.replacen("AAA00003", "AAA00001", 1)
}

/// The archive `text` with the `-query_loc` that ends at the place `end`.
fn with_range(text: &str, end: i32) -> String {
    let range = format!(
        "algorithm-options {{ {{ name \"RequiredStart\", value integer 0 }}, \
         {{ name \"RequiredEnd\", value integer {end} }},"
    );
    text.replacen("algorithm-options {", &range, 1)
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
    let own_hit = own_hit_alone();
    assert_written(&own_hit, &FORMATS);
    assert_refused(&own_hit.replacen("to 199", "to 200", 1), &FORMATS, lost);
    // So is a shorter one, but where the archive holds the `-query_loc`.
    let shorter = own_hit.replacen("to 199", "to 189", 1);
    assert_refused(&shorter, &FORMATS, lost);
    // (As it cuts the first query, of 150 letters.)
    assert_written(&with_range(&shorter, 189), &FORMATS);
    assert_written(&with_range(&shorter, 149), &FORMATS);
    assert_refused(&with_range(&shorter, 194), &FORMATS, lost);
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

// blastp -parse_deflines of one query against two records named gb|AAA00001.1| that differ from it by
// one letter each, at two places: the archive holds the second in both places, and the counts agree
// with it.
#[test]
fn an_id_of_two_places_of_the_subject_list_is_refused_whatever_its_count() {
    let lost = "does not hold the sequence of gb|AAA00001.1| ";
    let text = archive("own_equal");
    assert_refused(&text, &FORMATS, lost);
    let uncounted = text.replace("\"num_ident\"", "\"no_count\"");
    assert_refused(&uncounted, &FORMATS, lost);
    // `-outfmt 11` copies the records and the hits, also of queries that are locations.
    assert_written(&text, &["11"]);
    let located = own_hit_alone();
    assert_written(&located, &["0", "11"]);
    let (before, records) = located.split_at(located.find("subject sequences {").unwrap() + 19);
    let first = &records[..records.find("AAA00003").unwrap()];
    let first = &first[..first.rfind('{').unwrap()];
    let first = &first[..first.rfind("{\n          id {").unwrap()];
    let twice = format!("{before}{first}{records}");
    assert_refused(&twice, &FORMATS, lost);
    assert_written(&twice, &["11"]);
}

/// `own_equal` with another id for the second `-subject` place, `ids` as the ids of the first one's
/// record, and its first hit of the id `hit`.
fn with_ids(ids: &str, hit: &str) -> String {
    let text = archive("own_equal");
    let parts: Vec<&str> = text.split("genbank {").collect();
    let after = |part: &str| part[part.find('}').unwrap() + 1..].to_owned();
    let of = |accession: &str| format!("genbank {{ accession \"{accession}\", version 1 }}");
    assert_eq!(parts.len(), 5);
    let ids = [ids, &of("AAA00012"), hit, &of("AAA00001")];
    let others = ids.iter().zip(&parts[1..]);
    let others = others.map(|(id, part)| format!("{id}{}", after(part)));
    parts[0].to_owned() + &others.collect::<String>()
}

/// The place in `text` after the brace that closes the first one at or after `from`.
fn closed(text: &str, from: usize) -> usize {
    let mut depth = 0;
    for (at, byte) in text.bytes().enumerate().skip(from) {
        match byte {
            b'{' => depth += 1,
            b'}' if depth == 1 => return at + 1,
            b'}' => depth -= 1,
            _ => {}
        }
    }
    panic!("a brace is not closed");
}

/// `text` with the query's record in the second place of its `-subject` list.
fn with_the_query_listed(text: &str) -> String {
    let query = text.find("seq {").unwrap() + 4;
    let first = text.find("subject sequences {").unwrap() + 19;
    let second = closed(text, first);
    let second = second + text[second..].find('{').unwrap();
    let record = &text[query..closed(text, query)];
    format!(
        "{}{record}{}",
        &text[..second],
        &text[closed(text, second)..]
    )
}

const BEST: &str = "genbank { accession \"AAA00001\", version 1 }";

// blastp -parse_deflines against `gb|AAA00001.1|`, in whose place the archive holds a query's, and
// `gi|3|gb|AAA00001.1|`, whose hits NCBI names `gi|3`: a hit of the other id is the other
// sequence's, also where its count is that of this record.
#[test]
fn a_hit_of_an_id_that_does_not_name_its_record_is_refused_where_a_sequence_was_lost() {
    let lost = "does not hold the sequence of gb|AAA00001.1| ";
    let other = with_the_query_listed(&with_ids(&format!("gi 3, {BEST}"), BEST));
    assert_refused(&other, &FORMATS, lost);
    assert_written(&other, &["11"]);
    // The id names the record where the others rank after it.
    assert_written(&with_the_query_listed(&with_ids(BEST, BEST)), &FORMATS);
    let general = format!("general {{ db \"DB\", tag str \"x\" }}, {BEST}");
    assert_written(&with_the_query_listed(&with_ids(&general, BEST)), &FORMATS);
}

// An archive of another writer, which names the hit by the accession of a record with a gi: the list
// has each record and each id once and no query's, so no sequence was lost. The count is taken.
#[test]
fn a_hit_of_another_id_of_its_record_is_written_where_none_was_lost() {
    let named = with_ids(&format!("gi 3, {BEST}"), BEST);
    assert_written(&named, &FORMATS);
    let counted = named.replace("value int 149", "value int 140");
    assert_ne!(counted, named);
    let lost = "does not hold the sequence of gb|AAA00001.1| ";
    assert_refused(&counted, &FORMATS, lost);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-908
// A query that is a `-subject` sequence too, in letters that a search may leave out of its count: the
// record shown is the one aligned, so `nident` alone shows its count, not the archive's 0.
// (`sseqid` shows a local id by the first word of the title, here "the query": tabular.cpp:522-532.)
#[test]
fn nident_alone_counts_the_letters_of_a_query_that_is_a_subject_too() {
    let text = with_the_query_listed(&with_ids(BEST, "local str \"q9\""));
    let letters = |part: &str| {
        let end = part.find('"').unwrap();
        "X".repeat(150) + &part[end..]
    };
    let mut parts = text.split("ncbieaa \"");
    let first = parts.next().unwrap().to_owned();
    let text = parts.fold(first, |text, part| text + "ncbieaa \"" + &letters(part));
    let text = text.replace("value int 149", "value int 0");
    assert_eq!(
        report_of(&text, "6 sseqid nident"),
        "the\t150\ngb|AAA00001.1|\t150\n"
    );
    assert_eq!(
        report_of(&text, "6 nident pident"),
        "150\t100.000\n".repeat(2)
    );
}

// blastp -parse_deflines of two queries in two batches, the first named as the `-subject` sequence:
// NCBI's list holds the first query in that sequence's place, in the second object too, which does
// not have that query.
#[test]
fn a_query_of_an_earlier_object_in_a_subjects_place_is_told_by_the_count() {
    let own = with_ids(BEST, BEST);
    let other = own.replace("value int 149", "value int 140");
    assert_ne!(other, own);
    let earlier = own.replace("local str \"q9\"", BEST);
    let named_so = earlier.replace("title \"the query\"", "title \"subject 2\"");
    assert_ne!(named_so, earlier);
    let lost = "does not hold the sequence of gb|AAA00001.1| ";
    for format in FORMATS {
        assert_eq!(formatted(&other, format).0, 0, "{format}");
        assert_eq!(formatted(&format!("{earlier}{other}"), format).0, 0);
        assert_eq!(formatted(&format!("{named_so}{own}"), format).0, 0);
        let (status, _, err) = formatted(&format!("{named_so}{other}"), format);
        assert!(status == 1 && err.contains(lost), "{format}: {err}");
        // The object of another program is no later batch.
        let apart = other.replacen("program \"blastp\"", "program \"tblastn\"", 1);
        assert_ne!(apart, other);
        assert_eq!(formatted(&format!("{named_so}{apart}"), format).0, 0);
    }
}

// blastp -parse_deflines of `gi|3|gb|AAA00001.1|` and `gb|AAA00001.1|`: the archive holds the first
// query alone, under both ids, and a query without hits is told by its location's id alone.
#[test]
fn a_location_of_an_id_that_does_not_name_its_record_is_refused() {
    let located = own_hit_alone();
    let at = located.find("subject sequences").unwrap();
    let (queries, records) = located.split_at(at);
    let with_gi = records.replacen("genbank {", "gi 3, genbank {", 1);
    let lost = "does not hold the sequence of gb|AAA00001.1| ";
    let text = format!("{queries}{with_gi}");
    assert_refused(&text, &FORMATS, lost);
    assert_written(&text, &["11"]);
}

// blastx -parse_deflines of two batches, the second query named as a `-subject` protein: NCBI's
// archive gives the protein for that query, which has no hits.
#[test]
fn a_query_without_hits_of_the_other_molecule_is_refused() {
    let located = own_hit_alone();
    let (before, record) = located.split_at(located.rfind("mol aa").unwrap());
    let other = format!("{before}{}", record.replacen("mol aa", "mol dna", 1));
    let lost = "does not hold the sequence of gb|AAA00003.1| ";
    assert_refused(&other, &FORMATS, lost);
    assert_written(&located, &FORMATS);
}

// The range that a location may end at is its own object's, not the first object's.
#[test]
fn a_query_range_is_the_one_of_its_object() {
    let whole = own_hit_alone();
    let ranged = with_range(&whole.replacen("to 199", "to 189", 1), 149);
    for (first, second) in [(&whole, &ranged), (&ranged, &whole)] {
        assert_written(&format!("{first}{second}"), &FORMATS);
    }
    let lost = "does not hold the sequence of gb|AAA00003.1| ";
    let shorter = whole.replacen("to 199", "to 189", 1);
    let (_, _, err) = formatted(&format!("{ranged}{shorter}"), "6");
    assert!(err.contains(lost), "{err}");
}

/// The letters that a later round shows for the PSSM's query `searched` of the id [`B`] and the
/// user's queries `users`, of a `-query_loc` from `start` on; `None` where the PSSM's record is shown as it is.
fn round_letters(users: &UserQueries, start: Option<u32>, searched: &str) -> Option<String> {
    let inst = match searched {
        "" => "repr virtual, mol aa, length 2147483647".to_owned(),
        letters => format!(
            "repr raw, mol aa, length {}, seq-data ncbieaa \"{letters}\"",
            letters.len()
        ),
    };
    let text = format!(
        "PssmWithParameters ::= {{ pssm {{ numRows 28, numColumns 4, query seq {{ id {{ {B} }}, \
         inst {{ {inst} }} }} }} }}"
    );
    let round = Queries::Pssm(read(&text, named::PSSMWITHPARAMETERS));
    let bioseq = round.bioseqs()[0];
    let database = |ordinal, length| {
        holds_part(4, start, length).then(|| [b"MKVL", b"MKOL"][ordinal as usize].to_vec())
    };
    let shown = round_query(users, start, database, bioseq)?;
    let shown = Bioseq::of(V::new(named::BIOSEQ, &shown));
    assert_eq!(shown.best_id(), bioseq.best_id());
    let (map, mut out) = (SeqMap::of(shown).unwrap(), Vec::new());
    map.letters(0, map.length().unwrap(), &mut out);
    Some(String::from_utf8(out).unwrap())
}

#[test]
fn a_later_round_shows_the_letters_of_the_users_query() {
    let users =
        |letters: &str| UserQueries::Records(Queries::BioseqSet(set(&[(C, "MKWL"), (B, letters)])));
    let given = users("MKOL");
    let whole = |users: &UserQueries, searched: &str| round_letters(users, None, searched);
    assert_eq!(whole(&given, "MKXL").as_deref(), Some("MKOL"));
    // -lcase_masking: `X` for any letter.
    assert_eq!(whole(&given, "XXXL").as_deref(), Some("MKOL"));
    // The same letters, and a sequence that is not the user's.
    for searched in ["MKOL", "MKWL", "MRXL", "MKXLA", "MKX", ""] {
        assert_eq!(whole(&given, searched), None, "{searched}");
    }
    assert_eq!(whole(&users("MKWL"), "MKVL"), None);
    // A location's sequence is the database's.
    let id = |id: &str| bioseqs(&set(&[(id, "M")]))[0].best_id().unwrap().clone();
    let located = |ordinal| UserQueries::Database(vec![(id(C), 0), (id(B), ordinal)]);
    assert_eq!(whole(&located(1), "MKXL").as_deref(), Some("MKOL"));
    assert_eq!(whole(&located(0), "MKWL"), None);
    assert_eq!(whole(&located(1), "MKXLA"), None);
    assert_eq!(whole(&located(1), ""), None);
    // -query_loc: the part that the PSSM was made of.
    for users in [&given, &located(1)] {
        let part = |start, searched| round_letters(users, Some(start), searched);
        assert_eq!(part(1, "KX").as_deref(), Some("KO"));
        assert_eq!(part(1, "KXL").as_deref(), Some("KOL"));
        for (start, searched) in [(1, "KO"), (0, "KX"), (2, "XLA"), (u32::MAX, "X")] {
            assert_eq!(part(start, searched), None, "{start} {searched}");
        }
    }
}

/// The archive `name` of the frozen rows with the path of its database made absolute.
fn archive_with_db(name: &str) -> String {
    let folder = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/blast_formatter/db/");
    archive(name).replace("database \"db/", &format!("database \"{folder}"))
}

/// The queries that the reports of `-outfmt 15` of `text` show: one report after the other, the
/// title of the query of each of its searches or rounds.
fn reported_queries(text: &str) -> Vec<Vec<String>> {
    let out = report_of(text, "15");
    let title = |at: &str| at.split('"').nth(1).unwrap().to_owned();
    (out.split("\"report\":").skip(1))
        .map(|report| {
            report
                .split("\"query_title\":")
                .skip(1)
                .map(title)
                .collect()
        })
        .collect()
}

// blastp -parse_deflines -db_hard_mask: the counts leave the letters out that the database masks (49
// and 46, where 70 and 67 are alike). The other letters tell whether the record is the query.
#[test]
fn a_location_is_proved_by_the_letters_that_a_hard_mask_left() {
    let text = archive_with_db("own_hmask");
    assert_written(&text, &FORMATS);
    let counts = report_of(&text, "6 sseqid nident");
    assert_eq!(counts, "gb|AAA00001.1|\t70\ngb|AAA00002.1|\t67\n");
    // The option's name of the algorithm in place of its id.
    let by_id = "AlgorithmId\",\n          value integer 21";
    let by_name = "AlgorithmKey\",\n          value string \"20:window=12; locut=2.2; hicut=2.5\"";
    let named = text.replacen(by_id, by_name, 1);
    assert_ne!(named, text);
    assert_eq!(report_of(&named, "6 sseqid nident"), counts);
    // blastp -ungapped counts the masked letters too.
    let ungapped = text.replacen("value int 46", "value int 67", 1);
    assert_ne!(ungapped, text);
    assert_eq!(report_of(&ungapped, "6 sseqid nident"), counts);
    let count = |count: &str| text.replacen("value int 49", count, 1);
    let (other, between) = (count("value int 48"), count("value int 55"));
    let (before, masking) = text.split_at(text.find("SubjectMaskingType").unwrap());
    let soft = before.to_owned() + &masking.replacen("value integer 2", "value integer 1", 1);
    let lost = "does not hold the sequence of gb|AAA00001.1| ";
    for changed in [other, between, soft] {
        assert_ne!(changed, text);
        assert_refused(&changed, &FORMATS, lost);
    }
}

// deltablast -lcase_masking: its PSSM has `X` for the lower-case letters of the query, so the counts
// leave them out (the same 49 and 46, as of a query with letters 30 to 50 in lower case).
#[test]
fn a_location_is_proved_by_the_letters_that_the_lower_case_left() {
    let mut text = archive_with_db("own_hmask");
    let mask = "program-options {\n        {\n          name \"LCaseMask\",\n          value query-mask \
                {\n            locations {\n              packed-int {\n                {\n                  \
                from 29,\n                  to 49,\n                  id genbank {\n                    \
                accession \"AAA00001\",\n                    version 1\n                  }\n                \
                }\n              }\n            },\n            frame notset\n          }\n        },";
    for (plain, masked) in [
        ("service \"plain\"", "service \"delta_blast\""),
        ("program-options {", mask),
        ("value integer 2\n", "value integer 1\n"),
    ] {
        let at = match plain {
            "value integer 2\n" => text.find("SubjectMaskingType").unwrap(),
            _ => 0,
        };
        let (before, after) = text.split_at(at);
        assert!(after.contains(plain), "{plain}");
        text = before.to_owned() + &after.replacen(plain, masked, 1);
    }
    let counts = report_of(&text, "6 sseqid nident");
    assert_eq!(counts, "gb|AAA00001.1|\t70\ngb|AAA00002.1|\t67\n");
    let lost = "does not hold the sequence of gb|AAA00001.1| ";
    for (whole, changed) in [
        ("value int 49", "value int 47"),
        ("value int 49", "value int 55"),
        ("value int 46", "value int 67"),
        ("service \"delta_blast\"", "service \"plain\""),
        (
            "accession \"AAA00001\",\n                    version 1",
            "accession \"AAA00003\",\n                    version 1",
        ),
    ] {
        let changed = text.replacen(whole, changed, 1);
        assert_ne!(changed, text);
        assert_refused(&changed, &FORMATS, lost);
    }
}

// Two searches, each of a query `Query_1`; psiblast with two queries `lcl|qa`, two rounds each; the
// two rounds of one query of deltablast. The ids match in all three: only the rounds are one report.
#[test]
fn a_report_holds_the_rounds_of_one_query_alone() {
    let two = |title: &str| vec![title.to_owned(); 2];
    assert_eq!(
        reported_queries(&archive("own_join")),
        [["one first plain"], ["two second plain"]]
    );
    assert_eq!(
        reported_queries(&archive_with_db("own_two")),
        [two("first title"), two("second title")]
    );
    assert_eq!(
        reported_queries(&archive_with_db("own_dl")),
        [two("the user query")]
    );
    // Two PSSMs one after the other, of two queries: the letters tell them apart.
    let start = "Blast4-archive ::=";
    let text = archive_with_db("own_two");
    let objects: Vec<&str> = text.split(start).skip(1).collect();
    assert_eq!(objects.len(), 4);
    let pssms = [objects[1], objects[3]].map(|object| format!("{start}{object}"));
    assert_eq!(
        reported_queries(&pssms.concat()),
        [["first title"], ["second title"]]
    );
    // deltablast -query_loc 6-35 -lcase_masking: the PSSM holds the 30 letters searched, `X` for one.
    let mut text = archive_with_db("own_dl");
    for (whole, cut) in [
        ("length 30", "length 35"),
        ("ncbieaa \"INPF", "ncbieaa \"AAAAAINPF"),
        ("ncbistdaa '090D0E06", "ncbistdaa '090D1506"),
        (
            "      format-options {",
            "      program-options {\n        {\n          name \"RequiredStart\",\n          value \
             integer 5\n        },\n        {\n          name \"RequiredEnd\",\n          value \
             integer 34\n        }\n      },\n      format-options {",
        ),
    ] {
        assert!(text.contains(whole), "{whole}");
        text = text.replacen(whole, cut, 1);
    }
    assert_eq!(reported_queries(&text), [two("the user query")]);
    // The range is the object's own, not that of the file's first search.
    let whole = archive_with_db("own_dl");
    for file in [whole.clone() + &text, text.clone() + &whole] {
        let reports = [two("the user query"), two("the user query")];
        assert_eq!(reported_queries(&file), reports);
    }
    let elsewhere = text.replacen("value integer 5\n", "value integer 4\n", 1);
    assert_ne!(elsewhere, text);
    assert_eq!(reported_queries(&elsewhere).len(), 2);
}

fn assert_ends(text: &str, formats: &[&str], message: &str) {
    for format in formats {
        let (status, written, err) = formatted(text, format);
        assert_eq!(status, 1, "{format} ({written} bytes): {err}");
        assert!(err.contains(message), "{format}: {err}");
    }
}

// The second hit's id, gnl|PIG|abc, is in the database, and NCBI's lookup of it throws: its reports
// lose the hit with exit status 0. A report that reads the hit is refused, a table that does not
// is written, and so is every report where a load before registered the id (pig_row).
#[test]
fn a_hit_on_whose_id_the_lookup_throws_is_not_left_out() {
    let text = archive_with_db("pig_rowac");
    let message = "Seq-id NCBI BLAST+'s lookup in the database fails";
    let formats = [
        "0",
        "2",
        "5",
        "15",
        "16",
        "18",
        "6",
        "7",
        "10",
        "6 stitle",
        "6 slen",
        "6 sseq",
        "6 evalue sallseqid",
    ];
    assert_ends(&text, &formats, message);
    assert_written(&text, &["6 evalue", "6 qseqid qstart", "11", "12"]);
    assert_ends(&archive_with_db("pig_bn1"), &["17"], message);
    let registered = archive_with_db("pig_row");
    assert_written(&registered, &["0", "5", "15", "18", "6", "6 stitle"]);
}

// A hit whose id the database does not hold, after one that was found: NCBI's row has the titles,
// the taxonomy and the ids of `sall*` of the hit before.
#[test]
fn a_row_does_not_show_the_values_of_the_hit_before() {
    let text = archive_with_db("pig_rowac");
    let (before, second) = text.split_at(text.rfind("general {").unwrap());
    let (_, after) = second.split_once('}').unwrap();
    let text = format!("{before}local str \"nowhere\"{after}");
    let message = "the ids, titles or taxonomy of the hit before";
    for fields in [
        "stitle",
        "salltitles",
        "staxids",
        "sscinames",
        "sallseqid",
        "sallacc",
    ] {
        assert_ends(&text, &[&format!("6 evalue {fields}")], message);
        assert_ends(&text, &[&format!("6 sseqid {fields}")], message);
    }
    assert_written(&text, &["6 evalue", "6 sseqid evalue", "0", "5"]);
}

/// `own_hit_alone` with its first query alone.
fn one_location() -> String {
    let text = own_hit_alone();
    let end = text.find("subject sequences").unwrap();
    let queries = &text[..end];
    let cut = queries.rfind("int {").unwrap();
    let first = queries[..cut].trim_end().trim_end_matches(',');
    format!("{first} }}, {}", &text[end..])
}

// One search twice in a file is one report, as NCBI writes it, where the whole query and its masks
// are equal and the program is one: a query record (own_join's first search), a location of a
// `-subject` record, one of a database's sequence.
#[test]
fn a_report_holds_the_searches_of_an_equal_query() {
    let joined = archive("own_join");
    let first = &joined[..joined.rfind("Blast4-archive").unwrap()];
    let title = "one first plain".to_owned();
    let twice = |other: &str| reported_queries(&format!("{first}{other}"));
    assert_eq!(twice(first), [[title.clone(), title.clone()]]);
    let apart = [[title.clone()], [title]];
    assert!(first.contains("from 20,"));
    assert_eq!(twice(&first.replacen("from 20,", "from 21,", 1)), apart);
    assert!(first.contains("PEGAHGLEAP"));
    let unlike = first.replacen("PEGAHGLEAP", "PEGAHGLEAA", 1);
    assert_eq!(
        twice(&unlike.replace("value int 60", "value int 59")),
        apart
    );
    assert!(first.contains("program \"blastp\""));
    let program = first.replacen("program \"blastp\"", "program \"tblastn\"", 1);
    assert_eq!(twice(&program), apart);

    let located = one_location();
    let title = "one".to_owned();
    let twice = |other: &str| reported_queries(&format!("{located}{other}"));
    assert_eq!(twice(&located), [[title.clone(), title.clone()]]);
    let other = located.replacen("strand unknown", "strand plus", 1);
    assert_eq!(twice(&other), [[title.clone()], [title]]);

    let rounds = archive_with_db("own_loc");
    let title = "the query in the database".to_owned();
    assert_eq!(
        reported_queries(&format!("{rounds}{rounds}")),
        [vec![title; 4]]
    );
}

// Two archives in one file, the second a `-subject` search of another program: NCBI looks for its
// records in the first one's list, and takes the one of the same id there or writes the hit without
// letters. Its own records are read by its own options (genetic codes, matrix, ungapped HSPs one by
// one): the report of both holds the rows of each.
#[test]
fn a_later_search_of_another_program_is_read_by_its_own_options() {
    let rows = |text: &str, format: &str| -> Vec<String> {
        let report = report_of(text, format);
        let row = |line: &&str| {
            ["qseq", "hseq", "midline", "positive"]
                .iter()
                .any(|&key| line.contains(key))
        };
        report.lines().filter(row).map(str::to_owned).collect()
    };
    let mut unlike = Vec::new();
    for first in ["bp_subject", "6hd_split"] {
        for later in ["tn_subj", "bx_subj", "tx_subj", "bfstr_tx_mix"] {
            let (one, two) = (archive(first), archive(later));
            let both = one.clone() + &two;
            for format in ["5", "15", "16"] {
                let each = [rows(&one, format), rows(&two, format)].concat();
                let (_, _, err) = formatted(&both, format);
                if each.is_empty() || !err.is_empty() || rows(&both, format) != each {
                    unlike.push(format!("{first} {later} {format}: {err}"));
                }
            }
        }
    }
    assert!(unlike.is_empty(), "{unlike:#?}");
}
