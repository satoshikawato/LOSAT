//! Tests of the Seq-id model, decoder and printings against NCBI BLAST+ 2.17.0: the
//! databases, the definition lines blastdbcmd reads back and the id fields of blastp and
//! blastn reports in `LOSAT/tests/seqid` (`make_fixtures.py` there).

use std::collections::HashSet;
use std::path::PathBuf;

use super::ber::{decode_full_set, decode_full_set_in};
use super::defline_set::{alignment_line_id, compare, description_id, match_keys, Sic};
use super::label::{bare, content, fasta, first_gi, format_label};
use super::model::{
    Dbtag, GiimportId, IdPat, ObjectId, ParsedSeqId, PatentNumber, PatentSeqId, PdbSeqId, TextseqId,
};
use super::rank::{best_rank_score, find_best, text_score};
use super::{BlastDefline, DeflineSet};
use crate::blastinput::app::{FormatChoice, ReportFormat};
use crate::report::db_subject::ParsedSubject;
use crate::report::seqid::SeqId;
use crate::report::serial::asn_ber::AsnBinaryEncoder;
use crate::report::serial::asn_text::AsnTextEncoder;
use crate::report::serial::encoder::Encoder;
use crate::report::serial::json::JsonEncoder;
use crate::report::tabular::{
    TabularHsp, TabularQuery, TabularSpec, TabularSubject, TabularTaxonomy, TabularWriter,
};
use crate::seqdb::{SeqDb, SeqType};

fn fixture_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("seqid")
}

fn unescape(field: &str) -> String {
    let mut out = String::new();
    let mut chars = field.chars();
    while let Some(c) = chars.next() {
        if c != '\\' {
            out.push(c);
            continue;
        }
        match chars.next() {
            Some('t') => out.push('\t'),
            Some('n') => out.push('\n'),
            Some('\\') => out.push('\\'),
            other => panic!("bad escape {other:?} in {field:?}"),
        }
    }
    out
}

fn read_tsv(name: &str) -> Vec<Vec<String>> {
    let path = fixture_dir().join("expected").join(name);
    std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
        .lines()
        .map(|line| line.split('\t').map(unescape).collect())
        .collect()
}

fn text(bytes: &[u8]) -> String {
    String::from_utf8(bytes.to_vec()).expect("ASCII")
}

fn with<F: FnOnce(&mut Vec<u8>)>(f: F) -> String {
    let mut out = Vec::new();
    f(&mut out);
    text(&out)
}

fn open(name: &str, seqtype: SeqType) -> SeqDb {
    let base = fixture_dir().join("db").join(name);
    SeqDb::open(base.to_str().unwrap(), seqtype).unwrap_or_else(|e| panic!("{name}: {e}"))
}

fn sets(db: &SeqDb) -> Vec<DeflineSet> {
    (0..db.num_seqs())
        .map(|oid| db.defline_set(oid).unwrap_or_else(|e| panic!("{oid}: {e}")))
        .collect()
}

const DATABASES: [(&str, SeqType); 4] = [
    ("prot_ids", SeqType::Protein),
    ("nucl_ids", SeqType::Nucleotide),
    ("prot_extra", SeqType::Protein),
    ("variants", SeqType::Protein),
];

/// The fields of blastdbcmd `-outfmt "%o %i %a %g %T %e %t"` for one definition line.
fn blastdbcmd_fields(oid: u32, defline: &BlastDefline) -> Vec<String> {
    let best = defline.display_id().expect("an id");
    let gi = first_gi(&defline.ids);
    vec![
        oid.to_string(),
        with(|out| fasta(best, out)),
        with(|out| bare(best, out)),
        if gi == 0 {
            "N/A".to_string()
        } else {
            gi.to_string()
        },
        defline.taxid.unwrap_or(0).to_string(),
        defline
            .memberships
            .iter()
            .flatten()
            .map(|&m| i64::from(m))
            .sum::<i64>()
            .to_string(),
        defline.title.as_deref().map_or("N/A".to_string(), text),
    ]
}

fn check_deflines(name: &str, sets: &[(u32, DeflineSet)], expected: &[Vec<String>]) {
    let got: Vec<Vec<String>> = sets
        .iter()
        .flat_map(|(oid, set)| set.deflines.iter().map(|d| blastdbcmd_fields(*oid, d)))
        .collect();
    assert_eq!(got.len(), expected.len(), "{name}: definition lines");
    for (got, expected) in got.iter().zip(expected) {
        assert_eq!(got, expected, "{name}");
    }
}

#[test]
fn every_definition_line_reads_as_ncbis_blastdbcmd_reads_it() {
    for (name, seqtype) in DATABASES {
        let db = open(name, seqtype);
        assert!(db.has_parsed_seqids().unwrap(), "{name}");
        let sets: Vec<(u32, DeflineSet)> = sets(&db)
            .into_iter()
            .zip(0..)
            .map(|(s, o)| (o, s))
            .collect();
        check_deflines(name, &sets, &read_tsv(&format!("{name}.deflines.tsv")));
        for (oid, set) in &sets {
            for defline in &set.deflines {
                assert_eq!(
                    defline.replaced_title_bytes + defline.replaced_id_bytes,
                    0,
                    "{name} {oid}"
                );
            }
        }
    }
}

/// The records of `expected/18S_sample.ber`: ordinal id and the stored header record.
fn sample_18s() -> Vec<(u32, Vec<u8>)> {
    let bytes = std::fs::read(fixture_dir().join("expected").join("18S_sample.ber")).unwrap();
    let mut records = Vec::new();
    let mut rest = &bytes[..];
    while !rest.is_empty() {
        let oid = u32::from_be_bytes(rest[0..4].try_into().unwrap());
        let len = u32::from_be_bytes(rest[4..8].try_into().unwrap()) as usize;
        records.push((oid, rest[8..8 + len].to_vec()));
        rest = &rest[8 + len..];
    }
    records
}

#[test]
fn the_18s_sample_reads_as_ncbis_blastdbcmd_reads_it() {
    let sets: Vec<(u32, DeflineSet)> = sample_18s()
        .into_iter()
        .map(|(oid, record)| (oid, decode_full_set(&record).unwrap()))
        .collect();
    assert_eq!(sets.len(), 26);
    check_deflines("18S sample", &sets, &read_tsv("18S_sample.deflines.tsv"));
    let first = &sets[0].1.deflines[0];
    assert_eq!(first.memberships.as_deref(), Some(&[4][..]));
    assert_eq!(first.taxid, Some(4956));
    assert_eq!(
        sets.iter()
            .find(|(oid, _)| *oid == 1479)
            .unwrap()
            .1
            .deflines
            .len(),
        23
    );
}

/// The whole database 18S_fungal_sequences that NCBI distributes (3,905 sequences, 4,035
/// definition lines) against blastdbcmd's dump: run with `LOSAT_SEQID_18S_DB` (the
/// database's path without extension) and `LOSAT_SEQID_18S_DEFLINES` (the dump of
/// `blastdbcmd -entry all -outfmt '%o%%%i%%%a%%%g%%%T%%%e%%%t'`).
#[test]
#[ignore = "needs NCBI's 18S_fungal_sequences database (LOSAT_SEQID_18S_DB)"]
fn the_whole_distributed_18s_database_reads_as_ncbis_blastdbcmd_reads_it() {
    let base = std::env::var("LOSAT_SEQID_18S_DB").expect("LOSAT_SEQID_18S_DB");
    let dump = std::env::var("LOSAT_SEQID_18S_DEFLINES").expect("LOSAT_SEQID_18S_DEFLINES");
    let expected: Vec<Vec<String>> = std::fs::read_to_string(dump)
        .unwrap()
        .lines()
        .map(|line| line.splitn(7, '%').map(str::to_string).collect())
        .collect();
    let db = SeqDb::open(&base, SeqType::Nucleotide).unwrap();
    assert!(db.has_parsed_seqids().unwrap());
    let sets: Vec<(u32, DeflineSet)> = sets(&db)
        .into_iter()
        .zip(0..)
        .map(|(s, o)| (o, s))
        .collect();
    assert_eq!(sets.len(), 3905);
    check_deflines("18S", &sets, &expected);
}

/// `BeginContainer`-free BER of one Seq-id as NCBI's writer gives it (`MSerial_AsnBinary`).
fn ber(id: &ParsedSeqId) -> Vec<u8> {
    let mut out = Vec::new();
    let mut enc = AsnBinaryEncoder::new(&mut out);
    SeqId::Db(id).write(&mut enc);
    assert_eq!(enc.error(), None);
    out
}

fn contains(haystack: &[u8], needle: &[u8]) -> bool {
    haystack
        .windows(needle.len())
        .any(|window| window == needle)
}

#[test]
fn every_seq_id_encodes_as_makeblastdb_stored_it() {
    let mut records: Vec<(String, Vec<u8>)> = Vec::new();
    for (name, seqtype) in DATABASES {
        let db = open(name, seqtype);
        for (at, volume) in db.volumes().iter().enumerate() {
            assert_eq!(at, 0);
            for oid in 0..volume.num_oids() {
                records.push((format!("{name} {oid}"), volume.header_bytes(oid).unwrap()));
            }
        }
    }
    for (oid, record) in sample_18s() {
        records.push((format!("18S {oid}"), record));
    }
    let mut ids = 0;
    for (what, record) in &records {
        let set = decode_full_set(record).unwrap();
        for id in set.ids() {
            assert!(contains(record, &ber(id)), "{what}: {id:?}");
            ids += 1;
        }
    }
    assert!(ids > 150, "{ids}");
}

/// The columns `sseqid sallseqid sacc saccver sallacc sgi sallgi stitle salltitles staxid staxids`
/// of one database sequence as the reports make them: the ids and titles of
/// `report::db_subject::ParsedSubject` (`tabular_ids`, `tabular_gi`, `all_tabular_ids`, the titles
/// of its definition lines), its `TabularTaxonomy::of_deflines`, written by the tabular writer
/// (`TabularWriter::row`). `None` for a sequence that LOSAT refuses to show (`ParsedSubject::new`,
/// `tabular_ids`, `all_tabular_ids`); `match_rows` still fails when no sequence gives an NCBI row.
fn tabular_row(set: &DeflineSet, protein: bool) -> Option<Vec<String>> {
    let subject = ParsedSubject::new(set.clone()).ok()?;
    let [id, accession, accession_version] = subject.tabular_ids(protein).ok()??;
    let all_ids = subject.all_tabular_ids(protein).ok()?.ids;
    let titles: Vec<&[u8]> = subject
        .deflines()
        .iter()
        .map(|defline| defline.title.as_deref().unwrap_or_default())
        .collect();
    let taxonomy = TabularTaxonomy::of_deflines(subject.deflines());
    let spec = TabularSpec::of_app(
        ReportFormat::Tabular,
        &FormatChoice {
            number: 6,
            spec:
                b"sseqid sallseqid sacc saccver sallacc sgi sallgi stitle salltitles staxid staxids"
                    .to_vec(),
            delimiter: Vec::new(),
        },
        if protein {
            crate::report::archive::options::RequestKind::Blastp
        } else {
            crate::report::archive::options::RequestKind::Blastn
        },
    )
    .expect("the fields");
    let shown = TabularSubject {
        id: &id,
        accession: &accession,
        accession_version: &accession_version,
        gi: subject.tabular_gi(),
        all_ids: &all_ids,
        length: 0,
        titles: Some(&titles),
        taxonomy: &taxonomy,
        names: None,
        nucleotide: !protein,
        qcovs: -1,
        qcovus: -1,
        lookup: crate::report::tabular::SubjectLookup::Found,
        index: 0,
    };
    let hsp = TabularHsp {
        q_start: 1,
        q_end: 1,
        s_start: 1,
        s_end: 1,
        evalue: 0.0,
        bit_score: 0.0,
        score: 0,
        length: 1,
        gap_opens: 0,
        gaps: 0,
        num_ident: 1,
        engine_ident: 1,
        q_frame: 0,
        s_frame: 0,
        rows: None,
        ops: &[],
        qcovhsp: 100,
    };
    let mut out = Vec::new();
    let stop = TabularWriter::new(
        &spec,
        crate::blastinput::app::Program::Blastp,
        "BLASTP 2.17.0+",
        None,
    )
    .row(
        &mut out,
        &mut crate::report::tabular::TabularRows::default(),
        &TabularQuery::local(b"q", 1),
        &shown,
        None,
        &hsp,
    );
    assert_eq!(stop, None);
    let row = text(out.strip_suffix(b"\n").expect("one row"));
    Some(row.split('\t').map(str::to_string).collect())
}

const CASES: [(&str, &str, SeqType); 4] = [
    ("blastp_prot_ids", "prot_ids", SeqType::Protein),
    ("blastn_nucl_ids", "nucl_ids", SeqType::Nucleotide),
    ("blastp_prot_extra", "prot_extra", SeqType::Protein),
    ("blastp_variants", "variants", SeqType::Protein),
];

/// Matches each distinct NCBI row (one per subject: the reports have one HSP per subject,
/// and the queries repeat subjects) with the sequence whose computed row `computed` gives
/// it; a sequence matches at most one row.
fn match_rows<T: PartialEq + std::fmt::Debug>(
    case: &str,
    expected: Vec<T>,
    computed: impl Fn(usize) -> Option<T>,
    sequences: usize,
) -> Vec<usize> {
    let mut distinct: Vec<T> = Vec::new();
    for row in expected {
        if !distinct.contains(&row) {
            distinct.push(row);
        }
    }
    assert!(!distinct.is_empty(), "{case}");
    let rows: Vec<Option<T>> = (0..sequences).map(computed).collect();
    let mut matched = HashSet::new();
    distinct
        .iter()
        .map(|row| {
            let at = rows
                .iter()
                .position(|candidate| candidate.as_ref() == Some(row))
                .unwrap_or_else(|| panic!("{case}: no sequence gives {row:?}"));
            assert!(matched.insert(at), "{case}: sequence {at} gives two rows");
            at
        })
        .collect()
}

#[test]
fn tabular_id_and_title_fields_are_ncbis() {
    for (case, name, seqtype) in CASES {
        let sets = sets(&open(name, seqtype));
        let mut expected = read_tsv(&format!("{case}.fmt6.tsv"));
        for row in &mut expected {
            // Approved difference (line DBID, DECISIONS 5, Q2): NCBI prints the type of the
            // first id registered under the same accession key in the process (`dbj|`, from
            // another sequence); LOSAT prints the definition line's own `gb|`.
            if row[0] == "gi|1515|dbj|AB000015.1|" {
                row[0] = "gi|1515|gb|AB000015.1|".to_string();
            }
        }
        let protein = seqtype == SeqType::Protein;
        match_rows(
            case,
            expected,
            |oid| tabular_row(&sets[oid], protein),
            sets.len(),
        );
    }
}

/// Outfmt 5 `Hit_id`, `Hit_def` and `Hit_accession` of one sequence.
fn xml_row(set: &DeflineSet) -> Vec<String> {
    let (id, mut def) = set.hit_id_and_def(true);
    if def.is_empty() {
        def = b"No definition line".to_vec();
    }
    let aln = set.alignment_id().unwrap();
    let target = &set.deflines[set.bioseq_defline(aln).unwrap()].ids;
    let best = find_best(target, text_score).unwrap();
    vec![
        text(&id),
        text(&def),
        with(|out| format_label(best, false, out)),
    ]
}

/// A Seq-id in ASN.1 text (outfmt 8, blastdbcmd `%d`) with white space collapsed.
fn asn_text(id: &ParsedSeqId) -> String {
    let mut out = Vec::new();
    let mut enc = AsnTextEncoder::new(&mut out);
    enc.begin_document("Seq-id");
    SeqId::Db(id).write(&mut enc);
    enc.end_document();
    assert_eq!(enc.error(), None);
    let text = text(&out);
    let text = text.strip_prefix("Seq-id ::= ").expect("a document");
    text.split_whitespace().collect::<Vec<_>>().join(" ")
}

/// A Seq-id in JSON (outfmt 12) without the white space outside strings.
fn json_text(id: &ParsedSeqId) -> String {
    let mut out = Vec::new();
    let mut enc = JsonEncoder::new(&mut out);
    enc.begin_document("Seq-id");
    SeqId::Db(id).write(&mut enc);
    enc.end_document();
    assert_eq!(enc.error(), None);
    let (mut compact, mut in_string, mut escaped) = (String::new(), false, false);
    for c in text(&out).chars() {
        if in_string {
            in_string = escaped || c != '"';
            escaped = !escaped && c == '\\';
        } else if c == '"' {
            in_string = true;
        } else if c.is_whitespace() {
            continue;
        }
        compact.push(c);
    }
    // `{"Seq_id":<value>}`: the value.
    let value = &compact[compact.find(':').expect("a key") + 1..];
    value.strip_suffix('}').expect("a document").to_string()
}

#[test]
fn xml_hit_fields_and_alignment_ids_are_ncbis() {
    for (case, name, seqtype) in CASES {
        let sets = sets(&open(name, seqtype));
        let hits = read_tsv(&format!("{case}.fmt5.tsv"));
        match_rows(case, hits, |oid| Some(xml_row(&sets[oid])), sets.len());
        // The Seq-align subject id of each hit in outfmt 8 and 12. NCBI's XML and outfmt 0
        // put consecutive Seq-aligns whose subject ids `Match` into one hit (`pdb|1ABC|` and
        // `pdb|1ABC|AA` of `variants`), so the hits are matched apart from the Seq-aligns.
        let aln_text = |oid: usize| sets[oid].alignment_id().map(|id| vec![asn_text(id)]);
        let aln_json = |oid: usize| sets[oid].alignment_id().map(|id| vec![json_text(id)]);
        let by_text = match_rows(
            case,
            read_tsv(&format!("{case}.fmt8.tsv")),
            aln_text,
            sets.len(),
        );
        let by_json = match_rows(
            case,
            read_tsv(&format!("{case}.fmt12.tsv")),
            aln_json,
            sets.len(),
        );
        assert_eq!(
            by_text, by_json,
            "{case}: outfmt 8 and 12 name the same sequences"
        );
    }
}

#[test]
fn every_seq_id_writes_as_ncbis_blastdbcmd_writes_it() {
    for (name, seqtype) in DATABASES {
        let sets = sets(&open(name, seqtype));
        let rows = read_tsv(&format!("{name}.asn.tsv"));
        let stored: usize = sets.iter().map(|set| set.ids().count()).sum();
        assert_eq!(rows.len(), stored, "{name}: Seq-ids");
        for row in rows {
            let [oid, line, at, expected] = &row[..] else {
                panic!("{name}: {row:?}");
            };
            let (oid, line, at): (usize, usize, usize) = (
                oid.parse().unwrap(),
                line.parse().unwrap(),
                at.parse().unwrap(),
            );
            let id = &sets[oid].deflines[line].ids[at];
            assert_eq!(&asn_text(id), expected, "{name} {oid} {line} {at}");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:340-359
// (`s_WrapOutputLine`: a title of more than 60 bytes gets an end of line after the first
// white space at or after each multiple of 60).
fn wrap60(title: &str) -> String {
    let bytes = title.as_bytes();
    if bytes.len() <= 60 {
        return title.to_string();
    }
    let mut out = String::new();
    let mut do_wrap = false;
    for (i, &c) in bytes.iter().enumerate() {
        if i > 0 && i % 60 == 0 {
            do_wrap = true;
        }
        out.push(c as char);
        if do_wrap && c.is_ascii_whitespace() {
            out.push('\n');
            do_wrap = false;
        }
    }
    out
}

/// The definition-line block of the outfmt 0 alignment of one sequence: every definition
/// line with its id (`alignment_line_id`) and title; an empty title is the subject Bioseq's
/// (its target definition line's), `unnamed protein product` for an empty protein one.
fn block(set: &DeflineSet, protein: bool, show_gis: bool) -> String {
    let aln = set.alignment_id().unwrap();
    let bioseq_title = set.deflines[set.bioseq_defline(aln).unwrap()]
        .title
        .clone()
        .unwrap_or_default();
    let mut lines = Vec::new();
    for (i, defline) in set.deflines.iter().enumerate() {
        let mut title = defline.title.clone().unwrap_or_default();
        if title.is_empty() {
            title = bioseq_title.clone();
        }
        if title.is_empty() && protein {
            title = b"unnamed protein product".to_vec();
        }
        let id = with(|out| alignment_line_id(defline, show_gis, false, out));
        let prefix = if i == 0 { ">" } else { " " };
        lines.push(format!("{prefix}{id} {}", wrap60(&text(&title))));
    }
    lines.join("\n")
}

#[test]
fn outfmt0_id_parts_are_ncbis() {
    for (case, name, seqtype) in CASES {
        let protein = seqtype == SeqType::Protein;
        let sets = sets(&open(name, seqtype));
        let mut checked = 0;
        for row in read_tsv(&format!("{case}.fmt0.tsv")) {
            let (kind, line) = (&row[0], &row[1]);
            let show_gis = kind.starts_with("show_gis");
            if kind.ends_with("_block") {
                let matching = sets
                    .iter()
                    .filter(|set| block(set, protein, show_gis) == *line)
                    .count();
                assert_eq!(matching, 1, "{case}: sequences that give the block\n{line}");
            } else {
                // The description: the id of `GetDisplayIds`, two spaces after `gi|N|`, then
                // the title of the subject Bioseq (truncated, then the scores).
                let found = sets.iter().any(|set| {
                    let aln = set.alignment_id().unwrap();
                    let shown = set.display_defline(aln).unwrap();
                    let defline = &set.deflines[shown.index];
                    let gi = if shown.found { defline.gi() } else { 0 };
                    let mut start = Vec::new();
                    let wrote_gi =
                        description_id(defline.display_id().unwrap(), gi, show_gis, &mut start);
                    if wrote_gi {
                        start.extend_from_slice(b"  ");
                    }
                    let mut title = set.deflines[set.bioseq_defline(aln).unwrap()]
                        .title
                        .clone()
                        .unwrap_or_default();
                    if title.is_empty() && protein {
                        title = b"unnamed protein product".to_vec();
                    }
                    start.extend_from_slice(&title[..title.len().min(10)]);
                    line.starts_with(&text(&start))
                });
                assert!(
                    found,
                    "{case}: no sequence gives the description line\n{line}"
                );
            }
            checked += 1;
        }
        assert!(checked > 10, "{case}: {checked}");
    }
}

fn textseq(accession: Option<&str>, name: Option<&str>, version: Option<i32>) -> TextseqId {
    TextseqId {
        name: name.map(|s| s.as_bytes().to_vec()),
        accession: accession.map(|s| s.as_bytes().to_vec()),
        release: None,
        version,
    }
}

/// Forms that no fixture holds (makeblastdb does not write them from FASTA), by NCBI's rules
/// cited in `label` and `rank`.
#[test]
fn printings_of_forms_without_a_fixture() {
    let giim = ParsedSeqId::Giim(GiimportId {
        id: 77,
        db: Some(b"embl".to_vec()),
        release: None,
    });
    assert_eq!(with(|o| fasta(&giim, o)), "gim|77");
    assert_eq!(with(|o| content(&giim, true, o)), "77");
    let nat = ParsedSeqId::NamedAnnotTrack(textseq(Some("na1"), None, Some(2)));
    assert_eq!(with(|o| fasta(&nat, o)), "nat|na1.2|");
    assert_eq!(with(|o| content(&nat, true, o)), "NA1.2");
    // A version 0: not in the FASTA form, `.0` in the content label.
    let zero = ParsedSeqId::Genbank(textseq(Some("ab1"), Some("LOC"), Some(0)));
    assert_eq!(with(|o| fasta(&zero, o)), "gb|ab1|LOC");
    assert_eq!(with(|o| content(&zero, true, o)), "AB1.0");
    assert_eq!(with(|o| content(&zero, false, o)), "AB1");
    // No accession: the name, not upper-cased, with the version when asked.
    let named = ParsedSeqId::Pir(textseq(None, Some("s1"), Some(3)));
    assert_eq!(with(|o| content(&named, true, o)), "s1.3");
    assert_eq!(with(|o| content(&named, false, o)), "s1");
    assert_eq!(with(|o| bare(&named, o)), "pir||s1");
    // A patent with an application number and a document type.
    let patent = ParsedSeqId::Patent(PatentSeqId {
        seqid: 4,
        cit: IdPat {
            country: b"JP".to_vec(),
            id: PatentNumber::AppNumber(b"2001-1".to_vec()),
            doc_type: Some(b"A".to_vec()),
        },
    });
    assert_eq!(with(|o| fasta(&patent, o)), "pat|JP|2001-1A|4");
    assert_eq!(with(|o| content(&patent, true, o)), "JP2001-1_4");
    // PDB chains: '|' and 0 in the FASTA form; a chain at or below ' ' leaves the label
    // without one; an unset chain reads as 32.
    let pdb = |chain| {
        ParsedSeqId::Pdb(PdbSeqId {
            mol: b"1XYZ".to_vec(),
            chain,
            rel: None,
            chain_id: None,
        })
    };
    assert_eq!(with(|o| fasta(&pdb(Some(i32::from(b'|'))), o)), "pdb|1XYZ|");
    assert_eq!(with(|o| fasta(&pdb(Some(0)), o)), "pdb|1XYZ| ");
    assert_eq!(with(|o| fasta(&pdb(None), o)), "pdb|1XYZ| ");
    assert_eq!(with(|o| content(&pdb(Some(32)), true, o)), "1XYZ");
    assert_eq!(with(|o| content(&pdb(Some(66)), true, o)), "1XYZ_B");
    // An unset chain: written only by JSON, which writes the defaults (DEFAULT 32).
    assert_eq!(asn_text(&pdb(None)), r#"pdb { mol "1XYZ" }"#);
    assert_eq!(
        json_text(&pdb(None)),
        r#"{"pdb":{"mol":"1XYZ","chain":32}}"#
    );
    assert_eq!(asn_text(&pdb(Some(32))), r#"pdb { mol "1XYZ", chain 32 }"#);
    // The formatter's label of a general id is its tag, of one with an empty tag `db:`.
    let general = |tag: &str| {
        ParsedSeqId::General(Dbtag {
            db: b"db1".to_vec(),
            tag: ObjectId::Str(tag.as_bytes().to_vec()),
        })
    };
    assert_eq!(with(|o| format_label(&general("x7"), true, o)), "x7");
    assert_eq!(with(|o| format_label(&general(""), true, o)), "db1:");
    // Ranks: TRACE after ti; a Textseq-id without version, accession or name ranks lower.
    let trace = ParsedSeqId::General(Dbtag {
        db: b"TRACE".to_vec(),
        tag: ObjectId::Id(1),
    });
    let ti = ParsedSeqId::General(Dbtag {
        db: b"ti".to_vec(),
        tag: ObjectId::Id(1),
    });
    assert_eq!((text_score(&ti), text_score(&trace)), (600, 605));
    assert_eq!(
        text_score(&ParsedSeqId::Other(textseq(None, None, None))),
        109
    );
    assert_eq!(best_rank_score(&ParsedSeqId::Gi(1)), 510);
    let ids = [trace.clone(), ti.clone()];
    assert_eq!(find_best(&ids, text_score), Some(&ti));
    assert_eq!(find_best(&ids[..1], text_score), Some(&trace));
    assert_eq!(find_best(&[], text_score), None);
}

/// `GetSeqIdString` of a Bioseq's ids (`label::seq_id_string`): the bare label of the best id by
/// `text_score`, nothing without ids.
#[test]
fn seq_id_string_is_the_bare_label_of_the_best_id() {
    let ids = |text: &str| -> Vec<ParsedSeqId> {
        crate::seqid::parse::parse_ids(text.as_bytes(), 0, &mut |_| {})
            .unwrap()
            .into_iter()
            .flatten()
            .collect()
    };
    let string = |text: &str| with(|o| super::label::seq_id_string(&ids(text), o));
    assert_eq!(string("gi|7|ref|NP_100001.1|"), "NP_100001.1");
    assert_eq!(string("lcl|Query_1"), "Query_1");
    // `GetBareId` writes a gi (as a prf or pir id) in its FASTA form.
    assert_eq!(string("gi|7"), "gi|7");
    assert_eq!(with(|o| super::label::seq_id_string(&[], o)), "");
}

// LOSAT's check that no two sequences of a database are taken for one (line DBID, ID4t fix 2b):
// every pair of ids that `compare` finds the same shares a key of `match_keys`.
#[test]
fn ids_that_compare_the_same_share_a_match_key() {
    let pdb = |mol: &str, chain: Option<i32>, chain_id: Option<&str>| {
        ParsedSeqId::Pdb(PdbSeqId {
            mol: mol.as_bytes().to_vec(),
            chain,
            rel: None,
            chain_id: chain_id.map(|id| id.as_bytes().to_vec()),
        })
    };
    let patent = |country: &str, number: PatentNumber, seqid: i32| {
        ParsedSeqId::Patent(PatentSeqId {
            seqid,
            cit: IdPat {
                country: country.as_bytes().to_vec(),
                id: number,
                doc_type: None,
            },
        })
    };
    let general = |db: &str, tag: ObjectId| {
        ParsedSeqId::General(Dbtag {
            db: db.as_bytes().to_vec(),
            tag,
        })
    };
    let ids = [
        ParsedSeqId::Genbank(textseq(Some("AB000015"), None, Some(1))),
        ParsedSeqId::Genbank(textseq(Some("AB000015"), None, Some(2))),
        ParsedSeqId::Embl(textseq(Some("ab000015"), None, None)),
        ParsedSeqId::Ddbj(textseq(Some("AB000016"), Some("LOCUS1"), None)),
        ParsedSeqId::Tpg(textseq(None, Some("locus1"), Some(3))),
        ParsedSeqId::Other(textseq(Some("NR_000001"), None, Some(1))),
        ParsedSeqId::Other(textseq(Some("nr_000001"), None, None)),
        ParsedSeqId::Swissprot(textseq(Some("P12345"), Some("NAME_HUMAN"), Some(1))),
        ParsedSeqId::Pir(textseq(None, Some("name_human"), None)),
        ParsedSeqId::Local(ObjectId::Str(b"5".to_vec())),
        ParsedSeqId::Local(ObjectId::Id(5)),
        ParsedSeqId::Local(ObjectId::Str(b"05".to_vec())),
        ParsedSeqId::Local(ObjectId::Str(b"Ab".to_vec())),
        ParsedSeqId::Local(ObjectId::Str(b"aB".to_vec())),
        general("db", ObjectId::Id(1)),
        general("DB", ObjectId::Str(b"1".to_vec())),
        general("db", ObjectId::Str(b"Tag".to_vec())),
        general("Db", ObjectId::Str(b"TAG".to_vec())),
        pdb("1ABC", None, None),
        pdb("1ABC", Some(65), Some("AA")),
        pdb("1ABC", Some(66), None),
        pdb("1abc", None, None),
        patent("us", PatentNumber::Number(b"123a".to_vec()), 1),
        patent("US", PatentNumber::Number(b"123A".to_vec()), 1),
        patent("US", PatentNumber::AppNumber(b"123A".to_vec()), 1),
        ParsedSeqId::Gi(7),
        ParsedSeqId::Gibbsq(7),
        ParsedSeqId::Gibbmt(7),
        ParsedSeqId::Giim(GiimportId {
            id: 7,
            db: None,
            release: None,
        }),
    ];
    let keys: Vec<HashSet<u64>> = ids
        .iter()
        .map(|id| {
            let mut keys = Vec::new();
            match_keys(id, &mut keys);
            assert!(!keys.is_empty(), "{id:?} has no key");
            keys.into_iter().collect()
        })
        .collect();
    let mut same = 0;
    for (a, a_keys) in ids.iter().zip(&keys) {
        for (b, b_keys) in ids.iter().zip(&keys) {
            if compare(a, b) == Sic::Yes {
                same += 1;
                assert!(!a_keys.is_disjoint(b_keys), "{a:?} and {b:?} share no key");
            }
        }
    }
    // Pairs other than an id with itself are among them (versions, case, alternatives, chains).
    assert!(same > ids.len() + 12, "{same}");
    // Distinct values have distinct keys.
    assert!(keys[0].is_disjoint(&keys[5]));
    assert!(keys[18].is_disjoint(&keys[21]));
    assert!(keys[25].is_disjoint(&keys[26]));
}

#[test]
fn seq_id_comparisons_follow_ncbi() {
    let gb = ParsedSeqId::Genbank(textseq(Some("AB000015"), None, Some(1)));
    let emb = ParsedSeqId::Embl(textseq(Some("ab000015"), None, None));
    let emb2 = ParsedSeqId::Embl(textseq(Some("AB000016"), None, None));
    let other = ParsedSeqId::Other(textseq(Some("AB000015"), None, Some(1)));
    assert_eq!(compare(&gb, &emb), Sic::Yes);
    assert_eq!(compare(&gb, &emb2), Sic::No);
    assert_eq!(compare(&gb, &other), Sic::Diff);
    let local = |tag| ParsedSeqId::Local(tag);
    assert_eq!(
        compare(
            &local(ObjectId::Str(b"5".to_vec())),
            &local(ObjectId::Id(5))
        ),
        Sic::Yes
    );
    assert_eq!(
        compare(
            &local(ObjectId::Str(b"05".to_vec())),
            &local(ObjectId::Id(5))
        ),
        Sic::No
    );
    assert_eq!(
        compare(
            &local(ObjectId::Str(b"Ab".to_vec())),
            &local(ObjectId::Str(b"aB".to_vec()))
        ),
        Sic::Yes
    );
    let general = |db: &str, tag: i32| {
        ParsedSeqId::General(Dbtag {
            db: db.as_bytes().to_vec(),
            tag: ObjectId::Id(tag),
        })
    };
    assert_eq!(compare(&general("db", 1), &general("DB", 1)), Sic::Yes);
    assert_eq!(compare(&general("db", 1), &general("db", 2)), Sic::No);
    assert_eq!(compare(&general("db", 1), &general("xx", 1)), Sic::Diff);
    // The Bioseq's definition line: the first id comparable with the target decides.
    let set = DeflineSet {
        deflines: vec![
            BlastDefline {
                ids: vec![ParsedSeqId::Gi(1), ParsedSeqId::Gi(2)],
                title: Some(Vec::new()),
                ..BlastDefline::default()
            },
            BlastDefline {
                ids: vec![ParsedSeqId::Gi(2)],
                title: Some(Vec::new()),
                ..BlastDefline::default()
            },
        ],
        utf8: false,
    };
    assert_eq!(set.bioseq_defline(&ParsedSeqId::Gi(2)), Some(1));
    assert_eq!(set.alignment_id(), Some(&ParsedSeqId::Gi(1)));
    let shown = set.display_defline(&ParsedSeqId::Gi(3)).unwrap();
    assert_eq!((shown.index, shown.found), (1, false));
}

/// Rewrites a BER encoding with indefinite lengths into definite lengths (NCBI's reader
/// reads both).
fn to_definite(data: &[u8]) -> Vec<u8> {
    fn length(out: &mut Vec<u8>, len: usize) {
        if len < 0x80 {
            out.push(len as u8);
        } else {
            let bytes = len.to_be_bytes();
            let skip = bytes.iter().take_while(|&&b| b == 0).count();
            out.push(0x80 | (bytes.len() - skip) as u8);
            out.extend_from_slice(&bytes[skip..]);
        }
    }
    fn value(data: &[u8], pos: &mut usize, out: &mut Vec<u8>) {
        let tag = data[*pos];
        *pos += 1;
        if tag & 0x20 != 0 && data[*pos] == 0x80 {
            *pos += 1;
            let mut inner = Vec::new();
            while data[*pos..*pos + 2] != [0, 0] {
                value(data, pos, &mut inner);
            }
            *pos += 2;
            out.push(tag);
            length(out, inner.len());
            out.extend_from_slice(&inner);
        } else {
            let first = data[*pos];
            *pos += 1;
            let len = if first < 0x80 {
                usize::from(first)
            } else {
                let n = usize::from(first - 0x80);
                let len = data[*pos..*pos + n]
                    .iter()
                    .fold(0, |a, &b| a << 8 | usize::from(b));
                *pos += n;
                len
            };
            out.push(tag);
            length(out, len);
            out.extend_from_slice(&data[*pos..*pos + len]);
            *pos += len;
        }
    }
    let mut out = Vec::new();
    let mut pos = 0;
    value(data, &mut pos, &mut out);
    assert_eq!(pos, data.len());
    out
}

// A constructed value with a definite length in the long form ends, for NCBI 2.17.0, one byte
// per length byte after the first before its content does (`ExpectIndefiniteLength` adds the
// length to the position before those bytes; probes c30 and c31 of RG-T5d,
// `T/t5d/impl/probe1`): the read fails at the end of the value.
#[test]
fn definite_lengths_read_as_ncbis_reader_reads_them() {
    // Every 18S record is longer than 127 bytes: its set has a length in the long form.
    for (oid, record) in sample_18s() {
        let definite = to_definite(&record);
        assert_ne!(definite, record);
        let error = decode_full_set(&definite).expect_err("long form");
        let exception = error.exception().expect("NCBI's report");
        assert!(
            exception
                .get_msg()
                .ends_with(b": EndOfContentsByte expected"),
            "18S {oid}: {error}"
        );
    }
    // Lengths in the short form read as indefinite ones: `local str "x"`, title `a`.
    let record = [
        0x30, 0x80, 0x30, 0x80, 0xa0, 0x80, 0x1a, 0x01, b'a', 0, 0, 0xa1, 0x80, 0x30, 0x80, 0xa0,
        0x80, 0xa1, 0x80, 0x1a, 0x01, b'x', 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    ];
    let definite = to_definite(&record);
    assert_ne!(definite[..], record[..]);
    assert_eq!(
        decode_full_set(&definite).unwrap(),
        decode_full_set(&record).unwrap()
    );
}

#[test]
fn damaged_records_are_errors() {
    let (_, record) = sample_18s().remove(0);
    let decoded = decode_full_set(&record).unwrap();
    assert_eq!(decode_full_set(&[]).unwrap(), DeflineSet::default());
    // Every record cut short is NCBI's error of its stream's end; a changed byte gives an error
    // or a value, never a panic.
    for (oid, record) in sample_18s() {
        for cut in 1..record.len() {
            let error = decode_full_set(&record[..cut]).expect_err("cut short");
            let exception = error.exception().expect("NCBI's report");
            // NCBI's text of the report (`ncbi_what`), whose class and code LOSAT's leaves out.
            let what = String::from_utf8_lossy(&exception.ncbi_what()).into_owned();
            assert!(
                what.contains("Error: (CSerialException::eEOF) ")
                    || what.contains("Error: (CEofException::eEof) "),
                "18S {oid} cut at {cut}: {error}"
            );
        }
        let mut changed = record.clone();
        for at in 0..record.len() {
            for byte in [0x00, 0x80, 0xff, record[at] ^ 0x01, record[at] ^ 0x20] {
                changed[at] = byte;
                let _ = decode_full_set(&changed);
            }
            changed[at] = record[at];
        }
    }
    // Bytes after the set are not read (NCBI's `EndOfRead`; probe c25 of RG-T5d).
    let mut longer = record.clone();
    longer.extend_from_slice(&[0x05, 0x00]);
    assert_eq!(decode_full_set(&longer).unwrap(), decoded);
    // A definition line without its Seq-id list: `30 80 30 80 a0 80 1a 01 x 00 00 00 00 00 00`.
    let no_seqid = [
        0x30, 0x80, 0x30, 0x80, 0xa0, 0x80, 0x1a, 0x01, b'x', 0, 0, 0, 0, 0, 0,
    ];
    let message = |record: &[u8]| {
        let error = decode_full_set(record).unwrap_err();
        let exception = error.exception().expect("NCBI's report");
        exception.text()
    };
    assert_eq!(
        message(&no_seqid),
        b"byte 11: member seqid expected ( at Blast-def-line-set.[].[])"
    );
    // An alternative 20 of Seq-id does not exist.
    let id = [
        0x30, 0x80, 0x30, 0x80, 0xa1, 0x80, 0x30, 0x80, 0xb4, 0x80, 0x02, 0x01, 0x01,
    ];
    assert_eq!(
        message(&id),
        b"error while reading seqid ( at Blast-def-line-set.[].[].seqid.[].[])"
    );
    // A title with bytes outside ' ' ..= '~' reads with '#' for each, and counts them.
    let title = [
        0x30, 0x80, 0x30, 0x80, 0xa0, 0x80, 0x1a, 0x03, b'a', 0xe9, 0x7f, 0, 0, 0xa1, 0x80, 0x30,
        0x80, 0xa0, 0x80, 0xa1, 0x80, 0x1a, 0x02, b'x', 0x01, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    ];
    let set = decode_full_set(&title).unwrap();
    let defline = &set.deflines[0];
    assert_eq!(defline.title.as_deref(), Some(&b"a##"[..]));
    assert_eq!(
        (defline.replaced_title_bytes, defline.replaced_id_bytes),
        (2, 1)
    );
    assert_eq!(
        defline.ids,
        [ParsedSeqId::Local(ObjectId::Str(b"x#".to_vec()))]
    );
    assert!(decoded.deflines[0].ids.len() == 2);
}

fn text_id(name: Option<&str>, acc: Option<&str>, version: Option<i32>) -> TextseqId {
    TextseqId {
        name: name.map(|s| s.as_bytes().to_vec()),
        accession: acc.map(|s| s.as_bytes().to_vec()),
        release: None,
        version,
    }
}

/// `GetLabel` of `eDefault` with `fLabel_Default` and `fLabel_UpperCase`, the label of
/// makeblastdb's duplicate check: the labels makeblastdb 2.17.0 printed in "Duplicate seq_ids are
/// found" (makedb-v5 survey B pd01-pd18, n06; S3b extra fixtures x_dup_*, x_hashvol_dup).
#[test]
fn duplicate_check_labels_are_makeblastdb_s() {
    let label = |id: &ParsedSeqId| with(|out| super::label::both_upper_version(id, out));
    let cases: Vec<(ParsedSeqId, &str)> = vec![
        (
            ParsedSeqId::Other(text_id(None, Some("np_000549"), Some(1))),
            "REF|NP_000549.1",
        ),
        (
            ParsedSeqId::Other(text_id(None, Some("NP_9"), None)),
            "REF|NP_9",
        ),
        (
            ParsedSeqId::Swissprot(TextseqId {
                release: Some(b"unreviewed".to_vec()),
                ..text_id(Some("HBA_HUMAN"), Some("P69905"), None)
            }),
            "SP|P69905",
        ),
        // No accession: the name is the secondary id.
        (
            ParsedSeqId::Genbank(text_id(Some("locus1"), None, None)),
            "GB|LOCUS1",
        ),
        // pir and prf: the name first.
        (
            ParsedSeqId::Pir(text_id(Some("s12345"), None, None)),
            "PIR|S12345",
        ),
        (
            ParsedSeqId::Prf(text_id(Some("1234567A"), Some("X"), None)),
            "PRF|1234567A",
        ),
        (
            ParsedSeqId::Local(ObjectId::Str(b"abc".to_vec())),
            "LCL|ABC",
        ),
        (ParsedSeqId::Local(ObjectId::Id(123)), "LCL|123"),
        (
            ParsedSeqId::General(Dbtag {
                db: b"BL_ORD_ID".to_vec(),
                tag: ObjectId::Id(6),
            }),
            "GNL|BL_ORD_ID|6",
        ),
        (
            ParsedSeqId::General(Dbtag {
                db: b"db".to_vec(),
                tag: ObjectId::Str(b"x".to_vec()),
            }),
            "GNL|DB|X",
        ),
        (
            ParsedSeqId::General(Dbtag {
                db: b"db".to_vec(),
                tag: ObjectId::Str(Vec::new()),
            }),
            "GNL|",
        ),
        (ParsedSeqId::Gi(42), "GI|42"),
        (
            ParsedSeqId::Pdb(PdbSeqId {
                mol: b"1abc".to_vec(),
                chain: Some(i32::from(b'a')),
                rel: None,
                chain_id: Some(b"a".to_vec()),
            }),
            "PDB|1ABC|a",
        ),
        (
            ParsedSeqId::Pdb(PdbSeqId {
                mol: b"3def".to_vec(),
                chain: Some(i32::from(b' ')),
                rel: None,
                chain_id: None,
            }),
            "PDB|3DEF",
        ),
        (
            ParsedSeqId::Patent(PatentSeqId {
                seqid: 1,
                cit: IdPat {
                    country: b"us".to_vec(),
                    id: PatentNumber::Number(b"1234567".to_vec()),
                    doc_type: None,
                },
            }),
            "PAT|US|1234567|1",
        ),
        (
            ParsedSeqId::Giim(GiimportId {
                id: 5,
                db: None,
                release: None,
            }),
            "GIM|5",
        ),
    ];
    for (id, expected) in cases {
        assert_eq!(label(&id), expected, "{id:?}");
    }
    // Bytes of 0x80 or more are kept (`NStr::ToUpper` of the C locale; S3b x_dup_nonascii).
    let mut out = Vec::new();
    super::label::both_upper_version(
        &ParsedSeqId::Local(ObjectId::Str(b"\xe9abc".to_vec())),
        &mut out,
    );
    assert_eq!(out, b"LCL|\xe9ABC");
}

/// `GetLabel` of `eContent` with `fLabel_GeneralDbIsContent`: a general id's tag without its
/// database, the accession without its version (the keys of `-taxid_map`).
#[test]
fn taxid_map_keys_drop_the_general_database_and_the_version() {
    let key = |id: &ParsedSeqId| with(|out| super::label::content_general_db_is_content(id, out));
    assert_eq!(
        key(&ParsedSeqId::General(Dbtag {
            db: b"mydb".to_vec(),
            tag: ObjectId::Str(b"tag2".to_vec()),
        })),
        "tag2"
    );
    assert_eq!(
        key(&ParsedSeqId::Other(text_id(
            None,
            Some("np_000551"),
            Some(3)
        ))),
        "NP_000551"
    );
    assert_eq!(
        key(&ParsedSeqId::Pdb(PdbSeqId {
            mol: b"1ABC".to_vec(),
            chain: Some(i32::from(b'A')),
            rel: None,
            chain_id: Some(b"A".to_vec()),
        })),
        "1ABC_A"
    );
    assert_eq!(key(&ParsedSeqId::Gi(777)), "777");
}

/// A pair of subjects of one weak family asks the search to resolve, not as a find of the other
/// role, and stays noted, in a copy of the scope too; the pairs are looked for only then.
#[test]
fn a_noted_pair_of_subjects_asks_the_search_to_resolve() {
    use super::id_scope::IdScope;
    let scope = IdScope::new();
    let ids = |text: &str| -> Vec<ParsedSeqId> {
        super::parse::parse_ids(text.as_bytes(), 0, &mut |_| {})
            .expect("the ids")
            .into_iter()
            .flatten()
            .collect()
    };
    let pair = [ids("gb|LOCUSV|"), ids("gb|LOCUSV.1|")];
    let untitled = || pair.iter().map(|ids| (&ids[..], false));
    assert!(!scope.resolves());
    assert!(scope.subject_pairs(untitled()).is_none());
    scope.note_subject_pair();
    scope.add_record(&ids("lcl|q1"), None, "query");
    for scope in [&scope, &scope.copy()] {
        assert!(scope.resolves() && !scope.differs());
        let pairs = scope.subject_pairs(untitled()).unwrap();
        assert!(pairs.untitled_refusal("BLASTP").is_some());
    }
}

/// `weak_keys` gives the ids that NCBI's scope matches weakly by an id (`GetMatchingHandles` with
/// `eAllowWeakMatch`) and `kind_keys` the keys by which such an id is found, in the directions
/// NCBI 2.17.0 showed a query read with `-parse_deflines` for a database sequence (probe of line
/// DBID N2c, `blastdb-ids-20261021/R/weak/p1.out`, cases q1 to q6).
#[test]
fn weak_keys_find_the_ids_that_ncbis_scope_matches_weakly() {
    use super::relation::{kind_keys, weak_keys};
    let text = |accession: Option<&str>, name: Option<&str>, version: Option<i32>| TextseqId {
        name: name.map(|name| name.as_bytes().to_vec()),
        accession: accession.map(|accession| accession.as_bytes().to_vec()),
        release: None,
        version,
    };
    let finds = |by: &ParsedSeqId, id: &ParsedSeqId| {
        let (mut weak, mut held) = (Vec::new(), Vec::new());
        weak_keys(by, &mut weak);
        kind_keys(id, &mut held);
        held.iter().any(|key| weak.contains(key))
    };
    let sp = |accession, name, version| ParsedSeqId::Swissprot(text(accession, name, version));
    let gb = |accession, version| ParsedSeqId::Genbank(text(Some(accession), None, version));
    let pir = |accession, name| ParsedSeqId::Pir(text(accession, name, None));
    let gb_name = |name| ParsedSeqId::Genbank(text(None, Some(name), None));
    // q1, q2: a name with an accession and the name alone, both ways, in any case.
    let named = sp(Some("P00001"), Some("NAME_B"), Some(1));
    assert!(finds(&named, &sp(None, Some("NAME_B"), None)));
    assert!(finds(&named, &sp(None, Some("name_b"), None)));
    assert!(finds(&sp(None, Some("NAME_B"), None), &named));
    // Two accessions: the scope compares them, not their names.
    assert!(!finds(&named, &sp(Some("P00002"), Some("NAME_B"), Some(1))));
    // q3, q4: an accession without a version finds its versions, not the other way.
    assert!(finds(&gb("CCC00020", None), &gb("CCC00020", Some(1))));
    assert!(finds(&gb("CCC00020", None), &gb("ccc00020", Some(2))));
    assert!(!finds(&gb("CCC00020", Some(1)), &gb("CCC00020", None)));
    assert!(!finds(&gb("CCC00020", Some(1)), &gb("CCC00020", Some(2))));
    // q5, q6: a `pir` accession alone finds that name alone, not the other way.
    assert!(finds(&pir(Some("ABCD"), None), &pir(None, Some("ABCD"))));
    assert!(!finds(&pir(None, Some("ABCD")), &pir(Some("ABCD"), None)));
    assert!(!finds(&gb("ABCD", None), &pir(None, Some("ABCD"))));
    // Only a name with nothing else: not `sp||ABCD`, whose release NCBI's reader sets (line RG-XT
    // probe x72l, case a_spq), nor a name with an accession.
    let reviewed = ParsedSeqId::Swissprot(TextseqId {
        release: Some(b"reviewed".to_vec()),
        ..text(None, Some("ABCD"), None)
    });
    assert!(finds(&pir(Some("abcd"), None), &gb_name("ABCD")));
    assert!(!finds(&pir(Some("ABCD"), None), &reviewed));
    assert!(!finds(
        &pir(Some("ABCD"), None),
        &pir(Some("WXYZ"), Some("ABCD"))
    ));
    // Other alternatives have no weak keys (their keys fold case and number forms already).
    let mut weak = Vec::new();
    weak_keys(&ParsedSeqId::Gi(777), &mut weak);
    assert!(weak.is_empty());
}

/// Whether NCBI's scope finds a query for a database sequence W, by W's Seq-id itself
/// (`scope_keys`: the exact handle, which for a name alone keeps the alternative and the release),
/// weakly (`weak_keys` against `kind_keys`: by name, NCBI's rule of releases) or not: the 13
/// relations of line RG-X item X7-1w's probe (NCBI BLAST+ 2.17.0, psiblast and deltablast with
/// `-parse_deflines`, `remaining-gaps-20261112/X/x2/x71w/PROBE.md`), then three that NCBI's code
/// gives without a probe (`seq_id_tree.cpp` 1064-1130 and 1355-1393). FASTA's `sp|` sets the
/// release "reviewed", `tr|` "unreviewed".
#[test]
fn the_scope_finds_a_query_by_name_with_ncbis_rule_of_releases() {
    use super::defline_set::scope_keys;
    use super::relation::{kind_keys, scope_finds, weak_keys};
    #[derive(Debug, PartialEq)]
    enum Found {
        Exact,
        Weak,
        Not,
    }
    let text = |accession: Option<&str>,
                version: Option<i32>,
                name: Option<&str>,
                release: Option<&str>| TextseqId {
        name: name.map(|name| name.as_bytes().to_vec()),
        accession: accession.map(|accession| accession.as_bytes().to_vec()),
        release: release.map(|release| release.as_bytes().to_vec()),
        version,
    };
    let refseq =
        |accession, version| ParsedSeqId::Other(text(Some(accession), version, None, None));
    let sp = |accession, version, name| {
        ParsedSeqId::Swissprot(text(accession, version, Some(name), Some("reviewed")))
    };
    let tr = |accession, version, name| {
        ParsedSeqId::Swissprot(text(accession, version, Some(name), Some("unreviewed")))
    };
    let gb =
        |accession, version, name| ParsedSeqId::Genbank(text(accession, version, Some(name), None));
    let found = |w: &ParsedSeqId, query: &ParsedSeqId| {
        let (mut own, mut held) = (Vec::new(), Vec::new());
        scope_keys(w, &mut own);
        scope_keys(query, &mut held);
        if own.iter().any(|key| held.contains(key)) {
            return Found::Exact;
        }
        let (mut weak, mut kinds) = (Vec::new(), Vec::new());
        weak_keys(w, &mut weak);
        kind_keys(query, &mut kinds);
        if kinds.iter().any(|key| weak.contains(key)) {
            Found::Weak
        } else {
            Found::Not
        }
    };
    let name = "NAMEA_HUMAN";
    let np = || refseq("NP_000001", Some(1));
    let rows = [
        ("R0none", refseq("ZP_999999", Some(1)), np(), Found::Not),
        ("R1own", np(), np(), Found::Exact),
        ("R2wver", refseq("NP_000001", None), np(), Found::Weak),
        ("R2dver", refseq("NP_000001", Some(2)), np(), Found::Not),
        ("R2rev", np(), refseq("NP_000001", None), Found::Not),
        (
            "R3name",
            sp(Some("P01001"), Some(1), name),
            sp(None, None, name),
            Found::Weak,
        ),
        (
            "R3rel",
            sp(Some("P01001"), Some(1), name),
            tr(None, None, name),
            Found::Not,
        ),
        (
            "R3gb",
            sp(Some("P01001"), Some(1), name),
            gb(None, None, name),
            Found::Not,
        ),
        (
            "R3x",
            gb(Some("AAA00001"), Some(1), name),
            sp(None, None, name),
            Found::Weak,
        ),
        (
            "R3tr",
            tr(Some("A0A001"), Some(1), name),
            tr(None, None, name),
            Found::Weak,
        ),
        (
            "R4nrel",
            sp(None, None, name),
            tr(None, None, name),
            Found::Not,
        ),
        (
            "R4nown",
            sp(None, None, "namea_human"),
            sp(None, None, name),
            Found::Exact,
        ),
        (
            "R4ngb",
            sp(None, None, name),
            gb(None, None, name),
            Found::Not,
        ),
        // Without a release, any release; "reviewed" also finds none in the Swiss-Prot tree; the
        // name alone of another alternative is another handle that the scope matches weakly.
        (
            "gb finds sp",
            gb(None, None, name),
            sp(None, None, name),
            Found::Weak,
        ),
        (
            "sp finds sp without a release",
            sp(None, None, name),
            ParsedSeqId::Swissprot(text(None, None, Some(name), None)),
            Found::Weak,
        ),
        (
            "emb finds gb",
            ParsedSeqId::Embl(text(None, None, Some(name), None)),
            gb(None, None, name),
            Found::Weak,
        ),
    ];
    for (relation, w, query, want) in &rows {
        assert_eq!(&found(w, query), want, "{relation}");
        assert_eq!(scope_finds(query, w), *want != Found::Not, "{relation}");
    }
}

/// `ScopeIndex::finds` looks a Bioseq up as NCBI's scope does (`x_GetSeqMatch`): a Bioseq of the
/// id itself first, else those that the id matches weakly. A versioned text Seq-id finds no Bioseq
/// of its accession without a version, nor of another version; one without a version finds its
/// own first, else every version (NCBI 2.17.0 rows of7_ver_db* of tests/blast_formatter, review
/// R1 of PR 1683, finding 1).
#[test]
fn scope_index_finds_the_id_itself_before_its_weak_matches() {
    use super::relation::{scope_finds, Finds, ScopeIndex};
    let text = |accession: &str, version: Option<i32>| TextseqId {
        name: None,
        accession: Some(accession.as_bytes().to_vec()),
        release: None,
        version,
    };
    let gb = |accession: &str, version| ParsedSeqId::Genbank(text(accession, version));
    let local = |tag: &[u8]| ParsedSeqId::Local(ObjectId::Str(tag.to_vec()));
    let mut index = ScopeIndex::default();
    index.add(0, &gb("AB000011", None));
    index.add(1, &gb("AB000011", Some(1)));
    index.add(2, &gb("AB000011", Some(2)));
    index.add(3, &local(b"seq1"));
    index.add(3, &gb("AB000099", Some(1)));
    assert_eq!(index.finds(&gb("AB000011", None)), Some(Finds::One(0)));
    assert_eq!(index.finds(&gb("ab000011", Some(1))), Some(Finds::One(1)));
    assert_eq!(index.finds(&gb("AB000011", Some(3))), None);
    assert_eq!(index.finds(&local(b"SEQ1")), Some(Finds::One(3)));
    assert_eq!(index.finds(&gb("AB000099", Some(1))), Some(Finds::One(3)));
    let mut versions = ScopeIndex::default();
    versions.add(0, &gb("AB000011", Some(1)));
    versions.add(1, &gb("AB000011", Some(2)));
    assert_eq!(versions.finds(&gb("AB000011", None)), Some(Finds::Several));
    assert_eq!(
        versions.finds(&gb("AB000011", Some(2))),
        Some(Finds::One(1))
    );
    assert!(!scope_finds(
        &gb("AB000011", None),
        &gb("AB000011", Some(1))
    ));
    assert!(scope_finds(&gb("AB000011", Some(1)), &gb("AB000011", None)));
    assert!(scope_finds(
        &gb("AB000011", Some(1)),
        &ParsedSeqId::Embl(text("AB000011", Some(1)))
    ));
    assert!(!scope_finds(
        &gb("AB000011", Some(1)),
        &gb("AB000011", Some(2))
    ));
}

/// Header records that NCBI BLAST+ 2.17.0's read fails on, each the record of OID 0 of a
/// database made by makeblastdb and then edited (RG-T5d probe 1, `remaining-gaps-20261112/T/t5d/
/// impl/probe1`, `build.py` names each edit): the case, the record, the program whose report is
/// given (`what`: segmasker, which writes `what()`; `dust`: dustmasker, the application's default
/// report of the exception), that report with `R` for NCBI's build tree, and blastdbcmd's text
/// (`GetMsg()` of the newest exception). The tag and value of each constructed type's start, the
/// unknown members and variants, the long lengths, the end of every kind of constructed value,
/// the members of Dbtag, Object-id and Textseq-id, a mandatory member left out, and the end of the
/// record at each kind of frame.
const NCBI_HEADER_FAILURES: [(&str, &str, &str, &str, &str); 57] = [
    (
        "c01",
        "31803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 216: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedTagValue() - byte 0: Unexpected tag: 17, expected: 16 ( at Blast-def-line-set.[])\n",
        "byte 0: Unexpected tag: 17, expected: 16",
    ),
    (
        "c02",
        "04803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 177: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedTagClassByte() - byte 0: unexpected tag: OctetString (4), should be constructed/None (32) ( at Blast-def-line-set.[])\n",
        "byte 0: unexpected tag: OctetString (4), should be constructed/None (32)",
    ),
    (
        "c03",
        "30803180a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 216: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedTagValue() - byte 2: Unexpected tag: 17, expected: 16 ( at Blast-def-line-set.[].[])\n",
        "byte 2: Unexpected tag: 17, expected: 16",
    ),
    (
        "c04",
        "3080a080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 177: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedTagClassByte() - byte 2: unexpected tag: contextspecific/constructed/0 (160), should be constructed/None (32) ( at Blast-def-line-set.[].[])\n",
        "byte 2: unexpected tag: contextspecific/constructed/0 (160), should be constructed/None (32)",
    ),
    (
        "c05",
        "30803080a7801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 1066: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedMember() - byte 6: unexpected member: [7], should be one of: title[0] seqid[1] taxid[2] memberships[3] links[4] other-info[5]  ( at Blast-def-line-set.[].[])\n",
        "byte 6: unexpected member: [7], should be one of: title[0] seqid[1] taxid[2] memberships[3] links[4] other-info[5] ",
    ),
    (
        "c06",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a0803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 1066: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedMember() - byte 34: unexpected member: [0], should be one of: title[0] seqid[1] taxid[2] memberships[3] links[4] other-info[5]  ( at Blast-def-line-set.[].[].title)\n",
        "byte 34: unexpected member: [0], should be one of: title[0] seqid[1] taxid[2] memberships[3] links[4] other-info[5] ",
    ),
    (
        "c07",
        "30803080a0801a80736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 398: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::ReadLengthLong() - byte 8: unexpected indefinite length\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eFormatError) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading title ( at Blast-def-line-set.[].[].title)\n",
        "error while reading title",
    ),
    (
        "c08",
        "30803080a0801a89736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 401: Error: (CSerialException::eOverflow) ncbi::CObjectIStreamAsnBinary::ReadLengthLong() - byte 8: length overflow\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eOverflow) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading title ( at Blast-def-line-set.[].[].title)\n",
        "error while reading title",
    ),
    (
        "c09",
        "30803080a0801a8100736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 405: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::ReadLengthLong() - byte 9: illegal length start\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eFormatError) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading title ( at Blast-def-line-set.[].[].title)\n",
        "error while reading title",
    ),
    (
        "c10",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080b4803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 1066: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedMember() - byte 38: unexpected member: [20], should be one of: local[0] gibbsq[1] gibbmt[2] giim[3] genbank[4] embl[5] pir[6] swissprot[7] patent[8] other[9] general[10] gi[11] ddbj[12] prf[13] pdb[14] tpg[15] tpe[16] tpd[17] gpipe[18] named-annot-track[19]  ( at [].[])\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eFormatError) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid.[].[])\n",
        "error while reading seqid",
    ),
    (
        "c11",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a18030808a803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 177: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedTagClassByte() - byte 36: unexpected tag: contextspecific/10 (138), should be contextspecific/constructed/0 (160) ( at [].[])\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eFormatError) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid.[].[])\n",
        "error while reading seqid",
    ),
    (
        "c12",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0800409424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 377: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedSysTagByte() - byte 42: unexpected tag: OctetString (4), should be: VisibleString (26)\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eFormatError) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading db ( at [].[].general.db)\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eFormatError) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid.[].[].general.db)\n",
        "error while reading seqid",
    ),
    (
        "c13",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080040100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 377: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedSysTagByte() - byte 59: unexpected tag: OctetString (4), should be: Integer (2) ( at [].[].general.tag.id)\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eFormatError) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid.[].[].general.tag.id)\n",
        "error while reading seqid",
    ),
    (
        "c14",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a580020100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 1066: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedMember() - byte 59: unexpected member: [5], should be one of: id[0] str[1]  ( at [].[].general.tag)\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eFormatError) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid.[].[].general.tag)\n",
        "error while reading seqid",
    ),
    (
        "c15",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a280a080020100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 1066: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedMember() - byte 57: unexpected member: [2], should be one of: db[0] tag[1]  ( at [].[].general.db)\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eFormatError) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid.[].[].general.db)\n",
        "error while reading seqid",
    ),
    (
        "c16",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000050000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 197: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedContinuation() - byte 83: EndOfContentsByte expected ( at Blast-def-line-set.[].[])\n",
        "byte 83: EndOfContentsByte expected",
    ),
    (
        "c17",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000050000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 197: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedContinuation() - byte 71: EndOfContentsByte expected ( at [])\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eFormatError) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid.[])\n",
        "error while reading seqid",
    ),
    (
        "c18",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000500000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 197: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedContinuation() - byte 69: EndOfContentsByte expected ( at [].[].general)\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eFormatError) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid.[].[].general)\n",
        "error while reading seqid",
    ),
    (
        "c19",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000005000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 197: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedContinuation() - byte 67: EndOfContentsByte expected ( at [].[].general)\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eFormatError) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid.[].[].general)\n",
        "error while reading seqid",
    ),
    (
        "c20",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000005",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 197: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedContinuation() - byte 85: EndOfContentsByte expected ( at Blast-def-line-set.[])\n",
        "byte 85: EndOfContentsByte expected",
    ),
    (
        "c21",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740500a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 197: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedContinuation() - byte 30: EndOfContentsByte expected ( at Blast-def-line-set.[].[].title)\n",
        "byte 30: EndOfContentsByte expected",
    ),
    (
        "c28",
        "30803080a0171a16736571432070726f7465696e2043206f662074657374a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 197: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedContinuation() - byte 30: EndOfContentsByte expected ( at Blast-def-line-set.[].[].title)\n",
        "byte 30: EndOfContentsByte expected",
    ),
    (
        "c29",
        "30803080a0191a16736571432070726f7465696e2043206f662074657374a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 197: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedContinuation() - byte 30: EndOfContentsByte expected ( at Blast-def-line-set.[].[].title)\n",
        "byte 30: EndOfContentsByte expected",
    ),
    (
        "c23",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a280020225860000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 606: Error: (CSerialException::eEOF) ncbi::CObjectIStream::HandleEOF() - byte 82:  Frame type= eFrameClassMember, Member name= taxid ( at Blast-def-line-set.[].[])\n",
        "byte 82:  Frame type= eFrameClassMember, Member name= taxid",
    ),
    (
        "c26",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 1037: Error: (CSerialException::eFormatError) ncbi::CObjectIStream::ExpectedMember() - byte 34: member seqid expected ( at Blast-def-line-set.[].[].taxid)\n",
        "byte 34: member seqid expected",
    ),
    (
        "d01",
        "30803080a0801a0b70726f7465696e206f6e650000a1803080a9803080a18004094e505f3030303030310000a38002010100000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 377: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedSysTagByte() - byte 31: unexpected tag: OctetString (4), should be: VisibleString (26)\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eFormatError) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading accession ( at [].[].other.accession)\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eFormatError) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid.[].[].other.accession)\n",
        "error while reading seqid",
    ),
    (
        "d02",
        "30803080a0801a0b70726f7465696e206f6e650000a1803080a9803080a1801a094e505f3030303030310000a38004010100000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 377: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedSysTagByte() - byte 46: unexpected tag: OctetString (4), should be: Integer (2)\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eFormatError) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading version ( at [].[].other.version)\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eFormatError) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid.[].[].other.version)\n",
        "error while reading seqid",
    ),
    (
        "d03",
        "30803080a0801a0b70726f7465696e206f6e650000a1803080a9803080a1801a094e505f3030303030310000a58002010100000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 1066: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedMember() - byte 46: unexpected member: [5], should be one of: name[0] accession[1] release[2] version[3]  ( at [].[].other.accession)\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eFormatError) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid.[].[].other.accession)\n",
        "error while reading seqid",
    ),
    (
        "n01",
        "30803080a0801a1173657143206e75636c656f7469646520430000a1803080aa803080a0800409424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000",
        "dust",
        "Error: (CSerialException::eFormatError) byte 37: unexpected tag: OctetString (4), should be: VisibleString (26)\nError: (CSerialException::eFormatError) error while reading db ( at [].[].general.db)\nError: (CSerialException::eFormatError) error while reading seqid ( at Blast-def-line-set.[].[].seqid.[].[].general.db)\nError: (106.16) Application's execution failed (CSerialException::eFormatError) byte 37: unexpected tag: OctetString (4), should be: VisibleString (26)\n",
        "error while reading seqid",
    ),
    (
        "n02",
        "30803080a0801a086e75636c206f6e650000a1803080a9803080a18004094e4d5f3030303030310000a38002010100000000000000000000a28002022586000000000000",
        "dust",
        "Error: (CSerialException::eFormatError) byte 28: unexpected tag: OctetString (4), should be: VisibleString (26)\nError: (CSerialException::eFormatError) error while reading accession ( at [].[].other.accession)\nError: (CSerialException::eFormatError) error while reading seqid ( at Blast-def-line-set.[].[].seqid.[].[].other.accession)\nError: (106.16) Application's execution failed (CSerialException::eFormatError) byte 28: unexpected tag: OctetString (4), should be: VisibleString (26)\n",
        "error while reading seqid",
    ),
    (
        "e01",
        "30803080a0801a16736571",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 606: Error: (CSerialException::eEOF) ncbi::CObjectIStream::HandleEOF() - byte 11:  Frame type= eFrameClassMember, Member name= title ( at Blast-def-line-set.[].[])\n",
        "byte 11:  Frame type= eFrameClassMember, Member name= title",
    ),
    (
        "e02",
        "308030",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 606: Error: (CSerialException::eEOF) ncbi::CObjectIStream::HandleEOF() - byte 3:  Frame type= eFrameClass, Object type= Blast-def-line ( at Blast-def-line-set.[].[])\n",
        "byte 3:  Frame type= eFrameClass, Object type= Blast-def-line",
    ),
    (
        "e03",
        "3080",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 606: Error: (CSerialException::eEOF) ncbi::CObjectIStream::HandleEOF() - byte 2:  Frame type= eFrameArrayElement ( at Blast-def-line-set.[])\n",
        "byte 2:  Frame type= eFrameArrayElement",
    ),
    (
        "e04",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 606: Error: (CSerialException::eEOF) ncbi::CObjectIStream::HandleEOF() - byte 32:  Frame type= eFrameClassMember, Member name= title ( at Blast-def-line-set.[].[])\n",
        "byte 32:  Frame type= eFrameClassMember, Member name= title",
    ),
    (
        "e05",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 606: Error: (CSerialException::eEOF) ncbi::CObjectIStream::HandleEOF() - byte 37:  Frame type= eFrameChoiceVariant ( at [].[])\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eEOF) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid.[].[])\n",
        "error while reading seqid",
    ),
    (
        "e06",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa80",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 606: Error: (CSerialException::eEOF) ncbi::CObjectIStream::HandleEOF() - byte 38:  Frame type= eFrameClass, Object type= Dbtag ( at [].[].general)\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eEOF) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid.[].[].general)\n",
        "error while reading seqid",
    ),
    (
        "e07",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a0800201000000000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 606: Error: (CSerialException::eEOF) ncbi::CObjectIStream::HandleEOF() - byte 70:  Frame type= eFrameArrayElement ( at [])\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eEOF) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid.[])\n",
        "error while reading seqid",
    ),
    (
        "e08",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a280020225860000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 606: Error: (CSerialException::eEOF) ncbi::CObjectIStream::HandleEOF() - byte 82:  Frame type= eFrameClassMember, Member name= taxid ( at Blast-def-line-set.[].[])\n",
        "byte 82:  Frame type= eFrameClassMember, Member name= taxid",
    ),
    (
        "e09",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a2800202258600000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 606: Error: (CSerialException::eEOF) ncbi::CObjectIStream::HandleEOF() - byte 84:  Frame type= eFrameArrayElement ( at Blast-def-line-set.[])\n",
        "byte 84:  Frame type= eFrameArrayElement",
    ),
    (
        "e10",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a280020225",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 606: Error: (CSerialException::eEOF) ncbi::CObjectIStream::HandleEOF() - byte 79:  Frame type= eFrameClassMember, Member name= taxid ( at Blast-def-line-set.[].[])\n",
        "byte 79:  Frame type= eFrameClassMember, Member name= taxid",
    ),
    (
        "e11",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a280020225860000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/util/strbuffer.cpp\", line 358: Error: (CEofException::eEof) ncbi::CIStreamBuffer::FillBuffer() - end of file\n    T0 \"R/src/serial/objistr.cpp\", line 604: Error: (CEofException::eEof) ncbi::CObjectIStream::HandleEOF() -  Frame type= eFrameArray, Object type= \n    T0 \"R/src/serial/objistr.cpp\", line 604: Error: (CEofException::eEof) ncbi::CObjectIStream::HandleEOF() -  Frame type= eFrameNamed, Object type= Blast-def-line-set\n",
        " Frame type= eFrameNamed, Object type= Blast-def-line-set",
    ),
    (
        "e12",
        "30803080a0801a0b70726f7465696e206f6e650000a1803080a9803080a1801a094e50",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 606: Error: (CSerialException::eEOF) ncbi::CObjectIStream::HandleEOF() - byte 35:  Frame type= eFrameClassMember, Member name= accession ( at [].[].other)\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eEOF) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid.[].[].other)\n",
        "error while reading seqid",
    ),
    (
        "e13",
        "30803080a0801a0b70726f7465696e206f6e650000a1803080a9803080",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 606: Error: (CSerialException::eEOF) ncbi::CObjectIStream::HandleEOF() - byte 29:  Frame type= eFrameClassMember ( at [].[].other)\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eEOF) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid.[].[].other)\n",
        "error while reading seqid",
    ),
    (
        "e14",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 606: Error: (CSerialException::eEOF) ncbi::CObjectIStream::HandleEOF() - byte 36:  Frame type= eFrameArrayElement ( at [])\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eEOF) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid.[])\n",
        "error while reading seqid",
    ),
    (
        "e15",
        "30",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/util/strbuffer.cpp\", line 358: Error: (CEofException::eEof) ncbi::CIStreamBuffer::FillBuffer() - end of file\n    T0 \"R/src/serial/objistr.cpp\", line 604: Error: (CEofException::eEof) ncbi::CObjectIStream::HandleEOF() -  Frame type= eFrameArray, Object type= \n    T0 \"R/src/serial/objistr.cpp\", line 604: Error: (CEofException::eEof) ncbi::CObjectIStream::HandleEOF() -  Frame type= eFrameNamed, Object type= Blast-def-line-set\n",
        " Frame type= eFrameNamed, Object type= Blast-def-line-set",
    ),
    (
        "e16",
        "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 606: Error: (CSerialException::eEOF) ncbi::CObjectIStream::HandleEOF() - byte 71:  Frame type= eFrameArray, Object type= \n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eEOF) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid)\n",
        "error while reading seqid",
    ),
    (
        "c30",
        "30803080a081181a16736571432070726f7465696e2043206f662074657374a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 197: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedContinuation() - byte 31: EndOfContentsByte expected ( at Blast-def-line-set.[].[].title)\n",
        "byte 31: EndOfContentsByte expected",
    ),
    (
        "c31",
        "308030814ea0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a2800202258600000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 197: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedContinuation() - byte 83: EndOfContentsByte expected ( at Blast-def-line-set.[].[])\n",
        "byte 83: EndOfContentsByte expected",
    ),
    // RG-T5d review l04: a member tag in the long form whose number is no member's
    // (`bf 20`, [32]); `byte N` at the tag's first byte.
    (
        "l04",
        "30803080bf20801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 1066: Error: (CSerialException::eFormatError) ncbi::CObjectIStreamAsnBinary::UnexpectedMember() - byte 7: unexpected member: [32], should be one of: title[0] seqid[1] taxid[2] memberships[3] links[4] other-info[5]  ( at Blast-def-line-set.[].[])\n",
        "byte 7: unexpected member: [32], should be one of: title[0] seqid[1] taxid[2] memberships[3] links[4] other-info[5] ",
    ),
    // l07: a long-form number that could pass 2^31 (`PeekLongTag`'s overflow).
    (
        "l07",
        "30803080bf8fffffff7f801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistrasnb.cpp\", line 161: Error: (CSerialException::eOverflow) ncbi::CObjectIStreamAsnBinary::PeekLongTag() - byte 4: tag number is too big: 33554431 ( at Blast-def-line-set.[].[])\n",
        "byte 4: tag number is too big: 33554431",
    ),
    // RG-T5d fix 1 le1-le7: the record ends inside a tag in the long form (after its first byte,
    // or after a byte with the high bit): `byte N` at the tag's first byte (`PeekTagByte` does
    // not move NCBI's stream), in the frame of the tag; in the outer two frames the
    // `CEofException` that `HandleEOF` rethrows.
    (
        "le1",
        "30803080bf",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 606: Error: (CSerialException::eEOF) ncbi::CObjectIStream::HandleEOF() - byte 4:  Frame type= eFrameClassMember ( at Blast-def-line-set.[].[])\n",
        "byte 4:  Frame type= eFrameClassMember",
    ),
    (
        "le2",
        "30803080bf8f",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 606: Error: (CSerialException::eEOF) ncbi::CObjectIStream::HandleEOF() - byte 4:  Frame type= eFrameClassMember ( at Blast-def-line-set.[].[])\n",
        "byte 4:  Frame type= eFrameClassMember",
    ),
    (
        "le3",
        "3f",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/util/strbuffer.cpp\", line 358: Error: (CEofException::eEof) ncbi::CIStreamBuffer::FillBuffer() - end of file\n    T0 \"R/src/serial/objistr.cpp\", line 604: Error: (CEofException::eEof) ncbi::CObjectIStream::HandleEOF() -  Frame type= eFrameArray, Object type= \n    T0 \"R/src/serial/objistr.cpp\", line 604: Error: (CEofException::eEof) ncbi::CObjectIStream::HandleEOF() -  Frame type= eFrameNamed, Object type= Blast-def-line-set\n",
        " Frame type= eFrameNamed, Object type= Blast-def-line-set",
    ),
    (
        "le4",
        "30803f90",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 606: Error: (CSerialException::eEOF) ncbi::CObjectIStream::HandleEOF() - byte 2:  Frame type= eFrameClass, Object type= Blast-def-line ( at Blast-def-line-set.[].[])\n",
        "byte 2:  Frame type= eFrameClass, Object type= Blast-def-line",
    ),
    (
        "le5",
        "30803080a0801a21686430207265636f72642030206f662074686520543564206461746162617365730000a1803080bf",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 606: Error: (CSerialException::eEOF) ncbi::CObjectIStream::HandleEOF() - byte 47:  Frame type= eFrameChoiceVariant ( at [].[])\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eEOF) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid.[].[])\n",
        "error while reading seqid",
    ),
    (
        "le6",
        "30803080a0801a21686430207265636f72642030206f662074686520543564206461746162617365730000a1803080bf85",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/serial/objistr.cpp\", line 606: Error: (CSerialException::eEOF) ncbi::CObjectIStream::HandleEOF() - byte 47:  Frame type= eFrameChoiceVariant ( at [].[])\n    T0 \"R/src/serial/member.cpp\", line 752: Error: (CSerialException::eEOF) ncbi::CMemberInfoFunctions::ReadWithSetFlagMember() - error while reading seqid ( at Blast-def-line-set.[].[].seqid.[].[])\n",
        "error while reading seqid",
    ),
    (
        "le7",
        "3f90",
        "what",
        "NCBI C++ Exception:\n    T0 \"R/src/util/strbuffer.cpp\", line 358: Error: (CEofException::eEof) ncbi::CIStreamBuffer::FillBuffer() - end of file\n    T0 \"R/src/serial/objistr.cpp\", line 604: Error: (CEofException::eEof) ncbi::CObjectIStream::HandleEOF() -  Frame type= eFrameArray, Object type= \n    T0 \"R/src/serial/objistr.cpp\", line 604: Error: (CEofException::eEof) ncbi::CObjectIStream::HandleEOF() -  Frame type= eFrameNamed, Object type= Blast-def-line-set\n",
        " Frame type= eFrameNamed, Object type= Blast-def-line-set",
    ),
];

/// `decode_full_set` fails where NCBI's object stream does, with its exception: place, code,
/// position and message, frames, backlogs and the chain's main text; the ordinal-id decoder of a
/// database without parsed Seq-ids gives the same exception.
#[test]
fn header_reads_fail_as_ncbis_object_stream_fails() {
    for (case, record, program, report, message) in NCBI_HEADER_FAILURES {
        let record: Vec<u8> = (0..record.len())
            .step_by(2)
            .map(|at| u8::from_str_radix(&record[at..at + 2], 16).unwrap())
            .collect();
        let error = decode_full_set(&record).expect_err(case);
        let exception = error
            .exception()
            .unwrap_or_else(|| panic!("{case}: {error}"));
        let report = report.replace(
            "\"R/",
            &format!("\"{}/", crate::ncbi_exception::NCBI_BUILD_ROOT),
        );
        // NCBI's report, and LOSAT's: NCBI's in LOSAT's words (`crate::wording::losat_bytes`).
        let losat = crate::wording::losat_bytes(report.as_bytes()).into_owned();
        match program {
            // NCBI's report, whose message with a position is in LOSAT's words there
            // (`NcbiException::text`): compared in LOSAT's words.
            "what" => {
                assert_eq!(
                    crate::wording::losat_bytes(&exception.ncbi_what()).into_owned(),
                    losat,
                    "{case}"
                );
                assert_eq!(exception.what(), losat, "{case}");
            }
            _ => assert_eq!(
                exception.report_default_ex(106, 16, "Application's execution failed"),
                losat,
                "{case}"
            ),
        }
        assert_eq!(exception.get_msg(), message.as_bytes(), "{case}");
        let path = std::path::Path::new("t.phr");
        match crate::seqdb::header::decode_deflines_as(&record, path, 0, true) {
            Err(error) if error.is_parsed_seqids() => {}
            Err(error) => assert_eq!(error.ncbi_exception(), Some(&exception), "{case}"),
            Ok(_) => panic!("{case}: the ordinal-id decoder reads the record"),
        }
    }
}

/// A hex record.
fn record_of(hex: &str) -> Vec<u8> {
    (0..hex.len())
        .step_by(2)
        .map(|at| u8::from_str_radix(&hex[at..at + 2], 16).unwrap())
        .collect()
}

/// The OID 0 record of the RG-T5d review's probe databases (`T/t5d/review/tools/build.py`,
/// `p.faa`, made by NCBI makeblastdb 2.17.0), without an edit.
const REVIEW_RECORD: &str = "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000";

/// A constructed tag in the long form (number 31 in its first byte, the number in the bytes
/// after: `PeekTag`, `PeekLongTag`) reads as its short form, in both decoders; NCBI 2.17.0 reads
/// these records with no message (RG-T5d review l01-l03, l05, l08: `3f 10` for the set or the
/// def-line, `bf 00` title, `bf 0a` general, `bf 02` taxid).
#[test]
fn long_form_tags_read_as_their_short_form() {
    let plain = record_of(REVIEW_RECORD);
    let want = decode_full_set(&plain).unwrap();
    let path = std::path::Path::new("t.phr");
    let want_ordinal = crate::seqdb::header::decode_deflines_as(&plain, path, 0, true).unwrap();
    for (case, record) in [
        ("l01", "3f10803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000"),
        ("l02", "30803f1080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000"),
        ("l03", "30803080bf00801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000"),
        ("l05", "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080bf0a803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000"),
        ("l08", "30803080a0801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000bf028002022586000000000000"),
        // A number in two bytes after the first (`bf 80 00`: 0).
        ("l03b", "30803080bf8000801a16736571432070726f7465696e2043206f6620746573740000a1803080aa803080a0801a09424c5f4f52445f49440000a180a080020100000000000000000000000000a28002022586000000000000"),
    ] {
        let record = record_of(record);
        assert_eq!(decode_full_set(&record).as_ref(), Ok(&want), "{case}");
        assert_eq!(
            crate::seqdb::header::decode_deflines_as(&record, path, 0, true).unwrap(),
            want_ordinal,
            "{case}"
        );
        assert_eq!(super::ber::utf8_string_path(&record), None, "{case}");
    }
}

/// A UTF8String where a VisibleString is expected reads as the VisibleString (NCBI's
/// `SERIAL_READ_ANY_VISIBLESTRING_TAG` 1), noted by both decoders; NCBI's warning names the
/// first such member in the order of its read (`GetStackTraceASN`, `.E` for each element), and
/// names none where its read fails before one (RG-T5d review u01, u04; fix 1 probe hsame, hmem).
#[test]
fn utf8_strings_read_with_the_member_of_ncbis_warning() {
    let plain = record_of(REVIEW_RECORD);
    let want = decode_full_set(&plain).unwrap();
    assert!(!want.utf8);
    assert_eq!(super::ber::utf8_string_path(&plain), None);
    let path = std::path::Path::new("t.phr");
    // u01: the title.
    let mut title = plain.clone();
    assert_eq!(title[6], 0x1a);
    title[6] = 0x0c;
    let set = decode_full_set(&title).unwrap();
    assert!(set.utf8);
    assert_eq!(set.deflines, want.deflines);
    let ordinal = crate::seqdb::header::decode_deflines_as(&title, path, 0, true).unwrap();
    assert!(ordinal.iter().all(|defline| defline.utf8));
    assert_eq!(
        super::ber::utf8_string_path(&title).as_deref(),
        Some("Blast-def-line-set.E.title")
    );
    assert_eq!(
        super::ber::utf8_string_warning(Some("blastdbcmd"), "Blast-def-line-set.E.title"),
        // NCBI's text in LOSAT's words (`crate::wording::losat_bytes`).
        &*crate::wording::losat_bytes(
            b"Warning: (803.10) [blastdbcmd] CObjectIStreamAsnBinary: UTF8String data for VisibleString member Blast-def-line-set.E.title, ASN.1 specification may need an update\n"
        )
    );
    // u04: a Textseq-id's accession of a database with parsed Seq-ids.
    let accession = record_of("30803080a0801a0b70726f7465696e206f6e650000a1803080a9803080a1800c094e505f3030303030310000a38002010100000000000000000000a28002022586000000000000");
    assert!(decode_full_set(&accession).unwrap().utf8);
    assert_eq!(
        super::ber::utf8_string_path(&accession).as_deref(),
        Some("Blast-def-line-set.E.seqid.E.other.accession")
    );
    // A UTF8String title before NCBI's failure at the seqid member's tag: the warning, then the
    // failure; a failure before the title: no warning.
    let mut before = title.clone();
    assert_eq!(before[32], 0xa1);
    before[32] = 0xa7;
    assert!(decode_full_set(&before).unwrap_err().exception().is_some());
    assert_eq!(
        super::ber::utf8_string_path(&before).as_deref(),
        Some("Blast-def-line-set.E.title")
    );
    let mut after = title;
    after[4] = 0xa7;
    assert!(decode_full_set(&after).unwrap_err().exception().is_some());
    assert_eq!(super::ber::utf8_string_path(&after), None);
}

/// A record with one line of one Seq-id is read into lists of exactly that room, and a line's two
/// Seq-ids too (a report holds the set of each reported subject), and `release_unused` cuts the
/// longer lists of the 18S sample, whose lines and Seq-ids stay as they are.
#[test]
fn a_kept_set_holds_no_unused_room() {
    let one = decode_full_set(&record_of(REVIEW_RECORD)).unwrap();
    assert_eq!((one.deflines.len(), one.deflines.capacity()), (1, 1));
    let ids = &one.deflines[0].ids;
    assert_eq!((ids.len(), ids.capacity()), (1, 1));
    let mut lines = 0;
    for (_, record) in sample_18s() {
        let read = decode_full_set(&record).unwrap();
        for line in read.deflines.iter().filter(|line| line.ids.len() == 2) {
            assert_eq!(line.ids.capacity(), 2, "two Seq-ids, before any cut");
        }
        let mut kept = read.clone();
        kept.deflines.reserve(3);
        for line in &mut kept.deflines {
            line.ids.reserve(3);
        }
        kept.release_unused();
        assert_eq!(kept, read);
        assert_eq!(kept.deflines.capacity(), kept.deflines.len());
        for line in &kept.deflines {
            assert_eq!(line.ids.capacity(), line.ids.len());
            lines = lines.max(line.ids.len());
        }
    }
    assert!(lines > 1, "a line with two Seq-ids");
}

/// `decode_full_set_in` over a set kept from other records gives what `decode_full_set` gives for
/// each record alone: the 18S sample (lines with memberships, taxids and two Seq-ids), the review
/// probe's record (a `general` id), a parsed `other` id with a UTF8String accession, a title and
/// an id with replaced bytes, a line without a title and the empty record, read in order, in
/// reverse and every one after every other; a record whose read fails (no Seq-id list, cut short)
/// gives the error it gives alone, and the record read next still reads as it reads alone.
#[test]
fn decodes_over_a_kept_set_give_each_records_own_set() {
    let mut records: Vec<Vec<u8>> = sample_18s().into_iter().map(|(_, record)| record).collect();
    records.push(record_of(REVIEW_RECORD));
    records.push(record_of("30803080a0801a0b70726f7465696e206f6e650000a1803080a9803080a1800c094e505f3030303030310000a38002010100000000000000000000a28002022586000000000000"));
    records.push(vec![
        0x30, 0x80, 0x30, 0x80, 0xa0, 0x80, 0x1a, 0x03, b'a', 0xe9, 0x7f, 0, 0, 0xa1, 0x80, 0x30,
        0x80, 0xa0, 0x80, 0xa1, 0x80, 0x1a, 0x02, b'x', 0x01, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    ]);
    // `local str "x"` without a title.
    records.push(vec![
        0x30, 0x80, 0x30, 0x80, 0xa1, 0x80, 0x30, 0x80, 0xa0, 0x80, 0xa1, 0x80, 0x1a, 0x01, b'x',
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    ]);
    records.push(Vec::new());
    let no_seqid = vec![
        0x30, 0x80, 0x30, 0x80, 0xa0, 0x80, 0x1a, 0x01, b'x', 0, 0, 0, 0, 0, 0,
    ];
    let cut = records[0][..records[0].len() / 2].to_vec();
    let alone: Vec<DeflineSet> = records
        .iter()
        .map(|record| decode_full_set(record).unwrap())
        .collect();
    assert!(alone
        .iter()
        .any(|set| set.deflines.iter().any(|line| line.title.is_none())));
    assert!(alone.iter().any(|set| set.utf8));
    let mut set = DeflineSet::default();
    let read = |at: usize, set: &mut DeflineSet| {
        decode_full_set_in(&records[at], set).unwrap();
        assert_eq!(*set, alone[at], "record {at}");
    };
    let count = records.len();
    for at in (0..count).chain((0..count).rev()) {
        read(at, &mut set);
    }
    for first in 0..count {
        for second in 0..count {
            read(first, &mut set);
            read(second, &mut set);
        }
    }
    for failing in [&no_seqid, &cut] {
        let want = decode_full_set(failing).unwrap_err();
        for at in 0..count {
            read(at, &mut set);
            assert_eq!(decode_full_set_in(failing, &mut set), Err(want.clone()));
            read(at, &mut set);
        }
    }
}

// A query and a subject record as NCBI's scope finds them (`IdScope::add_record`): a subject's id
// finds a query that has the id itself, else one that it matches weakly, in any of GenBank, EMBL
// and DDBJ, with NCBI's rule of releases; a query finds itself (review 1 of line RG-X item X7-1w,
// F2 and S2: probe cells P1e6, P1d6, P5, N1, P3, P4, R3rel, V3rel and R2rev, and the probe of
// fix round 1, `ref|NM_000001|` with `-subject` `ref|NM_000001.1|` in BLASTN).
#[test]
fn a_subject_is_one_sequence_with_a_query_that_ncbis_scope_finds_for_it() {
    use super::id_scope::{IdScope, RecordMark};
    let text = |accession: Option<&str>,
                version: Option<i32>,
                name: Option<&str>,
                release: Option<&str>| TextseqId {
        name: name.map(|name| name.as_bytes().to_vec()),
        accession: accession.map(|accession| accession.as_bytes().to_vec()),
        release: release.map(|release| release.as_bytes().to_vec()),
        version,
    };
    let name = |alternative: &str, name: &str, release: Option<&str>| {
        let id = text(None, None, Some(name), release);
        match alternative {
            "gb" => ParsedSeqId::Genbank(id),
            "emb" => ParsedSeqId::Embl(id),
            "dbj" => ParsedSeqId::Ddbj(id),
            _ => unreachable!("a GenBank, EMBL or DDBJ name"),
        }
    };
    let refseq =
        |accession: &str, version| ParsedSeqId::Other(text(Some(accession), version, None, None));
    let swissprot = |accession: Option<&str>, version, release| {
        ParsedSeqId::Swissprot(text(accession, version, Some("NAMEA_HUMAN"), Some(release)))
    };
    let mark = |letters: &[u8]| Some(RecordMark::new(b">x", true, letters, std::iter::empty()));
    // Whether `subject` is found as `query` (other records, `Collision::Differs`, which a search
    // resolves or refuses), in both orders of reading.
    let refused = |query: &ParsedSeqId, subject: &ParsedSeqId| {
        let orders = [
            [("query", query), ("subject", subject)],
            [("subject", subject), ("query", query)],
        ];
        let refused = orders.map(|order| {
            let scope = IdScope::default();
            order.iter().enumerate().any(|(n, (role, id))| {
                let letters: &[u8] = if n == 0 { b"MKV" } else { b"MKW" };
                matches!(
                    scope.add_record(std::slice::from_ref(*id), mark(letters), role),
                    super::id_scope::Collision::Differs { .. }
                )
            })
        });
        assert_eq!(refused[0], refused[1], "{query:?} / {subject:?}");
        refused[0]
    };
    let rows = [
        // The tree of GenBank, EMBL and DDBJ: one name, any letter case (P1e6, P1d6, P5, N1, P1g6).
        (
            name("gb", "LOCUSY", None),
            name("emb", "LOCUSY", None),
            true,
        ),
        (
            name("gb", "LOCUSY", None),
            name("dbj", "locusy", None),
            true,
        ),
        (
            name("dbj", "LOCUSY", None),
            name("gb", "LOCUSY", None),
            true,
        ),
        (name("gb", "LOCUSY", None), name("gb", "LOCUSY", None), true),
        (
            name("gb", "LOCUSY", None),
            name("emb", "LOCUSZ", None),
            false,
        ),
        // Releases: none finds any; one finds itself only.
        (
            name("gb", "LOCUSY", Some("r1")),
            name("emb", "LOCUSY", None),
            true,
        ),
        (
            name("gb", "LOCUSY", Some("r1")),
            name("emb", "LOCUSY", Some("r1")),
            true,
        ),
        (
            name("gb", "LOCUSY", Some("r1")),
            name("emb", "LOCUSY", Some("r2")),
            false,
        ),
        (
            name("gb", "LOCUSY", None),
            name("emb", "LOCUSY", Some("r2")),
            false,
        ),
        // A name with and without an accession, either way.
        (
            name("gb", "LOCUSY", None),
            ParsedSeqId::Genbank(text(Some("AAA00001"), Some(1), Some("LOCUSY"), None)),
            true,
        ),
        (
            ParsedSeqId::Genbank(text(Some("AAA00001"), Some(1), Some("LOCUSY"), None)),
            name("emb", "LOCUSY", None),
            true,
        ),
        // Swiss-Prot's releases (R3rel, V3rel: NCBI shows the subject's own record).
        (
            swissprot(None, None, "unreviewed"),
            swissprot(Some("P01001"), Some(1), "reviewed"),
            false,
        ),
        (
            swissprot(None, None, "reviewed"),
            swissprot(Some("A0A001"), Some(1), "unreviewed"),
            false,
        ),
        (
            swissprot(None, None, "reviewed"),
            swissprot(Some("P01001"), Some(1), "reviewed"),
            true,
        ),
        // An accession without a version finds its versions, not the other way (R2rev).
        (
            refseq("NP_000001", None),
            refseq("NP_000001", Some(1)),
            false,
        ),
        (
            refseq("NP_000001", Some(1)),
            refseq("NP_000001", None),
            true,
        ),
        (
            refseq("NP_000001", Some(1)),
            refseq("NP_000001", Some(2)),
            false,
        ),
    ];
    for (query, subject, want) in &rows {
        assert_eq!(refused(query, subject), *want, "{query:?} / {subject:?}");
    }
    // Two records of one role are not this check's (P3, P4).
    let scope = IdScope::default();
    for (n, id) in [name("gb", "LOCUSY", None), name("emb", "LOCUSY", None)]
        .iter()
        .enumerate()
    {
        let letters: &[u8] = if n == 0 { b"MKV" } else { b"MKW" };
        assert_eq!(
            scope.add_record(std::slice::from_ref(id), mark(letters), "subject"),
            super::id_scope::Collision::None
        );
    }
    // The same record in both roles is one record.
    let scope = IdScope::default();
    let id = name("gb", "LOCUSY", None);
    assert_eq!(
        scope.add_record(std::slice::from_ref(&id), mark(b"MKV"), "query"),
        super::id_scope::Collision::None
    );
    assert!(matches!(
        scope.add_record(std::slice::from_ref(&id), mark(b"MKV"), "subject"),
        super::id_scope::Collision::Shared(_)
    ));
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471 (cited at
// `IdScope::add_record`)
// Fix round 2 of line RG-X item X7-1w (probes fw and fs): NCBI's scope finds a `-subject`
// `ref|NP_000001|` as the query `ref|NP_000001.1|` (refused in every program; BLASTX and TBLASTN
// with their own text), not a `-subject` `ref|NP_000001.1|` beside the query `ref|NP_000001|`, which
// every program runs (BLASTX and TBLASTN stop at the report, `serial::seqalign::subject_remap_stop`).
#[test]
fn a_subject_found_as_a_query_is_refused_and_a_versioned_subject_beside_a_bare_query_runs() {
    use super::id_scope::{Collision, IdScope, RecordMark};
    let refseq = |version| {
        ParsedSeqId::Other(TextseqId {
            name: None,
            accession: Some(b"NP_000001".to_vec()),
            release: None,
            version,
        })
    };
    // The words of the refusal of `subject` found as `query` (`Collision::Differs`), where the
    // program refuses the find.
    let refused = |query: &ParsedSeqId, subject: &ParsedSeqId, program: &str| {
        let scope = IdScope::default();
        let mark = |letters: &[u8]| Some(RecordMark::new(b">x", true, letters, std::iter::empty()));
        scope.add_record(std::slice::from_ref(query), mark(b"MKV"), "query");
        let subjects = std::slice::from_ref(subject);
        match scope.add_record(subjects, mark(b"MKW"), "subject") {
            Collision::Differs { id } => {
                Some(super::id_scope::subject_find_refusal(&subjects[id], program).to_string())
            }
            _ => None,
        }
    };
    let (bare, versioned) = (refseq(None), refseq(Some(1)));
    for program in ["BLASTX", "TBLASTN", "BLASTP", "BLASTN", "TBLASTX"] {
        assert_eq!(refused(&bare, &versioned, program), None, "{program}");
        let text = refused(&versioned, &bare, program).expect(program);
        let ncbi = if matches!(program, "BLASTX" | "TBLASTN") {
            "(NCBI BLAST+ finds the subject as the query, of the other molecule type)"
        } else {
            "(NCBI BLAST+ shows them as one sequence)"
        };
        assert!(text.contains(ncbi), "{program}: {text}");
    }
    // Another accession is no match.
    let other = ParsedSeqId::Other(TextseqId {
        name: None,
        accession: Some(b"NP_000002".to_vec()),
        release: None,
        version: Some(1),
    });
    assert_eq!(refused(&bare, &other, "BLASTX"), None);
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471 (cited at
// `IdScope::add_record`)
// Line RG-XT item X7-6: what the scope finds for each pair of the probe (`x76/fx`, subjects read
// first as in `-subject` searches): a record found as another (`Collision::Differs`, the index of
// the first such id) is kept and marked (`differs`) for the search to resolve; `collision` answers
// the same, adding nothing.
#[test]
fn the_scope_tells_a_record_found_as_another_from_the_same_record() {
    use super::id_scope::{Collision, IdScope, RecordMark};
    let ids = |text: &str| -> Vec<ParsedSeqId> {
        super::parse::parse_ids(text.as_bytes(), 0, &mut |_| {})
            .expect("ids")
            .into_iter()
            .map(|id| id.expect("a Seq-id"))
            .collect()
    };
    let mark = |letters: &[u8]| Some(RecordMark::new(b">x", true, letters, std::iter::empty()));
    // (subject, query, the query's collision); the subject's collision after the query is
    // checked below each row.
    let rows = [
        ("lcl|kco1", "lcl|kco1", Collision::Differs { id: 0 }),
        (
            "gb|KCW91004|",
            "gb|KCW91004.1|",
            Collision::Differs { id: 0 },
        ),
        ("pir|KCPIR7|", "pir||KCPIR7", Collision::Differs { id: 0 }),
        (
            "gi|91008|lcl|kcd8",
            "lcl|kcd8",
            Collision::Differs { id: 0 },
        ),
        ("ref|NP_000001.1|", "ref|NP_000001|", Collision::None),
        ("lcl|kco2", "lcl|kco3", Collision::None),
    ];
    for (subject, query, want) in rows {
        let (subject, query) = (ids(subject), ids(query));
        // The record is kept.
        let scope = IdScope::new();
        assert_eq!(
            scope.add_record(&subject, mark(b"MKW"), "subject"),
            Collision::None,
            "{subject:?}"
        );
        assert_eq!(
            scope.add_record(&query, mark(b"MKV"), "query"),
            want,
            "{query:?}"
        );
        assert_eq!(scope.differs(), want != Collision::None, "{query:?}");
        // Read-only: the same answer for the query, and the subject's side of the pair.
        let subject_side = scope.collision(&subject, "subject");
        for _ in 0..2 {
            assert_eq!(scope.collision(&query, "query"), want, "{query:?}");
            assert_eq!(
                scope.collision(&subject, "subject"),
                subject_side,
                "{subject:?}"
            );
        }
        if want != Collision::None {
            assert!(
                matches!(subject_side, Collision::Differs { .. }),
                "{subject:?}: {subject_side:?}"
            );
        }
    }
    // The display id: the record's second id is the one found.
    let scope = IdScope::new();
    scope.add_record(&ids("lcl|kcd8"), mark(b"MKV"), "query");
    assert_eq!(
        scope.add_record(&ids("gi|91008|lcl|kcd8"), mark(b"MKW"), "subject"),
        Collision::Differs { id: 1 }
    );
    // The same record in both roles (one mark) is shared, not found as another; nothing differs.
    let scope = IdScope::new();
    for (role, want) in [
        ("subject", Collision::None),
        ("query", Collision::Shared(super::id_scope::SharedRecord)),
    ] {
        assert_eq!(scope.add_record(&ids("lcl|kco1"), mark(b"MKV"), role), want);
    }
    assert!(!scope.differs());
    assert_eq!(
        scope.collision(&ids("lcl|kco1"), "subject"),
        Collision::Shared(super::id_scope::SharedRecord)
    );
    assert_eq!(
        scope.collision(&ids("lcl|kco1"), "query"),
        Collision::Shared(super::id_scope::SharedRecord)
    );
    // Two queries with the subject record's id (review R-a2 of #1991, F3): the scope keeps the
    // first query's mark for the id, so the subject's side follows the first query. The record
    // first (G1, then a query that differs): shared, no find, NCBI's scope finds the first query,
    // of the record's contents. A query that differs first (G2): found as another, which the
    // search resolves (`query_batch::SubjectFinds::resolve`: several queries, refused at
    // `report::query_bioseq::check`).
    for (letters, subject_side) in [
        (
            [b"MKW", b"MKV"],
            Collision::Shared(super::id_scope::SharedRecord),
        ),
        ([b"MKV", b"MKW"], Collision::Differs { id: 0 }),
    ] {
        let scope = IdScope::new();
        scope.add_record(&ids("lcl|kco1"), mark(b"MKW"), "subject");
        let first = scope.add_record(&ids("lcl|kco1"), mark(letters[0]), "query");
        let second = scope.add_record(&ids("lcl|kco1"), mark(letters[1]), "query");
        assert_eq!(
            (first, second),
            if letters[0] == b"MKW" {
                (
                    Collision::Shared(super::id_scope::SharedRecord),
                    Collision::Differs { id: 0 },
                )
            } else {
                (
                    Collision::Differs { id: 0 },
                    Collision::Shared(super::id_scope::SharedRecord),
                )
            },
            "{letters:?}"
        );
        assert!(scope.differs(), "{letters:?}");
        assert_eq!(
            scope.collision(&ids("lcl|kco1"), "subject"),
            subject_side,
            "{letters:?}"
        );
    }
    // A record of a role that the scope never read has no mark: found as another, if found.
    let scope = IdScope::new();
    assert_eq!(scope.collision(&ids("lcl|kco1"), "query"), Collision::None);
    scope.add_record(&ids("lcl|kco1"), mark(b"MKV"), "subject");
    assert_eq!(
        scope.collision(&ids("lcl|kco1"), "query"),
        Collision::Differs { id: 0 }
    );
    assert!(!scope.differs());
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471 (cited at
// `IdScope::add_record`)
// Line DBID item s7v (`R/ad158/s7v/f15/b2/q/a.txt` 1, 2 and 10): the query `gb|X.1|` is one record
// with the subject `gb|X.1|` and also what the lookup of the subject `gb|X|` finds, in both orders
// of the readers; a copy alone marks nothing.
#[test]
fn a_query_that_copies_one_subject_is_found_for_another() {
    use super::id_scope::{Collision, IdScope, RecordMark, SharedRecord};
    let ids = |text: &str| -> Vec<ParsedSeqId> {
        super::parse::parse_ids(text.as_bytes(), 0, &mut |_| {})
            .expect("ids")
            .into_iter()
            .map(|id| id.expect("a Seq-id"))
            .collect()
    };
    let mark = |letters: &[u8]| Some(RecordMark::new(b">x", true, letters, std::iter::empty()));
    let copy = |id, others: &[&str]| {
        let scope = IdScope::new();
        for other in others {
            scope.add_record(&ids(other), mark(b"MKW"), "subject");
        }
        scope.add_record(&ids(id), mark(b"MKV"), "subject");
        (scope.add_record(&ids(id), mark(b"MKV"), "query"), scope)
    };
    let (query, version) = ("gb|AAA00001.1|", "gb|AAA00001|");
    let (found, scope) = copy(query, &[version]);
    let shared = SharedRecord;
    assert_eq!(found, Collision::SharedAndFound { id: 0, shared });
    assert_eq!((found.other(), found.shared()), (Some(0), Some(shared)));
    assert!(scope.differs());
    assert_eq!(scope.collision(&ids(query), "query"), found);
    let subject = |id| scope.collision(&ids(id), "subject");
    assert_eq!(subject(query), Collision::Shared(shared));
    assert_eq!(subject(version), Collision::Differs { id: 0 });

    let scope = IdScope::new();
    scope.add_record(&ids(query), mark(b"MKV"), "query");
    scope.add_record(&ids(query), mark(b"MKV"), "subject");
    assert!(!scope.differs());
    scope.add_record(&ids(version), mark(b"MKW"), "subject");
    assert!(scope.differs());

    for id in [
        "gb|AAA00001.1|",
        "gb|AAA00001|",
        "gb|AAA00001.1|LOCN",
        "gb||LOCN",
        "sp|P12345|NAME_HUMAN",
        "sp|P12345.2|NAME_HUMAN",
        "pir||KCPIR7",
        "prf||KCPRF7",
        "ref|NP_000001.1|",
        "gi|6|gb|AAA00001.1|",
        "lcl|a",
    ] {
        let (found, scope) = copy(id, &["gb|AAA00009.1|"]);
        assert_eq!(found, Collision::Shared(shared), "{id}");
        assert!(!scope.differs(), "{id}");
    }
    // The first subject that a query's id finds: another one only where its lookup is weak there
    // (a name with and without an accession, an accession without a version) and it comes first.
    for (query, other, weak) in [
        ("gb||LOCN", "gb|AAA00001.1|LOCN", true),
        ("gb|AAA00001.1|LOCN", "gb||LOCN", true),
        (version, query, true),
        (query, version, false),
    ] {
        let first = |subjects: [&str; 2]| {
            let subjects = subjects.map(ids);
            super::id_scope::ListedSubjects::of(subjects.iter().map(Vec::as_slice))
                .finds_another_first(&ids(query)[0])
        };
        assert!(!first([query, other]), "{query} {other}");
        assert_eq!(first([other, query]), weak, "{query} {other}");
    }
}

/// Which records are of the reading of a scope (`IdScope::has_read`): each id, with all that the
/// other role's lookups ask of it, is one that a record of the role has; and where the other role
/// has the id too, the mark is that record's, asked for such a record alone.
#[test]
fn a_scope_has_read_the_records_of_its_reading() {
    use super::id_scope::{IdScope, RecordMark};
    let ids = |text: &str| -> Vec<ParsedSeqId> {
        super::parse::parse_ids(text.as_bytes(), 0, &mut |_| {})
            .expect("the ids")
            .into_iter()
            .flatten()
            .collect()
    };
    let mark = |letters: &[u8]| Some(RecordMark::new(b">x", true, letters, std::iter::empty()));
    let scope = IdScope::new();
    scope.add_record(&ids("gb|AAA00001.1|"), mark(b"MKV"), "subject");
    scope.add_record(&ids("gi|6|gb|AAA00002.1|"), mark(b"MKV"), "subject");
    scope.add_record(&ids("gb|AAA00001.1|"), mark(b"MKV"), "query");
    scope.add_record(&ids("lcl|q"), None, "query");
    let has_read = |records: &[(bool, &str, Option<&[u8]>)]| {
        let read: Vec<_> = records.iter().map(|&(_, id, _)| ids(id)).collect();
        let records = records.iter().zip(&read);
        scope.has_read(records.map(|(&(query, _, letters), ids)| {
            let mark = move || mark(letters.expect("no mark is asked"));
            (query, ids.as_slice(), mark)
        }))
    };
    let (subject, other) = ((false, "gi|6|gb|AAA00002.1|", None), (true, "lcl|q", None));
    // The record in a call of as many records of each role as the reading has.
    let holds = |query: bool, id: &str, letters: Option<&[u8]>| {
        let third = if query { subject } else { other };
        has_read(&[subject, other, third, (query, id, letters)])
    };
    // A record of both roles, by its mark.
    for query in [true, false] {
        assert!(holds(query, "gb|AAA00001.1|", Some(b"MKV")));
        assert!(!holds(query, "gb|AAA00001.1|", Some(b"MKW")));
    }
    // A record of one role, whatever its letters.
    assert!(holds(false, "gi|6|gb|AAA00002.1|", None));
    assert!(holds(true, "lcl|q", None));
    // Of the other role, of no reading, one id of two, and one accession with a name.
    for (query, id) in [
        (true, "gi|6|gb|AAA00002.1|"),
        (false, "lcl|q"),
        (false, "gb|AAA00001|"),
        (false, "gi|7|gb|AAA00002.1|"),
        (false, "gb|AAA00002.1|LOCN"),
        (true, "gb|AAA00001.1|LOCN"),
    ] {
        assert!(!holds(query, id, None), "{id}");
    }
    // A call without one of the reading's records.
    assert!(!has_read(&[subject, subject, other]) && !has_read(&[subject, other, other]));
    // The question adds nothing.
    assert!(!holds(false, "gb|AAA00001|", None) && !scope.differs());
}

/// `CSeq_id::GetMatchingIds` (Seq_id.cpp:3268-3388), case by case from NCBI's code: the forms of a
/// Textseq-id by what it has (accession A, version v, name N, release r), in its own alternative;
/// a PDB id without its release date; a local or `general` tag as the other kind of tag.
#[test]
fn matching_ids_are_the_less_specific_forms_ncbi_gives() {
    use super::relation::matching_ids;
    let id = |text: &str| -> ParsedSeqId {
        let mut ids = super::parse::parse_ids(text.as_bytes(), 0, &mut |_| {}).expect("an id");
        ids.remove(0).expect("a Seq-id")
    };
    let text = |a: Option<&str>, v: Option<i32>, n: Option<&str>, r: Option<&str>| TextseqId {
        accession: a.map(|a| a.as_bytes().to_vec()),
        version: v,
        name: n.map(|n| n.as_bytes().to_vec()),
        release: r.map(|r| r.as_bytes().to_vec()),
    };
    let sp = |a, v, n, r| ParsedSeqId::Swissprot(text(a, v, n, r));
    let refseq = |a, v, n| ParsedSeqId::Other(text(a, v, n, None));
    // A alone and N alone (no version or release) give nothing.
    assert!(matching_ids(&id("ref|NP_000001|")).is_empty());
    assert!(matching_ids(&id("gb||LOCUSY")).is_empty());
    // A.v: A.
    assert_eq!(
        matching_ids(&id("ref|NP_000001.1|")),
        [refseq(Some("NP_000001"), None, None)]
    );
    // A.v + N: A, A.v, N, A + N.
    assert_eq!(
        matching_ids(&id("ref|NP_000001.1|NAME1")),
        [
            refseq(Some("NP_000001"), None, None),
            refseq(Some("NP_000001"), Some(1), None),
            refseq(None, None, Some("NAME1")),
            refseq(Some("NP_000001"), None, Some("NAME1")),
        ]
    );
    // FASTA's `sp|` and `tr|` set a release: N.r gives N; A.v + N.r gives A, A.v, N, N.r, A + N,
    // A.v + N and A + N.r; A + N.r (no version) gives A, N, N.r and A + N.
    let reviewed = Some("reviewed");
    assert_eq!(
        id("sp||NAMEA_HUMAN"),
        sp(None, None, Some("NAMEA_HUMAN"), reviewed)
    );
    assert_eq!(
        matching_ids(&id("sp||NAMEA_HUMAN")),
        [sp(None, None, Some("NAMEA_HUMAN"), None)]
    );
    assert_eq!(
        matching_ids(&id("tr||NAMEA_HUMAN")),
        [sp(None, None, Some("NAMEA_HUMAN"), None)]
    );
    assert_eq!(
        matching_ids(&id("sp|P01001.1|NAMEA")),
        [
            sp(Some("P01001"), None, None, None),
            sp(Some("P01001"), Some(1), None, None),
            sp(None, None, Some("NAMEA"), None),
            sp(None, None, Some("NAMEA"), reviewed),
            sp(Some("P01001"), None, Some("NAMEA"), None),
            sp(Some("P01001"), Some(1), Some("NAMEA"), None),
            sp(Some("P01001"), None, Some("NAMEA"), reviewed),
        ]
    );
    assert_eq!(
        matching_ids(&sp(Some("P01001"), None, Some("NAMEA"), reviewed)),
        [
            sp(Some("P01001"), None, None, None),
            sp(None, None, Some("NAMEA"), None),
            sp(None, None, Some("NAMEA"), reviewed),
            sp(Some("P01001"), None, Some("NAMEA"), None),
        ]
    );
    // N.v (no accession): N; N.v.r: N and N.r.
    assert_eq!(
        matching_ids(&sp(None, Some(2), Some("NAMEA"), None)),
        [sp(None, None, Some("NAMEA"), None)]
    );
    assert_eq!(
        matching_ids(&sp(None, Some(2), Some("NAMEA"), reviewed)),
        [
            sp(None, None, Some("NAMEA"), None),
            sp(None, None, Some("NAMEA"), reviewed),
        ]
    );
    // PDB: without the release date; FASTA's has none.
    let pdb = PdbSeqId {
        mol: b"1ABC".to_vec(),
        chain: Some(65),
        rel: Some(Box::new(super::model::Date::Str(b"2001".to_vec()))),
        chain_id: None,
    };
    assert_eq!(
        matching_ids(&ParsedSeqId::Pdb(pdb.clone())),
        [ParsedSeqId::Pdb(PdbSeqId { rel: None, ..pdb })]
    );
    assert!(matching_ids(&id("pdb|1ABC|A")).is_empty());
    // Local and general tags: an integer as its string, a positive integer string as the integer
    // (not "0", "007" or "+7"); the database as written.
    let local = ParsedSeqId::Local;
    let str_tag = |s: &str| ObjectId::Str(s.as_bytes().to_vec());
    assert_eq!(
        matching_ids(&local(ObjectId::Id(42))),
        [local(str_tag("42"))]
    );
    assert_eq!(
        matching_ids(&local(str_tag("42"))),
        [local(ObjectId::Id(42))]
    );
    for tag in ["0", "007", "+7", "seq1", "2147483648"] {
        assert!(matching_ids(&local(str_tag(tag))).is_empty(), "{tag}");
    }
    let general = |db: &str, tag| {
        ParsedSeqId::General(Dbtag {
            db: db.as_bytes().to_vec(),
            tag,
        })
    };
    assert_eq!(
        matching_ids(&general("myDb", ObjectId::Id(5))),
        [general("myDb", str_tag("5"))]
    );
    assert!(matching_ids(&ParsedSeqId::Gi(5)).is_empty());
}

/// The pairs of a query's and a `-subject`'s Seq-align ids that `-subject`'s remap takes for one
/// sequence (`mapper_synonyms`: one handle, or one's handle among the other's matching ids), and
/// pairs that `CSeq_id::Match`es but it does not (NCBI BLAST+ 2.17.0, BLASTX and TBLASTN
/// `-subject`, rc 0: `tr||NAMEA_HUMAN` beside `sp||NAMEA_HUMAN`, review 3 of X7-1w, H1).
#[test]
fn the_remap_mapper_takes_ids_for_one_sequence_by_handle_and_matching_ids() {
    use super::relation::mapper_synonyms;
    let id = |text: &str| -> ParsedSeqId {
        let mut ids = super::parse::parse_ids(text.as_bytes(), 0, &mut |_| {}).expect("an id");
        ids.remove(0).expect("a Seq-id")
    };
    let pair = |a: &str, b: &str| {
        let (a, b) = (id(a), id(b));
        let one = mapper_synonyms(&a, &b);
        assert_eq!(one, mapper_synonyms(&b, &a), "{a:?} {b:?}");
        (one, compare(&a, &b) == Sic::Yes)
    };
    // One sequence, and `Match`.
    for (a, b) in [
        ("ref|NP_000001.1|", "ref|NP_000001.1|"),
        ("ref|NP_000001|", "ref|NP_000001.1|"),
        ("emb|AB000005|", "gb|AB000005.1|"),
        ("gb|AB000005.1|", "dbj|ab000005.1|"),
        ("sp||NAMEA", "sp|P01001.1|NAMEA"),
        ("tr||NAMEA", "tr|P01001.1|NAMEA"),
        ("lcl|seq1", "lcl|SEQ1"),
        ("lcl|42", "lcl|42"),
        ("gnl|db|7", "gnl|DB|7"),
    ] {
        assert_eq!(pair(a, b), (true, true), "{a} {b}");
    }
    // Not one sequence, though they `Match`: two releases of a name; a Swiss-Prot accession, whose
    // FASTA release ("reviewed") its matching ids drop, beside its version; two alternatives' trees.
    for (a, b) in [
        ("tr||NAMEA_HUMAN", "sp||NAMEA_HUMAN"),
        ("tr|A0A001.1|NAMEA_HUMAN", "sp||NAMEA_HUMAN"),
        ("sp|P01001|", "sp|P01001.1|"),
        ("sp|P01001|", "sp|P01001.1|NAMEA"),
        ("gb|X00001.1|", "tpg|X00001.1|"),
        ("gb||LOCUSY", "tpg||LOCUSY"),
    ] {
        assert_eq!(pair(a, b), (false, true), "{a} {b}");
    }
    // Neither.
    for (a, b) in [
        ("ref|NP_000001.1|", "ref|NP_000001.2|"),
        ("gb|AB000002.1|", "ref|NP_000001.1|"),
        ("pir|ABCD|", "gb||ABCD"),
        ("gi|5", "lcl|5"),
    ] {
        assert_eq!(pair(a, b), (false, false), "{a} {b}");
    }
}

/// `-subject_loc`'s remap keeps the Seq-align of a query's and a `-subject`'s Seq-align ids at the
/// searched coordinates exactly where the subject's handle is among the query's matching ids and
/// not the other way (`subject_remap_kept`): the 22 kinds of line WUX item D-59-3's probe
/// (`wux59/sloc/rule`, NCBI BLAST+ 2.17.0 blastp, `-subject_loc 5-100 -parse_deflines`), `true`
/// where NCBI writes `sstart 1 send 96`, `false` where it writes `5 100`. Query first, then
/// subject.
#[test]
fn the_subject_remap_keeps_a_pair_whose_subject_is_among_the_querys_matching_ids() {
    use super::relation::subject_remap_kept;
    let id = |text: &str| -> ParsedSeqId {
        let mut ids = super::parse::parse_ids(text.as_bytes(), 0, &mut |_| {}).expect("an id");
        ids.remove(0).expect("a Seq-id")
    };
    for (query, subject, kept) in [
        ("gb|KCW1.1|", "gb|KCW1|", true),
        ("gb|KCW2.1|NAMEA", "gb||NAMEA", true),
        ("gb||NAMEB", "gb|KCW3.1|NAMEB", false),
        ("pir||PIRA", "pir|PIRA|", false),
        ("gb|KCW5.1|NAMEC", "gb|KCW5.1|", true),
        ("gb|KCW6.1|NAMED", "gb|KCW6|NAMED", true),
        ("gb|KCW7|NAMEE", "gb||NAMEE", true),
        ("gb|KCW8|NAMEF", "gb|KCW8|", true),
        ("emb|AB000007.1|", "gb|AB000007|", true),
        ("prf|PRFA1|PNAME", "prf||PNAME", true),
        ("sp|P12345.1|NAME_HUMAN", "sp|P12345|", false),
        ("pdb|1ABC|A", "pdb|1ABC|A", false),
        ("lcl|123", "lcl|123", false),
        ("gi|1234", "gi|1234", false),
        ("ref|NP_1.1|", "ref|NP_1|", true),
        ("gb|AB000008.2|", "gb|AB000008.1|", false),
        ("gb|KCW9.1|", "gb|kcw9|", true),
        ("gb|AB000010.1|", "emb|AB000010|", true),
        ("gb|KCW11.1|NAMEG", "gb|KCW11|", true),
        ("sp|P54321.1|NAME2_HUMAN", "sp||NAME2_HUMAN", true),
        ("tpg|KCT1.1|", "tpg|KCT1|", true),
        ("gb|KCW12|", "gb|KCW12.1|", false),
    ] {
        assert_eq!(
            subject_remap_kept(&id(query), &id(subject)),
            kept,
            "query {query} subject {subject}"
        );
    }
}

/// `handle_tree` + `MapperHandleHashes::may_match` agrees with `mapper_synonyms` across every
/// Seq-id alternative, Textseq-id `(accession, version, name, release)` combination, and long keys
/// that spill past the inline stack buffer, with no false negatives.
#[test]
fn mapper_handle_hashes_matches_mapper_synonyms_across_all_seqid_forms() {
    use super::mask_handle::handle_tree;
    use super::model::{Date, Dbtag, ObjectId, PdbSeqId, TextseqId};
    use super::relation::{mapper_handle_hashes, mapper_synonyms};
    let mut ids: Vec<ParsedSeqId> = Vec::new();
    for a in [
        None,
        Some(b"AB000005".as_slice()),
        Some(b"UNPACKED_ACC".as_slice()),
    ] {
        for v in [None, Some(1)] {
            for n in [None, Some(b"NAMEA".as_slice())] {
                for r in [
                    None,
                    Some(b"reviewed".as_slice()),
                    Some(b"unreviewed".as_slice()),
                    Some(b"custom".as_slice()),
                ] {
                    let t = TextseqId {
                        accession: a.map(<[u8]>::to_vec),
                        version: v,
                        name: n.map(<[u8]>::to_vec),
                        release: r.map(<[u8]>::to_vec),
                    };
                    ids.push(ParsedSeqId::Genbank(t.clone()));
                    ids.push(ParsedSeqId::Embl(t.clone()));
                    ids.push(ParsedSeqId::Swissprot(t));
                }
            }
        }
    }
    ids.extend([
        ParsedSeqId::Local(ObjectId::Id(42)),
        ParsedSeqId::Local(ObjectId::Str(b"42".to_vec())),
        ParsedSeqId::Local(ObjectId::Str(b"042".to_vec())),
        ParsedSeqId::Local(ObjectId::Str(b"abc".to_vec())),
        ParsedSeqId::Local(ObjectId::Str(vec![b'A'; 160])),
        ParsedSeqId::Local(ObjectId::Str(vec![b'a'; 160])),
        ParsedSeqId::General(Dbtag {
            db: b"myDb".to_vec(),
            tag: ObjectId::Id(7),
        }),
        ParsedSeqId::General(Dbtag {
            db: b"MYDB".to_vec(),
            tag: ObjectId::Str(b"7".to_vec()),
        }),
        ParsedSeqId::General(Dbtag {
            db: vec![b'D'; 140],
            tag: ObjectId::Id(7),
        }),
        ParsedSeqId::General(Dbtag {
            db: vec![b'd'; 140],
            tag: ObjectId::Str(b"7".to_vec()),
        }),
        ParsedSeqId::Pdb(PdbSeqId {
            mol: b"1ABC".to_vec(),
            chain: Some(i32::from(b'A')),
            rel: Some(Box::new(Date::Str(b"2020-01-01".to_vec()))),
            chain_id: None,
        }),
        ParsedSeqId::Pdb(PdbSeqId {
            mol: b"1ABC".to_vec(),
            chain: Some(i32::from(b'A')),
            rel: None,
            chain_id: None,
        }),
        ParsedSeqId::Gi(5),
    ]);
    for b in &ids {
        let hb = mapper_handle_hashes(b);
        for a in &ids {
            let may = handle_tree(a) == handle_tree(b)
                && mapper_handle_hashes(a)
                    .zip(hb)
                    .is_some_and(|(ha, hb)| ha.may_match(&hb));
            assert_eq!(may, mapper_synonyms(a, b), "a={a:?} b={b:?}");
        }
    }
}

/// Collapsed `name_held_keys` keeps 3 keys per UniProt id (`scope_keys` + `version_keys` + 1 name
/// key) while matching NCBI's exact release rules for all combinations including custom ASN.1
/// releases and SwissProt without release, and `ScopeIndex::holds_other_name_kind` detects every
/// opposite-accession pair regardless of release.
#[test]
fn collapsed_name_held_keys_preserve_ncbi_release_rules_and_key_count() {
    use super::model::TextseqId;
    use super::relation::{scope_finds, QueryIndex, ScopeIndex};
    let sp_full = ParsedSeqId::Swissprot(TextseqId {
        accession: Some(b"P01001".to_vec()),
        version: Some(1),
        name: Some(b"NAMEA_HUMAN".to_vec()),
        release: Some(b"reviewed".to_vec()),
    });
    let tr_full = ParsedSeqId::Swissprot(TextseqId {
        accession: Some(b"A0A001".to_vec()),
        version: Some(1),
        name: Some(b"NAMEB_HUMAN".to_vec()),
        release: Some(b"unreviewed".to_vec()),
    });
    let mut qi = QueryIndex::default();
    qi.add(0, &sp_full);
    assert_eq!(qi.key_count(), 3, "sp|acc.v|name must take 3 keys, not 4");
    qi.add(1, &tr_full);
    assert_eq!(qi.key_count(), 6, "tr|acc.v|name must take 3 keys, not 4");

    let mk = |swissprot: bool, acc: Option<&[u8]>, rel: Option<&[u8]>| {
        let t = TextseqId {
            accession: acc.map(<[u8]>::to_vec),
            version: acc.map(|_| 1),
            name: Some(b"NAMEA".to_vec()),
            release: rel.map(<[u8]>::to_vec),
        };
        if swissprot {
            ParsedSeqId::Swissprot(t)
        } else {
            ParsedSeqId::Genbank(t)
        }
    };
    let held_cases = [
        (false, None, "gb_none"),
        (true, None, "sp_none"),
        (true, Some(b"reviewed".as_slice()), "sp_rev"),
        (true, Some(b"unreviewed".as_slice()), "sp_unrev"),
        (false, Some(b"custom".as_slice()), "gb_custom"),
    ];
    let find_cases = [
        (false, None, "find_none"),
        (true, Some(b"reviewed".as_slice()), "find_rev"),
        (true, Some(b"unreviewed".as_slice()), "find_unrev"),
        (false, Some(b"custom".as_slice()), "find_custom"),
        (false, Some(b"other".as_slice()), "find_other"),
    ];
    for (h_sp, h_rel, h_lbl) in held_cases {
        let held = mk(h_sp, None, h_rel);
        let mut scope = ScopeIndex::default();
        scope.add(0, &held);
        for (f_sp, f_rel, f_lbl) in find_cases {
            let finder = mk(f_sp, Some(b"P99999"), f_rel);
            let expected = match f_rel {
                None => true,
                Some(r) => {
                    h_rel == Some(r)
                        || (h_sp && h_rel.is_none() && matches!(r, b"reviewed" | b"unreviewed"))
                }
            };
            assert_eq!(
                scope_finds(&held, &finder),
                expected,
                "held={h_lbl} finder={f_lbl}"
            );
            // Opposite accession presence (held has no accession, finder has accession):
            // `holds_other_name_kind` must be true regardless of release.
            assert!(
                scope.holds_other_name_kind(&finder),
                "holds_other_name_kind held={h_lbl} finder={f_lbl}"
            );
            // Same accession presence (both without accession): false.
            let same_kind = mk(f_sp, None, f_rel);
            assert!(
                !scope.holds_other_name_kind(&same_kind),
                "same kind must be false held={h_lbl} finder={f_lbl}"
            );
        }
    }
}

// Fix round F3 of #1991 (review RR-c3, N5): a record's mark takes its letters in upper case (and a
// nucleotide record's `U` as `T`) without a copy of them: the marks of the letters in either case
// are one, and other letters are another.
#[test]
fn a_record_mark_takes_its_letters_in_upper_case() {
    use super::id_scope::RecordMark;
    let mark = |protein: bool, letters: &[u8]| {
        RecordMark::new(b">lcl|k1 s", protein, letters, std::iter::empty())
    };
    assert_eq!(mark(true, b"mkTAyiak"), mark(true, b"MKTAYIAK"));
    assert_eq!(mark(false, b"acgUuT"), mark(false, b"ACGTTT"));
    assert_ne!(mark(true, b"MKTAYIAU"), mark(true, b"MKTAYIAT"));
    assert_ne!(mark(true, b"MKTAYIAK"), mark(true, b"MKTAYIAR"));
    // More letters than one piece of the hash's stream.
    let long: Vec<u8> = (0..10_000).map(|at| b"acgt"[at % 4]).collect();
    assert_eq!(mark(false, &long), mark(false, &long.to_ascii_uppercase()));
}

// Line RG-XT item X7-6e: a record's mark takes a `>?` gap as the run of `X` (protein) or `N`
// (nucleotide) of its length that the reader puts in the record there, as NCBI's reader makes one
// raw Bioseq of a gap and of its run written out: the reader's mark (the letters without the runs,
// and the gaps) is the mark of the record's letters (the library's records of two readings), and a
// gap at another place, of another length or a run of the other letter is another record.
#[test]
fn a_record_mark_takes_a_gap_as_its_run() {
    use super::id_scope::RecordMark;
    let mark = |protein: bool, letters: &[u8], gaps: &[(u32, u32)]| {
        RecordMark::new(b">lcl|k1 s", protein, letters, gaps.iter().copied())
    };
    assert_eq!(
        mark(true, b"MKTAyiak", &[(4, 3)]),
        mark(true, b"MKTAXXXYIAK", &[])
    );
    // At the start, two at one place, at the end.
    assert_eq!(
        mark(false, b"acgUACGT", &[(0, 2), (4, 1), (4, 2), (8, 5)]),
        mark(false, b"NNACGTNNNACGTNNNNN", &[])
    );
    for other in [
        mark(true, b"MKTAYIAK", &[(5, 3)]),
        mark(true, b"MKTAYIAK", &[(4, 2)]),
        mark(true, b"MKTANNNYIAK", &[]),
        mark(true, b"MKTAYIAK", &[]),
    ] {
        assert_ne!(mark(true, b"MKTAYIAK", &[(4, 3)]), other);
    }
    // A run longer than one piece of the mark's stream.
    let run = [&b"AC"[..], &[b'N'; 5_000], b"GT"].concat();
    assert_eq!(mark(false, b"ACGT", &[(2, 5_000)]), mark(false, &run, &[]));
    // The letters and the runs take turns in one piece: a short run after more letters than it,
    // letters after a run longer than the piece, and a run after a longer one.
    let letters: Vec<u8> = (0..5_000).map(|at| b"acgt"[at % 4]).collect();
    let gaps = [(5_000, 3), (5_002, 4_500), (5_004, 7), (5_004, 2)];
    let written = [
        &letters[..],
        &[b'N'; 3],
        b"GG",
        &[b'N'; 4_500],
        b"TT",
        &[b'N'; 9],
    ]
    .concat();
    let read = [&letters[..], b"GGTT"].concat();
    assert_eq!(mark(false, &read, &gaps), mark(false, &written, &[]));
    // Gaps out of order or past the letters (no reader gives them) are clamped to the letters.
    assert_eq!(
        mark(true, b"MK", &[(9, 1), (0, 1)]),
        mark(true, b"MKXX", &[])
    );
}

// Line RG-XT item X7-6e (#2183 review C1): a reader takes the marks of its records through one
// piece that it keeps (`RecordMark::new_in`). The mark writes each byte of the piece before it
// reads it, so a piece of other bytes, and one that a longer record's letters and runs filled
// before, give the marks of `RecordMark::new`.
#[test]
fn a_record_mark_through_a_kept_piece_is_its_mark() {
    use super::id_scope::RecordMark;
    let long: Vec<u8> = (0..9_000).map(|at| b"acgu"[at % 4]).collect();
    let records: [(&[u8], &[(u32, u32)]); 4] = [
        (&long, &[(3, 5_000), (4_500, 2)]),
        (b"ACGT", &[(2, 3)]),
        (b"AC", &[]),
        (b"", &[(0, 4)]),
    ];
    let mut piece = [b'?'; 4096];
    for protein in [false, true] {
        for (letters, gaps) in records {
            let kept =
                RecordMark::new_in(&mut piece, b">x", protein, letters, gaps.iter().copied());
            let own = RecordMark::new(b">x", protein, letters, gaps.iter().copied());
            assert_eq!(kept, own, "protein {protein}, {} letters", letters.len());
        }
    }
}
