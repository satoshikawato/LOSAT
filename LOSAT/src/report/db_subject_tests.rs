use super::*;
use crate::report::archive::options::RequestKind;
use crate::seqdb::{SeqDb, SeqType};
use crate::seqid::model::ObjectId;
use crate::seqid::model::{Dbtag, PdbSeqId};

/// What a run holds of a reported subject until its report is written: the lists of its definition
/// lines and Seq-ids have no unused room, a lookup that gives the subject itself allocates nothing
/// (and reads as the default), and the title by rank is the record's own bytes, not a copy.
#[test]
fn a_reported_subject_holds_what_the_reports_read() {
    use crate::report::subject_titles::SubjectTitle;
    let id = |tag| ParsedSeqId::Local(ObjectId::Id(tag));
    let line = |title: &str, ids: Vec<ParsedSeqId>| BlastDefline {
        title: Some(title.as_bytes().to_vec()),
        ids,
        ..BlastDefline::default()
    };
    let mut set = DeflineSet::from(vec![
        line("one title", vec![id(1), id(2)]),
        line("other", vec![id(3)]),
    ]);
    set.deflines.reserve(5);
    set.deflines[0].ids.reserve(5);
    let subject = ParsedSubject::new(set).unwrap();
    assert_eq!(subject.set.deflines.capacity(), 2);
    assert_eq!(subject.set.deflines[0].ids.capacity(), 2);

    let subject = subject.resolved(ScopeResolution::default());
    assert!(subject.resolution.0.is_none());
    assert_eq!(*subject.resolution, ScopeResolution::default());
    let none = subject.clone().resolved(ScopeResolution {
        found: Some(FoundInstead::Nothing),
        ..Default::default()
    });
    assert_eq!(none.resolution.found, Some(FoundInstead::Nothing));
    assert_ne!(none, subject);

    let record = std::sync::Arc::new(subject);
    let title = SubjectTitle::from(&record);
    assert_eq!(text(&title), "one title");
    assert!(std::ptr::eq(title.as_ptr(), record.first_title().as_ptr()));
    assert!(SubjectTitle::empty().is_empty());
}

/// The subjects of `tests/db_search/ids/prot_v4` (`make_ids.py`), by the FASTA form of the
/// first id of their first definition line.
fn subject(first: &str) -> ParsedSubject {
    let base = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/ids/prot_v4");
    let db = SeqDb::open(base.to_str().unwrap(), SeqType::Protein).unwrap();
    for ordinal in 0..db.num_seqs() {
        let set = db.defline_set(ordinal).unwrap();
        let mut fasta = Vec::new();
        label::fasta(&set.deflines[0].ids[0], &mut fasta);
        if fasta == first.as_bytes() {
            return ParsedSubject::new(set).unwrap();
        }
    }
    panic!("no sequence {first}");
}

fn text(bytes: &[u8]) -> &str {
    std::str::from_utf8(bytes).unwrap()
}

impl ParsedSubject {
    /// [`ParsedSubject::fetched_with_scope`] in reports whose scopes find no query for the
    /// subject's Seq-align id; `taxonomy`: whether they read its taxids.
    fn fetched(&self, taxonomy: bool, load: HitLoad) -> Result<(), String> {
        self.fetched_with_scope(BioseqReads { taxonomy }, load, false)
    }
}

impl ScopeWalk {
    /// The answer of a report's load of `subject`, whose sequence `x_GetOid` keeps
    /// ([`ScopeWalk::report_load`]).
    fn loads(&mut self, subject: &ParsedSubject) -> HitLoad {
        self.report_load(subject, true).0.expect("a kept sequence")
    }

    /// The answers of a batch's prefetch of `subjects` ([`ScopeWalk::bulk_in_order`]).
    fn bulk<'p>(
        &mut self,
        subjects: impl IntoIterator<Item = (usize, &'p ParsedSubject)>,
    ) -> std::collections::HashMap<usize, HitLoad> {
        self.bulk_in_order(subjects).1
    }
}

// Approved exception 2 of PD-LOSAT-NCBI-DEFECTS: BLASTN, TBLASTN and TBLASTX stop an outfmt 0
// title made only of punctuation at the end of the string (NCBI's `x_CleanAndCompress` reads
// past it and crashes); a nucleotide subject with parsed Seq-ids gets the title of the same
// stored title without them, and so does the tabular title word. A protein subject is refused.
#[test]
fn a_nucleotide_title_of_punctuation_stops_at_its_end() {
    use crate::algorithm::common::database::check_shown_parsed_subject;
    let subject = |id: ParsedSeqId| {
        let defline = BlastDefline {
            title: Some(b", ,".to_vec()),
            ids: vec![id],
            ..BlastDefline::default()
        };
        ParsedSubject::new(DeflineSet {
            deflines: vec![defline],
            utf8: false,
        })
        .unwrap()
    };
    let stored = crate::report::defline::generate_defline(b", ,", false, true).unwrap();
    assert!(stored.reads_past_end);
    let accession = subject(ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
        name: None,
        accession: Some(b"AF000050".to_vec()),
        release: None,
        version: Some(1),
    }));
    let (start, title) = accession.description(false);
    assert_eq!(text(&start), "AF000050.1 ");
    assert_eq!(title.text, stored.text);
    check_shown_parsed_subject(
        &accession,
        false,
        false,
        || crate::seqdb::Oid::of_unrestricted(0),
        "BLASTN",
    )
    .expect("a nucleotide title of punctuation is shown");
    assert!(check_shown_parsed_subject(
        &accession,
        true,
        false,
        || crate::seqdb::Oid::of_unrestricted(0),
        "BLASTP"
    )
    .is_err());
    let local = subject(ParsedSeqId::Local(ObjectId::Str(b"Subject_51".to_vec())));
    assert!(local.tabular_ids(true).is_err());
    assert!(local.tabular_saccver(true).is_err());
    assert!(local.check_tabular_ids(true).is_err());
    assert!(local.check_tabular_ids(false).is_ok());
    let [id, _, _] = local.tabular_ids(false).unwrap().unwrap();
    let word = stored.text.split(|&byte| byte == b' ').next().unwrap();
    assert_eq!(id, word);
}

// NCBI BLAST+ 2.17.0 `blastn -db tests/db_search/ids/nucl_v5 -outfmt 17` names the subjects
// so (`LOSAT/tests/fixtures/db_search/db.id.blastn.17.v5.out`, ordinal order): the Seq-align
// id `gi|654321` and `gi|2020` (a GI in the second definition line) give the accession of
// the Bioseq's definition line, `AB000009` has no version, and `lcl|Subject_31` no Textseq-id.
#[test]
fn sam_names_the_subject_by_an_accession_of_its_bioseq() {
    let base = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/ids/nucl_v5");
    let db = SeqDb::open(base.to_str().unwrap(), SeqType::Nucleotide).unwrap();
    let names: Vec<String> = (0..db.num_seqs())
        .map(|ordinal| {
            let subject = ParsedSubject::new(db.defline_set(ordinal).unwrap()).unwrap();
            let mut name = Vec::new();
            crate::report::seqid::SeqId::Db(subject.sam_id()).sam_name(&mut name);
            String::from_utf8(name).unwrap()
        })
        .collect();
    assert_eq!(
        names,
        [
            "NM_000001.1",
            "AF000002.3",
            "AJ000003.1",
            "AB000004.1",
            "NC_000005.11",
            "mynuc6",
            "mydb:nuc7",
            "NM_000008.2",
            "AB000009",
            "mynuc_10",
            "BK000012.1",
            "AF000013.1",
            "US1234567_14",
            "AF000015.1",
            "Subject_30",
            "Subject_31",
            "BK000018.1",
            "NC_000019.1",
            "AF000020.1",
            "AF000021.1",
            "AF000022.1",
            "NR_000023.1",
            "ti:123",
            "BN000025.1",
        ]
    );
}

fn description(first: &str) -> String {
    let (mut line, title) = subject(first).description(true);
    line.extend_from_slice(&title.text);
    String::from_utf8(line).unwrap()
}

// The strings are NCBI BLAST+ 2.17.0's `blastp -db` (outfmt 0 and 6) for these records
// (`LOSAT/tests/fixtures/db_search/db.id.blastp.0.v4.out`, `db.id.blastp.6c.v4.out`).
#[test]
fn titles_that_ncbi_makes_from_the_seq_ids() {
    assert_eq!(
        description("tpg|DAA10001.1|"),
        "DAA10001.1 tpa titled protein"
    );
    assert_eq!(
        description("tpg|DAA10002.1|"),
        "DAA10002.1 unnamed protein product"
    );
    assert_eq!(
        text(
            &subject("tpg|DAA10002.1|")
                .heading(true, false, None)
                .unwrap()
                .unwrap()
        ),
        ">DAA10002.1 TPA: unnamed protein product\n"
    );
    assert_eq!(description("pdb|2XYZ|B"), "2XYZ_B Chain B");
    assert_eq!(description("pdb|2XYY| "), "2XYY unnamed protein product");
    assert_eq!(
        description("pat|US|7654321|3"),
        "US7654321_3 Sequence 3 from Patent US 7654321"
    );
    assert_eq!(description("ref|NC_100013.1|"), "NC_100013.1 ");
    assert_eq!(
        text(
            &subject("ref|NC_100013.1|")
                .heading(true, false, None)
                .unwrap()
                .unwrap()
        ),
        ">NC_100013.1 \n"
    );
    assert_eq!(
        description("ref|WP_100014.1|"),
        "WP_100014.1 unnamed protein product"
    );
    assert_eq!(description("lcl|Subject_27"), "subject seven title");
    assert_eq!(
        text(
            &subject("lcl|Subject_30")
                .heading(true, false, None)
                .unwrap()
                .unwrap()
        ),
        ">Subject_30 unnamed protein product\n"
    );
    assert_eq!(description("pdb|5ABC|D"), "5ABC_D Chain D");
    assert_eq!(
        text(
            &subject("pdb|5ABC|D")
                .heading(true, false, None)
                .unwrap()
                .unwrap()
        ),
        ">5ABC_D Chain D\n XP_100015.1 second\n"
    );
    assert_eq!(
        text(
            &subject("lcl|Subject_36")
                .heading(true, false, None)
                .unwrap()
                .unwrap()
        ),
        ">Subject_36 unnamed protein product\n DAA10016.1 tpa second\n"
    );
    // A title from the source: the taxonomy database can name its organism.
    assert!(!subject("ref|NP_100006.1|").title_from_taxonomy());
    assert!(!subject("pdb|2XYZ|B").title_from_taxonomy());
    assert!(subject("gi|1818").title_from_taxonomy());
}

#[test]
fn tabular_ids_replace_subject_ids_by_the_title_word() {
    let ids = |first: &str| {
        subject(first)
            .tabular_ids(true)
            .unwrap()
            .unwrap()
            .map(|id| String::from_utf8(id).unwrap())
    };
    assert_eq!(ids("lcl|Subject_36"), ["unnamed", "unnamed", "unnamed"]);
    assert_eq!(ids("lcl|Subject_27"), ["subject", "subject", "subject"]);
    assert_eq!(
        ids("lcl|Subject_28"),
        ["tpg|DAA10008.1|", "DAA10008", "DAA10008.1"]
    );
    assert_eq!(ids("lcl|Subject_29"), ["pdb|3ABC|C", "3ABC_C", "3ABC_C"]);
    assert!(subject("lcl|Subject_29").check_tabular_ids(true).is_ok());
    // The `saccver`, made once.
    let once = subject("lcl|Subject_28");
    let first = once.tabular_saccver(true).unwrap().unwrap();
    assert_eq!(&*first, b"DAA10008.1");
    assert!(std::sync::Arc::ptr_eq(
        &first,
        &once.tabular_saccver(true).unwrap().unwrap()
    ));
}

fn one_defline(ids: Vec<ParsedSeqId>) -> DeflineSet {
    DeflineSet {
        deflines: vec![BlastDefline {
            title: Some(b"t".to_vec()),
            ids,
            ..BlastDefline::default()
        }],
        utf8: false,
    }
}

fn gb(accession: &str, version: i32) -> ParsedSeqId {
    ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
        accession: Some(accession.as_bytes().to_vec()),
        version: Some(version),
        ..Default::default()
    })
}

fn gb_unversioned(accession: &str) -> ParsedSeqId {
    ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
        accession: Some(accession.as_bytes().to_vec()),
        ..Default::default()
    })
}

fn emb(accession: &str, version: i32) -> ParsedSeqId {
    ParsedSeqId::Embl(crate::seqid::model::TextseqId {
        accession: Some(accession.as_bytes().to_vec()),
        version: Some(version),
        ..Default::default()
    })
}

fn refseq(accession: &str, version: i32) -> ParsedSeqId {
    ParsedSeqId::Other(crate::seqid::model::TextseqId {
        accession: Some(accession.as_bytes().to_vec()),
        version: Some(version),
        ..Default::default()
    })
}

/// The subject of one definition line of `ids` as the database sequence `ordinal`, by which a
/// run's loads name it ([`ScopeWalk`]).
fn sequence(ids: Vec<ParsedSeqId>, ordinal: u32) -> ParsedSubject {
    ParsedSubject::new(one_defline(ids))
        .unwrap()
        .in_database(DbSequence::of_unrestricted(ordinal))
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1359
// Line WQA item D63-sh1 (row `sh1_ids_mix_nau`): a load by a registered handle makes the Bioseq of
// the first line that its Seq-id matches: a line of the name alone before the id's own line, none
// where the first comparable id of the only line that has it is another (NCBI's loader throws). A
// line with the accession without a version matches too, but the scope does not find the id with
// its version in that line's Bioseq: an empty handle (`NO_BIOSEQ`; the run of NCBI BLAST+ 2.17.0
// over `gb|JHU00005.1|`, `gb|JHT00001|`, `gb|JHT00001.2|` writes `JHT00001.2 Unknown`).
#[test]
fn a_load_by_a_registered_handle_takes_the_first_line_that_its_id_matches() {
    let named = |accession: Option<&str>, version, name: &str| {
        ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
            accession: accession.map(|accession| accession.as_bytes().to_vec()),
            name: Some(name.as_bytes().to_vec()),
            version,
            ..Default::default()
        })
    };
    let subject = lines(vec![
        vec![named(None, None, "NAMEA")],
        vec![named(Some("AAA00005"), Some(1), "NAMEA")],
        vec![gb_unversioned("AAA00006")],
        vec![gb("AAA00006", 2)],
        vec![gb("AAA00007", 1), gb("AAA00007", 2)],
        vec![gb("AAA00005", 1)],
    ]);
    let keys = subject.blob_keys_as(DbSequence::of_unrestricted(0));
    let line = |id: &ParsedSeqId| keys.line_of(handle_key(id).unwrap());
    assert_eq!(line(&named(None, None, "NAMEA")), Some(0));
    assert_eq!(line(&named(Some("AAA00005"), Some(1), "NAMEA")), Some(0));
    assert_eq!(line(&gb("AAA00005", 1)), Some(1));
    assert_eq!(line(&gb("AAA00006", 2)), Some(NO_BIOSEQ as usize));
    assert_eq!(line(&gb("AAA00007", 1)), Some(4));
    assert_eq!(line(&gb("AAA00007", 2)), None);
    assert!(keys.registers(handle_key(&gb("AAA00007", 2)).unwrap()));
    assert_eq!(line(&gb("AAA00005", 2)), None);
}

/// The Seq-id of the FASTA id `text`.
fn fasta_id(text: &str) -> ParsedSeqId {
    use crate::seqid::accguide::parse_flags;
    crate::seqid::parse::seq_id_from_text(text.as_bytes(), parse_flags::ANY_RAW, &mut |_| {})
        .expect("a Seq-id")
}

/// The subject of the definition lines `named`, each of FASTA ids.
fn fasta_lines(named: &[&[&str]]) -> ParsedSubject {
    let ids = |line: &&[&str]| line.iter().map(|text| fasta_id(text)).collect();
    lines(named.iter().map(ids).collect())
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1359
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
// Diagnosis D1 of PR #2201: the scope finds a Bioseq for the id of a load only where the line that
// `GetBioseq` takes for the id (the first that matches it) holds the id as the scope matches them.
// NCBI BLAST+ 2.17.0 (blastp, `BATCH_SIZE=1`, a batch that loads a record of these lines, then one
// that finds a record of the asked id alone) writes `Unknown` for the first, fifth and sixth case
// and the record's line for the third and fourth. The `pir` cases: the probes named at
// `a_packed_pir_accession_finds_a_name_alone_as_the_tree_decides` (`seqid::relation`).
#[test]
fn a_load_makes_no_bioseq_where_its_first_matching_line_lacks_the_id() {
    let no_bioseq = Some(NO_BIOSEQ as usize);
    let other: &[&str] = &["gb|JHU00005.1|"];
    let name: &[&str] = &["lcl|AB12", "gb||AB12"];
    let cases: [(&[&[&str]], &str, Option<usize>); 9] = [
        // A line without the version matches the id of a version, but does not hold it.
        (
            &[other, &["gb|JHT00001|"], &["gb|JHT00001.2|"]],
            "gb|JHT00001.2|",
            no_bioseq,
        ),
        (
            &[other, &["gb|JHT00001|"], &["gb|JHT00001.2|"]],
            "gb|JHT00001|",
            Some(1),
        ),
        // The id's own line first.
        (
            &[other, &["gb|JHT00001.2|"], &["gb|JHT00001|"]],
            "gb|JHT00001.2|",
            Some(1),
        ),
        // The id without a version is found by the one with it, on the line before its own.
        (
            &[other, &["gb|JHT00001.1|"], &["gb|JHT00001|"]],
            "gb|JHT00001|",
            Some(1),
        ),
        // A PDB id with a chain and one without match each other, but neither holds the other.
        (
            &[other, &["pdb|1ABC|"], &["pdb|1ABC|AA"]],
            "pdb|1ABC|AA",
            no_bioseq,
        ),
        (
            &[other, &["pdb|1ABC|AA"], &["pdb|1ABC|"]],
            "pdb|1ABC|",
            no_bioseq,
        ),
        // An accession that packs finds a name alone unless the name's tree holds an unpacked
        // accession of its prefix (`relation::loaded_find`): LOSAT does not know the run's other
        // handles, so no line; one on a line of the record itself decides.
        (&[other, name, &["pir|AB12|"]], "pir|AB12|", None),
        (
            &[&["gb|AB34|NAMEX"], name, &["pir|AB12|"]],
            "pir|AB12|",
            no_bioseq,
        ),
        (&[other, &["pir|AB12|"], name], "pir|AB12|", Some(1)),
    ];
    for (named, asked, line) in cases {
        let keys = fasta_lines(named).blob_keys_as(DbSequence::of_unrestricted(0));
        let handle = handle_key(&fasta_id(asked)).unwrap();
        assert_eq!(keys.line_of(handle), line, "{asked} of {named:?}");
        // The blob registers the id all the same, and its load gives a scope no id.
        assert!(keys.registers(handle), "{asked} of {named:?}");
        assert!(keys.line_ids(NO_BIOSEQ as usize).is_empty());
        assert!(keys.line_handles(NO_BIOSEQ as usize).is_empty());
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-462
// Diagnosis D1 of PR #2201: `gb|JHT00001.2|` in a batch after one that loaded a record of the
// lines `gb|JHT00001|` and `gb|JHT00001.2|`. The loader's map gives that record, in whose Bioseq
// the scope does not find the id. With the two lines in the other order the hit is the record's, by the line of the id.
#[test]
fn a_load_whose_bioseq_lacks_the_id_gives_no_bioseq() {
    let holder = DbSequence::of_unrestricted(1);
    let subject = fasta_lines(&[&["gb|JHT00001.2|"]]).in_database(DbSequence::of_unrestricted(0));
    let load = |named: &[&[&str]]| {
        let earlier = fasta_lines(named).in_database(holder);
        let mut walk = ScopeWalk::new(recorded(0, &[&earlier], Some(1), false), Some(false));
        match walk.loads(&subject) {
            HitLoad::Shown(shown) => shown,
            load => panic!("{load:?}"),
        }
    };
    let empty = load(&[&["gb|JHU00005.1|"], &["gb|JHT00001|"], &["gb|JHT00001.2|"]]);
    assert!(empty.no_bioseq());
    assert_eq!((empty.holder(), empty.line), (Some(holder), NO_BIOSEQ));
    let found = load(&[&["gb|JHU00005.1|"], &["gb|JHT00001.2|"], &["gb|JHT00001|"]]);
    assert!(!found.no_bioseq());
    assert_eq!((found.holder(), found.line), (Some(holder), 1));
}

/// [`held_by_own_lines`] of the definition lines `deflines`, as [`BlobKeys::of_deflines`] asks it.
fn own_lines_hold(deflines: &[BlastDefline]) -> bool {
    let mut keys = Vec::new();
    for id in deflines.iter().flat_map(|defline| &defline.ids) {
        crate::seqid::defline_set::scope_keys(id, &mut keys);
    }
    held_by_own_lines(deflines, keys.into_iter())
}

/// A random Seq-id of the alternative number `kind` (0 to 11) for [`own_lines_hold`]: each of its
/// members is one of the usual form of its alternative, but in one of `odd` draws any (`odd` 1:
/// always any). `below(n)` draws a number below `n`.
fn random_id(kind: usize, odd: usize, below: &mut impl FnMut(usize) -> usize) -> ParsedSeqId {
    use crate::seqid::model::{Date, IdPat, PatentSeqId, TextseqId};
    let bytes = |text: &str| text.as_bytes().to_vec();
    let number = below(4);
    // The index of a member: one of `usual`, or any below `all`.
    let mut member = |usual: std::ops::Range<usize>, all: usize| match below(odd) {
        0 => below(all),
        _ => usual.start + below(usual.len()),
    };
    // The members of a text Seq-id with an accession, or of one that has a name alone.
    let mut text = |named: bool| {
        let [accession, name, version, release] = match named {
            true => [0..1, 1..5, 0..1, 0..1],
            false => [1..6, 0..5, 1..3, 0..4],
        };
        TextseqId {
            accession: [
                None,
                Some("AAA00001"),
                Some("aaa00001"),
                Some("LOCUSB"),
                Some("AAA00002"),
                Some("AAA00003"),
            ][member(accession, 6)]
            .map(bytes),
            name: [
                None,
                Some("LOCUSA"),
                Some("locusa"),
                Some("LOCUSB"),
                Some("S00001"),
            ][member(name, 5)]
            .map(bytes),
            version: [None, Some(1), Some(2)][member(version, 3)],
            release: [None, None, None, Some("r")][member(release, 4)].map(bytes),
        }
    };
    match kind {
        0 => ParsedSeqId::Genbank(text(false)),
        1 => ParsedSeqId::Embl(text(false)),
        2 => ParsedSeqId::Tpg(text(false)),
        3 => ParsedSeqId::Other(text(false)),
        4 => ParsedSeqId::Swissprot(text(false)),
        5 | 6 => ParsedSeqId::Pir(text(true)),
        7 | 8 => {
            let chain = member(1..4, 6);
            let chain_id = member(chain..chain + 1, 6);
            ParsedSeqId::Pdb(PdbSeqId {
                mol: bytes(["1ABC", "1abc", "2ABC", "3ABC"][number]),
                chain: [None, Some(65), Some(66), None, Some(321), Some(233)][chain],
                rel: [None, None, None, None, Some(Date::Str(bytes("d")))][member(0..1, 5)]
                    .clone()
                    .map(Box::new),
                chain_id: [
                    None,
                    Some(&b"A"[..]),
                    Some(b"B"),
                    Some(b"AA"),
                    Some(b"\xe9"),
                    None,
                ][chain_id]
                    .map(<[u8]>::to_vec),
            })
        }
        9 => ParsedSeqId::Gi(1 + number as i64),
        10 => ParsedSeqId::Local(match number {
            0 => ObjectId::Id(1),
            at => ObjectId::Str(bytes(["1", "AAA00001.1", "LOCUSA"][at - 1])),
        }),
        _ if number == 0 => ParsedSeqId::Patent(PatentSeqId {
            seqid: 1 + below(2) as i32,
            cit: IdPat {
                country: bytes(["US", "us"][below(2)]),
                id: PatentNumber::Number(bytes("1")),
                doc_type: None,
            },
        }),
        _ => ParsedSeqId::General(Dbtag {
            db: bytes(["a", "A", "b"][number - 1]),
            tag: [ObjectId::Id(1), ObjectId::Str(bytes("1"))][below(2)].clone(),
        }),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1359
// No row of its own (review 8 of #2271, M1): the keys of a sequence whose ids are each held by
// their own line alone (`held_by_own_lines`) are made without the index of its lines, and are
// those that the index gives, over random definition lines of ids that match across alternatives,
// versions, names, PDB chains and dates, and local forms.
#[test]
fn ids_held_by_their_own_line_alone_need_no_index_of_the_lines() {
    use crate::seqid::model::TextseqId;
    let bytes = |text: &str| text.as_bytes().to_vec();
    // xorshift64, a fixed seed.
    let mut state = 0x2271_0b4d_63a1_9e37_u64;
    let mut below = |n: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as usize % n
    };
    let mut held = 0;
    let mut elsewhere = 0;
    for _ in 0..60_000 {
        // Few alternatives and values in one sequence, so that its ids meet; in two sequences of
        // three, ids of which nearly every member is usual.
        let (kinds, first, odd) = (1 + below(6), below(12), [1, 8, 8][below(3)]);
        let mut deflines = Vec::new();
        for _ in 0..1 + below(4) {
            let mut ids = Vec::new();
            for _ in 0..1 + usize::from(below(3) == 0) {
                let kind = (first + below(kinds)) % 12;
                ids.push(random_id(kind, odd, &mut below));
            }
            deflines.push(BlastDefline {
                ids,
                ..BlastDefline::default()
            });
        }
        let lines = BlobKeys::other_lines(&deflines);
        let keys = BlobKeys::of_deflines(None, 0, &deflines);
        assert_eq!(keys.other_lines, lines, "{deflines:?}");
        held += usize::from(deflines.len() > 1 && own_lines_hold(&deflines));
        elsewhere += usize::from(!lines.is_empty());
    }
    assert!(held > 5_000 && elsewhere > 5_000, "{held} {elsewhere}");

    // The lines of a sequence of nr: accessions with a version in several alternatives, with and
    // without a name, GIs, the chains of one PDB molecule, a name alone.
    let sp = |accession, name: &str| {
        let ParsedSeqId::Genbank(mut text) = gb(accession, 1) else {
            unreachable!("a GenBank id")
        };
        text.name = Some(bytes(name));
        ParsedSeqId::Swissprot(text)
    };
    let pdb = |chain: Option<i32>, chain_id: &str| {
        ParsedSeqId::Pdb(PdbSeqId {
            mol: bytes("1ABC"),
            chain,
            rel: None,
            chain_id: Some(bytes(chain_id)),
        })
    };
    let line = |ids| BlastDefline {
        ids,
        ..BlastDefline::default()
    };
    let mut deflines = vec![
        line(vec![ParsedSeqId::Gi(1), sp("P00001", "NAMEA")]),
        line(vec![ParsedSeqId::Gi(2), sp("P00002", "NAMEA")]),
        line(vec![pdb(Some(65), "A")]),
        line(vec![pdb(Some(66), "B")]),
        line(vec![pdb(None, "AA")]),
        line(vec![gb("AAA00001", 1)]),
        line(vec![emb("AAA00001", 2)]),
        line(vec![ParsedSeqId::Pir(TextseqId {
            name: Some(bytes("S00001")),
            ..Default::default()
        })]),
    ];
    assert!(own_lines_hold(&deflines));
    deflines.push(line(vec![emb("AAA00001", 1)]));
    assert!(!own_lines_hold(&deflines));
}

/// The loads before reports of the query batch `batch`: a run's record of the loads `loads` of
/// the query batch `noted` ([`ScopeRecord::note`]), after calls of which no record holds anything
/// where `unrecorded`.
fn recorded(
    noted: usize,
    loads: &[&ParsedSubject],
    batch: Option<usize>,
    unrecorded: bool,
) -> LoadsBefore {
    let mut record = ScopeRecord::default();
    record.note(noted, loads.iter().copied());
    LoadsBefore::new(
        &std::sync::Arc::new(std::sync::RwLock::new(record)),
        batch,
        unrecorded,
    )
}

/// The answer of a load that gives another sequence, `holder`, as `by` came to it.
fn shown(holder: Option<u32>, by: ShownBy) -> HitLoad {
    HitLoad::Shown(ShownInstead::unlined(
        holder.map(DbSequence::of_unrestricted),
        by,
    ))
}

/// [`shown`] with the line of `holder` that its Bioseq was loaded by (its B-line).
fn shown_at(holder: u32, by: ShownBy, line: u32) -> HitLoad {
    HitLoad::Shown(ShownInstead::new(
        Some(DbSequence::of_unrestricted(holder)),
        by,
        line,
    ))
}

/// The answer of a load whose own sequence may have registered the handle last, in an order that
/// LOSAT does not know: no holder for the checks, and `named` for the words of the refusal.
fn shown_named(named: u32) -> HitLoad {
    HitLoad::Shown(
        ShownInstead::unlined(None, ShownBy::Order)
            .naming(Some(DbSequence::of_unrestricted(named))),
    )
}

fn lines(lines: Vec<Vec<ParsedSeqId>>) -> ParsedSubject {
    let deflines = lines
        .into_iter()
        .map(|ids| BlastDefline {
            title: Some(b"t".to_vec()),
            ids,
            ..BlastDefline::default()
        })
        .collect();
    ParsedSubject::new(DeflineSet {
        deflines,
        utf8: false,
    })
    .unwrap()
}

fn strings(subject: &ParsedSubject) -> Vec<String> {
    subject
        .use_this_seqid()
        .iter()
        .map(|string| String::from_utf8(string.clone()).unwrap())
        .collect()
}

// Review 3 of line RG T3a, D1 (NCBI BLAST+ 2.17.0 probes `T/t3/review3_t3a`, `T/t3/fix3_t3a`):
// the description line shows the display id, the `WorstRank` best id of the line that holds
// the Seq-align id (`gi|777|lcl|Query_1`: the Seq-align id `gi|777`, the display id
// `lcl|Query_1`; `ref|NP_000777.1|lcl|Query_1`: `ref|NP_000777.1|` for both), and looks the
// title up again by it: its keys and those of the ids it matches weakly are `display`
// (`ref|NP_000781|` finds a query `ref|NP_000781.1|`, `ref|NP_000782.1|` not one
// `ref|NP_000782|`), apart from the Seq-align id's `own` and `weak`.
#[test]
fn the_display_id_has_its_own_scope_keys() {
    let local = |id: &str| ParsedSeqId::Local(ObjectId::Str(id.as_bytes().to_vec()));
    let refseq = |accession: &str, version: Option<i32>| {
        ParsedSeqId::Other(crate::seqid::model::TextseqId {
            accession: Some(accession.as_bytes().to_vec()),
            version,
            ..Default::default()
        })
    };
    let fasta = |id: Option<&ParsedSeqId>| {
        let mut out = Vec::new();
        label::fasta(id.unwrap(), &mut out);
        String::from_utf8(out).unwrap()
    };
    let keys = |id: &ParsedSeqId| {
        let mut keys = Vec::new();
        crate::seqid::defline_set::scope_keys(id, &mut keys);
        keys
    };
    let query = local("Query_1");
    let gi = lines(vec![vec![ParsedSeqId::Gi(777), local("Query_1")]]);
    assert_eq!(text(&gi.alignment_fasta()), "gi|777");
    assert_eq!(fasta(gi.display_id()), "lcl|Query_1");
    let scope = gi.reported_keys();
    assert!(keys(&query).iter().all(|key| scope.display.contains(key)));
    assert!(!keys(&query).iter().any(|key| scope.own.contains(key)));
    let refq = lines(vec![vec![refseq("NP_000777", Some(1)), local("Query_1")]]);
    assert_eq!(text(&refq.alignment_fasta()), "ref|NP_000777.1|");
    assert_eq!(fasta(refq.display_id()), "ref|NP_000777.1|");
    assert!(!keys(&query)
        .iter()
        .any(|key| refq.reported_keys().display.contains(key)));
    let versioned_query = |accession: &str, version: Option<i32>| {
        crate::seqid::id_scope::version_keys(&refseq(accession, version))
            .map(|(own, _)| own)
            .unwrap()
    };
    let weak = lines(vec![vec![ParsedSeqId::Gi(781), refseq("NP_000781", None)]]);
    assert_eq!(fasta(weak.display_id()), "ref|NP_000781|");
    assert!(weak
        .reported_keys()
        .display_weak
        .contains(&versioned_query("NP_000781", Some(1))));
    let versioned = lines(vec![vec![
        ParsedSeqId::Gi(782),
        refseq("NP_000782", Some(1)),
    ]]);
    assert!(!versioned
        .reported_keys()
        .display_weak
        .contains(&versioned_query("NP_000782", None)));
}

// Line DBID N1b: the titles whose bytes the taxids of the record can change, whatever the
// record's taxids are (`title_reads_source`).
#[test]
fn a_title_reads_the_source_where_it_is_made_from_it_or_its_end_is_rewritten() {
    let titled = |titles: &[&str]| {
        let deflines = titles
            .iter()
            .enumerate()
            .map(|(line, title)| BlastDefline {
                title: Some(title.as_bytes().to_vec()),
                ids: vec![gb(&format!("AF00000{line}"), 1)],
                ..BlastDefline::default()
            })
            .collect();
        ParsedSubject::new(DeflineSet {
            deflines,
            utf8: false,
        })
        .unwrap()
    };
    // A title made from the source names its organism with the taxonomy database only.
    let empty = titled(&[""]);
    assert!(empty.title_reads_source(true, true));
    assert!(empty.title_reads_source(false, true));
    assert!(!empty.title_reads_source(true, false));
    // A protein title ending in ']' where the heading generates the title (another line
    // without a title), with or without the taxonomy database; not for a nucleotide one.
    let bracket = titled(&["alpha, partial [Homo sapiens]"]);
    assert!(!bracket.title_reads_source(true, true));
    let generated = titled(&["alpha, partial [Homo sapiens]", ""]);
    assert!(generated.title_reads_source(true, false));
    assert!(!generated.title_reads_source(false, false));
    assert!(!titled(&["alpha", ""]).title_reads_source(true, true));
}

// Probes G01, G05 of line DI-8 (`GetFilteredRedundantSeqids`, `x_FillAlnDispParams`).
#[test]
fn a_positive_list_names_the_text_ids_or_the_gis() {
    let local = || ParsedSeqId::Local(ObjectId::Str(b"loc".to_vec()));
    // Text ids of every line, whichever comes first; a local id is not named.
    let subject = lines(vec![vec![local()], vec![gb("AF000001", 1)]]);
    assert!(subject.use_this_seqid().is_empty());
    let subject = subject.under_positive_list(true);
    assert_eq!(strings(&subject), ["seqid:AF000001.1"]);
    // The heading leaves out the line the strings do not name, and `>` goes to the next.
    assert_eq!(
        subject.heading(true, false, None).unwrap().unwrap(),
        b">AF000001.1 t\n"
    );
    // An ungapped Seq-align of two HSPs reaches the report without the strings.
    assert_eq!(
        subject.heading(true, true, None).unwrap().unwrap(),
        b">loc t\n AF000001.1 t\n"
    );
    // A local id alone: no string, every line in the heading.
    let subject = lines(vec![vec![local()]]).under_positive_list(true);
    assert!(subject.use_this_seqid().is_empty());
    assert_eq!(
        subject.heading(true, false, None).unwrap().unwrap(),
        b">loc t\n"
    );
    // A Seq-align id that is a GI: only GIs are named, and a line without one is left out.
    let subject = lines(vec![
        vec![ParsedSeqId::Gi(888), gb("GG000001", 1)],
        vec![gb("GG000002", 1)],
        vec![ParsedSeqId::Gi(890), gb("GG000003", 1)],
    ])
    .under_positive_list(true);
    assert_eq!(strings(&subject), ["gi:888", "gi:890"]);
    assert_eq!(
        subject.heading(true, false, None).unwrap().unwrap(),
        b">GG000001.1 t\n GG000003.1 t\n"
    );
    // A name without an accession is not named; a PDB id is.
    let name_only = ParsedSeqId::Prf(crate::seqid::model::TextseqId {
        name: Some(b"NAME".to_vec()),
        ..Default::default()
    });
    let pdb = ParsedSeqId::Pdb(crate::seqid::model::PdbSeqId {
        mol: b"3DEF".to_vec(),
        chain: None,
        rel: None,
        chain_id: Some(b"B".to_vec()),
    });
    let subject = lines(vec![vec![name_only], vec![pdb]]).under_positive_list(true);
    assert_eq!(strings(&subject), ["seqid:3DEF_B"]);
    // Without a positive list nothing changes.
    let subject = lines(vec![vec![local()], vec![gb("AF000001", 1)]]).under_positive_list(false);
    assert!(subject.use_this_seqid().is_empty());
    assert_eq!(
        subject.heading(true, false, None).unwrap().unwrap(),
        b">loc t\n AF000001.1 t\n"
    );
}

#[test]
fn the_kind_of_a_seq_align_id_refuses_nothing_before_its_lookup() {
    // NCBI's lookup decides whether its formatters find these (`found_instead`; probe of line
    // DBID N2b), not the kind of id.
    for id in [
        ParsedSeqId::Local(ObjectId::Id(123)),
        ParsedSeqId::Gibbsq(123),
        ParsedSeqId::NamedAnnotTrack(crate::seqid::model::TextseqId {
            accession: Some(b"NA000001".to_vec()),
            version: Some(1),
            ..Default::default()
        }),
        ParsedSeqId::General(Dbtag {
            db: b"PIG".to_vec(),
            tag: ObjectId::Id(123),
        }),
        ParsedSeqId::General(Dbtag {
            db: b"BL_ORD_ID".to_vec(),
            tag: ObjectId::Id(5),
        }),
    ] {
        let subject = ParsedSubject::new(one_defline(vec![id])).unwrap();
        assert!(!subject.unfetchable(), "{subject:?}");
        assert!(subject.fetched(false, HitLoad::Loaded).is_ok());
    }
    // A local id that alone decides the definition line of the Bioseq: no lookup finds it.
    let shown = lines(vec![
        vec![ParsedSeqId::Local(ObjectId::Id(777))],
        vec![ParsedSeqId::Gi(777)],
    ]);
    assert!(shown.unfetchable());
    let error = shown.fetched(false, HitLoad::Loaded).unwrap_err();
    assert!(
        error.contains("Seq-align id gi|777, by which NCBI BLAST+'s formatters do not find"),
        "{error}"
    );
    // A GI in the set makes the GI the Seq-align id.
    let with_gi = one_defline(vec![ParsedSeqId::Gibbsq(123), ParsedSeqId::Gi(7)]);
    assert!(ParsedSubject::new(with_gi)
        .unwrap()
        .fetched(false, HitLoad::Loaded)
        .is_ok());
    // A stored title with a byte outside ' ' ..= '~' is read (its posts are the Seq-aligns',
    // `ParsedSubject::replaced_title_bytes`); such a byte of a stored Seq-id is refused.
    let replaced = |title, id| DeflineSet {
        deflines: vec![BlastDefline {
            ids: vec![ParsedSeqId::Gi(7)],
            replaced_title_bytes: title,
            replaced_id_bytes: id,
            ..BlastDefline::default()
        }],
        utf8: false,
    };
    assert!(ParsedSubject::new(replaced(1, 0))
        .unwrap()
        .replaced_title_bytes());
    assert!(ParsedSubject::new(replaced(0, 1)).is_err());
    assert!(ParsedSubject::new(DeflineSet::default()).is_err());
}

#[test]
fn a_seq_align_id_by_which_ncbi_finds_another_sequence_or_none() {
    let subject = ParsedSubject::new(one_defline(vec![gb("AAA00001", 0)])).unwrap();
    assert!(subject
        .clone()
        .found_instead(None)
        .fetched(false, HitLoad::Loaded)
        .is_ok());
    let error = subject
        .clone()
        .found_instead(Some(FoundInstead::Sequence(DbSequence::of_unrestricted(4))))
        .fetched(false, HitLoad::Loaded)
        .unwrap_err();
    assert!(
        error.contains("lookup gives database sequence 4 first"),
        "{error}"
    );
    let error = subject
        .clone()
        .found_instead(Some(FoundInstead::Nothing))
        .fetched(false, HitLoad::Loaded)
        .unwrap_err();
    assert!(error.contains("do not find the sequence"), "{error}");
    let error = subject
        .found_instead(Some(FoundInstead::Failed(LookupFailure::ncbi(
            "DB contains no accession info.",
        ))))
        .fetched(false, HitLoad::Loaded)
        .unwrap_err();
    assert!(
        error.contains("whose lookup in the database fails (DB contains no accession info.;"),
        "{error}"
    );
}

// Line RG item T5d fixes 3 and 4: the sequence that the lookup gives first, another one whose
// header holds a UTF8String, is read by NCBI's scope with its warning, which the load of the
// id posts (`common::database::load_read_texts`), also where the batch reads one by one: no
// refusal.
#[test]
fn a_utf8string_header_that_the_scope_reads_is_no_refusal() {
    let subject = ParsedSubject::new(one_defline(vec![gb("AAA00001", 0)])).unwrap();
    assert_eq!(subject.scope_utf8_read(), None);
    let record = crate::seqdb::VolumeRecord::of_one_volume(3);
    let read = subject.scope_utf8(Some(record));
    assert_eq!(read.scope_utf8_read(), Some(record));
    assert_eq!(read.fetched(true, HitLoad::Loaded), Ok(()));
    assert_eq!(read.fetched(false, HitLoad::Loaded), Ok(()));
}

// Line DBID pfoff-1 (DECISIONS 62): where a batch's prefetch is off, the XML2 and JSON `Hit`
// loads the subject by its Seq-align id and the lookup throws NCBI's `CSeqDBException` (blastp
// 2.17.0, outfmt 15 of `pP pU`, `R/mixdb2/review1/out/ncbi/bp.lim1.U2.15.err`); only the text
// seen there gives that exception (review 1, M2).
#[test]
fn only_the_lookup_text_ncbi_was_seen_to_throw_gives_its_exception() {
    let failed = LookupFailure::ncbi(crate::seqdb::tax_files::NO_ACCESSION_INFO);
    let exception = failed.exception().unwrap();
    assert_eq!(exception.get_msg(), b"DB contains no accession info.");
    assert_eq!(
        String::from_utf8(exception.what()).unwrap(),
        // NCBI's report in LOSAT's words (`crate::wording::losat_text`).
        crate::wording::losat_text(&format!(
            "NCBI C++ Exception:\n    T0 \"{}/src/objtools/blast/seqdb_reader/seqdb_lmdb.cpp\", line 142: Error: (CSeqDBException::eInvalid) BLASTDB::ncbi::CBlastLMDBManager::CBlastEnv::GetDbi() - DB contains no accession info.\n",
            crate::ncbi_exception::NCBI_BUILD_ROOT
        ))
    );
    // LOSAT's own error, NCBI's text of a place that LOSAT does not know (the text of
    // `CATCH_ALL` for `eTooManyOpenFiles`), and the texts of NCBI's reader whose places LOSAT
    // knows but that no lookup was seen to throw (`seqdb::throw_site`): no exception.
    for failure in [
        LookupFailure::losat("byte range 0..9 passes the end of the file"),
        LookupFailure::ncbi("Too many open files, please raise the open file limit"),
        LookupFailure::ncbi("Error: File (x.pos) not found."),
        LookupFailure::ncbi("Database name is required."),
        LookupFailure::ncbi(crate::seqdb::tax_files::NO_VOLUME_INFO),
    ] {
        assert!(failure.exception().is_none(), "{failure:?}");
    }
}

// Line DBID pfoff-1 (DECISIONS 62; review 1, H1 and M1): the refusals take the answer of the
// reports' loads: a `Hit` that throws is not refused for what the lookup finds, a subject that no
// report loads not at all, every other one is (a lookup that fails on a file too).
#[test]
fn a_subject_that_throws_or_is_not_loaded_is_not_refused() {
    let throws = || {
        Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        )))
    };
    let plain = |accession: &str| ParsedSubject::new(one_defline(vec![gb(accession, 1)])).unwrap();
    let thrown = plain("AAA00001").found_instead(throws());
    assert!(thrown.fetched(true, HitLoad::Throws).is_ok());
    assert!(thrown.fetched(true, HitLoad::Unread).is_ok());
    let error = thrown.fetched(false, HitLoad::Loaded).unwrap_err();
    assert!(
        error.contains("whose lookup in the database fails (DB contains no accession info.;"),
        "{error}"
    );
    let nothing = plain("AAA00007").found_instead(Some(FoundInstead::Nothing));
    assert!(nothing.fetched(false, HitLoad::Loaded).is_err());
    assert!(nothing.fetched(false, HitLoad::Unread).is_ok());
    // A weak match is refused where the lookup throws too: read one by one after a sequence that
    // its Seq-align id matches weakly, NCBI's scope finds that sequence before the lookup
    // (`ScopeWalk::report_load`).
    let holder = sequence(vec![gb("AAA00009", 1)], 5);
    let weak = sequence(vec![gb_unversioned("AAA00009")], 8).found_instead(throws());
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.loads(&weak), HitLoad::Throws);
    assert_eq!(walk.loads(&holder), HitLoad::Loaded);
    let load = walk.loads(&weak);
    assert_eq!(load, shown_at(5, ShownBy::Weak, 0));
    let error = weak.fetched(false, load).unwrap_err();
    assert!(
        error.contains("which can match an id of database sequence 5 weakly"),
        "{error}"
    );
}

// Line DBID pfoff-2 (DECISIONS 62 (12), probe `R/pfoff/p2`): what the formats do after a
// subject whose lookup throws (`AfterThrow`, `FormatThrow`): a table of a field of the subject
// block writes each row and goes on, every throwing subject throws and every other loads; a
// table that reads the subject after that block (`slen`, the letters) and outfmt 13 and 14
// end the run, so nothing after the first throw loads, in that report or a later one; a
// table of other fields reads nothing; the run's answer is its formats' (`FormatThrow::and`).
#[test]
fn the_formats_say_what_they_do_after_a_throw() {
    use crate::blastinput::app::Program;
    // The formats' answers.
    let of =
        |outfmt: &str| FormatThrow::of_outfmt(outfmt, Program::Blastp, RequestKind::Blastp, false);
    let writes = |after| FormatThrow::Writes(RunThrow::every_row(after));
    // The tables of `sacc` or `saccver` (the default fields too) end the run where a report's
    // first row throws (`tabular::first_thrown_row_ends_run`).
    for (rows, first_row_ends) in [
        ("6", true),
        ("7 qseqid sseqid evalue", false),
        ("10 qseqid stitle slen", false),
        ("20", true),
        ("20 qseqid sacc", true),
        ("18", false),
    ] {
        assert_eq!(
            of(rows),
            FormatThrow::Writes(RunThrow {
                first_row_ends,
                ..RunThrow::every_row(AfterThrow::WritesRow)
            }),
            "{rows}"
        );
    }
    assert_eq!(
        of("6 qseqid slen"),
        FormatThrow::Writes(RunThrow {
            bioseq_rows: super::super::tabular::SubjectFetch::Never,
            ..RunThrow::every_row(AfterThrow::EndsRun)
        })
    );
    assert_eq!(of("6 qseqid pident"), writes(AfterThrow::EndsRun));
    // `nident` alone reads the subject only at a row with identities.
    assert_eq!(
        of("6 qseqid nident"),
        FormatThrow::Writes(RunThrow {
            after: AfterThrow::EndsRun,
            rows: super::super::tabular::SubjectFetch::WithIdentities,
            bioseq_after: AfterThrow::EndsRun,
            bioseq_rows: super::super::tabular::SubjectFetch::WithIdentities,
            first_row_ends: false,
            keeps_scope: false,
            bioseq_mixed: false,
        })
    );
    assert_eq!(of("6 qseqid evalue bitscore"), FormatThrow::Unread);
    assert_eq!(
        of("13"),
        FormatThrow::Writes(RunThrow {
            bioseq_after: AfterThrow::WritesHit,
            ..RunThrow::every_row(AfterThrow::EndsRun)
        })
    );
    assert_eq!(
        of("15"),
        FormatThrow::Writes(RunThrow {
            bioseq_after: AfterThrow::WritesHit,
            ..RunThrow::every_row(AfterThrow::EndsReport)
        })
    );
    assert_eq!(of("5"), writes(AfterThrow::WritesHit));
    // Only outfmt 5's formatter keeps NCBI's scope for the run (review 2 of line DBID pfoff-4, M1).
    for (outfmt, keeps) in [("5", true), ("6", false), ("15", false), ("0", false)] {
        assert_eq!(
            of(outfmt).run().map(|run| run.keeps_scope),
            Some(keeps),
            "{outfmt}"
        );
    }
    assert_eq!(of("8"), FormatThrow::Unread);
    assert_eq!(of("17"), FormatThrow::Refused(ThrowRefusal::Format));
    // Pairwise: the first shown alignment ends the run, a later one is skipped; query-anchored:
    // any shown alignment ends the run.
    assert_eq!(of("0"), writes(AfterThrow::SkipsAlignment { html: false }));
    for anchored in ["1", "2", "3", "4"] {
        assert_eq!(
            of(anchored),
            writes(AfterThrow::EndsAtAlignment { html: false }),
            "{anchored}"
        );
    }
    // BLASTN's `pident` and `nident` read nothing of the subject.
    for unread in ["6 qseqid pident", "6 qseqid nident"] {
        assert_eq!(
            FormatThrow::of_outfmt(unread, Program::Blastn, RequestKind::Blastn, false),
            FormatThrow::Unread,
            "{unread}"
        );
    }
    // A run's answer: a refusal refuses, a format that reads nothing leaves the other's.
    let answer = |outfmts: &[&str]| {
        FormatThrow::of_outfmts(
            outfmts.iter().copied(),
            Program::Blastp,
            RequestKind::Blastp,
            false,
        )
    };
    let after = |outfmts: &[&str]| answer(outfmts).run();
    // The reason of each refusal: a format of its own (outfmt 17) before a mix; outfmt 5 with a
    // pairwise report is a mix.
    assert_eq!(
        answer(&["6", "0"]),
        FormatThrow::Refused(ThrowRefusal::Mixed)
    );
    assert_eq!(
        answer(&["0", "5"]),
        FormatThrow::Refused(ThrowRefusal::Mixed)
    );
    assert_eq!(
        answer(&["0", "17", "6"]),
        FormatThrow::Refused(ThrowRefusal::FormatBeside)
    );
    assert_eq!(
        answer(&["17", "8"]),
        FormatThrow::Refused(ThrowRefusal::Format)
    );
    // Outfmt 5 loads after a throw what a table's rows load but its thrown `Hit`'s copies, which a
    // row of such a copy looks up itself; more than outfmt 13 to 16, which end there.
    // The call takes outfmt 5's scope, kept for the run, for both.
    let sacc_rows = RunThrow {
        first_row_ends: true,
        ..RunThrow::every_row(AfterThrow::WritesRow)
    };
    assert_eq!(
        after(&["5", "6"]),
        Some(RunThrow {
            keeps_scope: true,
            ..sacc_rows
        })
    );
    assert_eq!(
        after(&["5", "8"]),
        Some(RunThrow::every_row(AfterThrow::WritesHit))
    );
    assert_eq!(after(&["6", "8"]), Some(sacc_rows));
    // A pairwise format with another whose throws end elsewhere: refused.
    assert_eq!(after(&["6", "0"]), None);
    assert_eq!(after(&["0", "3"]), None);
    assert_eq!(after(&["6 qseqid evalue"]), None);
    // A run of one format answers as that format does, whichever place its run stops at (the
    // fix of review 2's M3 first refused each of these alone, as a mix with no format), and so
    // does a search of a call without other searches.
    for single in [
        "0",
        "3",
        "5",
        "6",
        "6 qseqid slen",
        "13",
        "14",
        "15",
        "16",
        "18",
    ] {
        let alone = FormatThrow::of_outfmt(single, Program::Blastp, RequestKind::Blastp, false);
        assert!(matches!(alone, FormatThrow::Writes(_)), "{single}");
        assert_eq!(answer(&[single]), alone, "{single}");
        assert_eq!(
            alone.of_search(&[], Program::Blastp, RequestKind::Blastp, false),
            alone,
            "{single}"
        );
    }
    // Review 2 of line DBID pfoff-4, M3: a format that reads nothing goes on to its end with exit
    // status 0 and posts nothing, apart from one whose run ends at the throw or at an alignment,
    // and from outfmt 15 and 16, whose runs post NCBI's error; and those post it where outfmt 5,
    // 6 and 18 post nothing: the call has one standard error. Refused.
    for mixed in [
        &["0", "8"][..],
        &["8", "0"],
        &["6 qseqid slen", "8"],
        &["11", "13"],
        &["6 qseqid evalue", "3"],
        &["15", "8"],
        &["15", "5"],
        &["16", "6"],
        &["16", "18", "5"],
    ] {
        assert_eq!(
            answer(mixed),
            FormatThrow::Refused(ThrowRefusal::Mixed),
            "{mixed:?}"
        );
    }
    // Review 1 of line DBID pfoff-4, M1: a format whose run ends at the throw with one whose run
    // goes on, and two that end at different rows (`nident` alone: the rows of HSPs with
    // identities), stop at different places in NCBI's runs of each: refused.
    for mixed in [
        &["6 qseqid slen", "15"][..],
        &["5", "6 qseqid slen"],
        &["13", "6"],
        &["14", "18"],
        &["6 qseqid nident", "6 qseqid slen"],
        &["13", "6 qseqid nident"],
    ] {
        assert_eq!(
            answer(mixed),
            FormatThrow::Refused(ThrowRefusal::Mixed),
            "{mixed:?}"
        );
    }
    // Runs that stop at the same place: two that end at the same rows, two whose runs go on.
    assert_eq!(
        after(&["13", "6 qseqid slen"]),
        Some(RunThrow {
            bioseq_after: AfterThrow::WritesHit,
            ..RunThrow::every_row(AfterThrow::EndsRun)
        })
    );
    assert_eq!(
        after(&["6 qseqid nident", "7 qseqid nident"]),
        Some(RunThrow {
            after: AfterThrow::EndsRun,
            rows: super::super::tabular::SubjectFetch::WithIdentities,
            bioseq_after: AfterThrow::EndsRun,
            bioseq_rows: super::super::tabular::SubjectFetch::WithIdentities,
            first_row_ends: false,
            keeps_scope: false,
            bioseq_mixed: false,
        })
    );
    assert_eq!(
        after(&["18", "5", "8"]),
        Some(RunThrow {
            keeps_scope: true,
            ..RunThrow::every_row(AfterThrow::WritesRow)
        })
    );
    assert_eq!(
        after(&["15", "16"]),
        Some(RunThrow {
            bioseq_after: AfterThrow::WritesHit,
            ..RunThrow::every_row(AfterThrow::EndsReport)
        })
    );
    assert_eq!(
        after(&["0", "0"]),
        Some(RunThrow::every_row(AfterThrow::SkipsAlignment {
            html: false
        }))
    );
}

// Line DBID pfoff-4 (DECISIONS 62 (15), probe `R/pfoff/p4`): BLAST XML (outfmt 5) goes on after a
// `Hit` whose lookup throws, which is no pairwise report's answer.
#[test]
fn a_throw_ends_no_report_of_blast_xml() {
    assert_eq!(
        AfterThrow::WritesHit.alignment_end(0..2, |_| true, |_| false),
        None
    );
    assert!(!AfterThrow::WritesHit.is_pairwise());
}

// Review 3 of line DBID pfoff-3, N2: a BLASTN call of the library writes several formats with one
// result, though `api::run` makes one search for each hit list size (`search_groups`): its
// refusal of a subject whose lookup throws is the call's, over every format of the call
// (`FormatThrow::of_search` with `ReportOutputs::other_outfmts`), so that the split by
// `-num_descriptions` and `-num_alignments` does not change it; a search keeps its own answer
// where the call does not refuse. TBLASTN keeps this rule: a search of its
// gives one answer for all of its formats. BLASTP's programs no longer take it: each format
// of their calls answers as its run alone, in every search (`blastp::report_prep`'s `run_answers`).
#[test]
fn the_call_refuses_a_throw_over_all_its_searches() {
    use crate::blastinput::app::Program;
    let search = |own: &[&str], others: &[&str]| {
        FormatThrow::of_outfmts(
            own.iter().copied(),
            Program::Blastn,
            RequestKind::Blastn,
            false,
        )
        .of_search(others, Program::Blastn, RequestKind::Blastn, false)
    };
    let writes = |after| FormatThrow::Writes(RunThrow::every_row(after));
    // One search: its own answer.
    assert_eq!(
        search(&["6 qseqid slen"], &[]),
        FormatThrow::Writes(RunThrow {
            bioseq_rows: super::super::tabular::SubjectFetch::Never,
            ..RunThrow::every_row(AfterThrow::EndsRun)
        })
    );
    // (BLASTN's `pident` reads nothing of the subject; `sseq` reads it on every row.)
    assert_eq!(search(&["6 qseqid sseq"], &[]), writes(AfterThrow::EndsRun));
    assert_eq!(
        search(&["0", "6"], &[]),
        FormatThrow::Refused(ThrowRefusal::Mixed)
    );
    // The table's search and outfmt 0's search of one call: both refuse, as one search of both.
    assert_eq!(
        search(&["6 qseqid slen"], &["0"]),
        FormatThrow::Refused(ThrowRefusal::Mixed)
    );
    assert_eq!(
        search(&["0"], &["6 qseqid slen"]),
        FormatThrow::Refused(ThrowRefusal::Mixed)
    );
    // Outfmt 17 in another search: the call's refusal is outfmt 17's.
    assert_eq!(
        search(&["6"], &["17"]),
        FormatThrow::Refused(ThrowRefusal::FormatBeside)
    );
    // Outfmt 5 in another search (line DBID pfoff-4): a table keeps its own answer, outfmt 0
    // refuses the mix.
    assert_eq!(
        search(&["6"], &["5"]),
        FormatThrow::Writes(RunThrow {
            first_row_ends: true,
            ..RunThrow::every_row(AfterThrow::WritesRow)
        })
    );
    assert_eq!(
        search(&["0"], &["5"]),
        FormatThrow::Refused(ThrowRefusal::Mixed)
    );
    // Formats that agree: each search keeps its own answer (a table of fields that read nothing
    // of the subject too).
    assert_eq!(
        search(&["6"], &["8"]),
        FormatThrow::Writes(RunThrow {
            first_row_ends: true,
            ..RunThrow::every_row(AfterThrow::WritesRow)
        })
    );
    // After a throw of the Bioseq's build alone (line DBID pfoff-9), outfmt 13 to 16 write the
    // `Hit` and go on (`bioseq_after`).
    assert_eq!(
        search(&["15"], &["16"]),
        FormatThrow::Writes(RunThrow {
            bioseq_after: AfterThrow::WritesHit,
            ..RunThrow::every_row(AfterThrow::EndsReport)
        })
    );
    assert_eq!(
        search(&["13"], &["6 qseqid slen"]),
        FormatThrow::Writes(RunThrow {
            bioseq_after: AfterThrow::WritesHit,
            ..RunThrow::every_row(AfterThrow::EndsRun)
        })
    );
    // Review 2 of line DBID pfoff-4, M3: across the call's searches as within one, a format that
    // reads nothing with outfmt 0, and outfmt 15 (which posts the error) with outfmt 5 (which
    // posts nothing), are refused: the call has one result and one standard error.
    assert_eq!(
        search(&["0"], &["8"]),
        FormatThrow::Refused(ThrowRefusal::Mixed)
    );
    assert_eq!(
        search(&["15"], &["5"]),
        FormatThrow::Refused(ThrowRefusal::Mixed)
    );
    // A table that ends the run at the throw with outfmt 15, whose run goes on (review 1 of line
    // DBID pfoff-4, M1).
    assert_eq!(
        search(&["6 qseqid slen"], &["15"]),
        FormatThrow::Refused(ThrowRefusal::Mixed)
    );
    assert_eq!(search(&["6 qseqid evalue"], &["6"]), FormatThrow::Unread);
}

// Review 3 of line DBID pfoff-3, L-2: the reason of a refusal of a subject whose lookup throws
// says what NCBI does and why LOSAT refuses, one text for each situation
// (`ThrowRefusal::words`): outfmt 17, which the command line meets too, says nothing of the
// library; a call that mixes the formats says the library's reason.
#[test]
fn a_refused_throw_gives_the_reason_of_its_situation() {
    let thrown = ParsedSubject::new(one_defline(vec![gb("AAA00002", 1)]))
        .unwrap()
        .found_instead(Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        ))));
    let reason = |load| thrown.fetched(false, load).unwrap_err();
    let format = reason(HitLoad::Refused(ThrowRefusal::Format));
    assert_eq!(format, reason(HitLoad::Refused(ThrowRefusal::FormatBeside)));
    assert!(format.contains(LookupFailure::NCBI_THROWS), "{format}");
    assert!(format.contains(ThrowRefusal::Format.words()), "{format}");
    assert!(!format.contains("library"), "{format}");
    let mixed = reason(HitLoad::Refused(ThrowRefusal::Mixed));
    assert!(mixed.contains(ThrowRefusal::Mixed.words()), "{mixed}");
    assert!(!mixed.contains(ThrowRefusal::Format.words()), "{mixed}");
    // A throw that the formats write as NCBI does is not refused for what the lookup finds.
    assert!(thrown.fetched(false, HitLoad::Throws).is_ok());
}

// Review 1 of line DBID pfoff-2, H1 and M1 (probe `R/pfoff/p2/review1`, `*.H.*`, `*.H2.*`):
// the tables' taxonomy, from which their names are looked up, is made only of the subjects
// that a report loads (`common::tabular::tabular_taxonomy` with `HitLoads`): a throwing
// subject's taxid (9606 here), which NCBI never reads, opens no taxonomy database and is not
// looked up, so its record is never refused and the texts of opening wait for a loaded row.
#[test]
fn the_names_of_the_tables_take_only_the_loaded_subjects() {
    let throws = || {
        Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        )))
    };
    let with_taxid = |accession: &str, taxid: i32| {
        let mut set = one_defline(vec![gb(accession, 1)]);
        set.deflines[0].taxid = Some(taxid);
        ParsedSubject::new(set).unwrap()
    };
    // 0 throws (taxid 9606); 1 is found (taxid 99990).
    let parsed: Vec<Option<std::sync::Arc<ParsedSubject>>> = vec![
        Some(std::sync::Arc::new(
            with_taxid("NM_000001", 9606).found_instead(throws()),
        )),
        Some(std::sync::Arc::new(with_taxid("XM_000002", 99990))),
    ];
    let loads = HitLoads {
        throws: std::collections::HashMap::from([(
            0,
            parsed[0].as_ref().unwrap().lookup_throws().unwrap(),
        )]),
        ..HitLoads::default()
    };
    let base = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/ids/prot_v4");
    let db = SeqDb::open(base.to_str().unwrap(), SeqType::Protein).unwrap();
    let taxonomy = crate::algorithm::common::tabular::tabular_taxonomy(
        &db,
        &[0, 1],
        &parsed,
        [0, 1],
        &loads,
        "BLASTP",
    )
    .unwrap();
    assert_eq!(
        taxonomy[0],
        super::super::tabular::TabularTaxonomy::default()
    );
    assert_eq!(taxonomy[1].taxid, 99990);
    // Every subject loaded: both taxids.
    let every = crate::algorithm::common::tabular::tabular_taxonomy(
        &db,
        &[0, 1],
        &parsed,
        [0, 1],
        &HitLoads::default(),
        "BLASTP",
    )
    .unwrap();
    assert_eq!(every[0].taxid, 9606);
    // The names of the rows: no lookup asks a taxid of a subject that is not loaded, so the
    // damaged taxonomy database (`bad_magic`, whose open writes a text) is not opened for it.
    let spec = super::super::tabular::TabularSpec::of_app(
        crate::blastinput::app::ReportFormat::Tabular,
        &crate::blastinput::app::FormatChoice {
            number: 6,
            spec: b"qseqid sseqid ssciname".to_vec(),
            delimiter: Vec::new(),
        },
        RequestKind::Blastp,
    )
    .unwrap();
    let damaged =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/bad_magic");
    let names = |taxonomy: &super::super::tabular::TabularTaxonomy| {
        let search = crate::seqdb::SearchPath::new(&damaged, Some(damaged.as_os_str()), None);
        super::super::tabular::TabularNames::look_up(
            &spec,
            &crate::seqdb::taxdb::LazyTaxDb::new(search),
            [taxonomy],
            Some("BLASTP"),
        )
        .unwrap()
    };
    assert!(!names(&taxonomy[0]).looks_up());
    assert!(names(&every[0]).looks_up());
}

// Line DBID weakbatch (probe w0): NCBI's scope matches a Seq-align id weakly only where the
// formatters read the batch's subjects one by one, its prefetch off; the prefetch loads each
// subject by its own id.
#[test]
fn a_weak_match_is_refused_only_where_the_batch_reads_one_by_one() {
    // `gb|AAA00001|`, which matches the holder `gb|AAA00001.1|` weakly.
    let weak = sequence(vec![gb_unversioned("AAA00001")], 0);
    let holder = sequence(vec![gb("AAA00001", 1)], 4);
    // Read one by one after the holder: the scope's index gives the holder (`ScopeWalk::report_load`).
    let after_holder = |subject: &ParsedSubject| {
        let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
        assert_eq!(walk.loads(&holder), HitLoad::Loaded);
        walk.loads(subject)
    };
    let load = after_holder(&weak);
    assert_eq!(load, shown_at(4, ShownBy::Weak, 0));
    let error = weak.fetched(true, load).unwrap_err();
    assert!(
        error.contains("in a batch whose prefetch is off (PRE_FETCH_SEQS_LIMIT, or a format"),
        "{error}"
    );
    // Read before the holder, or by the prefetch's bulk load of both: each by its own id.
    let mut first = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(first.loads(&weak), HitLoad::Loaded);
    assert_eq!(first.loads(&holder), HitLoad::Loaded);
    let bulk = ScopeWalk::new(LoadsBefore::none(), Some(false)).bulk([(0, &holder), (1, &weak)]);
    assert_eq!((bulk[&0], bulk[&1]), (HitLoad::Loaded, HitLoad::Loaded));
    assert!(weak.fetched(true, HitLoad::Loaded).is_ok());
    assert_eq!(weak.prefetched(), Prefetched::Itself);
    // What the lookup finds is refused whatever the batch: a copy with other taxids in the
    // reports of taxids; read one by one after the holder, the weak match's words.
    let copy = weak.found_instead(Some(FoundInstead::OtherTaxids(
        DbSequence::of_unrestricted(2),
    )));
    assert!(copy.fetched(false, HitLoad::Loaded).is_ok());
    assert!(copy
        .fetched(true, HitLoad::Loaded)
        .unwrap_err()
        .contains("other taxids"));
    assert!(copy
        .fetched(false, after_holder(&copy))
        .unwrap_err()
        .contains("weakly"));
}

// Line DBID P1: what NCBI's prefetch reads for a subject that no report shows (psiblast's
// traceback hit list beyond -max_target_seqs), from what its lookup finds.
#[test]
fn the_prefetch_of_an_unshown_subject_reads_what_the_lookup_finds() {
    let subject = ParsedSubject::new(one_defline(vec![gb("AAA00001", 0)])).unwrap();
    let prefetched =
        |found: Option<FoundInstead>| subject.clone().found_instead(found).prefetched();
    for itself in [
        None,
        Some(FoundInstead::OtherTaxids(DbSequence::of_unrestricted(2))),
        Some(FoundInstead::CopyApart(
            DbSequence::of_unrestricted(2),
            CopyApart::Title,
        )),
    ] {
        assert_eq!(prefetched(itself.clone()), Prefetched::Itself, "{itself:?}");
    }
    assert_eq!(prefetched(Some(FoundInstead::Nothing)), Prefetched::Nothing);
    // A file's error stops NCBI's prefetch; the exception of the id is its warning.
    assert!(matches!(
        prefetched(Some(FoundInstead::Failed(LookupFailure::ncbi("no accession info")))),
        Prefetched::Failed(reason) if reason.contains("prefetch stops with a BLAST Database error")
    ));
    let throws = Some(FoundInstead::ThrowsOnId(
        crate::ncbi_exception::NcbiException::new(
            crate::seqdb::isam::OBJECT_ID_GET_ID,
            "Invalid choice selection",
        ),
    ));
    assert!(matches!(
        prefetched(throws.clone()),
        Prefetched::Failed(reason) if reason.contains("writes Error pre-fetching sequence data")
    ));
    assert!(subject.clone().found_instead(throws).prefetch_fails());
    assert!(!subject
        .clone()
        .found_instead(Some(FoundInstead::Failed(LookupFailure::ncbi(
            "no accession info"
        ))))
        .prefetch_fails());
    assert!(matches!(
        prefetched(Some(FoundInstead::Sequence(DbSequence::of_unrestricted(4)))),
        Prefetched::Another {
            other: Some(other),
            ..
        } if other == DbSequence::of_unrestricted(4)
    ));
    assert!(matches!(
        prefetched(Some(FoundInstead::CopyApart(
            DbSequence::of_unrestricted(4),
            CopyApart::TaxonomyTexts
        ))),
        Prefetched::Another { other: None, .. }
    ));
    // Another sequence that NCBI's places give for the id without the lookup is the walk's
    // (`ScopeWalk::bulk_in_order`, line DBID hr-1), not the lookup's answer here.
    // A subject whose definition line the formatters do not find: what its lookup gives, as
    // any other (review 2 of line DBID pssmread, H3).
    let shown = lines(vec![
        vec![ParsedSeqId::Local(ObjectId::Id(777))],
        vec![ParsedSeqId::Gi(777)],
    ]);
    assert_eq!(shown.prefetched(), Prefetched::Itself);
    assert!(matches!(
        shown.clone().found_instead(Some(FoundInstead::Sequence(DbSequence::of_unrestricted(3)))).prefetched(),
        Prefetched::Another { other: Some(other), reason }
            if other == DbSequence::of_unrestricted(3) && reason.contains("gives database sequence 3 first")
    ));
    assert_eq!(
        shown
            .found_instead(Some(FoundInstead::Nothing))
            .prefetched(),
        Prefetched::Nothing
    );
}

// Line DBID N1b L1: a copy with other taxids from which NCBI can make the subject's title is
// refused by the reports that show a generated title (outfmt 0, the tabular word of a
// replaced id) and by those of taxids, not by the others (tabular ids, `stitle`, XML).
#[test]
fn a_title_made_from_a_copy_s_taxids_is_refused_where_a_generated_title_is_shown() {
    use crate::algorithm::common::database::check_shown_parsed_subject;
    let title_apart = Some(FoundInstead::CopyApart(
        DbSequence::of_unrestricted(3),
        CopyApart::Title,
    ));
    let subject = ParsedSubject::new(one_defline(vec![gb("AAA00001", 1)]))
        .unwrap()
        .found_instead(title_apart.clone());
    assert!(subject.fetched(false, HitLoad::Loaded).is_ok());
    let error = subject.fetched(true, HitLoad::Loaded).unwrap_err();
    assert!(error.contains("database sequence 3 also holds"), "{error}");
    assert!(error.contains("taxids and their names for it"), "{error}");
    assert!(subject.check_tabular_ids(true).is_ok());
    assert!(subject.all_tabular_ids(true).is_ok());
    // Outfmt 0 where it shows a title that can depend on the source: an empty title with
    // the taxonomy database, a heading generated of a title ending in `]`.
    assert!(check_shown_parsed_subject(
        &subject,
        true,
        true,
        || crate::seqdb::Oid::of_unrestricted(0),
        "BLASTP"
    )
    .is_ok());
    let titled = |titles: &[&str]| {
        let deflines = titles
            .iter()
            .enumerate()
            .map(|(line, title)| BlastDefline {
                title: Some(title.as_bytes().to_vec()),
                ids: vec![gb(&format!("AF00000{line}"), 1)],
                ..BlastDefline::default()
            })
            .collect();
        ParsedSubject::new(DeflineSet {
            deflines,
            utf8: false,
        })
        .unwrap()
        .found_instead(title_apart.clone())
    };
    let error = check_shown_parsed_subject(
        &titled(&[""]),
        false,
        true,
        || crate::seqdb::Oid::of_unrestricted(0),
        "BLASTN",
    )
    .unwrap_err()
    .to_string();
    assert!(error.contains("can make that sequence's title"), "{error}");
    assert!(check_shown_parsed_subject(
        &titled(&[""]),
        false,
        false,
        || crate::seqdb::Oid::of_unrestricted(0),
        "BLASTN"
    )
    .is_ok());
    let heading = titled(&["alpha, partial [Homo sapiens]", ""]);
    assert!(check_shown_parsed_subject(
        &heading,
        true,
        false,
        || crate::seqdb::Oid::of_unrestricted(0),
        "BLASTP"
    )
    .is_err());
    let bracket = titled(&["alpha, partial [Homo sapiens]"]);
    assert!(check_shown_parsed_subject(
        &bracket,
        true,
        true,
        || crate::seqdb::Oid::of_unrestricted(0),
        "BLASTP"
    )
    .is_ok());
    // A local id `Subject_N` that the title's first word replaces, of the target or of
    // another definition line: the word can depend on the source for a nucleotide and for a
    // protein title ending in `]`; refused where a printed id shows the word.
    use crate::report::tabular::PrintedIds;
    let (subject_ids, all_ids) = (
        PrintedIds {
            subject: true,
            all: false,
        },
        PrintedIds {
            subject: false,
            all: true,
        },
    );
    let local = || ParsedSeqId::Local(ObjectId::Str(b"Subject_1".to_vec()));
    let replaced = ParsedSubject::new(one_defline(vec![local()]))
        .unwrap()
        .found_instead(title_apart.clone());
    assert!(replaced.check_tabular_ids(false).is_ok());
    let error = replaced.check_printed_word(false, subject_ids).unwrap_err();
    assert!(
        error.contains("whose first word replaces a printed id"),
        "{error}"
    );
    assert!(replaced.check_printed_word(false, all_ids).is_err());
    assert!(replaced
        .check_printed_word(false, PrintedIds::default())
        .is_ok());
    assert!(replaced.check_printed_word(true, subject_ids).is_ok());
    let second = ParsedSubject::new(DeflineSet {
        deflines: vec![
            one_defline(vec![gb("AAA00001", 1)]).deflines.remove(0),
            one_defline(vec![local()]).deflines.remove(0),
        ],
        utf8: false,
    })
    .unwrap()
    .found_instead(title_apart.clone());
    assert!(second.check_printed_word(false, subject_ids).is_ok());
    assert!(second.check_printed_word(false, all_ids).is_err());
    assert!(second.check_printed_word(true, all_ids).is_ok());
    // A replaced id beside a better one is not printed (`GetSeqIdListString`).
    let beside = ParsedSubject::new(one_defline(vec![gb("AAA00001", 1), local()]))
        .unwrap()
        .found_instead(title_apart.clone());
    assert!(beside.check_printed_word(false, subject_ids).is_ok());
    assert!(beside.check_printed_word(false, all_ids).is_ok());
    let bracket = ParsedSubject::new(DeflineSet {
        deflines: vec![BlastDefline {
            title: Some(b"alpha, partial [Homo sapiens]".to_vec()),
            ids: vec![local()],
            ..BlastDefline::default()
        }],
        utf8: false,
    })
    .unwrap()
    .found_instead(title_apart);
    assert!(bracket.check_printed_word(true, subject_ids).is_err());
    // The other copies are refused as before: the taxonomy texts by every report that reads
    // the Bioseq, the taxids by those that write them.
    let texts = ParsedSubject::new(one_defline(vec![gb("AAA00001", 1)]))
        .unwrap()
        .found_instead(Some(FoundInstead::CopyApart(
            DbSequence::of_unrestricted(3),
            CopyApart::TaxonomyTexts,
        )));
    assert!(texts.fetched(false, HitLoad::Loaded).is_err());
    assert!(texts.generated_title_fetched().is_ok());
    let taxids = ParsedSubject::new(one_defline(vec![gb("AAA00001", 1)]))
        .unwrap()
        .found_instead(Some(FoundInstead::OtherTaxids(
            DbSequence::of_unrestricted(3),
        )));
    assert!(taxids.fetched(false, HitLoad::Loaded).is_ok());
    assert!(taxids.generated_title_fetched().is_ok());
}

// Line DBID N1b L1 probe: of a nucleotide `lcl|Subject_1` without a title and with taxid 9606,
// NCBI's tabular id is the first word of the title it makes from the source where the
// taxonomy database names the taxid (`Homo`); a protein's is `unnamed` either way (probe of
// line RG T5, `T/t5/out/ncbi/s.*.ids`: `Homo`, `Uncultured`, `unnamed`). A source that
// LOSAT refuses (a lookup that crashes NCBI, a named RefSeq record) refuses the word.
#[test]
fn a_tabular_word_of_a_title_made_from_the_source_names_the_organism() {
    use crate::report::tabular::PrintedIds;
    let subject = |first: &str, taxid: Option<i32>, source: SourceTaxname| {
        ParsedSubject::new(DeflineSet {
            deflines: vec![BlastDefline {
                ids: vec![match first.strip_prefix("ref|") {
                    Some(accession) => ParsedSeqId::Other(crate::seqid::model::TextseqId {
                        accession: Some(accession.as_bytes().to_vec()),
                        version: Some(1),
                        ..Default::default()
                    }),
                    None => ParsedSeqId::Local(ObjectId::Str(first.as_bytes().to_vec())),
                }],
                taxid,
                ..BlastDefline::default()
            }],
            utf8: false,
        })
        .unwrap()
        .with_source(true, |taxid| {
            assert_eq!(taxid, 9606);
            source
        })
    };
    let named = || SourceTaxname::Named(std::sync::Arc::from(&b"uncultured bacterium"[..]));
    let printed = PrintedIds::of(None);
    let local = subject("Subject_1", Some(9606), named());
    assert!(local.check_printed_word(false, printed).is_ok());
    let [id, _, _] = local.tabular_ids(false).unwrap().unwrap();
    assert_eq!(text(&id), "Uncultured");
    let [id, _, _] = local.tabular_ids(true).unwrap().unwrap();
    assert_eq!(text(&id), "unnamed");
    assert_eq!(
        text(&local.bioseq_title(true, true).unwrap().text),
        "unnamed protein product [uncultured bacterium]"
    );
    assert_eq!(
        text(&local.bioseq_title(false, false).unwrap().text),
        "Uncultured bacterium"
    );
    let unnamed = subject("Subject_1", Some(9606), SourceTaxname::Unnamed);
    assert!(unnamed.tabular_ids(false).is_ok());
    assert_eq!(text(&unnamed.bioseq_title(false, false).unwrap().text), "");
    let failed = subject(
        "Subject_1",
        Some(9606),
        SourceTaxname::Refused("a failed lookup"),
    );
    assert_eq!(failed.tabular_ids(false).unwrap_err(), "a failed lookup");
    assert_eq!(failed.tabular_ids(true).unwrap_err(), "a failed lookup");
    // Without a taxid the Bioseq has no source: nothing is looked up.
    let none = ParsedSubject::new(DeflineSet {
        deflines: vec![BlastDefline {
            ids: vec![ParsedSeqId::Local(ObjectId::Str(b"Subject_1".to_vec()))],
            ..BlastDefline::default()
        }],
        utf8: false,
    })
    .unwrap()
    .with_source(true, |_| panic!("no source to name"));
    assert_eq!(none.source(), &SourceTaxname::Unnamed);
    // A named RefSeq chromosome gets the name (`x_SetTitleFromNC` makes nothing of a database
    // Bioseq), a protein's not upper-cased and not `unnamed protein product`; an unnamed one
    // keeps its empty title.
    let refseq = subject("ref|NC_000001", Some(9606), named());
    assert!(matches!(refseq.source(), SourceTaxname::Named(_)));
    assert_eq!(
        text(&refseq.bioseq_title(false, false).unwrap().text),
        "Uncultured bacterium"
    );
    assert_eq!(
        text(&refseq.bioseq_title(true, false).unwrap().text),
        "uncultured bacterium"
    );
    let refseq = subject("ref|NC_000001", Some(9606), SourceTaxname::Unnamed);
    assert_eq!(refseq.source(), &SourceTaxname::Unnamed);
}

// NCBI writes `Sequence with id AB000010 no longer exists in database...alignment skipped` in
// place of each alignment of a sequence whose heading's generated title it cannot decode (probe
// of line RG T5, `pt.100009.*.f0`); a title it can decode, or a stored one, is shown.
#[test]
fn a_heading_that_does_not_decode_names_the_seq_align_id() {
    let subject = |title: Option<&[u8]>, name: &[u8]| {
        ParsedSubject::new(DeflineSet {
            deflines: vec![BlastDefline {
                ids: vec![gb("AB000010", 1)],
                title: title.map(<[u8]>::to_vec),
                taxid: Some(100009),
                ..BlastDefline::default()
            }],
            utf8: false,
        })
        .unwrap()
        .with_source(false, |_| SourceTaxname::Named(std::sync::Arc::from(name)))
    };
    let bad = subject(None, b"Bad \x81 name");
    assert_eq!(
        bad.heading_skipped_id(false, false).as_deref(),
        Some(&b"AB000010"[..])
    );
    // The heading's own making of the title gives the same id (one GenerateDefline).
    assert_eq!(
        bad.heading(false, false, None).unwrap().unwrap_err(),
        bad.heading_skipped_id(false, false).unwrap()
    );
    assert_eq!(text(&bad.description(false).1.text), "Unknown");
    assert_eq!(
        subject(None, b"Homo sapiens").heading_skipped_id(false, false),
        None
    );
    assert_eq!(
        text(
            &subject(None, b"Homo sapiens")
                .heading(false, false, None)
                .unwrap()
                .unwrap()
        ),
        ">AB000010.1 Homo sapiens\n"
    );
    assert_eq!(
        subject(Some(b"stored"), b"Bad \x81 name").heading_skipped_id(true, false),
        None
    );
    assert!(subject(Some(b"stored"), b"Bad \x81 name")
        .heading(true, false, None)
        .unwrap()
        .is_ok());
}

#[test]
fn pdb_ids_without_a_chain_match_any_chain_of_the_molecule() {
    let pdb = |chain_id: Option<&str>| {
        let id = ParsedSeqId::Pdb(PdbSeqId {
            mol: b"1ABC".to_vec(),
            chain: chain_id.map(|id| i32::from(id.as_bytes()[0])),
            rel: None,
            chain_id: chain_id.map(|id| id.as_bytes().to_vec()),
        });
        ParsedSubject::new(one_defline(vec![id])).unwrap()
    };
    let joined =
        |a: ParsedSubject, b: ParsedSubject| joined_in_reports(a.alignment_id(), b.alignment_id());
    assert!(joined(pdb(None), pdb(Some("AA"))));
    assert!(!joined(pdb(Some("A")), pdb(Some("B"))));
}

/// `joins_as_copy` of the subjects of ranks `earlier` and `later` of `parsed` (the subjects with
/// parsed Seq-ids by rank): false where either has none.
fn rank_joins_as_copy(
    parsed: &[Option<std::sync::Arc<ParsedSubject>>],
    earlier: usize,
    later: usize,
) -> bool {
    match (
        parsed.get(earlier).and_then(Option::as_deref),
        parsed.get(later).and_then(Option::as_deref),
    ) {
        (Some(earlier), Some(later)) => joins_as_copy(earlier, later),
        _ => false,
    }
}

// Line DBID N3: the copies of one record in the databases of an alias (three of r1, two of
// r3, the b ones with taxid 9606 in pjoin_abt) are joined; r6 (r1's letters under another id)
// and a Seq-align id that matches another one's without being its copy (pfound_v5's
// gb|DDD00004| and gb|DDD00004.1|, pdb|2XYZ| and pdb|2XYZ|AA) are not.
#[test]
fn copies_of_one_record_are_joined_and_other_matching_ids_are_not() {
    let open = |name: &str| {
        let base = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/ids")
            .join(name);
        let db = SeqDb::open(base.to_str().unwrap(), SeqType::Protein).unwrap();
        (0..db.num_seqs())
            .map(|ordinal| ParsedSubject::new(db.defline_set(ordinal).unwrap()).unwrap())
            .collect::<Vec<_>>()
    };
    // a: r1 r2 r3, b: r1 r3 r4 r6, c: r1.
    for name in ["pjoin_abc", "pjoin_abt"] {
        let s = open(name);
        assert_eq!(s.len(), 8);
        for (earlier, later) in [(0, 3), (3, 0), (3, 7), (7, 0), (2, 4)] {
            assert!(
                joins_as_copy(&s[earlier], &s[later]),
                "{name} {earlier} {later}"
            );
        }
        for (earlier, later) in [(7, 6), (6, 3), (0, 1), (2, 5)] {
            assert!(
                !joined_in_reports(s[earlier].alignment_id(), s[later].alignment_id()),
                "{name} {earlier} {later}"
            );
            assert!(
                !joins_as_copy(&s[earlier], &s[later]),
                "{name} {earlier} {later}"
            );
        }
    }
    let s = open("pfound_v5");
    for prefix in ["gb|DDD00004", "pdb|2XYZ|"] {
        let pair: Vec<&ParsedSubject> = s
            .iter()
            .filter(|subject| subject.alignment_fasta().starts_with(prefix.as_bytes()))
            .collect();
        assert_eq!(pair.len(), 2, "{prefix}");
        assert!(
            joined_in_reports(pair[0].alignment_id(), pair[1].alignment_id()),
            "{prefix}"
        );
        assert!(!joins_as_copy(pair[0], pair[1]), "{prefix}");
    }
    let parsed: Vec<Option<std::sync::Arc<ParsedSubject>>> = open("pjoin_abc")
        .into_iter()
        .map(|subject| Some(std::sync::Arc::new(subject)))
        .chain([None])
        .collect();
    assert!(rank_joins_as_copy(&parsed, 3, 0));
    assert!(!rank_joins_as_copy(&parsed, 0, 8));
    assert!(!rank_joins_as_copy(&parsed, 8, 0));
}

#[test]
fn refseq_accessions_whose_empty_titles_come_from_the_source() {
    use crate::seqid::model::{PdbSeqId, TextseqId};
    let flags_of = |accession: &str| {
        let id = ParsedSeqId::Other(TextseqId {
            accession: Some(accession.as_bytes().to_vec()),
            ..TextseqId::default()
        });
        let f = bioseq_facts(&[id]);
        (
            f.refseq_chromosome_or_ncrna,
            f.refseq_mrna,
            f.refseq_contig,
            f.refseq_unique_prot,
        )
    };
    for (accession, expected) in [
        ("NC_000001", (true, false, false, false)),
        ("AC_000001", (true, false, false, false)),
        ("NM_000001", (false, true, false, false)),
        ("NM_000000001", (false, true, false, false)),
        ("XM_000000001", (false, true, false, false)),
        ("NR_000001", (true, false, false, false)),
        ("NR_000000001", (false, false, false, false)),
        ("NC_0000001", (false, false, false, false)),
        ("NP_000001", (false, false, false, false)),
        ("NT_000001", (false, false, true, false)),
        ("NZ_AA000001", (false, false, true, false)),
        ("WP_000000001", (false, false, false, true)),
        ("XR_000001", (false, false, false, false)),
    ] {
        assert_eq!(flags_of(accession), expected, "{accession}");
    }
    // NCBI keeps m_PDBChainID set when a later PDB Seq-id sets only m_PDBChain.
    let pdb_facts = bioseq_facts(&[
        ParsedSeqId::Pdb(PdbSeqId {
            mol: b"1ABC".to_vec(),
            chain: None,
            chain_id: Some(b"AA".to_vec()),
            rel: None,
        }),
        ParsedSeqId::Pdb(PdbSeqId {
            mol: b"1ABC".to_vec(),
            chain: Some(b'B' as i32),
            chain_id: None,
            rel: None,
        }),
    ]);
    assert_eq!(pdb_facts.pdb, Some((b"AA".to_vec(), b'B' as i32)));
}
/// The subject of a `-subject` record read with `-parse_deflines` (`ParsedSubject::of_record`).
fn record_subject(defline: &str, protein: bool) -> ParsedSubject {
    record_subject_of(defline.as_bytes(), protein)
}

/// `record_subject` of a defline of any bytes.
fn record_subject_of(defline: &[u8], protein: bool) -> ParsedSubject {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    let mut fasta = defline.to_vec();
    fasta.extend_from_slice(if protein { b"\nMKV\n" } else { b"\nACGT\n" });
    let config = ReaderConfig::subject("BLASTN", protein, false).with_parse_deflines(true);
    let mut source = FastaInputSource::from_bytes(&fasta, config);
    let record = read_all(&mut source, &mut |_| Ok(())).unwrap().remove(0);
    ParsedSubject::of_record(record.believed().unwrap(), &record.title)
}

// NCBI BLAST+ 2.17.0 -parse_deflines -subject (probe `T/t7/review` of line RG, `C.lclS9`,
// `J.pS9tpa`): a parsed `lcl|Subject_9` keeps its id (`s_ReplaceLocalId` with `parse_local`),
// and `GetSeqIdList` puts the first word of the title generated from the rest of the defline
// in its place: `s7` of `TPA: s7 third ~`; where that title is in no encoding NCBI guesses the
// lookup throws (`sseqid` Unknown, `sall*` the Seq-align id `Subject_9`), a record's
// definition line is never looked up.
#[test]
fn parsed_subject_ids_of_a_title_ncbi_cannot_decode_fail_the_lookup() {
    let decodable = record_subject(">lcl|Subject_9 TPA: s7 third ~", false);
    assert_eq!(
        decodable.tabular_ids(false).unwrap().unwrap()[2],
        b"s7".to_vec()
    );
    let bad = record_subject_of(b">lcl|Subject_9 bad x\x81y title", false);
    assert_eq!(bad.tabular_ids(false).unwrap(), None);
    assert_eq!(bad.tabular_saccver(false).unwrap(), None);
    assert!(bad.check_tabular_ids(false).is_ok());
    assert_eq!(
        bad.alignment_tabular_ids(),
        [b"Subject_9".to_vec(), b"Subject_9".to_vec()]
    );
    assert_eq!(bad.skipped_id(), b"Subject_9");
    let all = bad.all_tabular_ids(false).unwrap();
    assert!(!all.failed);
    assert_eq!(text(&all.ids[0].id), "Subject_9");
}

// NCBI BLAST+ 2.17.0 (probe `wqa117/I-S4/pr.py` family 45 of #2271, the query
// `>gb|AAA00001.1| bad\x81title` with the sequences `gb|AAA00001|` and `gb|AAA00001.1|`): the scope
// finds the query for both, its title throws, and the `catch` of each description line keeps the
// Seq-align id of its hit (`AAA00001 Unknown`, `AAA00001.1 Unknown`; before, the query's id in
// both). A title that does not throw is written with the found Bioseq's id and, with
// `-show_gis`, its GI, whatever the Seq-align id is (`GetDisplayIds` without Blast-def-lines).
#[test]
fn a_query_in_a_subject_s_place_keeps_the_seq_align_id_of_the_hit() {
    let id = |text: &str| {
        crate::seqid::parse::seq_id_from_text(
            text.as_bytes(),
            crate::seqid::accguide::parse_flags::ANY_RAW,
            &mut |_| {},
        )
        .expect("a Seq-id")
    };
    let versionless = id("gb|AAA00001|");
    let bad = record_subject_of(b">gb|AAA00001.1| bad\x81title", true).with_molecule(true);
    let place = bad.clone().in_place_of(&versionless);
    let line = |record: &ParsedSubject| {
        let (start, title, caught) = record.description_line(true);
        let text = |bytes: &[u8]| text(bytes).to_string();
        (text(&start), text(&title.text), caught)
    };
    let unknown = |id: &str| (format!("{id} "), "Unknown".to_string(), true);
    assert_eq!(line(&bad), unknown("AAA00001.1"));
    assert_eq!(line(&place), unknown("AAA00001"));
    assert_eq!(place.skipped_id(), b"AAA00001");
    assert_eq!(place.record_bioseq_ids(), bad.record_bioseq_ids());
    // By its own id it is the query's record.
    assert_eq!(bad.skipped_id(), b"AAA00001");
    assert_eq!(bad.clone().in_place_of(&id("gb|AAA00001.1|")), bad);

    let titled = record_subject_of(b">gi|777|gb|AAA00001.1| fine", true).with_molecule(true);
    for show_gis in [false, true] {
        let titled = titled.clone().showing_gis(show_gis);
        // An id that the Bioseq does not hold shows the same line.
        for other in [&versionless, &id("lcl|other")] {
            assert_eq!(line(&titled.clone().in_place_of(other)), line(&titled));
        }
    }
}

// NCBI BLAST+ 2.17.0 -parse_deflines -subject (probe `DI7/ws/pd_sub.py`, 2026-11-01): `sseqid`,
// `sacc`, `saccver`, `sallseqid`, the outfmt 0 heading and description of a record.
#[test]
fn records_read_with_parse_deflines_follow_the_ncbi_oracle() {
    for (defline, protein, ids, all, heading, local) in [
        (
            ">NM_000003.1 x y",
            false,
            ["ref|NM_000003.1|", "NM_000003", "NM_000003.1"],
            "ref|NM_000003.1|",
            ">NM_000003.1 x y\n",
            false,
        ),
        (
            ">plain1 a",
            false,
            ["plain1", "plain1", "plain1"],
            "plain1",
            ">plain1 a\n",
            false,
        ),
        (
            ">tpg|BK000001.1| y",
            false,
            ["tpg|BK000001.1|", "BK000001", "BK000001.1"],
            "tpg|BK000001.1|",
            ">BK000001.1 TPA: y\n",
            false,
        ),
        (">s1", false, ["s1", "s1", "s1"], "s1", ">s1 \n", false),
        (
            ">lcl|Subject_1 x y",
            false,
            ["x", "x", "x"],
            "Subject_1",
            "",
            true,
        ),
        (
            ">",
            false,
            ["Subject_1", "Subject_1", "Subject_1"],
            "Subject_1",
            "",
            true,
        ),
        (
            ">",
            true,
            ["unnamed", "unnamed", "unnamed"],
            "Subject_1",
            "",
            true,
        ),
    ] {
        let subject = record_subject(defline, protein);
        let shown = subject.tabular_ids(protein).unwrap().unwrap();
        assert_eq!(
            shown.map(|id| String::from_utf8(id).unwrap()),
            ids,
            "{defline}"
        );
        let all_ids = subject.all_tabular_ids(protein).unwrap().ids;
        assert_eq!(text(&all_ids[0].id), all, "{defline}");
        assert_eq!(subject.shown_as_record(), local, "{defline}");
        if !local {
            assert_eq!(
                text(&subject.heading(protein, false, None).unwrap().unwrap()),
                heading,
                "{defline}"
            );
            assert!(subject.first_title().is_empty() || defline.contains(' '));
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2308-2366
// NCBI BLAST+ 2.17.0 (the search programs' `-subject` with `-parse_deflines`, and
// blast_formatter of an archive whose `-subject` Bioseq holds these ids): the heading of a
// Bioseq without a Blast-def-line set hides its best id where that is a `lcl|Subject_` or
// `gnl|BL_ORD_ID` id (`gi|N|` stays under `-show_gis`), and always writes the space before the
// title; any other best id is shown.
#[test]
fn a_record_heading_hides_a_subject_or_ordinal_best_id() {
    let heading = |ids: &str, title: &str, show_gis: bool| {
        let ids = crate::seqid::parse::parse_ids(ids.as_bytes(), 0, &mut |_| {})
            .unwrap()
            .into_iter()
            .flatten()
            .collect();
        let believed = crate::blastinput::fasta_reader::believed::BelievedIds::new(
            ids,
            crate::report::archive::bioseq::SeqLocStrand::Unknown,
        );
        let subject = ParsedSubject::of_record(&believed, title.as_bytes()).showing_gis(show_gis);
        String::from_utf8(subject.heading(false, false, None).unwrap().unwrap()).unwrap()
    };
    let one = "s1 subject one";
    for (ids, title, show_gis, expected) in [
        ("gi|123456|lcl|Subject_1", one, false, "> s1 subject one\n"),
        (
            "gi|123456|lcl|Subject_1",
            one,
            true,
            ">gi|123456| s1 subject one\n",
        ),
        ("gi|123456|lcl|Subject_1", "", true, ">gi|123456| \n"),
        ("gnl|BL_ORD_ID|7", one, false, "> s1 subject one\n"),
        (
            "lcl|Subject_1|gnl|BL_ORD_ID|7",
            one,
            false,
            "> s1 subject one\n",
        ),
        // Guards: a best id of another kind is shown.
        ("gi|123456|lcl|s1", one, false, ">s1 s1 subject one\n"),
        (
            "gi|123456|lcl|s1",
            one,
            true,
            ">gi|123456|s1 s1 subject one\n",
        ),
        (
            "gb|AB000001.1|lcl|Subject_1",
            one,
            false,
            ">AB000001.1 s1 subject one\n",
        ),
    ] {
        assert_eq!(
            heading(ids, title, show_gis),
            expected,
            "{ids} {title:?} -show_gis {show_gis}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2368-2463
// NCBI BLAST+ 2.17.0 blast_formatter `-outfmt 0 -num_descriptions 0` of a `-subject` Bioseq
// `lcl|Subject_1` titled `s1 subject one` that holds binary definition lines (a user object
// ASN1_BlastDefLine; row `bl2_0d_o1a_ok_def_line`, finding N1 of #2271): `x_PrintDefLine` takes
// its branch of the Blast-def-lines, whose test `!(A) || B` writes the label of a
// `lcl|Subject_` id, writes the space only after a written id and takes the line's own title
// (generated only where it is empty), where a Bioseq without them hides the id, always writes
// the space and always generates the title.
#[test]
fn a_record_that_holds_binary_definition_lines_has_their_heading() {
    use crate::report::defline::{BioseqTitles, UnknownEncoding};
    let record = |ids: &str, show_gis: bool, binary: bool| {
        let ids = crate::seqid::parse::parse_ids(ids.as_bytes(), 0, &mut |_| {})
            .unwrap()
            .into_iter()
            .flatten()
            .collect();
        let believed = crate::blastinput::fasta_reader::believed::BelievedIds::new(
            ids,
            crate::report::archive::bioseq::SeqLocStrand::Unknown,
        );
        let mut subject = ParsedSubject::of_record(&believed, b"s1 subject one")
            .showing_gis(show_gis)
            .with_bioseq_titles(BioseqTitles::new(
                Err(UnknownEncoding),
                Err(UnknownEncoding),
            ));
        if binary {
            subject.set_binary_lines(true);
        }
        subject
    };
    let heading = |subject: &ParsedSubject| subject.heading(false, false, None).unwrap();
    for (ids, show_gis, expected) in [
        ("lcl|Subject_1", false, ">Subject_1 s1 subject one\n"),
        (
            "gi|123456|lcl|Subject_1",
            true,
            ">gi|123456|Subject_1 s1 subject one\n",
        ),
        ("gnl|BL_ORD_ID|7", false, ">s1 subject one\n"),
        ("gb|AB000001.1|", false, ">AB000001.1 s1 subject one\n"),
    ] {
        let held = record(ids, show_gis, true);
        assert!(!held.heading_of_bioseq(), "{ids}");
        assert_eq!(text(&heading(&held).unwrap()), expected, "{ids}");
        assert_eq!(held.heading_skipped_id(false, false), None, "{ids}");
        // Without binary definition lines the heading generates the title, which here cannot be
        // made: the Seq-id text in place of each alignment.
        let own = record(ids, show_gis, false);
        assert!(own.heading_of_bioseq(), "{ids}");
        assert!(heading(&own).is_err(), "{ids}");
        assert!(own.heading_skipped_id(false, false).is_some(), "{ids}");
    }
}

// NCBI BLAST+ 2.17.0 -parse_deflines (review RR3-a B1 of line RG X7-6, probes `E3.multi*`,
// `E3.multi2*`, `E3.multiown*`, `E3.multidb*`, 2026-12-09): a sequence without definition lines
// (a `-subject` record, or a query found in a subject's place) whose display id is
// `lcl|Subject_1` among other ids, in either order, has the heading `> later`, `>gi|5| later`
// with `-show_gis`: the id is left out (showalign.cpp:2335-2336). A database sequence with the
// same ids keeps its `lcl|Subject_` label (showalign.cpp:2421-2422).
#[test]
fn a_record_heading_leaves_out_a_subject_id_among_others() {
    let heading = |subject: &ParsedSubject| {
        text(&subject.heading(true, false, None).unwrap().unwrap()).to_owned()
    };
    for defline in [">gi|5|lcl|Subject_1 later", ">lcl|Subject_1|gi|5 later"] {
        let record = record_subject(defline, true);
        assert!(!record.shown_as_record(), "{defline}");
        assert_eq!(heading(&record), "> later\n", "{defline}");
        assert_eq!(
            heading(&record.showing_gis(true)),
            ">gi|5| later\n",
            "{defline}"
        );
    }
    let stored = ParsedSubject::new(DeflineSet {
        deflines: vec![BlastDefline {
            ids: vec![
                ParsedSeqId::Gi(5),
                ParsedSeqId::Local(ObjectId::Str(b"Subject_1".to_vec())),
            ],
            title: Some(b"later".to_vec()),
            ..BlastDefline::default()
        }],
        utf8: false,
    })
    .unwrap();
    assert_eq!(heading(&stored), ">Subject_1 later\n");
}

// NCBI BLAST+ 2.17.0 `blastp -num_threads 1` on the version 5 database `psfx` of line RG
// T5c (`tests/db_search/t5/make_t5.py --suffix-only`; rows `db.t5.sfx.blastp.*`): the heading
// of an untitled line, outfmt 18 and the tabular word of `lcl|Subject_9nn` show the target's
// title with its end rewritten from the first source (`x_AdjustProteinTitleSuffix`); the
// description (`fLeavePrefixSuffix`) keeps the stored end. Only those subjects ask for the
// source's name.
#[test]
fn a_protein_title_ending_in_a_bracket_gets_its_end_from_the_source() {
    use crate::algorithm::common::database::check_shown_parsed_subject;
    let set = |lines: &[(ParsedSeqId, &str, Option<i32>)]| DeflineSet {
        deflines: lines
            .iter()
            .map(|(id, title, taxid)| BlastDefline {
                ids: vec![id.clone()],
                title: (!title.is_empty()).then(|| title.as_bytes().to_vec()),
                taxid: *taxid,
                ..BlastDefline::default()
            })
            .collect(),
        utf8: false,
    };
    let bacillus = || SourceTaxname::Named(std::sync::Arc::from(&b"Bacillus sp."[..]));
    let named = |lines: &[(ParsedSeqId, &str, Option<i32>)], protein| {
        ParsedSubject::new(set(lines))
            .unwrap()
            .with_source(protein, |taxid| {
                assert_eq!(taxid, 100002);
                bacillus()
            })
    };
    // The first source comes from the second line.
    let heading = named(
        &[
            (gb("AC400001", 1), "alpha, partial [Bacillus sp.]", None),
            (gb("AD400001", 1), "", Some(100002)),
        ],
        true,
    );
    assert_eq!(heading.source(), &bacillus());
    assert_eq!(
        text(&heading.heading(true, false, None).unwrap().unwrap()),
        ">AC400001.1 alpha, partial [Bacillus sp.]\n AD400001.1 alpha [Bacillus sp.]\n"
    );
    assert_eq!(
        text(&heading.description(true).1.text),
        "alpha, partial [Bacillus sp.]"
    );
    assert!(check_shown_parsed_subject(
        &heading,
        true,
        true,
        || crate::seqdb::Oid::of_unrestricted(0),
        "BLASTP"
    )
    .is_ok());
    let deflines = heading.tax_deflines(true);
    assert!(matches!(
        &deflines[1].title,
        crate::report::tax_report::TaxTitle::Text(title) if title == b"alpha [Bacillus sp.]"
    ));
    // A nucleotide is not adjusted, and asks nothing.
    let nucleotide = ParsedSubject::new(set(&[
        (gb("AC400001", 1), "alpha, partial [Bacillus sp.]", None),
        (gb("AD400001", 1), "", Some(100002)),
    ]))
    .unwrap()
    .with_source(false, |_| panic!("a nucleotide title is not adjusted"));
    assert_eq!(
        text(&nucleotide.heading(false, false, None).unwrap().unwrap()),
        ">AC400001.1 alpha, partial [Bacillus sp.]\n AD400001.1 alpha, partial [Bacillus sp.]\n"
    );
    // The tabular word of `lcl|Subject_9nn`.
    let local = |tag: &str| ParsedSeqId::Local(ObjectId::Str(tag.as_bytes().to_vec()));
    let word = named(
        &[(
            local("Subject_901"),
            "alpha, partial [Bacillus sp.]",
            Some(100002),
        )],
        true,
    );
    let [id, accession, version] = word.tabular_ids(true).unwrap().unwrap();
    assert_eq!([text(&id), text(&accession), text(&version)], ["alpha"; 3]);
    // Without a name (no taxonomy database) a ` [ ]` end goes.
    let nameless = ParsedSubject::new(set(&[(local("Subject_903"), "a, [ ]", Some(77777))]))
        .unwrap()
        .with_source(true, |_| SourceTaxname::Unnamed);
    assert_eq!(text(&nameless.tabular_ids(true).unwrap().unwrap()[0]), "a");
    // A title whose generated form no report shows (no untitled line, no replaced id), a
    // title not ending in `]` and a Bioseq without a source ask nothing.
    for lines in [
        vec![(
            gb("AC400002", 1),
            "alpha, partial [Bacillus sp.]",
            Some(100002),
        )],
        vec![
            (gb("AC400003", 1), "alpha protein", Some(100002)),
            (gb("AD400003", 1), "", Some(100002)),
        ],
        vec![
            (gb("AC400031", 1), "gg, partial [Bacillus sp.]", None),
            (gb("AD400031", 1), "", None),
        ],
    ] {
        let subject = ParsedSubject::new(set(&lines))
            .unwrap()
            .with_source(true, |_| panic!("no name is asked for {lines:?}"));
        assert_eq!(subject.source(), &SourceTaxname::Unnamed);
    }
    // An adjusted title of punctuation is read past its end (NCBI BLAST+ 2.17.0 crashes:
    // probe of line RG T5c, `pedge_e3`): refused.
    let edge = ParsedSubject::new(set(&[
        (gb("AG400003", 1), ", , [ ]", Some(77777)),
        (gb("AH400003", 1), "", None),
    ]))
    .unwrap()
    .with_source(true, |_| SourceTaxname::Unnamed);
    let error = check_shown_parsed_subject(
        &edge,
        true,
        true,
        || crate::seqdb::Oid::of_unrestricted(0),
        "BLASTP",
    )
    .unwrap_err()
    .to_string();
    assert!(
        error.contains("definition line generator reads past the end"),
        "{error}"
    );
}

/// A lookup whose file cannot be read (line WQA D18 review r2 L1, 2026-11-21): NCBI crashes only
/// where it reads bytes of a file it has mapped and the system no longer gives them (a later read,
/// `SeqDbError::Read`: SIGBUS). A first byte that cannot be read where the file is opened
/// (`SeqDbError::Map`) is NCBI's failed mapping, an error it reports, also where LOSAT has no
/// text for it (a code without NCBI's text on WASI, Windows): LOSAT's text, as a file that does
/// not open.
#[test]
fn only_a_later_read_of_a_lookup_file_is_ncbis_crash() {
    use crate::seqdb::SeqDbError;
    let path = std::path::PathBuf::from("/d/db.psi");
    let later = LookupFailure::of_error(&SeqDbError::Read {
        path: path.clone(),
        source: std::io::Error::from_raw_os_error(5),
    });
    assert_eq!(later.what_ncbi_does(None), LookupFailure::NCBI_CRASHES);
    assert_eq!(later.ncbi_message(), None);
    let without_text = |error: SeqDbError| {
        let failure = LookupFailure::of_error(&error);
        assert_eq!(
            failure.what_ncbi_does(None),
            LookupFailure::NCBI_READS,
            "{error}"
        );
        assert_eq!(failure.ncbi_message(), None, "{error}");
        assert_eq!(failure.to_string(), error.to_string());
    };
    without_text(SeqDbError::Map {
        path: path.clone(),
        len: 64,
        source: std::io::Error::other("no system code"),
    });
    without_text(SeqDbError::Open {
        path,
        source: std::io::Error::other("no system code"),
    });
}

// DBID pfoff-3 (DECISIONS 62 (13); review 2 of the item, L7): where a pairwise report ends the
// run is decided on the alignments that it shows, after the sort and the cut: NCBI's probe
// `R/pfoff/p3` `bp.U1.b1.dflt.0` ends (exit 2) where `bp.U1.b1.sh4.0`, whose `-sorthits 4` puts
// a loaded subject first, writes skipped lines (exit 0), and `bp.U2.b1.dflt.3` (outfmt 3) ends
// where `bp.U2.b1.dflt.0` does not; a local Seq-align id is not looked up there, and
// `-num_alignments 0` shows none. The writer's decision (`aligned_end`) on its group and the
// subjects' own lookups (`lookup_throws`), and the group's reads as the checks before the rows
// make them (`QueryGroup::read_order`), which are the writer's.
#[test]
fn the_writer_ends_the_run_at_an_alignment_that_it_shows() {
    use crate::report::hit_sort::ReportSort;
    use crate::report::x_pairwise_par::{aligned_end, writer_reads, QueryGroup};
    let throws = || {
        Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        )))
    };
    let plain = |accession: &str| ParsedSubject::new(one_defline(vec![gb(accession, 1)])).unwrap();
    let local = ParsedSubject::new(one_defline(vec![ParsedSeqId::Local(ObjectId::Str(
        b"ENST1".to_vec(),
    ))]))
    .unwrap();
    // Subject 0 throws and comes first by E-value; 1 loads and comes first by bit score; 2
    // throws. With `local_first`, 0's Seq-align id is a local one.
    let parsed = |local_first: bool| {
        vec![
            if local_first {
                local.clone().found_instead(throws())
            } else {
                plain("AAA00001").found_instead(throws())
            },
            plain("AAA00002"),
            plain("AAA00003").found_instead(throws()),
        ]
    };
    let rows: Vec<crate::report::pairwise::PairwiseHit> =
        [(0, 30.0, 1e-20), (1, 90.0, 1e-10), (2, 20.0, 1e-5)]
            .into_iter()
            .map(|(s_idx, bit_score, e_value)| {
                crate::report::pairwise::PairwiseHit::from(crate::common::Hit {
                    identity: 100.0,
                    length: 10,
                    mismatch: 0,
                    gapopen: 0,
                    q_start: 1,
                    q_end: 10,
                    s_start: 1,
                    s_end: 10,
                    e_value,
                    bit_score,
                    num_ident: 10,
                    query_frame: 1,
                    query_length: 0,
                    q_idx: 0,
                    s_idx,
                    raw_score: 25,
                    sort_query_offset: 0,
                    sort_query_end: 0,
                    sort_subject_offset: 0,
                    sort_subject_end: 0,
                    has_sort_offsets: false,
                    gap_info: None,
                    num_positives: 10,
                })
            })
            .collect();
    // Where the writer ends the run, as the position among the shown alignments.
    let end = |after: AfterThrow, hits: Option<u8>, alignments: usize, local_first: bool| {
        let parsed = parsed(local_first);
        // What the writer's lookups throw, from the subjects themselves.
        let lookups: Vec<Option<crate::ncbi_exception::NcbiException>> =
            parsed.iter().map(ParsedSubject::lookup_throws).collect();
        let reading = crate::report::pairwise::PairwiseReading {
            sort: ReportSort { hits, hsps: None },
            shown: Shown {
                descriptions: 0,
                alignments,
            },
        };
        let reads = QueryGroup::read_order(
            rows.iter().map(|row| (row.hit.s_idx, row)),
            |row| crate::report::hit_sort::HspScores::of(row),
            (|_, _| false, |_, _| false),
            crate::report::x_pairwise_par::SortReread::BY_SUBJECTS,
            reading,
            false,
            None,
        );
        let writer = writer_reads(&rows, (|_, _| false, |_, _| false), reading, false, None);
        assert_eq!(reads, writer);
        let aligned: Vec<u32> = (0..writer.aligned)
            .map(|hit| writer.hits[hit][0] as u32)
            .collect();
        aligned_end(after, &aligned, |s_idx| {
            lookups[s_idx as usize]
                .as_ref()
                .map(|exception| (exception, parsed[s_idx as usize].alignment_id_is_local()))
        })
        .map(|(at, _)| at)
    };
    let every = usize::MAX;
    // Outfmt 0 ends at its first alignment where it throws, not after `-sorthits` moves a
    // loaded one first, nor with no alignment shown.
    assert_eq!(
        end(
            AfterThrow::SkipsAlignment { html: false },
            None,
            every,
            false
        ),
        Some(0)
    );
    assert_eq!(
        end(
            AfterThrow::SkipsAlignment { html: false },
            Some(1),
            every,
            false
        ),
        None
    );
    assert_eq!(
        end(AfterThrow::SkipsAlignment { html: false }, None, 0, false),
        None
    );
    assert_eq!(
        end(
            AfterThrow::SkipsAlignment { html: false },
            None,
            every,
            true
        ),
        None
    );
    // Outfmt 1 to 4 end at the first shown alignment that throws, a local one too, unless
    // the cut leaves none.
    assert_eq!(
        end(
            AfterThrow::EndsAtAlignment { html: false },
            Some(1),
            every,
            false
        ),
        Some(1)
    );
    assert_eq!(
        end(
            AfterThrow::EndsAtAlignment { html: false },
            None,
            every,
            true
        ),
        Some(0)
    );
    assert_eq!(
        end(
            AfterThrow::EndsAtAlignment { html: false },
            Some(1),
            1,
            false
        ),
        None
    );
    for other in [
        AfterThrow::EndsRun,
        AfterThrow::EndsReport,
        AfterThrow::WritesRow,
    ] {
        assert!(!other.is_pairwise());
        assert_eq!(other.alignment_end([0], |_| true, |_| false), None);
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:686-700
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1984
// A hit that the reread after a sort joined of several records: its description line reads its
// first subject alone, its alignments each subject, copies too, in their order
// ([`PairwiseReads::subjects`]).
#[test]
fn a_joined_hit_reads_each_of_its_subjects() {
    let subjects = |hits: &[&[usize]], described: usize, aligned: usize| {
        PairwiseReads {
            hits: hits.iter().map(|hit| hit.to_vec()).collect(),
            described: (0..described).map(|hit| (hit, 0)).collect(),
            aligned,
        }
        .subjects()
    };
    let joined: [&[usize]; 2] = [&[0, 1, 2, 3, 4], &[5]];
    assert_eq!(subjects(&joined, 2, 2), [0, 5, 1, 2, 3, 4]);
    // The description lines alone: the first subject of each hit. NCBI takes a line from the
    // Seq-align that comes first in the hit's order and reads no later one, a copy (1) neither.
    assert_eq!(subjects(&joined, 2, 0), [0, 5]);
    assert_eq!(subjects(&joined, 0, 2), [0, 1, 2, 3, 4, 5]);
    // NCBI cuts the Seq-aligns to the hits whose alignments it shows before it loads any
    // (`PruneSeqalign`, align_format_util.cpp:1014-1040): 1 and 2, in hits after those, are not
    // read.
    assert_eq!(
        subjects(&[&[5], &[3, 4, 0], &[1], &[2]], 0, 2),
        [5, 3, 4, 0]
    );
    assert_eq!(subjects(&[&[0, 2, 1], &[3, 4], &[5]], 1, 1), [0, 2, 1]);
}

// The loads of a report by its hits: the first subject of each hit at the hit's place, the later
// ones, copies too, after all of those; the description lines' loads, one per line, and the
// alignments' in the order of the subjects.
#[test]
fn a_report_loads_every_subject_of_its_hits() {
    let reads = |described: &[(usize, usize)], aligned| PairwiseReads {
        hits: vec![vec![4, 1, 2], vec![], vec![7], vec![5, 4]],
        described: described.to_vec(),
        aligned,
    };
    let subjects = vec![Some(4), None, Some(7), Some(5), Some(1), Some(2), Some(4)];
    let firsts = [(0, 0), (2, 0)];
    let loads = |described: &[(usize, usize)], aligned| {
        let (loads, lines, alignments) = reads(described, aligned).loads();
        assert_eq!(loads, subjects, "{described:?} {aligned}");
        (lines, alignments)
    };
    let all = vec![0, 4, 5, 1, 2, 3, 6];
    assert_eq!(loads(&firsts, 4), (vec![0, 2], all));
    assert_eq!(loads(&firsts, 1), (vec![0, 2], vec![0, 4, 5]));
    assert_eq!(loads(&firsts, 0), (vec![0, 2], vec![]));
    assert_eq!(reads(&firsts, 4).subjects(), [4, 7, 1, 2, 5, 4]);
    assert_eq!(reads(&firsts, 0).subjects(), [4, 7]);
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:525-548
    // psiblast's table of two parts: a line loads the subject of the first HSP of its part, a
    // later one of the hit too, and a hit has a line in each part. The alignments then read only
    // what no line read; subject 4, in two hits, is read once for each.
    let parts = [(3, 1), (0, 2), (0, 0)];
    assert_eq!(loads(&parts, 1), (vec![6, 5, 0], vec![0, 4, 5]));
    assert_eq!(reads(&parts, 1).subjects(), [4, 2, 4, 1]);
    assert_eq!(reads(&parts, 0).subjects(), [4, 2, 4]);
}

// A program that shows every hit as its own sequence reads each hit once, as the copy of the
// lowest ordinal id: at the hit's description line, or at its first alignment.
#[test]
fn a_report_of_own_records_reads_each_hit_once_as_its_first_copy() {
    let reads = |described: &[(usize, usize)], aligned| PairwiseReads {
        hits: vec![vec![5, 2], vec![3], vec![4, 1]],
        described: described.to_vec(),
        aligned,
    };
    let lines = [(0, 0), (1, 0), (2, 1)];
    assert_eq!(reads(&lines, 3).named_subjects(), [2, 3, 1]);
    assert_eq!(reads(&lines[2..], 2).named_subjects(), [1, 2, 3]);
    assert_eq!(reads(&[], 1).named_subjects(), [2]);
    let every: Vec<usize> = reads(&[], 1).every_named_subject().collect();
    assert_eq!(every, [2, 3, 1]);
}

// Line RG T4b review b F2 (NCBI BLAST+ 2.17.0, probes `nb.pfo.bpe.na0.f{0,1,3}.rep.h` and
// `nb2.pfo.bpe.na0.f0.rep.p`): with `-html` the description line of a subject whose load throws
// ends the run (its `catch` makes the line's link, which loads the subject again outside any
// `catch`). Without `-html` the line is `Unknown` and the run goes on; with `-html` too where no
// shown line throws.
#[test]
fn an_html_description_line_whose_load_throws_ends_the_run() {
    // 1 and 3 throw.
    let end = |after: AfterThrow, described: std::ops::Range<usize>| {
        after.description_end(described, |key| key % 2 == 1)
    };
    for (html, after) in [false, true].into_iter().flat_map(|html| {
        [
            (html, AfterThrow::SkipsAlignment { html }),
            (html, AfterThrow::EndsAtAlignment { html }),
        ]
    }) {
        assert_eq!(end(after, 0..4), html.then_some(1), "{after:?}");
        assert_eq!(end(after, 0..1), None, "{after:?}");
        assert_eq!(end(after, 0..0), None, "{after:?}");
    }
    for after in [
        AfterThrow::EndsRun,
        AfterThrow::EndsReport,
        AfterThrow::WritesHit,
        AfterThrow::WritesRow,
    ] {
        assert_eq!(end(after, 0..4), None, "{after:?}");
    }
}

// DBID pfoff-3, NCBI 2.17.0 (probe `R/pfoff/p3`, `bp.U2.b1.dflt.0`, `bp.U2.b1.gis.0`): the
// description line of a subject whose load throws is the Seq-align id and `Unknown`
// (`x_GetDeflineInfo`'s catch), the id's FASTA form with `-show_gis` (no space), and its
// alignments' line names the accession without its version.
#[test]
fn a_thrown_description_is_the_alignment_id_and_unknown() {
    let refseq = ParsedSubject::new(one_defline(vec![ParsedSeqId::Other(
        crate::seqid::model::TextseqId {
            accession: Some(b"NP_100001".to_vec()),
            version: Some(1),
            ..Default::default()
        },
    )]))
    .unwrap();
    let line = |subject: &ParsedSubject| {
        let (mut start, title) = subject.thrown_description();
        start.extend_from_slice(&title.text);
        String::from_utf8(start).unwrap()
    };
    assert_eq!(line(&refseq), "NP_100001.1 Unknown");
    assert_eq!(
        line(&refseq.clone().showing_gis(true)),
        "ref|NP_100001.1|Unknown"
    );
    assert_eq!(refseq.skipped_id(), b"NP_100001");
    assert!(!refseq.alignment_id_is_local());
    // A GI Seq-align id is a reading of the model, not NCBI's bytes: no database makes a GI's
    // lookup throw (NCBI finds a GI by its ISAM index, not by the accession table whose
    // absence throws; review 1 of pfoff-3, L3), so no probe or fixture shows the line. What
    // can be tested is that it is made as the line of a loaded subject of that id
    // (`description_start`, which the probes check), then `Unknown`, after two spaces where
    // `-show_gis` wrote `gi|N|`.
    let gi = ParsedSubject::new(one_defline(vec![ParsedSeqId::Gi(1234)])).unwrap();
    for subject in [gi.clone(), gi.showing_gis(true)] {
        let (start, title) = subject.thrown_description();
        assert_eq!(start, subject.description_start());
        let gap: &[u8] = if subject.show_gis { b"  " } else { b"" };
        assert_eq!(title.text, [gap, b"Unknown"].concat());
    }
}

fn pdb_id(mol: &str, chain: Option<i32>, chain_id: Option<&str>) -> ParsedSeqId {
    ParsedSeqId::Pdb(PdbSeqId {
        mol: mol.as_bytes().to_vec(),
        chain,
        rel: None,
        chain_id: chain_id.map(|c| c.as_bytes().to_vec()),
    })
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:386-431
// The data loader looks up the Seq-id of the Seq-align id's handle and keeps the sequence only
// where one of its ids compares equal to it: a record whose only id is `pdb` with chain 321
// (`char` 65 for the handle) is not served, and NCBI BLAST+ 2.17.0 writes the `catch` of each
// read (line RG-KB item 12, `i12/ncbi`: `1AB1_A Unknown`, `Sequence with id 1AB1_A no longer
// exists in database...alignment skipped`).
#[test]
fn a_pdb_chain_that_the_handle_changes_finds_no_bioseq() {
    let unserved = lines(vec![vec![pdb_id("1AB1", Some(321), None)]]);
    assert!(unserved.scope_finds_none());
    assert_eq!(
        unserved.loader_id().into_owned(),
        pdb_id("1AB1", Some(65), None)
    );
    let (start, title, caught) = unserved.description_line(true);
    assert_eq!(
        (text(&start), text(&title.text), caught),
        ("1AB1_A ", "Unknown", true)
    );
    assert_eq!(
        unserved.heading(true, false, None).unwrap(),
        Err(b"1AB1_A".to_vec())
    );
    assert_eq!(
        unserved.heading_skipped_id(true, false).as_deref(),
        Some(&b"1AB1_A"[..])
    );
    assert!(matches!(unserved.prefetched(), Prefetched::Nothing));
    // The record is not refused for what the lookup finds: the formats write the `catch`.
    assert_eq!(unserved.fetched(true, HitLoad::Loaded), Ok(()));
    // Chains that the handle keeps, and a second id that the handle's Seq-id matches, are served.
    for served in [
        lines(vec![vec![pdb_id("1AB1", Some(65), None)]]),
        lines(vec![vec![pdb_id("1AB1", Some(-5), None)]]),
        lines(vec![vec![pdb_id("1AB1", None, None)]]),
        lines(vec![vec![pdb_id("1AB1", Some(66), Some("A"))]]),
        lines(vec![vec![
            gb("AB600001", 1),
            pdb_id("1AB1", Some(321), None),
        ]]),
    ] {
        assert!(!served.scope_finds_none(), "{:?}", served.alignment_id());
        assert!(!served.description_line(true).2);
    }
    // Where the handle's Seq-id is held by another definition line than the Seq-align id's, the
    // Bioseq NCBI builds is made of that line: the description line, the organism report and the
    // heading's title of an untitled line show its title; the heading lists the sequence's own
    // lines (review 2 of line RG-KB item 12, N3: probes `e15_twoline`, `e15nt`).
    use crate::algorithm::common::database::description_line_refusal;
    let two_lines = |first: Option<&[u8]>| {
        ParsedSubject::new(DeflineSet {
            deflines: vec![
                BlastDefline {
                    title: first.map(<[u8]>::to_vec),
                    ids: vec![pdb_id("1AB1", Some(321), None)],
                    ..BlastDefline::default()
                },
                BlastDefline {
                    title: Some(b"u".to_vec()),
                    ids: vec![pdb_id("1AB1", Some(65), Some("A"))],
                    ..BlastDefline::default()
                },
            ],
            utf8: false,
        })
        .unwrap()
    };
    let other_line = two_lines(Some(b"t"));
    assert!(!other_line.scope_finds_none());
    assert_eq!(
        description_line_refusal(&other_line, HitLoad::Loaded, true),
        None
    );
    let (start, title, caught) = other_line.description_line(true);
    assert_eq!(
        (text(&start), text(&title.text), caught),
        ("1AB1_A ", "u", false)
    );
    assert_eq!(
        text(&other_line.heading(true, false, None).unwrap().unwrap()),
        ">1AB1_A t\n 1AB1_A u\n"
    );
    let untitled = two_lines(None);
    assert_eq!(
        text(&untitled.heading(true, false, None).unwrap().unwrap()),
        ">1AB1_A u\n 1AB1_A u\n"
    );
    assert_eq!(other_line.fetched(true, HitLoad::Loaded), Ok(()));
    assert!(matches!(other_line.prefetched(), Prefetched::Itself));
    // One line that holds both chains: NCBI's Bioseq reads the line's first pdb id, which is not
    // the handle's, so `GetBioseqNoData` throws `Error: oid headers do not contain target
    // gi/seq_id.` (line DBID pfoff-9): prefetch stops with exit 2, prefetch-off reports handle it
    // through `HitLoads` (`HitLoad::Throws` / `HitLoad::Unread`), psiblast's PSSM catches it, and
    // formats/calls that do not write it (outfmt 17, mixed formats) refuse it.
    let one_line = ParsedSubject::new(DeflineSet {
        deflines: vec![BlastDefline {
            title: Some(b"t".to_vec()),
            ids: vec![
                pdb_id("1AB1", Some(321), None),
                pdb_id("1AB1", Some(65), None),
            ],
            ..BlastDefline::default()
        }],
        utf8: false,
    })
    .unwrap();
    assert!(one_line.bioseq_load_throws());
    let no_target = crate::seqdb::NO_TARGET_IN_HEADERS.as_bytes();
    assert_eq!(one_line.prefetch_stops(), Some(no_target));
    assert_eq!(
        one_line.lookup_throws().as_ref().map(|e| e.get_msg()),
        Some(no_target)
    );
    // The refusals of a stop whose bytes LOSAT does not know name the Bioseq's build (review 1 of
    // line DBID pfoff-9, M1).
    assert!(one_line
        .prefetch_stop_words()
        .is_some_and(|words| words.contains("whose Bioseq load in the database throws (Error: oid headers do not contain target gi/seq_id.;")));
    assert_eq!(one_line.fetched(false, HitLoad::Throws), Ok(()));
    assert_eq!(one_line.fetched(false, HitLoad::Unread), Ok(()));
    assert!(one_line
        .fetched(false, HitLoad::Loaded)
        .unwrap_err()
        .contains("oid headers do not contain target gi/seq_id."));
    assert!(one_line
        .fetched(false, HitLoad::Refused(ThrowRefusal::Format))
        .unwrap_err()
        .contains(ThrowRefusal::Format.words()));
    assert!(matches!(
        one_line.prefetched(),
        Prefetched::Failed(reason) if reason.contains("oid headers do not contain target gi/seq_id")
    ));
    assert_eq!(
        description_line_refusal(&one_line, HitLoad::Loaded, true),
        None
    );

    // Precedence: `FoundInstead::Failed` (SeqidToOid failure) supersedes the own build's throw
    // (`own_build`).
    let both = one_line
        .clone()
        .found_instead(Some(FoundInstead::Failed(LookupFailure::ncbi(
            "DB contains no accession info.",
        ))));
    assert!(!both.bioseq_load_throws());
    assert_eq!(
        both.prefetch_stops(),
        Some(&b"DB contains no accession info."[..])
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
// Line DBID pfoff-9 (probe `R/ad39/pf9/probe`): the loader's `m_Ids` after a load whose Bioseq's
// build throws. The lookup added the handle with the record (`x_GetOid`) before the build, so the
// next load by it finds the record and throws again, and the run's record holds the handle too
// (`ScopeRecord::note`); a record whose line holds that id registers it over (`RegisterIds`), and
// a load by the handle then gives that record. A call whose tables end the run at the same rows
// after a lookup's throw, but apart after the build's (`slen` never loads the Bioseq), writes the
// lookup's and refuses the build's (`RunThrow::bioseq_mixed`).
#[test]
fn a_load_whose_bioseq_build_throws_adds_its_handle() {
    use crate::blastinput::app::Program;
    let dual = sequence(
        vec![
            pdb_id("1AB1", Some(321), None),
            pdb_id("1AB1", Some(65), None),
        ],
        1,
    );
    assert!(dual.bioseq_load_throws());
    let handle = dual.id_handle().unwrap();
    let registered = Held::Present(Registrant::of(DbSequence::of_unrestricted(1)));
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.loads(&dual), HitLoad::Throws);
    assert_eq!(walk.ids.held(handle), registered);
    assert_eq!(walk.loads(&dual), HitLoad::Throws);
    let holder = sequence(vec![gb("AAA00010", 1), pdb_id("1AB1", Some(65), None)], 2);
    assert_eq!(walk.loads(&holder), HitLoad::Loaded);
    // The holder's one line holds the handle: its B-line is line 0 (line DBID hr-2).
    assert_eq!(walk.loads(&dual), shown_at(2, ShownBy::Holder, 0));
    // The next batch's walk starts from the run's record of the throwing load.
    let mut after = ScopeWalk::new(recorded(0, &[&dual], Some(1), false), Some(false));
    assert_eq!(after.ids.held(handle), registered);
    assert_eq!(after.loads(&dual), HitLoad::Throws);
    // `slen` and `sseq`: one answer after a lookup's throw, apart after the build's.
    let mixed = FormatThrow::of_outfmts(
        ["6 qseqid slen", "6 qseqid sseq"],
        Program::Blastp,
        RequestKind::Blastp,
        false,
    );
    assert_eq!(
        mixed,
        FormatThrow::Writes(RunThrow {
            bioseq_mixed: true,
            ..RunThrow::every_row(AfterThrow::EndsRun)
        })
    );
    assert!(dual
        .fetched(false, HitLoad::Refused(ThrowRefusal::Mixed))
        .unwrap_err()
        .contains(ThrowRefusal::Mixed.words()));
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:886-892
// The description line of a sequence whose Bioseq the scope does not get prints, with
// `-show_gis`, a GI that NCBI never sets; a description id longer than 65 bytes pads the line
// without end. Both are refused only for a sequence whose line a report prints (the first
// `-num_descriptions`; review 1 of line RG-KB item 12, R1), and that a report of the run loads:
// NCBI's run never makes the reports after the one whose load ended it, which alone describe a
// sequence that no load reads (line RG-XT item X7-2h-U12, row `db.runend.tn.lng.0`).
#[test]
fn a_description_line_is_refused_only_where_a_report_prints_it() {
    use crate::algorithm::common::database::{
        description_line_refusal, refuse_described_lines, refuse_described_records,
    };
    let unserved = lines(vec![vec![pdb_id("1AB1", Some(321), None)]]);
    assert_eq!(
        description_line_refusal(&unserved, HitLoad::Loaded, true),
        None
    );
    let unserved = unserved.showing_gis(true);
    assert!(description_line_refusal(&unserved, HitLoad::Loaded, true)
        .unwrap()
        .contains("prints a GI that NCBI BLAST+ 2.17.0 never sets"));
    let long = lines(vec![vec![ParsedSeqId::Local(ObjectId::Str(
        "x".repeat(70).into_bytes(),
    ))]]);
    assert!(description_line_refusal(&long, HitLoad::Loaded, true)
        .unwrap()
        .contains("longer than 65 bytes"));
    let served = lines(vec![vec![pdb_id("1AB4", Some(65), None)]]);
    let parsed = vec![
        Some(std::sync::Arc::new(served)),
        Some(std::sync::Arc::new(unserved)),
    ];
    let refuse_after = |described: Vec<u32>, load: HitLoad| {
        refuse_described_lines(
            1,
            |_| vec![0, 1],
            |_| Ok(described.clone()),
            &parsed,
            |_| load,
            crate::seqdb::Oid::of_unrestricted,
            true,
            "BLASTP",
        )
    };
    let refuse = |described: Vec<u32>| refuse_after(described, HitLoad::Loaded);
    // `-num_descriptions 1`: rank 1 prints no line.
    assert!(refuse(vec![0]).is_ok());
    assert!(refuse(vec![]).is_ok());
    let error = refuse(vec![0, 1]).unwrap_err().to_string();
    assert!(error.contains("never sets"), "{error}");
    // No report of the run loads them: no line is printed.
    assert!(refuse_after(vec![0, 1], HitLoad::Unread).is_ok());
    let error = refuse_after(vec![0, 1], HitLoad::Throws)
        .unwrap_err()
        .to_string();
    assert!(error.contains("never sets"), "{error}");
    // The `-subject` records whose ids `-parse_deflines` read, by subject index: the same rule
    // (review 2 of line RG-KB item 12, N2; `-num_descriptions 0` prints no line).
    let records = vec![None, Some(std::sync::Arc::new(long))];
    let refuse_records = |described: Vec<u32>| {
        refuse_described_records(
            1,
            |_| vec![1],
            |_| Ok(described.clone()),
            &records,
            true,
            "BLASTP",
        )
    };
    assert!(refuse_records(vec![]).is_ok());
    let error = refuse_records(vec![1]).unwrap_err().to_string();
    assert!(
        error.contains("subject record") && error.contains("longer than 65 bytes"),
        "{error}"
    );
}

#[test]
fn the_scope_keys_of_a_pdb_id_are_its_handle() {
    // `chain` 321 and 65, with or without the `chain-id` "A", are one handle; "B" is another.
    let keys = |id: &ParsedSeqId| {
        let mut keys = Vec::new();
        crate::seqid::defline_set::scope_keys(id, &mut keys);
        keys
    };
    let a = keys(&pdb_id("1AB1", Some(65), Some("A")));
    assert_eq!(keys(&pdb_id("1AB1", Some(321), None)), a);
    assert_eq!(keys(&pdb_id("1AB1", Some(65), None)), a);
    assert_eq!(keys(&pdb_id("1ab1", Some(65), Some("A"))), a);
    assert_ne!(keys(&pdb_id("1AB1", Some(66), Some("B"))), a);
    assert_ne!(keys(&pdb_id("1AB1", Some(200), None)), a);
}

// RG-KB 9(b) review 1 (F2): a database with parsed Seq-ids (`tests/db_search/tchar/tc_ps_p`,
// makeblastdb -parse_seqids) whose stored title holds 0xE9 is a subject, read as '#', whose
// Seq-aligns NCBI makes as of the others (`db.tchar.*.ps.8`); a byte of a stored Seq-id is
// refused.
#[test]
fn a_parsed_subject_with_a_replaced_title_byte_is_read() {
    let base =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/tchar/tc_ps_p");
    let db = SeqDb::open(base.to_str().unwrap(), SeqType::Protein).unwrap();
    let replaced = ParsedSubject::new(db.defline_set(0).unwrap()).unwrap();
    assert!(replaced.replaced_title_bytes());
    assert_eq!(replaced.first_title(), b"fam#one");
    let clean = ParsedSubject::new(db.defline_set(1).unwrap()).unwrap();
    assert!(!clean.replaced_title_bytes());
    let mut set = db.defline_set(1).unwrap();
    set.deflines[0].replaced_id_bytes = 1;
    let refusal = ParsedSubject::new(set).unwrap_err().to_string();
    assert!(
        refusal.contains("stored Seq-id with a byte outside"),
        "{refusal}"
    );
}

// Review 1 of line DBID pfoff-4, H1 and H2 (`R/pfoff/p4/review1`, cases `*.scope.*` and
// `*.scopef.*`): a subject whose lookup fails on a file is held where the run loaded another
// sequence that holds its Seq-align id before the subject's load, in NCBI's order, and the reports
// refuse it with the words of such a holder; a holder loaded after it leaves it thrown (the `U1`
// and `U2` queries).
#[test]
fn a_failed_lookup_is_held_where_a_holder_was_loaded_before() {
    let failure = || {
        Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        )))
    };
    let number = DbSequence::of_unrestricted(10);
    // The holder (its own lookup does not fail; another record, whose line holds the id after its
    // own `ref|NP_100009.1|`), a failing lookup that it holds, and one whose holders LOSAT cannot
    // list after calls before of which it has no record (`ScopeHolders`).
    let holder = sequence(vec![refseq("NP_100009", 1), gb("AAA00001", 1)], 10);
    assert_eq!(holder.alignment_fasta(), b"ref|NP_100009.1|");
    let failing = sequence(vec![gb("AAA00001", 1)], 11)
        .found_instead(failure())
        .unrecorded_holders(ScopeHolders {
            loader: Holders::Listed(vec![number]),
            scope: Holders::Listed(vec![number]),
        });
    let unlisted = sequence(vec![gb("AAA00003", 1)], 13)
        .found_instead(failure())
        .unrecorded_holders(ScopeHolders {
            loader: Holders::Unknown("its holders".to_owned()),
            scope: Holders::Unknown("its holders".to_owned()),
        });
    let held = shown_at(10, ShownBy::Holder, 0);
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.loads(&failing), HitLoad::Throws);
    assert_eq!(walk.loads(&holder), HitLoad::Loaded);
    assert_eq!(walk.loads(&failing), held);
    // The refusal: the words of another sequence that holds the Seq-align id, as for a lookup that
    // does not fail; of holders that LOSAT cannot list.
    let error = failing.fetched(false, held).unwrap_err();
    assert!(
        error.contains(&format!("which database sequence {number} also holds")),
        "{error}"
    );
    let error = unlisted
        .fetched(false, shown(None, ShownBy::Calls))
        .unwrap_err();
    assert!(error.contains("LOSAT cannot list its holders"), "{error}");
}

// NCBI reference (598d8ae6): c++/include/util/limited_size_map.hpp:233-280 (cited at
// `LoaderIds`)
#[test]
fn the_loaders_ids_keep_the_1000_most_recently_used_handles() {
    let a = DbSequence::of_unrestricted(1);
    let b = DbSequence::of_unrestricted(2);
    // A handle registered, then 999 others: still held; one more drops it (review 1 of line DBID
    // holdrec, M1: lru9x100 holds, lru12x100 is NCBI's own record).
    let mut ids = LoaderIds::default();
    ids.register([7], a);
    ids.register(1000..1999, b);
    assert_eq!(ids.held(7), Held::Present(Registrant::of(a)));
    ids.register([1999], b);
    assert_eq!(ids.held(7), Held::Absent);
    // A use moves it to the end; uses of the same few handles count once each.
    let mut ids = LoaderIds::default();
    ids.register([7], a);
    ids.register(1000..1900, b);
    ids.use_now(7, Registrant::of(a));
    ids.register(1900..2800, b);
    for _ in 0..30 {
        ids.register(5000..5010, b);
    }
    assert_eq!(ids.held(7), Held::Present(Registrant::of(a)));
    // Uses in an order that LOSAT does not know (a note of the record): a handle among 1,000
    // others may be gone; one registered by two of them is not sure.
    let mut ids = LoaderIds::default();
    let mut note: Vec<(HandleKey, Registrant)> = (1000..2000)
        .map(|handle| (handle, Registrant::of(b)))
        .collect();
    note.push((7, Registrant::of(a)));
    note.push((1000, Registrant::of(a)));
    ids.use_unordered(&note);
    assert_eq!(ids.held(7), Held::Maybe(Registrant::of(a)));
    let Held::Maybe(registrant) = ids.held(1000) else {
        panic!("1000 is in the note");
    };
    assert!(!registrant.sure);
    // After 1,000 surely used later, it is surely gone, and the map stays small.
    ids.register(3000..4000, b);
    assert_eq!(ids.held(7), Held::Absent);
    ids.register(10_000..20_000, b);
    assert!(
        ids.entries.len() <= 2 * LOADER_IDS + 1,
        "{}",
        ids.entries.len()
    );
    // A use that may not have happened: maybe held, by that sequence.
    let mut ids = LoaderIds::default();
    ids.maybe_use(7, Registrant::of(a));
    assert_eq!(ids.held(7), Held::Maybe(Registrant::of(a)));
    ids.register([7], b);
    assert_eq!(ids.held(7), Held::Present(Registrant::of(b)));
}

/// The handles of `ids` with their registrants and times, by handle, the counts of their times,
/// by sequence and of the unsure registrants, and the clock, for comparing two maps.
fn loader_ids_state(ids: &LoaderIds) -> String {
    let mut entries: Vec<_> = ids
        .entries
        .iter()
        .map(|(&handle, entry)| (handle, entry.registrant, entry.lo, entry.hi))
        .collect();
    entries.sort_unstable_by_key(|&(handle, ..)| handle);
    let mut seq_counts: Vec<_> = ids.seq_counts.iter().collect();
    seq_counts.sort_unstable();
    let mut ambiguous: Vec<_> = ids.ambiguous.iter().collect();
    ambiguous.sort_unstable_by_key(|&(&handle, _)| handle);
    format!(
        "{entries:?} {:?} {:?} {seq_counts:?} {ambiguous:?} {}",
        ids.by_lo, ids.by_hi, ids.clock
    )
}

// Line DBID hr2w2 (cost recovery): `LoaderIds::gc` does not repeat a scan that dropped nothing
// until a set re-arms it (`gc_idle`), and drops the same handles as a scan at every use: the
// reference clears `gc_idle` before each use, so each of its uses scans, as before. A walk's uses
// (half of them of new handles, the rest of the 3,000 before), sets that keep or move the times,
// and rare forced scans (the batch boundary), so that unforced scans drop handles too.
#[test]
fn the_loaders_ids_drop_the_same_handles_without_repeating_a_scan_that_dropped_none() {
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = move |n: u64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state % n
    };
    let mut ids = LoaderIds::default();
    ids.register(0..10, DbSequence::of_unrestricted(0));
    let mut reference = ids.clone();
    let mut fresh: u64 = 10;
    let (mut skipped, mut dropped, mut unforced) = (0usize, 0usize, 0usize);
    for step in 0..30_000 {
        reference.gc_idle = false;
        let scans = ids.entries.len() > 2 * LOADER_IDS;
        skipped += usize::from(scans && ids.gc_idle);
        let before = ids.entries.len();
        let new = next(2) == 0;
        let back = next(3_000);
        let handle = HandleKey::from(if new {
            fresh
        } else {
            fresh.saturating_sub(1 + back)
        });
        fresh += u64::from(new);
        let registrant = Registrant {
            sequence: DbSequence::of_unrestricted(next(50) as u32),
            sure: next(4) != 0,
        };
        let kind = next(10_000);
        let (lo, hi) = {
            let hi = [ids.clock, 1 + next(ids.clock)][next(2) as usize];
            let kept = ids.entries.get(&handle).map_or(0, |entry| entry.lo);
            ([0, 1 + next(hi), kept, kept][next(4) as usize].min(hi), hi)
        };
        let unordered: Vec<(HandleKey, Registrant)> = (0..1 + next(20))
            .map(|_| {
                (
                    HandleKey::from(fresh.saturating_sub(1 + next(3_000))),
                    registrant,
                )
            })
            .collect();
        for ids in [&mut ids, &mut reference] {
            match kind {
                0..=6_999 => ids.maybe_use(handle, registrant),
                7_000..=9_799 => ids.use_now(handle, registrant),
                // A set that keeps or moves `lo` and `hi` (now or before), then a scan.
                9_800..=9_989 => {
                    ids.set(handle, registrant, lo, hi);
                    ids.gc(false);
                }
                9_990..=9_994 => ids.use_unordered(&unordered),
                _ => {
                    ids.gc(true);
                }
            }
        }
        let fell = ids.entries.len() < before;
        dropped += usize::from(fell);
        unforced += usize::from(fell && kind < 9_990);
        assert_eq!(ids.entries.len(), reference.entries.len(), "step {step}");
        if step % 1_000 == 999 {
            assert_eq!(
                loader_ids_state(&ids),
                loader_ids_state(&reference),
                "step {step}"
            );
        }
    }
    assert_eq!(loader_ids_state(&ids), loader_ids_state(&reference));
    assert!(
        skipped > 10_000 && dropped > 10 && unforced > 0,
        "{skipped} {dropped} {unforced}"
    );
}

// Line DBID hr2w2 (cost recovery): what may and may not re-arm the scan of `LoaderIds::gc`
// (`LoaderIds::set`). 1,200 handles used in turn, then 900 new ones maybe used (`lo` 0): the scan
// at the 2,001st handle finds 200 evictable (used before the 1,000th latest `lo`), fewer than
// 1,000, and drops nothing; the uses after do not scan again.
#[test]
fn a_scan_of_the_loaders_ids_that_dropped_none_is_re_armed_only_by_a_set_that_can_change_it() {
    let a = DbSequence::of_unrestricted(1);
    let b = DbSequence::of_unrestricted(2);
    let mut idle = LoaderIds::default();
    idle.register(0..1_200, a);
    assert!(!idle.gc_idle);
    for handle in 5_000..5_900 {
        idle.maybe_use(handle, Registrant::of(b));
    }
    assert!(idle.gc_idle);
    assert_eq!(idle.entries.len(), 2_100);
    // A use that keeps `lo` and moves `hi` to now (a held handle, or a new one maybe used) does
    // not re-arm it.
    let mut ids = idle.clone();
    ids.maybe_use(7, Registrant::of(b));
    ids.maybe_use(9_000, Registrant::of(a));
    assert!(ids.gc_idle);
    // One that moves `lo` (the threshold may move) or puts `hi` before now (the least `hi` may
    // fall, the evictable count rise) re-arms it.
    for (handle, lo, hi) in [(5_000, idle.clock, idle.clock), (5_001, 0, 1), (7, 8, 300)] {
        let mut ids = idle.clone();
        ids.set(handle, Registrant::of(b), lo, hi);
        assert!(!ids.gc_idle, "{handle} {lo} {hi}");
    }
    // 800 uses of the maybe-used handles move the threshold past 1,000 handles used before: the
    // last one's scan drops them (the 1,000 used first), as a scan at every use does.
    let mut ids = idle.clone();
    let mut reference = idle.clone();
    for handle in 5_000..5_800 {
        reference.gc_idle = false;
        for ids in [&mut ids, &mut reference] {
            ids.use_now(handle, Registrant::of(b));
        }
    }
    assert_eq!(loader_ids_state(&ids), loader_ids_state(&reference));
    assert_eq!(ids.entries.len(), 1_100);
    assert!(!ids.entries.contains_key(&999) && ids.entries.contains_key(&1_000));
    // 800 sets that keep `lo` and put `hi` before the threshold make 1,000 evictable: the scan
    // after drops them.
    let mut ids = idle.clone();
    for handle in 5_000..5_800 {
        ids.set(handle, Registrant::of(b), 0, 1);
    }
    assert!(ids.gc(false));
    assert_eq!(ids.entries.len(), 1_100);
    assert!(!ids.entries.contains_key(&5_000) && ids.entries.contains_key(&5_800));
    // A forced scan (the batch boundary) scans while idle: it drops the 200 evictable handles.
    let mut ids = idle.clone();
    assert!(ids.gc(true));
    assert_eq!(ids.entries.len(), 1_900);
    assert!(!ids.entries.contains_key(&199) && ids.entries.contains_key(&200));
}

// Line WQA item D63-sh1: the second lookup of a description line asks the Bioseqs that the scope
// holds, then the loader's ids of the sequences loaded, whose answer is a load by the id's own line
// that a later lookup finds held; an id of neither gives none.
#[test]
fn a_display_id_finds_a_held_bioseq_or_loads_the_line_that_holds_it() {
    let set = lines(vec![vec![gb("AAA00001", 2)], vec![gb("AAA00001", 1)]]).set;
    let subject = ParsedSubject::of_seq_align_id(set, Some(&gb("AAA00001", 1)))
        .unwrap()
        .in_database(DbSequence::of_unrestricted(0));
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(
        walk.report_load(&subject, true),
        (Some(HitLoad::Loaded), None)
    );
    let found = |line, loaded| DisplayFound::Bioseq {
        sequence: DbSequence::of_unrestricted(0),
        line,
        loaded,
    };
    for (id, expected) in [
        (gb_unversioned("AAA00001"), found(1, false)),
        (gb("AAA00001", 2), found(0, true)),
        (gb("AAA00001", 2), found(0, false)),
        (gb("BBB00002", 1), DisplayFound::Nowhere),
    ] {
        assert_eq!(walk.report_display(&IdKeys::of(&id)), expected, "{id:?}");
    }
}

#[test]
fn an_id_that_resolved_to_nothing_stays_unresolved_in_its_scope() {
    // Review 1 of line DBID holdrec, `ahA1`: A's lookup gives Y, whose line does not hold A's
    // Seq-align id (no blob), before Z, whose second line holds it, registers the handle.
    let a = sequence(vec![gb("AAA00001", 1)], 1)
        .found_instead(Some(FoundInstead::Sequence(DbSequence::of_unrestricted(0))));
    let z = lines(vec![vec![gb("ZZZ00002", 1)], vec![gb("AAA00001", 1)]])
        .in_database(DbSequence::of_unrestricted(2));
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.loads(&a), HitLoad::Loaded);
    assert_eq!(walk.loads(&z), HitLoad::Loaded);
    // The scope keeps A's id unresolved: the read after gets nothing, not Z (NCBI warns).
    assert_eq!(walk.loads(&a), HitLoad::Loaded);
    // Z first: its line registers the handle, and A's load gives Z by its second line, the
    // first that holds A's id.
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.loads(&z), HitLoad::Loaded);
    assert_eq!(walk.loads(&a), shown_at(2, ShownBy::Holder, 1));
    // A record: a note of A alone keeps it unresolved for the batch's scope (psiblast's rounds
    // of a query), not for another batch's.
    let before = recorded(0, &[&a], Some(0), false);
    let mut walk = ScopeWalk::new(before, Some(false));
    assert_eq!(walk.loads(&z), HitLoad::Loaded);
    assert_eq!(walk.loads(&a), HitLoad::Loaded);
    let before = recorded(0, &[&a], Some(1), false);
    let mut walk = ScopeWalk::new(before, Some(false));
    assert_eq!(walk.loads(&z), HitLoad::Loaded);
    assert_eq!(walk.loads(&a), shown_at(2, ShownBy::Holder, 1));
    // A note where Z registers the handle too: the order of the note's loads decides, which
    // LOSAT does not know, so the later read asks the loader (`m_Ids` holds Z).
    let before = recorded(0, &[&a, &z], Some(0), false);
    let mut walk = ScopeWalk::new(before, Some(false));
    assert_ne!(walk.loads(&a), HitLoad::Loaded);
}

#[test]
fn a_failed_prefetch_load_is_uncertain_against_weak_and_loader_matches() {
    let sp = |acc: Option<&str>, ver: Option<i32>, name: Option<&str>| {
        ParsedSeqId::Swissprot(crate::seqid::model::TextseqId {
            name: name.map(|s| s.as_bytes().to_vec()),
            accession: acc.map(|s| s.as_bytes().to_vec()),
            release: None,
            version: ver,
        })
    };
    // `db.id.pfw.ps.weak.6.reject`: a failed prefetch may or may not have loaded `sp||NAMEY`
    // (OID 0) or `sp|P00042.1|NAMEY` (OID 1) before throwing; unrelated `gb|FFF00099.1|` (OID 2)
    // still loads, while each mutually weakly matching Swiss-Prot id must be refused. The refusal
    // names the other sequence, whose letters NCBI gives for the id where only that one is loaded
    // (NCBI BLAST+ 2.17.0, `blastp` of the two without the prefetch, in either order of the hits).
    let s0 = sequence(vec![sp(None, None, Some("NAMEY"))], 0);
    let s1 = sequence(vec![sp(Some("P00042"), Some(1), Some("NAMEY"))], 1);
    let s2 = sequence(vec![gb("FFF00099", 1)], 2);
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    walk.failed_prefetch([(1, &s1), (2, &s2), (0, &s0)]);
    assert_eq!(walk.loads(&s2), HitLoad::Loaded);
    assert_eq!(walk.loads(&s1), shown(Some(0), ShownBy::Order));
    assert_eq!(walk.loads(&s0), shown(Some(1), ShownBy::Order));

    // A single-subject failed prefetch is still uncertain (`end == start + 1`): a definite load
    // of versioned `gb|AAA00001.1|` (OID 1, which does not weakly match unversioned `gb|AAA00001|`)
    // succeeds, and then reading `gb|AAA00001|` (OID 0) refuses because a miss on OID 0's maybe
    // load falls through to OID 1's weak match, which the refusal names.
    let u0 = sequence(vec![gb_unversioned("AAA00001")], 0);
    let u1 = sequence(vec![gb("AAA00001", 1)], 1);
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    walk.failed_prefetch([(0, &u0)]);
    assert_eq!(walk.loads(&u1), HitLoad::Loaded);
    assert_eq!(walk.loads(&u0), shown(Some(1), ShownBy::Order));

    // A failed prefetch where another subject's second line registers S's exact handle in `m_Ids`:
    // S's maybe exact load in the scope must still check the loader and refuse (`ShownBy::Order`).
    let s = sequence(vec![gb("AAA00001", 1)], 0);
    let t = lines(vec![vec![gb("TTT00002", 1)], vec![gb("AAA00001", 1)]])
        .in_database(DbSequence::of_unrestricted(1));
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    walk.failed_prefetch([(0, &s), (1, &t)]);
    assert_eq!(walk.loads(&s), shown(Some(1), ShownBy::Order));

    // Line DBID hr-3: another sequence that only a failed prefetch's maybe load puts in the scope
    // (versioned `gb|AAA00001.1|`, OID 1, which matches unversioned `gb|AAA00001|` weakly) is
    // given or not as the failure falls: `ShownBy::Order`, not `ShownBy::Weak`, which names a
    // sequence that NCBI gives (psiblast's PSSM reads its letters).
    let u0 = sequence(vec![gb_unversioned("AAA00001")], 0);
    let u1 = sequence(vec![gb("AAA00001", 1)], 1);
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    walk.failed_prefetch([(1, &u1)]);
    assert_eq!(walk.loads(&u0), shown_at(1, ShownBy::Order, 0));

    // `s`' id, the second one of `t`, where `m_Ids` holds it, or may hold it.
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.registered_ordinal(&s), Ok(None));
    assert_eq!(walk.loads(&t), HitLoad::Loaded);
    assert_eq!(walk.registered_ordinal(&s), Ok(Some(1)));
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    walk.failed_prefetch([(1, &t)]);
    assert_eq!(walk.registered_ordinal(&s), Err(()));
}

/// Of the ids that match a Seq-align id, the scope gives the sequence of the one at which NCBI's
/// walk of them ends, whichever was loaded first: loads that a record holds, that the walk made, or
/// one of each. `PRE_FETCH_SEQS_LIMIT=1`, `gb|JHT00001.1|`, then `.2` loaded by the queries before:
/// NCBI BLAST+ 2.17.0 shows the hit `gb|JHT00001|` with the letters of `.2`.
#[test]
fn a_scope_gives_the_best_of_the_ids_that_match() {
    let bare = sequence(vec![gb_unversioned("AAA00001")], 2);
    let of = |[first, second]: [ParsedSeqId; 2]| {
        let (first, second) = (sequence(vec![first], 0), sequence(vec![second], 1));
        for loads in [[&first, &second], [&second, &first]] {
            let mut answers = Vec::new();
            for noted in 0..=loads.len() {
                let before = match noted {
                    0 => LoadsBefore::none(),
                    _ => recorded(0, &loads[..noted], Some(0), false),
                };
                let mut walk = ScopeWalk::new(before, Some(false));
                for load in &loads[noted..] {
                    assert_eq!(walk.loads(load), HitLoad::Loaded);
                }
                answers.push(walk.loads(&bare));
            }
            assert!(
                answers.iter().all(|answer| answer == &answers[0]),
                "{answers:?}"
            );
        }
        let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
        assert_eq!(walk.loads(&first), HitLoad::Loaded);
        assert_eq!(walk.loads(&second), HitLoad::Loaded);
        walk.loads(&bare)
    };
    let second = shown_at(1, ShownBy::Weak, 0);
    // The higher version, also across the GenBank kinds (one tree).
    assert_eq!(of([gb("AAA00001", 1), gb("AAA00001", 2)]), second);
    assert_eq!(of([emb("AAA00001", 1), gb("AAA00001", 2)]), second);
    // Two trees: the addresses of the ids' records order them, whatever their versions.
    let other = ParsedSeqId::Other(crate::seqid::model::TextseqId {
        accession: Some(b"AAA00001".to_vec()),
        version: Some(2),
        ..Default::default()
    });
    assert_eq!(
        of([gb("AAA00001", 1), other]),
        shown(Some(0), ShownBy::Order)
    );
}

/// Of one id that two loaded sequences hold, the scope gives the one loaded first (NCBI's
/// `x_IsBetter`); in a record, whose order LOSAT does not hold, that is not known. Ids that give one
/// sequence give it whichever the walk ends at.
#[test]
fn a_scope_gives_the_first_load_of_an_id() {
    let of = DbSequence::of_unrestricted;
    let keys = IdKeys::of(&gb_unversioned("AAA00001"));
    let best = |places: &ScopePlaces, recorded| {
        IdMatch::best(&places.matches(&keys, false, recorded), &keys).expect("a match")
    };
    let mut places = ScopePlaces::default();
    places.add_ids(of(7), 1, &[gb("AAA00001", 2)]);
    places.add_ids(of(5), 0, &[gb("AAA00001", 2)]);
    places.add_ids(of(3), 0, &[gb("AAA00001", 1)]);
    assert_eq!(
        best(&places, None),
        (Resolved::Blob(of(7), ShownBy::Weak, 1), true)
    );
    let unknown = Resolved::Unknown(Some(of(7)), ShownBy::Order, None);
    assert_eq!(best(&places, Some(3)), (unknown, true));
    assert_eq!(
        best(&places, Some(1)),
        (Resolved::Blob(of(7), ShownBy::Weak, 1), true)
    );
    let text = |version, name: Option<&str>| crate::seqid::model::TextseqId {
        accession: Some(b"AAA00001".to_vec()),
        version,
        name: name.map(|name| name.as_bytes().to_vec()),
        ..Default::default()
    };
    // One line that holds the ids of two trees.
    let mut places = ScopePlaces::default();
    places.add_ids(
        of(4),
        0,
        &[gb("AAA00001", 1), ParsedSeqId::Other(text(None, None))],
    );
    assert_eq!(
        best(&places, None),
        (Resolved::Blob(of(4), ShownBy::Weak, 0), true)
    );
    // One version: the unpacked handle, which a name makes, comes after the packed one; a packed
    // one of a higher version is better than it.
    let named = ParsedSeqId::Genbank(text(Some(1), Some("NAMEQ")));
    let mut places = ScopePlaces::default();
    places.add_ids(of(6), 0, &[gb("AAA00001", 1)]);
    places.add_ids(of(8), 0, &[named]);
    for recorded in [None, Some(2)] {
        assert_eq!(
            best(&places, recorded),
            (Resolved::Blob(of(8), ShownBy::Weak, 0), true)
        );
    }
    places.add_ids(of(9), 0, &[gb("AAA00001", 2)]);
    assert_eq!(
        best(&places, None),
        (Resolved::Blob(of(9), ShownBy::Weak, 0), true)
    );
    // An accession that does not pack: the two handles of one version are both unpacked, and the
    // addresses of their records order them.
    let keys = IdKeys::of(&gb_unversioned("LOCUSW"));
    let named = ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
        accession: Some(b"LOCUSW".to_vec()),
        version: Some(1),
        name: Some(b"NAMEQ".to_vec()),
        ..Default::default()
    });
    let mut places = ScopePlaces::default();
    places.add_ids(of(6), 0, &[gb("LOCUSW", 1)]);
    places.add_ids(of(8), 0, &[named]);
    assert_eq!(
        IdMatch::best(&places.matches(&keys, false, None), &keys),
        Some((Resolved::Unknown(Some(of(6)), ShownBy::Order, None), true))
    );
}

#[test]
fn scope_record_drops_earlier_batches_when_not_keeping_scope() {
    let pdb = |mol: &str, chain: &str| {
        ParsedSeqId::Pdb(crate::seqid::model::PdbSeqId {
            mol: mol.as_bytes().to_vec(),
            chain: None,
            rel: None,
            chain_id: Some(chain.as_bytes().to_vec()),
        })
    };
    let mut record = ScopeRecord::default();
    record.set_keeps_scope(Some(false));
    // Note 30 batches of 100 distinct sequences each: `current_batch` keeps only the latest batch,
    // `all_scope` stays `None`, and `loader_blobs` stays bounded to active `LoaderIds` registrants
    // (evicting earlier batches once >= 1,000 newer handles are recorded).
    let mut seqs: Vec<ParsedSubject> = Vec::new();
    for b in 0..30usize {
        let mut batch_seqs = Vec::new();
        for i in 0..100u32 {
            let ord = (b as u32) * 100 + i;
            let acc = format!("AAA{:06}", ord + 1);
            batch_seqs.push(sequence(vec![gb(&acc, 1)], ord));
        }
        record.note(b, batch_seqs.iter());
        assert!(record.all_scope.is_none());
        let current = record.current_batch.as_ref().expect("current batch");
        assert_eq!(current.batch, b);
        assert_eq!(current.places.loads.len(), 100);
        // Compact `loader_blobs` holds at most the sequences still referenced by `LoaderIds`.
        assert!(
            record.loader_blobs.len() <= 2 * LOADER_IDS,
            "batch {b}: loader_blobs grew to {}",
            record.loader_blobs.len()
        );
        if b == 0 {
            seqs = batch_seqs;
        }
    }
    // Blob ids stay tracked across the whole run (3,000 distinct blobs).
    assert_eq!(record.blob_ids.len(), 3000);
    // Earliest batch's handles have been evicted from `m_Ids` and `loader_blobs`.
    assert!(!record.loader_blobs.contains_key(&0));
    let shared: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(record));
    let before = LoadsBefore::new(&shared, Some(30), false);
    assert!(before.batch_scope.is_none());
    assert!(before.registrants_of(&seqs[0]).is_empty());

    // With `keeps_scope = Some(true)` (outfmt 5), earlier batches stay in `all_scope` and
    // `current_batch` is not duplicated.
    let mut kept = ScopeRecord::default();
    kept.set_keeps_scope(Some(true));
    let s0 = sequence(vec![pdb("1ABC", "A")], 0);
    let s1 = sequence(vec![pdb("1DEF", "A")], 1);
    kept.note(0, [&s0]);
    kept.note(1, [&s1]);
    assert!(kept.current_batch.is_none());
    assert_eq!(kept.all_scope.as_ref().unwrap().places.loads.len(), 2);
}

// EXPERIMENT (LOSAT_X_BPQBLOCK): a query block's mark of the run's record and the return to it
// (`ScopeRecord::mark`, `ScopeRecord::restore`; `common::database::TaxdbRun::mark`) give the
// record that a copy taken at the mark holds, and later notes go on from it as from the copy.
#[test]
fn a_record_returns_to_its_mark_with_the_blob_ids_of_the_notes_before() {
    let batch = |b: u32, n: u32| -> Vec<ParsedSubject> {
        (0..n)
            .map(|i| {
                let ord = b * 1000 + i;
                sequence(vec![gb(&format!("AAA{:06}", ord + 1), 1)], ord)
            })
            .collect()
    };
    let blob_ids = |record: &ScopeRecord| {
        let mut ids: Vec<_> = record
            .blob_ids
            .iter()
            .map(|(&id, &note)| (id, note))
            .collect();
        ids.sort_unstable();
        ids
    };
    let same = |a: &ScopeRecord, b: &ScopeRecord| {
        assert_eq!(a.now(), b.now());
        assert_eq!(a.many_blobs, b.many_blobs);
        assert_eq!(blob_ids(a), blob_ids(b));
        assert!(std::sync::Arc::ptr_eq(&a.ids, &b.ids));
        assert!(std::sync::Arc::ptr_eq(&a.loader_blobs, &b.loader_blobs));
        assert_eq!(
            a.current_batch.as_ref().map(std::sync::Arc::as_ptr),
            b.current_batch.as_ref().map(std::sync::Arc::as_ptr)
        );
        assert_eq!(
            a.all_scope.as_ref().map(|s| s.places.loads.len()),
            b.all_scope.as_ref().map(|s| s.places.loads.len())
        );
    };
    for keeps in [Some(false), Some(true)] {
        let mut record = ScopeRecord::default();
        record.set_keeps_scope(keeps);
        record.note(0, batch(0, 600).iter());
        let copy = record.clone();
        let mark = record.mark();
        // The block's batches: more blob ids than BLOBS_KEPT and handles past LOADER_IDS.
        record.note(1, batch(1, 700).iter());
        record.note(2, batch(2, 700).iter());
        assert!(record.blob_ids.len() > BLOBS_KEPT);
        record.restore(mark);
        same(&record, &copy);
        let mut copy = copy;
        let again = batch(1, 700);
        record.note(1, again.iter());
        copy.note(1, again.iter());
        assert_eq!(record.now(), copy.now());
        assert_eq!(blob_ids(&record), blob_ids(&copy));
        assert_eq!(record.many_blobs, copy.many_blobs);
    }
}

#[test]
fn bulk_ties_resolves_unpacked_group_without_quadratic_clones_and_prunes_batches() {
    let pdb = |mol: &str, chain: &str| {
        ParsedSeqId::Pdb(crate::seqid::model::PdbSeqId {
            mol: mol.as_bytes().to_vec(),
            chain: None,
            rel: None,
            chain_id: Some(chain.as_bytes().to_vec()),
        })
    };
    // Unpacked PDB ids all share `order = u64::MAX` (`bulk_ties`).
    // Sequence 0 (`pdb|1AAA|A`) and sequence 1 (`pdb|1BBB|A` with second line `pdb|1AAA|A`):
    // their relative order in `bulk_ties` decides what sequence 0 gets (`ShownBy::Order`).
    let s0 = sequence(vec![pdb("1AAA", "A")], 0);
    let s1 = lines(vec![vec![pdb("1BBB", "A")], vec![pdb("1AAA", "A")]])
        .in_database(DbSequence::of_unrestricted(1));
    // Sequence 2 (`pdb|1CCC|A`) resolves to nothing alone, while sequence 3 (`pdb|1DDD|A` ^A
    // `pdb|1CCC|A`) may register it first -> `ShownBy::Order`, and `1CCC|A` must NOT be cached
    // as `Resolved::Nothing`: NCBI's scope keeps nothing or sequence 3 for it, as the order fell.
    let s2 = sequence(vec![pdb("1CCC", "A")], 2).found_instead(Some(FoundInstead::Sequence(
        DbSequence::of_unrestricted(99),
    )));
    let s3 = lines(vec![vec![pdb("1DDD", "A")], vec![pdb("1CCC", "A")]])
        .in_database(DbSequence::of_unrestricted(3));

    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    let answers = walk.bulk([(0, &s0), (1, &s1), (2, &s2), (3, &s3)]);
    assert_eq!(answers[&0], shown(Some(1), ShownBy::Order));
    assert_eq!(answers[&1], HitLoad::Loaded);
    assert_eq!(answers[&2], shown(Some(3), ShownBy::Order));
    assert_eq!(answers[&3], HitLoad::Loaded);
    // `s2` was NOT cached as `Resolved::Nothing`; a later load gets nothing or `s3` (line DBID
    // hr-3: `ShownBy::Holder` would name a sequence that NCBI gives).
    assert_eq!(walk.loads(&s2), shown(Some(3), ShownBy::Order));
    // `s0` resolved to its own record alone and was NOT cached as its own: NCBI's scope keeps
    // its own record or sequence 1 for it, as the order fell.
    assert_eq!(walk.loads(&s0), shown(Some(1), ShownBy::Order));

    // 1,100 fresh unpacked PDB ids evict the first ones from `m_Ids`, and their `blobs` go.
    let batch1: Vec<ParsedSubject> = (10..1110u32)
        .map(|i| sequence(vec![pdb(&format!("{:04X}", i), "A")], i))
        .collect();
    let ans1 = walk.bulk(batch1.iter().enumerate());
    assert!(ans1.values().all(|&a| a == HitLoad::Loaded));
    assert!(!walk.ids.has_sequence(0));
    assert!(!walk.blobs.contains_key(&0));
}

// Line RG D1c-1c-b PR 2b (NCBI BLAST+ 2.17.0 probes `D/logs/d1c1cb/probe`, rows db.il.*.x1.*,
// db.il.bp.xw.*): a definition line without a Seq-id beside lines with them. Each format's walk of
// the lines takes the line's best id, null there, and its `catch` decides what is written.
fn titled(lines: Vec<(Vec<ParsedSeqId>, Option<&str>)>) -> ParsedSubject {
    let deflines = lines
        .into_iter()
        .map(|(ids, title)| BlastDefline {
            title: title.map(|title| title.as_bytes().to_vec()),
            ids,
            ..BlastDefline::default()
        })
        .collect();
    ParsedSubject::new(DeflineSet {
        deflines,
        utf8: false,
    })
    .unwrap()
}

// The description walk adds ` >`, the FASTA label and a space before each later title, and stops
// only once the text passes 4096 bytes: a text of 4095 or 4096 bytes walks on to the line without
// a Seq-id (NCBI's `catch`: the Seq-align id and `Unknown`), one of 4097 stops before it (rows
// db.il.bp.xw.q0.0 and db.il.bp.xw.q1.0).
#[test]
fn the_description_walk_meets_a_line_without_a_seq_id_until_it_passes_4096_bytes() {
    let second = gb("B00002", 1);
    let mut label = Vec::new();
    label::fasta(&second, &mut label);
    let fixed = "s".len() + " >".len() + label.len() + " ".len();
    for (total, caught) in [(4095, true), (4096, true), (4097, false)] {
        let long = "w".repeat(total - fixed);
        let subject = titled(vec![
            (vec![gb("A00001", 1)], Some("s")),
            (vec![second.clone()], Some(&long)),
            (vec![], Some("tail")),
        ]);
        let (start, line, thrown) = subject.description_line(true);
        assert_eq!(thrown, caught, "a text of {total} bytes");
        if caught {
            assert_eq!(text(&line.text), "Unknown");
            assert_eq!(start, subject.thrown_description().0);
        } else {
            assert!(line.text.starts_with(b"s"), "{total}");
        }
    }
}

// `GetDisplayIds` labels each line up to the display line's, so a line without a Seq-id before it
// throws whatever the lengths; the walk labels a line before it looks at its title, so an untitled
// one throws there too (x1 OIDs 3 and 4).
#[test]
fn a_line_without_a_seq_id_before_the_display_line_or_without_a_title_is_met() {
    let a = || vec![gb("A00001", 1)];
    for (lines, caught) in [
        (vec![(vec![], Some("zero")), (a(), Some("a"))], true),
        (vec![(vec![], None), (a(), Some("a"))], true),
        (vec![(a(), Some("a")), (vec![], None)], true),
        (vec![(a(), Some("a")), (vec![], Some(""))], true),
        (
            vec![(a(), Some("a")), (vec![gb("B00002", 1)], Some("b"))],
            false,
        ),
    ] {
        let shown = format!("{lines:?}");
        assert_eq!(titled(lines).description_line(true).2, caught, "{shown}");
    }
}

// `x_FillAlnDispParams` labels every line first: each HSP's heading is the skipped id.
#[test]
fn every_heading_of_a_subject_with_a_line_without_a_seq_id_is_the_skipped_id() {
    let subject = titled(vec![
        (vec![gb("A00001", 1)], Some("a")),
        (vec![], Some("b")),
    ]);
    let skipped = subject.skipped_id().to_vec();
    assert_eq!(
        subject.heading(true, false, None).unwrap(),
        Err(skipped.clone())
    );
    assert_eq!(
        subject.heading(true, true, None).unwrap(),
        Err(skipped.clone())
    );
    assert_eq!(subject.heading_skipped_id(true, false), Some(skipped));
}

// Outfmt 5 takes the id string of the first titled line (no throw for an empty list there) and
// throws only at a titled line without a Seq-id after it (an empty title counts): the `Hit`'s
// `catch` (`xml_hit` gives `None`).
#[test]
fn outfmt_5_catches_a_titled_line_without_a_seq_id_after_the_first_titled_line() {
    let a = || vec![gb("A00001", 1)];
    let no_id = Vec::new;
    for (lines, named) in [
        (vec![(a(), Some("a")), (no_id(), Some("b"))], false),
        (vec![(a(), Some("a")), (no_id(), Some(""))], false),
        (vec![(a(), Some("a")), (no_id(), None)], true),
        (vec![(no_id(), Some("z")), (a(), Some("a"))], true),
        (vec![(no_id(), None), (a(), Some("a"))], true),
        (
            vec![(no_id(), None), (a(), Some("a")), (no_id(), Some("c"))],
            false,
        ),
    ] {
        let shown = format!("{lines:?}");
        assert_eq!(titled(lines).xml_hit().is_some(), named, "{shown}");
    }
}

// The tabular ids of a line without a Seq-id: `Unknown` and GI 0 (`sallseqid`, `sallgi`); its
// `sallacc` is NCBI's null pointer (`LookupFailure::lineless`, refused by `failed_lookup_stop`).
#[test]
fn a_line_without_a_seq_id_is_unknown_in_the_tabular_ids_and_its_sallacc_stops() {
    let subject = titled(vec![
        (vec![gb("A00001", 1)], Some("a")),
        (vec![], Some("b")),
    ]);
    let all = subject.all_tabular_ids(true).unwrap();
    assert!(!all.failed);
    assert_eq!(text(&all.ids[1].id), "Unknown");
    assert_eq!(all.ids[1].gi, 0);
}

// The organism report's lines end before the first line without a Seq-id (NCBI's walk stops
// there), none where it is the first line; LOSAT then takes the subject as shown, so its rows come
// once (approved exception 39). A set with no Seq-id at all gets no Seq-align (PR 2a) and is an
// internal error here.
#[test]
fn the_organism_report_ends_before_a_line_without_a_seq_id_and_a_set_without_any_is_internal() {
    use crate::report::tax_report::TaxTitle;
    let labels = |subject: &ParsedSubject| {
        subject
            .tax_deflines(true)
            .into_iter()
            .map(|line| {
                let TaxTitle::Text(title) = line.title else {
                    panic!("{line:?}");
                };
                (text(&line.label).to_owned(), text(&title).to_owned())
            })
            .collect::<Vec<_>>()
    };
    let one = |label: &str, title: &str| vec![(label.to_owned(), title.to_owned())];
    // An id line, the line without a Seq-id, an id line after it (x1 OID1, `beta1` alone).
    let middle = titled(vec![
        (vec![gb("A00001", 1)], Some("a")),
        (vec![], Some("b")),
        (vec![gb("A00003", 1)], Some("c")),
    ]);
    assert_eq!(labels(&middle), one("A00001", "a"));
    // Under a positive list, `MatchSeqInSeqList` still hits the lineless line before checking
    // whether a later line matches, so a listed line after it is not reached.
    let mut middle_listed = middle;
    middle_listed.use_this_seqid = vec![b"A00003.1".to_vec()];
    assert!(labels(&middle_listed).is_empty());
    // An untitled or empty-titled line without a Seq-id ends it the same way (x1 OID4, OID6).
    for title in [None, Some("")] {
        let last = titled(vec![(vec![gb("A00001", 1)], Some("e1")), (vec![], title)]);
        assert_eq!(labels(&last), one("A00001", "e1"), "{title:?}");
    }
    // The line without a Seq-id first (x1 OID3): no line.
    let first = titled(vec![
        (vec![], None),
        (vec![gb("A00002", 1)], Some("delta2")),
    ]);
    assert!(labels(&first).is_empty());
    let none = DeflineSet {
        deflines: vec![BlastDefline {
            title: Some(b"t".to_vec()),
            ..BlastDefline::default()
        }],
        utf8: false,
    };
    assert!(ParsedSubject::new(none)
        .unwrap_err()
        .contains("internal error"));
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1586-1600
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:895-917
// When a subject's description title throws (`UnknownEncoding`), NCBI's catch puts the Seq-align
// id on the description line and pads/wraps using that id rather than the display id. The 65-byte
// length check in `description_line_refusal` must measure the Seq-align id for both protein and
// nucleotide databases (display <= 65 & alignment > 65 refuses; display > 65 & alignment <= 65
// passes), and must also cover an empty nucleotide title whose source name throws.
#[test]
fn thrown_description_title_measures_seq_align_id_for_65_byte_limit() {
    use crate::algorithm::common::database::description_line_refusal;
    use crate::report::defline::SourceTaxname;
    let long_acc = "X".repeat(66);
    let long_local = ParsedSeqId::Local(ObjectId::Str(vec![b'a'; 66]));

    let make = |ids: Vec<ParsedSeqId>, title: Option<&[u8]>, taxid: Option<i32>| {
        ParsedSubject::new(DeflineSet {
            deflines: vec![BlastDefline {
                ids,
                title: title.map(|bytes| bytes.to_vec()),
                taxid,
                ..BlastDefline::default()
            }],
            utf8: false,
        })
        .unwrap()
    };

    let assert_long_id = |subject: &ParsedSubject, protein: bool, program: &str| {
        let err = description_line_refusal(subject, HitLoad::Loaded, protein)
            .unwrap_or_else(|| panic!("{program}: expected 65-byte description-line refusal"));
        assert!(err.contains("longer than 65 bytes"), "{program}: {err}");
    };
    let long_align_ids = vec![long_local.clone(), gb("NP_000001", 1)];
    let long_display_ids = vec![ParsedSeqId::Gi(777), gb(&long_acc, 1)];

    for (protein, program) in [(true, "BLASTP"), (false, "BLASTN")] {
        // Case 1: display id <= 65 (`NP_000001.1`), Seq-align id > 65 (`lcl|aaaa...`).
        let long_align_throwing = make(long_align_ids.clone(), Some(b"bad\x81"), None);
        assert!(long_align_throwing.description_start().len() <= 65);
        assert!(long_align_throwing.description_line(protein).0.len() > 65);
        assert_long_id(&long_align_throwing, protein, program);

        let long_align_ok = make(long_align_ids.clone(), Some(b"ok"), None);
        assert_eq!(
            description_line_refusal(&long_align_ok, HitLoad::Loaded, protein),
            None
        );

        // Case 2: display id > 65 (`XXXX...`), Seq-align id <= 65 (`gi|777`).
        let long_display_throwing = make(long_display_ids.clone(), Some(b"bad\x81"), None);
        assert!(long_display_throwing.description_start().len() > 65);
        assert!(long_display_throwing.description_line(protein).0.len() <= 65);
        assert_eq!(
            description_line_refusal(&long_display_throwing, HitLoad::Loaded, protein),
            None,
            "{program}: throwing title uses short Seq-align id"
        );

        let long_display_ok = make(long_display_ids.clone(), Some(b"ok"), None);
        assert_long_id(&long_display_ok, protein, program);
    }

    // Empty nucleotide title whose source name throws `UnknownEncoding`: same rule.
    let nucl_source_throwing = make(vec![long_local, gb("NM_000001", 1)], Some(b""), Some(9606))
        .with_source(false, |_| {
            SourceTaxname::Named(std::sync::Arc::from(&b"bad\x81"[..]))
        });
    assert!(nucl_source_throwing.description_may_throw());
    assert_long_id(&nucl_source_throwing, false, "BLASTN");
}

#[test]
fn a_load_that_the_places_give_the_subject_itself_is_placed_where_the_lookup_gives_another() {
    // Review 1 of line DBID hr-3, M3: T's Seq-align id is on S's second line, and T's lookup gives
    // S; S's own lookup gives another record O. T's load registers S's lines, so a later read of
    // S's id in another call gets S by `m_Ids`, not the lookup's O: its letters are S's.
    let o_keys = lines(vec![vec![gb("OOO00001", 1)], vec![gb("SSS00001", 1)]])
        .in_database(DbSequence::of_unrestricted(9));
    let s_lines = vec![vec![gb("SSS00001", 1)], vec![gb("TTT00001", 1)]];
    let s = lines(s_lines.clone())
        .in_database(DbSequence::of_unrestricted(2))
        .found_instead(Some(FoundInstead::Sequence(DbSequence::of_unrestricted(9))))
        .lookup_gives(Some(DbSequence::of_unrestricted(9)));
    assert!(o_keys.lookup_gives_other_than(DbSequence::of_unrestricted(2)));
    assert!(s.lookup_gives_other_than(DbSequence::of_unrestricted(2)));
    assert!(!s.lookup_gives_other_than(DbSequence::of_unrestricted(9)));
    // A subject whose lookup gives itself: its own record is the lookup's.
    let own = sequence(vec![gb("UUU00001", 1)], 4);
    assert!(!own.lookup_gives_other_than(DbSequence::of_unrestricted(4)));
    // S's own blob in the run's record (as T's load by its id would load it): `m_Ids` gives S for
    // S's id, the subject's own record, which the lookup does not give.
    let s_as_loaded = lines(s_lines).in_database(DbSequence::of_unrestricted(2));
    // A report's load writes the subject itself, which the places give where the lookup does not
    // (`HitLoad::Placed`).
    let before = recorded(0, &[&s_as_loaded], Some(1), false);
    let mut walk = ScopeWalk::new(before, Some(false));
    assert_eq!(walk.loads(&s), HitLoad::Placed);
}

/// Line PS, PS15b-7 (S1): H (`gi|5301|ref|NP_100001.1|`, sequence 0), S (`ref|NP_100001.1|` with
/// a second line `ref|NP_200001.1|`, sequence 1) and T (`ref|NP_200001.1|`, sequence 2). S's
/// Seq-align id is on H's line, and its lookup gives H; T's is on S's second line, and its lookup
/// gives S.
fn placed_subjects() -> [ParsedSubject; 3] {
    let h_sequence = DbSequence::of_unrestricted(0);
    let s_sequence = DbSequence::of_unrestricted(1);
    let h = sequence(vec![ParsedSeqId::Gi(5301), refseq("NP_100001", 1)], 0);
    let s = lines(vec![
        vec![refseq("NP_100001", 1)],
        vec![refseq("NP_200001", 1)],
    ])
    .in_database(s_sequence);
    let t = sequence(vec![refseq("NP_200001", 1)], 2);
    let s_keys = s.shown_keys(&h.set, h_sequence);
    let t_keys = t.shown_keys(&s.set, s_sequence);
    let s = s.resolved(ScopeResolution {
        found: Some(FoundInstead::Sequence(h_sequence)),
        gives: Some(h_sequence),
        gives_keys: Some(s_keys),
        gives_build: GivenBuild::Bioseq,
        ..ScopeResolution::default()
    });
    let t = t.resolved(ScopeResolution {
        found: Some(FoundInstead::Sequence(s_sequence)),
        gives: Some(s_sequence),
        gives_keys: Some(t_keys),
        gives_build: GivenBuild::Bioseq,
        ..ScopeResolution::default()
    });
    [h, s, t]
}

// U1: the load of T loads S's blob, which registers S's Seq-align id; the load of S gets S itself
// from that place, before the lookup that gives H: NCBI writes S.
#[test]
fn the_load_of_a_subject_whose_blob_another_hit_loaded_is_placed() {
    let subjects = placed_subjects();
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    walk.loads(&subjects[2]);
    assert_eq!(walk.loads(&subjects[1]), HitLoad::Placed);
    assert_eq!(subjects[1].fetched(true, HitLoad::Placed), Ok(()));
    // The lookup's answer (`HitLoad::Loaded`) stays refused: it gives H.
    assert!(subjects[1].fetched(true, HitLoad::Loaded).is_err());
}

// U2: without T's hit, nothing loads S's blob: the load of S gives H's blob.
#[test]
fn the_load_of_a_subject_whose_blob_no_hit_loaded_gives_the_holder() {
    let subjects = placed_subjects();
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.loads(&subjects[0]), HitLoad::Loaded);
    assert!(matches!(
        walk.loads(&subjects[1]),
        HitLoad::Shown(shown) if shown.holder() == Some(DbSequence::of_unrestricted(0))
    ));
}

// U4: the subject's own blob from a place that LOSAT does not know NCBI reaches (an order that
// its record does not keep, the calls before) stays refused where the lookup gives another
// sequence: `HitLoad::Shown` without a holder, never `HitLoad::Placed`.
#[test]
fn an_own_blob_by_order_is_never_placed() {
    let subjects = placed_subjects();
    let s = &subjects[1];
    let own = DbSequence::of_unrestricted(1);
    for by in [ShownBy::Order, ShownBy::Calls] {
        assert_eq!(
            ScopeWalk::answer(s, Some(Resolved::Blob(own, by, 0))),
            HitLoad::Shown(ShownInstead::new(None, by, 0))
        );
    }
    assert_eq!(
        ScopeWalk::answer(s, Some(Resolved::Blob(own, ShownBy::Holder, 0).unsure())),
        HitLoad::Shown(ShownInstead::new(None, ShownBy::Order, 0))
    );
    for by in [ShownBy::Holder, ShownBy::Weak] {
        assert_eq!(
            ScopeWalk::answer(s, Some(Resolved::Blob(own, by, 0))),
            HitLoad::Placed
        );
    }
    // A subject whose lookup gives itself: its own blob is the lookup's answer.
    let h = &subjects[0];
    let h_own = DbSequence::of_unrestricted(0);
    assert_eq!(
        ScopeWalk::answer(h, Some(Resolved::Blob(h_own, ShownBy::Holder, 0))),
        HitLoad::Loaded
    );
}

#[test]
fn a_later_round_whose_ids_the_scope_resolved_leaves_the_loaders_registrants_alone() {
    // Review 1 of line DBID hr-3, M3 with the prefetch on (probe family `m3`, `q12.it2.6n.ne`): O
    // holds S's Seq-align id; S's second line holds T's id (T's lookup gives S, S's gives O). The
    // first round of query 1 prefetches T and O: which of their blobs registers S's id last,
    // LOSAT's record does not order. Its second round finds T's, S's and O's ids in the scope of
    // the query, so the loader's `m_Ids` keeps what it held: query 2's read of S is not the
    // lookup's O (NCBI gives S's letters), but a load whose order LOSAT does not know.
    let seq = DbSequence::of_unrestricted;
    let o = lines(vec![vec![gb("OOO00001", 1)]]).in_database(seq(0));
    let s_lines = lines(vec![vec![gb("OOO00001", 1)], vec![gb("TTT00001", 1)]]);
    let s_keys = s_lines.shown_keys(&s_lines.set, seq(1));
    let o_keys = s_lines.shown_keys(&o.set, seq(0));
    let s = s_lines
        .clone()
        .in_database(seq(1))
        .resolved(ScopeResolution {
            found: Some(FoundInstead::Sequence(seq(0))),
            gives: Some(seq(0)),
            gives_keys: Some(o_keys),
            ..Default::default()
        });
    let t = lines(vec![vec![gb("TTT00001", 1)]])
        .in_database(seq(2))
        .resolved(ScopeResolution {
            found: Some(FoundInstead::Sequence(seq(1))),
            gives: Some(seq(1)),
            gives_keys: Some(s_keys),
            ..Default::default()
        });
    let mut record = ScopeRecord::default();
    record.set_keeps_scope(Some(false));
    let shared: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(record));
    shared.write().unwrap().note_with(0, [&t, &o], &[], None);
    shared
        .write()
        .unwrap()
        .note_with(0, [&t, &s, &o], &[], None);
    let mut walk = ScopeWalk::new(LoadsBefore::new(&shared, Some(1), false), Some(false));
    assert_eq!(walk.loads(&s), shown(None, ShownBy::Order));
    // A query whose own batch noted S alone: the lookup's O, as NCBI gives it.
    let mut record = ScopeRecord::default();
    record.set_keeps_scope(Some(false));
    let shared: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(record));
    shared.write().unwrap().note_with(0, [&s], &[], None);
    let mut walk = ScopeWalk::new(LoadsBefore::new(&shared, Some(1), false), Some(false));
    assert_eq!(walk.loads(&s), shown_at(0, ShownBy::Holder, 0));
}

// Line DBID hr-2: the holder's Bioseq names its B-line (ids, title) and the subject's Seq-align
// id; its lines, source and sequence stay the holder's.
#[test]
fn the_holders_bioseq_is_its_record_by_its_loaded_line() {
    let holder = DbSequence::of_unrestricted(10);
    let record = lines(vec![vec![gb("AAA00009", 1)], vec![gb("AAA00001", 1)]]).in_database(holder);
    let subject = lines(vec![vec![gb("AAA00001", 1)]]);
    let shown = ParsedSubject::shown_by(&record, 1, &subject).unwrap();
    assert_eq!(shown.alignment_fasta(), b"gb|AAA00001.1|");
    assert_eq!(shown.bioseq_ids(), &[gb("AAA00001", 1)]);
    assert_eq!(shown.database_sequence(), Some(holder));
    assert_eq!(shown.set.deflines.len(), 2);
    assert!(!shown.unfetchable());
    assert!(ParsedSubject::shown_by(&record, 2, &subject).is_err());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqinfosrc_seqdb.cpp:115-117 (cited at
// `ParsedSubject::masks_id`): review 3 of hr2dl, B1 (probe m.bp.f0: subject X `gi|9001` held by
// Y `gi|9101` + `gi|9001`). The holder's record keeps the subject's masks under the subject's
// own first Seq-id, also when its description line is another line's; a sequence's own record
// keeps them under its own first Seq-id.
#[test]
fn a_holders_record_keeps_the_subjects_masks_id() {
    let holder = DbSequence::of_unrestricted(10);
    let record = lines(vec![
        vec![ParsedSeqId::Gi(9101)],
        vec![ParsedSeqId::Gi(9001)],
    ])
    .in_database(holder);
    let subject = lines(vec![vec![ParsedSeqId::Gi(9001), gb("XX000001", 1)]]);
    assert_eq!(record.masks_id(), Some(&ParsedSeqId::Gi(9101)));
    assert_eq!(subject.masks_id(), Some(&ParsedSeqId::Gi(9001)));
    let shown = ParsedSubject::shown_by(&record, 1, &subject).unwrap();
    assert_eq!(shown.masks_id(), Some(&ParsedSeqId::Gi(9001)));
    assert_eq!(shown.deflines()[0].ids, [ParsedSeqId::Gi(9101)]);
    let described = shown.described_by(0).unwrap();
    assert_eq!(described.masks_id(), Some(&ParsedSeqId::Gi(9001)));
    assert_eq!(
        described.described_record().masks_id(),
        Some(&ParsedSeqId::Gi(9001))
    );
}

// Line DBID hr-2b: a held record's description line writes the title of the line that its
// second lookup gives (`described_by`); the B-line stays its Bioseq's ids.
#[test]
fn a_held_record_describes_the_line_that_its_display_lookup_gives() {
    let holder = DbSequence::of_unrestricted(10);
    let mut record = lines(vec![vec![gb("AAA00009", 1)], vec![gb("AAA00001", 1)]]);
    record.set.deflines[1].title = Some(b"second".to_vec());
    let record = record.in_database(holder);
    let subject = lines(vec![vec![gb("AAA00001", 1)]]);
    let shown = ParsedSubject::shown_by(&record, 0, &subject).unwrap();
    assert_eq!(shown.description_line(true).1.text, b"t");
    let described = shown.clone().described_by(1).unwrap();
    assert_eq!(described.description_line(true).1.text, b"second");
    assert_eq!(described.bioseq_ids(), &[gb("AAA00009", 1)]);
    assert!(shown.described_by(2).is_err());
}

fn kcd8_display_subject() -> (
    ParsedSubject,
    crate::blastinput::fasta_reader::believed::BelievedIds,
) {
    let local = ParsedSeqId::Local(ObjectId::Str(b"kcd8".to_vec()));
    let subject = lines(vec![vec![ParsedSeqId::Gi(91008), local.clone()]]);
    let ids = crate::blastinput::fasta_reader::believed::BelievedIds::new(
        vec![local],
        crate::report::archive::bioseq::SeqLocStrand::Unknown,
    );
    (subject, ids)
}

// Line RG-KB item X7-3 PR-A: where the description table's second lookup, by the display id
// (`gi|N|lcl|x` shows `lcl|x`), finds another Bioseq (a query of blast_formatter's scope), the
// line keeps the sequence's id and writes that Bioseq's title (`set_described_as`); the heading's
// title, which is the sequence's own, stays, and a display id of the Seq-align id's handle has
// no other lookup (`display_other_id`).
#[test]
fn a_record_describes_the_title_of_the_bioseq_that_its_display_lookup_finds() {
    let (subject, ids) = kcd8_display_subject();
    assert_eq!(
        subject.display_other_id(),
        Some(&ParsedSeqId::Local(ObjectId::Str(b"kcd8".to_vec())))
    );
    assert_eq!(subject.display_other_id(), subject.display_id());
    assert!(subject.display_other_id().is_some());
    let same = lines(vec![vec![gb("AAA00001", 1)]]);
    assert_eq!(same.display_other_id(), None);
    let query =
        std::sync::Arc::new(ParsedSubject::of_record(&ids, b"q disp pos1").with_molecule(true));
    let (_, query_title, _) = query.description_line(true);
    let (start, title, caught) = subject.description_line(true);
    assert_eq!(title.text, b"t");
    let mut described = subject.clone();
    described.set_described_as(std::sync::Arc::clone(&query));
    // The description line reads the query's record itself, not a copy (line RG item X7-3 b-6b
    // P4: `pairwise::described_record` shares a found query's Bioseq record).
    assert!(std::ptr::eq(&*described.described_record(), &*query));
    let (described_start, described_title, described_caught) = described.description_line(true);
    // The start is the sequence's (its display id), the title the query Bioseq's.
    assert_eq!(described_start, start);
    assert_eq!(described_title.text, query_title.text);
    assert_ne!(described_title.text, title.text);
    assert_eq!((described_caught, caught), (false, false));
    assert_eq!(described.first_title(), subject.first_title());
    assert_eq!(described.alignment_fasta(), subject.alignment_fasta());
}

// Line RG-KB item X7-3 PR-A fix round 1 (review A1 M2; NCBI BLAST+ 2.17.0's blast_formatter on
// tblastn and blastx archives, probe remaining-gaps-20261112/K/kb/ix73/a5/probe_a5.py: no row,
// as LOSAT's pairwise formats refuse translated searches): the described query's title takes the
// rules of the query's molecule, not the database's: a tblastn query (a protein) drops `,` before
// ` [` and writes `unnamed protein product` for no title; a blastx query (a nucleotide) keeps `.`
// before ` [` and writes nothing for no title.
#[test]
fn a_described_query_title_takes_the_rules_of_the_query_molecule() {
    let (subject, ids) = kcd8_display_subject();
    let title_of = |query_title: &[u8], query_protein: bool, db_protein: bool| {
        let query = ParsedSubject::of_record(&ids, query_title);
        let mut described = subject.clone();
        described.set_described_as(std::sync::Arc::new(query.with_molecule(query_protein)));
        assert_eq!(described.description_protein(db_protein), query_protein);
        described.description_line(db_protein).1.text
    };
    assert_eq!(title_of(b"q, [y]", true, false), b"q [y]");
    assert_eq!(title_of(b"q. [y]", false, true), b"q. [y]");
    assert_eq!(title_of(b"", true, false), b"unnamed protein product");
    assert_eq!(title_of(b"", false, true), b"");
    assert!(!subject.description_protein(false));
    assert!(subject.description_protein(true));
}

// Line RG-KB item X7-3 PR-D fix round 1 (review D2b MEDIUM-1; NCBI's `GenerateDefline` cleans a
// title by the rules of its own Bioseq's molecule, create_defline.cpp:730, 4095): a query found in
// a subject's place keeps its molecule (`with_molecule`) whatever the database's that the callers
// pass, so its description and heading titles take the query's rules. The shown-title check
// refuses a protein query's title of punctuation (TBLASTN) and lets a nucleotide title stop at its
// end only in the programs of approved exception 2 of PD-LOSAT-NCBI-DEFECTS, BLASTN, TBLASTX and
// TBLASTN (a nucleotide database): BLASTX and RPSTBLASTN refuse a found nucleotide query's, where
// NCBI BLAST+ 2.17.0 crashes (review D4 NEW MEDIUM-1, decision KB-F1-5 of line RG-KB; row
// db.x73.bx.own_lcl.punct.f0).
#[test]
fn a_found_query_title_takes_the_rules_of_its_own_molecule() {
    use crate::algorithm::common::database::check_shown_parsed_subject;
    let (_, ids) = kcd8_display_subject();
    let found =
        |title: &[u8], protein: bool| ParsedSubject::of_record(&ids, title).with_molecule(protein);
    let description = |title: &[u8], protein: bool, db_protein: bool| {
        found(title, protein).description_line(db_protein).1.text
    };
    assert_eq!(description(b"q, [y]", true, false), b"q [y]");
    assert_eq!(description(b"", true, false), b"unnamed protein product");
    assert_eq!(description(b"q. [y]", false, true), b"q. [y]");
    assert_eq!(description(b"", false, true), b"");
    assert_eq!(
        found(b"", true).bioseq_title(false, false).unwrap().text,
        b"unnamed protein product"
    );
    assert!(found(b"", true).bioseq_protein(false));
    assert!(!found(b"", false).bioseq_protein(true));
    assert!(ParsedSubject::of_record(&ids, b"").bioseq_protein(true));
    let check = |subject: &ParsedSubject, db_protein: bool, program: &str| {
        check_shown_parsed_subject(
            subject,
            db_protein,
            false,
            || crate::seqdb::Oid::of_unrestricted(0),
            program,
        )
    };
    assert!(check(&found(b", ,", true), false, "TBLASTN").is_err());
    assert!(check(&ParsedSubject::of_record(&ids, b", ,"), false, "TBLASTN").is_ok());
    for program in ["BLASTN", "TBLASTX"] {
        assert!(
            check(&found(b", ,", false), false, program).is_ok(),
            "{program}"
        );
    }
    for program in ["BLASTX", "RPSTBLASTN"] {
        let error = check(&found(b", ,", false), true, program)
            .unwrap_err()
            .to_string();
        assert_eq!(
            error,
            format!(
                "database sequence 0 has a title {}; this is not supported by LOSAT's {program}",
                crate::report::defline::punctuation_title!(
                    "NCBI BLAST+ 2.17.0 crashes in outfmt 0"
                )
            )
        );
    }
    assert!(check(&found(b"q own_lcl", false), true, "BLASTX").is_ok());
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1360
// blast_formatter loads each id of an archive as it is (line RG item F3 PR 3b, fix3b6.py's
// loc_sl2): the Bioseq of a load by the second line's id is that line's.
#[test]
fn a_load_by_another_lines_id_makes_that_lines_bioseq() {
    let set = || DeflineSet {
        deflines: vec![
            BlastDefline {
                title: Some(b"s1 in gb".to_vec()),
                ids: vec![gb("AB000011", 1)],
                ..BlastDefline::default()
            },
            BlastDefline {
                title: Some(b"s1 again".to_vec()),
                ids: vec![gb("AB000021", 1)],
                ..BlastDefline::default()
            },
        ],
        utf8: false,
    };
    let searched = ParsedSubject::new(set()).unwrap();
    assert_eq!(searched.alignment_id(), &gb("AB000011", 1));
    assert_eq!(searched.bioseq_line(), 0);
    let second = ParsedSubject::of_seq_align_id(set(), Some(&gb("AB000021", 1))).unwrap();
    assert_eq!(second.alignment_id(), &gb("AB000021", 1));
    assert_eq!(second.bioseq_line(), 1);
    assert_eq!(
        second.bioseq_defline().title.as_deref(),
        Some(&b"s1 again"[..])
    );
    assert!(!second.unfetchable() && !second.scope_finds_none() && !second.bioseq_load_throws());
}

// Line RG-KB item 12i-d2 and line WQA item D63 (rows bp_pn_m, pn_r3): the description line of a hit
// that shows a Bioseq by another id than the one that loaded it has the display id of that id's
// line and the title that the second lookup gives, while every other reader keeps the subject's own
// id. The loader makes the Bioseq of `pir|AB12|` of the line of `lcl|AB12`, the id's local form
// (`DeflineSet::bioseq_defline`): NCBI BLAST+ 2.17.0 writes `pir|AB12| other loc` and `AB12 other
// loc` (row kb12id2_al3_0).
#[test]
fn a_record_describes_a_hit_by_the_hits_own_id() {
    let id = |text: &str| {
        crate::seqid::parse::seq_id_from_text(
            text.as_bytes(),
            crate::seqid::accguide::parse_flags::ANY_RAW,
            &mut |_| {},
        )
        .expect("a Seq-id")
    };
    let line = |title: &[u8], ids: Vec<ParsedSeqId>| BlastDefline {
        title: Some(title.to_vec()),
        ids,
        ..BlastDefline::default()
    };
    let set = DeflineSet {
        deflines: vec![
            line(b"other loc", vec![id("lcl|AB12"), id("gb||AB12")]),
            line(b"other acc", vec![id("pir|AB12|")]),
        ],
        utf8: false,
    };
    let (pir, local) = (id("pir|AB12|"), id("lcl|AB12"));
    let subject = ParsedSubject::of_seq_align_id(set, Some(&pir)).unwrap();
    let text = |record: &ParsedSubject| record.description(true).1.text;
    assert_eq!(subject.bioseq_line(), 0);
    assert_eq!(text(&subject), b"other loc");
    // Its own id with its own title is its own record.
    let own = subject.describing(&pir, DescribedTitle::Own).unwrap();
    assert_eq!(own, subject);
    let by_local = subject.describing(&local, DescribedTitle::Line(1)).unwrap();
    assert_eq!(text(&by_local), b"other acc");
    assert_eq!(by_local.described_id(), &local);
    assert_ne!(
        by_local.description_ids().unwrap().0,
        subject.description_ids().unwrap().0
    );
    assert_eq!(by_local.alignment_id(), &pir);
    assert_eq!(by_local.display_id(), subject.display_id());
    assert_eq!(by_local.bioseq_ids(), subject.bioseq_ids());
    // The `catch`'s line names the hit's id.
    assert_ne!(
        by_local.thrown_description().0,
        subject.thrown_description().0
    );
    // The title of the Bioseq that the id found, and of another Bioseq.
    let held = subject.describing(&local, DescribedTitle::Own).unwrap();
    assert_eq!(text(&held), b"other loc");
    let other = ParsedSubject::new(DeflineSet {
        deflines: vec![line(b"a held one", vec![id("gb|AAA00001.1|")])],
        utf8: false,
    })
    .unwrap();
    let titled = DescribedTitle::Of(std::sync::Arc::new(other.with_molecule(true)));
    let titled = subject.describing(&local, titled).unwrap();
    assert_eq!(text(&titled), b"a held one");
    assert_eq!(titled.description_ids(), by_local.description_ids());
    assert!(subject.describing(&local, DescribedTitle::Line(2)).is_err());
}

// Review of line RG series D's D-SO-5, H1 and L6: the run's record notes each query batch alone
// (the stream's notes, and the stop's copy of the batches that the loop holds,
// `common::database::TaxdbRun::loads_at_stop`), so a later batch's load registers a handle after
// the batches before; one note of both leaves their order unknown. A later load of the subject
// whose own sequence may have registered the handle gives no holder, and its refusal's words name
// the other sequence (re-review M1, D-SO-10).
#[test]
fn each_batch_of_the_record_registers_after_the_batches_before() {
    let a = sequence(vec![gb("AAA00001", 1)], 0);
    let b = lines(vec![vec![gb("BBB00002", 1)], vec![gb("AAA00001", 1)]])
        .in_database(DbSequence::of_unrestricted(1));
    let mut each = ScopeRecord::default();
    each.note(0, [&a]);
    each.note(1, [&b]);
    let mut both = ScopeRecord::default();
    both.note(0, [&a, &b]);
    let before = |record: &ScopeRecord| {
        LoadsBefore::new(
            &std::sync::Arc::new(std::sync::RwLock::new(record.clone())),
            Some(2),
            false,
        )
    };
    let ordinals = |record: &ScopeRecord| -> Vec<u32> {
        before(record)
            .registrants_of(&a)
            .iter()
            .map(|sequence| sequence.ordinal())
            .collect()
    };
    assert_eq!(ordinals(&each), [1]);
    assert_eq!(ordinals(&both), [0, 1]);
    let mut walk = ScopeWalk::new(before(&each), Some(false));
    assert_eq!(walk.loads(&a), shown_at(1, ShownBy::Holder, 1));
    let mut walk = ScopeWalk::new(before(&both), Some(false));
    assert_eq!(walk.loads(&a), shown_named(1));
}

// The sequence that a refusal's words name rides in the holder's field (a `HitLoad` of 16 bytes,
// line DBID's report of 2026-11-29: the prefetch's answers hold one per subject): only where the
// load names no holder, and a named holder is the sequence that the words name.
#[test]
fn the_sequence_that_the_words_name_is_kept_only_beside_no_holder() {
    let one = DbSequence::of_unrestricted(1);
    let two = DbSequence::of_unrestricted(2);
    let unnamed = ShownInstead::unlined(None, ShownBy::Order).naming(Some(one));
    assert_eq!(
        (unnamed.holder(), unnamed.named(), unnamed.by()),
        (None, Some(one), ShownBy::Order)
    );
    assert_eq!(
        unnamed.naming(None),
        ShownInstead::unlined(None, ShownBy::Order)
    );
    assert_eq!(unnamed.naming(Some(two)).named(), Some(two));
    let held = ShownInstead::new(Some(two), ShownBy::Holder, 3).naming(Some(one));
    assert_eq!(held, ShownInstead::new(Some(two), ShownBy::Holder, 3));
    assert_eq!((held.holder(), held.named()), (Some(two), None));
    assert_eq!(std::mem::size_of::<HitLoad>(), 16);
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297
// Review 1 of line DBID pfoff-9, M3, M4: a record whose Seq-align id's lookup gives another
// sequence whose Bioseq's build throws stops NCBI's prefetch with the same message as one whose
// own build throws, in the words of what throws; a query of the batch's scope that holds the id
// takes the place of either, so neither stops (`ParsedSubject::hidden_by_query`, one rule).
// Review 2, M1 and L1 (line DBID pf9b): where the prefetch is off, its load throws as the other
// sequence's own does (`bioseq_load_throws`, one rule), and the length that NCBI reads after the
// `catch` is that sequence's (`GetSequenceLength` of the OID that `SeqidToOid` gives: probe
// `dualx2`, 220 for a record of 200 letters).
#[test]
fn a_lookup_that_gives_a_sequence_whose_bioseq_build_throws_stops_the_prefetch() {
    let other = lines(vec![vec![pdb_id("1AB1", Some(65), Some("A"))]]).resolved(ScopeResolution {
        found: Some(FoundInstead::Sequence(DbSequence::of_unrestricted(1))),
        gives: Some(DbSequence::of_unrestricted(1)),
        gives_build: GivenBuild::Throws(220),
        ..ScopeResolution::default()
    });
    let no_target = crate::seqdb::NO_TARGET_IN_HEADERS.as_bytes();
    assert_eq!(other.prefetch_stops(), Some(no_target));
    assert!(other.bioseq_load_throws());
    // Where the prefetch is off, every format answers the throw as the other sequence's own.
    let thrown = other.lookup_throws().expect("the Bioseq's build throws");
    assert_eq!(thrown.get_msg(), no_target);
    assert_eq!(
        thrown,
        crate::ncbi_exception::NcbiException::new(crate::seqdb::GET_BIOSEQ_SITE, no_target)
    );
    assert_eq!(other.given_length(), Some(220));
    assert_eq!(other.thrown_length(200), 220);
    assert_eq!(other.fetched(false, HitLoad::Throws), Ok(()));
    let words = other.prefetch_stop_words().unwrap();
    assert!(
        words.contains("by which NCBI BLAST+'s lookup gives database sequence 1, whose Bioseq load in the database throws (Error: oid headers do not contain target gi/seq_id.;"),
        "{words}"
    );
    // The refusals that remain name the sequence whose build throws (L1).
    let refused = other
        .fetched(false, HitLoad::Refused(ThrowRefusal::Format))
        .unwrap_err();
    assert!(
        refused.starts_with("has the Seq-align id pdb|1AB1|A, by which NCBI BLAST+'s lookup gives database sequence 1, whose Bioseq load in the database throws (Error: oid headers do not contain target gi/seq_id.;"),
        "{refused}"
    );
    assert!(refused.contains(ThrowRefusal::Format.words()), "{refused}");
    // A record whose own build throws reads its own length; a lookup that throws on a file, none.
    let own = lines(vec![vec![
        pdb_id("1AB1", Some(321), None),
        pdb_id("1AB1", Some(65), None),
    ]]);
    assert!(own.bioseq_load_throws());
    assert_eq!((own.given_length(), own.thrown_length(200)), (None, 200));
    let failed = lines(vec![vec![pdb_id("1AB1", Some(65), Some("A"))]]).resolved(ScopeResolution {
        found: Some(FoundInstead::Failed(LookupFailure::ncbi(no_target))),
        ..ScopeResolution::default()
    });
    assert_eq!(failed.thrown_length(200), 0);
    let kept = lines(vec![vec![pdb_id("1AB1", Some(65), Some("A"))]]).resolved(ScopeResolution {
        found: Some(FoundInstead::Sequence(DbSequence::of_unrestricted(1))),
        gives: Some(DbSequence::of_unrestricted(1)),
        ..ScopeResolution::default()
    });
    assert_eq!(kept.prefetch_stops(), None);
    // A query `pdb|1AB1|A` read with -parse_deflines holds the id.
    let query = pdb_id("1AB1", Some(65), Some("A"));
    let scope = crate::seqid::relation::QueryIndex::of_shown([(0, &query)]);
    let empty = crate::seqid::relation::QueryIndex::default();
    assert!(other.prefetch_stops().is_some());
    assert!(other.hidden_by_query(|keys| scope.surely_finds(keys)));
    assert!(!other.hidden_by_query(|keys| empty.surely_finds(keys)));
    // A subject whose load neither throws nor gives an empty handle is not asked.
    assert!(!kept.hidden_by_query(|_| {
        unreachable!("the scope is asked only where the load throws or finds no Bioseq")
    }));
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1356-1394
// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:2786-2792
// Review 1 of line XT item X7-2a-1, B1, and line RG item X7-1w: only a query that NCBI's scope
// surely finds hides a subject at the prefetch (`QueryIndex::surely_finds`).
// `sp|P0C000|NAMEA_HUMAN` has a release (`sp|` sets one) and `x_FindMatchByName` does not match
// it to a query `gb||NAMEA_HUMAN` without one, so NCBI's prefetch looks the subject up and its
// load throws (NCBI 2.17.0 psiblast on the fixture `xt/x7/x72a/b1row`, db `x7r/pweak_tax`,
// prints `Tax database file has wrong magic number.` from that load; decision XT-X7-2a1-11).
// LOSAT's weak keys follow that release rule (`relation::name_find_keys`; the old keys left the
// release out and found the query weakly), so the query is not found and the subject stays; the
// weak finds that remain (below) are NCBI's own, and they do not hide a subject either.
#[test]
fn a_name_with_another_release_is_not_found_and_a_weak_find_does_not_hide_a_subject() {
    let text_id = |text: &str| {
        crate::seqid::parse::seq_id_from_text(
            text.as_bytes(),
            crate::seqid::accguide::parse_flags::ANY_RAW,
            &mut |_| {},
        )
        .expect("a Seq-id")
    };
    let throwing = |text: &str| {
        lines(vec![vec![text_id(text)]]).resolved(ScopeResolution {
            found: Some(FoundInstead::Sequence(DbSequence::of_unrestricted(1))),
            gives: Some(DbSequence::of_unrestricted(1)),
            gives_build: GivenBuild::Throws(220),
            ..ScopeResolution::default()
        })
    };
    let subject = throwing("sp|P0C000|NAMEA_HUMAN");
    assert!(subject.bioseq_load_throws());
    let index = |text: &str| crate::seqid::relation::QueryIndex::of_shown([(0, &text_id(text))]);
    let name_only = index("gb||NAMEA_HUMAN");
    assert_eq!(
        name_only.found(subject.reported_keys()),
        None,
        "NCBI's scope does not find the name-only query for a name with a release"
    );
    assert!(!subject.hidden_by_query(|keys| name_only.surely_finds(keys)));
    // The query with the subject's own id hides it.
    let own = index("sp|P0C000|NAMEA_HUMAN");
    assert!(subject.hidden_by_query(|keys| own.surely_finds(keys)));
    // A weak find that NCBI makes (a name with an accession for the name alone, an accession
    // without a version for one with it) does not hide either, until NCBI's exact weak rule is pinned (decision
    // XT-X7-2a1-11; review 1 of line XT item X7-2a-1, S3).
    for (subject, weak) in [
        ("gb|AAA00007.1|NAMEA", "gb||NAMEA"),
        ("gb|AAA00008|", "gb|AAA00008.1|"),
    ] {
        let found = throwing(subject);
        let query = index(weak);
        assert!(
            query
                .found(found.reported_keys())
                .is_some_and(|found| found.weak()),
            "{subject}"
        );
        assert!(
            !found.hidden_by_query(|keys| query.surely_finds(keys)),
            "{subject}"
        );
        let own = index(subject);
        assert!(
            found.hidden_by_query(|keys| own.surely_finds(keys)),
            "{subject}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
// Line DBID hr-2 with pfoff-9: a load by a Seq-align id whose own record's Bioseq build throws
// asks `m_Ids` first, as every load by id does: where a holder that an earlier batch loaded holds
// the handle, the load gives the holder's blob and the handle stays the holder's
// (`ScopeRecord::note`, `held_instead`); the next batch's load writes the holder.
#[test]
fn a_throwing_load_whose_handle_a_holder_holds_gives_the_holder() {
    let dual = sequence(
        vec![
            pdb_id("1AB1", Some(321), None),
            pdb_id("1AB1", Some(65), None),
        ],
        1,
    );
    assert!(dual.bioseq_load_throws());
    let handle = dual.id_handle().unwrap();
    let holder = sequence(vec![gb("AAA00010", 1), pdb_id("1AB1", Some(65), None)], 2);
    let record: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(ScopeRecord::default()));
    record.write().unwrap().set_keeps_scope(Some(false));
    record.write().unwrap().note(0, [&holder]);
    record.write().unwrap().note(1, [&dual]);
    let mut walk = ScopeWalk::new(LoadsBefore::new(&record, Some(2), false), Some(false));
    assert_eq!(
        walk.ids.held(handle),
        Held::Present(Registrant::of(DbSequence::of_unrestricted(2)))
    );
    assert_eq!(walk.loads(&dual), shown_at(2, ShownBy::Holder, 0));
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-423
// Review 3 of line DBID hr-2a, M2 (the `lpP pP` layout): where the Seq-align id's own lookup gives
// another database sequence whose record holds it (`FoundInstead::Sequence`; the holder sorts
// first in NCBI's OID order), the load gives that holder's Bioseq by its line that holds the id:
// the writers write the holder (`HitLoad::Shown`), as for a holder that `m_Ids` keeps. Where that
// holder's Bioseq build throws (`GivenBuild::Throws`: NCBI's prefetch stops), the load
// throws as the lookup's (line DBID pf9b, `throws_alike_from`); where the line it builds the
// Bioseq of does not hold the id (`GivenBuild::Null`: a null handle, rows
// `db.id.prd2.{bn,tx}.z.rc`), the answer stays the subject's own, whose words name the lookup.
#[test]
fn a_lookup_that_gives_a_holder_writes_the_holder() {
    let holder = DbSequence::of_unrestricted(0);
    let record = lines(vec![vec![gb("AAA00009", 1), gb("AAA00001", 1)]]).in_database(holder);
    let subject = |gives_build: GivenBuild| {
        let own = sequence(vec![gb("AAA00001", 1)], 2);
        let keys = own.shown_keys(&record.set, holder);
        own.resolved(ScopeResolution {
            found: Some(FoundInstead::Sequence(holder)),
            gives: Some(holder),
            gives_keys: Some(keys),
            gives_build,
            ..ScopeResolution::default()
        })
    };
    let held = subject(GivenBuild::Bioseq);
    assert!(held.lookup_gives_holder(holder));
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.loads(&held), shown_at(0, ShownBy::Holder, 0));
    for (build, load) in [
        (GivenBuild::Throws(150), HitLoad::Throws),
        (GivenBuild::Null(150), HitLoad::Loaded),
    ] {
        let own = subject(build);
        assert!(!own.lookup_gives_holder(holder));
        let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
        assert_eq!(walk.loads(&own), load, "{build:?}");
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:996-998
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
// Line RG-KB item 12i, line DBID item pdbblank: where the lookup of the Seq-align id gives another
// sequence first whose Bioseq the scope does not get for that id (`GivenBuild::Null`: `pdb|1ABC|`
// of `pdb|1ABC|AB`), the formatters' handle is empty (`empty_handle`), as where the scope gets
// none for the subject's own record: every report writes it as NCBI does (no refusal), and the
// length that NCBI reads without the Bioseq is that of the sequence the lookup gives.
#[test]
fn another_sequence_without_a_bioseq_is_an_empty_handle() {
    let other = DbSequence::of_unrestricted(0);
    let subject = |gives_build: GivenBuild| {
        sequence(vec![gb("AAA00001", 1)], 1).resolved(ScopeResolution {
            found: Some(FoundInstead::Sequence(other)),
            gives: Some(other),
            gives_build,
            ..ScopeResolution::default()
        })
    };
    let organism_report = BioseqReads { taxonomy: true };
    let null = subject(GivenBuild::Null(150));
    assert!(null.scope_finds_none_of_other());
    assert!(!null.scope_finds_none());
    assert!(null.empty_handle());
    assert_eq!(null.fetched(false, HitLoad::Loaded), Ok(()));
    assert_eq!(null.fetched(true, HitLoad::Loaded), Ok(()));
    assert_eq!(
        null.fetched_with_scope(organism_report, HitLoad::Loaded, false),
        Ok(())
    );
    // `GetSequenceLength` of the sequence that the lookup gives (probe pv4: `len` 320 of
    // `pdb|1ABC|A` for the 300 letters of `pdb|1ABC|`), not a thrown length.
    assert_eq!(null.given_length(), Some(150));
    assert_eq!(null.read_length(7), 150);
    assert_eq!(null.thrown_length(7), 0);
    assert!(!null.bioseq_load_throws());
    // The outfmt 0 description line and heading of the `catch`, as for an empty handle of the
    // subject's own record.
    let (_, title, caught) = null.description_line(true);
    assert!(caught);
    assert_eq!(title.text, b"Unknown");
    assert!(null.heading(true, false, None).unwrap().is_err());
    assert!(null.heading_skipped_id(true, false).is_some());
    // Where the other sequence's header holds no parsed Seq-ids (an ordinal header,
    // `gnl|BL_ORD_ID|` of its own number: NCBI's scope gets its Bioseq and writes it, review 1
    // F1 of item 12i), nothing is known of its build (`GivenBuild::Unread`): no empty handle, and
    // the organism report refuses it with the lookup's refusal, as the other reports do.
    let unread = subject(GivenBuild::Unread);
    assert!(!unread.scope_finds_none_of_other());
    assert!(!unread.empty_handle());
    let refused = unread
        .fetched_with_scope(organism_report, HitLoad::Loaded, false)
        .unwrap_err();
    assert!(
        refused.contains("writes that sequence's names and letters"),
        "{refused}"
    );
    // A build that throws is no empty handle: the organism report still refuses it, with the
    // refusal of the load that throws (`bioseq_load_throws_reason`), as for any other report.
    let thrown = subject(GivenBuild::Throws(150));
    assert!(!thrown.scope_finds_none_of_other());
    assert!(!thrown.empty_handle());
    let refused = thrown
        .fetched_with_scope(organism_report, HitLoad::Loaded, false)
        .unwrap_err();
    assert!(refused.contains(LookupFailure::NCBI_THROWS), "{refused}");
    // A Bioseq that the scope gets or not by the rest of the run's handles (`GivenBuild::Unsure`:
    // `pir|AB12|` of a line that holds the name alone `gb||AB12`, line RG-KB item 12i-c) is no
    // holder and no empty handle: every report, the organism report too, refuses it.
    let unsure = subject(GivenBuild::Unsure);
    assert!(!unsure.scope_finds_none_of_other());
    assert!(!unsure.empty_handle());
    assert!(!unsure.lookup_gives_holder(other));
    for refused in [
        unsure.fetched(false, HitLoad::Loaded).unwrap_err(),
        unsure
            .fetched_with_scope(organism_report, HitLoad::Loaded, false)
            .unwrap_err(),
    ] {
        assert!(
            refused.contains("by the other Seq-ids that the run holds"),
            "{refused}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
// Review 7 of line DBID item pdbblank, B1: B (`AAA00001.1`, then `BBB00001.1`) has an empty handle
// by its lookup, which gives C first; A's load by `BBB00001.1` loads B's blob and registers both
// ids, so B's id then gives B itself: the writers get B's own record, whose handle is not empty.
// Per scope: before A's load B is the empty handle (`HitLoad::Loaded`).
#[test]
fn an_empty_handle_whose_sequence_another_load_holds_is_shown_as_itself() {
    let (c, b) = (
        DbSequence::of_unrestricted(0),
        DbSequence::of_unrestricted(1),
    );
    let b_lines = vec![vec![gb("AAA00001", 1)], vec![gb("BBB00001", 1)]];
    let c_record = sequence(vec![gb("CCC00001", 1)], 0);
    let resolved = |gives_build: GivenBuild| {
        let own = lines(b_lines.clone()).in_database(b);
        let keys = own.shown_keys(&c_record.set, c);
        own.resolved(ScopeResolution {
            found: Some(FoundInstead::Sequence(c)),
            gives: Some(c),
            gives_keys: Some(keys),
            gives_build,
            ..ScopeResolution::default()
        })
    };
    let subject = resolved(GivenBuild::Null(150));
    assert!(subject.empty_handle());
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.loads(&subject), HitLoad::Loaded);
    let as_loaded = lines(b_lines.clone()).in_database(b);
    let walk_after = || {
        let before = recorded(0, &[&as_loaded], Some(1), false);
        ScopeWalk::new(before, Some(false))
    };
    let itself = shown_at(1, ShownBy::Holder, 0);
    assert_eq!(walk_after().loads(&subject), itself);
    assert_eq!(walk_after().bulk([(7, &subject)])[&7], itself);
    let record = ParsedSubject::shown_by(&subject, 0, &subject).unwrap();
    assert!(!record.empty_handle());
    // Another sequence that is no empty handle (LOSAT's refusal of the lookup) stays `Placed`.
    let refused = resolved(GivenBuild::Unread);
    assert_eq!(walk_after().loads(&refused), HitLoad::Placed);
    // An order that LOSAT does not know names no sequence.
    assert_eq!(
        ScopeWalk::answer(&subject, Some(Resolved::Blob(b, ShownBy::Order, 0))),
        HitLoad::Shown(ShownInstead::new(None, ShownBy::Order, 0))
    );
}

// Line DBID item pdbblank: the description table's second lookup (`ScopeWalk::report_display`) of a
// subject with an empty handle whose sequence an earlier load holds finds the subject's own Bioseq
// by its display id: its own title, no other sequence's.
#[test]
fn the_display_lookup_of_an_empty_handles_own_record_names_no_other_sequence() {
    let b = DbSequence::of_unrestricted(1);
    let c = DbSequence::of_unrestricted(0);
    let own = || {
        lines(vec![
            vec![ParsedSeqId::Gi(9101), gb("AAA00001", 1)],
            vec![gb("BBB00001", 1)],
        ])
        .in_database(b)
    };
    let c_record = sequence(vec![gb("CCC00001", 1)], 0);
    let keys = own().shown_keys(&c_record.set, c);
    let subject = own().resolved(ScopeResolution {
        found: Some(FoundInstead::Sequence(c)),
        gives: Some(c),
        gives_keys: Some(keys),
        gives_build: GivenBuild::Null(150),
        ..ScopeResolution::default()
    });
    assert!(subject.empty_handle());
    let display = IdKeys::of(subject.display_other_id().unwrap());
    let mut walk = ScopeWalk::new(recorded(0, &[&own()], Some(1), false), Some(false));
    assert_eq!(walk.loads(&subject), shown_at(1, ShownBy::Holder, 0));
    assert_eq!(
        walk.report_display(&display),
        DisplayFound::Bioseq {
            sequence: b,
            line: 0,
            loaded: false,
        }
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3065-3082
// Review 2 of line DBID item pdbblank, S2: the empty handle of another sequence is no refusal of
// the reports that read the Bioseq, whatever they write and however a pairwise report sorts the
// hits;
// another sequence whose Bioseq the scope gets (`Unread`) keeps the lookup's refusal.
#[test]
fn an_empty_handle_of_another_sequence_is_no_refusal_of_the_reports_that_read_it() {
    let other = DbSequence::of_unrestricted(0);
    let subject = |gives_build: GivenBuild| {
        sequence(vec![gb("AAA00001", 1)], 1).resolved(ScopeResolution {
            found: Some(FoundInstead::Sequence(other)),
            gives: Some(other),
            gives_build,
            ..ScopeResolution::default()
        })
    };
    let null = subject(GivenBuild::Null(150));
    assert!(null.empty_handle());
    let unread = subject(GivenBuild::Unread);
    for taxonomy in [false, true] {
        let reads = BioseqReads { taxonomy };
        assert_eq!(
            null.fetched_with_scope(reads, HitLoad::Loaded, false),
            Ok(()),
            "taxonomy {taxonomy}"
        );
        let refused = unread
            .fetched_with_scope(reads, HitLoad::Loaded, false)
            .unwrap_err();
        assert!(
            refused.contains("writes that sequence's names and letters"),
            "{refused}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-423
// Review hr2br of line DBID hr-2a, H1 (fixture `aHg`): where `m_Ids` already holds the Seq-align
// id's handle for the holder that its own lookup gives (the holder loaded before by its own id, or
// the lookup's load in a batch before), the load gives the holder's Bioseq by the holder's first
// line that holds the id, as the lookup's does (`x_GetOid` gives the same OID), never by the
// subject's own line index.
#[test]
fn a_lookup_holder_that_m_ids_holds_is_loaded_by_its_line_of_the_id() {
    let holder = DbSequence::of_unrestricted(0);
    let record = lines(vec![vec![gb("AAA00009", 1)], vec![gb("AAA00001", 1)]]).in_database(holder);
    let held = {
        let own = sequence(vec![gb("AAA00001", 1)], 2);
        let keys = own.shown_keys(&record.set, holder);
        own.resolved(ScopeResolution {
            found: Some(FoundInstead::Sequence(holder)),
            gives: Some(holder),
            gives_keys: Some(keys),
            gives_build: GivenBuild::Bioseq,
            ..ScopeResolution::default()
        })
    };
    assert!(held.lookup_gives_holder(holder));
    // The holder loaded first by its own id registers the handles of both of its lines.
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.loads(&record), HitLoad::Loaded);
    assert_eq!(walk.loads(&held), shown_at(0, ShownBy::Holder, 1));
    // The lookup's load.
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.loads(&held), shown_at(0, ShownBy::Holder, 1));
    // `gb|AAA00001|` of a holder whose second line holds `gb|AAA00001.1|` (row
    // `db.ordh.bn.big260.6`): no line holds the id's own handle, and both loads build
    // the Bioseq of the line that holds the id (`DeflineSet::bioseq_defline`).
    let unversioned = {
        let own = sequence(vec![gb_unversioned("AAA00001")], 2);
        let keys = own.shown_keys(&record.set, holder);
        own.resolved(ScopeResolution {
            found: Some(FoundInstead::Sequence(holder)),
            gives: Some(holder),
            gives_keys: Some(keys),
            gives_build: GivenBuild::Bioseq,
            ..ScopeResolution::default()
        })
    };
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.loads(&unversioned), shown_at(0, ShownBy::Holder, 1));
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3340-3368
// Line DBID ord-hold (`R/ad43/ordh/big260`, `big150`): a prefetch of more than 200 Seq-align ids
// resolves pieces of 100 in `CSortableSeq_id` order (accession text), each in `CSeq_id_Handle`'s
// order (packed number). H (`gb|AA000900.1|`, whose second line holds `gb|ZZ000001.1|`) is in the
// first piece and S1 (`gb|ZZ000001.1|`) in the last: H's blob registers S1's handle before S1's
// piece asks the loader, so S1's id gives H by its second line. With 150 fillers the pass is one
// map, where S1's packed number 1 comes before H's 900 and its own blob answers.
#[test]
fn a_prefetch_of_more_than_200_ids_resolves_pieces_in_sortable_order() {
    for (fill, holder) in [(260, true), (150, false)] {
        let s1 = sequence(vec![gb("ZZ000001", 1)], 0);
        let h = lines(vec![vec![gb("AA000900", 1)], vec![gb("ZZ000001", 1)]])
            .in_database(DbSequence::of_unrestricted(1));
        let fillers: Vec<ParsedSubject> = (0..fill)
            .map(|i| sequence(vec![gb(&format!("AB{:06}", 100 + i), 1)], 2 + i))
            .collect();
        let mut subjects = vec![(0, &s1), (1, &h)];
        subjects.extend(
            fillers
                .iter()
                .enumerate()
                .map(|(index, subject)| (2 + index, subject)),
        );
        let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
        let answers = walk.bulk(subjects);
        let want = if holder {
            shown_at(1, ShownBy::Holder, 1)
        } else {
            HitLoad::Loaded
        };
        assert_eq!(answers[&0], want, "fillers {fill}");
        assert_eq!(answers[&1], HitLoad::Loaded, "fillers {fill}");
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
// Line WQA item D63-sh1, review r7 H1 (rows `sh1_ids_weak_np*`, `sh1_ids_weak3_np`): of the Bioseqs
// that the scope holds by several handles which `gb|AAA00001|` matches weakly, NCBI's walk takes
// the one of the highest version, whichever was loaded first or last; load order decides among the
// holders of that one handle alone. The loads of the run's record take part in the same walk.
#[test]
fn a_weak_find_takes_the_highest_version_of_the_held_not_the_first_loaded() {
    let bare = sequence(vec![gb_unversioned("AAA00001")], 9);
    let version = |version: i32| sequence(vec![gb("AAA00001", version)], version as u32);
    let (v1, v2, v3) = (version(1), version(2), version(3));
    let of_walk = |loads: &[&ParsedSubject]| {
        let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
        for &subject in loads {
            assert_eq!(walk.loads(subject), HitLoad::Loaded);
        }
        walk.loads(&bare)
    };
    for order in [[&v1, &v3, &v2], [&v3, &v1, &v2], [&v2, &v1, &v3]] {
        assert_eq!(of_walk(&order), shown_at(3, ShownBy::Weak, 0));
    }
    // Sequences whose lines hold `gb|AAA00001.3|` after the id that loads them: the first loaded of
    // them (NCBI BLAST+ 2.17.0, `blastp` of one-record volumes without the prefetch).
    let holder =
        |accession: &str, ordinal| sequence(vec![refseq(accession, 1), gb("AAA00001", 3)], ordinal);
    let (h7, h8) = (holder("NP_100031", 7), holder("NP_100032", 8));
    assert_eq!(of_walk(&[&v1, &h7, &h8]), shown_at(7, ShownBy::Weak, 0));
    assert_eq!(of_walk(&[&v1, &h8, &h7]), shown_at(8, ShownBy::Weak, 0));
    assert_eq!(of_walk(&[&v1, &v3, &h7]), shown_at(3, ShownBy::Weak, 0));
    // After such a holder `gb|AAA00001.3|` loads no other sequence: it finds the holder.
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.loads(&h7), HitLoad::Loaded);
    assert_eq!(walk.loads(&v3), shown_at(7, ShownBy::Holder, 0));
    assert_eq!(walk.loads(&bare), shown_at(7, ShownBy::Weak, 0));
    // The record's `gb|AAA00001.1|` before the walk's `gb|AAA00001.2|`, the other way round, and
    // three in the record, which LOSAT holds as a set.
    for (record, own, best) in [
        (vec![&v1], Some(&v2), 2),
        (vec![&v2], Some(&v1), 2),
        (vec![&v1, &v3, &v2], None, 3),
    ] {
        let mut walk = ScopeWalk::new(recorded(0, &record, Some(1), false), Some(true));
        if let Some(own) = own {
            assert_eq!(walk.loads(own), HitLoad::Loaded);
        }
        assert_eq!(walk.loads(&bare), shown_at(best, ShownBy::Weak, 0));
    }
    // Two handles that are not packed, of two trees: neither is better, and the walk's order is
    // that of their addresses. Not known, so refused.
    let named = |version, name: &str| crate::seqid::model::TextseqId {
        accession: Some(b"AAA00001".to_vec()),
        version: Some(version),
        name: Some(name.as_bytes().to_vec()),
        release: None,
    };
    let genbank = sequence(vec![ParsedSeqId::Genbank(named(1, "NAMEA"))], 1);
    let third_party = sequence(vec![ParsedSeqId::Tpg(named(2, "NAMEB"))], 2);
    let tie = of_walk(&[&genbank, &third_party]);
    assert_eq!(tie, shown(Some(1), ShownBy::Order));
}

// Line DBID ord-hold: two different handles that `CSortableSeq_id` does not order (`gnl|db|01`
// and `gnl|db|1`, one number) at the end of a piece go to either piece as NCBI's sort falls, so
// the two pieces are one group in an order that LOSAT does not know: where one of the group's
// blobs registers another's handle, `ShownBy::Order`.
#[test]
fn a_tie_of_the_sortable_order_at_a_piece_end_joins_the_pieces() {
    let general = |db: &str, tag: ObjectId| {
        ParsedSeqId::General(Dbtag {
            db: db.as_bytes().to_vec(),
            tag,
        })
    };
    let text = |s: &str| ObjectId::Str(s.as_bytes().to_vec());
    // 99 fillers `gnl|db|0.<i>` before (parts db, 0, i), then the tie (db, 1), then 120 fillers
    // `gnl|db|z<i>` (a text after every number): the tie is at places 99 and 100.
    let before: Vec<ParsedSubject> = (0..99)
        .map(|i| sequence(vec![general("db", text(&format!("0.{i}")))], 10 + i))
        .collect();
    let after: Vec<ParsedSubject> = (0..120)
        .map(|i| sequence(vec![general("db", text(&format!("z{i:03}")))], 200 + i))
        .collect();
    let t0 = sequence(vec![general("db", text("01"))], 0);
    // T1's second line holds a filler of the second piece, Z's id `gnl|db|z005`.
    let t1 = lines(vec![
        vec![general("db", ObjectId::Id(1))],
        vec![general("db", text("z005"))],
    ])
    .in_database(DbSequence::of_unrestricted(1));
    let mut subjects = vec![(0, &t0), (1, &t1)];
    subjects.extend(before.iter().enumerate().map(|(i, s)| (10 + i, s)));
    subjects.extend(after.iter().enumerate().map(|(i, s)| (200 + i, s)));
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    let answers = walk.bulk(subjects);
    match answers[&205] {
        HitLoad::Shown(shown) => assert_eq!(shown.by(), ShownBy::Order),
        other => panic!("z005 gives {other:?}"),
    }
    // A filler of the first piece, which no blob holds, gives its own.
    assert_eq!(answers[&10], HitLoad::Loaded);
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
// Review of line DBID pf9b, M1: where NCBI's data loader gives a stopping id's handle from `m_Ids`, the load
// throws as the lookup's only where the sequence it gives is the one whose Bioseq's build throws for the id
// (`x_GetOid` gives the same OID either way); another sequence that holds the id (set HB of the review) is shown,
// and a lookup that fails on a file is spared. L1: a query of the scope that takes the place of a sequence whose
// lookup gives a throwing build leaves the refusal to X7 (`found_fetched`), as for the throwing record itself.
#[test]
fn only_the_sequence_whose_build_throws_stops_a_load_by_the_id_alike() {
    let (own, given, holder) = (
        DbSequence::of_unrestricted(2),
        DbSequence::of_unrestricted(1),
        DbSequence::of_unrestricted(0),
    );
    let x = lines(vec![vec![pdb_id("1AB1", Some(65), Some("A"))]])
        .resolved(ScopeResolution {
            found: Some(FoundInstead::Sequence(given)),
            gives: Some(given),
            gives_build: GivenBuild::Throws(220),
            ..ScopeResolution::default()
        })
        .in_database(own);
    assert!(x.throws_alike_from(given));
    assert!(!x.throws_alike_from(own) && !x.throws_alike_from(holder));
    // The dual record itself, and a copy of it with other taxids that its lookup gives first.
    let dual = || {
        lines(vec![vec![
            pdb_id("1AB1", Some(321), None),
            pdb_id("1AB1", Some(65), None),
        ]])
        .in_database(given)
    };
    assert!(dual().throws_alike_from(given) && !dual().throws_alike_from(holder));
    let copy = dual().resolved(ScopeResolution {
        found: Some(FoundInstead::OtherTaxids(holder)),
        gives: Some(holder),
        ..ScopeResolution::default()
    });
    assert!(copy.throws_alike_from(holder) && copy.throws_alike_from(given));
    assert!(!copy.throws_alike_from(own));
    // A lookup that fails on a file: any sequence that `m_Ids` holds spares it.
    let failed = lines(vec![vec![pdb_id("1AB1", Some(65), Some("A"))]])
        .resolved(ScopeResolution {
            found: Some(FoundInstead::Failed(LookupFailure::ncbi(
                crate::seqdb::NO_TARGET_IN_HEADERS.as_bytes(),
            ))),
            ..ScopeResolution::default()
        })
        .in_database(own);
    assert!(failed.prefetch_stops().is_some());
    assert!(!failed.throws_alike_from(own));
    // L1: hidden by a query of the scope, X is not refused here (X7's refusal speaks), as the dual record.
    let tables = BioseqReads { taxonomy: false };
    assert_eq!(x.fetched_with_scope(tables, HitLoad::Loaded, true), Ok(()));
    assert_eq!(
        dual().fetched_with_scope(tables, HitLoad::Loaded, true),
        Ok(())
    );
    assert!(x
        .fetched_with_scope(tables, HitLoad::Loaded, false)
        .unwrap_err()
        .contains("whose Bioseq load in the database throws"));
}

// Line DBID hr2w2, F5 / R3 F2: the recorded scope's `by_id` keeps the first `(load_index,
// sequence)` inline at 12 bytes (no per-handle `Vec` allocation; the line is the load's own),
// with overflow answers in `by_id_extra` and answers whose line differs in `answered`.
#[test]
fn a_recorded_scopes_entry_by_id_is_as_small_as_a_load_and_a_sequence() {
    fn entry_size<K, V>(_: &rustc_hash::FxHashMap<K, V>) -> usize {
        std::mem::size_of::<V>()
    }
    fn extra_entry_size<K, V>(_: &rustc_hash::FxHashMap<K, Vec<V>>) -> usize {
        std::mem::size_of::<V>()
    }
    let scope = RecordedBatchScope::default();
    assert!(entry_size(&scope.by_id) <= 12);
    assert!(extra_entry_size(&scope.by_id_extra) <= 12);
}

// Line DBID hr2w2 review, F1: `NoteOthers::other_than` answers from the note's `maybe` uses
// indexed once as the scan of them at each load did (the first other sequence in any order, or
// perhaps).
#[test]
fn a_notes_indexed_maybe_uses_answer_as_their_scan() {
    let seq = DbSequence::of_unrestricted;
    let mut uses = NoteUses::default();
    uses.add(NoteUse::Unordered, 1, seq(1));
    uses.add(NoteUse::Unordered, 1, seq(2));
    uses.add(NoteUse::Ordered, 2, seq(3));
    for (handle, sequence) in [
        (3, 1),
        (3, 1),
        (3, 2),
        (3, 4),
        (4, 2),
        (2, 1),
        (5, 5),
        (5, 5),
    ] {
        uses.add(NoteUse::Maybe, handle, seq(sequence));
    }
    let scan = |handle: HandleKey, sequence: DbSequence| {
        let merged = uses
            .merged
            .get(&handle)
            .map(|registrant| registrant.sequence);
        let ambiguous = uses
            .extra_ambiguous
            .get(&handle)
            .into_iter()
            .flatten()
            .copied();
        let ordered = uses
            .ordered
            .get(&handle)
            .map(|registrant| registrant.sequence);
        let maybe = uses
            .maybe
            .iter()
            .filter(|&&(used, _)| used == handle)
            .map(|&(_, registrant)| registrant.sequence);
        merged
            .into_iter()
            .chain(ambiguous)
            .chain(ordered)
            .chain(maybe)
            .find(|&other| other != sequence)
    };
    let others = uses.others();
    for handle in 0..=6 {
        for sequence in 0..=6 {
            assert_eq!(
                others.other_than(handle, seq(sequence)),
                scan(handle, seq(sequence)),
                "handle {handle}, sequence {sequence}"
            );
        }
    }
    assert_eq!(others.other_than(3, seq(1)), Some(seq(2)));
    assert_eq!(others.other_than(3, seq(2)), Some(seq(1)));
    assert_eq!(others.other_than(5, seq(5)), None);
}

// Line DBID hr2w2 review, F4: a handle that a recorded scope holds only as unknown (a throwing
// load where `m_Ids` may hold another sequence) may or may not have been resolved there: a later
// load by it may reach the loader (`None`, a use that may not have happened), where a handle that
// the scope resolved does not, and one that it never saw does.
#[test]
fn a_handle_only_unknown_in_the_recorded_scope_is_perhaps_resolved() {
    let unknown = Resolved::Unknown(Some(DbSequence::of_unrestricted(2)), ShownBy::Order, None);
    let mut scope = RecordedBatchScope {
        batch: 0,
        ..RecordedBatchScope::default()
    };
    scope.add_unknown(0, &[(7, unknown)]);
    scope.unresolved.entry(8).or_default().push(0);
    for keeps in [Some(true), Some(false), None] {
        let mut record = ScopeRecord::default();
        record.set_keeps_scope(keeps);
        record.current_batch = Some(std::sync::Arc::new(scope.clone()));
        record.all_scope = Some(scope.clone());
        assert_eq!(record.scope_resolved(0, 7), None, "{keeps:?}");
        assert_eq!(record.scope_resolved(0, 8), Some(true), "{keeps:?}");
        assert_eq!(record.scope_resolved(0, 9), Some(false), "{keeps:?}");
    }
}

// Line DBID hr2w2 R2 (F1 memory recovery): when two subjects in one note share the same
// Seq-align id handle, both receive the walk's answer from `WalkIds` and the handle is marked
// asked (never duplicated into `given`).
#[test]
fn a_note_with_duplicate_subject_handles_answers_each_and_marks_asked() {
    let seq = DbSequence::of_unrestricted;
    let h = lines(vec![vec![gb("HHH00001", 1)], vec![gb("DUP00001", 1)]]).in_database(seq(5));
    let y = lines(vec![vec![gb("YYY00001", 1)], vec![gb("DUP00001", 1)]]).in_database(seq(6));
    let x_lines = lines(vec![vec![gb("DUP00001", 1)]]);
    let h_keys = x_lines.shown_keys(&h.set, seq(5));
    let make_x = |ord: u32| {
        x_lines
            .clone()
            .in_database(seq(ord))
            .resolved(ScopeResolution {
                found: Some(FoundInstead::Sequence(seq(5))),
                gives: Some(seq(5)),
                gives_keys: Some(h_keys.clone()),
                gives_build: GivenBuild::Bioseq,
                ..Default::default()
            })
    };
    let x1 = make_x(7);
    let x2 = make_x(8);
    let handle = x1.id_handle().unwrap();
    assert_eq!(x2.id_handle(), Some(handle));

    let mut record = ScopeRecord::default();
    record.set_keeps_scope(Some(false));
    // Batch 0 loads H, batch 1 loads Y so `m_Ids` before batch 2 holds DUP -> Y.
    record.note(0, [&h]);
    record.note(1, [&y]);
    // Batch 2's walk answered DUP -> H (line 1). Both x1 and x2 share DUP as their id handle.
    let order = WalkIds {
        batch: Some(2),
        last: Default::default(),
        answers: [(
            handle,
            CachedAnswer::new(Resolved::Blob(seq(5), ShownBy::Holder, 1)),
        )]
        .into_iter()
        .collect(),
    };
    record.note_with(2, [&x1, &x2], &[], Some(order));
    let batch_scope = record.current_batch.as_ref().expect("batch 2 scope");
    // Both subjects got the walk's answer (H, not Y from pre-batch `m_Ids`) and DUP was not
    // emitted again as an unasked `given` entry in `answered`.
    assert!(batch_scope.answered.is_empty());
    let first = batch_scope.by_id.get(&handle).expect("by_id entry for DUP");
    let extra = batch_scope
        .by_id_extra
        .get(&handle)
        .expect("by_id_extra overflow entry for DUP");
    assert_eq!(first.1, seq(5));
    assert_eq!(extra.len(), 1);
    assert_eq!(extra[0].1, seq(5));
}

// Line DBID hr2w2 R3 F2: single answers per handle stay inline in `by_id` and `answered` with
// empty overflow maps; repeated answers spill to `by_id_extra` / `answered_extra` and `cached()`
// observes both inline and overflow entries in order, respecting the `loads` cutoff.
#[test]
fn recorded_batch_scope_stores_first_answer_inline_and_overflows_duplicates() {
    let seq = DbSequence::of_unrestricted;
    let mut scope = RecordedBatchScope::default();
    scope.places.add_ids(seq(10), 0, &[ParsedSeqId::Gi(1001)]);
    scope.places.add_ids(seq(10), 2, &[ParsedSeqId::Gi(1002)]);
    scope.places.add_ids(seq(20), 0, &[ParsedSeqId::Gi(1003)]);

    // First answer per handle stays inline; overflow maps remain empty.
    scope.add_answer(11, 0, seq(10), 0);
    scope.add_answer(22, 0, seq(10), 3); // line 3 != load 0's line 0 -> answered
    assert_eq!(scope.by_id.get(&11), Some(&(0, seq(10))));
    assert!(scope.by_id_extra.is_empty());
    assert_eq!(scope.answered.get(&22), Some(&(0, seq(10), 3)));
    assert!(scope.answered_extra.is_empty());
    assert_eq!(
        scope.cached(11, 1, 1),
        Some(Resolved::Blob(seq(10), ShownBy::Holder, 0))
    );
    assert_eq!(
        scope.cached(22, 1, 1),
        Some(Resolved::Blob(seq(10), ShownBy::Holder, 3))
    );

    // Second answer for handle 11 with same sequence but different load line spills to by_id_extra:
    // before load 1 (`loads = 1`) line is 0; including load 1 (`loads = 2`) lines differ -> NO_LINE.
    scope.add_answer(11, 1, seq(10), 2);
    assert_eq!(scope.by_id_extra.get(&11), Some(&vec![(1, seq(10))]));
    assert_eq!(
        scope.cached(11, 1, 1),
        Some(Resolved::Blob(seq(10), ShownBy::Holder, 0))
    );
    assert_eq!(
        scope.cached(11, 1, 2),
        Some(Resolved::Blob(seq(10), ShownBy::Holder, NO_LINE))
    );

    // Third answer for handle 11 with a different sequence -> Unknown once `loads` includes load 2.
    scope.add_answer(11, 2, seq(20), 0);
    assert_eq!(
        scope.cached(11, 1, 2),
        Some(Resolved::Blob(seq(10), ShownBy::Holder, NO_LINE))
    );
    assert_eq!(
        scope.cached(11, 1, 3),
        Some(Resolved::Unknown(None, ShownBy::Order, None))
    );

    // Second answer for handle 22 in `answered` with another sequence -> Unknown once included.
    scope.add_answer(22, 2, seq(20), 4);
    assert_eq!(scope.answered_extra.get(&22), Some(&vec![(2, seq(20), 4)]));
    assert_eq!(
        scope.cached(22, 1, 2),
        Some(Resolved::Blob(seq(10), ShownBy::Holder, 3))
    );
    assert_eq!(
        scope.cached(22, 1, 3),
        Some(Resolved::Unknown(None, ShownBy::Order, None))
    );
}

/// A `-subject` record whose defline `-parse_deflines` read as `ids`.
fn believed(ids: Vec<ParsedSeqId>) -> crate::blastinput::fasta_reader::believed::BelievedIds {
    crate::blastinput::fasta_reader::believed::BelievedIds::new(
        ids,
        crate::report::archive::bioseq::SeqLocStrand::Unknown,
    )
}

/// A text Seq-id of `kind` with the name `name` alone (`gb||LOCUSY`).
fn name_alone(kind: fn(crate::seqid::model::TextseqId) -> ParsedSeqId, name: &str) -> ParsedSeqId {
    kind(crate::seqid::model::TextseqId {
        name: Some(name.as_bytes().to_vec()),
        ..Default::default()
    })
}

// Line DBID item S7 (NCBI BLAST+ 2.17.0's blastp with `-subject -parse_deflines`, probes
// `blastdb-ids-20261021/R/ad63/s7wk/p1/`): the archive (outfmt 11) looks each record up by its ids
// at either prefetch (n_o11, n_o11pf); the reports whose rows read the subjects (tables of such
// fields, the pairwise and XML reports) do where a batch's prefetch is off (n_o0pf, n_o6pf); the
// Seq-annots (8, 9 and 12) load no record and outfmt 18 shows NCBI's bytes there (o18pf), nor does
// a table of fields that read no subject.
#[test]
fn record_lookups_are_the_archives_and_those_of_the_reports_that_read_the_subjects() {
    use crate::blastinput::app::{Program, ReportFormat};
    use crate::report::tabular::{parse_fields, TabularKind, TabularSpec};
    let spec = |fields: &str| TabularSpec {
        kind: TabularKind::Tabular,
        fields: parse_fields(fields),
        delimiter: b"\t".to_vec(),
        scores: crate::report::tabular::InsertedScores::of_text(fields.as_bytes()),
    };
    let of = |format: ReportFormat, spec: Option<&TabularSpec>, program: Program| {
        RecordLookups::of(Some(format), spec, program)
    };
    assert_eq!(
        of(ReportFormat::ArchiveFormat, None, Program::Blastp),
        Some(RecordLookups::Archive)
    );
    for format in [
        ReportFormat::TaxFormat,
        ReportFormat::AsnText,
        ReportFormat::AsnBinary,
        ReportFormat::JsonSeqalign,
    ] {
        assert_eq!(of(format, None, Program::Blastp), None, "{format:?}");
    }
    for format in [
        ReportFormat::Pairwise,
        ReportFormat::Xml,
        ReportFormat::Tabular,
        ReportFormat::Json,
    ] {
        assert_eq!(
            of(format, None, Program::Blastp),
            Some(RecordLookups::PrefetchOff),
            "{format:?}"
        );
    }
    let unread = spec("qseqid evalue");
    let read = spec("qseqid sseqid");
    assert_eq!(
        of(ReportFormat::Tabular, Some(&unread), Program::Blastp),
        None
    );
    assert_eq!(
        of(ReportFormat::Tabular, Some(&read), Program::Blastp),
        Some(RecordLookups::PrefetchOff)
    );
    // `slen` alone reads no record: the scope's length does not take a weakly found one (review 2
    // of line DBID item s7wk-pscut, probes sl1, sl2, bxsl); with `sseqid` it does (sl3).
    for program in [
        Program::Blastp,
        Program::Blastx,
        Program::Blastn,
        Program::Tblastn,
    ] {
        assert_eq!(
            of(ReportFormat::Tabular, Some(&spec("qseqid slen")), program),
            None,
            "{program:?}"
        );
        assert_eq!(
            of(
                ReportFormat::Tabular,
                Some(&spec("qseqid sseqid slen")),
                program
            ),
            Some(RecordLookups::PrefetchOff),
            "{program:?}"
        );
    }
    // BLASTN's identities read no letters of the subject; BLASTP's do.
    let identities = spec("qseqid pident");
    assert_eq!(
        of(ReportFormat::Tabular, Some(&identities), Program::Blastn),
        None
    );
    assert_eq!(
        of(ReportFormat::Tabular, Some(&identities), Program::Blastp),
        Some(RecordLookups::PrefetchOff)
    );
    assert_eq!(RecordLookups::of(None, None, Program::Blastp), None);
    // A pairwise report (outfmt 0 to 4) looks the records up one by one whatever its sort: the
    // order of its reads is its batch's `SeqAlignReads`.
    for format in [
        ReportFormat::Pairwise,
        ReportFormat::FlatQueryAnchoredNoIdentities,
    ] {
        assert_eq!(
            of(format, None, Program::Blastx),
            Some(RecordLookups::PrefetchOff),
            "{format:?}"
        );
    }
}

/// `archive_listed`'s listing of `records` as the list of the record that the archive lists in
/// each record's place, or its refusal in the words of `program` (`ArchiveListing::check`).
fn listed_all(
    records: &[Option<&crate::blastinput::fasta_reader::believed::BelievedIds>],
    program: &str,
) -> anyhow::Result<Vec<usize>> {
    let listing = archive_listed(records);
    listing.check(program)?;
    Ok((0..records.len())
        .map(|index| listing.listed(index))
        .collect())
}

// Line DBID items S7 and s7wk-a11 (probes `blastdb-ids-20261021/R/ad63/s7wk/p1/`, HANDOVER1, and
// `R/ad70/a11/i1/probe/`, NOTES.md section 1): NCBI 2.17.0's archive lists in each `-subject`
// record's place the record read before it that its best id finds weakly, whatever the hits
// (`emb||LOCUSY` then `gb||LOCUSY`: n_o11, v1 the other order, v7 with `gb||MIDDLE` between them;
// p3 a third member in lower case); two accessions (v5) find nothing. An accession without a
// version finds its versions only (`seqid::relation::weak_keys`), so only a record after the
// versioned one is found there; of several read versions, the highest in any of GenBank, EMBL and
// DDBJ (`R/ad70/a11/i2/probe/`, s_v3, s_v3r, s_v4, s_ve, s_vm). LOSAT refuses an id that finds read
// records of two trees (s_vo: the scope's order of their handles decides).
#[test]
fn the_archive_lists_the_earlier_record_that_a_records_id_finds_weakly() {
    let archive = |records: &[Option<
        &crate::blastinput::fasta_reader::believed::BelievedIds,
    >]| { listed_all(records, "blastp") };
    let emb_y = believed(vec![name_alone(ParsedSeqId::Embl, "LOCUSY")]);
    let gb_y = believed(vec![name_alone(ParsedSeqId::Genbank, "LOCUSY")]);
    let dbj_y = believed(vec![name_alone(ParsedSeqId::Ddbj, "locusy")]);
    let middle = believed(vec![name_alone(ParsedSeqId::Genbank, "MIDDLE")]);
    assert_eq!(archive(&[Some(&emb_y), Some(&gb_y)]).unwrap(), [0, 0]);
    assert_eq!(archive(&[Some(&gb_y), Some(&emb_y)]).unwrap(), [0, 0]);
    assert_eq!(
        archive(&[Some(&emb_y), None, Some(&middle), Some(&gb_y), Some(&dbj_y)]).unwrap(),
        [0, 1, 2, 0, 0]
    );
    // The archive's refusal of the records is `archive_listed`'s.
    assert!(refuse_weak_records(
        &[Some(&emb_y), Some(&gb_y)],
        |_| false,
        RecordLookups::Archive,
        "blastp"
    )
    .is_ok());
    let named = |kind: fn(crate::seqid::model::TextseqId) -> ParsedSeqId, accession: &str| {
        believed(vec![kind(crate::seqid::model::TextseqId {
            accession: Some(accession.as_bytes().to_vec()),
            name: Some(b"LOCUSY".to_vec()),
            version: Some(1),
            ..Default::default()
        })])
    };
    let (emb_a, gb_b) = (
        named(ParsedSeqId::Embl, "AB000001"),
        named(ParsedSeqId::Genbank, "AB000002"),
    );
    assert_eq!(archive(&[Some(&emb_a), Some(&gb_b)]).unwrap(), [0, 1]);
    assert_eq!(
        archive(&[Some(&emb_y), Some(&middle), None]).unwrap(),
        [0, 1, 2]
    );
    let (versioned, unversioned, second) = (
        believed(vec![gb("CCC00020", 1)]),
        believed(vec![gb_unversioned("CCC00020")]),
        believed(vec![gb("CCC00020", 2)]),
    );
    assert_eq!(
        archive(&[Some(&versioned), Some(&unversioned)]).unwrap(),
        [0, 0]
    );
    assert_eq!(
        archive(&[Some(&unversioned), Some(&versioned)]).unwrap(),
        [0, 1]
    );
    // Several read versions: the scope takes the highest, whatever the order.
    let third = believed(vec![gb("CCC00020", 3)]);
    assert_eq!(
        archive(&[Some(&versioned), Some(&second), Some(&unversioned)]).unwrap(),
        [0, 1, 1]
    );
    assert_eq!(
        archive(&[Some(&second), Some(&versioned), Some(&unversioned)]).unwrap(),
        [0, 1, 0]
    );
    assert_eq!(
        archive(&[
            Some(&versioned),
            Some(&third),
            Some(&second),
            Some(&unversioned)
        ])
        .unwrap(),
        [0, 1, 2, 1]
    );
    assert_eq!(
        archive(&[Some(&second), Some(&unversioned), Some(&third)]).unwrap(),
        [0, 0, 2]
    );
    // GenBank, EMBL and DDBJ are one tree.
    let embl_second = believed(vec![ParsedSeqId::Embl(crate::seqid::model::TextseqId {
        accession: Some(b"CCC00020".to_vec()),
        version: Some(2),
        ..Default::default()
    })]);
    assert_eq!(
        archive(&[Some(&embl_second), Some(&versioned), Some(&unversioned)]).unwrap(),
        [0, 1, 0]
    );
    // Two trees: no version ranks the handles, which LOSAT refuses.
    let tpg_second = believed(vec![ParsedSeqId::Tpg(crate::seqid::model::TextseqId {
        accession: Some(b"CCC00020".to_vec()),
        version: Some(2),
        ..Default::default()
    })]);
    let error = archive(&[Some(&versioned), Some(&tpg_second), Some(&unversioned)])
        .unwrap_err()
        .to_string();
    assert!(
        error.contains("gb|CCC00020|") && error.contains("several subject records"),
        "{error}"
    );
    assert!(error.contains("the archive (-outfmt 11)"), "{error}");
    assert!(
        error.ends_with("not supported by LOSAT's blastp"),
        "{error}"
    );
    // A name with and without an accession (fix round 1 of s7wk-a11; rows db.x7.s7.bp.nv.f11 and
    // .bp.nr.f11): the name without one finds every read record of the name, and a record of the
    // name with an accession finds the read one without; of several, the highest version in one
    // tree (nd), and LOSAT refuses equal versions (ne) and two trees (nt).
    let locn = |kind: fn(crate::seqid::model::TextseqId) -> ParsedSeqId,
                accession: Option<&str>,
                version: Option<i32>| {
        believed(vec![kind(crate::seqid::model::TextseqId {
            accession: accession.map(|accession| accession.as_bytes().to_vec()),
            name: Some(b"LOCN".to_vec()),
            version,
            ..Default::default()
        })])
    };
    let gb_1 = locn(ParsedSeqId::Genbank, Some("AB000001"), Some(1));
    let emb_2 = locn(ParsedSeqId::Embl, Some("XY000002"), Some(2));
    let gb_3 = locn(ParsedSeqId::Genbank, Some("AB000003"), Some(1));
    let tpg_2 = locn(ParsedSeqId::Tpg, Some("XY000002"), Some(2));
    let gb_1v2 = locn(ParsedSeqId::Genbank, Some("AB000001"), Some(2));
    let name = locn(ParsedSeqId::Genbank, None, None);
    for (records, listed) in [
        (&[&gb_1, &emb_2, &name][..], &[0, 1, 1][..]),
        (&[&gb_1, &name], &[0, 0]),
        (&[&name, &gb_1], &[0, 0]),
        (&[&name, &gb_1, &emb_2], &[0, 0, 0]),
        (&[&name, &gb_1, &gb_1v2], &[0, 0, 0]),
        (&[&gb_1, &name, &gb_1v2], &[0, 0, 2]),
    ] {
        let records: Vec<_> = records.iter().map(|&record| Some(record)).collect();
        assert_eq!(archive(&records).unwrap(), listed);
    }
    for records in [[&gb_1, &gb_3, &name], [&gb_1, &tpg_2, &name]] {
        let records: Vec<_> = records.iter().map(|&record| Some(record)).collect();
        let error = archive(&records).unwrap_err().to_string();
        assert!(error.contains("gb||LOCN"), "{error}");
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1444-1487
// Line RG-KB item 12i-c (`seqid::relation::loaded_find`): a record whose best id is a `pir`
// accession alone that packs (`pir|AB12|`) finds a read record that holds that name alone
// (`lcl|AB12 gb||AB12`) by the keys alone; NCBI's scope takes it or not by the other handles of
// the run, which `archive_listed` refuses in the words of `UNSURE_FIND`. A read record
// `gb|AB34|NAMEX` before them decides it (not found), which stays the refusal of a record that the
// keys alone find.
#[test]
fn the_archive_refuses_a_record_found_by_a_name_alone_by_the_run_s_handles() {
    let archive = |records: &[&crate::blastinput::fasta_reader::believed::BelievedIds]| {
        let records: Vec<_> = records.iter().map(|&record| Some(record)).collect();
        listed_all(&records, "blastp").unwrap_err().to_string()
    };
    let text_id = |text: &str| {
        crate::seqid::parse::seq_id_from_text(
            text.as_bytes(),
            crate::seqid::accguide::parse_flags::ANY_RAW,
            &mut |_| {},
        )
        .expect("a Seq-id")
    };
    let name = believed(vec![
        text_id("lcl|AB12"),
        name_alone(ParsedSeqId::Genbank, "AB12"),
    ]);
    let pir = believed(vec![text_id("pir|AB12|")]);
    let blocker = believed(vec![text_id("gb|AB34|NAMEX")]);
    let error = archive(&[&name, &pir]);
    assert!(
        error.contains(crate::seqid::relation::UNSURE_FIND) && error.contains("pir|AB12"),
        "{error}"
    );
    assert!(error.contains("the archive (-outfmt 11)"), "{error}");
    let error = archive(&[&blocker, &name, &pir]);
    assert!(
        !error.contains(crate::seqid::relation::UNSURE_FIND)
            && error.contains("may find several subject records"),
        "{error}"
    );
}

// Line DBID s7dl heap fix (#1936 review, site 1): `ArchiveListing` keeps of `archive_listed`'s
// list only the records listed in another's place, and its refusal as data that `check` raises in
// the words of the running application; a run makes it only where it writes the archive
// (`of_run`), each record its own elsewhere (`own`).
#[test]
fn the_archive_listing_keeps_the_records_listed_in_another_s_place_and_its_refusal() {
    let (v2, unversioned, v3) = (
        believed(vec![gb("LOCUSV", 2)]),
        believed(vec![gb_unversioned("LOCUSV")]),
        believed(vec![gb("LOCUSV", 3)]),
    );
    let versions = [Some(&v2), Some(&unversioned), Some(&v3)];
    let listing = archive_listed(&versions);
    assert_eq!(listing.others(), [(1, 0)]);
    assert_eq!(
        (0..4)
            .map(|index| listing.listed(index))
            .collect::<Vec<_>>(),
        [0, 0, 2, 3]
    );
    assert!(listing.check("PSIBLAST").is_ok());
    assert_eq!(ArchiveListing::of_run(versions, true), listing);
    assert_eq!(
        &ArchiveListing::of_run(versions, false),
        ArchiveListing::own()
    );
    let own = ArchiveListing::own();
    assert!(own.others().is_empty() && own.listed(5) == 5 && own.check("PSIBLAST").is_ok());
    // Two trees: the listing's refusal, raised by `check` in the words of each application.
    let tpg_v2 = believed(vec![ParsedSeqId::Tpg(crate::seqid::model::TextseqId {
        accession: Some(b"LOCUSV".to_vec()),
        version: Some(2),
        ..Default::default()
    })]);
    let refused = archive_listed(&[Some(&v3), Some(&tpg_v2), Some(&unversioned)]);
    for program in ["PSIBLAST", "BLASTN"] {
        let error = refused.check(program).unwrap_err().to_string();
        assert!(
            error.contains("gb|LOCUSV|")
                && error.contains("several subject records")
                && error.contains("the archive (-outfmt 11)")
                && error.ends_with(&format!("not supported by LOSAT's {program}")),
            "{error}"
        );
    }
    // A name alone that the run's handles decide (`archive_unsure`).
    let text_id = |text: &str| {
        crate::seqid::parse::seq_id_from_text(
            text.as_bytes(),
            crate::seqid::accguide::parse_flags::ANY_RAW,
            &mut |_| {},
        )
        .expect("a Seq-id")
    };
    let name = believed(vec![
        text_id("lcl|AB12"),
        name_alone(ParsedSeqId::Genbank, "AB12"),
    ]);
    let pir = believed(vec![text_id("pir|AB12|")]);
    let error = archive_listed(&[Some(&name), Some(&pir)])
        .check("PSIBLAST")
        .unwrap_err()
        .to_string();
    assert!(
        error.contains(crate::seqid::relation::UNSURE_FIND)
            && error.contains("pir|AB12")
            && error.ends_with("not supported by LOSAT's PSIBLAST"),
        "{error}"
    );
}

// Line DBID item S7 (probes `blastdb-ids-20261021/R/ad63/s7wk/p1/`, n_o0pf, n_o6pf): where a
// batch's prefetch is off, NCBI 2.17.0's reports read the records with hits one by one, and the one
// read first shows for the other in either order (the scope holds the records read before); a
// record without hits is read by no report.
#[test]
fn reports_without_a_prefetch_refuse_records_with_hits_that_find_each_other_weakly() {
    let off = |records: &[Option<&crate::blastinput::fasta_reader::believed::BelievedIds>],
               with_hits: &[usize]| {
        refuse_weak_records(
            records,
            |index| with_hits.contains(&index),
            RecordLookups::PrefetchOff,
            "blastp",
        )
    };
    let emb_y = believed(vec![name_alone(ParsedSeqId::Embl, "LOCUSY")]);
    let gb_y = believed(vec![name_alone(ParsedSeqId::Genbank, "LOCUSY")]);
    let refused = off(&[Some(&emb_y), Some(&gb_y)], &[0, 1]).unwrap_err();
    // LOSAT's refusal, which BLASTX's reports pass on as such, not
    // as NCBI's engine error (`blastx::native::report_error`; probe p2 bx6pf).
    assert!(refused.is::<crate::algorithm::common::database::ParsedRefusal>());
    let error = refused.to_string();
    assert!(error.contains("PRE_FETCH_SEQS_LIMIT"), "{error}");
    assert!(
        error.contains("emb||LOCUSY") && error.contains("gb||LOCUSY"),
        "{error}"
    );
    assert!(off(&[Some(&emb_y), Some(&gb_y)], &[0]).is_ok());
    assert!(off(&[Some(&emb_y), Some(&gb_y)], &[1]).is_ok());
    assert!(off(&[Some(&emb_y), Some(&gb_y)], &[]).is_ok());
    // Either way: the unversioned accession, which finds the versioned one, comes first here.
    let (versioned, unversioned) = (
        believed(vec![gb("CCC00020", 1)]),
        believed(vec![gb_unversioned("CCC00020")]),
    );
    assert!(off(&[Some(&unversioned), Some(&versioned)], &[0, 1]).is_err());
    assert!(off(&[Some(&versioned), Some(&unversioned)], &[0, 1]).is_err());
    assert!(off(&[Some(&unversioned), None, Some(&versioned)], &[0, 2]).is_err());
    assert!(off(&[Some(&unversioned), None, Some(&versioned)], &[0, 1]).is_ok());
}

/// The refusal of a call's query batches that make no PSSM (`refuse_weak_reads`): whether each batch
/// reads one by one and the records that its reports read, `earlier` the run's earlier calls'.
fn refuse_batches(
    records: &[Option<&crate::blastinput::fasta_reader::believed::BelievedIds>],
    lookups: RecordLookups,
    listing: &ArchiveListing,
    earlier: &mut RecordHits,
    batches: impl IntoIterator<Item = (bool, Vec<usize>)>,
    program: &str,
) -> anyhow::Result<()> {
    let batches = batches.into_iter().map(|(one_by_one, reads)| {
        (
            one_by_one,
            Ok(SeqAlignReads::of_report(reads)),
            None::<usize>,
        )
    });
    refuse_weak_reads(
        records,
        Some(lookups),
        listing,
        true,
        earlier,
        batches,
        program,
    )
}

// Line DBID item s7wk-dl (probes `blastdb-ids-20261021/R/ad71/s7dl/probe/`): deltablast's round 1
// of a `-subject` set has one result for each query and subject, each a call of LOSAT's with its
// one subject in the run's indices, whose batch prefetches or reads one by one as the whole query
// batch does. Where it reads one by one, the reports read the results in order: a record new to
// the run finds one read by an earlier result weakly (dlnc0: qxrr's `gb||LOCUSZ` after qry's
// `emb||LOCUSZ`; dlp1: `pir|ABCD|` after `pir||ABCD`), never one read by a later result (dlp2:
// `pir||ABCD` does not find `pir|ABCD|`, read before it, and NCBI shows each record).
#[test]
fn deltablast_results_read_one_by_one_find_the_records_of_earlier_results_weakly() {
    // Each result's call in order: whether it reads one by one and its one subject with hits.
    let results =
        |records: &[Option<&crate::blastinput::fasta_reader::believed::BelievedIds>],
         calls: &[(bool, Option<usize>)]| {
            let mut earlier = RecordHits::default();
            for &(one_by_one, subject) in calls {
                refuse_batches(
                    records,
                    RecordLookups::PrefetchOff,
                    ArchiveListing::own(),
                    &mut earlier,
                    [(one_by_one, subject.into_iter().collect())],
                    "deltablast",
                )?;
                earlier.add(subject);
            }
            anyhow::Ok(())
        };
    // s_u3r.fa: emb||LOCUSZ, gb||LOCUSZ, lcl|rnd; qry hits emb and rnd, qxrr gb and rnd.
    let emb_z = believed(vec![name_alone(ParsedSeqId::Embl, "LOCUSZ")]);
    let gb_z = believed(vec![name_alone(ParsedSeqId::Genbank, "LOCUSZ")]);
    let records = [Some(&emb_z), Some(&gb_z), None];
    let batch = |one_by_one: bool| {
        [
            (one_by_one, Some(0)),
            (one_by_one, None),
            (one_by_one, Some(2)),
            (one_by_one, None),
            (one_by_one, Some(1)),
            (one_by_one, Some(2)),
        ]
    };
    // dlnc0, dlcut, dlL4 (5 Seq-aligns over a limit of 4): refused; dlL5, dlcutd: NCBI's bytes.
    let error = results(&records, &batch(true)).unwrap_err().to_string();
    assert!(
        error.contains("emb||LOCUSZ") && error.contains("gb||LOCUSZ"),
        "{error}"
    );
    assert!(results(&records, &batch(false)).is_ok());
    // One query (q_one.fa = qry) against two records that find each other one way only.
    let pir_name = believed(vec![name_alone(ParsedSeqId::Pir, "ABCD")]);
    let pir_accession = believed(vec![ParsedSeqId::Pir(crate::seqid::model::TextseqId {
        accession: Some(b"ABCD".to_vec()),
        ..Default::default()
    })]);
    let both = [(true, Some(0)), (true, Some(1))];
    assert!(results(&[Some(&pir_name), Some(&pir_accession)], &both).is_err());
    assert!(results(&[Some(&pir_accession), Some(&pir_name)], &both).is_ok());
}

// Line DBID item s7wk-pscut (review 1 B1, B2; probes `blastdb-ids-20261021/R/ad71/pscutrv1/work/p/`
// p1, p2, pw2f, ge8 and `R/ad70/pscut/i1/probe/` psw2, psi2off): NCBI 2.17.0 makes a query batch's
// PSSM after its reports, whatever the format, and reads each included subject by its Seq-align id
// in their order: in a batch that reads one by one, a PSSM read that finds weakly a record held
// before it is refused; a record of the reports is never refused for one that the PSSM alone reads
// after them (p1: `pir|ABCD|` finds `pir||ABCD`, not the reverse).
#[test]
fn a_pssm_reads_after_the_reports_in_its_order_whatever_the_format() {
    let pir_acc = believed(vec![ParsedSeqId::Pir(crate::seqid::model::TextseqId {
        accession: Some(b"ABCD".to_vec()),
        ..Default::default()
    })]);
    let pir_name = believed(vec![name_alone(ParsedSeqId::Pir, "ABCD")]);
    let emb_y = believed(vec![name_alone(ParsedSeqId::Embl, "LOCUSY")]);
    let gb_y = believed(vec![name_alone(ParsedSeqId::Genbank, "LOCUSY")]);
    type Batch = (bool, Vec<usize>, Vec<usize>);
    let refuse = |records: &[Option<&crate::blastinput::fasta_reader::believed::BelievedIds>],
                  lookups: Option<RecordLookups>,
                  earlier: &mut RecordHits,
                  batches: Vec<Batch>| {
        let batches = batches.into_iter().map(|(one_by_one, reads, pssm)| {
            (one_by_one, Ok(SeqAlignReads::of_report(reads)), pssm)
        });
        let listing = archive_listed(records);
        refuse_weak_reads(
            records, lookups, &listing, true, earlier, batches, "PSIBLAST",
        )
    };
    let mut none = RecordHits::default();
    let off = Some(RecordLookups::PrefetchOff);
    // p1: the reports read pir|ABCD| (0), then the PSSM pir||ABCD (1): NCBI's bytes.
    let p1 = [Some(&pir_acc), Some(&pir_name)];
    assert!(refuse(&p1, off, &mut none, vec![(true, vec![0], vec![0, 1])]).is_ok());
    // Both read by the reports, in the Seq-aligns' order (review 2 S1; probes
    // `R/ad72/pscutrv2/work/p/` p1m2i1, p1m2, bp1m2, bp1m2f0): `pir|ABCD|`, then `pir||ABCD`, which
    // finds nothing (NCBI's bytes); the other way round (p2m2i1), `pir||ABCD` finds the earlier.
    assert!(refuse(&p1, off, &mut none, vec![(true, vec![0, 1], vec![])]).is_ok());
    assert!(refuse(&p1, off, &mut none, vec![(true, vec![1, 0], vec![])]).is_err());
    // p2: the reports read pir||ABCD, then the PSSM pir|ABCD|, which finds it.
    let p2 = [Some(&pir_name), Some(&pir_acc)];
    assert!(refuse(&p2, off, &mut none, vec![(true, vec![1, 0], vec![])]).is_ok());
    let error = refuse(&p2, off, &mut none, vec![(true, vec![0], vec![0, 1])])
        .unwrap_err()
        .to_string();
    assert!(
        error.contains("the PSSM takes the letters of the record found in the other's place")
            && error.contains("pir||ABCD")
            && error.contains("pir|ABCD|"),
        "{error}"
    );
    // Reports that look nothing up (outfmt 8, a table of fields that read no subject): the PSSM's
    // reads alone, in their order (ge8: gb, then emb, which finds it; pw2f).
    let family = [Some(&emb_y), None, Some(&gb_y)];
    assert!(refuse(&family, None, &mut none, vec![(true, vec![], vec![2, 0])]).is_err());
    assert!(refuse(&p1, None, &mut none, vec![(true, vec![], vec![0, 1])]).is_ok());
    assert!(refuse(&p2, None, &mut none, vec![(true, vec![], vec![0, 1])]).is_err());
    // Without a PSSM nothing, nor where the batch prefetches.
    assert!(refuse(&family, None, &mut none, vec![(true, vec![2, 0], vec![])]).is_ok());
    assert!(refuse(&family, None, &mut none, vec![(false, vec![2, 0], vec![])]).is_ok());
    // psw2: an earlier batch held emb (prefetch on); the later one's PSSM reads gb.
    assert!(refuse(
        &family,
        None,
        &mut none,
        vec![(false, vec![0], vec![]), (true, vec![1], vec![1, 2])]
    )
    .is_err());
    let mut earlier = RecordHits::default();
    earlier.add([0]);
    assert!(refuse(&family, off, &mut earlier, vec![(true, vec![], vec![2])]).is_err());
    // A record held before is found by its own id.
    let mut both = RecordHits::default();
    both.add([0, 2]);
    assert!(refuse(&family, None, &mut both, vec![(true, vec![], vec![2, 0])]).is_ok());
    // The scope holds the PSSM's reads for the later batches, whose reports find them (psi2off).
    assert!(refuse(
        &family,
        off,
        &mut none,
        vec![(true, vec![], vec![0]), (true, vec![2], vec![])]
    )
    .is_err());
    // A read of the reports that finds another record holds nothing: the PSSM's read of it looks
    // again (outfmt 18, whose reports read the records but show NCBI's bytes).
    assert!(refuse(&p2, None, &mut none, vec![(true, vec![0, 1], vec![1])]).is_err());
    assert!(refuse(&p1, None, &mut none, vec![(true, vec![0, 1], vec![1])]).is_ok());
    // The archive lists `gb||LOCUSY` as `emb||LOCUSY`, which LOSAT writes (`archive_listed`, line
    // DBID item s7wk-a11): its reports, which read nothing, are not refused; the reads around it
    // are `the_archive_refuses_the_reads_around_it`'s.
    let archive = Some(RecordLookups::Archive);
    assert!(refuse(&family, archive, &mut none, vec![]).is_ok());
    assert!(refuse(&family, archive, &mut none, vec![(true, vec![], vec![])]).is_ok());
}

// Merge of line DBID items s7wk-dl and s7wk-a11 (probes `blastdb-ids-20261021/R/ad76/s7dl/merge/p/`,
// NCBI BLAST+ 2.17.0's psiblast with `-subject -parse_deflines -outfmt 11`): at
// `PRE_FETCH_SEQS_LIMIT=2147483647` psiblast's prefetch loads the records with hits before the
// archive looks the records up, and NCBI lists each as itself (x.ps.i1.B.pm, x.ps.i1.C.pm), where
// `archive_listed` lists one as the other; a PSSM made after the archive
// (`-save_pssm_after_last_round`, y.ps.sp.B.*, y.ps.sp.C.*) reads a record that the archive lists
// as another and takes that one's letters. Both are refused (`refuse_archive_reads`); a PSSM's
// read of a record listed as itself is not, nor a load that leaves `archive_listed`'s list
// (x.ps.i1.A.pm and y.ps.sp.A.pm, NCBI's bytes; round 3 of the merge, `R/ad77/s7dl/p/`).
#[test]
fn the_archive_refuses_the_reads_around_it() {
    let pir_acc = believed(vec![ParsedSeqId::Pir(crate::seqid::model::TextseqId {
        accession: Some(b"ABCD".to_vec()),
        ..Default::default()
    })]);
    let pir_name = believed(vec![name_alone(ParsedSeqId::Pir, "ABCD")]);
    let emb_y = believed(vec![name_alone(ParsedSeqId::Embl, "LOCUSY")]);
    let gb_y = believed(vec![name_alone(ParsedSeqId::Genbank, "LOCUSY")]);
    let middle = believed(vec![name_alone(ParsedSeqId::Genbank, "MIDDLE")]);
    type Batch = (bool, Vec<usize>, Vec<usize>);
    let refuse_after =
        |records: &[Option<&crate::blastinput::fasta_reader::believed::BelievedIds>],
         earlier: &mut RecordHits,
         batches: Vec<Batch>| {
            let batches = batches.into_iter().map(|(one_by_one, reads, pssm)| {
                (one_by_one, Ok(SeqAlignReads::of_report(reads)), pssm)
            });
            refuse_weak_reads(
                records,
                Some(RecordLookups::Archive),
                &archive_listed(records),
                true,
                earlier,
                batches,
                "PSIBLAST",
            )
        };
    let refuse = |records: &[Option<&crate::blastinput::fasta_reader::believed::BelievedIds>],
                  batches: Vec<Batch>| {
        refuse_after(records, &mut RecordHits::default(), batches)
    };
    let family = [Some(&emb_y), Some(&middle), Some(&gb_y)];
    assert_eq!(listed_all(&family, "PSIBLAST").unwrap(), [0, 1, 0]);
    // A PSSM after the archive: its read of `gb||LOCUSY` (listed as `emb||LOCUSY`) is refused,
    // whatever the batch and the reads before it; those of records listed as themselves are not.
    assert!(refuse(&family, vec![(true, vec![], vec![0, 1])]).is_ok());
    let error = refuse(
        &family,
        vec![(true, vec![], vec![]), (true, vec![], vec![1, 2])],
    )
    .unwrap_err()
    .to_string();
    assert!(
        error.contains(PSSM_AFTER_ARCHIVE)
            && error.contains("the record found in the other's place")
            && error.contains("emb||LOCUSY")
            && error.contains("gb||LOCUSY"),
        "{error}"
    );
    // psiblast's prefetch before the archive loads the records with hits of a batch that does not
    // read one by one, each as itself: refused where the archive would then list a record
    // otherwise than `archive_listed`. A loaded record that it lists as another (`gb||LOCUSY`):
    // NCBI lists it as itself.
    assert!(refuse(&family, vec![(false, vec![1], vec![])]).is_ok());
    let error = refuse(&family, vec![(false, vec![2], vec![])])
        .unwrap_err()
        .to_string();
    assert!(
        error.contains(PREFETCH_BEFORE_ARCHIVE)
            && error.contains("emb||LOCUSY")
            && error.contains("gb||LOCUSY"),
        "{error}"
    );
    // A record that is not loaded finds a loaded one before it that the archive lists as itself,
    // as `archive_listed` finds it.
    assert!(refuse(&family, vec![(false, vec![0], vec![])]).is_ok());
    // x.ps.i1.A.pm (`pir|ABCD|` first, which finds `pir||ABCD`; `archive_listed` lists each as
    // itself): NCBI's bytes where both are loaded or the first alone; where the second alone is,
    // the first finds it, after it.
    let a_shape = [Some(&pir_acc), Some(&pir_name)];
    assert_eq!(listed_all(&a_shape, "PSIBLAST").unwrap(), [0, 1]);
    assert!(refuse(&a_shape, vec![(false, vec![0, 1], vec![])]).is_ok());
    assert!(refuse(&a_shape, vec![(false, vec![0], vec![])]).is_ok());
    assert!(refuse(&a_shape, vec![(false, vec![1], vec![])]).is_err());
    // x.ps.i1.B.pm (`pir||ABCD` first, `archive_listed` lists `pir|ABCD|` as it): refused where
    // `pir|ABCD|` is loaded; not where `pir||ABCD` alone is, which it finds before it.
    let b_shape = [Some(&pir_name), Some(&pir_acc)];
    assert_eq!(listed_all(&b_shape, "PSIBLAST").unwrap(), [0, 0]);
    assert!(refuse(&b_shape, vec![(false, vec![0, 1], vec![])]).is_err());
    assert!(refuse(&b_shape, vec![(false, vec![1], vec![])]).is_err());
    assert!(refuse(&b_shape, vec![(false, vec![0], vec![])]).is_ok());
    // A prefetch that reads nothing (no hits) and a batch that reads one by one, whose archive
    // reads nothing, leave the archive's own lookups.
    for pir in [a_shape, b_shape] {
        assert!(refuse(&pir, vec![(false, vec![], vec![]), (true, vec![], vec![])]).is_ok());
    }
    // The run's earlier calls' loads stay loaded (`earlier`), whatever this call's batches.
    let mut loaded_gb = RecordHits::default();
    loaded_gb.add([2]);
    assert!(refuse_after(&family, &mut loaded_gb, vec![(true, vec![], vec![])]).is_err());
    let mut loaded_emb = RecordHits::default();
    loaded_emb.add([0]);
    assert!(refuse_after(&family, &mut loaded_emb, vec![(true, vec![], vec![])]).is_ok());
    let mut loaded_name = RecordHits::default();
    loaded_name.add([1]);
    assert!(refuse_after(&a_shape, &mut loaded_name, vec![(true, vec![], vec![])]).is_err());
    // A call of no batch writes no archive (blastn's call of the epilog).
    assert!(refuse_after(&a_shape, &mut loaded_name, vec![]).is_ok());
    // Records that the run's earlier calls loaded where none of them wrote the archive are
    // checked at the call's first archive (probe x.ps.i1.UV.A.pm, NCBI's bytes).
    let mut loaded_acc = RecordHits::default();
    loaded_acc.add([0]);
    assert!(refuse_after(&a_shape, &mut loaded_acc, vec![(false, vec![1], vec![])]).is_ok());
    let mut loaded_name = RecordHits::default();
    loaded_name.add([0]);
    assert!(refuse_after(&b_shape, &mut loaded_name, vec![(false, vec![1], vec![])]).is_err());
    // psiblast with `-num_iterations` other than 1 runs each query, and each round, as its own
    // call: the run's first archive, an earlier call's, fixed each record's listing, so a later
    // call's loads are not checked (line DBID s7dl review 4, S1: v.ps.i2.0w.B.pm, the first query
    // without hits, NCBI's bytes up to exit 3, `pir||ABCD` listed for both in both archives; and
    // x.ps.i2.B.p0, round 2 after round 1's reads), but its PSSM's reads are. A call of no batch
    // writes no archive, nor one refused.
    let mut run = RecordHits::default();
    assert!(refuse_after(&b_shape, &mut run, vec![]).is_ok());
    assert!(refuse_after(&b_shape, &mut run, vec![(false, vec![1], vec![])]).is_err());
    assert!(refuse_after(&b_shape, &mut run, vec![(false, vec![], vec![])]).is_ok());
    assert!(refuse_after(&b_shape, &mut run, vec![(false, vec![0, 1], vec![])]).is_ok());
    run.add([0, 1]);
    assert!(refuse_after(&b_shape, &mut run, vec![(true, vec![0, 1], vec![])]).is_ok());
    let error = refuse_after(&b_shape, &mut run, vec![(true, vec![], vec![1])])
        .unwrap_err()
        .to_string();
    assert!(
        error.contains(PSSM_AFTER_ARCHIVE) && !error.contains(PREFETCH_BEFORE_ARCHIVE),
        "{error}"
    );
    // The same two queries as two batches of one call: each batch's archive follows the loads of
    // the batches before it and its own, not those of the later batches (line DBID s7dl fix 5,
    // D2: x.ps.i1.VU.A.pm, where NCBI lists `pir||ABCD` for both in both archives, was written
    // with each as itself).
    assert!(refuse(
        &a_shape,
        vec![(false, vec![0], vec![]), (false, vec![1], vec![])]
    )
    .is_ok());
    let error = refuse(
        &a_shape,
        vec![(false, vec![1], vec![]), (false, vec![0], vec![])],
    )
    .unwrap_err()
    .to_string();
    assert!(
        error.contains(PREFETCH_BEFORE_ARCHIVE)
            && error.contains("pir|ABCD|")
            && error.contains("pir||ABCD"),
        "{error}"
    );
    // A PSSM's reads, made after the run's first archive, which fixed each record's listing,
    // change no later batch's archive (line DBID s7dl review 3, B1: z.ps.sp.VU.A.p0, p1 and pd,
    // `pir||ABCD`'s PSSM read before the second query's archive, NCBI's bytes).
    assert!(refuse(&a_shape, vec![(true, vec![], vec![1])]).is_ok());
    assert!(refuse(
        &a_shape,
        vec![(true, vec![], vec![1]), (true, vec![], vec![])]
    )
    .is_ok());
    assert!(refuse(
        &a_shape,
        vec![(true, vec![], vec![1]), (true, vec![], vec![0])]
    )
    .is_ok());
    // A later batch's prefetch, after the run's first archive fixed each record's listing, looks
    // the records up as that archive did: not checked (line DBID item VUB, x.ps.i1.VU.B.pm, NCBI's
    // bytes: `pir||ABCD` loaded first, then `pir|ABCD|`, listed as `pir||ABCD` in both archives;
    // also with a batch between them, and where the first loads nothing).
    assert!(refuse(
        &b_shape,
        vec![(false, vec![0], vec![]), (false, vec![1], vec![])]
    )
    .is_ok());
    assert!(refuse(
        &b_shape,
        vec![
            (false, vec![0], vec![]),
            (true, vec![], vec![]),
            (false, vec![1], vec![]),
        ],
    )
    .is_ok());
    assert!(refuse(
        &family,
        vec![(false, vec![1], vec![]), (false, vec![0], vec![])]
    )
    .is_ok());
    assert!(refuse(
        &a_shape,
        vec![(false, vec![], vec![]), (false, vec![1], vec![])]
    )
    .is_ok());
    // Its PSSM (`-save_pssm_after_last_round`) reads the records that it includes, which its
    // prefetch loaded: refused where the archive lists one as another (z.ps.sp.VU.B.pm, whose
    // second PSSM takes the letters of `pir||ABCD` for `pir|ABCD|`); not where each is listed as
    // itself (z.ps.sp.UV.A.pm, NCBI's bytes).
    let error = refuse(
        &b_shape,
        vec![(false, vec![0], vec![0]), (false, vec![1], vec![1])],
    )
    .unwrap_err()
    .to_string();
    assert!(
        error.contains(PSSM_AFTER_ARCHIVE) && !error.contains(PREFETCH_BEFORE_ARCHIVE),
        "{error}"
    );
    assert!(refuse(
        &a_shape,
        vec![(false, vec![1], vec![1]), (false, vec![0], vec![0])]
    )
    .is_err());
    assert!(refuse(
        &a_shape,
        vec![(false, vec![0], vec![0]), (false, vec![1], vec![1])]
    )
    .is_ok());
    // Versions (probe vmpspf, `R/ad77/s7dl/p2/`: `gb|LOCUSV.2|`, `gb|LOCUSV|`, `gb|LOCUSV.3|`,
    // all with hits): the archive lists the record without a version as `gb|LOCUSV.2|` at the
    // default prefetch, as itself after psiblast's prefetch.
    let (v2, unversioned, v3) = (
        believed(vec![gb("LOCUSV", 2)]),
        believed(vec![gb_unversioned("LOCUSV")]),
        believed(vec![gb("LOCUSV", 3)]),
    );
    let versions = [Some(&v2), Some(&unversioned), Some(&v3)];
    assert_eq!(listed_all(&versions, "PSIBLAST").unwrap(), [0, 0, 2]);
    assert!(refuse(&versions, vec![(true, vec![], vec![])]).is_ok());
    assert!(refuse(&versions, vec![(false, vec![0, 1, 2], vec![])]).is_err());
    assert!(refuse(&versions, vec![(false, vec![0, 2], vec![])]).is_err());
    assert!(refuse(&versions, vec![(false, vec![0], vec![])]).is_ok());
    // Records that find nothing: nothing refused.
    let apart = [Some(&emb_y), Some(&middle), None];
    assert!(refuse(
        &apart,
        vec![(false, vec![0, 1], vec![]), (true, vec![], vec![2, 0])]
    )
    .is_ok());
}

/// blast_formatter's subjects of hits (`ParsedSubject::in_hit`) join where their hits are one,
/// whatever their ids: an archive's Seq-aligns of `gb|LOCUSV.2|`, `gb|LOCUSV|` (found as the
/// Bioseq of `gb|LOCUSV.3|`), `gb|LOCUSV.3|`, `gb|LOCUSV.1|` are two hits for NCBI BLAST+ 2.17.0
/// (blastdb-ids-20261021/R/ad70/a11/i2/probe sv.sh bf_s_v4_f0), the first three matching in turn.
#[test]
fn subjects_of_formatter_hits_join_by_their_hits() {
    let (v2, v3, v1) = (
        record_subject(">gb|LOCUSV.2| second", true),
        record_subject(">gb|LOCUSV.3| third", true),
        record_subject(">gb|LOCUSV.1| first", true),
    );
    // Their ids do not match: two -subject records of two versions are two hits.
    assert!(!joins_in_hit(&v2, &v3));
    assert!(joins_in_hit(&v2.in_hit(0), &v3.in_hit(0)));
    assert!(!joins_in_hit(&v3.in_hit(0), &v1.in_hit(1)));
    // Untagged, the ids decide.
    let unversioned = record_subject(">gb|LOCUSV| none", true);
    assert!(joins_in_hit(&v2, &unversioned));
    assert!(!joins_in_hit(&v2.in_hit(0), &unversioned.in_hit(1)));
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:213-260
#[test]
fn another_subject_in_a_formatter_hit_has_its_own_row() {
    // One database sequence found by the ids of two of its definition lines: two Bioseqs of
    // NCBI's scope, though the definition lines are the same (blast_formatter row
    // `sh1_ids_one_hs2_3`). Searches' copies of one record (no hit) stay one Bioseq.
    let copy = || ParsedSubject::new(one_defline(vec![gb("AAA00001", 1)])).unwrap();
    let own = |a: ParsedSubject, b: ParsedSubject| {
        rank_own_bioseq_in_hit(&[a, b].map(|s| Some(std::sync::Arc::new(s))), 0, 1)
    };
    assert!(own(copy().in_hit(0), copy().in_hit(0)));
    assert!(!own(copy(), copy()));
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:490-497
// Line DBID s7dl review 5, B1 (probes x.dl.i2.B.pm and x.dl.i2.C.pm,
// `blastdb-ids-20261021/R/ad80/s7dlrv5/work/p/`, NCBI BLAST+ 2.17.0 at
// `PRE_FETCH_SEQS_LIMIT=2147483647`: round 1's archive lists `pir|ABCD|` as itself): deltablast's
// round 1 prefetches all of the batch's results, each a call of LOSAT's, before the batch's one
// archive. A result's call before the batch's last (`archive_written` false) checks no load and
// fixes no listing; the last call checks the loads of all of them, by the run's records, and
// names the batch's prefetch whichever result loaded the record (line DBID s7dl review 6, S1,
// cells i0.p2.B.pm.f11 and i0.pUV.B.pm.f11 of `blastdb-ids-20261021/R/ad84/s7dlrv6/`: NCBI's one
// prefetch of the batch loads both records; LOSAT had named an earlier query batch's reads).
#[test]
fn a_delta_batchs_archive_follows_the_loads_of_all_of_its_results() {
    let pir_acc = believed(vec![ParsedSeqId::Pir(crate::seqid::model::TextseqId {
        accession: Some(b"ABCD".to_vec()),
        ..Default::default()
    })]);
    let pir_name = believed(vec![name_alone(ParsedSeqId::Pir, "ABCD")]);
    // s_pB.fa: `pir||ABCD`, then `pir|ABCD|`, which `archive_listed` lists as `pir||ABCD`.
    let b_shape = [Some(&pir_name), Some(&pir_acc)];
    assert_eq!(listed_all(&b_shape, "DELTABLAST").unwrap(), [0, 0]);
    // A result's call that prefetches `loads`, then holds them as `prefetch_call` does.
    let call = |run: &mut RecordHits, archive_written: bool, loads: Vec<usize>| {
        let checked = refuse_weak_reads(
            &b_shape,
            Some(RecordLookups::Archive),
            &archive_listed(&b_shape),
            archive_written,
            run,
            [(
                false,
                Ok(SeqAlignReads::of_report(loads.clone())),
                Vec::<usize>::new(),
            )],
            "DELTABLAST",
        )
        .map_err(|error| error.to_string());
        run.add(loads);
        checked
    };
    // The first result loads `pir||ABCD`, the last `pir|ABCD|`, which NCBI lists as itself.
    let mut run = RecordHits::default();
    assert!(call(&mut run, false, vec![0]).is_ok());
    assert!(!run.archived, "the batch's archive is not written yet");
    let error = call(&mut run, true, vec![1]).unwrap_err();
    assert!(error.contains(PREFETCH_BEFORE_ARCHIVE), "{error}");
    // The other way round: the earlier result loaded `pir|ABCD|`, which the refusal names, by the
    // batch's prefetch too.
    let mut run = RecordHits::default();
    assert!(call(&mut run, false, vec![1]).is_ok());
    let error = call(&mut run, true, vec![0]).unwrap_err();
    assert!(error.contains(PREFETCH_BEFORE_ARCHIVE), "{error}");
    // `pir||ABCD` alone loaded: as `archive_listed` lists them (`pir|ABCD|` finds `pir||ABCD`
    // before it).
    let mut run = RecordHits::default();
    assert!(call(&mut run, false, vec![]).is_ok());
    assert!(call(&mut run, true, vec![0]).is_ok());
    assert!(run.archived, "the batch's archive fixes the run's listing");
    // A later batch's results follow that listing: their loads are not checked.
    assert!(call(&mut run, false, vec![1]).is_ok());
    assert!(call(&mut run, true, vec![1]).is_ok());
}

// Line RG-F3 item WKF, probes X1L, X2L, X3L (NCBI BLAST+ 2.17.0, 2026-12-06): 202 distinct subject
// ids, sorted, are looked up in pieces of 100 and 102; at most 200 are one piece.
#[test]
fn the_prefetch_pieces_follow_the_sorted_ids_of_more_than_200() {
    let text_id = |text: &str| {
        crate::seqid::parse::seq_id_from_text(
            text.as_bytes(),
            crate::seqid::accguide::parse_flags::ANY_RAW,
            &mut |_| {},
        )
        .expect("a Seq-id")
    };
    // X1L's ids in the archive's order (the database's rows: AB12 first), with repeats.
    let mut ids = vec![text_id("pir|AB12|"), text_id("pir|AA11|")];
    ids.extend((2000..2200).map(|n| text_id(&format!("pir|AA{n}|"))));
    ids.push(text_id("pir|AA2150|"));
    let refs: Vec<&ParsedSeqId> = ids.iter().collect();
    let pieces = pass_pieces(&refs).expect("every id has a handle that LOSAT knows");
    // Sorted: AA11, AA2000..AA2098 | AA2099..AA2199, AB12.
    assert_eq!(pieces[1], 0, "pir|AA11| sorts first");
    assert_eq!(pieces[0], 1, "pir|AB12| sorts last");
    assert_eq!(pieces[2 + 98], 0, "pir|AA2098| ends piece 1");
    assert_eq!(pieces[2 + 99], 1, "pir|AA2099| starts piece 2");
    assert_eq!(
        pieces[202],
        pieces[2 + 150],
        "a repeat takes its handle's piece"
    );
    assert_eq!(pieces.iter().filter(|&&piece| piece == 0).count(), 100);
    // At most 200 distinct handles: one piece, however many repeats.
    let few: Vec<&ParsedSeqId> = refs[..200].iter().chain(&refs[150..180]).copied().collect();
    assert!(pass_pieces(&few)
        .expect("known")
        .iter()
        .all(|&piece| piece == 0));
    // 251 distinct: 100, 100, 51.
    let mut many: Vec<ParsedSeqId> = (1000..1251)
        .map(|n| text_id(&format!("pir|AC{n}|")))
        .collect();
    many.reverse();
    let refs: Vec<&ParsedSeqId> = many.iter().collect();
    let pieces = pass_pieces(&refs).expect("known");
    assert_eq!(pieces[250], 0, "pir|AC1000|");
    assert_eq!(pieces[150], 1, "pir|AC1100|");
    assert_eq!(pieces[50], 2, "pir|AC1200|");
    assert_eq!(pieces[0], 2, "pir|AC1250|");
}

// Line RG item X7-2h, lead answer L14: each format's own throw answer, equal answers kept once
// at their first format; one answer (a call of one format, or of formats that answer alike, or
// with no format) is every format's.
#[test]
fn a_calls_answers_are_its_formats_own_in_the_order_of_their_first_format() {
    use crate::blastinput::app::Program;
    let answer = |outfmt: &str| {
        FormatAnswer::from(FormatThrow::of_outfmt(
            outfmt,
            Program::Blastp,
            RequestKind::Blastp,
            false,
        ))
    };
    let (table, pairwise, json) = (answer("6"), answer("0"), answer("15"));
    assert!(table != pairwise && table != json && pairwise != json);
    // [6, 0, 7, 15, 0]: outfmt 7's default answer is outfmt 6's.
    let answers = FormatAnswers::of_formats([table, pairwise, answer("7"), json, answer("0")]);
    assert_eq!(answers.answers(), [table, pairwise, json]);
    assert_eq!(answers.run_throw(), table.throw);
    let of_format: Vec<usize> = (0..5).map(|format| answers.answer_of(format)).collect();
    assert_eq!(of_format, [0, 1, 0, 2, 1]);
    // [0, 6]: the first format's answer comes first.
    assert_eq!(
        FormatAnswers::of_formats([pairwise, table]).answers(),
        [pairwise, table]
    );
    // One answer: every format's, whatever its position.
    for one in [
        FormatAnswers::of_formats([table, answer("7"), table]),
        FormatAnswers::one(table.throw),
    ] {
        assert_eq!(one.answers(), [table]);
        assert!((0..8).all(|format| one.answer_of(format) == FormatAnswers::FIRST));
    }
    assert_eq!(
        FormatAnswers::of_formats(std::iter::empty()),
        FormatAnswers::one(FormatThrow::Unread)
    );
    // Formats of one throw whose batches prefetch apart (lead decision L19 (1)): two answers; a
    // later format of the first's batches shares the first.
    let other = FormatAnswer {
        by_other: true,
        ..table
    };
    let answers = FormatAnswers::of_formats([table, other, table, other]);
    assert_eq!(answers.answers(), [table, other]);
    let of_format: Vec<usize> = (0..4).map(|format| answers.answer_of(format)).collect();
    assert_eq!(of_format, [0, 1, 0, 1]);
}

// Line RG item X7-2h, lead answer L14: an answer's record set is put in the places before its
// formats are written, the set entered before taken back first; answers with equal lists share
// one set, and a call of one set enters it once.
#[test]
fn a_record_set_takes_back_what_the_set_before_put() {
    let places = || vec!['a', 'b', 'c', 'd'];
    // Answers 0 and 2 have equal lists; place 9 is none of the places.
    let mut sets = RecordSets::of_answers([
        vec![(0, 'x'), (2, 'y')],
        vec![(1, 'z'), (2, 'w'), (9, 'q')],
        vec![(0, 'x'), (2, 'y')],
    ]);
    assert_eq!(sets.sets(), 2);
    let mut now = places();
    sets.enter(0, &mut now[..]);
    assert_eq!(now, ['x', 'b', 'y', 'd']);
    sets.enter(1, &mut now[..]);
    assert_eq!(now, ['a', 'z', 'w', 'd']);
    sets.enter(2, &mut now[..]);
    assert_eq!(now, ['x', 'b', 'y', 'd']);
    sets.enter(0, &mut now[..]);
    assert_eq!(now, ['x', 'b', 'y', 'd']);
    sets.enter(1, &mut now[..]);
    assert_eq!(now, ['a', 'z', 'w', 'd']);
    // A place that one set names twice is taken back to what it held before the set.
    let mut twice = RecordSets::of_answers([vec![(1, 'x'), (1, 'y')], vec![(3, 'z')]]);
    let mut now = places();
    twice.enter(0, &mut now[..]);
    assert_eq!(now, ['a', 'y', 'c', 'd']);
    twice.enter(1, &mut now[..]);
    assert_eq!(now, ['a', 'b', 'c', 'z']);
    // One set: entered once, as the call's one walk puts its records today.
    let mut one = RecordSets::of_answers([vec![(1, 'x')]]);
    let mut now = places();
    one.enter(FormatAnswers::FIRST, &mut now[..]);
    one.enter(FormatAnswers::FIRST, &mut now[..]);
    assert_eq!(now, ['a', 'x', 'c', 'd']);
    assert!(one.kept.is_empty());
}

/// `under_hit_lists`: blast_formatter's lists take the place of the database's positive list, in
/// a report that splits an ungapped Seq-align too (`every_line` is the searches'), and the
/// organism report's lines are those of the heading's list; a string that NCBI cannot convert to
/// a GI does not read.
#[test]
fn a_hits_lists_take_the_place_of_the_positive_list() {
    let subject = titled(vec![
        (vec![gb("A00001", 1)], Some("a")),
        (vec![gb("A00002", 1)], Some("b")),
    ]);
    let mut listed = subject.clone();
    listed.use_this_seqid = vec![b"seqid:A00001.1".to_vec()];
    let lines = |subject: &ParsedSubject| {
        let heading = subject.heading(true, true, None).unwrap().unwrap();
        let organism = subject.tax_deflines(true);
        let labels: Vec<Vec<u8>> = organism.into_iter().map(|line| line.label).collect();
        (text(&heading).to_owned(), labels)
    };
    let both = ">A00001.1 a\n A00002.1 b\n";
    assert_eq!(lines(&listed).0, both);
    let second = listed.under_hit_lists(&[&b"seqid:A00002.1"[..]], &[]);
    assert_eq!(
        lines(&second),
        (">A00002.1 b\n".to_owned(), vec![b"A00002".to_vec()])
    );
    let none = listed.under_hit_lists::<&[u8]>(&[], &[]);
    assert_eq!(
        lines(&none),
        (
            both.to_owned(),
            vec![b"A00001".to_vec(), b"A00002".to_vec()]
        )
    );
    assert!(subject.list_reads(&[b"seqid:X"]));
    assert!(!subject.list_reads(&[&b"gi:x"[..]]));
    // The organism report's walk ends at the line where a string does not convert.
    let first = subject.under_hit_lists(&[&b"seqid:A00001.1"[..], &b"gi:x"[..]], &[]);
    let walk = first.tax_deflines(true);
    assert_eq!(walk.len(), 2);
    assert_eq!(walk[0].label, b"A00001");
    assert_eq!(
        walk[1],
        crate::report::tax_report::TaxDefline::list_throws()
    );
}

/// Two `-subject` records of a program that shows every hit as its own sequence are never one hit,
/// though their ids match (`own_records`); NCBI's join of the same records stays without the mark.
#[test]
fn own_records_of_matching_ids_are_two_hits() {
    let id = |text: &str| {
        crate::seqid::parse::parse_ids(text.as_bytes(), 0, &mut |_| {}).unwrap()[0]
            .clone()
            .unwrap()
    };
    let (one, two) = (
        believed(vec![id("pdb|1ABC|A")]),
        believed(vec![id("pdb|1ABC|")]),
    );
    let parsed = || {
        parsed_records(
            [(Some(&one), &b"one"[..]), (Some(&two), &b"two"[..])].into_iter(),
            false,
        )
    };
    let of = |records: &[Option<std::sync::Arc<ParsedSubject>>]| {
        let (a, b) = (
            records[0].as_deref().unwrap(),
            records[1].as_deref().unwrap(),
        );
        [
            joins_in_hit(a, b),
            rejoins_in_hit(a, b),
            joined_in_tax_report(a, b),
        ]
    };
    assert_eq!(of(&parsed()), [true; 3]);
    let own = own_records(parsed());
    assert_eq!(of(&own), [false; 3]);
    assert!(joins_in_hit(
        own[0].as_deref().unwrap(),
        own[0].as_deref().unwrap()
    ));
}

/// The ids that the tabular formats show for a subject Bioseq of a search strategy (NCBI BLAST+
/// 2.17.0, probe STRATID of line WPUB, 2027-01-02, `-outfmt "6 sseqid sacc sallseqid"` of imports
/// without `-parse_deflines`): a local id gives way to the title's first word (`s_ReplaceLocalId`),
/// also beside other ids, and stays without a title; no other id does. With `-parse_deflines`
/// every id stays.
#[test]
fn a_strategy_subjects_local_id_is_its_titles_first_word_in_the_tables() {
    let shown = |ids: &str, title: &[u8], titled: bool| {
        let ids = crate::seqid::parse::parse_ids(ids.as_bytes(), 0, &mut |_| {})
            .unwrap()
            .into_iter()
            .map(Option::unwrap)
            .collect();
        let mut ids = believed(ids);
        ids.titled = titled;
        let subject = ParsedSubject::of_record(&ids, title);
        let [id, accession, _] = subject.tabular_ids(true).unwrap().unwrap();
        let all = subject.all_tabular_ids(true).unwrap();
        assert!(!all.failed);
        let text = |bytes: &[u8]| String::from_utf8(bytes.to_vec()).unwrap();
        [
            text(&id),
            text(&accession),
            all.ids.iter().map(|ids| text(&ids.id)).collect(),
        ]
    };
    assert_eq!(shown("lcl|x", b"my title", false), ["x"; 3]);
    assert_eq!(shown("lcl|x", b"my title", true), ["my"; 3]);
    assert_eq!(shown("lcl|x", b"", true), ["x"; 3]);
    for titled in [false, true] {
        assert_eq!(
            shown("gb|AB000001.1|", b"my title", titled),
            ["gb|AB000001.1|", "AB000001", "gb|AB000001.1|"],
            "{titled}"
        );
    }
}
