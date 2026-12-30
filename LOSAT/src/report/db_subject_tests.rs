use super::*;
use crate::report::archive::options::RequestKind;
use crate::seqdb::{SeqDb, SeqType};
use crate::seqid::model::ObjectId;
use crate::seqid::model::{Dbtag, PdbSeqId};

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

// NCBI BLAST+ 2.17.0 `blastn -db kcn -query qnn_<kind>_{1,2}.fna -outfmt 17 -parse_deflines`
// (line RG item X7-2b, probe `x72b/w18`, 2026-12-01, with and without `PRE_FETCH_SEQS_LIMIT=0`):
// a database sequence whose Bioseq the scope finds as the query is named in QNAME by
// `GetAccVer` of its Seq-align id: the id itself where it is an accession with a version
// (`gb|KCW91005.1|KCNAMEE`, found by the query `gb||KCNAMEE`: `KCW91005.1`, not the query's
// `KCNAMEE`), else the found query's ids (`gb|KCW91004|` found by `gb|KCW91004.1|`:
// `KCW91004.1`; `gb||KCNAMEF` by `gb|KCW91006.1|KCNAMEF`: `KCW91006.1`; `pir|KCPIR7|` by
// `pir||KCPIR7`: `KCPIR7`), else the Seq-align id (a generated `lcl|Query_1`: decision
// XT-X7-2b-10).
#[test]
fn sam_names_a_found_subject_by_its_accession_else_by_the_found_query_ids() {
    let name = |db: &str, query: &str| {
        let (subject, found) = (record_subject(db, false), record_subject(query, false));
        let mut name = Vec::new();
        crate::report::seqid::SeqId::Db(subject.sam_id_found_as(&found)).sam_name(&mut name);
        String::from_utf8(name).unwrap()
    };
    assert_eq!(
        name(">gb|KCW91005.1|KCNAMEE s", ">gb||KCNAMEE q"),
        "KCW91005.1"
    );
    assert_eq!(name(">gb|KCW91004| s", ">gb|KCW91004.1| q"), "KCW91004.1");
    assert_eq!(
        name(">gb||KCNAMEF s", ">gb|KCW91006.1|KCNAMEF q"),
        "KCW91006.1"
    );
    assert_eq!(name(">pir|KCPIR7| s", ">pir||KCPIR7 q"), "KCPIR7");
    assert_eq!(name(">lcl|kco1 s", ">lcl|kco1 q"), "kco1");
    assert_eq!(name(">lcl|Query_1 s", ">lcl|Query_1 q"), "Query_1");
    // The found query's own SAM id is not what NCBI writes where the Seq-align id differs.
    let mut own = Vec::new();
    crate::report::seqid::SeqId::Db(record_subject(">gb||KCNAMEE q", false).sam_id())
        .sam_name(&mut own);
    assert_eq!(own, b"KCNAMEE");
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
// the scope does not find the id: the hit has no row in the query-anchored formats (outfmt 1 to
// 4), and its record is that of an empty handle, with the length of the lookup's own sequence.
// With the two lines in the other order the hit is the record's, by the line of the id.
#[test]
fn a_hit_whose_load_gives_no_bioseq_has_no_anchored_row() {
    let holder = DbSequence::of_unrestricted(1);
    let subject = fasta_lines(&[&["gb|JHT00001.2|"]]).in_database(DbSequence::of_unrestricted(0));
    let load = |named: &[&[&str]]| {
        let earlier = fasta_lines(named).in_database(holder);
        let mut walk = ScopeWalk::new(recorded(0, &[&earlier], Some(1), false), Some(false));
        walk.enter(Some(1));
        match walk.load(&subject) {
            HitLoad::Shown(shown) => shown,
            load => panic!("{load:?}"),
        }
    };
    let empty = load(&[&["gb|JHU00005.1|"], &["gb|JHT00001|"], &["gb|JHT00001.2|"]]);
    assert!(empty.no_bioseq());
    assert_eq!(empty.written(), Some((holder, NO_BIOSEQ as usize)));
    assert_eq!(AnchoredRow::of_shown(empty, &subject), None);
    let found = load(&[&["gb|JHU00005.1|"], &["gb|JHT00001.2|"], &["gb|JHT00001|"]]);
    assert!(!found.no_bioseq());
    assert_eq!(
        AnchoredRow::of_shown(found, &subject),
        Some(AnchoredRow::Shown(Some((holder, 1))))
    );
    // The same for the subject's own sequence, and however the load came to the holder.
    for sequence in [0, 1].map(DbSequence::of_unrestricted) {
        for by in [ShownBy::Holder, ShownBy::Weak, ShownBy::Order] {
            let shown = ShownInstead::new(Some(sequence), by, NO_BIOSEQ);
            assert_eq!(AnchoredRow::of_shown(shown, &subject), None);
        }
    }
    assert!(!subject.empty_handle());
    let record = subject.emptied_by(holder, 155);
    assert!(record.empty_handle());
    assert_eq!(record.empty_handle_cause(), registered_cause(holder));
    assert_eq!(record.read_length(71), 155);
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
                rel: [None, None, None, None, Some(Date::Str(bytes("d")))][member(0..1, 5)].clone(),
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
    assert_eq!(read.pssm_read(), Ok(()));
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

// Line DBID pfoff-1 (DECISIONS 62; review 1, H1 and M1): the one answer of what the XML2 and
// JSON reports load (`HitLoads`): in a report read one by one, the `Hit`s before the first
// whose lookup throws load their subjects, that one throws, and those after it load nothing
// (NCBI's report function ends the report there); a subject is loaded where some report
// loads it; a report whose batch prefetches loads every subject; a run that writes another
// format loads every subject (which refuses the throw). The refusals take that answer.
#[test]
fn the_hits_after_one_whose_lookup_throws_load_nothing() {
    let throws = || {
        Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        )))
    };
    let plain = |accession: &str| ParsedSubject::new(one_defline(vec![gb(accession, 1)])).unwrap();
    // 0 and 4 throw; 2 and 3 are copies of one record (one `Hit`); 1, 5 and 6 are found.
    let copy = plain("AAA00003");
    let parsed: Vec<Option<ParsedSubject>> = vec![
        Some(plain("AAA00001").found_instead(throws())),
        Some(plain("AAA00002")),
        Some(copy.clone()),
        Some(copy),
        Some(plain("AAA00005").found_instead(throws())),
        Some(plain("AAA00006")),
        None,
    ];
    assert!(joins_as_copy(
        parsed[2].as_ref().unwrap(),
        parsed[3].as_ref().unwrap()
    ));
    let subject = |key: usize| parsed[key].as_ref();
    let none = |_: usize, _: usize| 0;
    let loads = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::EndsReport)),
        [
            // Read one by one: 1 loads, 0 throws, the copies 2 and 3, 4 and 6 load nothing.
            (
                true,
                vec![Some(1), None, Some(0), Some(2), Some(3), Some(4), Some(6)],
            ),
            // 6 loads in a later report; 5 only in a batch that prefetches.
            (true, vec![Some(6)]),
            (false, vec![Some(5)]),
        ],
        subject,
        none,
    );
    assert_eq!(loads.load(1), HitLoad::Loaded);
    assert_eq!(loads.load(0), HitLoad::Throws);
    assert_eq!(
        loads
            .thrown(0)
            .map(crate::ncbi_exception::NcbiException::get_msg),
        Some(b"DB contains no accession info.".as_slice())
    );
    for unread in [2, 3, 4] {
        assert_eq!(loads.load(unread), HitLoad::Unread, "{unread}");
        assert!(loads.thrown(unread).is_none());
    }
    assert!(loads.loaded(5) && loads.loaded(6));
    // A key the reports never show reads as loaded; renamed keys keep their answers.
    assert!(loads.loaded(7));
    let renamed = loads.renamed(|key| (key != 1).then_some(key + 10));
    assert_eq!(renamed.load(10), HitLoad::Throws);
    assert_eq!(renamed.load(14), HitLoad::Unread);
    assert_eq!(renamed.load(0), HitLoad::Loaded);
    // A report whose batch prefetches, and a run that writes another format, load every
    // subject.
    for (after, one_by_one) in [
        (Some(RunThrow::every_row(AfterThrow::EndsReport)), false),
        (None, true),
    ] {
        let every = HitLoads::of(
            crate::report::db_subject::LoadsBefore::none(),
            after,
            [(one_by_one, vec![Some(0), Some(1)])],
            subject,
            none,
        );
        assert!(every.loaded(0) && every.loaded(1));
    }
    // The refusals take the answer: a `Hit` that throws is not refused for what the lookup
    // finds, a subject that no report loads not at all, every other one as before (a lookup
    // that fails on a file too).
    let thrown = subject(0).unwrap();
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
    // (`ScopeWalk::load`).
    let holder = sequence(vec![gb("AAA00009", 1)], 5);
    let weak = sequence(vec![gb_unversioned("AAA00009")], 8).found_instead(throws());
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.load(&weak), HitLoad::Throws);
    assert_eq!(walk.load(&holder), HitLoad::Loaded);
    let load = walk.load(&weak);
    assert_eq!(load, shown_at(5, ShownBy::Weak, 0));
    let error = weak.fetched(false, load).unwrap_err();
    assert!(
        error.contains("which can match an id of database sequence 5 weakly"),
        "{error}"
    );
}

// Line DBID pfoff-2 (DECISIONS 62 (12), probe `R/pfoff/p2`): what the tables load after a
// subject whose lookup throws (`AfterThrow`, `FormatThrow`): a table of a field of the subject
// block writes each row and goes on, every throwing subject throws and every other loads; a
// table that reads the subject after that block (`slen`, the letters) and outfmt 13 and 14
// end the run, so nothing after the first throw loads, in that report or a later one; a
// table of other fields reads nothing; the run's answer is its formats' (`FormatThrow::and`).
#[test]
fn the_formats_say_what_loads_after_a_throw() {
    use crate::blastinput::app::Program;
    let throws = || {
        Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        )))
    };
    let plain = |accession: &str| ParsedSubject::new(one_defline(vec![gb(accession, 1)])).unwrap();
    // 1 and 3 throw; 0, 2 and 4 are found.
    let parsed: Vec<ParsedSubject> = vec![
        plain("AAA00001"),
        plain("AAA00002").found_instead(throws()),
        plain("AAA00003"),
        plain("AAA00004").found_instead(throws()),
        plain("AAA00005"),
    ];
    let subject = |key: usize| parsed.get(key);
    let reports = || {
        [
            (true, vec![Some(0), Some(1), Some(2)]),
            (true, vec![Some(3), Some(4)]),
        ]
    };
    let every = |after| Some(RunThrow::every_row(after));
    let none = |_: usize, _: usize| 0;
    let rows = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        every(AfterThrow::WritesRow),
        reports(),
        subject,
        none,
    );
    assert!(rows.loaded(0) && rows.loaded(2) && rows.loaded(4));
    assert_eq!(rows.load(1), HitLoad::Throws);
    assert_eq!(rows.load(3), HitLoad::Throws);
    assert!(rows.any_throws());
    let run = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        every(AfterThrow::EndsRun),
        reports(),
        subject,
        none,
    );
    assert!(run.loaded(0));
    assert_eq!(run.load(1), HitLoad::Throws);
    // The run ended at 1: the next report reads nothing (3 does not throw).
    for unread in [2, 3, 4] {
        assert_eq!(run.load(unread), HitLoad::Unread, "{unread}");
    }
    let report = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        every(AfterThrow::EndsReport),
        reports(),
        subject,
        none,
    );
    assert_eq!(report.load(2), HitLoad::Unread);
    assert_eq!(report.load(3), HitLoad::Throws);
    assert_eq!(report.load(4), HitLoad::Unread);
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
            xml_hits: false,
            joined_mixed: false,
        })
    );
    assert_eq!(of("6 qseqid evalue bitscore"), FormatThrow::Unread);
    // Outfmt 13 ends the run at a `Hit` whose subject throws, as a table of the subject block
    // does, but it is a BLAST JSON report: its `Hit` holds the joined subjects and its HSP loop
    // catches each one's own throw (`xml_hits`), as 15's does.
    assert_eq!(
        of("13"),
        FormatThrow::Writes(RunThrow {
            bioseq_after: AfterThrow::WritesHit,
            xml_hits: true,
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
    // The BLAST XML reports (outfmt 5, 13 to 16) group a `Hit`'s joined subjects and catch each
    // one's throw at its HSPs (`RunThrow::xml_hits`); outfmt 13 and 14 too, though their run
    // ends at a `Hit`'s throw as a table's does (`AfterThrow::EndsRun`).
    for (outfmt, xml) in [
        ("5", true),
        ("13", true),
        ("14", true),
        ("15", true),
        ("16", true),
        ("6 qseqid slen", false),
        ("6", false),
        ("0", false),
    ] {
        assert_eq!(
            of(outfmt).run().map(|run| run.xml_hits),
            Some(xml),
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
    // Over several query batches, formats that read in different scopes refuse, whatever they
    // answer to a throw; not in one batch.
    let apart = FormatThrow::Refused(ThrowRefusal::Scopes);
    for outfmts in [&["5", "6"][..], &["5", "8"], &["0", "5"], &["5", "17"]] {
        let one = answer(outfmts);
        assert_eq!(one.over_batches(false, true), one, "{outfmts:?}");
        assert_eq!(one.over_batches(true, false), one, "{outfmts:?}");
        assert_eq!(one.over_batches(true, true), apart, "{outfmts:?}");
    }
    // Outfmt 5 loads after a throw what a table's rows load but its thrown `Hit`'s copies, which a
    // row of such a copy looks up itself; more than outfmt 13 to 16, which end there.
    // The call takes outfmt 5's scope, kept for the run, for both, and its `Hit`s, which hold the
    // joined subjects (`xml_hits`).
    let sacc_rows = RunThrow {
        first_row_ends: true,
        ..RunThrow::every_row(AfterThrow::WritesRow)
    };
    assert_eq!(
        after(&["5", "6"]),
        Some(RunThrow {
            keeps_scope: true,
            xml_hits: true,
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
    // Runs that stop at the same place: two that end at the same rows, two whose runs go on;
    // outfmt 13's HSPs catch the throw of a subject that joins an earlier subject's `Hit` and go
    // on, where the table's row of it ends the run (`joined_mixed`, line WQA D63-presort-join
    // checkpoint p22, Left 2).
    assert_eq!(
        after(&["13", "6 qseqid slen"]),
        Some(RunThrow {
            bioseq_after: AfterThrow::WritesHit,
            xml_hits: true,
            joined_mixed: true,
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
            xml_hits: false,
            joined_mixed: false,
        })
    );
    assert_eq!(
        after(&["18", "5", "8"]),
        Some(RunThrow {
            keeps_scope: true,
            xml_hits: true,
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

// Line DBID pfoff-4 (DECISIONS 62 (15), probe `R/pfoff/p4`): BLAST XML (outfmt 5) looks each
// `Hit`'s subject up and goes on after a `Hit` whose lookup throws: every `Hit` that throws throws
// (its first subject; the copies of the record in it load nothing), every other `Hit` loads, in
// that report and the next; the run never ends there.
#[test]
fn each_hit_of_blast_xml_looks_its_own_subject_up() {
    let throws = || {
        Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        )))
    };
    let plain = |accession: &str| ParsedSubject::new(one_defline(vec![gb(accession, 1)])).unwrap();
    // 0 and its copy 1 throw (one `Hit`); 2 and 4 are found; 3 throws.
    let copy = plain("AAA00001").found_instead(throws());
    let parsed: Vec<ParsedSubject> = vec![
        copy.clone(),
        copy,
        plain("AAA00003"),
        plain("AAA00004").found_instead(throws()),
        plain("AAA00005"),
    ];
    assert!(joins_as_copy(&parsed[0], &parsed[1]));
    let subject = |key: usize| parsed.get(key);
    let none = |_: usize, _: usize| 0;
    let loads = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::WritesHit)),
        [
            (true, vec![Some(0), Some(1), None, Some(2), Some(3)]),
            (true, vec![Some(4)]),
        ],
        subject,
        none,
    );
    assert_eq!(loads.load(0), HitLoad::Throws);
    assert_eq!(loads.load(1), HitLoad::Unread);
    assert!(loads.loaded(2));
    assert_eq!(loads.load(3), HitLoad::Throws);
    assert!(loads.loaded(4));
    assert!(loads.reaches(0) && loads.reaches(1));
    assert_eq!(
        AfterThrow::WritesHit.alignment_end(0..2, |_| true, |_| false),
        None
    );
    assert!(!AfterThrow::WritesHit.is_pairwise());
    // With a table of a field of the subject block, each row looks its subject up: the copy 1
    // throws on its own.
    let rows = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        FormatThrow::Writes(RunThrow::every_row(AfterThrow::WritesHit)).and(FormatThrow::Writes(
            RunThrow::every_row(AfterThrow::WritesRow),
        )),
        [(true, vec![Some(0), Some(1), Some(2)])],
        subject,
        none,
    );
    assert_eq!(rows.load(1), HitLoad::Throws);
    // The refusals let both through.
    assert!(parsed[0].fetched(false, HitLoad::Throws).is_ok());
    assert!(parsed[1].fetched(false, HitLoad::Unread).is_ok());
}

// Line WQA D63-presort-join (checkpoint p5, open point (b); review r1 L2; probe p15, fix M1): a
// database sequence that joins the `Hit` of an earlier one whose Seq-align id matches its own, no
// copy of its record (`pdb|1ABC|` then `pdb|1ABC|A`), is looked up by its own id at its HSPs
// (NCBI blastxml_format.cpp:142-165, blastxml2_format.cpp:131-153, `HitLoads::load_joined`): in
// an XML report a lookup that throws there is caught by the HSP's own `catch` (its load throws,
// `HitLoad::Throws`, no refusal) and the report goes on; a copy of its record in the `Hit` looks
// the same Bioseq up and throws as it does. A table's row looks it up alone, as any other row,
// only where the row reads the subject (`SubjectFetch`), whether or not a row of the first's
// record reads that one: a table that reads the subject after its subject block (`nident`,
// `AfterThrow::EndsRun`) ends the run at the throw of that row's lookup, as NCBI's does
// (`RunThrow::xml_hits`).
#[test]
fn a_joined_subjects_own_lookup_that_throws_is_caught_in_xml_and_ends_a_tables_run() {
    let pdb =
        |chain: Option<&str>| pdb_id("1ABC", chain.map(|c| i32::from(c.as_bytes()[0])), chain);
    let throws = || {
        Some(FoundInstead::ThrowsOnId(
            crate::ncbi_exception::NcbiException::new(
                crate::seqdb::isam::OBJECT_ID_GET_ID,
                "Invalid choice selection",
            ),
        ))
    };
    let parsed: Vec<ParsedSubject> = vec![
        sequence(vec![pdb(None)], 0),
        sequence(vec![pdb(Some("A"))], 1).found_instead(throws()),
        sequence(vec![gb("AAA00003", 1)], 2),
        sequence(vec![pdb(Some("A"))], 3).found_instead(throws()),
    ];
    assert!(joins_in_hit(&parsed[0], &parsed[1]));
    assert!(!joins_as_copy(&parsed[0], &parsed[1]));
    assert!(joins_as_copy(&parsed[1], &parsed[3]) && !joins_as_copy(&parsed[0], &parsed[3]));
    let subject = |key: usize| parsed.get(key);
    let xml = HitLoads::of(
        LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::WritesHit)),
        [(true, vec![Some(0), Some(1)]), (true, vec![Some(2)])],
        subject,
        |_, _| 0,
    );
    assert!(xml.loaded(0));
    assert_eq!(xml.load(1), HitLoad::Throws);
    assert!(xml.thrown(1).is_some() && !xml.stops_report(1) && !xml.loaded(1));
    assert!(xml.loaded(2) && xml.reaches(1) && !xml.run_ended());
    // Its HSPs are the `catch`'s by its own load (`hsps_caught_in_hit`, NCBI's row b of probe
    // p15); those of the `Hit`'s first keep the `Hit`'s state.
    let arcs: Vec<Option<std::sync::Arc<ParsedSubject>>> = parsed
        .iter()
        .map(|subject| Some(std::sync::Arc::new(subject.clone())))
        .collect();
    assert_eq!(hsps_caught_in_hit(&arcs, &xml, 0, 1), Some(true));
    assert_eq!(hsps_caught_in_hit(&arcs, &xml, 0, 0), None);
    // A joined subject whose Bioseq NCBI's scope does not get: its HSPs are the `catch`'s too.
    let mut unserved = arcs.clone();
    unserved.push(Some(std::sync::Arc::new(ParsedSubject::no_bioseq(pdb(
        Some("B"),
    )))));
    assert_eq!(hsps_caught_in_hit(&unserved, &xml, 0, 4), Some(true));
    // NCBI's row a of probe p15: the `Hit` of the subject whose lookup throws, and the HSPs of a
    // joined subject that loads, written whole.
    let thrown_first = HitLoads::of(
        LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::WritesHit)),
        [(true, vec![Some(1), Some(0)])],
        subject,
        |_, _| 0,
    );
    assert_eq!(hsps_caught_in_hit(&arcs, &thrown_first, 1, 0), Some(false));
    assert_eq!(hsps_caught_in_hit(&arcs, &thrown_first, 1, 1), None);
    // A copy of the joined subject's record after it in the `Hit`: no lookup of its own in the
    // walk (one Bioseq), and its HSPs throw as the record's first's do.
    let copies = HitLoads::of(
        LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::WritesHit)),
        [(true, vec![Some(0), Some(1), Some(3)])],
        subject,
        |_, _| 0,
    );
    assert!(copies.loaded(0));
    assert_eq!(copies.load(1), HitLoad::Throws);
    assert_eq!(copies.load(3), HitLoad::Throws);
    assert!(copies.thrown(3).is_some() && !copies.stops_report(3) && !copies.loaded(3));
    assert_eq!(hsps_caught_in_hit(&arcs, &copies, 0, 3), Some(true));
    // The copy's HSPs read the Bioseq of a `Hit` of its record's first: that `Hit`'s state.
    assert_eq!(hsps_caught_in_hit(&arcs, &copies, 1, 3), None);
    // A table whose rows with identities alone read the subject (`nident` after its block).
    let nident = Some(RunThrow {
        after: AfterThrow::EndsRun,
        rows: super::super::tabular::SubjectFetch::WithIdentities,
        bioseq_after: AfterThrow::EndsRun,
        bioseq_rows: super::super::tabular::SubjectFetch::WithIdentities,
        first_row_ends: false,
        keeps_scope: false,
        bioseq_mixed: false,
        xml_hits: false,
        joined_mixed: false,
    });
    let table = |identities: [usize; 2]| {
        HitLoads::of(
            LoadsBefore::none(),
            nident,
            [(true, vec![Some(0), Some(1)])],
            subject,
            move |_, entry| identities[entry],
        )
    };
    // The joined subject's row reads nothing of it: no lookup, nothing thrown.
    let unread = table([5, 0]);
    assert!(unread.loaded(0));
    assert_eq!(unread.load(1), HitLoad::Unread);
    assert!(unread.thrown(1).is_none() && !unread.run_ended());
    // Its row reads it where the first's reads nothing: its own lookup throws, and the run ends
    // there (NCBI's exception at that row; no refusal).
    let read = table([0, 5]);
    assert_eq!(read.load(1), HitLoad::Throws);
    assert!(read.thrown(1).is_some() && read.stops_report(1) && read.run_ended());
}

// Line WQA D63-presort-join (probe p15, fix M1): the twin of the test before for XML2 and JSON
// (outfmt 15 and 16, `AfterThrow::EndsReport`), where a `Hit`'s own throw ends its report: the HSP
// of a joined subject catches its own lookup's throw (NCBI blastxml2_format.cpp:131-153), so its
// load throws (`HitLoad::Throws`, no refusal), the report goes on to its next `Hit` and the run to
// the next report.
#[test]
fn a_joined_subjects_own_lookup_that_throws_is_caught_in_xml2_and_the_report_goes_on() {
    let pdb =
        |chain: Option<&str>| pdb_id("1ABC", chain.map(|c| i32::from(c.as_bytes()[0])), chain);
    let throws = Some(FoundInstead::ThrowsOnId(
        crate::ncbi_exception::NcbiException::new(
            crate::seqdb::isam::OBJECT_ID_GET_ID,
            "Invalid choice selection",
        ),
    ));
    let parsed: Vec<ParsedSubject> = vec![
        sequence(vec![pdb(None)], 0),
        sequence(vec![pdb(Some("A"))], 1).found_instead(throws),
        sequence(vec![gb("AAA00003", 1)], 2),
        sequence(vec![gb("AAA00004", 1)], 3),
    ];
    assert!(joins_in_hit(&parsed[0], &parsed[1]));
    let subject = |key: usize| parsed.get(key);
    let xml2 = HitLoads::of(
        LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::EndsReport)),
        [
            (true, vec![Some(0), Some(1), Some(2)]),
            (true, vec![Some(3)]),
        ],
        subject,
        |_, _| 0,
    );
    assert!(xml2.loaded(0));
    assert_eq!(xml2.load(1), HitLoad::Throws);
    assert!(xml2.thrown(1).is_some() && !xml2.stops_report(1) && !xml2.loaded(1));
    assert!(xml2.loaded(2) && xml2.loaded(3) && xml2.reaches(1) && !xml2.run_ended());
    // Its HSPs are the `catch`'s (`hsps_caught_in_hit`); the `Hit`'s first's keep its state.
    let arcs: Vec<Option<std::sync::Arc<ParsedSubject>>> = parsed
        .iter()
        .map(|subject| Some(std::sync::Arc::new(subject.clone())))
        .collect();
    assert_eq!(hsps_caught_in_hit(&arcs, &xml2, 0, 1), Some(true));
    assert_eq!(hsps_caught_in_hit(&arcs, &xml2, 0, 0), None);
}

// Line WQA D63-presort-join (checkpoint p22 Left 2, p23): BLASTX's formats of one search take one
// answer (`FormatThrow::of_outfmts`). Outfmt 13 or 14 and a table that reads the subject after
// its subject block at its every row (`slen`) agree after a `Hit`'s own throw (each run ends
// there), but end apart after the throw of a subject that joins an earlier subject's `Hit`: the
// XML2 and JSON HSPs catch it and the report goes on (NCBI blastxml2_format.cpp:131-153), the
// table's row of it ends the run. The call refuses that subject (`ThrowRefusal::Mixed`,
// `RunThrow::joined_mixed`), not the `Hit`'s first; the XML formats alone catch it. Where only
// the joined subject's Bioseq's build throws, the call refuses it where the formats end apart
// after that throw (`RunThrow::bioseq_mixed`: BLASTX's `pident` reads the Bioseq at its every
// row, `slen` never does).
#[test]
fn a_joined_subjects_throw_is_refused_where_the_formats_end_apart_after_it() {
    use crate::blastinput::app::Program;
    let formats = |outfmts: &[&str]| {
        FormatThrow::of_outfmts(
            outfmts.iter().copied(),
            Program::Blastx,
            RequestKind::Blastx,
            false,
        )
    };
    let pdb =
        |chain: Option<&str>| pdb_id("1ABC", chain.map(|c| i32::from(c.as_bytes()[0])), chain);
    let throws = Some(FoundInstead::ThrowsOnId(
        crate::ncbi_exception::NcbiException::new(
            crate::seqdb::isam::OBJECT_ID_GET_ID,
            "Invalid choice selection",
        ),
    ));
    let parsed: Vec<ParsedSubject> = vec![
        sequence(vec![pdb(None)], 0),
        sequence(vec![pdb(Some("A"))], 1).found_instead(throws),
        sequence(vec![gb("AAA00003", 1)], 2),
    ];
    assert!(joins_in_hit(&parsed[0], &parsed[1]));
    assert!(!joins_as_copy(&parsed[0], &parsed[1]));
    let subject = |key: usize| parsed.get(key);
    let walk = |run: FormatThrow| {
        HitLoads::of(
            LoadsBefore::none(),
            run,
            [(true, vec![Some(0), Some(1), Some(2)])],
            subject,
            |_, _| 1,
        )
    };
    for outfmts in [
        &["13", "6 qseqid slen"][..],
        &["6 qseqid slen", "14"],
        &["13", "14", "6 qseqid slen"],
    ] {
        let run = formats(outfmts);
        assert!(
            matches!(run, FormatThrow::Writes(_)),
            "{outfmts:?}: {run:?}"
        );
        let loads = walk(run);
        assert!(loads.loaded(0), "{outfmts:?}");
        assert_eq!(
            loads.load(1),
            HitLoad::Refused(ThrowRefusal::Mixed),
            "{outfmts:?}"
        );
        let error = parsed[1].fetched(false, loads.load(1)).unwrap_err();
        assert!(error.contains(ThrowRefusal::Mixed.words()), "{error}");
        assert!(loads.thrown(1).is_none(), "{outfmts:?}");
    }
    for outfmts in [&["13", "14"][..], &["13"]] {
        let loads = walk(formats(outfmts));
        assert!(loads.loaded(0), "{outfmts:?}");
        assert_eq!(loads.load(1), HitLoad::Throws, "{outfmts:?}");
        assert!(
            loads.thrown(1).is_some() && !loads.run_ended(),
            "{outfmts:?}"
        );
    }
    // The joined subject's Bioseq's build alone throws (pdbblankb's dual record after the blank
    // record `pdb|1AB1|`).
    let dual: Vec<ParsedSubject> = vec![
        sequence(vec![pdb_id("1AB1", None, None)], 0),
        sequence(
            vec![
                pdb_id("1AB1", Some(321), None),
                pdb_id("1AB1", Some(65), None),
            ],
            1,
        ),
    ];
    assert!(joins_in_hit(&dual[0], &dual[1]) && !joins_as_copy(&dual[0], &dual[1]));
    assert!(dual[1].bioseq_load_throws() && !dual[0].bioseq_load_throws());
    let bioseq = |outfmts: &[&str]| {
        let run = formats(outfmts);
        assert!(
            matches!(run, FormatThrow::Writes(_)),
            "{outfmts:?}: {run:?}"
        );
        HitLoads::of(
            LoadsBefore::none(),
            run,
            [(true, vec![Some(0), Some(1)])],
            |key: usize| dual.get(key),
            |_, _| 1,
        )
        .load(1)
    };
    assert!(matches!(
        formats(&["13", "6 qseqid pident"]),
        FormatThrow::Writes(RunThrow {
            bioseq_mixed: true,
            ..
        })
    ));
    assert_eq!(
        bioseq(&["13", "6 qseqid pident"]),
        HitLoad::Refused(ThrowRefusal::Mixed)
    );
    assert_eq!(bioseq(&["13", "6 qseqid slen"]), HitLoad::Throws);
    assert_eq!(bioseq(&["13"]), HitLoad::Throws);
}

// Review 2 of line DBID pfoff-2, M1 and L1 (probe `R/pfoff/p2/review2`, `zP`): where `nident`
// alone reads the subject (`SubjectFetch::WithIdentities`), a throwing subject whose rows have
// no identities reads nothing (its rows print the 0 of `x_ResetFields` and the run goes on);
// the run ends at the first throwing subject with a row of identities, and nothing after it
// loads, in that report, a later one, or one that a later call makes apart
// (`RunLoads::loads`).
#[test]
fn a_throw_ends_the_run_only_at_a_row_that_reads_the_subject() {
    let throws = || {
        Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        )))
    };
    let plain = |accession: &str| ParsedSubject::new(one_defline(vec![gb(accession, 1)])).unwrap();
    // 1 and 3 throw; 0, 2 and 4 are found.
    let parsed: Vec<ParsedSubject> = vec![
        plain("AAA00001"),
        plain("AAA00002").found_instead(throws()),
        plain("AAA00003"),
        plain("AAA00004").found_instead(throws()),
        plain("AAA00005"),
    ];
    let subject = |key: usize| parsed.get(key);
    let nident = Some(RunThrow {
        after: AfterThrow::EndsRun,
        rows: super::super::tabular::SubjectFetch::WithIdentities,
        bioseq_after: AfterThrow::EndsRun,
        bioseq_rows: super::super::tabular::SubjectFetch::WithIdentities,
        first_row_ends: false,
        keeps_scope: false,
        bioseq_mixed: false,
        xml_hits: false,
        joined_mixed: false,
    });
    // The identities of each report's entries: 1's rows have none, 3's have some.
    let identities = |report: usize, entry: usize| [[5, 0, 7], [2, 4, 0]][report][entry];
    let reports = || {
        [
            (true, vec![Some(0), Some(1), Some(2)]),
            (true, vec![Some(3), Some(4)]),
        ]
    };
    let loads = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        nident,
        reports(),
        subject,
        identities,
    );
    assert_eq!(loads.load(1), HitLoad::Unread);
    assert!(loads.thrown(1).is_none());
    assert!(loads.loaded(0) && loads.loaded(2));
    assert_eq!(loads.load(3), HitLoad::Throws);
    assert_eq!(loads.load(4), HitLoad::Unread);
    // Every row reads the subject: 1 throws and ends the run.
    let every = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::EndsRun)),
        reports(),
        subject,
        identities,
    );
    assert_eq!(every.load(1), HitLoad::Throws);
    assert_eq!(every.load(3), HitLoad::Unread);
    // The reports made apart, one call each, carry the end of the run.
    let run = RunLoads::new(nident);
    let [first, second] = reports();
    let first = run.loads(
        (LoadsBefore::none(), Default::default(), NO_HOLDER_LINES),
        [first],
        subject,
        |_, entry| [5, 0, 7][entry],
    );
    assert!(!run.ended());
    assert_eq!(first.load(1), HitLoad::Unread);
    let second = run.loads(
        (LoadsBefore::none(), Default::default(), NO_HOLDER_LINES),
        [second],
        subject,
        |_, entry| [2, 4][entry],
    );
    assert!(run.ended());
    assert_eq!(second.load(3), HitLoad::Throws);
    let later = run.loads(
        (LoadsBefore::none(), Default::default(), NO_HOLDER_LINES),
        [(true, vec![Some(0), Some(2)])],
        subject,
        |_, _| 9,
    );
    assert_eq!(later.load(0), HitLoad::Unread);
    assert_eq!(later.load(2), HitLoad::Unread);
    // A run without a throw's answer loads every subject and never ends.
    let none = RunLoads::new(None);
    assert!(none
        .loads(
            (LoadsBefore::none(), Default::default(), NO_HOLDER_LINES),
            reports(),
            subject,
            identities
        )
        .loaded(3));
    assert!(!none.ended());
}

// Review 3 of line DBID pfoff-3, N1 (probe `R/pfoff/p3/fix4`, `probe_n1.py`): a report whose load
// ends the run ends NCBI's application there, so no report after it runs and no batch after it is
// prefetched (`HitLoads::reaches`): BLASTP and TBLASTN, which model every batch's prefetch before
// any byte, stop there, and a later batch's prefetch (its taxonomy reads, its stop) is never made.
// The run reaches every report where no load ends it, none where an earlier call ended it, and up
// to the report that ends it otherwise, at its last report too.
#[test]
fn the_run_reaches_no_report_after_the_one_that_ends_it() {
    let throws = || {
        Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        )))
    };
    let plain = |accession: &str| ParsedSubject::new(one_defline(vec![gb(accession, 1)])).unwrap();
    // 1 throws; 0 and 2 are found.
    let parsed: Vec<ParsedSubject> = vec![
        plain("AAA00001"),
        plain("AAA00002").found_instead(throws()),
        plain("AAA00003"),
    ];
    let subject = |key: usize| parsed.get(key);
    let none = |_: usize, _: usize| 0;
    let every = |after| Some(RunThrow::every_row(after));
    // Report 1 of three loads 1, which ends the run: reports 0 and 1 run, 2 does not.
    let reports = || {
        [
            (true, vec![Some(0)]),
            (true, vec![Some(2), Some(1)]),
            (true, vec![Some(0), Some(2)]),
        ]
    };
    let ended = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        every(AfterThrow::EndsRun),
        reports(),
        subject,
        none,
    );
    assert!(ended.reaches(0) && ended.reaches(1));
    assert!(!ended.reaches(2) && !ended.reaches(3));
    // A format that writes the row and goes on, one that ends its report, a refusal and a run
    // whose formats read nothing: every report runs.
    for loads in [
        HitLoads::of(
            crate::report::db_subject::LoadsBefore::none(),
            every(AfterThrow::WritesRow),
            reports(),
            subject,
            none,
        ),
        HitLoads::of(
            crate::report::db_subject::LoadsBefore::none(),
            every(AfterThrow::EndsReport),
            reports(),
            subject,
            none,
        ),
        HitLoads::of(
            crate::report::db_subject::LoadsBefore::none(),
            FormatThrow::Refused(ThrowRefusal::Mixed),
            reports(),
            subject,
            none,
        ),
        HitLoads::of(
            crate::report::db_subject::LoadsBefore::none(),
            FormatThrow::Unread,
            reports(),
            subject,
            none,
        ),
    ] {
        assert!(loads.reaches(2) && loads.reaches(usize::MAX), "{loads:?}");
    }
    // The last report ends the run: every report runs, none after it.
    let last = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        every(AfterThrow::EndsRun),
        [(true, vec![Some(0)]), (true, vec![Some(1)])],
        subject,
        none,
    );
    assert!(last.reaches(1) && !last.reaches(2));
    // The reports made apart, one call each: a call after the end reaches none of its reports.
    let run = RunLoads::new(every(AfterThrow::EndsRun));
    let first = run.loads(
        (LoadsBefore::none(), Default::default(), NO_HOLDER_LINES),
        [(true, vec![Some(0), Some(1)])],
        subject,
        none,
    );
    assert!(first.reaches(0) && !first.reaches(1));
    let later = run.loads(
        (LoadsBefore::none(), Default::default(), NO_HOLDER_LINES),
        [(true, vec![Some(2)])],
        subject,
        none,
    );
    assert!(!later.reaches(0));
    // The keys renamed keep the reports reached.
    assert!(!later.renamed(Some).reaches(0));
}

// Line RG-XT item X7-2h-U12 (review RVU12A F1, the form of line RG-XT unit U10's batch reach): the
// batches whose Seq-aligns the run makes (`HitLoads::reaches_batch`), whose title posts and held
// title refusals BLASTP, psiblast and TBLASTN take: those whose prefetch the run reaches, up to a
// batch that failed or stopped, whose own Seq-aligns are made.
#[test]
fn the_run_reaches_the_batches_before_its_end_and_up_to_a_failed_batch() {
    let throws = || {
        Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        )))
    };
    let plain = |accession: &str| ParsedSubject::new(one_defline(vec![gb(accession, 1)])).unwrap();
    let parsed: Vec<ParsedSubject> = vec![
        plain("AAA00001"),
        plain("AAA00002").found_instead(throws()),
        plain("AAA00003"),
    ];
    let subject = |key: usize| parsed.get(key);
    let none = |_: usize, _: usize| 0;
    let reports = || {
        [
            (true, vec![Some(0)]),
            (true, vec![Some(2), Some(1)]),
            (true, vec![Some(0), Some(2)]),
            (true, vec![Some(2)]),
        ]
    };
    let loads = |after| {
        HitLoads::of(
            crate::report::db_subject::LoadsBefore::none(),
            Some(RunThrow::every_row(after)),
            reports(),
            subject,
            none,
        )
    };
    let ended = loads(AfterThrow::EndsRun);
    assert!(ended.run_ended());
    // Report 1 ends the run: the batches of reports 0 and 1 are reached, none after them (the
    // batch of a refused read after the reports, numbered after them, neither).
    assert!(ended.reaches_batch(0, None) && ended.reaches_batch(1, None));
    assert!(!ended.reaches_batch(2, None) && !ended.reaches_batch(4, None));
    // A batch that failed or stopped at report 0 ends the run there.
    assert!(ended.reaches_batch(0, Some(0)) && !ended.reaches_batch(1, Some(0)));
    // A format that goes on after the throw: every batch, up to a failed one.
    let written = loads(AfterThrow::WritesRow);
    assert!(!written.run_ended());
    assert!(written.reaches_batch(3, None) && written.reaches_batch(4, None));
    assert!(written.reaches_batch(2, Some(2)) && !written.reaches_batch(3, Some(2)));
}

// Line PS, PS15b-4 (NCBI BLAST+ 2.17.0, `PS/ps15b4/cases_ho`): psiblast's XML2 and JSON documents
// hold each query's report until the next query's first result, after that query's prefetch, or
// the epilog (`CallReads::held`): a `Hit` of the held report that ends the run (outfmt 13 and 14)
// ends it there. The next batch is prefetched (`HitLoads::prefetches`), but its report is not
// reached; a stopping batch's prefetch after the reports comes first (the held report is never
// made: `h.b.q12.l3.it1.13`); with neither, the epilog ends the run.
#[test]
fn a_held_report_that_throws_ends_the_run_at_the_next_arrival() {
    let throws = || {
        Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        )))
    };
    let plain = |accession: &str| ParsedSubject::new(one_defline(vec![gb(accession, 1)])).unwrap();
    // 0 throws; 1 and 2 are found; 3 resolves to another sequence (the record keeps only Shown).
    let holder = DbSequence::of_unrestricted(4);
    let holder_record = lines(vec![vec![gb("AAA00009", 1), gb("AAA00004", 1)]]).in_database(holder);
    let own3 = sequence(vec![gb("AAA00004", 1)], 3);
    let keys3 = own3.shown_keys(&holder_record.set, holder);
    let parsed: Vec<ParsedSubject> = vec![
        plain("AAA00001").found_instead(throws()),
        plain("AAA00002"),
        plain("AAA00003"),
        own3.resolved(ScopeResolution {
            found: Some(FoundInstead::Sequence(holder)),
            gives: Some(holder),
            gives_keys: Some(keys3),
            gives_build: GivenBuild::Bioseq,
            ..ScopeResolution::default()
        }),
    ];
    let subject = |key: usize| parsed.get(key);
    let none = |_: usize, _: usize| 0;
    let report = |one_by_one: bool, batch: usize, keys: &[usize]| {
        (
            ReportRead {
                one_by_one,
                batch: Some(batch),
                prefetch_fails: false,
            },
            ReportKeys::Entries(keys.iter().map(|&key| Some(key)).collect()),
        )
    };
    let walk = |reports: Vec<(ReportRead, ReportKeys)>, call: &CallReads| {
        HitLoads::of_call(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::EndsRun)),
            reports,
            subject,
            none,
            (call, NO_HOLDER_LINES),
        )
    };
    let held = CallReads {
        held: true,
        epilog: true,
        ..CallReads::default()
    };
    // Query 0 reads one by one and throws at its first `Hit`, which NCBI loads when it makes the
    // held report: at query 1's arrival, after query 1's prefetch.
    let reports = || vec![report(true, 0, &[0, 1]), report(false, 1, &[2])];
    let loads = walk(reports(), &held);
    assert_eq!(loads.load(0), HitLoad::Throws);
    assert_eq!(loads.load(1), HitLoad::Unread);
    assert!(loads.loaded(2), "query 1's prefetch runs");
    assert!(loads.reaches(0) && !loads.reaches(1));
    assert!(loads.prefetches(1) && !loads.prefetches(2));
    // psiblast made query 0's PSSM and wrote its file before query 1's search; query 1's report,
    // whose arrival threw, makes none.
    assert!(loads.run_ended() && loads.passes(0) && !loads.passes(1));
    assert_eq!(
        loads.made(),
        &[HeldMade {
            at: 1,
            hits: vec![HeldKey::Key(0), HeldKey::Key(1)],
            answers: vec![HitLoad::Throws],
            thrown: Some(0),
            exception: parsed[0].lookup_throws(),
            made_first: false,
        }]
    );
    // A call's own `Hit` fails the report at its names' lookup: no failure after the make.
    assert!(loads.made()[0].failure().is_none() && loads.held_failure().is_none());
    // Not held (blastp): the run ends at the `Hit`, before query 1's prefetch, and before query
    // 0's PSSM.
    let written = walk(reports(), &CallReads::default());
    assert_eq!(written.load(2), HitLoad::Unread);
    assert!(!written.reaches(1) && !written.prefetches(1));
    assert!(written.run_ended() && !written.passes(0));
    assert!(written.made().is_empty());
    // The next query reads one by one too: its `Hit`s are never loaded.
    let loads = walk(vec![report(true, 0, &[0, 1]), report(true, 1, &[2])], &held);
    assert_eq!(loads.load(2), HitLoad::Unread);
    assert!(!loads.reaches(1) && loads.prefetches(1));
    // A stopping batch after the reports: its prefetch comes first and stops the run; the held
    // report is never made, so nothing of it loads.
    let stop = CallReads {
        held: true,
        epilog: true,
        stop: Some((Some(1), vec![3])),
        ..CallReads::default()
    };
    let loads = walk(vec![report(true, 0, &[0, 1])], &stop);
    assert!(loads.prefetches(1) && loads.reaches(1));
    assert!(matches!(
        loads.prefetched((Some(1), 3)),
        Some(HitLoad::Shown(_))
    ));
    assert!(loads.made().is_empty());
    assert_eq!(loads.load(0), HitLoad::Unread);
    assert!(!loads.run_ended() && loads.passes(0));
    // The last report: the epilog makes it and ends the run, after the reads after the report
    // (its PSSM, whose file is written).
    let loads = walk(vec![report(true, 0, &[0, 1])], &held);
    assert!(loads.reaches(0) && !loads.reaches(1));
    assert!(loads.prefetches(1) && !loads.prefetches(2));
    assert!(loads.run_ended() && loads.passes(0));
    let written = walk(vec![report(true, 0, &[0, 1])], &CallReads::default());
    assert!(!written.reaches(1) && !written.prefetches(1));
    assert!(written.run_ended() && !written.passes(0));
    // A call whose end is not the run's epilog (psiblast's round) hands the held report on.
    let open = CallReads {
        held: true,
        later: true,
        ..CallReads::default()
    };
    let loads = walk(vec![report(true, 0, &[0, 1])], &open);
    assert!(loads.reaches(1) && loads.made().is_empty());
    assert!(!loads.run_ended() && loads.passes(0));
    assert_eq!(loads.held_out(), &[HeldKey::Key(0), HeldKey::Key(1)]);
    // Until then its bytes are made as the lookups give them: the first `Hit` throws, the next
    // loads nothing.
    assert_eq!(loads.load(0), HitLoad::Throws);
    assert_eq!(loads.load(1), HitLoad::Unread);
    // The next call makes it at the arrival of its first report, after that report's prefetch.
    let carried = |key: usize| crate::report::db_subject::HeldHit {
        subject: Some(std::sync::Arc::new(parsed[key].clone())),
        ordinal: key as u32,
        written: None,
        joined: Vec::new(),
    };
    let next = CallReads {
        held: true,
        epilog: true,
        held_in: vec![carried(0), carried(1)],
        ..CallReads::default()
    };
    let loads = walk(vec![report(false, 1, &[2])], &next);
    assert_eq!(loads.carried(0), HitLoad::Throws);
    assert!(loads.carried_thrown(0).is_some());
    assert_eq!(loads.held_failure(), loads.carried_thrown(0));
    assert_eq!(loads.made()[0].failure(), loads.carried_thrown(0));
    assert_eq!(loads.carried(1), HitLoad::Loaded);
    assert!(!loads.reaches(0) && loads.prefetches(0));
    // A result of another database made it before this call's prefetch (deltablast's domain
    // section with rounds, `CallReads::held_made_first`): the `Hit`s load as the walk enters the
    // call's batch, and the run ends there, before the batch's prefetch.
    let first = CallReads {
        held_made_first: true,
        ..next.clone()
    };
    let early = walk(vec![report(false, 1, &[2])], &first);
    assert_eq!(early.carried(0), HitLoad::Throws);
    assert_eq!(early.made()[0].at, 0);
    // That result's writer makes it (`HeldMade::made_first`); one made at the arrival is the
    // call's own.
    assert!(early.made()[0].made_first && !loads.made()[0].made_first);
    assert!(!early.reaches(0) && !early.prefetches(0));
    assert_eq!(early.load(2), HitLoad::Unread);
    // deltablast_app.cpp:405-423,489-490 (NCBI BLAST+ 2.17.0, rows `db.fqb.o3.dl.dom.pn.*` and
    // `db.fqb.o3.dl.dom.pg.*`): where that batch's prefetch stops the run before any report
    // (`CallReads::stop`, no report given), the walk still makes it as it enters the batch, before
    // the stop's prefetch, which a load that ends the run there keeps from being reached.
    let stopped = CallReads {
        stop: Some((Some(1), vec![2])),
        ..first.clone()
    };
    assert!(stopped.makes_carried(0) && !first.makes_carried(0));
    let early = walk(Vec::new(), &stopped);
    assert_eq!(early.made().len(), 1);
    assert!(early.made()[0].made_first && early.made()[0].at == 0);
    assert_eq!(early.carried(0), HitLoad::Throws);
    assert!(!early.prefetches(0) && early.run_ended());
    // No report names the stop's subject, so the walk's record of that prefetch alone tells that
    // it did not load it (`HitLoads::load` answers for the subjects of the reports).
    assert_eq!(early.prefetched((Some(1), 2)), None);
    // Without a throw there the stop's prefetch follows the making.
    let quiet = CallReads {
        held_in: vec![carried(1)],
        ..stopped.clone()
    };
    let calm = walk(Vec::new(), &quiet);
    assert_eq!(calm.made().len(), 1);
    assert!(calm.made()[0].made_first && calm.made()[0].thrown.is_none());
    assert_eq!(calm.carried(0), HitLoad::Loaded);
    assert!(calm.prefetches(0) && !calm.run_ended());
    // The query whose arrival threw makes no PSSM.
    assert!(loads.run_ended() && !loads.passes(0));
    // A report whose results join it (the query's next round) makes nothing; the epilog makes the
    // report with that round's `Hit`s too.
    let joined = CallReads {
        joins: vec![true],
        ..next.clone()
    };
    let loads = walk(vec![report(true, 0, &[3])], &joined);
    assert_eq!(
        loads.made(),
        &[HeldMade {
            at: 1,
            hits: vec![HeldKey::Carried(0), HeldKey::Carried(1), HeldKey::Key(3)],
            answers: vec![HitLoad::Throws],
            thrown: Some(0),
            exception: parsed[0].lookup_throws(),
            made_first: false,
        }]
    );
    assert_eq!(loads.load(3), HitLoad::Unread);
    assert!(loads.reaches(0) && !loads.reaches(1));
    // Outfmt 15 and 16: the held report fails at its `Hit`, and the run goes on.
    let loads = HitLoads::of_call(
        LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::EndsReport)),
        reports(),
        subject,
        none,
        (&held, NO_HOLDER_LINES),
    );
    assert_eq!(loads.load(0), HitLoad::Throws);
    assert!(loads.reaches(1) && loads.loaded(2));
    assert_eq!(loads.made().len(), 2);
    assert_eq!(loads.made()[1].at, 2);
}

// Line PS, PS15b-5 (NCBI BLAST+ 2.17.0, rows `db.hrep.ps.s4.xh.i1.14` and `.15`): psiblast's
// `-num_iterations 1` searches every query in one call, so query 0's held report is made in the
// call's walk at query 1's arrival, after query 1's prefetch loaded H, whose second line holds
// X's id: its `Hit` loads H there, and the writers write H's record, not the holder Y that query
// 0's own prefetch gave (`CallReads::held`: no writer reads that cache).
#[test]
fn a_held_report_writes_the_holder_its_load_gives_where_it_is_made() {
    let y = DbSequence::of_unrestricted(0);
    let h = DbSequence::of_unrestricted(1);
    let y_record = lines(vec![vec![gb("YA000001", 1)], vec![gb("XX000001", 1)]]).in_database(y);
    let h_record = lines(vec![vec![gb("HB000001", 1)], vec![gb("XX000001", 1)]]).in_database(h);
    let x = sequence(vec![gb("XX000001", 1)], 2);
    let x_keys = x.shown_keys(&y_record.set, y);
    let parsed: Vec<ParsedSubject> = vec![
        y_record,
        h_record,
        x.resolved(ScopeResolution {
            found: Some(FoundInstead::Sequence(y)),
            gives: Some(y),
            gives_keys: Some(x_keys),
            gives_build: GivenBuild::Bioseq,
            ..ScopeResolution::default()
        }),
    ];
    let report = |batch: usize, key: usize| {
        (
            ReportRead {
                one_by_one: false,
                batch: Some(batch),
                prefetch_fails: false,
            },
            ReportKeys::Entries(vec![Some(key)]),
        )
    };
    let walk = |call: &CallReads| {
        HitLoads::of_call(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::EndsReport)),
            vec![report(0, 2), report(1, 1)],
            |key: usize| parsed.get(key),
            |_, _| 0,
            (call, NO_HOLDER_LINES),
        )
    };
    let held = CallReads {
        held: true,
        epilog: true,
        ..CallReads::default()
    };
    let loads = walk(&held);
    assert_eq!(loads.made()[0].at, 1);
    assert_eq!(
        loads.prefetched((Some(0), 2)),
        Some(shown_at(0, ShownBy::Holder, 1))
    );
    assert_eq!(loads.load(2), shown_at(1, ShownBy::Holder, 1));
    assert_eq!(loads.written_holder(2), Some((h, 1)));
}

// Line PS, PS15b-5 (review r3, B5): the same call where both batches read one by one
// (`ReportRead::one_by_one`: prefetch off or failed). The held report's `Hit` of X loads where it
// is made, at query 1's arrival: Y, X's lookup's holder, which the writers write. Where the PSSM of
// query 0 reads H after its report (`CallReads::after`), H's second line registers X's id, and the
// held report's load gives H, whose record is written.
#[test]
fn a_held_call_reading_one_by_one_loads_each_hit_where_the_report_is_made() {
    let y = DbSequence::of_unrestricted(0);
    let h = DbSequence::of_unrestricted(1);
    let y_record = lines(vec![vec![gb("YA000001", 1)], vec![gb("XX000001", 1)]]).in_database(y);
    let h_record = lines(vec![vec![gb("HB000001", 1)], vec![gb("XX000001", 1)]]).in_database(h);
    let x = sequence(vec![gb("XX000001", 1)], 2);
    let x_keys = x.shown_keys(&y_record.set, y);
    let parsed: Vec<ParsedSubject> = vec![
        y_record,
        h_record,
        x.resolved(ScopeResolution {
            found: Some(FoundInstead::Sequence(y)),
            gives: Some(y),
            gives_keys: Some(x_keys),
            gives_build: GivenBuild::Bioseq,
            ..ScopeResolution::default()
        }),
    ];
    let report = |batch: usize, key: usize| {
        (
            ReportRead {
                one_by_one: true,
                batch: Some(batch),
                prefetch_fails: false,
            },
            ReportKeys::Entries(vec![Some(key)]),
        )
    };
    let walk = |call: &CallReads| {
        HitLoads::of_call(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::EndsReport)),
            vec![report(0, 2), report(1, 1)],
            |key: usize| parsed.get(key),
            |_, _| 0,
            (call, NO_HOLDER_LINES),
        )
    };
    let held = CallReads {
        held: true,
        epilog: true,
        ..CallReads::default()
    };
    let loads = walk(&held);
    assert_eq!(loads.load(2), shown_at(0, ShownBy::Holder, 1));
    assert_eq!(loads.written_holder(2), Some((y, 1)));
    let read_h = CallReads {
        after: vec![vec![1], Vec::new()],
        ..held
    };
    let loads = walk(&read_h);
    assert_eq!(loads.load(2), shown_at(1, ShownBy::Holder, 1));
    assert_eq!(loads.written_holder(2), Some((h, 1)));
}

// Line PS, PS15b-5 (review r3, B5; the reviews' "V before T"): one report read one by one shows V,
// whose lookup gives T's record (its second line holds V's id), then T, whose lookup gives H (its
// second line holds T's id). The held report does not load at its rows: after the report the PSSM
// reads Z, whose second line holds V's id, so the held report's `Hit`s, made at the next query's
// arrival, give Z for V and H for T, whose record is written for T.
#[test]
fn a_held_report_read_one_by_one_loads_its_hits_after_the_pssms_reads() {
    let t = DbSequence::of_unrestricted(0);
    let h = DbSequence::of_unrestricted(1);
    let z = DbSequence::of_unrestricted(2);
    let h_record = lines(vec![vec![gb("HH000001", 1)], vec![gb("TT000001", 1)]]).in_database(h);
    let t_record = lines(vec![vec![gb("TT000001", 1)], vec![gb("VV000001", 1)]]).in_database(t);
    let t_keys = t_record.shown_keys(&h_record.set, h);
    let z_record = lines(vec![vec![gb("ZZ000001", 1)], vec![gb("VV000001", 1)]]).in_database(z);
    let v = sequence(vec![gb("VV000001", 1)], 3);
    let v_keys = v.shown_keys(&t_record.set, t);
    let holder = |sequence: DbSequence, keys| ScopeResolution {
        found: Some(FoundInstead::Sequence(sequence)),
        gives: Some(sequence),
        gives_keys: Some(keys),
        gives_build: GivenBuild::Bioseq,
        ..ScopeResolution::default()
    };
    let parsed: Vec<ParsedSubject> = vec![
        t_record.resolved(holder(h, t_keys)),
        h_record,
        z_record,
        v.resolved(holder(t, v_keys)),
    ];
    let report = |batch: usize, keys: Vec<Option<usize>>| {
        (
            ReportRead {
                one_by_one: true,
                batch: Some(batch),
                prefetch_fails: false,
            },
            ReportKeys::Entries(keys),
        )
    };
    let held = CallReads {
        held: true,
        epilog: true,
        after: vec![vec![2], Vec::new()],
        ..CallReads::default()
    };
    let walk = |call: &CallReads| {
        HitLoads::of_call(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::EndsReport)),
            vec![report(0, vec![Some(3), Some(0)]), report(1, vec![Some(1)])],
            |key: usize| parsed.get(key),
            |_, _| 0,
            (call, NO_HOLDER_LINES),
        )
    };
    let loads = walk(&held);
    assert_eq!(loads.load(3), shown_at(2, ShownBy::Holder, 1));
    assert_eq!(loads.load(0), shown_at(1, ShownBy::Holder, 1));
    assert_eq!(loads.written_holder(0), Some((h, 1)));
}

// Line PS, PS15b-5 (review r4, B6): one report read one by one shows V, whose own record's second
// line holds U's id; after it the PSSM reads U, which no row shows (beyond `-max_target_seqs`). The
// held report loads V where it is made, at the epilog, after the PSSM's read, which gives U itself.
#[test]
fn a_pssm_read_before_the_held_report_is_made_gives_the_subject_itself() {
    let v = DbSequence::of_unrestricted(0);
    let parsed: Vec<ParsedSubject> = vec![
        lines(vec![vec![gb("VV000001", 1)], vec![gb("UU000001", 1)]]).in_database(v),
        sequence(vec![gb("UU000001", 1)], 1),
    ];
    let walk = |call: &CallReads| {
        HitLoads::of_call(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::EndsReport)),
            vec![(
                ReportRead {
                    one_by_one: true,
                    batch: Some(0),
                    prefetch_fails: false,
                },
                ReportKeys::Entries(vec![Some(0)]),
            )],
            |key: usize| parsed.get(key),
            |_, _| 0,
            (call, NO_HOLDER_LINES),
        )
    };
    let held = CallReads {
        held: true,
        epilog: true,
        after: vec![vec![1]],
        ..CallReads::default()
    };
    let loads = walk(&held);
    assert_eq!(loads.load(0), HitLoad::Loaded);
    assert_eq!(loads.read_after(0, 1), None);
}

/// The `Hit` of `subject` that the call before handed on (`CallReads::held_in`).
fn handed_on(subject: &ParsedSubject, ordinal: u32) -> crate::report::db_subject::HeldHit {
    crate::report::db_subject::HeldHit {
        subject: Some(std::sync::Arc::new(subject.clone())),
        ordinal,
        written: None,
        joined: Vec::new(),
    }
}

/// The loads of one call of a held report (`CallReads::held`, made at the epilog) whose reports
/// `reports` (batch, keys) read one by one, with the reads `after` each and the `Hit`s `held_in`
/// handed on by the call before, of a query batch other than these reports' (no record's scope).
fn held_call_loads(
    parsed: &[ParsedSubject],
    reports: &[(usize, Vec<usize>)],
    (after, held_in): (Vec<Vec<usize>>, Vec<crate::report::db_subject::HeldHit>),
) -> HitLoads {
    let reports = reports.iter().map(|(batch, keys)| {
        (
            ReportRead {
                one_by_one: true,
                batch: Some(*batch),
                prefetch_fails: false,
            },
            ReportKeys::Entries(keys.iter().copied().map(Some).collect()),
        )
    });
    HitLoads::of_call(
        LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::EndsReport)),
        reports,
        |key: usize| parsed.get(key),
        |_, _| 0,
        (
            &CallReads {
                held: true,
                epilog: true,
                after,
                held_in,
                ..CallReads::default()
            },
            NO_HOLDER_LINES,
        ),
    )
}

// Line WQA, D63-presort-join (as NCBI's rows `db.d63pj.psiblast.dual.*`): a `Hit` of a held report
// that a call hands on keeps its joined subjects that are Bioseqs of their own (not a copy of the
// joined one's record, 3), and the call that makes the report loads each after the `Hit`'s first,
// by its own Seq-align id: a lookup that throws there is its own answer, which leaves the `Hit`'s
// and the report as they are; where the first's throw fails the report, none loads.
#[test]
fn a_hit_handed_on_loads_its_joined_subjects_where_its_report_is_made() {
    let pdb =
        |chain: Option<&str>| pdb_id("1ABC", chain.map(|c| i32::from(c.as_bytes()[0])), chain);
    let throws = || {
        Some(FoundInstead::ThrowsOnId(
            crate::ncbi_exception::NcbiException::new(
                crate::seqdb::isam::OBJECT_ID_GET_ID,
                "Invalid choice selection",
            ),
        ))
    };
    let parsed: Vec<ParsedSubject> = vec![
        sequence(vec![pdb(None)], 0),
        sequence(vec![pdb(Some("A"))], 1).found_instead(throws()),
        sequence(vec![gb("AAA00003", 1)], 2),
        sequence(vec![pdb(Some("A"))], 3).found_instead(throws()),
    ];
    let subject = |key: usize| parsed.get(key);
    assert_eq!(own_bioseqs((0, &[0, 1, 3, 2]), &subject), [1, 2]);
    assert!(own_bioseqs((1, &[1, 3]), &subject).is_empty());
    let later = HitLoads::of_call(
        LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::EndsReport)),
        [(
            ReportRead {
                one_by_one: true,
                batch: Some(0),
                prefetch_fails: false,
            },
            ReportKeys::Entries(vec![Some(0), Some(1), Some(3), Some(2)]),
        )],
        subject,
        |_, _| 0,
        (
            &CallReads {
                held: true,
                later: true,
                ..CallReads::default()
            },
            NO_HOLDER_LINES,
        ),
    );
    assert_eq!(later.held_out(), [HeldKey::Key(0), HeldKey::Key(2)]);
    assert_eq!(later.held_out_joined(0), [1]);
    assert!(later.held_out_joined(1).is_empty());
    assert_eq!(later.load(1), HitLoad::Throws);
    // The call that makes the report.
    let handed = |first: usize, joined: usize| HeldHit {
        joined: vec![handed_on(&parsed[joined], joined as u32)],
        ..handed_on(&parsed[first], first as u32)
    };
    let made = held_call_loads(&parsed, &[(0, vec![2])], (Vec::new(), vec![handed(0, 1)]));
    assert_eq!(made.carried(0), HitLoad::Loaded);
    assert_eq!(made.carried_joined(0), [HitLoad::Throws]);
    assert!(made.held_failure().is_none());
    let failed = held_call_loads(&parsed, &[(0, vec![2])], (Vec::new(), vec![handed(1, 0)]));
    assert_eq!(failed.carried(0), HitLoad::Throws);
    assert!(failed.held_failure().is_some() && failed.carried_joined(0).is_empty());
}

// Line WQA, D63-presort-join (NCBI's rows `db.d63pj.psiblast.qjoin.*`): the HSPs of a held `Hit`
// look each joined subject up by its own Seq-align id. Where the scope finds the `Hit`'s first (0)
// as a query and not the joined one (1, whose lookup throws), the joined one loads and throws;
// where the scope finds the joined one, nothing of it loads and nothing throws, whatever the first
// does. For a call's own `Hit` at the epilog, handed on in the batch's scope and handed on after
// the batch's drop, and for a carried `Hit` where its report is made or handed on.
#[test]
fn a_held_hits_joined_subject_loads_unless_the_scope_finds_it_itself() {
    let pdb =
        |chain: Option<&str>| pdb_id("1ABC", chain.map(|c| i32::from(c.as_bytes()[0])), chain);
    let throws = Some(FoundInstead::ThrowsOnId(
        crate::ncbi_exception::NcbiException::new(
            crate::seqdb::isam::OBJECT_ID_GET_ID,
            "Invalid choice selection",
        ),
    ));
    let parsed: Vec<ParsedSubject> = vec![
        sequence(vec![pdb(None)], 0),
        sequence(vec![pdb(Some("A"))], 1).found_instead(throws),
        sequence(vec![gb("AAA00003", 1)], 2),
    ];
    let walk = |keys: &[usize], call: &CallReads| {
        HitLoads::of_call(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::EndsReport)),
            [(
                ReportRead {
                    one_by_one: true,
                    batch: Some(0),
                    prefetch_fails: false,
                },
                ReportKeys::Entries(keys.iter().copied().map(Some).collect()),
            )],
            |key: usize| parsed.get(key),
            |_, _| 0,
            (call, NO_HOLDER_LINES),
        )
    };
    let held = CallReads {
        held: true,
        ..CallReads::default()
    };
    // The call's own `Hit` [0, 1], with the subjects `found` that the making's scope finds.
    let epilog = |found: &[usize]| CallReads {
        epilog: true,
        held_found: found.iter().map(|&key| (1, HeldKey::Key(key))).collect(),
        ..held.clone()
    };
    let kept = |found: &[usize]| CallReads {
        later: true,
        found: found.iter().map(|&key| (0, key)).collect(),
        ..held.clone()
    };
    let dropped = |found: &[usize]| CallReads {
        later: true,
        dropped: true,
        later_found: found.iter().map(|&key| HeldKey::Key(key)).collect(),
        ..held.clone()
    };
    let makings: [(&str, &dyn Fn(&[usize]) -> CallReads); 3] =
        [("epilog", &epilog), ("kept", &kept), ("dropped", &dropped)];
    for (name, making) in makings {
        let first = walk(&[0, 1], &making(&[0]));
        assert_eq!(first.load(1), HitLoad::Throws, "{name}: first found");
        assert_ne!(first.load(0), HitLoad::Throws, "{name}: first found");
        for found in [&[1][..], &[0, 1]] {
            let loads = walk(&[0, 1], &making(found));
            assert_ne!(loads.load(1), HitLoad::Throws, "{name}: {found:?} found");
            assert!(loads.thrown(1).is_none(), "{name}: {found:?} found");
        }
    }
    for making in [&epilog as &dyn Fn(&[usize]) -> CallReads, &dropped] {
        let loads = walk(&[0, 1], &making(&[1]));
        assert_eq!(loads.load(0), HitLoad::Loaded);
        assert_eq!(loads.load(1), HitLoad::Unread);
        assert_eq!(walk(&[0, 1], &making(&[0])).load(0), HitLoad::Unread);
    }
    // The carried `Hit` 0 with its joined subject 1: made at the arrival of report 0, or handed on
    // again where that report joins the held one.
    let carried = || CallReads {
        held_in: vec![HeldHit {
            joined: vec![handed_on(&parsed[1], 1)],
            ..handed_on(&parsed[0], 0)
        }],
        ..held.clone()
    };
    let made = CallReads {
        epilog: true,
        held_found: [(0, HeldKey::Carried(0))].into(),
        ..carried()
    };
    let handed = CallReads {
        later: true,
        joins: vec![true],
        later_found: [HeldKey::Carried(0)].into(),
        ..carried()
    };
    for call in [made, handed] {
        let loads = walk(&[2], &call);
        assert_eq!(loads.carried_joined(0), [HitLoad::Throws], "{call:?}");
        assert!(loads.held_failure().is_none());
        let found = CallReads {
            joined_found: [(0, 0)].into(),
            ..call
        };
        let loads = walk(&[2], &found);
        assert_eq!(loads.carried_joined(0), [HitLoad::Unread], "{found:?}");
    }
    let first_loads = CallReads {
        epilog: true,
        joined_found: [(0, 0)].into(),
        ..carried()
    };
    let loads = walk(&[2], &first_loads);
    assert_eq!(loads.carried(0), HitLoad::Loaded);
    assert_eq!(loads.carried_joined(0), [HitLoad::Unread]);
}

// Line PS, PS15b-5 (review r5-2, F2): X (`gb|UU000001.1|`) was a `Hit` of the query before, handed
// on; this query's report shows U (`gb|UU000001|`, which matches X's id weakly), then the PSSM
// reads U. NCBI makes the held report at this query's arrival and loads X in this query's scope,
// so the PSSM's read of U finds X (a weak match). Where U's id is X's own, the read finds X by it.
// A library call that writes another format too refuses this shape (`FormatThrow::Refused`,
// `HitLoads::unordered`), which `tests/library_api.rs` tests through the library's entry.
#[test]
fn a_pssm_read_finds_a_hit_handed_on_where_the_held_report_is_made() {
    let x = DbSequence::of_unrestricted(0);
    let record = sequence(vec![gb("UU000001", 1)], 0);
    let held_in = || vec![handed_on(&record, 0)];
    let weak = vec![
        record.clone(),
        sequence(vec![gb_unversioned("UU000001")], 1),
    ];
    let held = held_call_loads(&weak, &[(0, vec![1])], (vec![vec![1]], held_in()));
    assert_eq!(
        held.read_after(0, 1),
        Some(ShownInstead::new(Some(x), ShownBy::Weak, 0))
    );
    let exact = vec![record.clone(), sequence(vec![gb("UU000001", 1)], 1)];
    let read = held_call_loads(&exact, &[(0, Vec::new())], (vec![vec![1]], held_in()))
        .read_after(0, 1)
        .map(|read| (read.holder(), read.by()));
    assert_eq!(read, Some((Some(x), ShownBy::Holder)));
}

// Line PS, PS15b-5 (review r5-2, F2's question): NCBI's formatter empties the scope after each
// query batch (`ResetScopeHistory`); the loader's `m_Ids` stay. A call of two reports, each read
// one by one: the first shows V (`gb|UU000001.1|`); after the second, the PSSM reads U
// (`gb|UU000001|`). NCBI makes V's `Hit` at the second report's arrival, in its batch's scope, and
// finds V for U (a weak match), whether the second report is of another batch or of the same.
#[test]
fn a_held_report_loads_its_hits_in_the_scope_of_the_arrival_that_makes_it() {
    let v = DbSequence::of_unrestricted(0);
    let parsed = vec![
        sequence(vec![gb("UU000001", 1)], 0),
        sequence(vec![gb_unversioned("UU000001")], 1),
    ];
    let after = || (vec![Vec::new(), vec![1]], Vec::new());
    let weak_v = Some(ShownInstead::new(Some(v), ShownBy::Weak, 0));
    for second in [1, 0] {
        let loads = held_call_loads(&parsed, &[(0, vec![0]), (second, Vec::new())], after());
        assert_eq!(loads.read_after(1, 1), weak_v, "second batch {second}");
    }
}

// Line PS, PS15b-5 (review r5-2, F1): H's report shows H, whose second line holds U's id, and U's
// lookup gives H's record. After the report the PSSM reads U: its lookup gives H's Bioseq, whose
// letters it reads through U's lookup (`HitLoad::Loaded`): answered, not refused.
#[test]
fn a_held_call_answers_a_pssm_read_from_the_lookups_holder() {
    let h = DbSequence::of_unrestricted(0);
    let record = lines(vec![vec![gb("HH000001", 1)], vec![gb("UU000001", 1)]]).in_database(h);
    let u = sequence(vec![gb("UU000001", 1)], 1);
    let keys = u.shown_keys(&record.set, h);
    let u = u.resolved(ScopeResolution {
        found: Some(FoundInstead::Sequence(h)),
        gives: Some(h),
        gives_keys: Some(keys),
        gives_build: GivenBuild::Bioseq,
        ..ScopeResolution::default()
    });
    let parsed = vec![record, u];
    let loads = held_call_loads(&parsed, &[(0, vec![0])], (vec![vec![1]], Vec::new()));
    assert_eq!(loads.load(0), HitLoad::Loaded);
    assert_eq!(loads.read_after(0, 1), None);
}

// Line PS, PS15b-5 (fixer 10, a query's rounds): round 1 shows H (`gb|UU000001.1|`), a `Hit` of
// the held report, which the round hands on; then its PSSM reads P (`gb|UU000001.2|`). Round 2's
// PSSM reads X (`gb|UU000001|`, which H's and P's ids both match weakly) in the query's scope
// before round 2 makes the held report: the run's record holds P alone (round 1's read), so the
// read finds P.
#[test]
fn a_held_rounds_pssm_read_finds_the_record_that_the_round_before_left() {
    let p = DbSequence::of_unrestricted(1);
    let parsed = [
        sequence(vec![gb("UU000001", 1)], 0),
        sequence(vec![gb("UU000001", 2)], 1),
        sequence(vec![gb_unversioned("UU000001")], 2),
    ];
    let walk = |before: LoadsBefore, keys: Vec<usize>, call: &CallReads| {
        let read = ReportRead {
            one_by_one: true,
            batch: Some(0),
            prefetch_fails: false,
        };
        HitLoads::of_call(
            before,
            Some(RunThrow::every_row(AfterThrow::EndsReport)),
            [(
                read,
                ReportKeys::Entries(keys.into_iter().map(Some).collect()),
            )],
            |key: usize| parsed.get(key),
            |_, _| 0,
            (call, NO_HOLDER_LINES),
        )
    };
    let round = |after: usize, held_in: Vec<HeldHit>| CallReads {
        held: true,
        later: true,
        joins: vec![!held_in.is_empty()],
        after: vec![vec![after]],
        held_in,
        ..CallReads::default()
    };
    let loads = walk(LoadsBefore::none(), vec![0], &round(1, Vec::new()));
    assert_eq!(loads.held_out(), [HeldKey::Key(0)]);
    // The run's record after round 1: its PSSM's read of P.
    let before = recorded(0, &[&parsed[1]], Some(0), false);
    let second = round(2, vec![handed_on(&parsed[0], 0)]);
    assert_eq!(
        walk(before, Vec::new(), &second).read_after(0, 2),
        Some(ShownInstead::new(Some(p), ShownBy::Weak, 0))
    );
}

// Line PS, PS15b-5 (review r4, N-c): a held report's `Hit` whose load throws writes no holder for
// its subject (`HitLoads::note_own`), where the call makes the report (`make_held`) and where it
// hands the report on and makes its bytes as that load would give them (`hand_held_on`): a holder
// that an earlier load noted for the subject is no longer written.
#[test]
fn a_held_hit_handed_on_whose_load_throws_writes_no_holder() {
    let h = DbSequence::of_unrestricted(1);
    let parsed = [ParsedSubject::new(one_defline(vec![gb("XX000001", 1)]))
        .unwrap()
        .found_instead(Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        ))))];
    let walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.made_later(true).load(&parsed[0]), HitLoad::Throws);
    let mut loads = HitLoads::default();
    let none = rustc_hash::FxHashSet::default();
    loads.note_shown(0, ShownInstead::new(Some(h), ShownBy::Holder, 1), &none);
    assert_eq!(loads.written.get(&0), Some(&Some((h, 1))));
    let mut pending = vec![(HeldKey::Key(0), vec![0])];
    let mut passed = rustc_hash::FxHashSet::default();
    loads.hand_held_on(
        (&mut pending, HeldQuery::InScope),
        (
            Some(RunThrow::every_row(AfterThrow::EndsRun)),
            &CallReads::default(),
        ),
        &walk,
        &|key: usize| parsed.get(key),
        (&none, &mut passed),
    );
    assert!(loads.throws.contains_key(&0));
    assert_eq!(loads.written.get(&0), Some(&None));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-418
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:459-510
// Line PS, PS-DLTX-S2: each `Hit` of an XML2 or JSON report loads its own Seq-align id in its own
// `catch`, the held report's too. Where only the build of a subject's Bioseq throws (its length
// read after the `catch`), the `Hit` writes NCBI's caught form and the next `Hit` loads (another
// such subject is caught again: probe `qxb.dualx.15`, Hit 3 written as `{"id": "pdb|1AB1|A"}`); a
// lookup's throw fails the report and no later `Hit` loads (`AfterThrow::ends_report`). One rule
// where the call makes the report (`make_held`) and where it hands it on (`hand_held_on`).
#[test]
fn a_held_hit_whose_bioseq_build_throws_leaves_the_later_hits_to_load() {
    let dual = |mol: &str, ordinal: u32| {
        sequence(
            vec![pdb_id(mol, Some(321), None), pdb_id(mol, Some(65), None)],
            ordinal,
        )
    };
    let plain = |accession: &str, ordinal: u32| sequence(vec![gb(accession, 1)], ordinal);
    let failed = sequence(vec![gb("AAA00002", 1)], 1).found_instead(Some(FoundInstead::Failed(
        LookupFailure::ncbi(crate::seqdb::tax_files::NO_ACCESSION_INFO),
    )));
    // Outfmt 15 (`FormatThrow::of`): a lookup's throw ends the report, the Bioseq's build's alone
    // writes the `Hit`.
    let run = RunThrow {
        bioseq_after: AfterThrow::WritesHit,
        ..RunThrow::every_row(AfterThrow::EndsReport)
    };
    let caught = vec![dual("1AB1", 0), plain("AAA00001", 1), dual("1AB2", 2)];
    let failing = vec![dual("1AB1", 0), failed, plain("AAA00003", 2)];
    assert!(caught[0].bioseq_load_throws() && caught[2].bioseq_load_throws());
    assert!(!failing[1].bioseq_load_throws() && failing[1].lookup_throws().is_some());
    let held = CallReads {
        held: true,
        epilog: true,
        ..CallReads::default()
    };
    // The query's report, read one by one, is made at the epilog.
    let made = |parsed: &[ParsedSubject]| {
        HitLoads::of_call(
            LoadsBefore::none(),
            Some(run),
            vec![(
                ReportRead {
                    one_by_one: true,
                    batch: Some(0),
                    prefetch_fails: false,
                },
                ReportKeys::Entries(vec![Some(0), Some(1), Some(2)]),
            )],
            |key: usize| parsed.get(key),
            |_: usize, _: usize| 0,
            (&held, NO_HOLDER_LINES),
        )
    };
    let loads = made(&caught);
    assert_eq!(
        loads.made(),
        &[HeldMade {
            at: 1,
            hits: vec![HeldKey::Key(0), HeldKey::Key(1), HeldKey::Key(2)],
            answers: vec![HitLoad::Throws, HitLoad::Loaded, HitLoad::Throws],
            thrown: None,
            exception: None,
            made_first: false,
        }]
    );
    assert!(loads.thrown(0).is_some() && loads.thrown(2).is_some());
    assert_eq!(loads.load(2), HitLoad::Throws);
    assert!(!loads.run_ended() && loads.held_failure().is_none());
    let loads = made(&failing);
    assert_eq!(loads.made()[0].thrown, Some(1));
    assert_eq!(loads.made()[0].exception, failing[1].lookup_throws());
    assert_eq!(
        loads.made()[0].answers,
        vec![HitLoad::Throws, HitLoad::Throws]
    );
    assert_eq!(loads.load(2), HitLoad::Unread);
    // Handed on: the same loads in the later call's walk.
    let walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    let none = rustc_hash::FxHashSet::default();
    let handed = |parsed: &[ParsedSubject]| {
        let mut loads = HitLoads::default();
        let mut pending: Vec<_> = (0..3).map(|key| (HeldKey::Key(key), vec![key])).collect();
        let mut passed = rustc_hash::FxHashSet::default();
        loads.hand_held_on(
            (&mut pending, HeldQuery::InScope),
            (Some(run), &CallReads::default()),
            &walk,
            &|key: usize| parsed.get(key),
            (&none, &mut passed),
        );
        (loads, passed)
    };
    let (loads, passed) = handed(&caught);
    assert!(loads.throws.contains_key(&0) && loads.throws.contains_key(&2));
    assert!(passed.is_empty());
    let (loads, passed) = handed(&failing);
    assert!(loads.throws.contains_key(&0) && loads.throws.contains_key(&1));
    assert!(!loads.throws.contains_key(&2) && passed.contains(&2));
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:513-515
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297 (cited at
// `ParsedSubject::hidden_by_query`)
// Line PS item PS-FQB-O3, row `db.fqb.o3.ps.pf0.np.it1.6` (NCBI BLAST+ 2.17.0, psiblast
// `-parse_deflines`, the prefetch off, outfmt 6): psiblast reads one query per batch, and the
// scope of the batch of the query that holds the dual record's Seq-align id finds it as a query
// (`CallReads::found`) and asks no loader for it, while the other query's report loads it and its
// Bioseq's build throws. The subject's throw (`HitLoads::thrown`, by subject alone) is that other
// report's: the default table writes the catch's row there and the found query's rows in the
// report whose scope finds it (`HitLoads::thrown_in`), in either order of the two queries.
#[test]
fn a_subject_found_in_one_report_throws_only_in_the_report_that_loads_it() {
    let parsed = [sequence(
        vec![
            pdb_id("1AB1", Some(321), None),
            pdb_id("1AB1", Some(65), None),
        ],
        0,
    )];
    assert!(parsed[0].bioseq_load_throws());
    let read = |batch: usize| ReportRead {
        one_by_one: true,
        batch: Some(batch),
        prefetch_fails: false,
    };
    // The report (0 or 1) whose scope finds the subject.
    for found in [0, 1] {
        let call = CallReads {
            found: [(found, 0)].into_iter().collect(),
            ..CallReads::default()
        };
        let loads = HitLoads::of_call(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::WritesRow)),
            [(read(0), vec![Some(0)]), (read(1), vec![Some(0)])],
            |key: usize| parsed.get(key),
            |_: usize, _: usize| 0,
            (&call, NO_HOLDER_LINES),
        );
        let loads_it = 1 - found;
        assert!(loads.thrown(0).is_some(), "found in report {found}");
        assert!(loads.found(found, 0) && !loads.found(loads_it, 0));
        assert!(
            loads.thrown_in(found, 0).is_none(),
            "found in report {found}"
        );
        assert_eq!(
            loads.thrown_in(loads_it, 0),
            loads.thrown(0),
            "found in report {found}"
        );
        assert!(!loads.run_ended(), "found in report {found}");
    }
}

// Line PS, PS15b-5 (fix 3): psiblast's first round of `-num_iterations 2` hands its held report on
// to the second round (`HitLoads::hand_held_on`) and makes its bytes as the `Hit`'s load would give
// them then: where neither the scope's cache nor the loader's registrant gives anything for T's
// id, T's own lookup gives S, whose second line holds that id, and S's record is written for T, as
// with `-num_iterations 1`, where the epilog's load makes the same report.
#[test]
fn a_held_report_handed_on_writes_the_holder_that_its_lookup_gives() {
    let s = DbSequence::of_unrestricted(0);
    let s_record = lines(vec![vec![gb("SB000001", 1)], vec![gb("TT000001", 1)]]).in_database(s);
    let t = sequence(vec![gb("TT000001", 1)], 1);
    let t_keys = t.shown_keys(&s_record.set, s);
    let t = t.resolved(ScopeResolution {
        found: Some(FoundInstead::Sequence(s)),
        gives: Some(s),
        gives_keys: Some(t_keys),
        gives_build: GivenBuild::Bioseq,
        ..ScopeResolution::default()
    });
    let parsed = |key: usize| match key {
        1 => Some(&t),
        _ => None,
    };
    let read = ReportRead {
        one_by_one: true,
        batch: Some(0),
        prefetch_fails: false,
    };
    let later = CallReads {
        held: true,
        later: true,
        ..CallReads::default()
    };
    let loads = HitLoads::of_call(
        LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::EndsReport)),
        [(read, vec![Some(1)])],
        parsed,
        |_, _| 0,
        (&later, NO_HOLDER_LINES),
    );
    assert!(loads.made().is_empty());
    assert_eq!(loads.held_out(), &[HeldKey::Key(1)]);
    assert_eq!(loads.load(1), shown_at(0, ShownBy::Holder, 1));
    assert_eq!(loads.written_holder(1), Some((s, 1)));
}

// Line PS, PS15b-5 (fix 24): deltablast's two queries in one batch against `-db "vA vB"`, where
// vA's A has the id X (`gb|AA000001.1|`) and vB's B has the id Y on its first line and X on its
// second: the second query's call holds its report of B, then A, at the batch's end, and the
// epilog makes it after NCBI's loop drops the batch from the scope (`CallReads::dropped`). There
// B's load registers both of its ids with the loader, and A's load by X finds B, whose record the
// call writes for A; where the batch's scope stays (the first query's load of A cached X), A's
// load finds A. The call that hands the report on makes its bytes in that scope
// (`HitLoads::hand_held_on`, `ScopeWalk::made_later`), not in its own walk's (which wrote A's
// record for A and the epilog refused it).
#[test]
fn a_held_report_handed_on_past_its_batch_writes_what_a_scope_of_its_own_gives() {
    let a = sequence(vec![gb("AA000001", 1)], 0);
    let b_sequence = DbSequence::of_unrestricted(1);
    let b = lines(vec![vec![gb("BB000001", 1)], vec![gb("AA000001", 1)]]).in_database(b_sequence);
    let parsed = |key: usize| match key {
        0 => Some(&a),
        1 => Some(&b),
        _ => None,
    };
    let read = ReportRead {
        one_by_one: true,
        batch: Some(0),
        prefetch_fails: false,
    };
    let loads = |dropped: bool| {
        let call = CallReads {
            held: true,
            later: true,
            dropped,
            ..CallReads::default()
        };
        HitLoads::of_call(
            // The batch's scope after the first query's report, which loaded A.
            recorded(0, &[&a], Some(0), false),
            Some(RunThrow::every_row(AfterThrow::EndsReport)),
            [(read, vec![Some(1), Some(0)])],
            parsed,
            |_, _| 0,
            (&call, NO_HOLDER_LINES),
        )
    };
    let dropped = loads(true);
    assert!(dropped.made().is_empty());
    assert_eq!(dropped.held_out(), &[HeldKey::Key(1), HeldKey::Key(0)]);
    assert_eq!(
        dropped.written_holder(0).map(|(holder, _)| holder),
        Some(b_sequence)
    );
    assert_eq!(dropped.written_holder(1), None);
    let kept = loads(false);
    assert_eq!(kept.held_out(), &[HeldKey::Key(1), HeldKey::Key(0)]);
    assert_eq!(kept.written_holder(0), None);
    assert_eq!(kept.written_holder(1), None);
}

// PS15b-5 (review r7-3, B1): A (`gb|AA000001.1|`, X) was the `Hit` of the query before, handed on;
// this call's batch prefetches B, which holds X on its second line. Where a result of another
// database made the held report before that prefetch (deltablast's domain section with rounds,
// `CallReads::held_made_first`), A's load by X comes as the walk enters the batch and finds A,
// as the call that handed it on made its bytes (`HitLoads::hand_held_on`); made at the arrival
// after the prefetch, it does not.
#[test]
fn a_held_report_made_before_the_prefetch_loads_its_hits_before_it() {
    let a = sequence(vec![gb("AA000001", 1)], 0);
    let b = lines(vec![vec![gb("BB000001", 1)], vec![gb("AA000001", 1)]])
        .in_database(DbSequence::of_unrestricted(1));
    let parsed = |key: usize| match key {
        0 => Some(&a),
        1 => Some(&b),
        _ => None,
    };
    let read = ReportRead {
        one_by_one: false,
        batch: Some(1),
        prefetch_fails: false,
    };
    let loads = |held_made_first: bool| {
        let call = CallReads {
            held: true,
            epilog: true,
            held_in: vec![handed_on(&a, 0)],
            held_made_first,
            ..CallReads::default()
        };
        HitLoads::of_call(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::EndsReport)),
            [(read, vec![Some(1)])],
            parsed,
            |_, _| 0,
            (&call, NO_HOLDER_LINES),
        )
    };
    let first = loads(true);
    assert_eq!(first.carried(0), HitLoad::Loaded);
    assert_eq!(first.made()[0].at, 0);
    assert!(first.reaches(0) && first.prefetches(0));
    assert_ne!(loads(false).carried(0), HitLoad::Loaded);
}

// PS15b-5 (rows `k9.*.q1N2.*.pd.*`): deltablast's batches [q1] and [qN, q2], qN without hits.
// q1's `Hit` A (`gb|AA000001.1|`, X) is handed on; NCBI's one prefetch of the second batch, before
// its first report, loads q2's B (which holds X on its second line), and qN's arrival then makes
// q1's report, whose load of X finds B. qN's call, with no subject of its own, takes the batch's
// pass (`CallReads::batch_pass`) in its walk before it makes the held report; without the pass
// A's load finds A.
#[test]
fn a_call_without_subjects_takes_its_batchs_pass_before_the_held_report() {
    let a = sequence(vec![gb("AA000001", 1)], 0);
    let b = lines(vec![vec![gb("BB000001", 1)], vec![gb("AA000001", 1)]])
        .in_database(DbSequence::of_unrestricted(1));
    let read = ReportRead {
        one_by_one: false,
        batch: Some(1),
        prefetch_fails: false,
    };
    let loads = |pass: bool| {
        let call = CallReads {
            held: true,
            epilog: true,
            held_in: vec![handed_on(&a, 0)],
            batch_pass: if pass {
                vec![(1, std::sync::Arc::new(b.clone()))]
            } else {
                Vec::new()
            },
            ..CallReads::default()
        };
        HitLoads::of_call(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::EndsReport)),
            [(read, Vec::<Option<usize>>::new())],
            |_| None,
            |_, _| 0,
            (&call, NO_HOLDER_LINES),
        )
    };
    let taken = loads(true);
    assert_eq!(taken.batch_pass().len(), 1);
    assert_eq!(taken.made()[0].at, 0);
    assert_ne!(taken.carried(0), HitLoad::Loaded);
    assert_eq!(loads(false).carried(0), HitLoad::Loaded);
}

// PS15b-5 (rows `k5.*.q21.it0.*.pd.e1`): deltablast's batch [q2, q1], whose round 1 NCBI prefetches
// in one pass of the batch's results in `CSeq_id_Handle`'s order. q2's result is B (`gb|BB000003.1|`,
// which holds A's id on its second line), q1's A (`gb|AA000001.1|`): A's id comes first (its
// packed number 1 before B's 3, as `ref|NP_100001.1|` before `ref|NP_300001.1|` in the rows), finds
// A and stays in the batch's scope, and q1's report (made after q2's prefetch in that scope) writes
// A. The first call's walk takes the later call's subjects (`CallReads::batch_pass`) into its
// prefetch, and its note gives the later call A; without them the note held B for A's id. Where
// the two ids have one packed number (`gb|BB000001.1|`), NCBI orders them by their infos'
// addresses: where its prefetch made both handles (deltablast's one round,
// `CallReads::pass_made`), in `CSeq_id::CompareOrdered` order, so A's id comes first, finds A and
// stays in the batch's scope, and the later call's read of A's id in that scope writes A;
// elsewhere LOSAT does not know that order (`ScopeWalk::bulk_ties`) and the later call's load is
// not written as A's. The later call here is not held: in the frozen row of this batch,
// `db.ps15b5.tie.g1.AB.q21.it1.pd.16`, q1's report is held to the run's end, not made in the
// batch's scope, and there NCBI writes B's record, as LOSAT does; in
// `db.ps15b5.tie.r1.BA.q12.it1.pd.15` (the same with RefSeq ids, queries q1 then q2) q1's held
// report is made at q2's result, in the batch's scope, and NCBI writes A's record. With the ids
// swapped (A `gb|BB000001.1|`, B `gb|AA000001.1|` holding A's id on its second line; the last two
// assertions, queries q2 then q1) B's id comes first, its blob registers A's id, and the later
// call writes B. In the frozen row of those ids with queries q1 then q2,
// `db.ps15b5.tie.s1.AB.q12.it1.pd.16`, q1's held report is made at q2's result, in the batch's
// scope, and NCBI writes B's record where the queries' order would give A: the order is the ids',
// not the queries'.
#[test]
fn the_batchs_first_call_prefetches_the_later_calls_subjects_in_one_pass() {
    let later_load = |pass: bool, own: &str| later_pass_load(pass, false, "AA000001", own);
    assert_eq!(later_load(true, "BB000003"), HitLoad::Loaded);
    assert_ne!(later_load(false, "BB000003"), HitLoad::Loaded);
    assert_ne!(later_load(true, "BB000001"), HitLoad::Loaded);
    assert_eq!(
        later_pass_load(true, true, "AA000001", "BB000001"),
        HitLoad::Loaded
    );
    let holder = DbSequence::of_unrestricted(1);
    assert!(matches!(
        later_pass_load(true, true, "BB000001", "AA000001"),
        HitLoad::Shown(shown) if shown.holder() == Some(holder) && shown.by() != ShownBy::Order
    ));
    assert_ne!(
        later_pass_load(true, false, "BB000001", "AA000001"),
        HitLoad::Loaded
    );
}

/// The load of A (`gb|<a>.1|`) by the later call of a batch whose first call reports B
/// (`gb|<own>.1|`, which holds A's id on its second line), with the later call's subjects in the
/// first call's prefetch (`pass`) and that prefetch making their handles (`made`).
fn later_pass_load(pass: bool, made: bool, a: &str, own: &str) -> HitLoad {
    let b =
        lines(vec![vec![gb(own, 1)], vec![gb(a, 1)]]).in_database(DbSequence::of_unrestricted(1));
    let a = sequence(vec![gb(a, 1)], 0);
    let read = ReportRead {
        one_by_one: false,
        batch: Some(0),
        prefetch_fails: false,
    };
    let run = || FormatThrow::Writes(RunThrow::every_row(AfterThrow::WritesRow));
    let record: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(ScopeRecord::default()));
    record.write().unwrap().set_keeps_scope(Some(false));
    let call = CallReads {
        batch_pass: if pass {
            vec![(0, std::sync::Arc::new(a.clone()))]
        } else {
            Vec::new()
        },
        pass_made: made,
        ..CallReads::default()
    };
    let (first, walk) = HitLoads::of_noted(
        LoadsBefore::new(&record, Some(0), false),
        run(),
        [(read, vec![Some(1)])],
        |key| (key == 1).then_some(&b),
        |_, _| 0,
        (&call, NO_HOLDER_LINES),
    );
    assert_eq!(first.batch_pass().len(), usize::from(pass));
    assert_eq!(first.load(1), HitLoad::Loaded);
    let noted: Vec<&ParsedSubject> = std::iter::once(&b)
        .chain(
            first
                .batch_pass()
                .iter()
                .map(|(_, subject)| subject.as_ref()),
        )
        .collect();
    record
        .write()
        .unwrap()
        .note_with(0, noted, &first.held_loads(0..1), walk);
    let (later, _) = HitLoads::of_noted(
        LoadsBefore::new(&record, Some(0), false),
        run(),
        [(read, vec![Some(0)])],
        |key| (key == 0).then_some(&a),
        |_, _| 0,
        (&CallReads::default(), NO_HOLDER_LINES),
    );
    later.load(0)
}

// PS15b-5 (fix 2): the call that hands a held report on writes the record that the `Hit`'s own
// lookup gives then (`HitLoads::hand_held_on`, `HeldHit::written`): psiblast's second round of
// `-db "hpP pP"`, whose `Hit` of `ref|NP_100001.1|` in pP gives hpP's `gi|5009|ref|NP_100001.1|`
// loaded before it. Where a later call makes the report, a load that gives that holder by the
// same line writes the same bytes (only its taxonomy texts are checked); another holder or line,
// or the subject itself, does not (fix 3: the subject itself is refused with the words of its own
// lookup where that refuses it, as the same search with one round, else as a load of the holder).
#[test]
fn a_hit_handed_on_is_checked_against_the_record_that_its_call_wrote() {
    let h = DbSequence::of_unrestricted(0);
    let x = sequence(vec![gb("XX000001", 1)], 2);
    let hit = |written: Option<(DbSequence, usize)>| HeldHit {
        subject: Some(std::sync::Arc::new(x.clone())),
        ordinal: 2,
        written,
        joined: Vec::new(),
    };
    let at_h = shown_at(0, ShownBy::Holder, 1);
    // The holder whose record the call wrote, by the same line.
    assert_eq!(
        hit(Some((h, 1))).check_load(at_h, false),
        HeldHitCheck::Texts
    );
    // Another line or holder, one that LOSAT does not know, or none written: refused as before.
    for written in [
        Some((h, 0)),
        Some((DbSequence::of_unrestricted(1), 1)),
        None,
    ] {
        assert_eq!(
            hit(written).check_load(at_h, false),
            HeldHitCheck::Fetched(at_h)
        );
    }
    let ordered = shown(Some(0), ShownBy::Order);
    assert_eq!(
        hit(Some((h, 1))).check_load(ordered, false),
        HeldHitCheck::Fetched(ordered)
    );
    let refused = HitLoad::Refused(ThrowRefusal::Mixed);
    assert_eq!(
        hit(None).check_load(refused, false),
        HeldHitCheck::Fetched(refused)
    );
    // The subject itself, where the call wrote the holder's record: refused as a load of that
    // holder (a sequence that also holds its id), never written apart unseen; or as the call
    // wrote it.
    assert_eq!(
        hit(Some((h, 1))).check_load(HitLoad::Loaded, false),
        HeldHitCheck::Fetched(shown(Some(0), ShownBy::Holder))
    );
    assert_eq!(
        hit(None).check_load(HitLoad::Loaded, false),
        HeldHitCheck::Nothing
    );
    // Where the subject's own lookup gives another sequence first, the subject's own load:
    // refused as its lookup refuses it, the words of the same search with one round.
    let x_found = x.clone().resolved(ScopeResolution {
        found: Some(FoundInstead::Sequence(DbSequence::of_unrestricted(1))),
        ..ScopeResolution::default()
    });
    let found = HeldHit {
        subject: Some(std::sync::Arc::new(x_found)),
        ..hit(Some((h, 1)))
    };
    assert_eq!(
        found.check_load(HitLoad::Loaded, false),
        HeldHitCheck::Fetched(HitLoad::Loaded)
    );
    // A later `Hit`'s throw fails the report: no record is written; another sequence's blob is
    // checked for its texts.
    assert_eq!(
        hit(Some((h, 1))).check_load(HitLoad::Loaded, true),
        HeldHitCheck::Nothing
    );
    assert_eq!(hit(None).check_load(at_h, true), HeldHitCheck::Texts);
    assert_eq!(
        hit(Some((h, 1))).check_load(refused, true),
        HeldHitCheck::Texts
    );
    // A `Hit` without parsed Seq-ids: every load finds it as itself.
    let unparsed = HeldHit {
        subject: None,
        ..hit(Some((h, 1)))
    };
    assert_eq!(unparsed.check_load(at_h, false), HeldHitCheck::Nothing);
}

// Review 3 of line DBID pfoff-3, N2: a BLASTN call of the library writes several formats with one
// result, though `api::run` makes one search for each hit list size (`search_groups`): its
// refusal of a subject whose lookup throws is the call's, over every format of the call
// (`FormatThrow::of_search` with `ReportOutputs::other_outfmts`), so that the split by
// `-num_descriptions` and `-num_alignments` does not change it; a search keeps its own answer
// where the call does not refuse. BLASTN, BLASTX, TBLASTN and TBLASTX keep this rule: a search of
// theirs gives one answer for all of its formats. BLASTP's programs no longer take it: each format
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
    // (The outfmt 13 search's own answer: a BLAST JSON report's, `xml_hits`.)
    assert_eq!(
        search(&["13"], &["6 qseqid slen"]),
        FormatThrow::Writes(RunThrow {
            bioseq_after: AfterThrow::WritesHit,
            xml_hits: true,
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
    // The loads of a run whose formats refuse give each subject the reason.
    let loads = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        FormatThrow::Refused(ThrowRefusal::Format),
        [(true, vec![Some(0)])],
        |_| Some(&thrown),
        |_, _| 0,
    );
    assert_eq!(loads.load(0), HitLoad::Refused(ThrowRefusal::Format));
    assert!(loads.loaded(0));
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
    let loads = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::WritesRow)),
        [(true, vec![Some(0), Some(1)])],
        |rank| parsed[rank].as_deref(),
        |_, _| 0,
    );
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
    // Every subject loaded (no report reads one by one): both taxids.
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

// Line DBID pssmread (probe `R/pssmread`, reviews 1 and 2): LOSAT's refusals of what
// psiblast's PSSM reads by the Seq-align id (what the scope gets is
// `common::database::scope_bioseq`'s).
#[test]
fn the_pssm_refuses_reads_that_losat_does_not_make_as_ncbi() {
    let subject = ParsedSubject::new(one_defline(vec![gb("AAA00001", 0)])).unwrap();
    let read = |subject: &ParsedSubject| subject.pssm_read();
    assert_eq!(read(&subject), Ok(()));
    assert!(subject.bioseq_holds_alignment_id());
    let other = subject
        .clone()
        .found_instead(Some(FoundInstead::Sequence(DbSequence::of_unrestricted(4))));
    assert_eq!(read(&other), Ok(()));
    for found in [
        FoundInstead::Nothing,
        FoundInstead::ThrowsOnId(crate::ncbi_exception::NcbiException::new(
            crate::seqdb::isam::OBJECT_ID_GET_ID,
            "Error: ... is not a valid ordinal id",
        )),
        FoundInstead::OtherTaxids(DbSequence::of_unrestricted(2)),
        FoundInstead::CopyApart(DbSequence::of_unrestricted(2), CopyApart::Title),
    ] {
        assert_eq!(read(&subject.clone().found_instead(Some(found))), Ok(()));
    }
    // Refused: a lookup failing on a file, and the same record whose read writes other taxonomy
    // texts.
    for found in [
        FoundInstead::Failed(LookupFailure::ncbi("DB contains no accession info.")),
        FoundInstead::CopyApart(DbSequence::of_unrestricted(2), CopyApart::TaxonomyTexts),
    ] {
        assert!(read(&subject.clone().found_instead(Some(found))).is_err());
    }
    // Another holder besides what the lookup gives is the walk's (`ListedTitles::
    // pssm_holds` of BLASTP): a sequence loaded before whose definition line holds the
    // Seq-align id gives its blob for the subject's load, refused with its words.
    let holder = sequence(vec![gb("AAA00006", 1), gb("AAA00001", 0)], 6);
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.load(&holder), HitLoad::Loaded);
    let held = other.clone().in_database(DbSequence::of_unrestricted(1));
    let load = walk.load(&held);
    assert_eq!(load, shown_at(6, ShownBy::Holder, 0));
    assert!(held
        .fetched(false, load)
        .unwrap_err()
        .contains("which database sequence 6 also holds"));
    // Where that sequence is the one the lookup gives first (a copy of its record), the load is
    // the subject's own.
    let copy = held.lookup_gives(Some(DbSequence::of_unrestricted(6)));
    assert_eq!(walk.load(&copy), HitLoad::Loaded);
    // A definition line that the formatters do not find: its Bioseq does not hold the id, and
    // the reasons are what the lookup finds, or the holder's words (review 2, M2).
    let shown_line = lines(vec![
        vec![ParsedSeqId::Local(ObjectId::Id(777))],
        vec![ParsedSeqId::Gi(777)],
    ]);
    assert!(shown_line.unfetchable());
    assert!(!shown_line.bioseq_holds_alignment_id());
    assert_eq!(read(&shown_line), Ok(()));
    let error = shown_line.shown_reason(ShownInstead::unlined(
        Some(DbSequence::of_unrestricted(2)),
        ShownBy::Holder,
    ));
    assert!(
        error.contains("which database sequence 2 also holds"),
        "{error}"
    );
    assert!(!error.contains("formatters do not find"), "{error}");
    // A report's refusal says that NCBI stops where that sequence has no line for the id (row
    // `db.sh1ids.blastp.twogb.b1`), and not where the line is known.
    for (line, stops) in [(NO_LINE, true), (1, false)] {
        let shown = ShownInstead::new(Some(DbSequence::of_unrestricted(2)), ShownBy::Holder, line);
        let error = shown_line
            .fetched(false, HitLoad::Shown(shown))
            .unwrap_err();
        assert!(error.contains("which database sequence 2 also holds"));
        assert_eq!(error.contains("NCBI BLAST+ 2.17.0 stops"), stops, "{error}");
    }
    let failed = shown_line.found_instead(Some(FoundInstead::Failed(LookupFailure::ncbi(
        "no accession info",
    ))));
    assert!(read(&failed)
        .unwrap_err()
        .contains("whose lookup in the database fails"));
}

// Line DBID weakbatch (probe w0): NCBI's scope matches a Seq-align id weakly only where the
// formatters read the batch's subjects one by one, its prefetch off; the prefetch loads each
// subject by its own id.
#[test]
fn a_weak_match_is_refused_only_where_the_batch_reads_one_by_one() {
    // `gb|AAA00001|`, which matches the holder `gb|AAA00001.1|` weakly.
    let weak = sequence(vec![gb_unversioned("AAA00001")], 0);
    let holder = sequence(vec![gb("AAA00001", 1)], 4);
    // Read one by one after the holder: the scope's index gives the holder (`ScopeWalk::load`).
    let after_holder = |subject: &ParsedSubject| {
        let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
        assert_eq!(walk.load(&holder), HitLoad::Loaded);
        walk.load(subject)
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
    assert_eq!(first.load(&weak), HitLoad::Loaded);
    assert_eq!(first.load(&holder), HitLoad::Loaded);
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
    // (`ScopeWalk::bulk`, line DBID hr-1), not the lookup's answer here.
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
// r3, the b ones with taxid 9606 in pjoin_abt) are copies; r6 (r1's letters under another id)
// and a Seq-align id that matches another one's without being its copy (pfound_v5's
// gb|DDD00004| and gb|DDD00004.1|, pdb|2XYZ| and pdb|2XYZ|AA) are not, and the latter join one
// hit all the same (line WQA D63-presort-join).
#[test]
fn copies_of_one_record_are_copies_and_other_matching_ids_join_as_well() {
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
            assert!(
                !joins_in_hit(&s[earlier], &s[later]),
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
        // No copies, yet one hit, as NCBI shows them (line WQA D63-presort-join): the join is
        // the Seq-align ids' `Match`, the copy test only tells one Bioseq from two.
        assert!(joins_in_hit(pair[0], pair[1]), "{prefix}");
        assert!(joins_in_hit(pair[1], pair[0]), "{prefix}");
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
// `-num_alignments 0` shows none. The model of the loads (`HitLoads::of` of the reads that
// `QueryGroup::read_order` makes before the rows) and the writer (`aligned_end` on its group
// and the subjects' own lookups, `lookup_throws`, not the model's loads; review 3 of the item,
// L-4) end at the same alignment: the subjects aligned before it load, it throws, those after it
// are never read (with `-num_descriptions 0`, no description line reads them), and no report
// after it runs (`HitLoads::reaches`, N1).
#[test]
fn the_model_and_the_writer_end_the_run_at_the_same_alignment() {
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
    // Where the model and the writer end the run, as the position among the shown alignments.
    let end = |after: AfterThrow, hits: Option<u8>, alignments: usize, local_first: bool| {
        let parsed = parsed(local_first);
        // What the writer's lookups throw, from the subjects themselves.
        let lookups: Vec<Option<crate::ncbi_exception::NcbiException>> =
            parsed.iter().map(ParsedSubject::lookup_throws).collect();
        let reading = crate::report::pairwise::PairwiseReading {
            sort: ReportSort { hits, hsps: None },
            joining_sorts: [None; 2],
            shown: Shown {
                descriptions: 0,
                alignments,
            },
        };
        let reads = QueryGroup::read_order(
            rows.iter().map(|row| (row.hit.s_idx, row)),
            |row| crate::report::hit_sort::HspScores::of(row),
            |_, _| false,
            crate::report::x_pairwise_par::SortReread::BY_SUBJECTS,
            reading,
            false,
            None,
        );
        let run = RunLoads::new(Some(RunThrow::every_row(after)));
        let loads = run.loads(
            (LoadsBefore::none(), Default::default(), NO_HOLDER_LINES),
            [(true, ReportKeys::Pairwise(reads))],
            |key| parsed.get(key),
            |_, _| 0,
        );
        let writer = writer_reads(&rows, |_, _| false, reading, false, None);
        let aligned: Vec<u32> = (0..writer.aligned)
            .map(|hit| writer.hits[hit][0] as u32)
            .collect();
        let writer_end = aligned_end(after, &aligned, |s_idx| {
            lookups[s_idx as usize]
                .as_ref()
                .map(|exception| (exception, parsed[s_idx as usize].alignment_id_is_local()))
        })
        .map(|(at, _)| at);
        assert_eq!(run.ended(), writer_end.is_some());
        // The report after it runs where the run did not end there.
        assert_eq!(loads.reaches(1), writer_end.is_none());
        for (position, &s_idx) in aligned.iter().enumerate() {
            let expected = match writer_end {
                Some(at) if position > at => HitLoad::Unread,
                _ if parsed[s_idx as usize].lookup_throws().is_some() => HitLoad::Throws,
                _ => HitLoad::Loaded,
            };
            assert_eq!(loads.load(s_idx as usize), expected, "{s_idx}");
        }
        writer_end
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

// NCBI BLAST+ 2.17.0: the pairwise report whose load ends the run has written its description lines
// (with `-html`, those before the one that threw) and no alignment.
#[test]
fn the_report_that_ends_the_run_shows_the_joins_of_its_written_lines() {
    let throws = Some(FoundInstead::Failed(LookupFailure::ncbi(
        crate::seqdb::tax_files::NO_ACCESSION_INFO,
    )));
    let plain = |accession: &str| ParsedSubject::new(one_defline(vec![gb(accession, 1)])).unwrap();
    // 2 throws.
    let parsed = [
        plain("AAA00001"),
        plain("AAA00002"),
        plain("AAA00003").found_instead(throws),
        plain("AAA00004"),
    ];
    let report = |hits: &[usize], described: &[usize]| {
        ReportKeys::Pairwise(PairwiseReads {
            hits: hits.iter().map(|&key| vec![key]).collect(),
            described: described.iter().map(|&hit| (hit, 0)).collect(),
            aligned: hits.len(),
        })
    };
    let loads_of = |after, reports: [ReportKeys; 3], several_results| {
        HitLoads::of_call(
            LoadsBefore::none(),
            Some(RunThrow::every_row(after)),
            reports.map(|keys| (true, keys)),
            |key| parsed.get(key),
            |_, _| 0,
            (
                &CallReads {
                    several_results,
                    ..Default::default()
                },
                NO_HOLDER_LINES,
            ),
        )
    };
    let loads = |after, ending, several_results| {
        let reports = [report(&[0], &[0]), ending, report(&[3], &[0])];
        loads_of(after, reports, several_results)
    };
    let every = usize::MAX;
    let joining = |loads: &HitLoads| [0, 1, 2].map(|report| loads.joining_hits(report));
    let pairwise = |html| AfterThrow::SkipsAlignment { html };
    let anchored = |html| AfterThrow::EndsAtAlignment { html };
    for (after, hits, described, lines) in [
        (pairwise(false), &[2, 0, 1][..], &[0, 1, 2][..], 3),
        (pairwise(false), &[2, 0, 1], &[0], 1),
        (pairwise(false), &[2, 0, 1], &[], 0),
        (anchored(false), &[0, 1, 2], &[0, 1], 2),
        // The line of the second hit throws, then that of the first.
        (pairwise(true), &[0, 2, 1], &[0, 1, 2], 1),
        (anchored(true), &[2, 0, 1], &[0, 1, 2], 0),
        // Without a line that throws, the end is the alignment's.
        (pairwise(true), &[2, 0, 1], &[], 0),
        // psiblast's two-part table: the lines are up to the third hit.
        (anchored(false), &[0, 2, 1, 3], &[2, 0], 3),
    ] {
        let ended = loads(after, report(hits, described), false);
        let what = format!("{after:?} {hits:?} {described:?}");
        assert_eq!(joining(&ended), [every, lines, 0], "{what}");
        assert_eq!(joining(&ended.renamed(Some)), [every, lines, 0], "{what}");
        // Several results of the query: the lines do not tell the hits.
        let several = loads(after, report(hits, described), true);
        assert_eq!(joining(&several), [every, every, 0], "{what}");
    }
    // A run that goes on, and the end in another writer's report.
    let goes_on = loads(pairwise(false), report(&[0, 2], &[0, 1]), false);
    assert_eq!(joining(&goes_on), [every; 3]);
    let entries = [vec![Some(0)], vec![Some(2), Some(0)], vec![Some(3)]].map(ReportKeys::Entries);
    let ended = loads_of(AfterThrow::EndsRun, entries, false);
    assert_eq!(joining(&ended), [every, every, 0]);
}

// DBID pfoff-3: the description lines load each shown subject in order (one that throws
// loads nothing), then the alignments load theirs up to the one that ends the run; after the
// run's end nothing loads, in a later report either; a batch that prefetches loads all; a
// subject that neither the description lines nor the alignments show is never read (review 1
// of pfoff-3, H1: psiblast's later round shows the subjects of its first HSPs).
#[test]
fn a_pairwise_report_loads_its_descriptions_then_its_alignments() {
    let throws = || {
        Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        )))
    };
    let plain = |accession: &str| ParsedSubject::new(one_defline(vec![gb(accession, 1)])).unwrap();
    // 1 and 3 throw.
    let parsed: Vec<ParsedSubject> = vec![
        plain("AAA00001"),
        plain("AAA00002").found_instead(throws()),
        plain("AAA00003"),
        plain("AAA00004").found_instead(throws()),
        plain("AAA00005"),
        plain("AAA00006"),
    ];
    let subject = |key: usize| parsed.get(key);
    let none = |_: usize, _: usize| 0;
    let run = |after| Some(RunThrow::every_row(after));
    // A report of one subject per hit whose description lines show its first `descriptions`
    // hits and whose alignments its first `alignments`; a batch that prefetches gives its
    // subjects alone.
    let report = |one_by_one: bool, keys: &[usize], descriptions: usize, alignments: usize| {
        let keys = if one_by_one {
            ReportKeys::Pairwise(PairwiseReads {
                hits: keys.iter().map(|&key| vec![key]).collect(),
                described: (0..keys.len().min(descriptions))
                    .map(|hit| (hit, 0))
                    .collect(),
                aligned: keys.len().min(alignments),
            })
        } else {
            ReportKeys::Entries(keys.iter().map(|&key| Some(key)).collect())
        };
        (one_by_one, keys)
    };
    let loads = |run, reports: Vec<(bool, ReportKeys)>| {
        let loads = HitLoads::of(
            crate::report::db_subject::LoadsBefore::none(),
            run,
            reports,
            subject,
            none,
        );
        (0..6).map(|key| loads.load(key)).collect::<Vec<_>>()
    };
    use HitLoad::{Loaded as L, Throws as T, Unread as U};
    let every = usize::MAX;
    let three = |descriptions, alignments, keys: [&[usize]; 3]| {
        keys.iter()
            .map(|keys| report(true, keys, descriptions, alignments))
            .collect::<Vec<_>>()
    };
    // Outfmt 0: the second report's first alignment throws; its description lines loaded 4
    // before; the third report loads nothing.
    let ends_second: [&[usize]; 3] = [&[0, 1, 2], &[3, 4], &[5]];
    assert_eq!(
        loads(
            run(AfterThrow::SkipsAlignment { html: false }),
            three(every, every, ends_second)
        ),
        [L, T, L, T, L, U]
    );
    // A first alignment that loads: the throwing ones are skipped and the run goes on.
    let skips: [&[usize]; 3] = [&[0, 1, 2], &[4, 3], &[5]];
    assert_eq!(
        loads(
            run(AfterThrow::SkipsAlignment { html: false }),
            three(every, every, skips)
        ),
        [L, T, L, T, L, L]
    );
    // `-num_alignments 0`: no alignment section, nothing ends.
    assert_eq!(
        loads(
            run(AfterThrow::SkipsAlignment { html: false }),
            three(every, 0, ends_second)
        ),
        [L, T, L, T, L, L]
    );
    // Outfmt 1 to 4: the first report's second alignment ends the run.
    assert_eq!(
        loads(
            run(AfterThrow::EndsAtAlignment { html: false }),
            three(every, every, skips)
        ),
        [L, T, L, U, U, U]
    );
    // `-num_alignments 1`: only the first alignment is shown, which loads; 3 throws in the
    // description lines alone.
    assert_eq!(
        loads(
            run(AfterThrow::EndsAtAlignment { html: false }),
            three(every, 1, skips)
        ),
        [L, T, L, T, L, L]
    );
    // `-num_descriptions 0`: only the alignments up to the end load, and 2 is never reached.
    assert_eq!(
        loads(
            run(AfterThrow::EndsAtAlignment { html: false }),
            three(0, every, skips)
        ),
        [L, T, U, U, U, U]
    );
    // The description lines that a report shows are its writer's (`PairwiseReads::described`,
    // in the order of the lines): psiblast's later round shows those of its first HSPs, here
    // 4 alone (the part of the subjects found before) then 2, so 0, 5, 1 and 3, which neither
    // the lines nor the alignments (`-num_alignments 0`) show, are never read (1 and 3, whose
    // lookups throw, throw nothing).
    let two_part = (
        true,
        ReportKeys::Pairwise(PairwiseReads {
            hits: vec![vec![0], vec![2], vec![4], vec![5], vec![1], vec![3]],
            described: vec![(2, 0), (1, 0)],
            aligned: 0,
        }),
    );
    assert_eq!(
        loads(
            run(AfterThrow::SkipsAlignment { html: false }),
            vec![two_part]
        ),
        [U, U, L, U, L, U]
    );
    // A batch that prefetches loads every subject it shows, where `-num_descriptions 0
    // -num_alignments 1` reads the first alignment alone of a batch that does not.
    assert_eq!(
        loads(
            run(AfterThrow::SkipsAlignment { html: false }),
            vec![
                report(false, &[0, 2, 4], 0, 1),
                report(true, &[5, 1, 3], 0, 1)
            ]
        ),
        [L, U, L, U, L, L]
    );
    // After the run's end a batch that prefetches loads nothing either.
    assert_eq!(
        loads(
            run(AfterThrow::SkipsAlignment { html: false }),
            vec![
                report(true, &[1, 0], every, every),
                report(false, &[2, 3, 4, 5], every, every)
            ]
        ),
        [L, T, U, U, U, U]
    );
    // A later call's reports read nothing after the end (`RunLoads`).
    let calls = RunLoads::new(run(AfterThrow::SkipsAlignment { html: false }));
    let first = calls.loads(
        (LoadsBefore::none(), Default::default(), NO_HOLDER_LINES),
        [report(true, &[3, 4], every, every)],
        subject,
        none,
    );
    assert_eq!(first.load(3), HitLoad::Throws);
    assert!(calls.ended());
    let later = calls.loads(
        (LoadsBefore::none(), Default::default(), NO_HOLDER_LINES),
        [report(true, &[5], every, every)],
        subject,
        none,
    );
    assert_eq!(later.load(5), HitLoad::Unread);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1984
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1997-2003
// A hit that the reread after a sort joined of several records: its description line loads its
// first subject alone, its alignments each subject, copies too, in their order; one that throws is
// skipped (outfmt 0) or ends the run (outfmt 1 to 4), whatever its place in the hit; the copies of
// a subject that throws throw as well where they are read (outfmt 0).
#[test]
fn a_joined_hit_loads_each_of_its_subjects() {
    let throws = || {
        Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        )))
    };
    let plain = |accession: &str| ParsedSubject::new(one_defline(vec![gb(accession, 1)])).unwrap();
    // 1 is a copy of 0, 4 of 3; 3 and 4 throw.
    let parsed: Vec<ParsedSubject> = vec![
        plain("AAA00001"),
        plain("AAA00001"),
        plain("AAA00002"),
        plain("AAA00003").found_instead(throws()),
        plain("AAA00003").found_instead(throws()),
        plain("AAA00005"),
    ];
    let loads = |after, hits: &[&[usize]], described: usize, aligned: usize| {
        let reads = PairwiseReads {
            hits: hits.iter().map(|hit| hit.to_vec()).collect(),
            described: (0..described).map(|hit| (hit, 0)).collect(),
            aligned,
        };
        let subjects = reads.subjects();
        let loads = HitLoads::of(
            LoadsBefore::none(),
            Some(RunThrow::every_row(after)),
            [(true, ReportKeys::Pairwise(reads))],
            |key: usize| parsed.get(key),
            |_, _| 0,
        );
        let answers = (0..6).map(|key| loads.load(key)).collect::<Vec<_>>();
        (answers, subjects)
    };
    use HitLoad::{Loaded as L, Throws as T, Unread as U};
    let skips = AfterThrow::SkipsAlignment { html: false };
    let ends = AfterThrow::EndsAtAlignment { html: false };
    let joined: [&[usize]; 2] = [&[0, 1, 2, 3, 4], &[5]];
    // The texts of the reads come in the order of the loads.
    assert_eq!(
        loads(skips, &joined, 2, 2),
        (vec![L, L, L, T, T, L], vec![0, 5, 1, 2, 3, 4])
    );
    // The description lines alone: the first subject of each hit. NCBI takes a line from the
    // Seq-align that comes first in the hit's order and reads no later one, a copy (1) neither.
    assert_eq!(
        loads(skips, &joined, 2, 0),
        (vec![L, U, U, U, U, L], vec![0, 5])
    );
    // Outfmt 1 to 4: the later subject that throws ends the run, before its copy (4) and the next
    // hit load.
    assert_eq!(
        loads(ends, &joined, 0, 2),
        (vec![L, L, L, T, U, U], vec![0, 1, 2, 3, 4, 5])
    );
    // A first subject that throws: the later ones of its hit load in outfmt 0 where it is not the
    // report's first alignment, and not after the end of outfmt 1 to 4. NCBI cuts the Seq-aligns to
    // the hits whose alignments it shows before it loads any (`PruneSeqalign`,
    // align_format_util.cpp:1014-1040): 1 and 2, in hits after those, are not read.
    let first_throws: [&[usize]; 4] = [&[5], &[3, 4, 0], &[1], &[2]];
    assert_eq!(loads(skips, &first_throws, 0, 2).0, [L, U, U, T, T, L]);
    assert_eq!(loads(ends, &first_throws, 0, 2).0, [U, U, U, T, U, L]);
    // Subjects of one record that another parts are two loads; a hit not shown throws nothing.
    let parted: [&[usize]; 3] = [&[0, 2, 1], &[3, 4], &[5]];
    assert_eq!(loads(skips, &parted, 1, 1).0, [L, L, L, U, U, U]);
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

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:686-700
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1984
// One id in two databases with other letters, joined into one hit (NCBI BLAST+ 2.17.0, rows
// `db.sh1ids.*.loads.*`, `PRE_FETCH_SEQS_LIMIT=0`): each Seq-align's id is looked up by itself,
// and the lookup gives the first database's record for both. So that record is itself, and the
// later database's is shown as it, whichever of the two is the hit's first; in outfmt 1 to 4
// their rows are one Bioseq's.
#[test]
fn an_id_of_two_databases_in_one_hit_shows_the_first_databases_record_for_each() {
    let [holder, copy] = [0, 1].map(DbSequence::of_unrestricted);
    let plain = |accession: &str| ParsedSubject::new(one_defline(vec![gb(accession, 1)])).unwrap();
    let first = plain("AAA00001").in_database(holder);
    let later = plain("AAA00001").in_database(copy);
    let keys = later.shown_keys(&first.set, holder);
    let later = later.resolved(ScopeResolution {
        found: Some(FoundInstead::Sequence(holder)),
        gives: Some(holder),
        gives_keys: Some(keys),
        gives_build: GivenBuild::Bioseq,
        ..ScopeResolution::default()
    });
    let other = plain("AAA00002").in_database(DbSequence::of_unrestricted(2));
    let parsed = [first, later, other];
    assert!(joins_as_copy(&parsed[0], &parsed[1]));
    let loads = |after, hit: &[usize], described: usize, aligned: usize| {
        HitLoads::of(
            LoadsBefore::none(),
            Some(RunThrow::every_row(after)),
            [(
                true,
                ReportKeys::Pairwise(PairwiseReads {
                    hits: vec![hit.to_vec()],
                    described: (0..described).map(|hit| (hit, 0)).collect(),
                    aligned,
                }),
            )],
            |key: usize| parsed.get(key),
            |_, _| 0,
        )
    };
    let skips = AfterThrow::SkipsAlignment { html: false };
    let ends = AfterThrow::EndsAtAlignment { html: false };
    let shown_as = |load: HitLoad| match load {
        HitLoad::Shown(shown) => shown.holder(),
        _ => None,
    };
    for after in [skips, ends] {
        for described in [0, 1] {
            for hit in [[0, 1], [1, 0]] {
                let loads = loads(after, &hit, described, 1);
                let case = format!("{after:?} {described} {hit:?}");
                assert_eq!(loads.load(0), HitLoad::Loaded, "{case}");
                assert_eq!(shown_as(loads.load(1)), Some(holder), "{case}");
                let row = (after == ends).then_some(Some(0));
                assert_eq!(loads.anchored_row(1), row, "{case}");
                assert_eq!(loads.anchored_row(0), None, "{case}");
            }
        }
    }
    // The description line alone (`db.sh1ids.*.line.*`): NCBI reads the first subject only. Every
    // later one, a copy too, is shown as the line's record; the record itself, where the line is
    // the copy's, is read by nothing and needs nothing in its place.
    let line = loads(skips, &[0, 1, 2], 1, 0);
    assert_eq!(line.load(0), HitLoad::Loaded);
    assert_eq!(
        [1, 2].map(|key| shown_as(line.load(key))),
        [Some(holder); 2]
    );
    let line = loads(skips, &[1, 0, 2], 1, 0);
    assert_eq!(
        [1, 2].map(|key| shown_as(line.load(key))),
        [Some(holder); 2]
    );
    assert_eq!(line.load(0), HitLoad::Unread);
    // The line's record is that of the line's own subject, whatever its place in the hit; a hit
    // with a line in both parts of psiblast's table gives none, and one that a sort parted gives
    // each subject that of its own hit's line.
    let lines = |hits: Vec<Vec<usize>>, described: Vec<(usize, usize)>| {
        let reads = PairwiseReads {
            hits,
            described,
            aligned: 0,
        };
        let loads = HitLoads::of(
            LoadsBefore::none(),
            Some(RunThrow::every_row(skips)),
            [(true, ReportKeys::Pairwise(reads))],
            |key: usize| parsed.get(key),
            |_, _| 0,
        );
        [0, 1, 2].map(|key| shown_as(loads.load(key)))
    };
    let other = DbSequence::of_unrestricted(2);
    assert_eq!(
        lines(vec![vec![0, 1, 2]], vec![(0, 2)]),
        [Some(other), Some(other), None]
    );
    assert_eq!(
        lines(vec![vec![0, 1, 2]], vec![(0, 0), (0, 1)]),
        [None, Some(holder), None]
    );
    assert_eq!(
        lines(vec![vec![2], vec![0, 1]], vec![(0, 0), (1, 0)]),
        [None, Some(holder), None]
    );
}

// Line DBID dlz-thr-f0 (NCBI BLAST+ 2.17.0, probes `ud.f0` to `ud.f4` and `py.f0`, with
// `PRE_FETCH_SEQS_LIMIT=0` too): a hit of a pairwise report that loads one by one whose subject
// the scope of the report's batch finds as a query (`CallReads::found`) loads nothing and throws
// nothing, though the lookup of its id throws (NCBI's scope gives the query's Bioseq before its
// data loader is asked), nor do the copies in it; a later hit that is not found still throws.
#[test]
fn a_pairwise_report_neither_loads_nor_throws_a_found_subject() {
    let throws = || {
        Some(FoundInstead::ThrowsOnId(
            crate::ncbi_exception::NcbiException::new(
                crate::seqdb::isam::OBJECT_ID_GET_ID,
                "Invalid choice selection",
            ),
        ))
    };
    let plain = |accession: &str| ParsedSubject::new(one_defline(vec![gb(accession, 1)])).unwrap();
    // 0 and 2 throw on their ids; 3 is a copy of 0 shown in its hit (its Seq-align has 0's id, for
    // which the scope gives the same query).
    let parsed: Vec<ParsedSubject> = vec![
        plain("AAA00001").found_instead(throws()),
        plain("AAA00002"),
        plain("AAA00003").found_instead(throws()),
        plain("AAA00001").found_instead(throws()),
    ];
    let subject = |key: usize| parsed.get(key);
    let report = |hits: Vec<Vec<usize>>| {
        let shown = hits.len();
        ReportKeys::Pairwise(PairwiseReads {
            hits,
            described: (0..shown).map(|hit| (hit, 0)).collect(),
            aligned: shown,
        })
    };
    for (after, ends) in [
        (AfterThrow::SkipsAlignment { html: false }, false),
        (AfterThrow::EndsAtAlignment { html: false }, true),
    ] {
        // The scope finds 0: its hit (with the copy 3) is passed over, 1 loads, 2 throws (and
        // ends the run at its alignment with outfmt 1 to 4; outfmt 0 ends only at a first
        // alignment that throws, which 0's no longer is).
        let run = RunLoads::new(Some(RunThrow::every_row(after)));
        let loads = run.loads(
            (
                LoadsBefore::none(),
                [(0, 0)].into_iter().collect(),
                NO_HOLDER_LINES,
            ),
            [(true, report(vec![vec![0, 3], vec![1], vec![2]]))],
            subject,
            |_, _| 0,
        );
        assert_ne!(loads.load(0), HitLoad::Throws, "{after:?}");
        assert!(!loads.loaded(0), "{after:?}");
        assert!(!loads.loaded(3), "{after:?}");
        assert_eq!(loads.described_line(0), None, "{after:?}");
        assert!(loads.loaded(1), "{after:?}");
        assert_eq!(loads.load(2), HitLoad::Throws, "{after:?}");
        assert_eq!(run.ended(), ends, "{after:?}");
        // Unfound, 0 throws at its description line and its alignment (outfmt 0 ends there).
        let run = RunLoads::new(Some(RunThrow::every_row(after)));
        let loads = run.loads(
            (LoadsBefore::none(), Default::default(), NO_HOLDER_LINES),
            [(true, report(vec![vec![0, 3], vec![1], vec![2]]))],
            subject,
            |_, _| 0,
        );
        assert_eq!(loads.load(0), HitLoad::Throws, "{after:?}");
        assert!(run.ended(), "{after:?}");
    }
}

// Review 1 of line DBID dlz-thr-f0, B1 (NCBI BLAST+ 2.17.0, rows `db.thr.blastp.pm.b1.*` and
// `db.thr.blastp.pyr.b1.*`, `BATCH_SIZE=1`): where a subject whose lookup throws on its id is
// found as a query by the scope of one query batch and reported unfound in another batch of the
// same call, its throw is the unfound report's alone (`HitLoads::thrown_in`): the found query's
// report writes the query's record (no `Unknown`, no end of its report), in either order of the
// two batches. The run ends only where the unfound report's first alignment is the throwing
// subject's (outfmt 0, `AfterThrow::alignment_end`): `pyr.b1.pf0.f0`, qb's report after x001's,
// exit status 255; where another subject's alignment comes first, the run goes on
// (`pm.b1.pf0.f0`, qc's report shows DUP00005.1 first, exit status 0).
#[test]
fn a_throw_in_one_batch_is_not_the_throw_of_a_report_whose_batch_finds_the_subject() {
    let plain = |accession: &str| ParsedSubject::new(one_defline(vec![gb(accession, 1)])).unwrap();
    // 0 throws on its id; 1 loads.
    let parsed: Vec<ParsedSubject> = vec![
        plain("AAA00001").found_instead(Some(FoundInstead::ThrowsOnId(
            crate::ncbi_exception::NcbiException::new(
                crate::seqdb::isam::OBJECT_ID_GET_ID,
                "Invalid choice selection",
            ),
        ))),
        plain("AAA00002"),
    ];
    let subject = |key: usize| parsed.get(key);
    let read = |batch: usize| ReportRead {
        one_by_one: true,
        batch: Some(batch),
        prefetch_fails: false,
    };
    // The report of batch `batch`, which describes and aligns the hits of the subjects `hits`.
    let report = |batch: usize, hits: &[usize]| {
        (
            read(batch),
            ReportKeys::Pairwise(PairwiseReads {
                hits: hits.iter().map(|&key| vec![key]).collect(),
                described: (0..hits.len()).map(|hit| (hit, 0)).collect(),
                aligned: hits.len(),
            }),
        )
    };
    // `found`: the report whose batch's scope finds subject 0, which shows it alone; `unfound`:
    // the other, which shows `unfound_hits`.
    let found_hits: &[usize] = &[0];
    let cases: [(usize, &[usize]); 4] = [(1, &[1, 0]), (0, &[1, 0]), (0, &[0]), (1, &[0])];
    for (found, unfound_hits) in cases {
        let unfound = 1 - found;
        let run = RunLoads::new(Some(RunThrow::every_row(AfterThrow::SkipsAlignment {
            html: false,
        })));
        let loads = run.loads(
            (
                LoadsBefore::none(),
                [(found, 0)].into_iter().collect(),
                NO_HOLDER_LINES,
            ),
            (0..2).map(|batch| {
                let hits = if batch == found {
                    found_hits
                } else {
                    unfound_hits
                };
                report(batch, hits)
            }),
            subject,
            |_, _| 0,
        );
        let case = format!("found in report {found}, unfound report's hits {unfound_hits:?}");
        // The call's answer keeps the unfound report's throw.
        assert!(loads.thrown(0).is_some(), "{case}");
        assert!(loads.thrown_in(unfound, 0).is_some(), "{case}");
        assert!(loads.describes_thrown_in(unfound, 0), "{case}");
        assert!(loads.in_report(unfound).thrown(0).is_some(), "{case}");
        assert!(loads.merged().thrown(0).is_some(), "{case}");
        // The found report's answers: no throw, no `Unknown` line, no end of the report.
        assert!(loads.thrown_in(found, 0).is_none(), "{case}");
        assert!(!loads.describes_thrown_in(found, 0), "{case}");
        assert!(!loads.stops_report_in(found, 0), "{case}");
        assert!(loads.in_report(found).thrown(0).is_none(), "{case}");
        assert!(!loads.in_report(found).stops_report(0), "{case}");
        // A report's throw is a throw of the call (`pairwise::group_thrown_load` asks the call's
        // answer before it reads the report's query; line DBID dlz-thr-f0 fix 3).
        for (report, key) in [(found, 0), (unfound, 0), (found, 1), (unfound, 1)] {
            let call = loads.thrown(key).is_some();
            assert!(call || loads.thrown_in(report, key).is_none(), "{case}");
        }
        // The run ends at the unfound report's first alignment where that is subject 0's.
        assert_eq!(run.ended(), unfound_hits[0] == 0, "{case}");
    }
    // Where the throw ends the report (`EndsReport`, outfmt 15 and 16): the unfound report's, not
    // the found one's.
    let run = RunLoads::new(Some(RunThrow::every_row(AfterThrow::EndsReport)));
    let entries = |batch: usize| (read(batch), ReportKeys::Entries(vec![Some(0)]));
    let loads = run.loads(
        (
            LoadsBefore::none(),
            [(1, 0)].into_iter().collect(),
            NO_HOLDER_LINES,
        ),
        [entries(0), entries(1)],
        subject,
        |_, _| 0,
    );
    assert!(loads.stops_report(0));
    assert!(loads.stops_report_in(0, 0));
    assert!(!loads.stops_report_in(1, 0));
    assert!(loads.in_report(0).stops_report(0));
    assert!(!loads.in_report(1).stops_report(0));
}

// Line RG T4b review b F2 (NCBI BLAST+ 2.17.0, probes `nb.pfo.bpe.na0.f{0,1,3}.rep.h` and
// `nb2.pfo.bpe.na0.f0.rep.p`): with `-html` the description line of a subject whose load throws
// ends the run (its `catch` makes the line's link, which loads the subject again outside any
// `catch`): the lines before it load, no later line, alignment, report or batch's prefetch loads.
// Without `-html` the line is `Unknown` and the run goes on, with `-num_alignments 0` into the
// next batch, whose prefetch loads every subject; with `-html` too where no shown line throws.
#[test]
fn an_html_description_line_whose_load_throws_ends_the_run() {
    let throws = || {
        Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        )))
    };
    let plain = |accession: &str| ParsedSubject::new(one_defline(vec![gb(accession, 1)])).unwrap();
    // 1 and 3 throw.
    let parsed: Vec<ParsedSubject> = vec![
        plain("AAA00001"),
        plain("AAA00002").found_instead(throws()),
        plain("AAA00003"),
        plain("AAA00004").found_instead(throws()),
        plain("AAA00005"),
        plain("AAA00006"),
    ];
    let subject = |key: usize| parsed.get(key);
    let none = |_: usize, _: usize| 0;
    let every = usize::MAX;
    // A batch whose prefetch is off reports 0 to 3 (its description lines show the first
    // `descriptions`, its alignments the first `alignments`), then a batch that prefetches 4, 5.
    // The report's `after` with `-html` where `html` (`AfterThrow::description_end`).
    let run = |after: AfterThrow, descriptions: usize, alignments: usize, html| {
        let after = match after {
            AfterThrow::SkipsAlignment { .. } => AfterThrow::SkipsAlignment { html },
            AfterThrow::EndsAtAlignment { .. } => AfterThrow::EndsAtAlignment { html },
            other => other,
        };
        let keys = [0, 1, 2, 3];
        let first = ReportKeys::Pairwise(PairwiseReads {
            hits: keys.iter().map(|&key| vec![key]).collect(),
            described: (0..keys.len().min(descriptions))
                .map(|hit| (hit, 0))
                .collect(),
            aligned: keys.len().min(alignments),
        });
        let second = ReportKeys::Entries(vec![Some(4), Some(5)]);
        let loads = HitLoads::of(
            LoadsBefore::none(),
            Some(RunThrow::every_row(after)),
            [(true, first), (false, second)],
            subject,
            none,
        );
        let reaches_second = loads.reaches(1);
        (
            (0..6).map(|key| loads.load(key)).collect::<Vec<_>>(),
            reaches_second,
        )
    };
    use HitLoad::{Loaded as L, Throws as T, Unread as U};
    for after in [
        AfterThrow::SkipsAlignment { html: false },
        AfterThrow::EndsAtAlignment { html: false },
    ] {
        // `-num_alignments 0`: the plain lines of 1 and 3 are `Unknown`, the next batch is
        // prefetched; with `-html` the line of 1 ends the run.
        assert_eq!(
            run(after, every, 0, false),
            (vec![L, T, L, T, L, L], true),
            "{after:?}"
        );
        assert_eq!(
            run(after, every, 0, true),
            (vec![L, T, U, U, U, U], false),
            "{after:?}"
        );
        // With alignments too: the line ends it before them.
        assert_eq!(
            run(after, every, every, true),
            (vec![L, T, U, U, U, U], false),
            "{after:?}"
        );
        // No shown line throws (`-num_descriptions 1`, `-num_descriptions 0 -num_alignments 1`):
        // the run goes on as without `-html`.
        assert_eq!(
            run(after, 1, 0, true),
            (vec![L, U, U, U, L, L], true),
            "{after:?}"
        );
        assert_eq!(
            run(after, 0, 1, true),
            (vec![L, U, U, U, L, L], true),
            "{after:?}"
        );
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
    assert_eq!(one_line.pssm_read(), Ok(()));
    assert_eq!(
        description_line_refusal(&one_line, HitLoad::Loaded, true),
        None
    );

    // Line DBID pfoff-9: `HitLoads` and `ScopeWalk` for `bioseq_load_throws`.
    let normal = lines(vec![vec![pdb_id("1AB2", Some(65), Some("A"))]]);
    let subjects = [one_line.clone(), normal];
    let get = |k: usize| subjects.get(k);
    // Outfmt 15 (XML2/JSON): `bioseq_load_throws` writes the caught `Hit` and goes on (does not
    // stop the report, so the following subject is loaded).
    let xml2_loads = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        FormatThrow::of_outfmt(
            "15",
            crate::blastinput::app::Program::Blastp,
            RequestKind::Blastp,
            false,
        ),
        [(true, vec![Some(0), Some(1)])],
        get,
        |_, _| 1,
    );
    assert_eq!(xml2_loads.load(0), HitLoad::Throws);
    assert!(!xml2_loads.stops_report(0));
    assert_eq!(xml2_loads.load(1), HitLoad::Loaded);
    // Tabular `6 qseqid slen`: `sequence::GetLength` succeeds without loading the Bioseq.
    let slen_loads = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        FormatThrow::of_outfmt(
            "6 qseqid slen",
            crate::blastinput::app::Program::Blastp,
            RequestKind::Blastp,
            false,
        ),
        [(true, vec![Some(0), Some(1)])],
        get,
        |_, _| 1,
    );
    assert_eq!(slen_loads.load(0), HitLoad::Unread);
    assert!(slen_loads.thrown(0).is_none());
    assert_eq!(slen_loads.load(1), HitLoad::Loaded);
    // Tabular `6 qseqid sseq`: Bioseq load throws and ends the run.
    let sseq_loads = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        FormatThrow::of_outfmt(
            "6 qseqid sseq",
            crate::blastinput::app::Program::Blastp,
            RequestKind::Blastp,
            false,
        ),
        [(true, vec![Some(0), Some(1)])],
        get,
        |_, _| 1,
    );
    assert_eq!(sseq_loads.load(0), HitLoad::Throws);
    assert!(sseq_loads.stops_report(0));
    assert_eq!(sseq_loads.load(1), HitLoad::Unread);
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
    assert_eq!(walk.load(&dual), HitLoad::Throws);
    assert_eq!(walk.ids.held(handle), registered);
    assert_eq!(walk.load(&dual), HitLoad::Throws);
    let holder = sequence(vec![gb("AAA00010", 1), pdb_id("1AB1", Some(65), None)], 2);
    assert_eq!(walk.load(&holder), HitLoad::Loaded);
    // The holder's one line holds the handle: its B-line is line 0 (line DBID hr-2).
    assert_eq!(walk.load(&dual), shown_at(2, ShownBy::Holder, 0));
    // The next batch's walk starts from the run's record of the throwing load.
    let mut after = ScopeWalk::new(recorded(0, &[&dual], Some(1), false), Some(false));
    assert_eq!(after.ids.held(handle), registered);
    assert_eq!(after.load(&dual), HitLoad::Throws);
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
    let failing = sequence(vec![gb("AAA00011", 1)], 3).found_instead(Some(FoundInstead::Failed(
        LookupFailure::ncbi(crate::seqdb::tax_files::NO_ACCESSION_INFO),
    )));
    let subjects = [dual, failing];
    let loads = HitLoads::of(
        LoadsBefore::none(),
        mixed,
        [(true, vec![Some(0), Some(1)])],
        |key: usize| subjects.get(key),
        |_, _| 1,
    );
    assert_eq!(loads.load(0), HitLoad::Refused(ThrowRefusal::Mixed));
    assert!(subjects[0]
        .fetched(false, loads.load(0))
        .unwrap_err()
        .contains(ThrowRefusal::Mixed.words()));
    assert_eq!(loads.load(1), HitLoad::Throws);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:886-892
// The description line of a sequence whose Bioseq the scope does not get prints, with
// `-show_gis`, a GI that NCBI never sets; a description id longer than 65 bytes pads the line
// without end. Both are refused only for a sequence whose line a report prints (the first
// `-num_descriptions`; review 1 of line RG-KB item 12, R1), and that a report of the run loads:
// NCBI's run never makes the reports after the one whose load ended it, which alone describe a
// sequence that no load reads (line RG-XT item X7-2h-U12, row `db.runend.bp.lng.0`).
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
// sequence that holds its Seq-align id before the subject's load, in NCBI's order (the reports
// before, the rows and `Hit`s before in its report, a pairwise report's description lines before
// its alignments, the run's record and the calls before), and the reports refuse it with the words
// of such a holder; a holder loaded after it leaves it thrown (the `U1` and `U2` queries).
#[test]
fn a_failed_lookup_is_held_where_a_holder_was_loaded_before() {
    let failure = || {
        Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        )))
    };
    let holder = DbSequence::of_unrestricted(10);
    // 0: the holder (its own lookup does not fail; another record, whose line holds that id after
    // its own `ref|NP_100009.1|`, so both places hold it); 1:
    // a failing lookup that 0 holds; 2: one that no other sequence holds; 3: one whose holders
    // LOSAT cannot list after calls before of which it has no record (`ScopeHolders`); 4: another
    // subject.
    let exact = ScopeHolders {
        loader: Holders::Listed(vec![holder]),
        scope: Holders::Listed(vec![holder]),
    };
    let unknown = ScopeHolders {
        loader: Holders::Unknown("its holders".to_owned()),
        scope: Holders::Unknown("its holders".to_owned()),
    };
    let parsed: Vec<ParsedSubject> = vec![
        sequence(vec![refseq("NP_100009", 1), gb("AAA00001", 1)], 10),
        sequence(vec![gb("AAA00001", 1)], 11)
            .found_instead(failure())
            .unrecorded_holders(exact),
        sequence(vec![gb("AAA00002", 1)], 12).found_instead(failure()),
        sequence(vec![gb("AAA00003", 1)], 13)
            .found_instead(failure())
            .unrecorded_holders(unknown),
        sequence(vec![gb("AAA00004", 1)], 14),
    ];
    assert_eq!(parsed[0].alignment_fasta(), b"ref|NP_100009.1|");
    let subject = |key: usize| parsed.get(key);
    let none = |_: usize, _: usize| 0;
    let loads = |before: LoadsBefore, after, reports: Vec<(bool, ReportKeys)>| {
        let loads = HitLoads::of(
            before,
            Some(RunThrow::every_row(after)),
            reports,
            subject,
            none,
        );
        (0..5).map(|key| loads.load(key)).collect::<Vec<_>>()
    };
    let entries = |keys: &[usize]| {
        (
            true,
            ReportKeys::Entries(keys.iter().map(|&key| Some(key)).collect()),
        )
    };
    use HitLoad::{Loaded as L, Throws as T, Unread as U};
    let held = shown_at(10, ShownBy::Holder, 0);
    for after in [
        AfterThrow::WritesHit,
        AfterThrow::WritesRow,
        AfterThrow::EndsReport,
    ] {
        // The holder after the throw in the report: NCBI looks the id up and it throws (and
        // the holder is not read where the report ends there).
        let after_throw = if after == AfterThrow::EndsReport {
            U
        } else {
            L
        };
        assert_eq!(
            loads(LoadsBefore::none(), after, vec![entries(&[1, 0])]),
            [after_throw, T, L, L, L],
            "{after:?}"
        );
        // In a later report (H1's query 2): held, and a held subject ends nothing; 3, whose
        // holders the walk knows here (none loaded), throws.
        let after_throw = if after == AfterThrow::EndsReport {
            U
        } else {
            T
        };
        assert_eq!(
            loads(
                LoadsBefore::none(),
                after,
                vec![entries(&[0]), entries(&[1, 3, 2])]
            )[..4],
            [L, held, after_throw, T],
            "{after:?}"
        );
    }
    // The holder loaded after the throw in the first report, then the subject in the next.
    assert_eq!(
        loads(
            LoadsBefore::none(),
            AfterThrow::WritesRow,
            vec![entries(&[1, 0]), entries(&[1, 2])]
        )[..3],
        [L, held, T]
    );
    // Outfmt 5's next `Hit` after the holder's.
    assert_eq!(
        loads(
            LoadsBefore::none(),
            AfterThrow::WritesHit,
            vec![entries(&[0, 1, 4])]
        ),
        [L, held, L, L, L]
    );
    // Nothing loaded before: thrown.
    assert_eq!(
        loads(
            LoadsBefore::none(),
            AfterThrow::WritesRow,
            vec![entries(&[3, 4])]
        )[3],
        T
    );
    // The run's record of the batches and rounds before, and calls before of which nothing here
    // holds a record (the holders listed from the database, `ScopeHolders`).
    for (before, want) in [
        // A batch before the walk's (its scope is not the walk's): the loader's ids alone.
        (recorded(0, &[&parsed[0]], Some(1), false), held),
        (
            LoadsBefore::after_calls(true),
            shown(Some(10), ShownBy::Calls),
        ),
    ] {
        assert_eq!(
            loads(
                before.clone(),
                AfterThrow::WritesRow,
                vec![entries(&[1, 2])]
            )[1],
            want,
            "{before:?}"
        );
    }
    assert_eq!(
        loads(
            recorded(0, &[&parsed[4]], Some(1), false),
            AfterThrow::WritesRow,
            vec![entries(&[1])]
        )[1],
        T
    );
    assert_eq!(
        loads(
            LoadsBefore::after_calls(true),
            AfterThrow::WritesRow,
            vec![entries(&[3])]
        )[3],
        shown(None, ShownBy::Calls)
    );
    // A held subject ends nothing: the run goes on after it (outfmt 13 and 14).
    let held_first = HitLoads::of(
        LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::EndsRun)),
        [entries(&[0, 1]), entries(&[4])],
        subject,
        none,
    );
    assert_eq!(held_first.load(1), held);
    assert!(held_first.reaches(1) && held_first.loaded(4) && held_first.thrown(1).is_none());
    // Its record is the holder's, which the writers read (line DBID hr-2: the taxonomy texts are
    // the holder's too), so it counts as loaded.
    assert!(held_first.loaded(1) && held_first.writes_shown_records(1));
    // A table of `sacc` whose report's first row throws: NCBI's run ends there (the null pointer,
    // where `tabular::row_stop_end` ends the run), so no later report holds the subject; at a
    // later row the run goes on and the next report holds it.
    let sacc = RunThrow {
        first_row_ends: true,
        ..RunThrow::every_row(AfterThrow::WritesRow)
    };
    let first_row = HitLoads::of(
        LoadsBefore::none(),
        Some(sacc),
        [entries(&[1, 0]), entries(&[1])],
        subject,
        none,
    );
    assert_eq!(first_row.load(1), T);
    assert!(first_row.reaches(0) && !first_row.reaches(1));
    let later_row = HitLoads::of(
        LoadsBefore::none(),
        Some(sacc),
        [entries(&[4, 1, 0]), entries(&[1])],
        subject,
        none,
    );
    assert_eq!(later_row.load(1), held);
    let thrown_first = HitLoads::of(
        LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::EndsRun)),
        [entries(&[1, 0]), entries(&[4])],
        subject,
        none,
    );
    assert_eq!(thrown_first.load(1), T);
    assert!(!thrown_first.reaches(1));
    // A pairwise report: the description lines load before the alignments, so the alignment of a
    // subject whose description line threw is held where a later line loaded its holder.
    let pairwise = |described: Vec<usize>, aligned: usize| {
        vec![(
            true,
            ReportKeys::Pairwise(PairwiseReads {
                hits: vec![vec![1], vec![0], vec![4]],
                described: described.into_iter().map(|hit| (hit, 0)).collect(),
                aligned,
            }),
        )]
    };
    for after in [
        AfterThrow::SkipsAlignment { html: false },
        AfterThrow::EndsAtAlignment { html: false },
    ] {
        assert_eq!(
            loads(LoadsBefore::none(), after, pairwise(vec![0, 1, 2], 3)),
            [L, held, L, L, L],
            "{after:?}"
        );
        // Without description lines, the first alignment throws and ends the run.
        assert_eq!(
            loads(LoadsBefore::none(), after, pairwise(Vec::new(), 3))[..2],
            [U, T],
            "{after:?}"
        );
        // The description line alone throws (no alignments).
        assert_eq!(
            loads(LoadsBefore::none(), after, pairwise(vec![0, 1], 0))[..2],
            [L, T],
            "{after:?}"
        );
    }
    // The refusal: the words of another sequence that holds the Seq-align id, as for a lookup that
    // does not fail; of holders that LOSAT cannot list.
    let error = parsed[1].fetched(false, held).unwrap_err();
    assert!(
        error.contains(&format!("which database sequence {holder} also holds")),
        "{error}"
    );
    let error = parsed[3]
        .fetched(false, shown(None, ShownBy::Calls))
        .unwrap_err();
    assert!(error.contains("LOSAT cannot list its holders"), "{error}");
}

// Review 2 of line DBID pfoff-4, H1 and M1 (`R/pfoff/p4/review2`, cases `w.*`, `v.*`): NCBI
// gives a held sequence for a failing lookup from two places: its BLAST database data loader's
// `m_Ids`, the exact handles of every sequence it loaded, for the whole run; and its scope's
// index, which also finds another text type of the accession and version and the weak matches,
// from the load to the end of the query batch (to the end of the run in outfmt 5). A holder in
// the scope's index alone that an earlier batch loaded holds nothing (NCBI throws: `w.E.21.b1`),
// in the same batch or in outfmt 5 it holds.
#[test]
fn a_failed_lookup_is_held_by_the_loader_for_the_run_and_by_the_scope_for_its_batch() {
    let failure = || {
        Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        )))
    };
    let listed = |loader: &[u32], scope: &[u32]| {
        let list = |ordinals: &[u32]| {
            Holders::Listed(
                ordinals
                    .iter()
                    .map(|&ordinal| DbSequence::of_unrestricted(ordinal))
                    .collect(),
            )
        };
        ScopeHolders {
            loader: list(loader),
            scope: list(scope),
        }
    };
    // 0: a holder of the failing id's own handle (`gb|AAA00012.1|` in its line); 1: a holder in
    // the scope alone (`emb|NP_100013.1|` for `ref|NP_100013.1|`); 2: the failing lookup that 0
    // holds; 3: the one that 1 holds; 4: one that 0's line matches weakly (`gb|AAA00012|`), whose
    // handle no blob registers; 5: another subject. The holders listed from the database are the
    // walk's only after calls of which it has no record.
    let parsed: Vec<ParsedSubject> = vec![
        sequence(vec![refseq("NP_100010", 1), gb("AAA00012", 1)], 10),
        sequence(vec![gb("AAA00011", 1), emb("NP_100013", 1)], 11),
        sequence(vec![gb("AAA00012", 1)], 12)
            .found_instead(failure())
            .unrecorded_holders(listed(&[10], &[10])),
        sequence(
            vec![ParsedSeqId::Other(crate::seqid::model::TextseqId {
                accession: Some(b"NP_100013".to_vec()),
                version: Some(1),
                ..Default::default()
            })],
            13,
        )
        .found_instead(failure())
        .unrecorded_holders(listed(&[], &[11])),
        sequence(vec![gb_unversioned("AAA00012")], 14)
            .found_instead(failure())
            .unrecorded_holders(listed(&[], &[10])),
        sequence(vec![gb("AAA00015", 1)], 15),
    ];
    assert_eq!(parsed[0].alignment_fasta(), b"ref|NP_100010.1|");
    assert_eq!(parsed[1].alignment_fasta(), b"gb|AAA00011.1|");
    let subject = |key: usize| parsed.get(key);
    let none = |_: usize, _: usize| 0;
    let report = |batch: usize, keys: &[usize]| {
        (
            ReportRead {
                one_by_one: true,
                batch: Some(batch),
                prefetch_fails: false,
            },
            ReportKeys::Entries(keys.iter().map(|&key| Some(key)).collect()),
        )
    };
    let loads = |before: LoadsBefore, after, reports: Vec<(ReportRead, ReportKeys)>| {
        let loads = HitLoads::of(
            before,
            Some(RunThrow::every_row(after)),
            reports,
            subject,
            none,
        );
        (0..6).map(|key| loads.load(key)).collect::<Vec<_>>()
    };
    use HitLoad::Throws as T;
    // Every check, so that one run shows each answer that differs.
    let differ = std::cell::RefCell::new(Vec::<String>::new());
    let check = |what: &str, got: &[HitLoad], want: &[HitLoad]| {
        if got != want {
            differ
                .borrow_mut()
                .push(format!("{what}: {got:?}, want {want:?}"));
        }
    };
    let exact = shown_at(10, ShownBy::Holder, 0);
    let scope = shown_at(11, ShownBy::Holder, 0);
    let weak = shown_at(10, ShownBy::Weak, 0);
    // The holders in an earlier batch: the loader's hold for the run, the scope's only in outfmt 5.
    // The loader's answer puts its holder into the batch's scope, where it matches 4 weakly.
    let earlier = || vec![report(0, &[0, 1, 5]), report(1, &[2, 3, 4])];
    check(
        "earlier batch",
        &loads(LoadsBefore::none(), AfterThrow::WritesRow, earlier())[2..5],
        &[exact, T, weak],
    );
    check(
        "earlier batch, no loader's answer",
        &loads(
            LoadsBefore::none(),
            AfterThrow::WritesRow,
            vec![report(0, &[0, 1, 5]), report(1, &[3, 4])],
        )[3..5],
        &[T, T],
    );
    check(
        "earlier batch, outfmt 5",
        &loads(LoadsBefore::none(), AfterThrow::WritesHit, earlier())[2..5],
        &[exact, scope, weak],
    );
    // In the same batch, an earlier report: both places hold.
    for after in [AfterThrow::WritesRow, AfterThrow::EndsReport] {
        check(
            &format!("same batch {after:?}"),
            &loads(
                LoadsBefore::none(),
                after,
                vec![report(3, &[0, 1, 5]), report(3, &[2, 3, 4])],
            )[2..5],
            &[exact, scope, weak],
        );
    }
    // A report without a batch name stays in the scope of the one before.
    check(
        "no batch name",
        &loads(
            LoadsBefore::none(),
            AfterThrow::WritesRow,
            vec![
                report(0, &[1]),
                (true.into(), ReportKeys::Entries(vec![Some(3)])),
            ],
        )[3..4],
        &[scope],
    );
    // The run's record: its loads of the batch named, which share the scope (psiblast's rounds
    // before), and of other batches, which hold only in the loader.
    let holders = [&parsed[0], &parsed[1]];
    let before = |noted| recorded(noted, &holders, Some(2), false);
    check(
        "record, same batch",
        &loads(before(2), AfterThrow::WritesRow, vec![report(2, &[2, 3])])[2..4],
        &[exact, scope],
    );
    check(
        "record, other batch",
        &loads(before(1), AfterThrow::WritesRow, vec![report(2, &[2, 3])])[2..4],
        &[exact, T],
    );
    check(
        "record, other batch, outfmt 5",
        &loads(before(1), AfterThrow::WritesHit, vec![report(2, &[2, 3])])[2..4],
        &[exact, scope],
    );
    // Calls before of which nothing here holds a record: each was a batch of its own, whose
    // scope outfmt 5 keeps for the run.
    let calls = shown(Some(10), ShownBy::Calls);
    check(
        "calls before",
        &loads(
            LoadsBefore::after_calls(true),
            AfterThrow::WritesRow,
            vec![report(0, &[3, 4, 2])],
        )[2..5],
        &[calls, T, T],
    );
    let kept = loads(
        LoadsBefore::after_calls(true),
        AfterThrow::WritesHit,
        vec![report(0, &[2, 3, 4])],
    );
    check("calls before, outfmt 5", &kept[2..3], &[calls]);
    for key in [3, 4] {
        if !matches!(kept[key], HitLoad::Shown(_)) {
            differ.borrow_mut().push(format!(
                "calls before, outfmt 5, {key}: {:?}, want the scope's holder of the calls before",
                kept[key]
            ));
        }
    }
    // A walk of a run's reports one at a time (`RunLoads`) keeps both places across its calls.
    for (after, held) in [(AfterThrow::WritesRow, T), (AfterThrow::WritesHit, scope)] {
        let run = RunLoads::new(FormatThrow::Writes(RunThrow::every_row(after)));
        let first = run.loads(
            (LoadsBefore::none(), Default::default(), NO_HOLDER_LINES),
            [report(0, &[0, 1])],
            subject,
            none,
        );
        assert!(first.loaded(0) && first.loaded(1));
        let next = run.loads(
            (LoadsBefore::none(), Default::default(), NO_HOLDER_LINES),
            [report(4, &[2, 3])],
            subject,
            none,
        );
        check(
            &format!("RunLoads, next call {after:?}"),
            &[next.load(2), next.load(3)],
            &[exact, held],
        );
        let same = run.loads(
            (LoadsBefore::none(), Default::default(), NO_HOLDER_LINES),
            [report(4, &[1]), report(4, &[3])],
            subject,
            none,
        );
        check(
            &format!("RunLoads, same batch {after:?}"),
            &[same.load(3)],
            &[scope],
        );
    }
    let differ = differ.into_inner();
    assert!(differ.is_empty(), "{}", differ.join("\n"));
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
    assert_eq!(walk.load(&a), HitLoad::Loaded);
    assert_eq!(walk.load(&z), HitLoad::Loaded);
    // The scope keeps A's id unresolved: the read after gets nothing, not Z (NCBI warns).
    assert_eq!(walk.load(&a), HitLoad::Loaded);
    // Z first: its line registers the handle, and A's load gives Z by its second line, the
    // first that holds A's id.
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.load(&z), HitLoad::Loaded);
    assert_eq!(walk.load(&a), shown_at(2, ShownBy::Holder, 1));
    // A record: a note of A alone keeps it unresolved for the batch's scope (psiblast's rounds
    // of a query), not for another batch's.
    let before = recorded(0, &[&a], Some(0), false);
    let mut walk = ScopeWalk::new(before, Some(false));
    assert_eq!(walk.load(&z), HitLoad::Loaded);
    assert_eq!(walk.load(&a), HitLoad::Loaded);
    let before = recorded(0, &[&a], Some(1), false);
    let mut walk = ScopeWalk::new(before, Some(false));
    walk.enter(Some(1));
    assert_eq!(walk.load(&z), HitLoad::Loaded);
    assert_eq!(walk.load(&a), shown_at(2, ShownBy::Holder, 1));
    // A note where Z registers the handle too: the order of the note's loads decides, which
    // LOSAT does not know, so the later read asks the loader (`m_Ids` holds Z).
    let before = recorded(0, &[&a, &z], Some(0), false);
    let mut walk = ScopeWalk::new(before, Some(false));
    assert_ne!(walk.load(&a), HitLoad::Loaded);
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
    assert_eq!(walk.load(&s2), HitLoad::Loaded);
    assert_eq!(walk.load(&s1), shown(Some(0), ShownBy::Order));
    assert_eq!(walk.load(&s0), shown(Some(1), ShownBy::Order));

    // A single-subject failed prefetch is still uncertain (`end == start + 1`): a definite load
    // of versioned `gb|AAA00001.1|` (OID 1, which does not weakly match unversioned `gb|AAA00001|`)
    // succeeds, and then reading `gb|AAA00001|` (OID 0) refuses because a miss on OID 0's maybe
    // load falls through to OID 1's weak match, which the refusal names.
    let u0 = sequence(vec![gb_unversioned("AAA00001")], 0);
    let u1 = sequence(vec![gb("AAA00001", 1)], 1);
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    walk.failed_prefetch([(0, &u0)]);
    assert_eq!(walk.load(&u1), HitLoad::Loaded);
    assert_eq!(walk.load(&u0), shown(Some(1), ShownBy::Order));

    // A failed prefetch where another subject's second line registers S's exact handle in `m_Ids`:
    // S's maybe exact load in the scope must still check the loader and refuse (`ShownBy::Order`).
    let s = sequence(vec![gb("AAA00001", 1)], 0);
    let t = lines(vec![vec![gb("TTT00002", 1)], vec![gb("AAA00001", 1)]])
        .in_database(DbSequence::of_unrestricted(1));
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    walk.failed_prefetch([(0, &s), (1, &t)]);
    assert_eq!(walk.load(&s), shown(Some(1), ShownBy::Order));

    // Line DBID hr-3: another sequence that only a failed prefetch's maybe load puts in the scope
    // (versioned `gb|AAA00001.1|`, OID 1, which matches unversioned `gb|AAA00001|` weakly) is
    // given or not as the failure falls: `ShownBy::Order`, not `ShownBy::Weak`, which names a
    // sequence that NCBI gives (psiblast's PSSM reads its letters, `ListedTitles::pssm_holds`).
    let u0 = sequence(vec![gb_unversioned("AAA00001")], 0);
    let u1 = sequence(vec![gb("AAA00001", 1)], 1);
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    walk.failed_prefetch([(1, &u1)]);
    assert_eq!(walk.load(&u0), shown_at(1, ShownBy::Order, 0));

    // `s`' id, the second one of `t`, where `m_Ids` holds it, or may hold it.
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.registered_ordinal(&s), Ok(None));
    assert_eq!(walk.load(&t), HitLoad::Loaded);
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
                    assert_eq!(walk.load(load), HitLoad::Loaded);
                }
                answers.push(walk.load(&bare));
            }
            assert!(
                answers.iter().all(|answer| answer == &answers[0]),
                "{answers:?}"
            );
        }
        let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
        assert_eq!(walk.load(&first), HitLoad::Loaded);
        assert_eq!(walk.load(&second), HitLoad::Loaded);
        walk.load(&bare)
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
    walk.enter(Some(0));
    let answers = walk.bulk([(0, &s0), (1, &s1), (2, &s2), (3, &s3)]);
    assert_eq!(answers[&0], shown(Some(1), ShownBy::Order));
    assert_eq!(answers[&1], HitLoad::Loaded);
    assert_eq!(answers[&2], shown(Some(3), ShownBy::Order));
    assert_eq!(answers[&3], HitLoad::Loaded);
    // `s2` was NOT cached as `Resolved::Nothing`; a later load gets nothing or `s3` (line DBID
    // hr-3: `ShownBy::Holder` would name a sequence that NCBI gives).
    assert_eq!(walk.load(&s2), shown(Some(3), ShownBy::Order));
    // `s0` resolved to its own record alone and was NOT cached as its own: NCBI's scope keeps
    // its own record or sequence 1 for it, as the order fell.
    assert_eq!(walk.load(&s0), shown(Some(1), ShownBy::Order));

    // A later batch of 1,100 fresh unpacked PDB ids evicts batch 0 from `m_Ids` and prunes
    // `blobs` / `scope_handles` on `enter(Some(1))`.
    let batch1: Vec<ParsedSubject> = (10..1110u32)
        .map(|i| sequence(vec![pdb(&format!("{:04X}", i), "A")], i))
        .collect();
    walk.enter(Some(1));
    assert!(walk.scope_handles.is_empty());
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
fn a_held_read_registers_its_holder_again_for_the_later_calls_of_the_run() {
    // Review 1 of line DBID hr-3, H1 (probe family `xy`): H holds S's Seq-align id and Z's, Y holds
    // Z's; H, then Y are loaded by calls of their own, so the loader's `m_Ids` gives Y for Z's id.
    // A later call's read of S (whose lookup fails) gives H by `m_Ids`: H's new blob (by S's
    // handle) registers H's lines again, so a read of Z in the call after gives H, not Y.
    let failure = || {
        Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        )))
    };
    let h = lines(vec![
        vec![gb("HHH00001", 1)],
        vec![gb("SSS00001", 1)],
        vec![gb("ZZZ00001", 1)],
    ])
    .in_database(DbSequence::of_unrestricted(0));
    let y = lines(vec![vec![gb("YYY00001", 1)], vec![gb("ZZZ00001", 1)]])
        .in_database(DbSequence::of_unrestricted(1));
    let s = sequence(vec![gb("SSS00001", 1)], 2).found_instead(failure());
    let z = sequence(vec![gb("ZZZ00001", 1)], 3);
    for kept in [true, false] {
        let mut record = ScopeRecord::default();
        record.set_keeps_scope(Some(false));
        let shared: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(record));
        let note = |batch: usize, subjects: &[&ParsedSubject], held: &[&HeldLoad]| {
            shared
                .write()
                .unwrap()
                .note_with(batch, subjects.iter().copied(), held, None)
        };
        note(0, &[&h], &[]);
        note(1, &[&y], &[]);
        let mut walk = ScopeWalk::new(LoadsBefore::new(&shared, Some(2), false), Some(false));
        walk.enter(Some(2));
        assert_eq!(walk.read(&s), shown_at(0, ShownBy::Holder, 1));
        let held = walk.take_held();
        assert_eq!(held.len(), 1);
        assert!(held[0].blob.is_some());
        note(
            2,
            &[&s],
            &if kept {
                held.iter().collect()
            } else {
                Vec::new()
            },
        );
        let mut walk = ScopeWalk::new(LoadsBefore::new(&shared, Some(3), false), Some(false));
        walk.enter(Some(3));
        // Z's id is H's third line and Y's second.
        let (want, line) = if kept { (0, 2) } else { (1, 1) };
        assert_eq!(
            walk.read(&z),
            shown_at(want, ShownBy::Holder, line),
            "kept {kept}"
        );
    }
}

#[test]
fn a_read_that_the_places_give_the_subject_itself_takes_its_letters_where_the_lookup_does_not() {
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
    let before = recorded(0, &[&s_as_loaded], Some(1), false);
    let mut walk = ScopeWalk::new(before, Some(false));
    walk.enter(Some(1));
    assert_eq!(walk.read(&s), shown_at(2, ShownBy::Holder, 0));
    let held = walk.take_held();
    assert_eq!(held.len(), 1);
    assert_eq!(held[0].sequence, DbSequence::of_unrestricted(2));
    // A report's load of the same (`ScopeWalk::load`) writes the subject itself, which the places
    // give where the lookup does not (`HitLoad::Placed`).
    let before = recorded(0, &[&s_as_loaded], Some(1), false);
    let mut walk = ScopeWalk::new(before, Some(false));
    walk.enter(Some(1));
    assert_eq!(walk.load(&s), HitLoad::Placed);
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

/// The walk of a one-round call's held report: the prefetch of the batch's hits (`with_t`: T's
/// too), then the epilog's scope, where the held report is made.
fn placed_walk(subjects: &[ParsedSubject; 3], with_t: bool) -> ScopeWalk {
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    walk.enter(Some(0));
    let hits = subjects.iter().enumerate().take(if with_t { 3 } else { 2 });
    walk.bulk(hits);
    walk.enter(Some(EPILOG_SCOPE));
    walk
}

// U1: the prefetch's load of T loads S's blob, which registers S's Seq-align id after H's; the
// epilog's load of S gets S itself from that place, before the lookup that gives H: NCBI writes S.
#[test]
fn the_epilogs_load_of_a_subject_whose_blob_a_later_hit_loaded_is_placed() {
    let subjects = placed_subjects();
    let mut walk = placed_walk(&subjects, true);
    assert_eq!(walk.load(&subjects[1]), HitLoad::Placed);
    assert_eq!(subjects[1].fetched(true, HitLoad::Placed), Ok(()));
    // The lookup's answer (`HitLoad::Loaded`) stays refused: it gives H.
    assert!(subjects[1].fetched(true, HitLoad::Loaded).is_err());
}

// U2: without T's hit, nothing loads S's blob: the epilog's load of S gives H's blob, as before.
#[test]
fn the_epilogs_load_of_a_subject_whose_blob_no_hit_loaded_gives_the_holder() {
    let subjects = placed_subjects();
    let mut walk = placed_walk(&subjects, false);
    assert!(matches!(
        walk.load(&subjects[1]),
        HitLoad::Shown(shown) if shown.holder() == Some(DbSequence::of_unrestricted(0))
    ));
}

// U3: a read of the same subject (the PSSM's, `ScopeWalk::read`) takes S's own letters from the
// place that holds S's blob, as before (`HitLoad::Shown` with S as holder).
#[test]
fn a_read_of_a_placed_subject_takes_its_own_blob() {
    let subjects = placed_subjects();
    let mut walk = placed_walk(&subjects, true);
    assert_eq!(walk.read(&subjects[1]), shown_at(1, ShownBy::Holder, 0));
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

// The loads of a subject in a call: `HitLoad::Placed` where every load gave its own record from a
// place before the lookup; one load of the lookup's answer leaves it to the lookup's refusal; a load
// of another sequence elsewhere is the subject's answer.
#[test]
fn a_subjects_loads_are_placed_only_where_every_load_is() {
    let subjects = placed_subjects();
    let s = &subjects[1];
    let mut loads = HitLoads::default();
    loads.note_own(0, HitLoad::Placed, s);
    loads.note_own(0, HitLoad::Placed, s);
    assert_eq!(loads.load(0), HitLoad::Placed);
    loads.note_own(1, HitLoad::Placed, s);
    loads.note_own(1, HitLoad::Loaded, s);
    assert_eq!(loads.load(1), HitLoad::Loaded);
    loads.note_own(2, HitLoad::Loaded, s);
    loads.note_own(2, HitLoad::Placed, s);
    assert_eq!(loads.load(2), HitLoad::Loaded);
    let loaded = rustc_hash::FxHashSet::default();
    let holder = ShownInstead::new(Some(DbSequence::of_unrestricted(0)), ShownBy::Holder, 0);
    loads.note_own(3, HitLoad::Placed, s);
    loads.shown.insert(3, holder);
    loads.note_shown(3, holder, &loaded);
    assert_eq!(loads.load(3), HitLoad::Shown(holder));
    // A subject whose lookup gives itself notes nothing for its own record.
    loads.note_own(4, HitLoad::Loaded, &subjects[0]);
    assert!(!loads.placed.contains_key(&4));
}

/// The walk of a call of psiblast's held reports (`CallReads::held`, made at the epilog) over the
/// subjects of `placed_subjects`, whose reports read one by one (no prefetch): `reports` gives
/// each report's batch and `Hit`s, `held_in` the `Hit`s that the calls before handed on.
fn placed_held_walk(
    subjects: &[ParsedSubject; 3],
    reports: &[(usize, &[usize])],
    (held_in, joins): (Vec<HeldHit>, Vec<bool>),
) -> HitLoads {
    let call = CallReads {
        held: true,
        epilog: true,
        held_in,
        joins,
        ..CallReads::default()
    };
    let reports = reports.iter().map(|&(batch, keys)| {
        (
            ReportRead {
                one_by_one: true,
                batch: Some(batch),
                prefetch_fails: false,
            },
            ReportKeys::Entries(keys.iter().map(|&key| Some(key)).collect()),
        )
    });
    HitLoads::of_call(
        LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::EndsReport)),
        reports,
        |key: usize| subjects.get(key),
        |_: usize, _: usize| 0,
        (&call, NO_HOLDER_LINES),
    )
}

// Line PS, PS15b-7 U5: each held report has its own answers where NCBI makes it. Query 1's report
// (S) is made at query 2's arrival, where nothing has loaded S's blob: S's load gives H. Query 2's
// report (T, then S) is made at the epilog: T's load loads S's blob, and S's load then gives S
// itself from that place (`HitLoad::Placed`, as U1's). The subject's per-key answer is the walk's
// as before (`HitLoads::load`, from the per-key notes that the made reports still make).
#[test]
fn each_held_report_answers_its_hits_where_it_is_made() {
    let subjects = placed_subjects();
    let loads = placed_held_walk(
        &subjects,
        &[(0, &[1]), (1, &[2, 1])],
        (Vec::new(), Vec::new()),
    );
    let made = loads.made();
    assert_eq!(made.len(), 2);
    assert_eq!((made[0].at, made[1].at), (1, 2));
    assert_eq!(made[0].hits, [HeldKey::Key(1)]);
    assert!(matches!(
        made[0].answers[..],
        [HitLoad::Shown(shown)] if shown.holder() == Some(DbSequence::of_unrestricted(0))
    ));
    assert_eq!(made[1].hits, [HeldKey::Key(2), HeldKey::Key(1)]);
    assert!(matches!(
        made[1].answers[..],
        [HitLoad::Shown(shown), HitLoad::Placed]
            if shown.holder() == Some(DbSequence::of_unrestricted(1))
    ));
    assert_eq!(made[0].thrown.or(made[1].thrown), None);
    // The per-key answer of S is the first report's holder, as the walk gave it before.
    assert!(matches!(
        loads.load(1),
        HitLoad::Shown(shown) if shown.holder() == Some(DbSequence::of_unrestricted(0))
    ));
}

// Line PS, PS15b-7 U6: the `Hit`s that a round's call handed on get their answers where the next
// call makes the report (its epilog, after its own round joined the report): T's load loads S's
// blob, and S's load gives S itself, as U1's and U5's epilog; a `Hit` without parsed Seq-ids is
// itself (`HitLoad::Loaded`).
#[test]
fn a_carried_hit_is_answered_where_the_next_call_makes_its_report() {
    let subjects = placed_subjects();
    let carried = |key: Option<usize>| HeldHit {
        subject: key.map(|key| std::sync::Arc::new(subjects[key].clone())),
        ordinal: key.map_or(9, |key| key as u32),
        written: None,
        joined: Vec::new(),
    };
    let held_in = vec![carried(Some(2)), carried(Some(1)), carried(None)];
    let loads = placed_held_walk(&subjects, &[(0, &[])], (held_in, vec![true]));
    let [made] = loads.made() else {
        panic!("one held report, made at the epilog: {:?}", loads.made());
    };
    assert_eq!(made.at, 1);
    assert_eq!(
        made.hits,
        [
            HeldKey::Carried(0),
            HeldKey::Carried(1),
            HeldKey::Carried(2)
        ]
    );
    assert!(matches!(
        made.answers[..],
        [HitLoad::Shown(shown), HitLoad::Placed, HitLoad::Loaded]
            if shown.holder() == Some(DbSequence::of_unrestricted(1))
    ));
}

// Line PS, PS15b-7 U8: psiblast's PSSM query (`-in_pssm`, `-in_msa`) is never dropped from the
// scope, so the epilog makes the held report in the last batch's scope
// (`CallReads::epilog_in_scope`): the `Hit`s find what the batch's prefetch resolved, H for S's
// Seq-align id and S for T's, and NCBI writes H's record for S. After the formatter emptied the
// scope (FASTA queries) the epilog's scope is its own: T's load loads S's blob, and S's load gives
// S itself (U1).
#[test]
fn the_epilog_in_the_last_batchs_scope_finds_what_its_prefetch_resolved() {
    let subjects = placed_subjects();
    let made = |in_scope: bool| {
        let call = CallReads {
            held: true,
            epilog: true,
            epilog_in_scope: in_scope,
            ..CallReads::default()
        };
        let report = (
            ReportRead {
                one_by_one: false,
                batch: Some(0),
                prefetch_fails: false,
            },
            ReportKeys::Entries(vec![Some(1), Some(2)]),
        );
        let loads = HitLoads::of_call(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::EndsReport)),
            [report],
            |key: usize| subjects.get(key),
            |_: usize, _: usize| 0,
            (&call, NO_HOLDER_LINES),
        );
        let [made] = loads.made() else {
            panic!("one held report, made at the epilog: {:?}", loads.made());
        };
        assert_eq!(made.hits, [HeldKey::Key(1), HeldKey::Key(2)]);
        made.answers.clone()
    };
    let holder = |answer: &HitLoad| match answer {
        HitLoad::Shown(shown) => shown.holder(),
        _ => None,
    };
    let kept = made(true);
    assert_eq!(holder(&kept[0]), Some(DbSequence::of_unrestricted(0)));
    assert_eq!(holder(&kept[1]), Some(DbSequence::of_unrestricted(1)));
    let own = made(false);
    assert_eq!(own[0], HitLoad::Placed, "{own:?}");
    assert_eq!(holder(&own[1]), Some(DbSequence::of_unrestricted(1)));
}

// Line PS, PS15b-7 U9: query 1's held report (T, then S) is made at query 2's arrival, whose scope
// finds a query for T's Seq-align id (`CallReads::held_found`): T loads nothing there, so nothing
// loads S's blob, and S's load gives H, whose record NCBI writes for S; T's subject is loaded by no
// report (`HitLoad::Unread`: the report writes the found query's record). Where that scope finds
// nothing, T's load loads S's blob and S's load gives S itself (U1).
#[test]
fn a_held_hit_that_the_making_scope_finds_loads_nothing() {
    let subjects = placed_subjects();
    let h = DbSequence::of_unrestricted(0);
    let call_loads = |held_found: &[(usize, HeldKey)]| {
        let call = CallReads {
            held: true,
            epilog: true,
            held_found: held_found.iter().copied().collect(),
            ..CallReads::default()
        };
        let reports = [(0, vec![Some(2), Some(1)]), (1, Vec::new())].map(|(batch, keys)| {
            (
                ReportRead {
                    one_by_one: true,
                    batch: Some(batch),
                    prefetch_fails: false,
                },
                ReportKeys::Entries(keys),
            )
        });
        HitLoads::of_call(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::EndsReport)),
            reports,
            |key: usize| subjects.get(key),
            |_: usize, _: usize| 0,
            (&call, NO_HOLDER_LINES),
        )
    };
    let found = call_loads(&[(1, HeldKey::Key(2))]);
    let made = &found.made()[0];
    assert_eq!(
        (made.at, &made.hits[..]),
        (1, &[HeldKey::Key(2), HeldKey::Key(1)][..])
    );
    assert!(matches!(
        made.answers[..],
        [HitLoad::Unread, HitLoad::Shown(shown)] if shown.holder() == Some(h)
    ));
    assert_eq!(found.load(2), HitLoad::Unread);
    assert!(matches!(found.load(1), HitLoad::Shown(shown) if shown.holder() == Some(h)));
    let own = call_loads(&[]);
    assert!(matches!(
        own.made()[0].answers[..],
        [HitLoad::Shown(_), HitLoad::Placed]
    ));
    assert_eq!(own.load(1), HitLoad::Placed);
}

// Line PS, PS15b-7 U10: a round's call hands its held report (T, then S) on, and the scope of the
// arrival that makes it in the later call finds a query for T's Seq-align id
// (`CallReads::later_found`): the prediction loads nothing of T, so S's load gives H, whose record
// is written for S (not S's own from a blob that T's load placed), and T's subject is loaded by no
// report of the call.
#[test]
fn a_held_report_handed_on_leaves_out_the_hits_that_the_making_scope_finds() {
    let subjects = placed_subjects();
    let h = DbSequence::of_unrestricted(0);
    let hand_on = |later_found: &[HeldKey]| {
        let call = CallReads {
            held: true,
            later: true,
            later_found: later_found.iter().copied().collect(),
            ..CallReads::default()
        };
        let read = ReportRead {
            one_by_one: true,
            batch: Some(0),
            prefetch_fails: false,
        };
        HitLoads::of_call(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::EndsReport)),
            [(read, vec![Some(2), Some(1)])],
            |key: usize| subjects.get(key),
            |_: usize, _: usize| 0,
            (&call, NO_HOLDER_LINES),
        )
    };
    let found = hand_on(&[HeldKey::Key(2)]);
    assert!(found.made().is_empty());
    assert_eq!(found.held_out(), &[HeldKey::Key(2), HeldKey::Key(1)]);
    assert!(matches!(found.load(1), HitLoad::Shown(shown) if shown.holder() == Some(h)));
    assert_eq!(found.written_holder(1).map(|(holder, _)| holder), Some(h));
    assert_eq!(found.load(2), HitLoad::Unread);
    assert_eq!(hand_on(&[]).load(1), HitLoad::Placed);
}

// Line PS, PS-DLTX: a query's held report has the `Hit` Q, whose Seq-align id the scope of the
// query's batch finds as a query (the query's generated id, `CallReads::found`): the batch's
// prefetch loads nothing of Q. The later call that makes the report after NCBI's loop drops the
// batch (`CallReads::dropped`; deltablast's epilog) loads Q's database record there
// (`HitLoads::hand_held_on`), whose taxids the report looks up (`HitLoads::loaded`); a making in
// the batch's scope, or in a later scope that finds a query for Q's id
// (`CallReads::later_found`), loads nothing of Q.
#[test]
fn a_found_hit_handed_on_after_its_batch_is_dropped_is_loaded() {
    let q = sequence(vec![gb("QQ000001", 1)], 0);
    let read = ReportRead {
        one_by_one: false,
        batch: Some(0),
        prefetch_fails: false,
    };
    let loads = |dropped: bool, later_found: &[HeldKey]| {
        let call = CallReads {
            held: true,
            later: true,
            dropped,
            found: [(0, 0)].into_iter().collect(),
            later_found: later_found.iter().copied().collect(),
            ..CallReads::default()
        };
        HitLoads::of_call(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::EndsReport)),
            [(read, vec![Some(0)])],
            |key: usize| (key == 0).then_some(&q),
            |_: usize, _: usize| 0,
            (&call, NO_HOLDER_LINES),
        )
    };
    let dropped = loads(true, &[]);
    assert_eq!(dropped.held_out(), &[HeldKey::Key(0)]);
    assert!(dropped.found(0, 0));
    assert_eq!(dropped.load(0), HitLoad::Loaded);
    assert!(dropped.loaded(0));
    assert!(!loads(false, &[]).loaded(0));
    assert!(!loads(true, &[HeldKey::Key(0)]).loaded(0));
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3289-3299
// Line PS, PS-DLTX-N3c: a round of psiblast's `-in_pssm` hands its held report on in the batch's
// kept scope (`CallReads::dropped` false): first C, the `Hit` that the round before handed on
// (`HeldKey::Carried`), whose Seq-align id that scope finds (the PSSM's query's,
// `CallReads::later_found`), then the round's own B. NCBI's scope gives C the query and loads
// nothing of it, so the prediction loads B and nothing throws. Where the scope found nothing,
// C's load throws, which ends the report, and B loads nothing (`passed`). This pins the reader of
// `later_found` in the hand-on; which carried `Hit`s a kept scope puts there is pinned by
// report_prep_tests' `a_kept_pssm_scope_finds_the_carried_hits_of_the_querys_id` (`kept_finds`).
#[test]
fn a_carried_hit_that_the_kept_scope_finds_is_not_loaded() {
    let c = sequence(vec![gb("AA000001", 1)], 0).found_instead(Some(FoundInstead::Failed(
        LookupFailure::ncbi(crate::seqdb::tax_files::NO_ACCESSION_INFO),
    )));
    let b = sequence(vec![gb("BB000001", 1)], 1);
    let walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.made_later(false).load(&c), HitLoad::Throws);
    let h = DbSequence::of_unrestricted(2);
    let none = rustc_hash::FxHashSet::default();
    let hand_on = |later_found: &[HeldKey]| {
        let call = CallReads {
            held: true,
            later: true,
            held_in: vec![handed_on(&c, 0)],
            later_found: later_found.iter().copied().collect(),
            ..CallReads::default()
        };
        // A holder noted for B before: B's load in the prediction writes it no more.
        // One place for each `Hit` of `held_in`, as a call's walk starts.
        let mut loads = HitLoads {
            carried_joined: vec![Vec::new()],
            ..HitLoads::default()
        };
        loads.note_shown(1, ShownInstead::new(Some(h), ShownBy::Holder, 1), &none);
        let mut pending = vec![
            (HeldKey::Carried(0), Vec::new()),
            (HeldKey::Key(1), vec![1]),
        ];
        let mut passed = rustc_hash::FxHashSet::default();
        loads.hand_held_on(
            (&mut pending, HeldQuery::InScope),
            (Some(RunThrow::every_row(AfterThrow::EndsReport)), &call),
            &walk,
            &|key: usize| (key == 1).then_some(&b),
            (&none, &mut passed),
        );
        assert_eq!(loads.held_out(), &[HeldKey::Carried(0), HeldKey::Key(1)]);
        (loads, passed)
    };
    let (found, passed) = hand_on(&[HeldKey::Carried(0)]);
    assert!(passed.is_empty(), "{passed:?}");
    assert_eq!(found.written.get(&1), Some(&None));
    assert!(found.throws.is_empty());
    let (thrown, passed) = hand_on(&[]);
    assert!(passed.contains(&1));
    assert_eq!(thrown.written.get(&1), Some(&Some((h, 1))));
}

// Line PS, PS-DLTX (review 1, S2): the walk of a run reads a found `Hit` where the making of its
// held report loads it (`CallReads::making_reads`): the epilog's making, a later call's after NCBI
// drops the batch, an arrival's whose scope finds no query for it. The query's held report has
// the `Hit` Q, whose Seq-align id the scope of its batch finds as a query (`CallReads::found`).
// The walk of a run whose formats refuse a throw (`HitLoads::unordered`) makes no held report:
// the runs that make one (BLASTP's programs) answer each format as its run alone, and none of
// their formats refuses a throw.
#[test]
fn the_walk_reads_a_found_hit_where_its_held_report_is_made() {
    let q = sequence(vec![gb("QQ000001", 1)], 0);
    let read = |batch: usize| ReportRead {
        one_by_one: false,
        batch: Some(batch),
        prefetch_fails: false,
    };
    let held = CallReads {
        held: true,
        found: [(0, 0)].into_iter().collect(),
        ..CallReads::default()
    };
    let epilog = CallReads {
        epilog: true,
        ..held.clone()
    };
    let later = CallReads {
        later: true,
        dropped: true,
        ..held.clone()
    };
    // (case, the call, whether report 1 (batch 1, no `Hit`) arrives and makes the report, whether
    // Q is read).
    let cases = [
        ("epilog", epilog.clone(), false, true),
        ("later, after the drop", later.clone(), false, true),
        (
            "later, in the batch",
            CallReads {
                dropped: false,
                ..later.clone()
            },
            false,
            false,
        ),
        (
            "later, found there",
            CallReads {
                later_found: [HeldKey::Key(0)].into_iter().collect(),
                ..later
            },
            false,
            false,
        ),
        ("never", held, false, false),
        ("arrival", epilog.clone(), true, true),
        (
            "arrival, found there",
            CallReads {
                held_found: [(1, HeldKey::Key(0))].into_iter().collect(),
                ..epilog
            },
            true,
            false,
        ),
    ];
    let ordered = FormatThrow::from(Some(RunThrow::every_row(AfterThrow::EndsReport)));
    for (case, call, arrives, read_q) in cases {
        let mut reports = vec![(read(0), vec![Some(0)])];
        if arrives {
            reports.push((read(1), Vec::new()));
        }
        let loads = HitLoads::of_call(
            LoadsBefore::none(),
            ordered,
            reports,
            |key: usize| (key == 0).then_some(&q),
            |_: usize, _: usize| 0,
            (&call, NO_HOLDER_LINES),
        );
        assert!(loads.found(0, 0), "{case}");
        assert_eq!(loads.loaded(0), read_q, "{case}");
    }
}

// Line PS, PS-DLTX-N3: the calls of `the_walk_reads_a_found_hit_where_its_held_report_is_made`
// with a found `Hit` Q whose Bioseq's build throws (a PDB Seq-align id whose handle changes the
// chain, `ParsedSubject::bioseq_load_throws`; a query read with -parse_deflines that holds the
// id). Where the making of the held report loads Q (`CallReads::making_reads`), that load asks
// the database's loader, which the scope's find does not spare (`HitLoads::load_seen`): the
// walk of a run of one format (outfmt 15 alone) gives NCBI's catch. Where no making loads Q (a
// later call that makes the report in the batch's scope, a scope that finds Q, no making),
// nothing throws and the find spares Q its lookup.
#[test]
fn a_found_hit_whose_load_throws_where_its_held_report_is_made_is_caught() {
    let q = sequence(
        vec![
            pdb_id("1AB1", Some(321), None),
            pdb_id("1AB1", Some(65), None),
        ],
        0,
    );
    assert!(q.bioseq_load_throws());
    let read = |batch: usize, one_by_one: bool| ReportRead {
        one_by_one,
        batch: Some(batch),
        prefetch_fails: false,
    };
    let held = CallReads {
        held: true,
        found: [(0, 0)].into_iter().collect(),
        ..CallReads::default()
    };
    let epilog = CallReads {
        epilog: true,
        ..held.clone()
    };
    let later = CallReads {
        later: true,
        dropped: true,
        ..held.clone()
    };
    // (case, the call, whether report 1 (batch 1, no `Hit`) arrives and makes the report, whether
    // a making loads Q).
    let cases = [
        ("epilog", epilog.clone(), false, true),
        ("later, after the drop", later.clone(), false, true),
        (
            "later, in the batch",
            CallReads {
                dropped: false,
                ..later.clone()
            },
            false,
            false,
        ),
        (
            "later, found there",
            CallReads {
                later_found: [HeldKey::Key(0)].into_iter().collect(),
                ..later
            },
            false,
            false,
        ),
        ("never", held, false, false),
        ("arrival", epilog.clone(), true, true),
        (
            "arrival, found there",
            CallReads {
                held_found: [(1, HeldKey::Key(0))].into_iter().collect(),
                ..epilog
            },
            true,
            false,
        ),
    ];
    let exception = crate::ncbi_exception::NcbiException::new(
        crate::seqdb::GET_BIOSEQ_SITE,
        crate::seqdb::NO_TARGET_IN_HEADERS.as_bytes(),
    );
    let reads = BioseqReads { taxonomy: false };
    let ordered = FormatThrow::from(Some(RunThrow::every_row(AfterThrow::EndsReport)));
    let mut wrong = Vec::new();
    // With the batches' prefetches, which note Q as found, and without them.
    let cases = (cases.into_iter()).flat_map(|case| [(case.clone(), false), (case, true)]);
    for ((case, call, arrives, loads_q), one_by_one) in cases {
        let mut reports = vec![(read(0, one_by_one), vec![Some(0)])];
        if arrives {
            reports.push((read(1, one_by_one), Vec::new()));
        }
        let loads = HitLoads::of_call(
            LoadsBefore::none(),
            ordered,
            reports.clone(),
            |key: usize| (key == 0).then_some(&q),
            |_: usize, _: usize| 0,
            (&call, NO_HOLDER_LINES),
        );
        // The making catches Q's throw.
        let thrown = loads_q.then_some(&exception);
        if loads.thrown(0) != thrown || (loads.load(0) == HitLoad::Throws) != thrown.is_some() {
            wrong.push(format!("{case}: {:?} {:?}", loads.load(0), loads.thrown(0)));
        }
        let (load, seen) = loads.load_seen(0, true);
        // The record of Q's report reads the call's rule (`ScopeLoads::load_seen`).
        if seen == loads_q || loads.in_report(0).load_seen(0, true) != (load, seen) {
            wrong.push(format!("{case}: one by one {one_by_one}, seen {seen}"));
        }
        let check = q.fetched_with_scope(reads, load, seen);
        if check.is_err() {
            wrong.push(format!("{case}: {check:?}"));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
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
    walk.enter(Some(1));
    assert_eq!(walk.read(&s), shown(None, ShownBy::Order));
    // A query whose own batch noted S alone: the lookup's O, as NCBI gives it.
    let mut record = ScopeRecord::default();
    record.set_keeps_scope(Some(false));
    let shared: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(record));
    shared.write().unwrap().note_with(0, [&s], &[], None);
    let mut walk = ScopeWalk::new(LoadsBefore::new(&shared, Some(1), false), Some(false));
    walk.enter(Some(1));
    assert_eq!(walk.read(&s), HitLoad::Loaded);
}

// Line DBID hr-2 (design `R/hr/DESIGN_hr.md` 3.3; NCBI's `CSeqDBVol::GetBioseq`,
// seqdbvol.cpp:1305-1470): where the loads of a subject's Seq-align id give another database
// sequence, the record writers write that sequence's Bioseq, loaded by one of its definition lines
// (the B-line): the loader's `m_Ids` gives the first of its lines that holds the handle. LOSAT
// writes it only where every load of the subject gives that sequence by that line, and no load
// throws or gives the subject itself (`HitLoads::writes_shown_records`).
#[test]
fn the_writers_take_the_holder_where_every_load_gives_it_by_one_line() {
    let failure = || {
        Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        )))
    };
    let holder = DbSequence::of_unrestricted(10);
    // 0: the holder, loaded by its own line 0; its lines 1 and 2 hold the ids of 1 (a lookup that
    // finds 1 itself) and 2 (a lookup that fails).
    let parsed: Vec<ParsedSubject> = vec![
        lines(vec![
            vec![gb("AAA00009", 1)],
            vec![gb("AAA00001", 1)],
            vec![gb("AAA00003", 1)],
        ])
        .in_database(holder),
        sequence(vec![gb("AAA00001", 1)], 11),
        sequence(vec![gb("AAA00003", 1)], 12).found_instead(failure()),
    ];
    let subject = |key: usize| parsed.get(key);
    let none = |_: usize, _: usize| 0;
    let report = |batch: usize, keys: &[usize]| {
        (
            ReportRead {
                one_by_one: true,
                batch: Some(batch),
                prefetch_fails: false,
            },
            ReportKeys::Entries(keys.iter().map(|&key| Some(key)).collect()),
        )
    };
    let loads = |reports: Vec<(ReportRead, ReportKeys)>| {
        HitLoads::of(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::WritesRow)),
            reports,
            subject,
            none,
        )
    };
    // The holder first: its blob registers every line, so the loader gives it for 1 and 2 by
    // their lines (1 and 2), whose records the writers write.
    let held = loads(vec![report(0, &[0]), report(0, &[1, 2])]);
    for (key, line) in [(1, 1), (2, 2)] {
        assert_eq!(
            held.load(key),
            HitLoad::Shown(ShownInstead::new(Some(holder), ShownBy::Holder, line)),
            "{key}"
        );
        assert!(held.writes_shown_records(key), "{key}");
        assert_eq!(held.written_holder(key), Some((holder, line as usize)));
        assert!(held.loaded(key), "{key}");
    }
    assert!(held.writes_any_shown());
    assert!(!held.writes_shown_records(0) && held.written_holder(0).is_none());
    // Probe L-a of line DBID hr-2a: where the scope of every query that reports 1 finds a query
    // for its id, NCBI's scope gives that query; the check takes 1's own load (`load_seen`).
    assert_eq!(held.load_seen(1, true).0, HitLoad::Loaded);
    assert_eq!(held.load_seen(1, false).0, held.load(1));
    assert_eq!(held.load_seen(0, true).0, held.load(0));
    // 1 itself in an earlier batch's scope, the holder in the next: two answers, refused.
    let own_first = loads(vec![report(0, &[1]), report(1, &[0]), report(1, &[1])]);
    assert!(matches!(own_first.load(1), HitLoad::Shown(_)));
    // Where the scope of every query that reports 1 finds a query for its id, no place's answer
    // is read: its own load (review 2 of line DBID hr-2a phase B, M2).
    assert_eq!(own_first.load_seen(1, true).0, HitLoad::Loaded);
    assert!(!own_first.writes_shown_records(1) && !own_first.loaded(1));
    assert!(!own_first.writes_any_shown());
    // 2's lookup throws in one report and finds the holder in a later one of the same scope.
    let thrown_first = loads(vec![report(0, &[2, 0]), report(0, &[2])]);
    assert!(matches!(thrown_first.load(2), HitLoad::Shown(_)));
    assert!(!thrown_first.writes_shown_records(2));
    // Only a holder and line that LOSAT knows are written.
    let shown = |by, line| ShownInstead::new(Some(holder), by, line);
    assert_eq!(shown(ShownBy::Weak, 0).written(), Some((holder, 0)));
    for unknown in [
        shown(ShownBy::Holder, NO_LINE),
        shown(ShownBy::Order, 0),
        shown(ShownBy::Calls, 0),
        shown(ShownBy::Display, 0),
        ShownInstead::new(None, ShownBy::Holder, 0),
    ] {
        assert_eq!(unknown.written(), None, "{unknown:?}");
    }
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
    assert!(!shown.header_utf8() && !shown.unfetchable());
    assert!(ParsedSubject::shown_by(&record, 2, &subject).is_err());
    let bioseq =
        crate::report::shown_bioseq::ShownBioseq::new(&record, holder, 0, &subject).unwrap();
    assert_eq!(bioseq.ordinal(), 10);
    assert_eq!(bioseq.record.bioseq_ids(), &[gb("AAA00009", 1)]);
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
    assert!(subject.display_keys().is_some());
    let same = lines(vec![vec![gb("AAA00001", 1)]]);
    assert_eq!(same.display_other_id(), None);
    assert!(same.display_keys().is_none());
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
// db.x73.bx.own_lcl.punct.f0.reject).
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

// Line DBID hr2dl (probe `R/ad51/hr2dl/probe`, `-db "dlpA dlpB dlpC"`): the holder that the
// Seq-align id's own lookup gives (`FoundInstead::Sequence`, sequence 0) is no hit of the call.
// The description line of a pairwise report looks its title up again by the display id of the
// holder's line that holds the id (`ref|XX_000001.1|` of line 1), which the holder's Bioseq that
// the load gave by that line answers: NCBI 2.17.0 writes the title of line 1 (`XX_000001.1 X copy
// in Y`), one by one and after a prefetch alike. Without the database's lines of the holder
// (`NO_HOLDER_LINES`) LOSAT does not know that display id (`Some(None)`: the refusal of
// `common::database`).
#[test]
fn a_holder_that_no_report_names_describes_the_line_of_its_display_lookup() {
    let refseq = |accession: &str| {
        ParsedSeqId::Other(crate::seqid::model::TextseqId {
            accession: Some(accession.as_bytes().to_vec()),
            version: Some(1),
            ..Default::default()
        })
    };
    let holder = DbSequence::of_unrestricted(0);
    let mut record = lines(vec![
        vec![ParsedSeqId::Gi(9101), refseq("YA_000001")],
        vec![ParsedSeqId::Gi(9001), refseq("XX_000001")],
    ]);
    record.set.deflines[0].title = Some(b"Y protein".to_vec());
    record.set.deflines[1].title = Some(b"X copy in Y".to_vec());
    let record = record.in_database(holder);
    let own = sequence(vec![ParsedSeqId::Gi(9001), refseq("XX_000001")], 2);
    let keys = own.shown_keys(&record.set, holder);
    let subject = own.resolved(ScopeResolution {
        found: Some(FoundInstead::Sequence(holder)),
        gives: Some(holder),
        gives_keys: Some(keys),
        gives_build: GivenBuild::Bioseq,
        ..ScopeResolution::default()
    });
    assert!(subject.lookup_gives_holder(holder));
    let parsed = |key: usize| (key == 2).then_some(&subject);
    let lines_of = |sequence: DbSequence| {
        (sequence == holder).then(|| std::sync::Arc::new(record.set.clone()))
    };
    let holders: [(HolderLines<'_>, Option<Option<Described>>); 2] = [
        (&lines_of, Some(Some(Described::Line(1)))),
        (NO_HOLDER_LINES, Some(None)),
    ];
    let run = Some(RunThrow::every_row(AfterThrow::EndsAtAlignment {
        html: false,
    }));
    for one_by_one in [true, false] {
        let keys = if one_by_one {
            ReportKeys::Pairwise(PairwiseReads {
                hits: vec![vec![2]],
                described: vec![(0, 0)],
                aligned: 1,
            })
        } else {
            ReportKeys::Entries(vec![Some(2)])
        };
        for &(lines, described) in &holders {
            let loads = HitLoads::of_call(
                LoadsBefore::none(),
                run,
                [(one_by_one, keys.clone())],
                parsed,
                |_, _| 0,
                (&CallReads::default(), lines),
            );
            assert_eq!(
                loads.load(2),
                shown_at(0, ShownBy::Holder, 1),
                "{one_by_one}"
            );
            assert_eq!(loads.described_line(2), described, "{one_by_one}");
        }
    }
}

// Line DBID hr-2b: outfmt 1 to 4 rows by Bioseq handle (`HitLoads::note_rows`): a held subject
// joins the row of the subject that loads the same holder by the same line as its own record's;
// two held subjects of one Bioseq that no subject has as its own, or a holder loaded by another
// line than its record's, are refused; a key whose load in another query gives another Bioseq has
// no written holder.
#[test]
fn held_rows_join_the_row_of_their_holders_own_bioseq() {
    let a = DbSequence::of_unrestricted(1);
    let own = |line, target| AnchoredRow::Own {
        sequence: Some(a),
        line,
        target,
    };
    let held = |line: usize| AnchoredRow::Shown(Some((a, line)));
    // One by one: one Bioseq per sequence and line.
    let mut loads = HitLoads::default();
    let rows = [
        (1, Some(10), own(0, 0)),
        (2, Some(11), held(0)),
        (3, Some(12), held(1)),
    ];
    loads.note_rows(rows.into_iter(), false);
    assert_eq!(loads.anchored_row(2), Some(Some(1)));
    assert_eq!(loads.anchored_row(3), Some(Some(3)));
    assert_eq!(loads.anchored_row(1), None);
    // Two held subjects of one Bioseq that no subject has as its own: one handle shares a row,
    // two handles are not known to.
    loads.note_rows(
        [(4, Some(13), held(1)), (5, Some(13), held(1))].into_iter(),
        false,
    );
    assert_eq!(loads.anchored_row(4), Some(Some(4)));
    assert_eq!(loads.anchored_row(5), Some(Some(4)));
    loads.note_rows(
        [(8, Some(14), held(1)), (9, Some(15), held(1))].into_iter(),
        false,
    );
    assert_eq!(loads.anchored_row(9), Some(None));
    // An own load by another line than its record's, and an own load whose line is not known.
    loads.note_rows(
        [(6, Some(16), own(1, 0)), (7, Some(17), held(1))].into_iter(),
        false,
    );
    assert_eq!(loads.anchored_row(7), Some(None));
    loads.note_rows(
        [(20, Some(18), own(NO_LINE, 0)), (21, Some(19), held(0))].into_iter(),
        false,
    );
    assert_eq!(loads.anchored_row(21), Some(None));
    let unknown = AnchoredRow::Own {
        sequence: None,
        line: NO_LINE,
        target: 0,
    };
    loads.note_rows(
        [(22, Some(20), unknown), (23, Some(21), held(0))].into_iter(),
        false,
    );
    assert_eq!(loads.anchored_row(23), Some(None));
    // Another query's answer for one key that names another subject of the row that the key joined
    // (2 joined 1's row: `row_of` gives 1): the same row.
    loads.note_row(2, Some(2));
    assert_eq!(loads.anchored_row(2), Some(Some(1)));
    // The rows of a key in two queries are one Bioseq's and join (`HitLoads::note_row`): where the
    // load of the second gives another Bioseq (here by another line), the key has no written
    // holder, and the programs refuse it whatever its row.
    let mut two = HitLoads::writing_holder(2, a, 0);
    two.note_row(2, Some(1));
    assert_eq!(two.written_holder(2), Some((a, 0)));
    two.note_shown(
        2,
        ShownInstead::new(Some(a), ShownBy::Holder, 1),
        &Default::default(),
    );
    assert_eq!(two.written_holder(2), None);
    assert!(matches!(two.load(2), HitLoad::Shown(_)));
    // The prefetch: one Bioseq per Seq-align id handle, whatever the line.
    let mut bulk = HitLoads::default();
    let rows = [
        (1, Some(10), own(NO_LINE, 0)),
        (2, Some(10), held(3)),
        (3, Some(11), held(0)),
        (4, None, held(0)),
    ];
    bulk.note_rows(rows.into_iter(), true);
    assert_eq!(bulk.anchored_row(2), Some(Some(1)));
    assert_eq!(bulk.anchored_row(3), Some(Some(3)));
    assert_eq!(bulk.anchored_row(4), Some(Some(4)));
    // Two own loads of one handle (copies of one record) with a held subject: the first's row.
    let rows = [
        (5, Some(20), own(0, 0)),
        (6, Some(20), own(0, 0)),
        (7, Some(20), held(0)),
    ];
    bulk.note_rows(rows.into_iter(), true);
    assert_eq!(bulk.anchored_row(6), Some(Some(5)));
    assert_eq!(bulk.anchored_row(7), Some(Some(5)));
    assert_eq!(bulk.anchored_row(5), None);
}

// Line DBID hr-2b (hr2b3): copies of one record in two databases (one Seq-align id handle) load
// one Bioseq, whose rows NCBI's `CAlnMix` merges whatever hit sorts between them (probe
// `R/ad41/hr2b3/bin/copyprobe.py`, cases C1 and B1b): the later copies join the first's row, one
// by one whatever line LOSAT knows, in the prefetch by handle; own loads of two handles do not.
#[test]
fn copies_of_one_record_share_the_first_copys_row() {
    let a = DbSequence::of_unrestricted(1);
    let own = |line| AnchoredRow::Own {
        sequence: Some(a),
        line,
        target: 0,
    };
    let mut loads = HitLoads::default();
    loads.note_rows(
        [
            (3, Some(40), own(0)),
            (1, Some(40), own(0)),
            (2, None, own(1)),
        ]
        .into_iter(),
        false,
    );
    assert_eq!(loads.anchored_row(3), Some(Some(1)));
    assert_eq!(loads.anchored_row(1), None);
    assert_eq!(loads.anchored_row(2), None);
    loads.note_rows(
        [(4, Some(41), own(NO_LINE)), (5, Some(41), own(NO_LINE))].into_iter(),
        false,
    );
    assert_eq!(loads.anchored_row(5), Some(Some(4)));
    loads.note_rows(
        [(6, Some(42), own(0)), (7, Some(43), own(0))].into_iter(),
        false,
    );
    assert_eq!(loads.anchored_row(7), None);
    let mut bulk = HitLoads::default();
    bulk.note_rows(
        [
            (8, Some(44), own(NO_LINE)),
            (9, Some(44), own(NO_LINE)),
            (10, Some(45), own(0)),
        ]
        .into_iter(),
        true,
    );
    assert_eq!(bulk.anchored_row(9), Some(Some(8)));
    assert_eq!(bulk.anchored_row(10), None);
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:756-788
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
// Line WPUB SORT20 (rows `db.sortjoin.<program>.so.1` and `.so.3`, `db.sortjoin.tblastx.mix.*`):
// which Bioseq a subject shown in another's hit is comes from the loads of the report's own batch
// (`HitLoads::anchored_row_in`): read one by one after `gb|AAA00001.1|`, the scope gives that
// Bioseq for `gb|AAA00001|`, which joins its row; the prefetch loads a blob of its own for each
// Seq-align id handle, so there, as in any batch for an id that matches no other, it notes no row
// (a Bioseq of its own). A batch's answer is no other batch's, before or after it.
#[test]
fn a_subject_joins_a_row_only_in_the_batches_whose_loads_give_that_bioseq() {
    let parsed = [
        sequence(vec![gb("AAA00001", 1)], 0),
        sequence(vec![gb("BB000001", 1)], 1),
        sequence(vec![gb_unversioned("AAA00001")], 2),
    ];
    // The rows that the loads of each report, all of one hit of the subjects `hit`, note.
    let rows = |hit: [usize; 3], reads: &[(usize, bool)]| {
        let loads = HitLoads::of(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::EndsAtAlignment {
                html: false,
            })),
            reads.iter().map(|&(batch, one_by_one)| {
                let keys = if one_by_one {
                    ReportKeys::Pairwise(PairwiseReads {
                        hits: vec![hit.to_vec()],
                        described: vec![(0, 0)],
                        aligned: 1,
                    })
                } else {
                    ReportKeys::Entries(hit.map(Some).to_vec())
                };
                let read = ReportRead {
                    one_by_one,
                    batch: Some(batch),
                    prefetch_fails: false,
                };
                (read, keys)
            }),
            |key| parsed.get(key),
            |_, _| 0,
        );
        (0..reads.len())
            .map(|report| [0, 1, 2].map(|key| loads.anchored_row_in(report, key)))
            .collect::<Vec<_>>()
    };
    let own = [None; 3];
    let joined = [None, None, Some(Some(0))];
    let hit = [0, 1, 2];
    assert_eq!(rows(hit, &[(0, false), (0, false)]), [own, own]);
    assert_eq!(rows(hit, &[(0, true)]), [joined]);
    assert_eq!(
        rows(hit, &[(0, false), (1, true), (2, false), (3, false)]),
        [own, joined, own, own]
    );
    // The one report read one by one may come last.
    assert_eq!(
        rows(hit, &[(0, false), (0, false), (1, true)]),
        [own, own, joined]
    );
    // Read before `gb|AAA00001.1|`, the id without a version finds its own record.
    assert_eq!(rows([2, 1, 0], &[(0, true)]), [own]);
    assert_eq!(HitLoads::default().anchored_row_in(0, 1), None);
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:756-788
// The walk keeps how each report reads its subjects (`HitLoads::prefetch_of_report`): the reports
// of one batch that read alike are one run (`ReportReads`), which allocates nothing.
#[test]
fn the_walk_names_how_each_report_reads_its_subjects() {
    let walk = |reads: &[ReportRead]| {
        let loads = HitLoads::of(
            LoadsBefore::none(),
            None,
            (reads.iter()).map(|&read| (read, ReportKeys::Entries(Vec::new()))),
            |_| None,
            |_, _| 0,
        );
        for (report, &read) in reads.iter().enumerate() {
            assert_eq!(loads.prefetch_of_report(report), Some(read), "{report}");
        }
        assert_eq!(loads.prefetch_of_report(reads.len()), None);
        if loads.reads.more.is_empty() {
            assert_eq!(loads.reads.more.capacity(), 0);
        }
        (loads.reads.first.iter().chain(&loads.reads.more))
            .map(|run| run.end)
            .collect::<Vec<_>>()
    };
    let read = |batch: usize, one_by_one: bool| ReportRead {
        one_by_one,
        batch: Some(batch),
        prefetch_fails: false,
    };
    let (bulk, single) = (|batch| read(batch, false), |batch| read(batch, true));
    let failed = ReportRead {
        prefetch_fails: true,
        ..single(1)
    };
    assert!(walk(&[]).is_empty());
    assert_eq!(walk(&[bulk(0), bulk(0)]), [2]);
    assert_eq!(walk(&[bulk(0), single(1), bulk(2), bulk(3)]), [1, 2, 3, 4]);
    assert_eq!(
        walk(&[bulk(0), bulk(0), single(1), failed, failed]),
        [2, 3, 5]
    );
    // A report read in the scope of the report before (no batch of its own).
    assert_eq!(walk(&[ReportRead::from(true), bulk(0)]), [1, 2]);
    assert_eq!(HitLoads::default().prefetch_of_report(0), None);
}

// Rows `db.fqb.o3.dl.copy.*`: the subjects that deltablast's domain database serves
// (`CallReads::domain`) share a row where they are one Bioseq. The prefetch loads a blob for each
// Seq-align id handle: the copies 0 and 1 of `gb|AB600003.1|` join, `gb|AB600003|` (2) is another.
// One by one the scope finds the id of 2 in the sequence loaded for 0: one Bioseq by its sequence
// and line, whatever hit comes between (3, which `-db` serves) and whichever of them one hit
// holds. A hit that has a description line and no alignment loads its first subject alone: the
// other is not read and takes no record of the line.
#[test]
fn the_subjects_of_one_domain_sequence_share_a_row() {
    let subjects = [
        sequence(vec![gb("AB600003", 1)], 0),
        sequence(vec![gb("AB600003", 1)], 1),
        sequence(vec![gb_unversioned("AB600003")], 2),
        sequence(vec![gb("AB609998", 1)], 3),
    ];
    // A report of the prefetch (`None`), or one read one by one: its hits and how many it aligns.
    let walk = |pairwise: Option<(&[&[usize]], usize)>, line_of_two: u32| {
        let call = CallReads {
            found: [0, 1, 2].map(|key| (0, key)).into(),
            domain: [(0, (7, 0)), (1, (7, 0)), (2, (7, line_of_two))].into(),
            ..CallReads::default()
        };
        let read = ReportRead {
            one_by_one: pairwise.is_some(),
            batch: Some(0),
            prefetch_fails: false,
        };
        let reported = match pairwise {
            Some((hits, aligned)) => ReportKeys::Pairwise(PairwiseReads {
                hits: hits.iter().map(|hit| hit.to_vec()).collect(),
                described: (0..hits.len()).map(|hit| (hit, 0)).collect(),
                aligned,
            }),
            None => ReportKeys::Entries([0, 3, 1, 2].map(Some).to_vec()),
        };
        HitLoads::of_call(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::EndsAtAlignment {
                html: false,
            })),
            [(read, reported)],
            |key| subjects.get(key),
            |_, _| 0,
            (&call, NO_HOLDER_LINES),
        )
    };
    let rows = |loads: &HitLoads| [0, 1, 2, 3].map(|key| loads.anchored_row(key));
    let bulk = walk(None, 0);
    assert_eq!(rows(&bulk), [None, Some(Some(0)), None, None]);
    let apart: Option<(&[&[usize]], usize)> = Some((&[&[0], &[3], &[1], &[2]], 4));
    let joined = [None, Some(Some(0)), Some(Some(0)), None];
    assert_eq!(rows(&walk(apart, 0)), joined);
    // Another line of the sequence is another Bioseq.
    assert_eq!(rows(&walk(apart, 1)), [None, Some(Some(0)), None, None]);
    // Two of them in one hit, both aligned.
    assert_eq!(rows(&walk(Some((&[&[0, 1], &[3], &[2]], 3)), 0)), joined);
    // The hit of 0 and 2 has a description line and no alignment.
    let line = walk(Some((&[&[3], &[0, 2]], 1)), 0);
    assert_eq!(rows(&line), [None; 4]);
    assert_eq!(line.load(0), HitLoad::Loaded);
    assert_eq!(line.load(2), HitLoad::Unread);
}

// Review 1 of line DBID hr-2b, L-3: a copy that loads its own record joins the first copy's row
// in each query; where two queries or batches give it two rows (another first copy in each),
// both are rows of its one Bioseq (one Seq-align id handle), so they join, never a row that LOSAT
// does not name (`HitLoads::join_copies`). A held subject's too (`HitLoads::note_row`, line WQA
// item D63-sh1: a query that shows the holder names the row by it, one that does not by its first
// held subject), but for a row that LOSAT does not name, which stays so.
#[test]
fn a_copy_s_rows_of_two_queries_join() {
    let a = DbSequence::of_unrestricted(1);
    let own = AnchoredRow::Own {
        sequence: Some(a),
        line: 0,
        target: 0,
    };
    let mut loads = HitLoads::default();
    loads.note_rows([(3, Some(40), own), (6, Some(40), own)].into_iter(), false);
    loads.note_rows([(0, Some(40), own), (6, Some(40), own)].into_iter(), false);
    loads.note_rows([(2, Some(40), own), (5, Some(40), own)].into_iter(), true);
    for key in [3, 6] {
        assert_eq!(loads.anchored_row(key), Some(Some(0)), "{key}");
    }
    assert_eq!(loads.anchored_row(0), None);
    assert_eq!(loads.anchored_row(5), Some(Some(2)));
    // The later row of a subject that already joins the earlier one.
    loads.note_rows([(2, Some(40), own), (3, Some(40), own)].into_iter(), false);
    for key in [2, 3, 5, 6] {
        assert_eq!(loads.anchored_row(key), Some(Some(0)), "{key}");
    }
    let held = AnchoredRow::Shown(Some((a, 0)));
    loads.note_rows([(7, Some(41), held), (9, Some(41), held)].into_iter(), true);
    loads.note_rows([(8, Some(41), held), (9, Some(41), held)].into_iter(), true);
    for key in [7, 8, 9] {
        assert_eq!(loads.anchored_row(key), Some(Some(7)), "{key}");
    }
    let noted = |notes: &[(usize, Option<usize>)]| {
        let mut loads = HitLoads::default();
        loads.next_scope(1);
        for &(key, row) in notes {
            loads.note_row(key, row);
        }
        loads.scoped.end = 2;
        [1, 2, 5].map(|key| {
            let row = loads.anchored_row(key);
            assert_eq!(loads.anchored_row_in(1, key), row, "{notes:?} {key}");
            row
        })
    };
    // 5 holds 1 and 2: the first query shows 5 and 2, the second 1 and 2.
    let joined = [(2, Some(5)), (1, Some(1)), (2, Some(1))];
    assert_eq!(noted(&joined), [Some(Some(1)); 3]);
    for notes in [[(2, None), (2, Some(5))], [(2, Some(5)), (2, None)]] {
        assert_eq!(noted(&notes), [None, Some(None), None]);
    }
}

// Review 1 of line DBID hr-2b, M-1 (review 4 of pfoff-4, `pq.zr1.V.U1.b1.0`): a subject whose
// load threw at its description line and whose alignment's load later gave another sequence
// (prefetch off): the description writes the line of NCBI's `catch` (`describes_thrown`), the
// alignment that sequence's record (`written_holder`), not a refusal of both.
#[test]
fn a_thrown_description_keeps_the_held_alignment() {
    let mut loads = HitLoads::default();
    let holder = DbSequence::of_unrestricted(4);
    let shown = ShownInstead::new(Some(holder), ShownBy::Weak, 0);
    loads.shown.insert(3, shown);
    loads.note_shown(3, shown, &Default::default());
    loads.note_described(3, Some(Described::Thrown));
    loads.writes_shown = true;
    assert!(loads.describes_thrown(3));
    assert_eq!(loads.written_holder(3), Some((holder, 0)));
    assert_eq!(loads.described_line(3), Some(Some(Described::Thrown)));
    // Another report that describes it by a line: LOSAT does not know one answer.
    loads.note_described(3, Some(Described::Line(0)));
    assert_eq!(loads.described_line(3), Some(None));
    assert!(!loads.describes_thrown(3));
}

#[test]
fn a_holder_that_a_batch_loaded_answers_the_loads_of_every_later_batch() {
    // 0: the subject `gb|AAA00030.1|`; 1: a holder whose line holds that id after its own
    // `ref|NP_100031.1|`, loaded by its own hit in batch 0 (line DBID hr2c2, rows
    // `db.hr2.mb.slH.*`: NCBI writes the holder in every later batch). A line with
    // `gb|AAA00031.1|` before that id gives no Bioseq for it: row `db.sh1ids.blastp.twogb.b1`.
    let parsed = [
        sequence(vec![gb("AAA00030", 1)], 0),
        sequence(vec![refseq("NP_100031", 1), gb("AAA00030", 1)], 1),
    ];
    let record: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(ScopeRecord::default()));
    record.write().unwrap().set_keeps_scope(Some(false));
    record.write().unwrap().note(0, [&parsed[1]]);
    let load_in = |batch: usize| {
        let read = ReportRead {
            one_by_one: true,
            batch: Some(batch),
            prefetch_fails: false,
        };
        HitLoads::of(
            LoadsBefore::new(&record, Some(batch), false),
            Some(RunThrow::every_row(AfterThrow::WritesRow)),
            [(read, ReportKeys::Entries(vec![Some(0)]))],
            |key| parsed.get(key),
            |_, _| 0,
        )
        .load(0)
    };
    let second = load_in(1);
    assert!(
        matches!(second, HitLoad::Shown(shown)
            if shown.holder() == Some(DbSequence::of_unrestricted(1))),
        "{second:?}"
    );
    // The record of batch 1 notes that load as the holder's blob, not the subject's own, so
    // the loader still holds the id for the holder in batch 2.
    record.write().unwrap().note(1, [&parsed[0]]);
    assert_eq!(load_in(2), second);
}

#[test]
fn the_walk_names_the_batch_whose_prefetch_gave_another_sequence() {
    // Line DBID pcnc D-13: the checks after a call's prefetches ask the lookups before the
    // prefetch of the subject's batch (RG-D's pcn walk at BATCH_SIZE=1). The holder 1 of the
    // subject 0's id, loaded in batch 0, answers the prefetches of batches 1 and 2.
    let parsed = [
        sequence(vec![gb("AAA00030", 1)], 0),
        sequence(vec![gb("AAA00031", 1), gb("AAA00030", 1)], 1),
    ];
    let record: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(ScopeRecord::default()));
    record.write().unwrap().set_keeps_scope(Some(false));
    record.write().unwrap().note(0, [&parsed[1]]);
    let walk = |batches: &[usize]| {
        let read = |batch: usize| ReportRead {
            one_by_one: false,
            batch: Some(batch),
            prefetch_fails: false,
        };
        HitLoads::of(
            LoadsBefore::new(&record, Some(batches[0]), false),
            Some(RunThrow::every_row(AfterThrow::WritesRow)),
            batches
                .iter()
                .map(|&batch| (read(batch), ReportKeys::Entries(vec![Some(0)])))
                .collect::<Vec<_>>(),
            |key| parsed.get(key),
            |_, _| 0,
        )
    };
    let one = walk(&[2]);
    assert!(
        matches!(one.prefetched((Some(2), 0)), Some(HitLoad::Shown(shown))
            if shown.holder() == Some(DbSequence::of_unrestricted(1))),
        "{:?}",
        one.prefetched((Some(2), 0))
    );
    let batches = |loads: &HitLoads| -> Vec<Option<usize>> {
        loads
            .prefetched_batches(0)
            .iter()
            .map(|answer| answer.batch())
            .collect()
    };
    assert_eq!(batches(&one), [Some(2)]);
    assert_eq!(one.prefetched((Some(1), 0)), None);
    // The prefetches of two batches: each batch's answer is kept, by its number (RG-D pf-batch
    // D1; was the last answer, naming no batch, RG-D R2-H2).
    let two = walk(&[1, 2]);
    assert_eq!(batches(&two), [Some(1), Some(2)]);
    assert!(two.prefetched((Some(1), 0)).is_some());
    assert!(two.prefetched((Some(2), 0)).is_some());
    assert_eq!(two.prefetched((None, 0)), None);
}

#[test]
fn prefetched_answer_per_batch() {
    // RG-D pf-batch (H2 of review 2 of RG-D bp-taxgate, BATCH_SIZE=1): batches 1 to 5 report C,
    // D, A, B2 and A. C and B2 hold A's Seq-align id: batch 3's prefetch answers A with C (batch
    // 1's load put the id in the loader's map), batch 5's with B2 (batch 4's load put it there
    // again). Each batch keeps its own answer; batch 5's does not replace batch 3's.
    let parsed = [
        sequence(vec![gb("AAA00030", 1)], 0),
        sequence(vec![gb("AAA00031", 1), gb("AAA00030", 1)], 1),
        sequence(vec![gb("AAA00032", 1)], 2),
        sequence(vec![gb("AAA00033", 1), gb("AAA00030", 1)], 3),
    ];
    let (a, c, b2) = (0, 1, 3);
    let record: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(ScopeRecord::default()));
    record.write().unwrap().set_keeps_scope(Some(false));
    let read = |batch: usize| ReportRead {
        one_by_one: false,
        batch: Some(batch),
        prefetch_fails: false,
    };
    let loads = HitLoads::of(
        LoadsBefore::new(&record, Some(1), false),
        Some(RunThrow::every_row(AfterThrow::WritesRow)),
        [(1, c), (2, 2), (3, a), (4, b2), (5, a)]
            .map(|(batch, key)| (read(batch), ReportKeys::Entries(vec![Some(key)]))),
        |key| parsed.get(key),
        |_, _| 0,
    );
    let holder = |answer: Option<HitLoad>| match answer {
        Some(HitLoad::Shown(shown)) => shown.holder(),
        _ => None,
    };
    assert_eq!(
        holder(loads.prefetched((Some(3), a))),
        Some(DbSequence::of_unrestricted(c as u32)),
        "{:?}",
        loads.prefetched_batches(a)
    );
    assert_eq!(
        holder(loads.prefetched((Some(5), a))),
        Some(DbSequence::of_unrestricted(b2 as u32)),
        "{:?}",
        loads.prefetched_batches(a)
    );
    let answers: Vec<(Option<usize>, Option<DbSequence>)> = loads
        .prefetched_batches(a)
        .iter()
        .map(|answer| (answer.batch(), holder(Some(answer.load()))))
        .collect();
    assert_eq!(
        answers,
        [
            (Some(3), Some(DbSequence::of_unrestricted(c as u32))),
            (Some(5), Some(DbSequence::of_unrestricted(b2 as u32))),
        ]
    );
    // A batch whose prefetch did not read A has no answer for it.
    assert_eq!(loads.prefetched((Some(4), a)), None);
    // The subjects that their batches' prefetches loaded as themselves have no answer (review
    // M1-r7 of RG-D pf-batch: the record keeps no `Loaded` answer).
    for (batch, key) in [(1, c), (2, 2), (4, b2)] {
        assert_eq!(loads.prefetched((Some(batch), key)), None, "{batch} {key}");
        assert!(loads.prefetched_batches(key).is_empty(), "{batch} {key}");
    }
}

#[test]
fn each_batch_keeps_one_prefetch_answer() {
    // RG-D pf-batch D1, the rule of `HitLoads::note_prefetched`: an answer of the same batch
    // replaces its earlier one, one of another batch is added by its batch's number, and without
    // numbered batches (`ReportRead::from`) the last answer is kept. A subject in one batch's
    // prefetch set is held without a vector (review of RG-D pf-batch, M1), and an answer that is
    // not another sequence is kept as no answer (M1-r7, M1-r8).
    let answers = |record: &PrefetchRecord, key: usize| -> Vec<(Option<usize>, HitLoad)> {
        record
            .of_key(key)
            .iter()
            .map(|answer| (answer.batch(), answer.load()))
            .collect()
    };
    let (a, b) = (
        shown(Some(11), ShownBy::Holder),
        shown(Some(12), ShownBy::Holder),
    );
    let mut record = PrefetchRecord::default();
    record.note(Some(3), 7, HitLoad::Loaded);
    assert!(record.one.is_empty() && record.several.is_empty());
    assert_eq!(record.get(Some(3), 7), None);
    record.note(Some(3), 7, a);
    record.note(Some(4), 8, b);
    assert_eq!(answers(&record, 7), [(Some(3), a)]);
    assert_eq!(record.get(Some(3), 7), Some(a));
    assert_eq!(record.get(Some(4), 7), None);
    assert_eq!(record.get(None, 7), None);
    assert!(record.several.is_empty());
    // The prefetches of three batches, two noted again after a later one (the walk notes its
    // batches in their order; the rule holds in any order): the answers by batch number, each
    // read by its batch; the other subject keeps its one answer.
    record.note(Some(9), 7, b);
    record.note(Some(5), 7, a);
    record.note(Some(9), 7, a);
    record.note(Some(3), 7, b);
    assert_eq!(
        answers(&record, 7),
        [(Some(3), b), (Some(5), a), (Some(9), a),]
    );
    assert_eq!(record.get(Some(5), 7), Some(a));
    assert_eq!(record.get(Some(3), 7), Some(b));
    assert_eq!(record.get(Some(4), 7), None);
    assert!(!record.one.contains_key(&7));
    assert_eq!(answers(&record, 8), [(Some(4), b)]);
    // A `Loaded` answer takes its batch's answer out; one of a batch without an answer changes
    // nothing.
    record.note(Some(5), 7, HitLoad::Loaded);
    record.note(Some(6), 7, HitLoad::Loaded);
    assert_eq!(answers(&record, 7), [(Some(3), b), (Some(9), a)]);
    assert_eq!(record.get(Some(5), 7), None);
    // A key that the rename drops reads as no answer; the others keep their answers.
    let mut record = record.renamed(|key| (key == 7).then_some(2));
    assert_eq!(answers(&record, 2).len(), 2);
    assert!(record.several.contains_key(&2));
    assert_eq!(record.get(Some(4), 8), None);
    assert!(record.one.is_empty());
    // A subject left with one answer has it without a vector again, and with none takes no slot.
    record.note(Some(9), 2, HitLoad::Loaded);
    assert_eq!(answers(&record, 2), [(Some(3), b)]);
    assert!(record.one.contains_key(&2) && record.several.is_empty());
    record.note(Some(3), 2, HitLoad::Loaded);
    assert!(record.one.is_empty() && record.several.is_empty());
    // An answer that is not another sequence (a throw, a subject that no report reads, a refused
    // load) is kept as no answer, as `Loaded` is (M1-r8): it takes its batch's answer out and adds
    // none.
    let mut not_shown = PrefetchRecord::default();
    not_shown.note(Some(3), 7, a);
    for load in [
        HitLoad::Throws,
        HitLoad::Unread,
        HitLoad::Refused(ThrowRefusal::Mixed),
    ] {
        not_shown.note(Some(4), 7, load);
        assert_eq!(answers(&not_shown, 7), [(Some(3), a)], "{load:?}");
        assert_eq!(not_shown.get(Some(4), 7), None, "{load:?}");
    }
    not_shown.note(Some(3), 7, HitLoad::Throws);
    assert!(not_shown.one.is_empty() && not_shown.several.is_empty());
    let mut unnumbered = PrefetchRecord::default();
    unnumbered.note(None, 0, HitLoad::Loaded);
    unnumbered.note(None, 0, a);
    assert_eq!(answers(&unnumbered, 0), [(None, a)]);
    assert_eq!(unnumbered.get(None, 0), Some(a));
    assert_eq!(unnumbered.get(Some(0), 0), None);
    unnumbered.note(None, 0, HitLoad::Loaded);
    assert_eq!(unnumbered.get(None, 0), None);
    assert!(unnumbered.one.is_empty() && unnumbered.several.is_empty());
}

#[test]
fn a_report_takes_no_answer_as_its_batchs_own_load() {
    // Review M1-r7 of RG-D pf-batch: the record keeps no `Loaded` answer, so a report of the walk
    // takes no answer for a subject that its batch's prefetch read as the subject itself: another
    // sequence writes its holder, and a later batch's load of the subject itself clears it.
    let mut loads = HitLoads::default();
    let loaded = rustc_hash::FxHashSet::default();
    let subject = sequence(vec![gb("AAA00001", 1)], 0);
    let holder = Some((DbSequence::of_unrestricted(1), 0));
    let shown = ShownInstead::new(Some(DbSequence::of_unrestricted(1)), ShownBy::Holder, 0);
    loads.note_prefetched(Some(1), 0, HitLoad::Shown(shown));
    loads.note_batch_answer((Some(1), 0, &subject), &loaded);
    assert_eq!(loads.written.get(&0), Some(&holder));
    loads.note_prefetched(Some(2), 0, HitLoad::Loaded);
    loads.note_batch_answer((Some(2), 0, &subject), &loaded);
    assert_eq!(loads.written.get(&0), Some(&None));
    let batches: Vec<Option<usize>> = loads
        .prefetched_batches(0)
        .iter()
        .map(|answer| answer.batch())
        .collect();
    assert_eq!(batches, [Some(1)]);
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
    walk.enter(Some(2));
    assert_eq!(walk.load(&a), shown_at(1, ShownBy::Holder, 1));
    let mut walk = ScopeWalk::new(before(&both), Some(false));
    walk.enter(Some(2));
    assert_eq!(walk.load(&a), shown_named(1));
}

// Re-review of line RG series D's D-SO-5, M1 (D-SO-10): three sequences of one note hold the
// subject's Seq-align id, and the subject's own may have registered it last. The checks that
// decide by the holder (`common::database::check_prefetched_parsed`, `pssm_holds` of
// BLASTP) see no holder, as before the words named another sequence, so they refuse the subject
// whichever of the others NCBI's order gives; the refusal names one of them. A later load of the
// handle (the scope's cache) gives the same.
#[test]
fn an_unsure_own_registrant_names_another_holder_in_the_words_alone() {
    let a = sequence(vec![gb("AAA00001", 1)], 0);
    let b = lines(vec![vec![gb("BBB00002", 1)], vec![gb("AAA00001", 1)]])
        .in_database(DbSequence::of_unrestricted(1));
    let c = lines(vec![vec![gb("CCC00003", 1)], vec![gb("AAA00001", 1)]])
        .in_database(DbSequence::of_unrestricted(2));
    let mut record = ScopeRecord::default();
    record.note(0, [&a, &b, &c]);
    let before = LoadsBefore::new(
        &std::sync::Arc::new(std::sync::RwLock::new(record)),
        Some(1),
        false,
    );
    let ordinals: Vec<u32> = before
        .registrants_of(&a)
        .iter()
        .map(|sequence| sequence.ordinal())
        .collect();
    assert_eq!(ordinals, [0, 1, 2]);
    let mut walk = ScopeWalk::new(before, Some(false));
    walk.enter(Some(1));
    let load = walk.load(&a);
    assert_eq!(load, shown_named(1));
    let HitLoad::Shown(shown) = load else {
        unreachable!()
    };
    assert_eq!(shown.holder(), None);
    let words = a.shown_reason(shown);
    assert!(
        words.contains(
            "for which LOSAT cannot list whether database sequence 1, which also holds it, is loaded before it"
        ),
        "{words}"
    );
    let pssm = a.pssm_held_reason(shown);
    assert!(
        pssm.contains("cannot list whether database sequence 1, which also holds it"),
        "{pssm}"
    );
    assert_eq!(walk.load(&a), shown_named(1));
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
    assert_eq!(other.thrown_length(200, None), 220);
    // The domain database's length, where its loader gives a sequence for the id, comes first.
    assert_eq!(
        (
            other.caught_length(Some(200)),
            other.thrown_length(220, Some(200))
        ),
        (Some(200), 200)
    );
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
    assert_eq!(
        (own.given_length(), own.thrown_length(200, None)),
        (None, 200)
    );
    assert_eq!(
        (own.caught_length(None), own.thrown_length(220, Some(200))),
        (None, 200)
    );
    let failed = lines(vec![vec![pdb_id("1AB1", Some(65), Some("A"))]]).resolved(ScopeResolution {
        found: Some(FoundInstead::Failed(LookupFailure::ncbi(no_target))),
        ..ScopeResolution::default()
    });
    assert_eq!(failed.thrown_length(200, None), 0);
    assert_eq!(failed.thrown_length(200, Some(180)), 0);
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
    // A subject whose load neither throws nor gives an empty handle is not asked (its id of a
    // query is `common::database::refuse_id_of_a_query`'s refusal).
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
    // without a version for one with it) does not hide either: LOSAT refuses the subject at its
    // reports (`refuse_id_of_a_query`) until NCBI's exact weak rule is pinned (decision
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

#[test]
fn held_reads_of_one_call_register_in_the_walks_order() {
    // Review 2 of line DBID hr-3, M-A (probe family `m`, `qm1`/`qm2` with the prefetch off): H1
    // holds S1's Seq-align id and Z's, H2 holds S2's and Z's, Y holds Z's; H1, H2, then Y are
    // loaded by calls of their own, so `m_Ids` gives Y for Z's id. One call's PSSM reads S1 and S2
    // (their lookups fail): `m_Ids` gives H1 and H2, whose new blobs register their lines again in
    // the order of the reads, so a later read of Z gives the holder read last.
    let failure = || {
        Some(FoundInstead::Failed(LookupFailure::ncbi(
            crate::seqdb::tax_files::NO_ACCESSION_INFO,
        )))
    };
    let seq = DbSequence::of_unrestricted;
    let h1 = lines(vec![
        vec![gb("HHH00001", 1)],
        vec![gb("SSS00001", 1)],
        vec![gb("ZZZ00001", 1)],
    ])
    .in_database(seq(0));
    let h2 = lines(vec![
        vec![gb("HHH00002", 1)],
        vec![gb("SSS00002", 1)],
        vec![gb("ZZZ00001", 1)],
    ])
    .in_database(seq(1));
    let y = lines(vec![vec![gb("YYY00001", 1)], vec![gb("ZZZ00001", 1)]]).in_database(seq(2));
    let s1 = sequence(vec![gb("SSS00001", 1)], 3).found_instead(failure());
    let s2 = sequence(vec![gb("SSS00002", 1)], 4).found_instead(failure());
    let z = sequence(vec![gb("ZZZ00001", 1)], 5);
    for (reads, last) in [([&s1, &s2], 1), ([&s2, &s1], 0)] {
        let mut record = ScopeRecord::default();
        record.set_keeps_scope(Some(false));
        let shared: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(record));
        for (batch, subject) in [&h1, &h2, &y].into_iter().enumerate() {
            shared
                .write()
                .unwrap()
                .note_with(batch, [subject], &[], None);
        }
        let mut walk = ScopeWalk::new(LoadsBefore::new(&shared, Some(3), false), Some(false));
        walk.enter(Some(3));
        for subject in reads {
            assert!(matches!(walk.read(subject), HitLoad::Shown(_)));
        }
        let held = walk.take_held();
        assert_eq!(held.len(), 2);
        assert!(held.iter().all(|load| load.ordered && load.blob.is_some()));
        let held: Vec<&HeldLoad> = held.iter().collect();
        shared
            .write()
            .unwrap()
            .note_with(3, reads.iter().copied(), &held, None);
        let mut walk = ScopeWalk::new(LoadsBefore::new(&shared, Some(4), false), Some(false));
        walk.enter(Some(4));
        // hr-2a names the holder's line of Z's id (`ZZZ00001`, the third).
        assert_eq!(walk.read(&z), shown_at(last, ShownBy::Holder, 2));
        // The same held loads as ties of the prefetch's pass: their order is not known.
        let ties: Vec<HeldLoad> = held
            .iter()
            .map(|&load| HeldLoad {
                ordered: false,
                ..load.clone()
            })
            .collect();
        let mut record = ScopeRecord::default();
        record.set_keeps_scope(Some(false));
        let shared: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(record));
        for (batch, subject) in [&h1, &h2, &y].into_iter().enumerate() {
            shared
                .write()
                .unwrap()
                .note_with(batch, [subject], &[], None);
        }
        shared.write().unwrap().note_with(
            3,
            reads.iter().copied(),
            &ties.iter().collect::<Vec<_>>(),
            None,
        );
        let mut walk = ScopeWalk::new(LoadsBefore::new(&shared, Some(4), false), Some(false));
        walk.enter(Some(4));
        assert!(matches!(
            walk.read(&z),
            HitLoad::Shown(shown) if shown.by() == ShownBy::Order
        ));
    }
}

#[test]
fn a_load_that_one_of_two_scope_lifetimes_makes_may_not_register() {
    // Review 2 of line DBID hr-3, L-A: where LOSAT does not know whether the run keeps one scope
    // (`keeps_scope` `None`: a library call of several formats), a later batch's load by an id
    // that the run's scope resolved and the batch's own did not reaches the loader in one
    // lifetime only, so the lines of its blob may or may not register: a later read of one of
    // them whose lookup gives another sequence does not know which it gets.
    // Line DBID ord-hold (hr3c's test meeting hr-2a's `held_instead`): where `m_Ids` still holds
    // U's handle at batch 1, the load of S's id gives U's blob in either lifetime, so S's blob and
    // `QQQ00001` never register and Q reads its own; L-A's case needs `m_Ids` to have dropped
    // U's handle first (1,000 newer handles in batch 0), while the run's scope still holds U.
    let u = sequence(vec![gb("SSS00001", 1)], 3);
    let s = lines(vec![vec![gb("SSS00001", 1)], vec![gb("QQQ00001", 1)]])
        .in_database(DbSequence::of_unrestricted(2));
    let q = sequence(vec![gb("QQQ00001", 1)], 4);
    let fillers: Vec<ParsedSubject> = (0..LOADER_IDS as u32)
        .map(|i| sequence(vec![gb(&format!("FF{:06}", i), 1)], 10 + i))
        .collect();
    for (fill, keeps, want) in [
        (false, None, Some(HitLoad::Loaded)),
        (false, Some(false), Some(HitLoad::Loaded)),
        (true, None, None),
        (true, Some(false), Some(shown_at(2, ShownBy::Holder, 1))),
    ] {
        let mut record = ScopeRecord::default();
        record.set_keeps_scope(keeps);
        let shared: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(record));
        shared.write().unwrap().note_with(0, [&u], &[], None);
        if fill {
            shared
                .write()
                .unwrap()
                .note_with(0, fillers.iter(), &[], None);
        }
        shared.write().unwrap().note_with(1, [&s], &[], None);
        let mut walk = ScopeWalk::new(LoadsBefore::new(&shared, Some(2), false), Some(false));
        walk.enter(Some(2));
        let answer = walk.read(&q);
        match want {
            Some(want) => assert_eq!(answer, want, "{fill} {keeps:?}"),
            // Neither Q's own blob nor S's surely: the lifetime decides.
            None => assert!(
                matches!(answer, HitLoad::Shown(shown) if shown.by() == ShownBy::Order),
                "{fill} {keeps:?} {answer:?}"
            ),
        }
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
    assert_eq!(walk.load(&dual), shown_at(2, ShownBy::Holder, 0));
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
    assert_eq!(walk.load(&held), shown_at(0, ShownBy::Holder, 0));
    // A read of the id (psiblast's PSSM) is the lookup's: it takes the letters that the lookup
    // gives and loads what the lookup loads, no held read (`ScopeWalk::read`, merge of line DBID
    // hr-3 into hr-2a).
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.read(&held), HitLoad::Loaded);
    assert!(walk.take_held().is_empty());
    for (build, load) in [
        (GivenBuild::Throws(150), HitLoad::Throws),
        (GivenBuild::Null(150), HitLoad::Loaded),
    ] {
        let own = subject(build);
        assert!(!own.lookup_gives_holder(holder));
        let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
        assert_eq!(walk.load(&own), load, "{build:?}");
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
    assert_eq!(null.thrown_length(7, None), 0);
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
    walk.enter(Some(0));
    assert_eq!(walk.load(&subject), HitLoad::Loaded);
    let as_loaded = lines(b_lines.clone()).in_database(b);
    let walk_after = || {
        let before = recorded(0, &[&as_loaded], Some(1), false);
        let mut walk = ScopeWalk::new(before, Some(false));
        walk.enter(Some(1));
        walk
    };
    let itself = shown_at(1, ShownBy::Holder, 0);
    assert_eq!(walk_after().load(&subject), itself);
    assert_eq!(walk_after().bulk([(7, &subject)])[&7], itself);
    // The batch's prefetch answer is kept and written.
    let mut loads = HitLoads::default();
    loads.note_prefetched(Some(1), 7, itself);
    loads.note_batch_answer((Some(1), 7, &subject), &Default::default());
    assert_eq!(loads.written.get(&7), Some(&Some((b, 0))));
    let record = ParsedSubject::shown_by(&subject, 0, &subject).unwrap();
    assert!(!record.empty_handle());
    // Another sequence that is no empty handle (LOSAT's refusal of the lookup) stays `Placed`.
    let refused = resolved(GivenBuild::Unread);
    assert_eq!(walk_after().load(&refused), HitLoad::Placed);
    // An order that LOSAT does not know names no sequence.
    assert_eq!(
        ScopeWalk::answer(&subject, Some(Resolved::Blob(b, ShownBy::Order, 0))),
        HitLoad::Shown(ShownInstead::new(None, ShownBy::Order, 0))
    );
    // The row of an anchored section: B's own, by the line of the load; another sequence's stays
    // a held row, and one that LOSAT does not name none (outfmt 1 to 4).
    let of_shown = |load: HitLoad| match load {
        HitLoad::Shown(shown) => {
            AnchoredRow::of_shown(shown, &subject).expect("a load whose Bioseq holds the id")
        }
        load => panic!("{load:?}"),
    };
    assert_eq!(
        of_shown(shown_at(1, ShownBy::Holder, 1)),
        AnchoredRow::Own {
            sequence: Some(b),
            line: 1,
            target: 1,
        }
    );
    assert_eq!(
        of_shown(shown_at(0, ShownBy::Holder, 1)),
        AnchoredRow::Shown(Some((c, 1)))
    );
    assert_eq!(of_shown(shown_named(1)), AnchoredRow::Shown(None));
}

// Line DBID item pdbblank: the description table's second lookup (`ScopeWalk::display`) of a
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
    assert!(subject.display_keys().is_some());
    let mut walk = ScopeWalk::new(recorded(0, &[&own()], Some(1), false), Some(false));
    walk.enter(Some(1));
    assert_eq!(walk.load(&subject), shown_at(1, ShownBy::Holder, 0));
    assert_eq!(walk.display(&subject), None);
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
// subject's own line index; two batches whose scopes reset give the same line, so the written
// holder stays (`HitLoads::note_shown`).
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
    assert_eq!(walk.load(&record), HitLoad::Loaded);
    assert_eq!(walk.load(&held), shown_at(0, ShownBy::Holder, 1));
    // A read after them is the lookup's (`ScopeWalk::read`): `m_Ids` gives the same blob.
    assert_eq!(walk.read(&held), HitLoad::Loaded);
    assert!(walk.take_held().is_empty());
    // The lookup's load in one batch, then `m_Ids`'s in the next one (a new scope).
    let mut walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    walk.enter(Some(0));
    assert_eq!(walk.load(&held), shown_at(0, ShownBy::Holder, 1));
    walk.enter(Some(1));
    assert_eq!(walk.load(&held), shown_at(0, ShownBy::Holder, 1));
    // `gb|AAA00001|` of a holder whose second line holds `gb|AAA00001.1|` (row
    // `db.id.blastn.stream.q25.found.6`): no line holds the id's own handle, and both loads build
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
    walk.enter(Some(0));
    assert_eq!(walk.load(&unversioned), shown_at(0, ShownBy::Holder, 1));
    walk.enter(Some(1));
    assert_eq!(walk.load(&unversioned), shown_at(0, ShownBy::Holder, 1));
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
            assert_eq!(walk.load(subject), HitLoad::Loaded);
        }
        walk.load(&bare)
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
    assert_eq!(walk.load(&h7), HitLoad::Loaded);
    assert_eq!(walk.load(&v3), shown_at(7, ShownBy::Holder, 0));
    assert_eq!(walk.load(&bare), shown_at(7, ShownBy::Weak, 0));
    // The record's `gb|AAA00001.1|` before the walk's `gb|AAA00001.2|`, the other way round, and
    // three in the record, which LOSAT holds as a set.
    for (record, own, best) in [
        (vec![&v1], Some(&v2), 2),
        (vec![&v2], Some(&v1), 2),
        (vec![&v1, &v3, &v2], None, 3),
    ] {
        let mut walk = ScopeWalk::new(recorded(0, &record, Some(1), false), Some(true));
        if let Some(own) = own {
            assert_eq!(walk.load(own), HitLoad::Loaded);
        }
        assert_eq!(walk.load(&bare), shown_at(best, ShownBy::Weak, 0));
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

// Line DBID ord-hold (`R/ad43/ordh`, family h3): S2 (`gb|AB000002.1|`) and S3 (`gb|AB000003.1|`)
// both hold X (`gb|AB000001.1|`) on a second line. Batch 0's prefetch loads them in
// `CSeq_id_Handle`'s order (packed numbers 2, then 3), so S3's blob registers X last, and batch 1's
// load of X gives S3. A note of batch 0's loads as a set does not know that (`ShownBy::Order`);
// with the order of the batch's walk (`WalkOrder`), the record does. A walk of another batch
// tells nothing.
#[test]
fn the_walk_of_a_batch_tells_its_note_which_sequence_registered_a_handle_last() {
    let s2 = lines(vec![vec![gb("AB000002", 1)], vec![gb("AB000001", 1)]])
        .in_database(DbSequence::of_unrestricted(2));
    let s3 = lines(vec![vec![gb("AB000003", 1)], vec![gb("AB000001", 1)]])
        .in_database(DbSequence::of_unrestricted(3));
    let x = sequence(vec![gb("AB000001", 1)], 1);
    for (walked, noted) in [(None, 0), (Some(0), 0), (Some(5), 0)] {
        let record: SharedRecord =
            std::sync::Arc::new(std::sync::RwLock::new(ScopeRecord::default()));
        record.write().unwrap().set_keeps_scope(Some(false));
        let mut walk = ScopeWalk::new(LoadsBefore::new(&record, walked, false), Some(false));
        walk.enter(walked);
        walk.bulk([(2, &s2), (3, &s3)]);
        let order = walked.and_then(|_| walk.into_ids());
        record
            .write()
            .unwrap()
            .note_with(noted, [&s2, &s3], &[], order);
        let mut next = ScopeWalk::new(LoadsBefore::new(&record, Some(1), false), Some(false));
        next.enter(Some(1));
        match (walked, next.load(&x)) {
            (Some(0), answer) => assert_eq!(answer, shown_at(3, ShownBy::Holder, 1)),
            (_, HitLoad::Shown(shown)) => assert_eq!(shown.by(), ShownBy::Order, "{walked:?}"),
            (_, other) => panic!("X gives {other:?} after the walk of {walked:?}"),
        }
    }
}

// Review 2 of line DBID hr2b, M-2 (finding A, line DBID hr3c): B, whose Seq-align id is H, then A,
// whose lines hold A's id and H, are loaded by the reports of one batch, one by one: A's blob
// registers H last, so `m_Ids` gives A for H in the next batch. The run's record notes the batch's
// loads without their order; the batch's walk knows it (`WalkOrder`), and the record takes its
// last registrant of H. Without the walk, LOSAT does not know it. This guards the API that
// TBLASTX's note now uses after its walk (`note_with` with the walk's `WalkOrder`; dev's TBLASTX
// noted before its walk and passed none), and passes on dev as well: what fails there is TBLASTX's
// order of note and walk, which only a run shows (rows `db.hr1.tx.fa.*`), and the next test's
// eviction rule.
#[test]
fn a_batch_s_two_registrants_of_a_handle_take_its_walk_s_order() {
    let seq = DbSequence::of_unrestricted;
    let a = lines(vec![vec![gb("AAA00001", 1)], vec![gb("HHH00001", 1)]]).in_database(seq(0));
    let b = sequence(vec![gb("HHH00001", 1)], 1);
    for walked in [true, false] {
        let mut record = ScopeRecord::default();
        record.set_keeps_scope(Some(false));
        let shared: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(record));
        let mut walk = ScopeWalk::new(LoadsBefore::new(&shared, Some(0), false), Some(false));
        walk.enter(Some(0));
        assert_eq!(walk.load(&b), HitLoad::Loaded);
        assert_eq!(walk.load(&a), HitLoad::Loaded);
        let order = if walked { walk.into_ids() } else { None };
        shared.write().unwrap().note_with(0, [&a, &b], &[], order);
        let mut later = ScopeWalk::new(LoadsBefore::new(&shared, Some(1), false), Some(false));
        later.enter(Some(1));
        let HitLoad::Shown(answer) = later.load(&b) else {
            panic!("H is A's or B's in the record");
        };
        match walked {
            true => {
                assert_eq!(answer.holder(), Some(seq(0)));
                assert_eq!(answer.by(), ShownBy::Holder);
            }
            false => assert_eq!(answer.by(), ShownBy::Order),
        }
    }
}

// Line DBID hr3c (merge of ord-hold): `m_Ids` gives the walk's last registrant of a handle at the
// next batch's lookup only while it still holds the handle among its 1,000 most recently used
// (bdbloader.cpp:186). Two sequences of batch 0 register H, S3 last (then S3's second handle),
// then other handles are used: with 1,000 handles used after H's last use the walk no longer holds
// H, so its order tells the note nothing of H; with 999, it does. A handle that the walk's loads of
// this batch did not use tells nothing either.
#[test]
fn a_walk_tells_the_last_registrant_of_a_handle_only_while_its_m_ids_hold_it() {
    let seq = DbSequence::of_unrestricted;
    let direct_last = |ids: &LoaderIds, start: u64, handle: HandleKey| -> Option<DbSequence> {
        let entry = ids.entries.get(&handle)?;
        if entry.lo <= start {
            return None;
        }
        match ids.held(handle) {
            Held::Present(registrant) if registrant.sure => Some(registrant.sequence),
            _ => None,
        }
    };
    for (others, told) in [(998u128, true), (999, false)] {
        let mut ids = LoaderIds::default();
        ids.register([7], seq(4));
        let start = ids.clock;
        ids.register([1, 2], seq(2));
        ids.register([1, 3], seq(3));
        ids.register(100..100 + others, seq(5));
        // The walk's `m_Ids` that the note keeps (`WalkIds`, `LoaderIds::into_present_after`)
        // tells the same of every handle while keeping at most `LOADER_IDS` entries.
        let order = WalkIds {
            batch: Some(0),
            last: ids.clone().into_present_after(start),
            answers: Default::default(),
            walk: None,
        };
        assert!(order.last.len() <= LOADER_IDS);
        assert_eq!(order.last(0, 1), told.then_some(seq(3)), "{others}");
        assert_eq!(order.last(1, 1), None);
        assert_eq!(order.last(0, 7), None);
        for handle in (1..4).chain(100..100 + others).chain([7]) {
            assert_eq!(
                order.last(0, handle),
                direct_last(&ids, start, handle),
                "{handle}"
            );
        }
    }
}

// Line RG-X item BP-MANYQ-MEM (review R14b, H1): the record takes a block call's walk as it is, so
// that a walk after it answers as the one walk of both calls' reports. Sequence 0 (X.3 and X) and
// sequence 1 (Y and X) hold sequence 2's id X. In the first batch X is looked up first and gives
// sequence 0, so the scope answers sequence 0's own load by X.3, which loads no blob by that id:
// that blob is new in the second batch and registers X for sequence 0 again.
#[test]
fn a_walk_after_a_block_walk_answers_as_one_walk_of_both() {
    let of = DbSequence::of_unrestricted;
    let ids: [Vec<HandleKey>; 2] = [vec![1, 2], vec![2]];
    for keeps_scope in [false, true] {
        let load = |walk: &mut ScopeWalk, batch: usize, blob: HandleKey| {
            walk.enter(Some(batch));
            let id = (0, blob);
            let new = !walk.loaded_before(id);
            if new {
                walk.ids.register(ids[0].iter().copied(), of(0));
                walk.blob_ids.insert(id);
            }
            walk.scope.cache.insert(
                blob,
                CachedAnswer::new(Resolved::Blob(of(0), ShownBy::Holder, 0)),
            );
            new
        };
        let record: SharedRecord = Default::default();
        record.write().unwrap().set_keeps_scope(Some(keeps_scope));
        let mut one = ScopeWalk::new(LoadsBefore::none(), Some(keeps_scope));
        for (batch, blob) in [(0, 2), (1, 1), (2, 1)] {
            let before = LoadsBefore::new(&record, Some(batch), false);
            let mut block = ScopeWalk::new(before, Some(keeps_scope));
            let new = load(&mut one, batch, blob);
            assert_eq!(load(&mut block, batch, blob), new, "batch {batch}");
            for walk in [&mut one, &mut block] {
                walk.ids.register(ids[1].iter().copied(), of(1));
            }
            for handle in [1, 2] {
                assert_eq!(block.cached(handle), one.cached(handle), "{batch} {handle}");
                assert_eq!(block.ids.held(handle), one.ids.held(handle));
            }
            record.write().unwrap().take_walk(WalkIds::whole(block));
        }
    }
}

// Line RG-X item BP-MANYQ-MEM: a prefetch that failed in the block before may have loaded S2's blob,
// whose lines then registered X (`gb|AB000001.1|`). The next load of S2 registers X or not, for the
// note of a stop's copy of the record (`common::database::TaxdbRun::loads_at_stop`) as for the next
// block's walk.
#[test]
fn a_blob_that_a_failed_prefetch_may_have_loaded_stays_one_in_a_note_after_the_walk() {
    let s2 = lines(vec![vec![gb("AB000002", 1)], vec![gb("AB000001", 1)]])
        .in_database(DbSequence::of_unrestricted(2));
    let x = sequence(vec![gb("AB000001", 1)], 1).id_handle().unwrap();
    for failed in [true, false] {
        let record: SharedRecord = Default::default();
        record.write().unwrap().set_keeps_scope(Some(false));
        let mut block = ScopeWalk::new(LoadsBefore::new(&record, Some(0), false), Some(false));
        block.enter(Some(0));
        if failed {
            block.failed_prefetch([(0, &s2)]);
        }
        record.write().unwrap().take_walk(WalkIds::whole(block));
        let mut next = ScopeWalk::new(LoadsBefore::new(&record, Some(1), false), Some(false));
        next.enter(Some(1));
        next.load(&s2);
        let mut copy = record.read().unwrap().clone();
        copy.note_with(1, [&s2], &[], None);
        for held in [next.ids.held(x), copy.ids.held(x)] {
            assert_eq!(matches!(held, Held::Maybe(_)), failed, "{held:?}");
            assert_eq!(matches!(held, Held::Present(_)), !failed, "{held:?}");
        }
    }
}

// Line RG-X item BP-MANYQ-MEM: a block without hits of parsed Seq-ids walks as a run that
// reads no subject (`FormatThrow::Unread`), which does not tell that outfmt 5 keeps the run's scope:
// the block after it still finds the scope of the block before it.
#[test]
fn a_block_without_hits_keeps_the_runs_scope() {
    let s2 = sequence(vec![gb("AB000002", 1)], 2);
    let handle = s2.id_handle().unwrap();
    let record: SharedRecord = Default::default();
    record.write().unwrap().set_keeps_scope(Some(true));
    for (batch, keeps_scope) in [(0, true), (1, false), (2, true)] {
        let before = LoadsBefore::new(&record, Some(batch), false);
        let mut block = ScopeWalk::new(before, Some(keeps_scope));
        block.enter(Some(batch));
        if batch == 0 {
            block.load(&s2);
        }
        if keeps_scope {
            assert!(block.cached(handle).is_some(), "batch {batch}");
        }
        record.write().unwrap().take_walk(WalkIds::whole(block));
    }
}

// Line DBID ord-hold (D-7 of ad-DBID-45, family h3 with the prefetch off): batch 0's reports load
// S2, then S3 one by one, each blob registering X (`gb|AB000001.1|`) on its second line, so S3
// registers it last and batch 1's load of X gives S3. The walk of the reports' loads tells the
// batch's note that order (`HitLoads::of_noted`); a run whose formats refuse a throw loads one by one
// in an order that LOSAT does not know (`HitLoads::unordered`), so its walk tells none.
#[test]
fn the_walk_of_a_batch_whose_reports_load_one_by_one_tells_its_note_their_order() {
    let s2 = lines(vec![vec![gb("AB000002", 1)], vec![gb("AB000001", 1)]])
        .in_database(DbSequence::of_unrestricted(2));
    let s3 = lines(vec![vec![gb("AB000003", 1)], vec![gb("AB000001", 1)]])
        .in_database(DbSequence::of_unrestricted(3));
    let x = sequence(vec![gb("AB000001", 1)], 1);
    let parsed = |key: usize| match key {
        2 => Some(&s2),
        3 => Some(&s3),
        _ => None,
    };
    let read = ReportRead {
        one_by_one: true,
        batch: Some(0),
        prefetch_fails: false,
    };
    for (run, sure) in [
        (
            FormatThrow::Writes(RunThrow::every_row(AfterThrow::WritesRow)),
            true,
        ),
        (FormatThrow::Refused(ThrowRefusal::Format), false),
    ] {
        let record: SharedRecord =
            std::sync::Arc::new(std::sync::RwLock::new(ScopeRecord::default()));
        record.write().unwrap().set_keeps_scope(Some(false));
        let (_, walk) = HitLoads::of_noted(
            LoadsBefore::new(&record, Some(0), false),
            run,
            [(read, vec![Some(2)]), (read, vec![Some(3)])],
            parsed,
            |_, _| 0,
            (&CallReads::default(), NO_HOLDER_LINES),
        );
        assert_eq!(walk.is_some(), sure, "{run:?}");
        record.write().unwrap().note_with(0, [&s2, &s3], &[], walk);
        let mut next = ScopeWalk::new(LoadsBefore::new(&record, Some(1), false), Some(false));
        next.enter(Some(1));
        match (sure, next.load(&x)) {
            (true, answer) => assert_eq!(answer, shown_at(3, ShownBy::Holder, 1)),
            (false, HitLoad::Shown(shown)) => assert_eq!(shown.by(), ShownBy::Order),
            (false, other) => panic!("X gives {other:?} after an unordered walk"),
        }
    }
}

// Step 0 of line RG item X7-2a-2 (DESIGN §6 of x72): a subject whose Seq-align id the batch's
// scope finds as a query (`CallReads::found`) is loaded by no report of the walk, one by one or
// by the batch's prefetch: NCBI's scope gives the query's Bioseq before its data loader is asked,
// so no blob is loaded, no id is registered in the loader's `m_Ids` (`WalkIds`), and no load of
// another subject is answered with it (no holder); its answer is `HitLoad::Loaded`. S2 registers
// X (`gb|AB000001.1|`) on its second line where it is loaded, so that S3, whose own Seq-align
// id is X, is then given S2.
fn for_each_found_walk_case(
    found_key: (usize, usize),
    mut reads_for: impl FnMut(bool) -> Vec<(ReportRead, Vec<Option<usize>>)>,
    mut check: impl FnMut(bool, bool, &str, HitLoads, Option<WalkIds>),
) {
    let s2 = lines(vec![vec![gb("AB000002", 1)], vec![gb("AB000001", 1)]])
        .in_database(DbSequence::of_unrestricted(2));
    let s3 = sequence(vec![gb("AB000001", 1)], 3);
    let parsed = |key: usize| match key {
        2 => Some(&s2),
        3 => Some(&s3),
        _ => None,
    };
    let run = FormatThrow::Writes(RunThrow::every_row(AfterThrow::WritesRow));
    for one_by_one in [true, false] {
        let reads = reads_for(one_by_one);
        for found in [false, true] {
            let call = CallReads {
                found: if found {
                    [found_key].into_iter().collect()
                } else {
                    Default::default()
                },
                ..CallReads::default()
            };
            let record: SharedRecord =
                std::sync::Arc::new(std::sync::RwLock::new(ScopeRecord::default()));
            record.write().unwrap().set_keeps_scope(Some(false));
            let (loads, walk) = HitLoads::of_noted(
                LoadsBefore::new(&record, Some(0), false),
                run,
                reads.clone(),
                parsed,
                |_, _| 0,
                (&call, NO_HOLDER_LINES),
            );
            let case = format!("one by one {one_by_one}, found {found}");
            check(one_by_one, found, &case, loads, walk);
        }
    }
}

#[test]
fn a_subject_that_the_batch_scope_finds_as_a_query_loads_nothing_in_the_walk() {
    for_each_found_walk_case(
        (0, 2),
        |one_by_one| {
            let read = ReportRead {
                one_by_one,
                batch: Some(0),
                prefetch_fails: false,
            };
            vec![(read, vec![Some(2)]), (read, vec![Some(3)])]
        },
        |_one_by_one, found, case, loads, walk| {
            assert_eq!(loads.load(2), HitLoad::Loaded, "{case}");
            // The found key, by its report (the record of the batch's loads leaves it out).
            assert_eq!(loads.found(0, 2), found, "{case}");
            assert_eq!(loads.found_in(0..2, 2), found, "{case}");
            assert!(!loads.found_in(1..2, 2), "{case}");
            assert!(!loads.found_in(0..0, 2), "{case}");
            assert!(!loads.found_in(0..2, 3), "{case}");
            // The rows of the found key are the found query's, which look no taxid up (review 1
            // of line RG item X7-2a-2, B1); S3 is loaded for its own.
            assert_eq!(loads.loaded(2), !found, "{case}");
            assert_eq!(loads.loaded_in(0..1, 2), !found, "{case}");
            assert_eq!(loads.loaded_in(0..2, 2), !found, "{case}");
            assert!(loads.loaded(3) && loads.loaded_in(1..2, 3), "{case}");
            let walk = walk.expect("an ordered walk");
            // The ids that S2's blob registers and `m_Ids` still holds after the walk (`last`).
            let s2_registers = walk
                .last
                .values()
                .any(|entry| entry.registrant.sequence == DbSequence::of_unrestricted(2));
            if found {
                // No blob of S2: none of its ids registered, no prefetch answer, S3 is itself.
                assert!(!s2_registers, "{case}");
                assert_eq!(loads.prefetched((Some(0), 2)), None, "{case}");
                assert_eq!(loads.prefetched((Some(0), 3)), None, "{case}");
                assert_eq!(loads.load(3), HitLoad::Loaded, "{case}");
            } else {
                // S2's blob is loaded (by the batch's prefetch, or by its report one by one) and
                // registers its ids.
                assert!(s2_registers, "{case}");
                // The record keeps only the answers that are another sequence (RG-D pf-batch):
                // the prefetch's answers for S2 and S3 (a bulk resolves every Seq-align id before
                // its loads) are the subjects themselves, so it has none for either.
                assert_eq!(loads.prefetched((Some(0), 2)), None, "{case}");
                assert_eq!(loads.prefetched((Some(0), 3)), None, "{case}");
            }
        },
    );
}

// Line PAUD PRE-FOUNDIN: the found subjects by key (`FoundSubjects`) give `found`, `found_in` and
// `loaded_in` the answers of the scan of the reports that they replace (a test of the pair per
// report of the range), for generated sets (empty, one pair, many reports of one key, random)
// and every range of the reports around them (empty ones and a start past the end too; the
// start inclusive, the end exclusive), keys absent too, and after `renamed`, which can give
// two keys one name and drop others.
#[test]
fn found_subjects_by_key_answer_as_the_scan_of_the_reports() {
    type Found = std::collections::HashSet<(usize, usize)>;
    let scan_found = |found: &Found, report: usize, key: usize| {
        !found.is_empty() && found.contains(&(report, key))
    };
    let scan_in = |found: &Found, mut reports: std::ops::Range<usize>, key: usize| {
        !found.is_empty() && reports.any(|report| found.contains(&(report, key)))
    };
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = move |bound: usize| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((state >> 33) as usize) % bound
    };
    let mut sets: Vec<Found> = vec![
        Found::new(),
        Found::from([(0, 0)]),
        Found::from([(11, 5)]),
        (0..12).map(|report| (report, 2)).collect(),
        (0..12).step_by(3).map(|report| (report, 4)).collect(),
    ];
    for _ in 0..60 {
        let pairs = 1 + next(40);
        sets.push((0..pairs).map(|_| (next(12), next(7))).collect());
    }
    let check = |found: &Found, loads: &HitLoads, case: &str| {
        for key in 0..9 {
            assert!(loads.loaded(key), "{case} key {key}");
            for report in 0..14 {
                assert_eq!(
                    loads.found(report, key),
                    scan_found(found, report, key),
                    "{case} report {report} key {key}"
                );
            }
            for start in 0..14 {
                for end in 0..14 {
                    let old = scan_in(found, start..end, key);
                    assert_eq!(
                        loads.found_in(start..end, key),
                        old,
                        "{case} {start}..{end} key {key}"
                    );
                    assert_eq!(
                        loads.loaded_in(start..end, key),
                        !old,
                        "{case} {start}..{end} key {key}"
                    );
                }
            }
        }
    };
    for (index, found) in sets.iter().enumerate() {
        let pairs: Vec<(usize, usize)> = found.iter().copied().collect();
        check(
            found,
            &HitLoads::default().finding(&pairs),
            &format!("set {index}"),
        );
        // Given twice, in two parts: each pair kept once.
        let (first, second) = pairs.split_at(pairs.len() / 2);
        let loads = HitLoads::default()
            .finding(&pairs)
            .finding(second)
            .finding(first);
        check(found, &loads, &format!("set {index} twice"));
        // Renamed: keys 0 and 1 named 1, key 3 dropped, the others kept.
        let rename = |key: usize| match key {
            0 | 1 => Some(1),
            3 => None,
            key => Some(key),
        };
        let renamed: Found = found
            .iter()
            .filter_map(|&(report, old)| Some((report, rename(old)?)))
            .collect();
        let loads = HitLoads::default().finding(&pairs).renamed(rename);
        check(&renamed, &loads, &format!("set {index} renamed"));
    }
}

// Line RG item X7-2a-2, step 0 (rows `db.hr2.bp.gmi3.b1.*`): batch 0 loads S2, whose second line
// registers X in the loader's `m_Ids`; batch 1's scope finds S3 (Seq-align id X) as a query, batch
// 2's does not. The found batch loads nothing of S3 and notes nothing for it (one by one and in its
// prefetch: before, its prefetch counted S3 as read there, so that batch 2's holder was taken for
// S3's own), so batch 2's load is S3's first: `m_Ids` gives S2, whose record the writers write for
// S3, as where batch 1 does not find it.
#[test]
fn a_subject_found_in_one_batch_gets_the_holder_that_a_later_batch_loads() {
    for_each_found_walk_case(
        (1, 3),
        |one_by_one| {
            // Batch 0 loads S2 one by one (its lines registered); batches 1 and 2 by `one_by_one`.
            let read = |batch: usize| ReportRead {
                one_by_one: one_by_one || batch == 0,
                batch: Some(batch),
                prefetch_fails: false,
            };
            vec![
                (read(0), vec![Some(2)]),
                (read(1), vec![Some(3)]),
                (read(2), vec![Some(3)]),
            ]
        },
        |_one_by_one, found, case, loads, _| {
            assert!(matches!(loads.load(3), HitLoad::Shown(_)), "{case}");
            assert_eq!(
                loads.written_holder(3).map(|(holder, _)| holder),
                Some(DbSequence::of_unrestricted(2)),
                "{case}"
            );
            // Batch 2 loads S3 (S2's record), so S3 is loaded; the rows of the batch that finds
            // it are the found query's, which look no taxid up (review 1 of line RG item
            // X7-2a-2, B1).
            assert!(loads.loaded(3), "{case}");
            assert_eq!(loads.loaded_in(1..2, 3), !found, "{case}");
            assert!(loads.loaded_in(2..3, 3), "{case}");
            assert_eq!(loads.loaded_in(0..3, 3), !found, "{case}");
        },
    );
}

// Review 1 of line RG item X7-2a-2, B1: a subject that the scope of every report that shows it
// finds as a query, and that nothing else loads, is not loaded (`HitLoads::loaded`): its rows are
// the found query's, whose Bioseq has no taxid, so none looks a taxid up (NCBI's tabular.cpp:605-606,
// 671-672). Also where a report that the run does not reach (after a `Hit` that threw) shows it,
// and in a run whose formats refuse a throw (`HitLoads::unordered`); a report of another batch
// that loads it makes it loaded, for the rows of that batch alone (`HitLoads::loaded_in`).
#[test]
fn a_subject_found_in_every_report_that_loads_it_is_not_loaded_for_its_rows() {
    let throws = Some(FoundInstead::Failed(LookupFailure::ncbi(
        crate::seqdb::tax_files::NO_ACCESSION_INFO,
    )));
    let s1 = sequence(vec![gb("AB000001", 1)], 1).found_instead(throws);
    let s2 = sequence(vec![gb("AB000002", 1)], 2);
    let s3 = sequence(vec![gb("AB000003", 1)], 3);
    let parsed = |key: usize| match key {
        1 => Some(&s1),
        2 => Some(&s2),
        3 => Some(&s3),
        _ => None,
    };
    let one_by_one = |batch: usize| ReportRead {
        one_by_one: true,
        batch: Some(batch),
        prefetch_fails: false,
    };
    let found = |pairs: &[(usize, usize)]| CallReads {
        found: pairs.iter().copied().collect(),
        ..CallReads::default()
    };
    // Report 0 ends at S1's throw, so S2 after it is not reached there; report 1's scope finds
    // S2: nothing loads it, and its answer is the found query's.
    let loads = HitLoads::of_call(
        LoadsBefore::none(),
        FormatThrow::Writes(RunThrow::every_row(AfterThrow::EndsReport)),
        [
            (one_by_one(0), vec![Some(1), Some(2)]),
            (one_by_one(1), vec![Some(2), Some(3)]),
        ],
        parsed,
        |_, _| 0,
        (&found(&[(1, 2)]), NO_HOLDER_LINES),
    );
    assert_eq!(loads.load(1), HitLoad::Throws);
    assert_eq!(loads.load(2), HitLoad::Loaded);
    assert!(!loads.loaded(2) && !loads.loaded_in(1..2, 2));
    assert!(loads.loaded(3) && loads.loaded_in(1..2, 3));
    // Formats that read in different scopes (`ThrowRefusal::Scopes`): a found subject is loaded by
    // those whose scope does not hold the query, in the prefetch or one by one, so another sequence
    // with its id (S4) may answer there; one whose lookup throws ends some of them. Not where
    // nothing answers for it (S3), nor where no query hides it, nor in formats of one scope, which
    // all find the query.
    let s4 = sequence(vec![gb("AB000002", 1)], 4);
    let parsed = |key: usize| match key {
        4 => Some(&s4),
        _ => parsed(key),
    };
    let every: &[(usize, usize)] = &[(0, 1), (0, 2), (0, 3)];
    for (why, one_by_one, pairs, apart) in [
        (ThrowRefusal::Scopes, true, every, [true, true, false]),
        (ThrowRefusal::Scopes, false, every, [true, true, false]),
        (ThrowRefusal::Mixed, true, every, [false; 3]),
        (ThrowRefusal::Mixed, false, every, [false; 3]),
        (ThrowRefusal::FormatBeside, false, every, [false; 3]),
        (ThrowRefusal::Format, true, every, [false; 3]),
        (ThrowRefusal::Scopes, true, &[], [false; 3]),
        (ThrowRefusal::Mixed, true, &[], [false; 3]),
    ] {
        let read = ReportRead {
            one_by_one,
            batch: Some(0),
            prefetch_fails: false,
        };
        let loads = HitLoads::of_call(
            LoadsBefore::none(),
            FormatThrow::Refused(why),
            [(read, vec![Some(1), Some(2), Some(3), Some(4)])],
            parsed,
            |_, _| 0,
            (&found(pairs), NO_HOLDER_LINES),
        );
        let case = format!("{why:?} {one_by_one} {pairs:?}");
        let answers = [1, 2, 3].map(|key| loads.found_apart(0, key, parsed(key).unwrap()));
        assert_eq!(answers, apart, "{case}");
        // S2 and S4 share an id: each is another sequence for the other where both are loaded.
        let shown = why == ThrowRefusal::Scopes || (why == ThrowRefusal::Mixed && pairs.is_empty());
        assert_eq!(
            [2, 4].map(|key| matches!(loads.load(key), HitLoad::Shown(_))),
            [shown; 2],
            "{case}"
        );
    }
    // A run whose formats refuse a throw: every subject is loaded but one found in each report
    // that shows it; one that another report shows unfound is loaded, but not for the rows of
    // the report that finds it.
    for (pairs, loaded_2) in [(&[(0, 2), (1, 2)][..], false), (&[(1, 2)][..], true)] {
        let loads = HitLoads::of_call(
            LoadsBefore::none(),
            FormatThrow::Refused(ThrowRefusal::Format),
            [
                (one_by_one(0), vec![Some(2)]),
                (one_by_one(1), vec![Some(2), Some(3)]),
            ],
            parsed,
            |_, _| 0,
            (&found(pairs), NO_HOLDER_LINES),
        );
        let case = format!("{pairs:?}");
        assert_eq!(loads.loaded(2), loaded_2, "{case}");
        assert_eq!(loads.loaded_in(0..1, 2), loaded_2, "{case}");
        assert!(!loads.loaded_in(1..2, 2), "{case}");
        assert!(loads.loaded(3) && loads.loaded_in(1..2, 3), "{case}");
    }
}

// Line DBID hr2c3 (survey hr2cs, class C: `mb.snH.AP.6l`, `bp.zh.a.6l`): a row that reads the
// subject's length alone (`slen` by `sequence::GetLength`) loads no blob, so it finds the lookup's
// sequence (the subject's own, or the holder that the lookup gives) where the batch's scope holds
// no Bioseq for its id: also after a batch that loaded the holder or the subject itself (line DBID
// item pdbblank, probe f10: `pdb|1ABC|` is 150 long in a batch without the prefetch after a batch
// that loaded its own sequence of 170). In the batch of such a load LOSAT asks the load's answer.
#[test]
fn a_read_of_the_length_alone_finds_the_lookups_sequence_where_the_scope_holds_none() {
    let seq = DbSequence::of_unrestricted;
    let o = lines(vec![vec![gb("OOO00001", 1)]]).in_database(seq(0));
    // H holds S's Seq-align id on its second line; S's lookup gives S, T's gives O.
    let s = lines(vec![vec![gb("SSS00001", 1)]]).in_database(seq(1));
    let h = lines(vec![vec![gb("HHH00001", 1)], vec![gb("SSS00001", 1)]]).in_database(seq(2));
    let t_lines = lines(vec![vec![gb("OOO00001", 1)]]);
    let o_keys = t_lines.shown_keys(&o.set, seq(0));
    let t = t_lines.in_database(seq(3)).resolved(ScopeResolution {
        found: Some(FoundInstead::Sequence(seq(0))),
        gives: Some(seq(0)),
        gives_build: GivenBuild::Bioseq,
        gives_keys: Some(o_keys),
        ..Default::default()
    });
    let walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
    assert_eq!(walk.light(&h), Some(HitLoad::Loaded));
    assert_eq!(walk.light(&s), Some(HitLoad::Loaded));
    let light = walk.light(&t);
    assert!(
        matches!(light, Some(HitLoad::Shown(shown)) if shown.holder() == Some(seq(0))),
        "{light:?}"
    );
    let mut loaded = ScopeWalk::new(LoadsBefore::none(), Some(false));
    loaded.enter(Some(0));
    assert_eq!(loaded.load(&h), HitLoad::Loaded);
    loaded.load(&s);
    assert_eq!(loaded.light(&h), None);
    assert_eq!(loaded.light(&s), None);
    // T's id is not in the scope: the lookup's sequence, as before any load.
    assert_eq!(loaded.light(&t), light);
    // The next batch's scope holds nothing, whatever the loader's `m_Ids` holds for S's id.
    loaded.enter(Some(1));
    assert_eq!(loaded.light(&h), Some(HitLoad::Loaded));
    assert_eq!(loaded.light(&s), Some(HitLoad::Loaded));
    assert_eq!(loaded.light(&t), light);
    // A run that keeps one scope, and one whose scope's lifetime LOSAT does not know.
    for keeps_scope in [Some(true), None] {
        let mut kept = ScopeWalk::new(LoadsBefore::none(), keeps_scope);
        kept.enter(Some(0));
        assert_eq!(kept.load(&h), HitLoad::Loaded);
        kept.enter(Some(1));
        assert_eq!(kept.light(&h), None);
        assert_eq!(kept.light(&t), light);
    }
}

// Line DBID hr2c3 (row `db.id.join.blastn.light.slen.6`): a table that reads the subject's length
// alone joins copies of one record in a `Hit` (`joins_as_copy`); each copy's light read looks its
// own Seq-align id up, so the copy whose lookup gives the first finds that sequence, not itself.
#[test]
fn a_read_of_the_length_alone_answers_each_copy_of_a_hit_by_its_own_lookup() {
    let seq = DbSequence::of_unrestricted;
    let o = lines(vec![vec![gb("OOO00001", 1)]]).in_database(seq(0));
    // C is a copy of O (the same definition line): its lookup gives O.
    let c_lines = lines(vec![vec![gb("OOO00001", 1)]]);
    let o_keys = c_lines.shown_keys(&o.set, seq(0));
    let c = c_lines.in_database(seq(1)).resolved(ScopeResolution {
        found: Some(FoundInstead::Sequence(seq(0))),
        gives: Some(seq(0)),
        gives_build: GivenBuild::Bioseq,
        gives_keys: Some(o_keys),
        ..Default::default()
    });
    assert!(joins_as_copy(&o, &c));
    let parsed = [o, c];
    // `6 qseqid slen evalue`: the run ends at a throw, no row loads the subject's Bioseq.
    let slen = Some(RunThrow {
        bioseq_rows: super::super::tabular::SubjectFetch::Never,
        ..RunThrow::every_row(AfterThrow::EndsRun)
    });
    let loads = HitLoads::of(
        LoadsBefore::none(),
        slen,
        [(true, vec![Some(0), Some(1)])],
        |key: usize| parsed.get(key),
        |_, _| 0,
    );
    assert_eq!(loads.load(0), HitLoad::Loaded);
    let copy = loads.load(1);
    assert!(
        matches!(copy, HitLoad::Shown(shown) if shown.holder() == Some(seq(0))),
        "{copy:?}"
    );
}

/// The subjects of line DBID hr2w's probe (`R/ad49/hr2w/tmp/p1`): H (5) holds P's and X's ids on
/// its second and third lines, Y (6) holds X's on its second, P (1) and X (7), whose lookup gives H.
fn hr2w_subjects() -> [ParsedSubject; 4] {
    let seq = DbSequence::of_unrestricted;
    let h = lines(vec![
        vec![gb("HHH00001", 1)],
        vec![gb("PPP00001", 1)],
        vec![gb("XXX00001", 1)],
    ])
    .in_database(seq(5));
    let y = lines(vec![vec![gb("YYY00001", 1)], vec![gb("XXX00001", 1)]]).in_database(seq(6));
    let p = sequence(vec![gb("PPP00001", 1)], 1);
    let x_lines = lines(vec![vec![gb("XXX00001", 1)]]);
    let h_keys = x_lines.shown_keys(&h.set, seq(5));
    let x = x_lines
        .clone()
        .in_database(seq(7))
        .resolved(ScopeResolution {
            found: Some(FoundInstead::Sequence(seq(5))),
            gives: Some(seq(5)),
            gives_keys: Some(h_keys),
            gives_build: GivenBuild::Bioseq,
            ..Default::default()
        });
    [h, y, p, x]
}

// Line DBID hr2w (PR #1766's psiblast probe `R/ad49/hr2w/tmp/p1`, rows `db.hr2w.*`): H holds P's
// and X's ids on its second and third lines, Y holds X's on its second. Batch 0 loads H, batch 1 Y
// (X's handle -> Y). Batch 2 (the first round of a query) loads P, whose handle `m_Ids` holds for
// H: H's new blob by P's id registers its lines again, X's handle -> H; then X, whose lookup
// gives H: `m_Ids` gives H, the lookup's blob. Its note reads `m_Ids` before the batch (X -> Y);
// the walk read it at the load, so the note records X's load as H's, and the second round of the
// query (the same batch, whose scope answers X) gives H by its third line, as NCBI does.
#[test]
fn a_note_takes_the_walks_answer_where_a_load_before_it_in_the_batch_registered_the_handle() {
    let [h, y, p, x] = hr2w_subjects();
    let parsed = |key: usize| match key {
        1 => Some(&p),
        7 => Some(&x),
        _ => None,
    };
    let read = |batch: usize| ReportRead {
        one_by_one: true,
        batch: Some(batch),
        prefetch_fails: false,
    };
    let run = || FormatThrow::Writes(RunThrow::every_row(AfterThrow::WritesRow));
    let record: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(ScopeRecord::default()));
    record.write().unwrap().set_keeps_scope(Some(false));
    record.write().unwrap().note(0, [&h]);
    record.write().unwrap().note(1, [&y]);
    let (first, walk) = HitLoads::of_noted(
        LoadsBefore::new(&record, Some(2), false),
        run(),
        [(read(2), vec![Some(1)]), (read(2), vec![Some(7)])],
        parsed,
        |_, _| 0,
        (&CallReads::default(), NO_HOLDER_LINES),
    );
    assert_eq!(first.load(7), shown_at(5, ShownBy::Holder, 2));
    let walk = walk.expect("the walk of one batch");
    record
        .write()
        .unwrap()
        .note_with(2, [&p, &x], &first.held_loads(0..2), Some(walk));
    // The second round of the query: X's id in the batch's scope gives H by its third line.
    let mut second = ScopeWalk::new(LoadsBefore::new(&record, Some(2), false), Some(false));
    second.enter(Some(2));
    assert_eq!(second.load(&x), shown_at(5, ShownBy::Holder, 2));
}

// Line DBID hr2w2, S1 (psiblast probe `R/ad50/hr2w2/p1`): S1's display id is S2's Seq-align id
// (a duplicated id across volumes). The description table's second lookup of S1 by it
// (`ScopeWalk::display`) puts S1's Bioseq in the scope's cache for that id, and S2's load gets it,
// as NCBI's scope gives it; no held load noted that answer, so the batch's record took S2's own
// blob, and psiblast's second round wrote S2's record where NCBI writes S1's.
#[test]
fn a_load_that_a_display_lookup_answered_is_the_records_answer_too() {
    let s1 = sequence(vec![ParsedSeqId::Gi(9101), gb("NPX00001", 1)], 1);
    let s2 = sequence(vec![gb("NPX00001", 1)], 0);
    assert!(s1.display_keys().is_some());
    let record: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(ScopeRecord::default()));
    record.write().unwrap().set_keeps_scope(Some(false));
    let mut first = ScopeWalk::new(LoadsBefore::new(&record, Some(0), false), Some(false));
    first.enter(Some(0));
    assert_eq!(first.load(&s1), HitLoad::Loaded);
    assert_eq!(first.display(&s1), None);
    let answer = first.load(&s2);
    let HitLoad::Shown(shown) = answer else {
        panic!("S2 gives {answer:?}");
    };
    assert_eq!(
        (shown.holder(), shown.by()),
        (Some(DbSequence::of_unrestricted(1)), ShownBy::Holder)
    );
    let held = first.take_held();
    let held: Vec<&HeldLoad> = held.iter().collect();
    assert_eq!(held.len(), 1);
    record
        .write()
        .unwrap()
        .note_with(0, [&s1, &s2], &held, first.into_ids());
    // The second round of the query reads the batch's scope as the first left it.
    let mut second = ScopeWalk::new(LoadsBefore::new(&record, Some(0), false), Some(false));
    second.enter(Some(0));
    assert_eq!(second.load(&s1), HitLoad::Loaded);
    assert_eq!(second.display(&s1), None);
    assert_eq!(second.load(&s2), answer);
}

// Line DBID hr2w2, F3 (psiblast probe `R/ad52/hr2w2s4/f3p`, `-db "vb vz"`): S1's display id d is
// no round-1 subject's Seq-align id, and Z, loaded after S1's description in the same round, holds
// d on its loaded line too. Round 1's description of S1 by d answered S1 in the scope's cache; no
// load of the note read that entry, so the record held d only as Z's line registers it, and round
// 2's description of S1 (NCBI: the cache gives S1 again) refused with two holders of d.
#[test]
fn a_display_lookups_answer_that_no_load_read_is_the_records_answer_too() {
    let s1 = sequence(vec![ParsedSeqId::Gi(9101), gb("NPX00001", 1)], 1);
    let z = sequence(
        vec![ParsedSeqId::Gi(9102), gb("ZZZ00001", 1), gb("NPX00001", 1)],
        2,
    );
    assert!(s1.display_keys().is_some());
    assert_ne!(
        z.display_keys().map(|keys| keys.handle),
        s1.display_keys().map(|keys| keys.handle)
    );
    let record: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(ScopeRecord::default()));
    record.write().unwrap().set_keeps_scope(Some(false));
    let mut first = ScopeWalk::new(LoadsBefore::new(&record, Some(0), false), Some(false));
    first.enter(Some(0));
    assert_eq!(first.load(&s1), HitLoad::Loaded);
    assert_eq!(first.display(&s1), None);
    assert_eq!(first.load(&z), HitLoad::Loaded);
    assert_eq!(first.display(&z), None);
    let held = first.take_held();
    assert!(held.is_empty());
    record
        .write()
        .unwrap()
        .note_with(0, [&s1, &z], &[], first.into_ids());
    // Round 2 describes S1 again: the scope's cache gives d to S1.
    let mut second = ScopeWalk::new(LoadsBefore::new(&record, Some(0), false), Some(false));
    second.enter(Some(0));
    assert_eq!(second.load(&z), HitLoad::Loaded);
    assert_eq!(second.load(&s1), HitLoad::Loaded);
    assert_eq!(second.display(&s1), None);
}

// The same state in a run that keeps one scope (outfmt 5 of a library call): a later batch's
// description of S1 reads the run's scope, which keeps round 1's answer for d.
#[test]
fn a_display_lookups_answer_is_the_run_scopes_too() {
    let s1 = sequence(vec![ParsedSeqId::Gi(9101), gb("NPX00001", 1)], 1);
    let z = sequence(
        vec![ParsedSeqId::Gi(9102), gb("ZZZ00001", 1), gb("NPX00001", 1)],
        2,
    );
    let record: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(ScopeRecord::default()));
    record.write().unwrap().set_keeps_scope(Some(true));
    let mut first = ScopeWalk::new(LoadsBefore::new(&record, Some(0), false), Some(true));
    first.enter(Some(0));
    assert_eq!(first.load(&s1), HitLoad::Loaded);
    assert_eq!(first.display(&s1), None);
    assert_eq!(first.load(&z), HitLoad::Loaded);
    record
        .write()
        .unwrap()
        .note_with(0, [&s1, &z], &[], first.into_ids());
    let mut later = ScopeWalk::new(LoadsBefore::new(&record, Some(1), false), Some(true));
    later.enter(Some(1));
    assert_eq!(later.display(&s1), None);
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

// Line DBID hr2w2 (side note of session 1): a load that the scope answered without a new blob
// (`HeldLoad` without one) gives the line of the walk's answer, not that of the batch's last load
// (here P's holder H by its second line, a load of another sequence after S1's).
#[test]
fn a_load_that_the_scope_answered_keeps_the_line_of_its_answer() {
    let seq = DbSequence::of_unrestricted;
    let s1 = sequence(vec![ParsedSeqId::Gi(9101), gb("NPX00001", 1)], 1);
    let s2 = sequence(vec![gb("NPX00001", 1)], 0);
    let h = lines(vec![vec![gb("HHH00002", 1)], vec![gb("PPP00002", 1)]]).in_database(seq(5));
    let p = sequence(vec![gb("PPP00002", 1)], 6);
    let record: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(ScopeRecord::default()));
    record.write().unwrap().set_keeps_scope(Some(false));
    record.write().unwrap().note(0, [&h]);
    let walk = |record: &SharedRecord| {
        let mut walk = ScopeWalk::new(LoadsBefore::new(record, Some(1), false), Some(false));
        walk.enter(Some(1));
        let answers = (
            walk.load(&s1),
            walk.display(&s1),
            walk.load(&p),
            walk.load(&s2),
        );
        (walk, answers)
    };
    let (mut first, answers) = walk(&record);
    assert_eq!(answers.2, shown_at(5, ShownBy::Holder, 1));
    let held = first.take_held();
    let held: Vec<&HeldLoad> = held.iter().collect();
    record
        .write()
        .unwrap()
        .note_with(1, [&s1, &p, &s2], &held, first.into_ids());
    assert_eq!(walk(&record).1, answers);
}

// Line DBID hr2w2, S2 (ordered runs): A and B, whose loads' order LOSAT does not know, both hold
// X's id on their second lines, so `m_Ids` may hold X for either. S's load by X in the next batch
// reads `m_Ids` (the walk's answer is unknown); the record kept S's own blob as the batch scope's
// sure answer, and psiblast's second round wrote S where NCBI may give A or B. It refuses now.
#[test]
fn a_load_whose_answer_the_walk_does_not_know_is_unknown_in_the_record() {
    let seq = DbSequence::of_unrestricted;
    let a = lines(vec![vec![gb("AAA00001", 1)], vec![gb("XXX00001", 1)]]).in_database(seq(2));
    let b = lines(vec![vec![gb("BBB00001", 1)], vec![gb("XXX00001", 1)]]).in_database(seq(3));
    let s = sequence(vec![gb("XXX00001", 1)], 4);
    let record: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(ScopeRecord::default()));
    record.write().unwrap().set_keeps_scope(Some(false));
    record.write().unwrap().note(0, [&a, &b]);
    let mut first = ScopeWalk::new(LoadsBefore::new(&record, Some(1), false), Some(false));
    first.enter(Some(1));
    let answer = first.load(&s);
    let HitLoad::Shown(shown) = answer else {
        panic!("S gives {answer:?}");
    };
    assert_eq!(shown.by(), ShownBy::Order);
    let held = first.take_held();
    let held: Vec<&HeldLoad> = held.iter().collect();
    record
        .write()
        .unwrap()
        .note_with(1, [&s], &held, first.into_ids());
    let mut second = ScopeWalk::new(LoadsBefore::new(&record, Some(1), false), Some(false));
    second.enter(Some(1));
    match second.load(&s) {
        HitLoad::Shown(shown) => assert_eq!(shown.by(), ShownBy::Order),
        other => panic!("S gives {other:?} in the second round"),
    }
}

// Line DBID hr2w2, S2 (refused-format runs: a library call of mixed formats, two walks and no
// order): hr2w's state. The note without the walk's order took X's load as Y's (`m_Ids` before
// the batch) where P's load registers H's lines again, X's among them: LOSAT does not know which
// came first, so the second round refuses X where it wrote Y.
#[test]
fn a_note_without_an_order_keeps_a_handle_that_another_load_registers_unknown() {
    let [h, y, p, x] = hr2w_subjects();
    let parsed = |key: usize| match key {
        1 => Some(&p),
        7 => Some(&x),
        _ => None,
    };
    let read = |batch: usize| ReportRead {
        one_by_one: true,
        batch: Some(batch),
        prefetch_fails: false,
    };
    let record: SharedRecord = std::sync::Arc::new(std::sync::RwLock::new(ScopeRecord::default()));
    record.write().unwrap().set_keeps_scope(None);
    record.write().unwrap().note(0, [&h]);
    record.write().unwrap().note(1, [&y]);
    let (first, walk) = HitLoads::of_noted(
        LoadsBefore::new(&record, Some(2), false),
        FormatThrow::Refused(ThrowRefusal::Mixed),
        [(read(2), vec![Some(1)]), (read(2), vec![Some(7)])],
        parsed,
        |_, _| 0,
        (&CallReads::default(), NO_HOLDER_LINES),
    );
    assert!(walk.is_none());
    record
        .write()
        .unwrap()
        .note_with(2, [&p, &x], &first.held_loads(0..2), None);
    let mut second = ScopeWalk::new(LoadsBefore::new(&record, Some(2), false), None);
    second.enter(Some(2));
    match second.load(&x) {
        HitLoad::Shown(shown) => assert_eq!(shown.by(), ShownBy::Order),
        other => panic!("X gives {other:?} in the second round"),
    }
}

// Line DBID hr2w2 review, F2 (BLASTX and TBLASTX outfmt 5 notes without the walk's order): A's
// Seq-align id is on B's second line too. Batch 0 loads A, then B; outfmt 5 keeps one scope for
// the run, whose cache answers A's id with A, and a later batch's load of A by it gets A, as NCBI
// writes it. A note of the batch without the walk's order does not know that A's load came first
// (B's lines register A's handle), so the later batch refuses there; BLASTX's note takes the
// walk's order and held loads (`ReportedSubjects::note_loaded`), whose answer for A's id is A.
#[test]
fn a_blastx_note_with_the_walks_order_keeps_the_answer_that_a_note_without_it_does_not_know() {
    let a = sequence(vec![gb("AAA00001", 1)], 1);
    let b = lines(vec![vec![gb("BBB00001", 1)], vec![gb("AAA00001", 1)]])
        .in_database(DbSequence::of_unrestricted(2));
    let parsed = |key: usize| match key {
        1 => Some(&a),
        2 => Some(&b),
        _ => None,
    };
    let read = |batch: usize| ReportRead {
        one_by_one: true,
        batch: Some(batch),
        prefetch_fails: false,
    };
    let xml = || {
        FormatThrow::Writes(RunThrow {
            keeps_scope: true,
            ..RunThrow::every_row(AfterThrow::WritesHit)
        })
    };
    let later_load = |ordered: bool| {
        let record: SharedRecord =
            std::sync::Arc::new(std::sync::RwLock::new(ScopeRecord::default()));
        record.write().unwrap().set_keeps_scope(Some(true));
        let (first, walk) = HitLoads::of_noted(
            LoadsBefore::new(&record, Some(0), false),
            xml(),
            [(read(0), vec![Some(1), Some(2)])],
            parsed,
            |_, _| 0,
            (&CallReads::default(), NO_HOLDER_LINES),
        );
        let walk = walk.expect("the walk of one batch");
        let (held, order) = if ordered {
            (first.held_loads(0..1), Some(walk))
        } else {
            (Vec::new(), None)
        };
        record.write().unwrap().note_with(0, [&a, &b], &held, order);
        let mut later = ScopeWalk::new(LoadsBefore::new(&record, Some(1), false), Some(true));
        later.enter(Some(1));
        later.load(&a)
    };
    match later_load(false) {
        HitLoad::Shown(shown) => assert_eq!(shown.by(), ShownBy::Order),
        other => panic!("A gives {other:?} without the walk's order"),
    }
    assert_eq!(later_load(true), HitLoad::Loaded);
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

// Line DBID hr2w2 R3 (F1 memory recovery): `LoaderIds::into_present_after` must agree on every
// handle with direct `LoaderIds::held` across ordered, unordered, and maybe uses, including the
// exact `LOADER_IDS - 1`, `LOADER_IDS`, and `LOADER_IDS + 1` boundaries where `hi > lo` shifts
// `self_in_range`.
#[test]
fn present_after_matches_direct_held_across_random_loader_states() {
    assert_eq!(
        std::mem::size_of::<(HandleKey, CachedAnswer)>(),
        std::mem::size_of::<(HandleKey, Resolved)>(),
        "CachedAnswer::asked must fit inside (HandleKey, Resolved) padding"
    );
    let seq = DbSequence::of_unrestricted;
    let check = |ids: &LoaderIds, start: u64, label: &str| {
        let got_map = ids.clone().into_present_after(start);
        assert!(got_map.len() <= LOADER_IDS, "{label}: exceeded LOADER_IDS");
        let mut got: Vec<(HandleKey, DbSequence)> = got_map
            .into_iter()
            .map(|(handle, entry)| (handle, entry.registrant.sequence))
            .collect();
        got.sort_unstable_by_key(|&(h, _)| h);
        let mut expected: Vec<(HandleKey, DbSequence)> = ids
            .entries
            .iter()
            .filter_map(|(&handle, entry)| {
                if entry.lo <= start || !entry.registrant.sure {
                    return None;
                }
                match ids.held(handle) {
                    Held::Present(r) if r.sure => Some((handle, r.sequence)),
                    _ => None,
                }
            })
            .collect();
        expected.sort_unstable_by_key(|&(h, _)| h);
        assert_eq!(got, expected, "{label}");
    };

    // Edge cases around `LOADER_IDS` with `hi > lo` (`self_in_range == 1`).
    for extra in [LOADER_IDS - 2, LOADER_IDS - 1, LOADER_IDS, LOADER_IDS + 1] {
        let mut ids = LoaderIds::default();
        let start = ids.clock;
        ids.use_now(1, Registrant::of(seq(1)));
        ids.use_now(2, Registrant::of(seq(2)));
        // Raise `hi` on handle 1 without moving its `lo` (`hi > lo`), then fill `extra` handles.
        ids.maybe_use(1, Registrant::of(seq(1)));
        let batch: Vec<(HandleKey, Registrant)> = (10..10 + extra as u128)
            .map(|h| (h, Registrant::of(seq(3))))
            .collect();
        ids.use_unordered(&batch);
        check(&ids, start, &format!("boundary extra={extra}"));
        check(&ids, start + 1, &format!("boundary start+1 extra={extra}"));
    }

    // Randomized sequence of `use_now`, `maybe_use`, `use_unordered`, and `gc`.
    let mut rng: u64 = 0x9e37_79b9_7f4a_7c15;
    let mut next = || {
        rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
        rng
    };
    // Takes the generator so that the loop below can draw from it between entries.
    let next_entry = |next: &mut dyn FnMut() -> u64| {
        let h = u128::from((next() % 1600) + 1);
        let s = seq((next() % 20) as u32);
        (h, Registrant::of(s))
    };
    let mut ids = LoaderIds::default();
    let mut checkpoints: Vec<u64> = vec![0];
    for step in 0..4000 {
        let op = next() % 10;
        if op < 5 {
            let (h, r) = next_entry(&mut next);
            ids.use_now(h, r);
        } else if op < 8 {
            let (h, r) = next_entry(&mut next);
            ids.maybe_use(h, r);
        } else if op == 8 {
            let n = (next() % 35) + 1;
            let batch: Vec<(HandleKey, Registrant)> =
                (0..n).map(|_| next_entry(&mut next)).collect();
            ids.use_unordered(&batch);
        } else {
            ids.gc(next() % 2 == 0);
        }
        if step % 200 == 0 {
            checkpoints.push(ids.clock);
            for &start in checkpoints.iter().rev().take(4) {
                check(&ids, start, &format!("step={step} start={start}"));
            }
        }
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
        walk: None,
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

// Line RG item X7-2a-2 (with line DBID hr2dl's `HolderLines`): a subject that the scope of its
// batch finds as a query (`CallReads::found`) is neither loaded nor described from a database
// holder, so the walk (`HitLoads::of_call` and `RunLoads::loads`) never reads its holder's lines
// from the database.
#[test]
fn a_found_subject_does_not_read_its_holders_lines() {
    let refseq = |accession: &str| {
        ParsedSeqId::Other(crate::seqid::model::TextseqId {
            accession: Some(accession.as_bytes().to_vec()),
            version: Some(1),
            ..Default::default()
        })
    };
    let holder = DbSequence::of_unrestricted(0);
    let mut record = lines(vec![
        vec![ParsedSeqId::Gi(9101), refseq("YA_000001")],
        vec![ParsedSeqId::Gi(9001), refseq("XX_000001")],
    ]);
    record.set.deflines[0].title = Some(b"Y protein".to_vec());
    record.set.deflines[1].title = Some(b"X copy in Y".to_vec());
    let record = record.in_database(holder);
    let own = sequence(vec![ParsedSeqId::Gi(9001), refseq("XX_000001")], 2);
    let keys = own.shown_keys(&record.set, holder);
    let subject = own.resolved(ScopeResolution {
        found: Some(FoundInstead::Sequence(holder)),
        gives: Some(holder),
        gives_keys: Some(keys),
        gives_build: GivenBuild::Bioseq,
        ..ScopeResolution::default()
    });
    let parsed = |key: usize| (key == 2).then_some(&subject);
    let holder_reads = std::cell::Cell::new(0usize);
    let lines_of = |sequence: DbSequence| {
        holder_reads.set(holder_reads.get() + 1);
        (sequence == holder).then(|| std::sync::Arc::new(record.set.clone()))
    };
    let pairwise = Some(RunThrow::every_row(AfterThrow::EndsAtAlignment {
        html: false,
    }));
    // Bulk prefetch: unfound reads the holder's lines; found loads nothing and never calls
    // `holders`.
    for found in [false, true] {
        holder_reads.set(0);
        let call = CallReads {
            found: if found {
                [(0, 2)].into_iter().collect()
            } else {
                Default::default()
            },
            ..CallReads::default()
        };
        let loads = HitLoads::of_call(
            LoadsBefore::none(),
            pairwise,
            [(false, ReportKeys::Entries(vec![Some(2)]))],
            parsed,
            |_, _| 0,
            (&call, &lines_of),
        );
        if found {
            assert_eq!(holder_reads.get(), 0);
            assert_eq!(loads.described_line(2), None);
            assert_eq!(loads.prefetched((None, 2)), None);
            assert!(!loads.loaded(2));
        } else {
            assert_eq!(holder_reads.get(), 1);
            assert_eq!(loads.described_line(2), Some(Some(Described::Line(1))));
            assert!(loads.loaded(2));
        }
    }
    // `RunLoads::loads`: passes both `found` and `holders`; found skips `holders` in both bulk
    // prefetch and one-by-one entries.
    for (one_by_one, answer) in [
        (false, pairwise),
        (true, Some(RunThrow::every_row(AfterThrow::WritesRow))),
    ] {
        holder_reads.set(0);
        let run = RunLoads::new(answer);
        let found: std::collections::HashSet<(usize, usize)> = [(0, 2)].into_iter().collect();
        let loads = run.loads(
            (LoadsBefore::none(), found, &lines_of),
            [(one_by_one, ReportKeys::Entries(vec![Some(2)]))],
            parsed,
            |_, _| 0,
        );
        assert_eq!(holder_reads.get(), 0, "one_by_one={one_by_one}");
        assert!(!loads.loaded(2), "one_by_one={one_by_one}");
    }
}

// Line DBID hr2w2 R3 (F1 memory recovery): a single-round program whose `ResetScopeHistory`
// clears each batch's scope as soon as it is noted (`keeps_scope == Some(false)`,
// `single_round_scope == true`) keeps `current_batch == None` while producing the exact same
// `m_Ids` (`LoaderIds`) registrations, `loader_blobs`, and subsequent-batch `ScopeWalk` answers
// as keeping `current_batch`, and leaves outfmt 5 (`keeps_scope == Some(true)`) `all_scope`
// intact across `reset_scope`.
#[test]
fn single_round_scope_skips_current_batch_while_matching_later_batches() {
    let seq = DbSequence::of_unrestricted;
    let s1 = lines(vec![vec![ParsedSeqId::Gi(9101), gb("S1A00001", 1)]]).in_database(seq(1));
    let s2 = lines(vec![vec![gb("S2A00001", 1)], vec![gb("S1A00001", 1)]]).in_database(seq(2));
    let s3 = sequence(vec![gb("S1A00001", 1)], 3);
    let run = |single_round: bool, keeps: Option<bool>| {
        let record: SharedRecord =
            std::sync::Arc::new(std::sync::RwLock::new(ScopeRecord::default()));
        {
            let mut guard = record.write().unwrap();
            guard.set_keeps_scope(keeps);
            guard.set_single_round_scope(single_round);
        }
        let mut walk0 = ScopeWalk::new(LoadsBefore::new(&record, Some(0), false), keeps);
        walk0.enter(Some(0));
        let _ = walk0.load(&s1);
        let _ = walk0.display(&s1);
        let _ = walk0.load(&s2);
        let held0 = walk0.take_held();
        let held0_refs: Vec<&HeldLoad> = held0.iter().collect();
        record
            .write()
            .unwrap()
            .note_with(0, [&s1, &s2], &held0_refs, walk0.into_ids());
        let had_current_before_reset = record.read().unwrap().current_batch.is_some();
        record.write().unwrap().reset_scope();
        let had_current_after_reset = record.read().unwrap().current_batch.is_some();
        let mut walk1 = ScopeWalk::new(LoadsBefore::new(&record, Some(1), false), keeps);
        walk1.enter(Some(1));
        let next_answer = walk1.load(&s3);
        let registered = record.read().unwrap().registered_sequences();
        (
            had_current_before_reset,
            had_current_after_reset,
            next_answer,
            registered,
        )
    };
    let (cur_before_false, cur_after_false, ans_false, reg_false) = run(false, Some(false));
    let (cur_before_true, cur_after_true, ans_true, reg_true) = run(true, Some(false));
    assert!(cur_before_false);
    assert!(!cur_after_false);
    assert!(!cur_before_true);
    assert!(!cur_after_true);
    assert_eq!(ans_true, ans_false);
    assert_eq!(ans_true, shown_at(2, ShownBy::Holder, 1));
    assert_eq!(reg_true, reg_false);

    // Outfmt 5 (`keeps_scope == Some(true)`) still records `all_scope` across batches and
    // preserves it across `reset_scope`.
    let (_, _, xml_false, _) = run(false, Some(true));
    let (_, _, xml_true, _) = run(true, Some(true));
    assert_eq!(xml_true, xml_false);
    assert_eq!(xml_true, shown_at(1, ShownBy::Holder, 0));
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
    // order of its reads is its batch's `SeqAlignReads` (`SeqAlignReads::of_batch`).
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
    let listing = archive_listed(records, ArchiveQueries::Unknown);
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
    let listing = archive_listed(&versions, ArchiveQueries::Unknown);
    assert_eq!(listing.others(), [(1, 0)]);
    assert_eq!(
        (0..4)
            .map(|index| listing.listed(index))
            .collect::<Vec<_>>(),
        [0, 0, 2, 3]
    );
    assert!(listing.check("PSIBLAST").is_ok());
    assert_eq!(
        ArchiveListing::of_run(versions, true, ArchiveQueries::Unknown),
        listing
    );
    assert_eq!(
        &ArchiveListing::of_run(versions, false, ArchiveQueries::Unknown),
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
    let refused = archive_listed(
        &[Some(&v3), Some(&tpg_v2), Some(&unversioned)],
        ArchiveQueries::Unknown,
    );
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
    let error = archive_listed(&[Some(&name), Some(&pir)], ArchiveQueries::Unknown)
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

// Line RG-KB item 12i-d3 (NCBI BLAST+ 2.17.0, blastp -parse_deflines -outfmt 11; the `na_*` rows
// of `tests/outfmt11_blastp.rs`): the archive lists `pir|AB12|` as the record `lcl|AB12|gb||AB12`
// before it where no handle of the run's first archive holds an unpacked AB.. accession in the
// GenBank tree, and as itself where a `-subject` record (before or after it, with hits or not) or
// a query that the first batch reads holds `gb|AB34|NAMEX`; a query of a later batch changes
// nothing (b20_qqn_s1: NCBI lists `gb||AB12` in both archives, as the first archive's lookup found
// it).
#[test]
fn a_name_alone_is_listed_by_the_handles_of_the_subject_records_and_the_first_batch() {
    use crate::blastinput::fasta_reader::FastaRecord;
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
    let namex = believed(vec![text_id("gb|AB34|NAMEX")]);
    let query = |text: &str| FastaRecord::new(text, b"", b"MKV").believing(vec![text_id(text)]);
    let local = [query("lcl|q1")];
    let blocking = [query("gb|AB34|NAMEX")];
    let both = [local[0].clone(), blocking[0].clone()];
    // q-s1, also where the first batch reads no record with ids or where the blocking query comes
    // in a later batch (the first batch reads `lcl|q1` alone): the name's record twice.
    for first_batch in [&local[..], &local[..0], &both[..1]] {
        let listing = archive_listed(
            &[Some(&name), Some(&pir)],
            ArchiveQueries::FirstBatch(first_batch),
        );
        assert_eq!(listing.others(), &[(1, 0)]);
        assert!(listing.check("BLASTP").is_ok());
    }
    // q-s3a and q-s3b: a third record `gb|AB34|NAMEX` after or before; qn-s1: the query; the
    // blocking query last in the first batch.
    for (records, first_batch) in [
        (vec![Some(&name), Some(&pir), Some(&namex)], &local[..]),
        (vec![Some(&namex), Some(&name), Some(&pir)], &local[..]),
        (vec![Some(&name), Some(&pir)], &blocking[..]),
        (vec![Some(&name), Some(&pir)], &both[..]),
    ] {
        let listing = archive_listed(&records, ArchiveQueries::FirstBatch(first_batch));
        assert!(listing.lists_own(), "{listing:?}");
    }
    // Handles not known: refused.
    let error = archive_listed(&[Some(&name), Some(&pir)], ArchiveQueries::Unknown)
        .check("BLASTP")
        .unwrap_err()
        .to_string();
    assert!(
        error.contains(crate::seqid::relation::UNSURE_FIND) && error.contains("pir|AB12|"),
        "{error}"
    );
    // Records whose lookups ask no handles are listed alike either way.
    let v1 = believed(vec![text_id("gb|LOCUSV.1|")]);
    let unversioned = believed(vec![text_id("gb|LOCUSV|")]);
    for queries in [
        ArchiveQueries::FirstBatch(&blocking),
        ArchiveQueries::Unknown,
    ] {
        let listing = archive_listed(&[Some(&v1), Some(&unversioned)], queries);
        assert_eq!(listing.others(), &[(1, 0)]);
    }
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
    // LOSAT's refusal of a reported subject with parsed Seq-ids (`ParsedRefusal`), which BLASTX's
    // reports pass on as such, not as NCBI's engine error (`blastx::native::report_error`; probe p2 bx6pf).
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

// Line DBID item S7 (review 1 B1; probes `blastdb-ids-20261021/R/ad68/s7wkrv1/work/blk/` xye_b1pf
// and `R/ad63/s7wk/i8/probe/` p_b1pf0, p_A, p_B): NCBI 2.17.0's prefetch counts the Seq-aligns of
// one query batch, and a batch whose prefetch runs reads each record by its own id; its scope keeps
// the records that the run's earlier batches loaded, so a batch whose reports read the records one
// by one is refused where one of its records with hits finds another of them, or one with hits in
// an earlier batch, weakly. A record with hits in an earlier batch is found by its own id, which
// the scope holds, and shown as itself (review 2 B1; probes `R/ad70/s7wkrv2/work/p/` a1, a2, a3b,
// a5, a6). The archive lists the found record whatever the batches.
#[test]
fn reports_without_a_prefetch_refuse_a_weak_family_against_the_runs_earlier_batches() {
    let emb_y = believed(vec![name_alone(ParsedSeqId::Embl, "LOCUSY")]);
    let gb_y = believed(vec![name_alone(ParsedSeqId::Genbank, "LOCUSY")]);
    let records = [Some(&emb_y), None, Some(&gb_y)];
    let refuse = |earlier: &mut RecordHits, batches: Vec<(bool, Vec<usize>)>| {
        refuse_weak_batches(
            &records,
            RecordLookups::PrefetchOff,
            ArchiveListing::own(),
            earlier,
            batches
                .into_iter()
                .map(|(one_by_one, reads)| (one_by_one, Ok(SeqAlignReads::of_report(reads)))),
            "blastp",
        )
    };
    let mut none = RecordHits::default();
    // Each batch prefetches (xye_b1pf), or the one that reads one by one comes first (p_B).
    assert!(refuse(&mut none, vec![(false, vec![0, 0]), (false, vec![2])]).is_ok());
    assert!(refuse(&mut none, vec![(true, vec![0]), (false, vec![2])]).is_ok());
    assert!(refuse(&mut none, vec![(true, vec![2]), (true, vec![1])]).is_ok());
    assert!(refuse(&mut none, vec![]).is_ok());
    // A later batch reads one by one (p_b1pf0, p_A), or one batch has both.
    let error = refuse(&mut none, vec![(false, vec![0]), (true, vec![2])])
        .unwrap_err()
        .to_string();
    assert!(
        error.contains("emb||LOCUSY") && error.contains("gb||LOCUSY"),
        "{error}"
    );
    assert!(refuse(&mut none, vec![(true, vec![2]), (true, vec![0])]).is_err());
    assert!(refuse(&mut none, vec![(true, vec![1, 2, 0])]).is_err());
    assert!(refuse(&mut none, vec![(false, vec![1, 2, 0])]).is_ok());
    // The records of an earlier call of the run.
    let mut earlier = RecordHits::default();
    earlier.add([2, 2]);
    assert!(refuse(&mut earlier, vec![(true, vec![0])]).is_err());
    assert!(refuse(&mut earlier, vec![(false, vec![0])]).is_ok());
    assert!(refuse(&mut earlier, vec![(true, vec![2, 1])]).is_ok());
    assert!(refuse(&mut earlier, vec![(true, vec![0, 2])]).is_err());
    // Both records had hits in earlier batches: each finds itself, in either order in the file (a1:
    // the later record looks; a2 and a3b: the one with hits in the later batch comes first, or
    // last, in the file).
    let mut both = RecordHits::default();
    both.add([0, 2]);
    assert!(refuse(&mut both, vec![(true, vec![2])]).is_ok());
    assert!(refuse(&mut both, vec![(true, vec![0])]).is_ok());
    assert!(refuse(&mut both, vec![(true, vec![0, 1, 2])]).is_ok());
    assert!(refuse(
        &mut none,
        vec![(false, vec![0]), (false, vec![2]), (true, vec![2, 1])]
    )
    .is_ok());
    assert!(refuse(
        &mut none,
        vec![(false, vec![2]), (false, vec![0]), (true, vec![1, 0])]
    )
    .is_ok());
    // A record new to the batch still finds the earlier record weakly (a5, a6).
    assert!(refuse(&mut none, vec![(false, vec![0]), (true, vec![2, 1])]).is_err());
    assert!(refuse(
        &mut none,
        vec![(false, vec![2]), (false, vec![1]), (true, vec![1, 0])]
    )
    .is_err());
    let archive = |batches: Vec<(bool, Vec<usize>)>| {
        refuse_weak_batches(
            &records,
            RecordLookups::Archive,
            &archive_listed(&records, ArchiveQueries::Unknown),
            &mut RecordHits::default(),
            batches
                .into_iter()
                .map(|(one_by_one, reads)| (one_by_one, Ok(SeqAlignReads::of_report(reads)))),
            "blastp",
        )
    };
    assert!(archive(vec![]).is_ok());
    assert!(records_find_each_other(records.iter().copied()));
    assert!(!records_find_each_other([Some(&emb_y), None].into_iter()));
}

// Line DBID s7dl (the Owner's P4 kind K2 of 2026-12-06): a run whose `-subject` records find no
// other (`records_find_each_other`) and whose archive lists each as itself keeps none of its
// calls' reads (`reads_refusable` false, blastp's `RunRecords::refusable`), which no refusal could
// need. Over the records of the refusal tests above and accessions with a version alone (each
// record and pair, and triples of each shape once): every refusal of `refuse_weak_reads` (one
// batch, whose reports and PSSM read up to two records each, by each lookup, after earlier calls
// that hold no record or one, before or after the run's first archive) and of
// `refuse_weak_records` (each set of records with hits) comes from a run whose reads can be
// refused. The exact pair check finds each set that the store of one record a key
// (`refuse_weak_among`, the earlier check, which `x_query_block_plan` keeps from the block search)
// found, and the pair that it missed: `gb|X|` with `emb|X.2|`, which finds `gb|X.1|` of a record
// held before it.
#[test]
fn a_run_whose_records_find_no_other_refuses_no_read() {
    use crate::blastinput::fasta_reader::believed::BelievedIds;
    use ParsedSeqId::{Ddbj, Embl, Genbank, Pir, Tpg};
    let text_id = |text: &str| {
        crate::seqid::parse::seq_id_from_text(
            text.as_bytes(),
            crate::seqid::accguide::parse_flags::ANY_RAW,
            &mut |_| {},
        )
        .expect("a Seq-id")
    };
    let textseq = |kind: fn(crate::seqid::model::TextseqId) -> ParsedSeqId,
                   accession: Option<&str>,
                   name: Option<&str>,
                   version: Option<i32>| {
        kind(crate::seqid::model::TextseqId {
            accession: accession.map(|text| text.as_bytes().to_vec()),
            name: name.map(|text| text.as_bytes().to_vec()),
            version,
            ..Default::default()
        })
    };
    let pool: Vec<BelievedIds> = [
        vec![textseq(Embl, None, Some("LOCUSY"), None)],
        vec![textseq(Genbank, None, Some("LOCUSY"), None)],
        vec![textseq(Ddbj, None, Some("locusy"), None)],
        vec![textseq(Genbank, None, Some("MIDDLE"), None)],
        vec![textseq(Embl, Some("AB000001"), Some("LOCUSY"), Some(1))],
        vec![textseq(Genbank, Some("AB000002"), Some("LOCUSY"), Some(1))],
        vec![textseq(Genbank, Some("CCC00020"), None, Some(1))],
        vec![textseq(Genbank, Some("CCC00020"), None, None)],
        vec![textseq(Genbank, Some("CCC00020"), None, Some(2))],
        vec![textseq(Embl, Some("CCC00020"), None, Some(2))],
        vec![textseq(Tpg, Some("CCC00020"), None, Some(2))],
        vec![textseq(Genbank, Some("AB000001"), Some("LOCN"), Some(1))],
        vec![textseq(Genbank, Some("AB000003"), Some("LOCN"), Some(1))],
        vec![textseq(Genbank, None, Some("LOCN"), None)],
        vec![
            text_id("lcl|AB12"),
            textseq(Genbank, None, Some("AB12"), None),
        ],
        vec![text_id("pir|AB12|")],
        vec![text_id("gb|AB34|NAMEX")],
        vec![textseq(Pir, Some("ABCD"), None, None)],
        vec![textseq(Pir, None, Some("ABCD"), None)],
        vec![textseq(Genbank, Some("AB000000"), None, Some(1))],
        vec![textseq(Genbank, Some("AB000001"), None, Some(1))],
        // `gb|XY000010|` with `emb|XY000010.2|` (21), and `gb|XY000010.1|` (22).
        vec![
            textseq(Genbank, Some("XY000010"), None, None),
            textseq(Embl, Some("XY000010"), None, Some(2)),
        ],
        vec![textseq(Genbank, Some("XY000010"), None, Some(1))],
    ]
    .into_iter()
    .map(believed)
    .collect();
    // The pool's records and one without parsed ids (the last).
    let entries: Vec<Option<&BelievedIds>> = pool.iter().map(Some).chain([None]).collect();
    // Each sequence of up to two of `n` records, none twice: a record read again reads nothing new
    // (`refuse_batch_reads` skips one that it holds, and the archive's checks take sets).
    let sequences = |n: usize| {
        let mut sequences = vec![vec![]];
        for first in 0..n {
            sequences.push(vec![first]);
            sequences.extend(
                (0..n)
                    .filter(|&second| second != first)
                    .map(|second| vec![first, second]),
            );
        }
        sequences
    };
    let lookups = [
        (None, true),
        (Some(RecordLookups::PrefetchOff), true),
        (Some(RecordLookups::Archive), true),
        (Some(RecordLookups::Archive), false),
    ];
    // The sets that cannot be refused, and the refusals of `refuse_weak_reads`.
    let (mut quiet, mut refusals) = (0usize, 0usize);
    // A set's refusals, after earlier calls that hold no record or one: two held before a batch of
    // two read nothing in it, and the archive takes them as one held and one that the batch's
    // prefetch loads.
    let mut check = |set: &[usize]| {
        let records: Vec<_> = set.iter().map(|&entry| entries[entry]).collect();
        let listing = archive_listed(&records, ArchiveQueries::Unknown);
        // The run's fact where it writes the archive (`listing`) and where it does not.
        let refusable = reads_refusable(records.iter().copied(), &listing);
        let finds = records_find_each_other(records.iter().copied());
        assert_eq!(
            reads_refusable(records.iter().copied(), ArchiveListing::own()),
            finds
        );
        let fact = |lookups: Option<RecordLookups>| match lookups {
            Some(RecordLookups::Archive) => refusable,
            _ => finds,
        };
        quiet += usize::from(!refusable);
        let n = records.len();
        let old = refuse_weak_records(&records, |_| true, RecordLookups::PrefetchOff, "blastp");
        assert!(old.is_ok() || finds, "{set:?}");
        for with_hits in 0..1usize << n {
            for lookups in [RecordLookups::PrefetchOff, RecordLookups::Archive] {
                let refused = refuse_weak_records(
                    &records,
                    |index| (with_hits >> index) & 1 == 1,
                    lookups,
                    "blastp",
                )
                .is_err();
                assert!(
                    !refused || fact(Some(lookups)),
                    "{set:?} {with_hits} {lookups:?}"
                );
            }
        }
        let earlier_sets: Vec<usize> = std::iter::once(0)
            .chain((0..n).map(|index| 1 << index))
            .collect();
        let sequences = sequences(n);
        for &(lookups, archive_written) in &lookups {
            for &earlier_set in &earlier_sets {
                for one_by_one in [false, true] {
                    for reads in &sequences {
                        for pssm in &sequences {
                            let mut earlier = RecordHits::default();
                            earlier.add((0..n).filter(|index| (earlier_set >> index) & 1 == 1));
                            let refused = refuse_weak_reads(
                                &records,
                                lookups,
                                if lookups == Some(RecordLookups::Archive) {
                                    &listing
                                } else {
                                    ArchiveListing::own()
                                },
                                archive_written,
                                &mut earlier,
                                [(
                                    one_by_one,
                                    Ok(SeqAlignReads::of_report(reads.iter().copied())),
                                    pssm.iter().copied(),
                                )],
                                "deltablast",
                            )
                            .is_err();
                            refusals += usize::from(refused);
                            assert!(
                                !refused || fact(lookups),
                                "{set:?} {lookups:?} {archive_written} {earlier_set} {reads:?} {pssm:?}"
                            );
                        }
                    }
                }
            }
        }
    };
    for first in 0..entries.len() {
        check(&[first]);
        for second in 0..entries.len() {
            check(&[first, second]);
        }
    }
    // Triples of records that find none, each in every order, of each shape once: one name with
    // two accessions and one accession with two names (4, 5, 11), versions of one accession in
    // two kinds (6, 8, 9), and a record without parsed ids between two with them (5, 8, the last).
    let none = entries.len() - 1;
    for [a, b, c] in [[4, 5, 11], [6, 8, 9], [5, 8, none]] {
        for set in [
            [a, b, c],
            [a, c, b],
            [b, a, c],
            [b, c, a],
            [c, a, b],
            [c, b, a],
        ] {
            let records = set.map(|entry| entries[entry]);
            assert!(
                !reads_refusable(
                    records.iter().copied(),
                    &archive_listed(&records, ArchiveQueries::Unknown)
                ),
                "{set:?}"
            );
            check(&set);
        }
    }
    assert!(quiet > 0 && refusals > 0, "{quiet} {refusals}");
    // The earlier check over every triple: the exact one finds each set that it found.
    for first in 0..entries.len() {
        for second in 0..entries.len() {
            for third in 0..entries.len() {
                let records = [entries[first], entries[second], entries[third]];
                if refuse_weak_records(&records, |_| true, RecordLookups::PrefetchOff, "blastp")
                    .is_err()
                {
                    assert!(
                        records_find_each_other(records.iter().copied()),
                        "{first} {second} {third}"
                    );
                }
            }
        }
    }
    // The pair that the earlier check missed in this order (its key's one record is the first,
    // which finds it itself): `gb|XY000010.1|` held by an earlier call, then `gb|XY000010|` with
    // `emb|XY000010.2|` read one by one.
    let records = [entries[21], entries[22]];
    assert!(refuse_weak_records(&records, |_| true, RecordLookups::PrefetchOff, "blastp").is_ok());
    assert!(records_find_each_other(records.iter().copied()));
    assert!(records_find_each_other(
        [entries[22], entries[21]].into_iter()
    ));
    let mut earlier = RecordHits::default();
    earlier.add([1]);
    assert!(refuse_weak_reads(
        &records,
        Some(RecordLookups::PrefetchOff),
        ArchiveListing::own(),
        true,
        &mut earlier,
        [(true, Ok(SeqAlignReads::of_report([0])), std::iter::empty())],
        "blastp",
    )
    .is_err());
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
                refuse_weak_batches(
                    records,
                    RecordLookups::PrefetchOff,
                    ArchiveListing::own(),
                    &mut earlier,
                    [(one_by_one, Ok(SeqAlignReads::of_report(subject)))],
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

// Line DBID item s7wk-dl (review 1 B1): the run's held records keep their kind keys from call to
// call (`RecordHits::keyed`), made once for each record, each key with the least record that holds
// it whatever the order in which the calls add them, so that a weak lookup finds the record that
// the held records in ascending order give (as each call rebuilt them before); the call's earlier
// batches add theirs the same way (`HeldBefore::add`).
#[test]
fn the_runs_held_records_keep_their_kind_keys_from_call_to_call() {
    let emb_z = believed(vec![name_alone(ParsedSeqId::Embl, "LOCUSZ")]);
    let gb_z = believed(vec![name_alone(ParsedSeqId::Genbank, "LOCUSZ")]);
    let records = [Some(&emb_z), Some(&gb_z), Some(&emb_z), None];
    let mut hits = RecordHits::default();
    hits.add([2, 3]);
    hits.keyed(&records);
    hits.add([0, 2]);
    let held = HeldBefore::of(hits.keyed(&records));
    assert!(held.holds(0) && held.holds(2) && held.holds(3) && !held.holds(1));
    assert_eq!(HeldKinds::default().finds(Some(&held), 1, &gb_z), Some(0));
    assert!(hits.unkeyed.is_empty());
    let mut later = RecordHits::default();
    later.add([2]);
    let mut held = HeldBefore::of(later.keyed(&records));
    assert_eq!(HeldKinds::default().finds(Some(&held), 1, &gb_z), Some(2));
    held.add(&records, [3, 0]);
    assert!(held.holds(0) && held.holds(3));
    assert_eq!(HeldKinds::default().finds(Some(&held), 1, &gb_z), Some(0));
    // Nothing held: the lookup's own records alone.
    let mut own = HeldKinds::default();
    own.hold(2, &emb_z);
    assert_eq!(own.finds(None, 1, &gb_z), Some(2));
    assert_eq!(
        own.finds(Some(&HeldBefore::of(&RecordHits::default())), 1, &gb_z),
        Some(2)
    );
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
        let listing = archive_listed(records, ArchiveQueries::Unknown);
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
                &archive_listed(records, ArchiveQueries::Unknown),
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
    // blastn's, blastx's, tblastn's and tblastx's calls, whose batches read one by one, carry it
    // too (`refuse_weak_batches`).
    let mut run = RecordHits::default();
    let batches = |batches: Vec<(bool, Vec<usize>)>| {
        batches
            .into_iter()
            .map(|(one_by_one, reads)| (one_by_one, Ok(SeqAlignReads::of_report(reads))))
    };
    let archive = RecordLookups::Archive;
    let listing = archive_listed(&b_shape, ArchiveQueries::Unknown);
    let run_batches = |run: &mut RecordHits, batches| {
        refuse_weak_batches(&b_shape, archive, &listing, run, batches, "BLASTN")
    };
    assert!(run_batches(&mut run, batches(vec![])).is_ok());
    assert!(!run.archived);
    let first = batches(vec![(true, vec![0, 1])]);
    assert!(run_batches(&mut run, first).is_ok());
    assert!(run.archived);
    run.add([0, 1]);
    let later = batches(vec![(false, vec![1])]);
    assert!(run_batches(&mut run, later).is_ok());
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

// Line DBID s7dl fix 5, D1 (line DBID item s7wk-a11's probe cells n2, n3 and nub,
// `blastdb-ids-20261021/R/ad70/a11/i1/probe/`, NCBI BLAST+ 2.17.0's blastn with `-subject
// -parse_deflines -outfmt 11`, `emb||LOCUSN` and `gb||LOCUSN`): blastn, blastp, blastx, tblastn and
// tblastx write the archive in place of the prefetch, and its lookups stay in no later archive's
// scope, so the records with hits of the run's earlier batches (`earlier` of
// `refuse_weak_batches`) are not loaded before a later batch's archive, which lists
// `gb||LOCUSN` as `emb||LOCUSN` (`archive_listed`, NCBI's bytes).
#[test]
fn an_archive_without_a_prefetch_holds_no_earlier_batch() {
    let emb_n = believed(vec![name_alone(ParsedSeqId::Embl, "LOCUSN")]);
    let gb_n = believed(vec![name_alone(ParsedSeqId::Genbank, "LOCUSN")]);
    let records = [Some(&emb_n), Some(&gb_n)];
    assert_eq!(listed_all(&records, "BLASTN").unwrap(), [0, 0]);
    let refuse = |earlier: &mut RecordHits, batches: Vec<(bool, Vec<usize>)>| {
        refuse_weak_batches(
            &records,
            RecordLookups::Archive,
            &archive_listed(&records, ArchiveQueries::Unknown),
            earlier,
            batches
                .into_iter()
                .map(|(one_by_one, reads)| (one_by_one, Ok(SeqAlignReads::of_report(reads)))),
            "BLASTN",
        )
    };
    let mut earlier = RecordHits::default();
    earlier.add([0, 1]);
    // A later batch (BATCH_SIZE=1, nub) and the call of the epilog (n2, n3): NCBI's bytes.
    assert!(refuse(&mut earlier, vec![(true, vec![0, 1])]).is_ok());
    assert!(refuse(&mut earlier, vec![]).is_ok());
    // A batch whose prefetch ran before the run's first archive loads its records, and the
    // earlier batches theirs: `gb||LOCUSN` is listed as itself then. After the run's first
    // archive (the calls above), whose lookups fixed the listing, nothing is checked.
    let mut loaded = RecordHits::default();
    loaded.add([0, 1]);
    assert!(refuse(&mut loaded, vec![(false, vec![])]).is_err());
    assert!(refuse(&mut RecordHits::default(), vec![(false, vec![1])]).is_err());
    assert!(refuse(&mut earlier, vec![(false, vec![])]).is_ok());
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
            &archive_listed(&b_shape, ArchiveQueries::Unknown),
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

// Line DBID hlb step 2a (`RCA_O23` O2, O3): the record of a subject in each scope of a call's walk
// (`CallScopes`), whose reports NCBI makes one query batch at a time, emptying the scope after
// each (`ResetScopeHistory`). The per-subject answers stay the call's (merged) record.

/// The answer of a load that gives the holder `holder` by its line `line`.
fn holder_load(holder: u32, line: u32) -> ShownInstead {
    ShownInstead::new(
        Some(DbSequence::of_unrestricted(holder)),
        ShownBy::Holder,
        line,
    )
}

/// A subject whose lookup gives its own record: a load of it notes nothing of
/// `HitLoads::placed` (`HitLoads::note_unwritten`), only the call's and the scope's records.
fn own_subject() -> ParsedSubject {
    let [own, ..] = placed_subjects();
    own
}

/// A call whose formats write the holders' records, before any load.
fn writing_loads() -> HitLoads {
    HitLoads {
        writes_shown: true,
        ..HitLoads::default()
    }
}

// (a) O2: the first scope's load gives subject 0 as sequence 1; the second scope's reads it as
// itself. Each scope keeps its own; the call's record is today's (no holder).
#[test]
fn a_subject_shown_in_one_scope_and_its_own_in_the_next_keeps_each_scopes_answer() {
    let holder = holder_load(1, 1);
    let mut loads = writing_loads();
    loads.show(0, holder);
    loads.note_shown(0, holder, &Default::default());
    loads.next_scope(1);
    loads.note_own(0, HitLoad::Loaded, &own_subject());
    loads.scoped.end = 2;
    let h = DbSequence::of_unrestricted(1);
    assert_eq!(loads.written_holder_in(0, 0), Some((h, 1)));
    assert!(loads.writes_shown_records_in(0, 0));
    assert_eq!(loads.load_in(0, 0), HitLoad::Shown(holder));
    assert_eq!(loads.written_holder_in(1, 0), None);
    assert!(!loads.writes_shown_records_in(1, 0));
    assert_eq!(loads.load_in(1, 0), HitLoad::Loaded);
    assert_eq!((loads.scope_of(0), loads.scope_of(1)), (0, 1));
    assert_eq!(loads.scopes_of(0).collect::<Vec<_>>(), [0]);
    assert_eq!(
        (loads.scope_reports(0), loads.scope_reports(1)),
        (0..1, 1..2)
    );
    // The call's record: the second scope's own load clears the holder (`note_own`).
    assert_eq!(loads.written_holder(0), None);
    assert_eq!(loads.load(0), HitLoad::Shown(holder));
    // Line DBID hlb 2c, review rv2c B1: the call's answer for the rows (of every scope's loads)
    // does not load the subject; each scope's does, the first as the holder whose record it
    // writes, the second as itself (`HitLoads::loaded_at`; the tables' taxonomy).
    assert!(!loads.loaded(0));
    assert!(loads.loaded_at(0, 0));
    assert!(loads.loaded_at(1, 0));
    // The tests' constructor of this shape.
    let built = HitLoads::writing_holder_then_own(0, h, 1, &own_subject());
    assert_eq!(built.load_in(0, 0), HitLoad::Shown(holder));
    assert_eq!(built.load_in(1, 0), HitLoad::Loaded);
    assert!(!built.loaded(0) && built.loaded_at(1, 0));
}

// (b) O3: the description line of subject 5 is NCBI's `catch` line in the first scope (its
// display lookup threw) and sequence 1's line 2 in the second; the call's record knows neither.
#[test]
fn a_description_line_of_each_scope_is_that_scopes() {
    let holder = holder_load(1, 2);
    let mut loads = writing_loads();
    loads.show(5, holder);
    loads.note_shown(5, holder, &Default::default());
    loads.note_described(5, Some(Described::Thrown));
    loads.next_scope(3);
    loads.show(5, holder);
    loads.note_shown(5, holder, &Default::default());
    loads.note_described(5, Some(Described::Line(2)));
    loads.scoped.end = 4;
    assert_eq!(loads.described_line(5), Some(None));
    assert!(!loads.describes_thrown(5));
    assert_eq!(loads.described_line_in(2, 5), Some(Some(Described::Thrown)));
    assert!(loads.describes_thrown_in(2, 5));
    assert_eq!(
        loads.described_line_in(3, 5),
        Some(Some(Described::Line(2)))
    );
    assert!(!loads.describes_thrown_in(3, 5));
    assert_eq!(loads.scopes_of(5).collect::<Vec<_>>(), [0, 1]);
    assert_eq!(loads.written_holder_in(3, 5), loads.written_holder(5));
    // A subject without entries is its own in every scope.
    assert_eq!(loads.scopes_of(4).count(), 0);
    assert_eq!(loads.load_in(3, 4), HitLoad::Loaded);
}

// (e) The other order: the first scope reads subject 0 as itself, the second's load gives it as
// sequence 1. The second scope writes the holder (no load of its own read the subject itself);
// the call's record, whose loads read it as itself first, does not (`note_shown`).
#[test]
fn a_scopes_holder_is_not_cleared_by_an_own_load_of_an_earlier_scope() {
    let holder = holder_load(1, 1);
    let mut loads = writing_loads();
    let mut loaded = rustc_hash::FxHashSet::default();
    loads.note_own(0, HitLoad::Loaded, &own_subject());
    loaded.insert(0);
    loads.next_scope(1);
    loads.show(0, holder);
    loads.note_shown(0, holder, &loaded);
    loads.scoped.end = 2;
    let h = DbSequence::of_unrestricted(1);
    assert_eq!(loads.written_holder(0), None);
    assert_eq!(loads.written_holder_in(0, 0), None);
    assert_eq!(loads.load_in(0, 0), HitLoad::Loaded);
    assert_eq!(loads.written_holder_in(1, 0), Some((h, 1)));
    assert_eq!(loads.scopes_of(0).collect::<Vec<_>>(), [1]);
    assert_eq!(
        (loads.scope_reports(0), loads.scope_reports(1)),
        (0..1, 1..2)
    );
    // Within one scope, an own load of a subject that a load gave as another sequence before
    // clears the scope's holder, as it does the call's.
    loads.next_scope(2);
    loads.show(0, holder);
    loads.note_shown(0, holder, &loaded);
    loads.note_own(0, HitLoad::Loaded, &own_subject());
    loads.show(0, holder);
    loads.note_shown(0, holder, &loaded);
    loads.scoped.end = 3;
    assert_eq!(loads.written_holder_in(2, 0), None);
    assert_eq!(loads.written_holder_in(1, 0), Some((h, 1)));
    assert_eq!(loads.scope_reports(2), 2..3);
}

// (f) O-6 (hlb step 2b-1): in a scope after the first, a load reads subject 0 as itself before
// one gives it as sequence 1, and no load of the call gave it as another sequence before. The
// scope does not write the holder, as a call of one scope does not (`note_shown`): its record
// knows the scope's own load (`CallScopes::own`), not only those of subjects with a holder. The
// call's first walk records no own load and tells the subject unsure (`CallScopes::unsure`); the
// second (`HitLoads::walk_call`) records the own loads of that subject (`CallScopes::watched`).
#[test]
fn an_own_load_before_the_first_holder_in_a_later_scope_keeps_that_scopes_holder_unwritten() {
    let holder = holder_load(1, 1);
    let mut loaded = rustc_hash::FxHashSet::default();
    let mut one = writing_loads();
    one.note_own(0, HitLoad::Loaded, &own_subject());
    loaded.insert(0);
    one.show(0, holder);
    one.note_shown(0, holder, &loaded);
    assert!(!one.scoped.split);
    assert_eq!(one.written_holder(0), None);
    let walk = |watched: &[usize]| {
        let mut loads = writing_loads();
        loads.scoped.watched = watched.iter().copied().collect();
        let mut loaded = rustc_hash::FxHashSet::default();
        loads.next_scope(1);
        loads.note_own(0, HitLoad::Loaded, &own_subject());
        loaded.insert(0);
        loads.show(0, holder);
        loads.note_shown(0, holder, &loaded);
        loads.scoped.end = 2;
        loads
    };
    let first = walk(&[]);
    assert!(first.scoped.own.is_empty());
    assert_eq!(first.scoped.unsure.iter().copied().collect::<Vec<_>>(), [0]);
    let loads = walk(&[0]);
    assert!(loads.scoped.unsure.is_empty());
    assert_eq!(loads.scope_of(1), 1);
    assert_eq!(loads.written_holder(0), None);
    assert_eq!(loads.written_holder_in(1, 0), None);
    assert!(!loads.writes_shown_records_in(1, 0));
}

// (f2) The other order of (f)'s loads, as (e): a scope before read subject 0 as itself, and the
// later scope's first load of it gives sequence 1. The first walk cannot tell this from (f)
// (`CallScopes::unsure`); the second, which records the later scope's own loads of the subject
// and finds none, writes the holder there.
#[test]
fn an_own_load_of_a_scope_before_does_not_keep_the_watched_scopes_holder_unwritten() {
    let holder = holder_load(1, 1);
    let walk = |watched: &[usize]| {
        let mut loads = writing_loads();
        loads.scoped.watched = watched.iter().copied().collect();
        let mut loaded = rustc_hash::FxHashSet::default();
        loads.next_scope(1);
        loads.note_own(0, HitLoad::Loaded, &own_subject());
        loaded.insert(0);
        loads.next_scope(2);
        loads.show(0, holder);
        loads.note_shown(0, holder, &loaded);
        loads.scoped.end = 3;
        loads
    };
    assert_eq!(
        walk(&[]).scoped.unsure.iter().copied().collect::<Vec<_>>(),
        [0]
    );
    let loads = walk(&[0]);
    assert!(loads.scoped.unsure.is_empty());
    let h = DbSequence::of_unrestricted(1);
    assert_eq!(loads.written_holder_in(2, 0), Some((h, 1)));
    assert_eq!(loads.written_holder_in(1, 0), None);
    assert_eq!(loads.written_holder(0), None);
}

// (f3) Review rv1 S1 (line DBID hlb fix 1): a call of several scopes whose loads give no other
// sequence records none of its own loads (no `CallScopes::own` set, no heap) and keeps no entry;
// a subject's record is the call's after one lookup (`CallScopes::keyed`).
#[test]
fn a_split_walk_without_holders_records_no_own_load() {
    let mut loads = writing_loads();
    let mut loaded = rustc_hash::FxHashSet::default();
    for (report, keys) in [(0, [0, 1]), (1, [0, 2]), (2, [1, 2])] {
        if report > 0 {
            loads.next_scope(report);
        }
        for key in keys {
            loads.note_own(key, HitLoad::Loaded, &own_subject());
            loaded.insert(key);
        }
    }
    loads.scoped.end = 3;
    assert!(loads.scoped.split);
    assert_eq!(loads.scoped.own.capacity(), 0);
    assert_eq!(loads.scoped.keyed.capacity(), 0);
    assert!(loads.scoped.entries.is_empty() && loads.scoped.unsure.is_empty());
    let scopes: Vec<_> = loads
        .record_scopes(1, 0..3)
        .map(|scope| scope.scope())
        .collect();
    assert_eq!(scopes, [None]);
}

// (f4) Review rv2 N-r2-2 (line DBID hlb fix 2): a lookup that throws reads nothing, so neither the
// walk's `loaded` nor a scope's own loads keep it (`HitLoads::note_unwritten`, `make_held`'s and
// `hand_held_on`'s throw): a later load of the scope that gives another sequence writes its
// holder, in the first scope as in a later one, whether or not the subject is watched.
#[test]
fn a_throw_before_the_first_holder_of_a_scope_keeps_no_holder_unwritten() {
    let holder = holder_load(1, 1);
    let h = DbSequence::of_unrestricted(1);
    let loaded = rustc_hash::FxHashSet::default();
    let mut one = writing_loads();
    one.note_unwritten(0, HitLoad::Throws, &own_subject());
    one.show(0, holder);
    one.note_shown(0, holder, &loaded);
    assert_eq!(one.written_holder(0), Some((h, 1)));
    for watched in [&[][..], &[0]] {
        let mut loads = writing_loads();
        loads.scoped.watched = watched.iter().copied().collect();
        loads.next_scope(1);
        loads.note_unwritten(0, HitLoad::Throws, &own_subject());
        assert!(loads.scoped.own.is_empty());
        loads.show(0, holder);
        loads.note_shown(0, holder, &loaded);
        loads.scoped.end = 2;
        assert!(loads.scoped.unsure.is_empty());
        assert_eq!(loads.written_holder_in(1, 0), Some((h, 1)), "{watched:?}");
        // A throw after the holder writes none, as in the call's record.
        loads.note_unwritten(0, HitLoad::Throws, &own_subject());
        assert_eq!(loads.written_holder_in(1, 0), None);
        assert_eq!(loads.written_holder(0), None);
    }
}

/// The reports `reports` (each a batch and its rows' subjects and identities) of A and B
/// ([`walk_of_a_and_b_in`]) in a table where a row without identities reads its subject's
/// length alone (`slen`, `RunThrow::bioseq_rows`: [`ScopeWalk::light`]): the call's walks
/// (`HitLoads::walk_call`, with the scopes' records) where `watched` is `None`, else its one
/// walk that records the own loads of the subjects `watched` (`HitLoads::after_in`).
fn walk_rows_of_a_and_b(
    reports: &[(usize, &[(usize, usize)])],
    watched: Option<&[usize]>,
) -> HitLoads {
    let a = sequence(vec![gb("AA000001", 1)], 0);
    let b = lines(vec![vec![gb("BB000001", 1)], vec![gb("AA000001", 1)]])
        .in_database(DbSequence::of_unrestricted(1));
    let parsed = |key: usize| match key {
        0 => Some(&a),
        1 => Some(&b),
        _ => None,
    };
    let run = Some(RunThrow {
        bioseq_rows: super::super::tabular::SubjectFetch::WithIdentities,
        ..RunThrow::every_row(AfterThrow::WritesRow)
    });
    let identities = |report: usize, entry: usize| reports[report].1[entry].1;
    let reads: Vec<(ReportRead, ReportKeys)> = reports
        .iter()
        .map(|&(batch, rows)| {
            (
                ReportRead {
                    one_by_one: true,
                    batch: Some(batch),
                    prefetch_fails: false,
                },
                rows.iter()
                    .map(|&(key, _)| Some(key))
                    .collect::<Vec<_>>()
                    .into(),
            )
        })
        .collect();
    let Some(watched) = watched else {
        return HitLoads::walk_call(
            LoadsBefore::none(),
            run,
            reads,
            parsed,
            identities,
            (&CallReads::default(), NO_HOLDER_LINES),
            (false, true),
        )
        .0;
    };
    HitLoads::after_in(
        &std::cell::Cell::new(false),
        &mut ScopeWalk::new(LoadsBefore::none(), Some(false)),
        (run.into(), &CallReads::default(), NO_HOLDER_LINES),
        &reads,
        parsed,
        identities,
        Some(watched.iter().copied().collect()),
    )
}

// (f5) Review rv2 N-r2-6 (line DBID hlb fix 2): (f) through the call's walks end to end. Batch 0's
// report reads nothing; in batch 1's scope a row reads A's length alone, which the lookup answers
// with A itself (no blob loaded in the run, `ScopeWalk::light`), then a report loads B and A,
// which B's blob gives. The first walk records no own load and tells A unsure; the second
// records the light read as the scope's own load of A, so the scope writes no holder for A, as
// a call of one scope does not.
#[test]
fn the_calls_second_walk_keeps_a_later_scopes_holder_unwritten_after_its_own_load() {
    let reports: [(usize, &[(usize, usize)]); 3] =
        [(0, &[]), (1, &[(0, 0)]), (1, &[(1, 5), (0, 5)])];
    let first = walk_rows_of_a_and_b(&reports, Some(&[]));
    assert!(first.scoped.split);
    assert!(matches!(first.load_in(2, 0), HitLoad::Shown(_)));
    assert_eq!(first.scoped.unsure.iter().copied().collect::<Vec<_>>(), [0]);
    let b = DbSequence::of_unrestricted(1);
    assert_eq!(
        first.written_holder_in(2, 0).map(|(holder, _)| holder),
        Some(b)
    );
    let loads = walk_rows_of_a_and_b(&reports, None);
    assert_eq!(loads.written_holder_in(2, 0), None);
    assert!(loads.scoped.split && loads.scoped.unsure.is_empty());
    assert_eq!(loads.scope_of(2), 1);
    assert!(matches!(loads.load_in(2, 0), HitLoad::Shown(_)));
    assert!(!loads.writes_shown_records_in(2, 0));
    // The same loads in a call of one scope: no holder (the walk's `loaded`).
    let one = walk_rows_of_a_and_b(&[(1, &[(0, 0)]), (1, &[(1, 5), (0, 5)])], None);
    assert!(!one.scoped.split);
    assert_eq!(one.written_holder(0), None);
}

// (f6) Review rv2 N-r2-1 (line DBID hlb fix 2): A shown with B's holder in two batches, with no
// load that reads A itself (the call's written holder holds), is not unsure: the call is walked
// once, and each scope writes the holder.
#[test]
fn a_holder_shown_in_two_batches_is_walked_once() {
    let reports: [(usize, &[(usize, usize)]); 2] = [(0, &[(1, 5), (0, 5)]), (1, &[(1, 5), (0, 5)])];
    let first = walk_rows_of_a_and_b(&reports, Some(&[]));
    assert!(first.scoped.split);
    assert!(matches!(first.load_in(1, 0), HitLoad::Shown(_)));
    assert!(first.scoped.unsure.is_empty());
    let b = DbSequence::of_unrestricted(1);
    let loads = walk_rows_of_a_and_b(&reports, None);
    for report in 0..2 {
        assert_eq!(
            loads.written_holder_in(report, 0).map(|(holder, _)| holder),
            Some(b)
        );
    }
    assert_eq!(loads.written_holder(0).map(|(holder, _)| holder), Some(b));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-153, 579-597
// A held report (outfmt 13 to 16) asks for its dropped query before its `Hit`s, and each HSP for
// the query before its own subject: what the scope gives for the query's Seq-id decides which
// sequences the `Hit`s after it find.
/// The walk of one held report with the `Hit`s `keys`, whose query the scope has as `query`, at
/// the epilog: the answer of each of the `subjects`, and the report's other loads.
fn held_report_of(
    query: HeldQuery,
    subjects: &[ParsedSubject],
    keys: &[usize],
) -> (Vec<HitLoad>, MadeLoads) {
    let call = CallReads {
        held: true,
        epilog: true,
        dropped: true,
        held_queries: vec![query],
        ..CallReads::default()
    };
    let read = ReportRead {
        one_by_one: true,
        batch: Some(0),
        prefetch_fails: false,
    };
    let entries = ReportKeys::Entries(keys.iter().map(|&key| Some(key)).collect());
    let (loads, _) = HitLoads::walk_call(
        LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::EndsReport)),
        vec![(read, entries)],
        |key: usize| subjects.get(key),
        |_, _| 0,
        (&call, NO_HOLDER_LINES),
        (false, true),
    );
    let made = loads.made_loads(&loads.made()[0]).unwrap().clone();
    let answers = (0..subjects.len()).map(|key| loads.load(key)).collect();
    (answers, made)
}

#[test]
fn a_held_reports_joined_subject_loads_only_where_its_query_has_a_bioseq() {
    // `Hit` 0: record 0 and the joined record 1, whose second line's id is record 2's.
    let subjects = [
        sequence(vec![pdb_id("1ABC", None, None)], 0),
        lines(vec![
            vec![pdb_id("1ABC", Some(65), Some("A"))],
            vec![gb("ZZZ00001", 1)],
        ])
        .in_database(DbSequence::of_unrestricted(1)),
        sequence(vec![gb("ZZZ00001", 1)], 2),
    ];
    let of = |query: HeldQuery| held_report_of(query, &subjects, &[0, 1, 2]);
    let (answers, made) = of(HeldQuery::InScope);
    assert!(matches!(answers[2], HitLoad::Shown(_)), "{:?}", answers[2]);
    assert_eq!(made.joined, [(0, 1)]);
    let unserved = HeldQuery::Unserved(IdKeys::of(&gb("QQQ00001", 1)));
    for query in [unserved, HeldQuery::Throws] {
        let (answers, made) = of(query);
        assert!(matches!(answers[2], HitLoad::Loaded), "{:?}", answers[2]);
        assert_eq!(made.joined, []);
    }
}

#[test]
fn a_held_report_loads_the_sequence_of_its_dropped_querys_id_before_its_hits() {
    let subjects = [
        sequence(vec![gb_unversioned("VVV00001")], 0),
        sequence(vec![gb("JHT00002", 1)], 1),
        sequence(vec![gb("VVV00001", 1)], 2),
    ];
    // Next to each other, and with another `Hit` between them.
    for keys in [&[0, 2][..], &[0, 1, 2]] {
        let (answers, made) = held_report_of(HeldQuery::InScope, &subjects, keys);
        assert!(matches!(answers[0], HitLoad::Loaded), "{:?}", answers[0]);
        assert!(made.query.is_none());
        let served = HeldQuery::Served(std::sync::Arc::new(subjects[2].clone()));
        let (answers, made) = held_report_of(served, &subjects, keys);
        assert!(matches!(answers[0], HitLoad::Shown(_)), "{:?}", answers[0]);
        assert!(!matches!(answers[2], HitLoad::Shown(_)), "{:?}", answers[2]);
        assert!(made.query.is_some() && !made.query_other);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:579-597
#[test]
fn a_held_report_without_hits_loads_the_sequence_of_its_dropped_querys_id() {
    let subjects = [sequence(vec![gb("VVV00001", 1)], 2)];
    let served = HeldQuery::Served(std::sync::Arc::new(subjects[0].clone()));
    let (_, made) = held_report_of(served, &subjects, &[]);
    assert!(made.query.is_some() && !made.query_other && made.joined.is_empty());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-153
#[test]
fn a_copy_of_a_joined_record_shows_what_the_record_shows() {
    // `Hit` 0: two records with the same id without a version, both given sequence 0.
    let subjects = [
        sequence(vec![gb("VVV00001", 1)], 0),
        sequence(vec![gb_unversioned("VVV00001")], 1),
        sequence(vec![gb_unversioned("VVV00001")], 2),
    ];
    let (answers, _) = held_report_of(HeldQuery::InScope, &subjects, &[0, 1, 2]);
    assert!(matches!(answers[1], HitLoad::Shown(_)), "{:?}", answers[1]);
    assert_eq!(answers[2], answers[1]);
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:509-517
// Two queries of one round, the first with an id that the subject's weakly matches: its held
// report is made after NCBI dropped it and shows the sequence that its id loads for the subject,
// the second's the subject itself. The check reads both records, though the first query's batch
// finds the subject as that query.
#[test]
fn a_found_subject_has_the_record_of_each_making_that_loads_it() {
    let subjects = [
        sequence(vec![gb_unversioned("VVV00001")], 0),
        sequence(vec![gb("VVV00001", 1)], 1),
    ];
    let served = || HeldQuery::Served(std::sync::Arc::new(subjects[1].clone()));
    let read = |batch: usize| ReportRead {
        one_by_one: true,
        batch: Some(batch),
        prefetch_fails: false,
    };
    // Whether the scope of the first making finds the query too (nothing is loaded there).
    for held_found in [false, true] {
        let call = CallReads {
            held: true,
            epilog: true,
            dropped: true,
            found: [(0, 0)].into_iter().collect(),
            held_found: (held_found.then_some((1, HeldKey::Key(0))).into_iter()).collect(),
            held_queries: vec![served(), HeldQuery::InScope],
            ..CallReads::default()
        };
        let (loads, _) = HitLoads::walk_call(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::EndsReport)),
            (0..2).map(|batch| (read(batch), ReportKeys::Entries(vec![Some(0)]))),
            |key: usize| subjects.get(key),
            |_, _| 0,
            (&call, NO_HOLDER_LINES),
            (false, true),
        );
        let shown: Vec<bool> = (loads.record_scopes(0, 0..2))
            .map(|scope| matches!(scope.load_seen(0, false).0, HitLoad::Shown(_)))
            .collect();
        let expected: &[bool] = if held_found { &[false] } else { &[true, false] };
        assert_eq!(shown, expected);
    }
}

#[test]
fn a_joined_subject_that_the_scope_finds_as_a_query_registers_no_ids() {
    let subjects = [
        sequence(vec![pdb_id("1ABC", None, None)], 0),
        lines(vec![
            vec![pdb_id("1ABC", Some(65), Some("A"))],
            vec![gb("ZZZ00001", 1)],
        ])
        .in_database(DbSequence::of_unrestricted(1)),
        sequence(vec![gb("ZZZ00001", 1)], 2),
    ];
    for joined_found in [false, true] {
        let call = CallReads {
            found: joined_found.then_some((0, 1)).into_iter().collect(),
            ..CallReads::default()
        };
        let read = ReportRead {
            one_by_one: true,
            batch: Some(0),
            prefetch_fails: false,
        };
        let (loads, _) = HitLoads::walk_call(
            LoadsBefore::none(),
            Some(RunThrow::every_row(AfterThrow::WritesHit)),
            vec![(read, ReportKeys::Entries(vec![Some(0), Some(1), Some(2)]))],
            |key: usize| subjects.get(key),
            |_, _| 0,
            (&call, NO_HOLDER_LINES),
            (false, true),
        );
        let shown = matches!(loads.load(2), HitLoad::Shown(_));
        assert_eq!(shown, !joined_found, "{:?}", loads.load(2));
        assert_eq!(loads.found_in(0..1, 1), joined_found);
    }
}

// (f7) Review rv3 N-r3-1 (line DBID hlb fix 3): (f4)'s rule (D-f2-1) through the held reports of
// the call's walks end to end (`HitLoads::make_held`). A held run (outfmt 15: `EndsReport`) whose
// batches have the prefetch off: in batch 0's scope query 0's held report loads H, then W, whose
// Seq-align id H holds weakly (W shown as H). In batch 1's scope (emptied; no blob registered W's
// id with the loader) query 2's held report loads W alone, whose lookup throws, and query 3's
// loads H and then W, which H gives. The first walk tells W unsure (loaded in batch 0's scope);
// the second records the own loads of W in batch 1's scope and finds none: the throw reads
// nothing (`note_unwritten`), so that scope writes H's holder for W (`CallScopes::own`), as a
// call of one scope writes it after the same throw.
#[test]
fn a_held_reports_throw_in_a_later_scope_is_not_an_own_load() {
    let weak =
        sequence(vec![gb_unversioned("AAA00009")], 8).found_instead(Some(FoundInstead::Failed(
            LookupFailure::ncbi(crate::seqdb::tax_files::NO_ACCESSION_INFO),
        )));
    let holder = sequence(vec![gb("AAA00009", 1)], 5);
    let parsed = |key: usize| match key {
        0 => Some(&weak),
        1 => Some(&holder),
        _ => None,
    };
    let run = Some(RunThrow::every_row(AfterThrow::EndsReport));
    let held = CallReads {
        held: true,
        epilog: true,
        ..CallReads::default()
    };
    let reads = |reports: &[(usize, &[usize])]| -> Vec<(ReportRead, ReportKeys)> {
        reports
            .iter()
            .map(|&(batch, keys)| {
                (
                    ReportRead {
                        one_by_one: true,
                        batch: Some(batch),
                        prefetch_fails: false,
                    },
                    ReportKeys::Entries(keys.iter().map(|&key| Some(key)).collect()),
                )
            })
            .collect()
    };
    // Each held report is made at the next report's arrival, in that report's scope.
    let reports: [(usize, &[usize]); 5] =
        [(0, &[1, 0]), (0, &[]), (1, &[0]), (1, &[1, 0]), (1, &[])];
    let first = HitLoads::after_in(
        &std::cell::Cell::new(false),
        &mut ScopeWalk::new(LoadsBefore::none(), Some(false)),
        (run.into(), &held, NO_HOLDER_LINES),
        &reads(&reports),
        parsed,
        |_, _| 0,
        Some(Default::default()),
    );
    assert_eq!(first.scoped.unsure.iter().copied().collect::<Vec<_>>(), [0]);
    let (loads, _) = HitLoads::walk_call(
        LoadsBefore::none(),
        run,
        reads(&reports),
        parsed,
        |_, _| 0,
        (&held, NO_HOLDER_LINES),
        (false, true),
    );
    assert!(loads.scoped.split && loads.scoped.unsure.is_empty());
    let thrown: Vec<_> = loads
        .made()
        .iter()
        .map(|made| (made.at, made.thrown))
        .collect();
    assert_eq!(thrown, [(1, None), (3, Some(0)), (4, None)]);
    // W is shown (in batch 0's scope and at query 3's report), so `thrown` answers none for it.
    assert!(loads.any_throws() && loads.thrown(0).is_none());
    let h = DbSequence::of_unrestricted(5);
    for report in [0, 3] {
        assert!(
            matches!(loads.load_in(report, 0), HitLoad::Shown(_)),
            "{report}"
        );
    }
    assert_eq!(loads.scope_of(3), 1);
    // The scope's entry: `written_holder_in` answers none for a subject that threw in the call.
    let entry = loads.entry_in(3, 0).flatten().copied().unwrap_or_default();
    assert_eq!(entry.written.flatten().map(|(holder, _)| holder), Some(h));
    assert!(loads.read_alone_in(3, 0));
    // The same reports in a call's first scope (the epilog's comes after it): the throw before any
    // load of W in the scope, then the holder, which the scope writes as above.
    let one = HitLoads::walk_call(
        LoadsBefore::none(),
        run,
        reads(&[(1, &[0]), (1, &[1, 0]), (1, &[])]),
        parsed,
        |_, _| 0,
        (&held, NO_HOLDER_LINES),
        (false, true),
    )
    .0;
    assert!(one.scoped.split && one.scoped.unsure.is_empty());
    let thrown: Vec<_> = one
        .made()
        .iter()
        .map(|made| (made.at, made.thrown))
        .collect();
    assert_eq!(thrown, [(1, Some(0)), (2, None)]);
    assert_eq!(one.scope_of(1), 0);
    let entry = one.entry_in(1, 0).flatten().copied().unwrap_or_default();
    assert_eq!(entry.written.flatten().map(|(holder, _)| holder), Some(h));
    assert!(one.read_alone_in(1, 0));
}

/// The scopes and holders that `HitLoads::record_scopes` gives for subject `key` of the reports
/// `reports`.
fn record_scopes(
    loads: &HitLoads,
    key: usize,
    reports: std::ops::Range<usize>,
) -> Vec<(Option<u32>, Option<DbSequence>)> {
    loads
        .record_scopes(key, reports)
        .map(|scope| {
            (
                scope.scope(),
                scope.written_holder(key).map(|(holder, _)| holder),
            )
        })
        .collect()
}

// (g) The answers in which the checks make a subject's record (hlb step 2b-1): the call's record
// for a call of one scope and for a subject that no scope holds an entry for; one of each scope
// that reads it, but for a scope whose batch finds it as a query and a scope without an entry
// where the call writes the holder; the call's record where no scope is left.
#[test]
fn a_subjects_record_is_checked_in_each_scope_that_reads_it() {
    let holder = holder_load(1, 1);
    let h = DbSequence::of_unrestricted(1);
    let mut one = writing_loads();
    one.show(0, holder);
    one.note_shown(0, holder, &Default::default());
    assert_eq!(record_scopes(&one, 0, 0..3), [(None, Some(h))]);
    // (a): sequence 1's record in the first scope, the subject's own in the second.
    let mut loads = writing_loads();
    loads.show(0, holder);
    loads.note_shown(0, holder, &Default::default());
    loads.next_scope(1);
    loads.note_own(0, HitLoad::Loaded, &own_subject());
    loads.scoped.end = 2;
    assert_eq!(
        record_scopes(&loads, 0, 0..2),
        [(Some(0), Some(h)), (Some(1), None)]
    );
    assert_eq!(record_scopes(&loads, 7, 0..2), [(None, None)]);
    loads = loads.finding(&[(1, 0)]);
    assert_eq!(record_scopes(&loads, 0, 0..2), [(Some(0), Some(h))]);
    loads = loads.finding(&[(0, 0)]);
    assert_eq!(record_scopes(&loads, 0, 0..2), [(None, None)]);
    // The holder in the first scope; the second's loads never read the subject.
    let mut loads = writing_loads();
    loads.show(0, holder);
    loads.note_shown(0, holder, &Default::default());
    loads.next_scope(1);
    loads.note_own(4, HitLoad::Loaded, &own_subject());
    loads.scoped.end = 2;
    assert!(loads.writes_shown_records(0));
    assert_eq!(record_scopes(&loads, 0, 0..2), [(Some(0), Some(h))]);
    assert_eq!(record_scopes(&loads, 0, 1..2), [(None, Some(h))]);
}

// (h) A scope's view of the answers (`ScopeLoads`) against the call's record (`merged`).
#[test]
fn a_scopes_answers_differ_from_the_calls_record_where_its_scopes_differ() {
    let holder = holder_load(1, 1);
    let mut loads = writing_loads();
    loads.show(0, holder);
    loads.note_shown(0, holder, &Default::default());
    loads.next_scope(1);
    loads.note_own(0, HitLoad::Loaded, &own_subject());
    loads.scoped.end = 2;
    let h = DbSequence::of_unrestricted(1);
    let (first, second, call) = (loads.in_report(0), loads.in_report(1), loads.merged());
    assert_eq!(
        (first.scope(), second.scope(), call.scope()),
        (Some(0), Some(1), None)
    );
    assert_eq!(first.written_holder(0), Some((h, 1)));
    assert_eq!(second.written_holder(0), None);
    assert_eq!(call.written_holder(0), None);
    assert_eq!(first.load(0), HitLoad::Shown(holder));
    assert_eq!(second.load(0), HitLoad::Loaded);
    assert_eq!(call.load(0), HitLoad::Shown(holder));
    assert_eq!(first.load_seen(0, true), (HitLoad::Loaded, true));
    assert_eq!(first.read_alone(0), loads.read_alone_in(0, 0));
    assert_eq!(first.anchored_row(0), loads.anchored_row_in(0, 0));
    assert_eq!(first.described_line(0), loads.described_line_in(0, 0));
    assert_eq!(first.loaded_for_id(0), loads.loaded_for_id_in(0, 0));
    // A call of one scope: each report's view is the call's record.
    let mut one = writing_loads();
    one.show(0, holder);
    one.note_shown(0, holder, &Default::default());
    assert_eq!(
        one.in_report(1).written_holder(0),
        one.merged().written_holder(0)
    );
    assert_eq!(one.in_report(1).load(0), one.merged().load(0));
}

/// The walk of reports `reports` (one by one, of the query batch and the keys given) of the
/// subjects A (`gb|AA000001.1|`, sequence 0) and B (`gb|BB000001.1|`, sequence 1, with A's id on
/// its second line), in a run that keeps one scope where `keeps_scope`.
/// The walk of the reports `reports` (batch, keys) of A and B, with the scopes' records
/// (`HitLoads::of_noted`'s), or the call's alone where `call_only` (`RunLoads::loads`' form).
fn walk_of_a_and_b_in(
    reports: &[(usize, &[usize])],
    keeps_scope: bool,
    call_only: bool,
) -> HitLoads {
    walk_of_a_and_b_by(reports, (keeps_scope, call_only), &CallReads::default())
}

/// [`walk_of_a_and_b_in`] of the call `call` (a held one: `CallReads::held`).
fn walk_of_a_and_b_by(
    reports: &[(usize, &[usize])],
    (keeps_scope, call_only): (bool, bool),
    call: &CallReads,
) -> HitLoads {
    let a = sequence(vec![gb("AA000001", 1)], 0);
    let b = lines(vec![vec![gb("BB000001", 1)], vec![gb("AA000001", 1)]])
        .in_database(DbSequence::of_unrestricted(1));
    walk_of_subjects(&[a, b], reports, (keeps_scope, call_only), call)
}

/// [`walk_of_a_and_b_by`] of the subjects `subjects` (the keys of `reports` index them).
fn walk_of_subjects(
    subjects: &[ParsedSubject],
    reports: &[(usize, &[usize])],
    (keeps_scope, call_only): (bool, bool),
    call: &CallReads,
) -> HitLoads {
    let parsed = |key: usize| subjects.get(key);
    let reports = reports.iter().map(|&(batch, keys)| {
        (
            ReportRead {
                one_by_one: true,
                batch: Some(batch),
                prefetch_fails: false,
            },
            keys.iter().map(|&key| Some(key)).collect::<Vec<_>>(),
        )
    });
    HitLoads::walk_call(
        LoadsBefore::none(),
        Some(RunThrow {
            keeps_scope,
            ..RunThrow::every_row(AfterThrow::EndsReport)
        }),
        reports,
        parsed,
        |_, _| 0,
        (call, NO_HOLDER_LINES),
        (false, !call_only),
    )
    .0
}

/// [`walk_of_a_and_b_in`] with the scopes' records.
fn walk_of_a_and_b(reports: &[(usize, &[usize])], keeps_scope: bool) -> HitLoads {
    walk_of_a_and_b_in(reports, keeps_scope, false)
}

/// Whether every answer of the scope of each report of `reports` is the call's ([`HitLoads`]'s
/// per-subject answers) for the subjects `keys`.
fn scopes_answer_as_the_call(loads: &HitLoads, reports: usize, keys: &[usize]) -> bool {
    (0..reports).all(|report| {
        keys.iter().all(|&key| {
            loads.load_in(report, key) == loads.load(key)
                && loads.written_holder_in(report, key) == loads.written_holder(key)
                && loads.writes_shown_records_in(report, key) == loads.writes_shown_records(key)
                && loads.read_alone_in(report, key) == loads.read_alone(key)
                && loads.loaded_for_id_in(report, key) == loads.loaded_for_id(key)
                && loads.described_line_in(report, key) == loads.described_line(key)
                && loads.describes_thrown_in(report, key) == loads.describes_thrown(key)
                && loads.anchored_row_in(report, key) == loads.anchored_row(key)
        })
    })
}

// (c), (d) A call of one batch, or one whose run keeps one scope (outfmt 5), has one scope: no
// scope's record is kept, and every report's answers are the call's.
#[test]
fn a_call_of_one_scope_keeps_no_scope_record() {
    let one_batch = walk_of_a_and_b(&[(0, &[1, 0]), (0, &[0])], false);
    let kept = walk_of_a_and_b(&[(0, &[1, 0]), (1, &[0])], true);
    for loads in [&one_batch, &kept] {
        assert!(!loads.scoped.split && loads.scoped.entries.is_empty());
        assert!(loads.scoped.scopes.is_empty() && loads.scoped.own.is_empty());
        assert_eq!(loads.scoped.scopes.capacity(), 0);
        assert_eq!((loads.scope_of(0), loads.scope_of(1)), (0, 0));
        assert_eq!(loads.scopes_of(0).collect::<Vec<_>>(), [0]);
        assert_eq!(loads.scope_reports(0), 0..2);
        assert!(scopes_answer_as_the_call(loads, 2, &[0, 1]));
    }
    // A's load by its id finds B, which registered it.
    assert!(matches!(one_batch.load(0), HitLoad::Shown(_)));
}

// The walk counts the scopes it empties: the reports of a second batch are of a second scope,
// and the first scope's entries are its record as it ended.
#[test]
fn a_walk_of_two_batches_keeps_a_record_of_each_scope() {
    let loads = walk_of_a_and_b(&[(0, &[1, 0]), (1, &[0])], false);
    assert!(loads.scoped.split);
    assert_eq!(loads.scoped.current, 1);
    assert_eq!(loads.scope_of(0), 0);
    let first = loads.load_in(0, 0);
    assert!(matches!(first, HitLoad::Shown(_)));
    assert_eq!(
        loads.written_holder_in(0, 0).map(|(holder, _)| holder),
        Some(DbSequence::of_unrestricted(1))
    );
    // B is its own in each scope.
    assert_eq!(loads.load_in(0, 1), HitLoad::Loaded);
    assert_eq!(loads.load_in(1, 1), HitLoad::Loaded);
    // A walk without the scopes' records (`RunLoads::loads`, review rv1 N2) keeps the call's alone.
    let call = walk_of_a_and_b_in(&[(0, &[1, 0]), (1, &[0])], false, true);
    assert!(!call.scoped.split && call.scoped.entries.is_empty());
    assert_eq!(call.scoped.scopes.capacity(), 0);
    assert_eq!(call.load(0), loads.load(0));
    assert!(scopes_answer_as_the_call(&call, 2, &[0, 1]));
}

// Line DBID hlb step 2d-1 (D-2d-1): a held report (`CallReads::held`, psiblast's XML2 and JSON)
// is of the scope of its making, not of its arrival. NCBI makes query k's report at query k+1's
// arrival, after `ResetScopeHistory` and that batch's prefetch, and the last at the epilog in a
// scope of its own (psiblast_app.cpp:509-517, blast_format.cpp:2358-2399); the loader's `m_Ids`
// stay (bdbloader.cpp:379-387). The q12 and q21 tests are NCBI 2.17.0's `psiblast -db "lkH lkS
// lkT" -query lk_q12.faa` (`lk_q21.faa`) `-num_iterations 1 -outfmt 16` with
// PRE_FETCH_SEQS_LIMIT=0 (the databases and queries in tests/db_search/multidb, Shape A of line
// DBID hlb 2d): H, S and T ([`placed_subjects`]); q1's `Hit`s are H, S and T, q2's T, S and H.

/// A held call whose last report is made at the epilog, in a scope of its own or not.
fn held_call(epilog_in_scope: bool) -> CallReads {
    CallReads {
        held: true,
        epilog: true,
        epilog_in_scope,
        ..CallReads::default()
    }
}

/// [`walk_of_a_and_b_by`] of a held call whose epilog makes the last report in a scope of its own.
fn held_walk_of_a_and_b(reports: &[(usize, &[usize])]) -> HitLoads {
    walk_of_a_and_b_by(reports, (false, false), &held_call(false))
}

/// [`walk_of_subjects`] of H, S and T ([`placed_subjects`]) in a held call whose epilog makes the
/// last report in a scope of its own (`held`), or in a call that is not held.
fn walk_of_h_s_t(reports: &[(usize, &[usize])], held: bool) -> HitLoads {
    let call = if held {
        held_call(false)
    } else {
        CallReads::default()
    };
    walk_of_subjects(&placed_subjects(), reports, (false, false), &call)
}

/// Whether the answer `load` gives the record of `holder`.
fn shows(load: HitLoad, holder: DbSequence) -> bool {
    matches!(load, HitLoad::Shown(shown) if shown.holder() == Some(holder))
}

// Shape A q12: q1's report (H, S, T) is made at q2's arrival, in batch 2's scope, where H's
// `Hit` loads H's Bioseq first: S writes H's record, T S's; q2's report (T, S, H) at the epilog,
// where T's `Hit` loads S's Bioseq first: S writes its own (NCBI: Query_1 writes H, H, S;
// Query_2 S, S, H). The arrival map gave H's record for S to q2's report (defect D2 of line DBID
// hlb 2d).
#[test]
fn a_held_report_is_of_the_scope_of_its_making_q12() {
    let [h, s, _] = [0, 1, 2].map(DbSequence::of_unrestricted);
    let reports: [(usize, &[usize]); 2] = [(0, &[0, 1, 2]), (1, &[2, 1, 0])];
    let loads = walk_of_h_s_t(&reports, true);
    assert!(loads.scoped.split);
    assert_eq!((loads.scope_of(0), loads.scope_of(1)), (1, 2));
    assert_eq!(
        (
            loads.scope_reports(0),
            loads.scope_reports(1),
            loads.scope_reports(2)
        ),
        (0..0, 0..1, 1..2)
    );
    // Query_1: H's own record for H, H's for S, S's for T.
    assert_eq!(loads.load_in(0, 0), HitLoad::Loaded);
    assert!(shows(loads.load_in(0, 1), h));
    assert_eq!(
        loads.written_holder_in(0, 1).map(|(holder, _)| holder),
        Some(h)
    );
    assert!(shows(loads.load_in(0, 2), s));
    // Query_2: S's record for T, S's own for S, H's own for H.
    assert!(shows(loads.load_in(1, 2), s));
    assert_eq!(loads.load_in(1, 1), HitLoad::Placed);
    assert_eq!(loads.written_holder_in(1, 1), None);
    assert_eq!(loads.load_in(1, 0), HitLoad::Loaded);
    assert_eq!(
        record_scopes(&loads, 1, 0..2),
        [(Some(1), Some(h)), (Some(2), None)]
    );
    // The same reports not held keep the arrival map: each report is of its batch's scope, where
    // its `Hit`s load at its arrival.
    let arrival = walk_of_h_s_t(&reports, false);
    assert!(arrival.scoped.split);
    assert_eq!((arrival.scope_of(0), arrival.scope_of(1)), (0, 1));
    assert_eq!(
        (arrival.scope_reports(0), arrival.scope_reports(1)),
        (0..1, 1..2)
    );
    assert!(shows(arrival.load_in(0, 1), h));
    assert_eq!(arrival.load_in(1, 1), HitLoad::Placed);
}

// Shape A q21: q2's report (T, S, H) is made at q1's arrival, in batch 2's scope, where T's
// `Hit` loads S's Bioseq first: S writes its own; q1's report (H, S, T) at the epilog, where H's
// `Hit` loads H's Bioseq first: S writes H's record (NCBI: Query_1 writes S, S, H; Query_2 H, H,
// S). The arrival map gave the epilog's scope no report, so no check saw H's record for S and the
// writer's guard failed (defect D1).
#[test]
fn a_held_report_is_of_the_scope_of_its_making_q21() {
    let [h, s, _] = [0, 1, 2].map(DbSequence::of_unrestricted);
    let loads = walk_of_h_s_t(&[(0, &[2, 1, 0]), (1, &[0, 1, 2])], true);
    assert!(loads.scoped.split && loads.scoped.unsure.is_empty());
    assert_eq!((loads.scope_of(0), loads.scope_of(1)), (1, 2));
    assert_eq!(
        (loads.scope_reports(1), loads.scope_reports(2)),
        (0..1, 1..2)
    );
    // Query_1: S's record for T, S's own for S, H's own for H.
    assert!(shows(loads.load_in(0, 2), s));
    assert_eq!(loads.load_in(0, 1), HitLoad::Placed);
    assert_eq!(loads.written_holder_in(0, 1), None);
    assert_eq!(loads.load_in(0, 0), HitLoad::Loaded);
    // Query_2: H's own record for H, H's for S, S's for T.
    assert_eq!(loads.load_in(1, 0), HitLoad::Loaded);
    assert!(shows(loads.load_in(1, 1), h));
    assert_eq!(
        loads.written_holder_in(1, 1).map(|(holder, _)| holder),
        Some(h)
    );
    assert!(shows(loads.load_in(1, 2), s));
    assert_eq!(
        record_scopes(&loads, 1, 0..2),
        [(Some(1), None), (Some(2), Some(h))]
    );
    // The call's record writes no holder for S (S was read as itself before): the scope's does.
    assert_eq!(loads.written_holder(1), None);
}

// A held call of one batch: unsplit where the epilog makes the last report in the batch's scope;
// else the reports before the last are of the first scope (made at the arrivals in it), the last
// of the epilog's.
#[test]
fn a_held_call_of_one_batch_splits_only_at_an_epilog_of_its_own_scope() {
    let reports: [(usize, &[usize]); 2] = [(0, &[0, 1]), (0, &[1, 0])];
    let kept = walk_of_a_and_b_by(&reports, (false, false), &held_call(true));
    assert!(!kept.scoped.split && kept.scoped.entries.is_empty());
    assert_eq!(kept.scoped.scopes.capacity(), 0);
    assert_eq!((kept.scope_of(0), kept.scope_of(1)), (0, 0));
    assert_eq!(kept.scope_reports(0), 0..2);
    let own = held_walk_of_a_and_b(&reports);
    assert!(own.scoped.split);
    assert_eq!((own.scope_of(0), own.scope_of(1)), (0, 1));
    assert_eq!((own.scope_reports(0), own.scope_reports(1)), (0..1, 1..2));
    assert_eq!(own.load_in(0, 0), HitLoad::Loaded);
    assert!(matches!(own.load_in(1, 0), HitLoad::Shown(_)));
}

// A held call notes its scopes as the arrival map does (`CallScopes::scopes`): none where no scope
// after the first holds an entry (psiblast's XML2 and JSON of several queries whose `Hit`s load
// their own Bioseqs), else from the first making's scope that holds one, so that the reports of
// the scopes before map to the first scope, which holds none.
#[test]
fn a_held_call_notes_its_scopes_from_the_first_that_holds_an_entry() {
    let scopes_of = |loads: &HitLoads| (0..3).map(|at| loads.scope_of(at)).collect::<Vec<_>>();
    let own: [(usize, &[usize]); 3] = [(0, &[0]), (1, &[0]), (2, &[0])];
    let loads = held_walk_of_a_and_b(&own);
    assert!(loads.scoped.split && loads.scoped.entries.is_empty());
    assert_eq!(loads.scoped.scopes.capacity(), 0);
    assert_eq!(scopes_of(&loads), [0, 0, 0]);
    assert_eq!(loads.scope_reports(0), 0..3);
    assert!((0..3).all(|at| loads.load_in(at, 0) == HitLoad::Loaded));
    // The last report, made at the epilog in a scope of its own (3), loads B's Bioseq first, which
    // registers A's Seq-id: A's `Hit` writes B's record there alone.
    let last: [(usize, &[usize]); 3] = [(0, &[0]), (1, &[0]), (2, &[1, 0])];
    let loads = held_walk_of_a_and_b(&last);
    assert_eq!(loads.scoped.scopes, [(2, 3)]);
    assert_eq!(scopes_of(&loads), [0, 0, 3]);
    assert_eq!(
        (loads.scope_reports(0), loads.scope_reports(3)),
        (0..2, 2..3)
    );
    assert_eq!(loads.load_in(1, 0), HitLoad::Loaded);
    assert!(matches!(loads.load_in(2, 0), HitLoad::Shown(_)));
}

// The copies of a record that load one Bioseq join their rows in each scope's record: a join
// that the call's record made in an earlier scope is made again in the later one, and a join of
// a later scope is not the earlier scope's (`HitLoads::join_copies`).
#[test]
fn copies_join_their_rows_in_each_scope() {
    let mut loads = HitLoads::default();
    loads.join_copies(5, 3);
    loads.next_scope(1);
    loads.join_copies(5, 3);
    loads.join_copies(7, 6);
    loads.scoped.end = 2;
    assert_eq!(loads.anchored_row(5), Some(Some(3)));
    assert_eq!(loads.anchored_row_in(0, 5), Some(Some(3)));
    assert_eq!(loads.anchored_row_in(1, 5), Some(Some(3)));
    assert_eq!(loads.anchored_row(7), Some(Some(6)));
    assert_eq!(loads.anchored_row_in(0, 7), None);
    assert_eq!(loads.anchored_row_in(1, 7), Some(Some(6)));
    assert_eq!(loads.scopes_of(5).collect::<Vec<_>>(), [0, 1]);
}

// Line WPUB SORT26: the rows (`HitLoads::rows`) and each scope's record (`CallScopes::entries`)
// are maps whose order is their hasher's; every walk over them rewrites a row by its own value
// and a renaming gives distinct keys, so each set of joined copies takes its least subject's row
// in the call's record and in each scope's, whichever order the copies come in, and keeps it
// renamed (`HitLoads::join_copies`, `HitLoads::renamed`).
#[test]
fn joined_rows_take_the_least_copy_s_row_in_any_join_order() {
    // Forty subjects in four sets of ten, each joined to the one before it in its set.
    let pairs: Vec<(usize, usize)> = (0..40)
        .filter(|key| key % 10 != 0)
        .map(|key| (key, key - 1))
        .collect();
    let joined = || (0..40).filter(|key| key % 10 != 0);
    let least = |key: usize| key - key % 10;
    let mut reversed = pairs.clone();
    reversed.reverse();
    for copies in [&pairs, &reversed] {
        let mut loads = HitLoads::default();
        loads.next_scope(1);
        for &(key, row) in copies {
            loads.join_copies(key, row);
        }
        loads.scoped.end = 2;
        for key in joined() {
            let row = Some(Some(least(key)));
            assert_eq!(loads.anchored_row(key), row, "{key}");
            assert_eq!(loads.anchored_row_in(1, key), row, "{key}");
        }
        let renamed = loads.renamed(|key| Some(key + 100));
        for key in joined() {
            let row = Some(Some(least(key) + 100));
            assert_eq!(renamed.anchored_row(key + 100), row, "{key}");
            assert_eq!(renamed.anchored_row_in(1, key + 100), row, "{key}");
        }
    }
}

/// The batch test that the walks made before line PAUD SIS-1 (the oracle of `batch_end`): whether
/// the reports `one` and `other` (`other` after `one`) of `reports` are of one query batch, the
/// reports between rescanned at each ask.
fn same_batch_oracle(reports: &[(ReportRead, ReportKeys)], one: usize, other: usize) -> bool {
    let batch = reports[one].0.batch;
    reports[one + 1..=other]
        .iter()
        .all(|(read, _)| read.batch.is_none() || read.batch == batch)
}

/// Reports with the batches `batches`, each read one by one where `one_by_one` says so.
fn batch_reports(batches: &[Option<usize>], one_by_one: &[bool]) -> Vec<(ReportRead, ReportKeys)> {
    batches
        .iter()
        .zip(one_by_one)
        .map(|(&batch, &one_by_one)| {
            (
                ReportRead {
                    one_by_one,
                    batch,
                    prefetch_fails: false,
                },
                ReportKeys::Entries(Vec::new()),
            )
        })
        .collect()
}

/// Where the walks of `HitLoads::after_in` and `HitLoads::unordered` prefetch (the report, and
/// the reports of its prefetch set), the run ended from report `ended` on: with the old rescan
/// (`same_batch_oracle`, `take_while`) and with `batch_end`.
fn prefetch_points(
    reports: &[(ReportRead, ReportKeys)],
    ended: usize,
) -> (Vec<(usize, Vec<usize>)>, Vec<(usize, Vec<usize>)>) {
    let mut old = Vec::new();
    let mut prefetched: Option<usize> = None;
    for report in 0..reports.len() {
        if reports[report].0.one_by_one || report >= ended {
            continue;
        }
        if prefetched.is_none_or(|first| !same_batch_oracle(reports, first, report)) {
            prefetched = Some(report);
            let set = (report..reports.len())
                .take_while(|&at| at == report || same_batch_oracle(reports, report, at))
                .collect();
            old.push((report, set));
        }
    }
    let mut new = Vec::new();
    let mut prefetched: Option<(usize, usize)> = None;
    for report in 0..reports.len() {
        if reports[report].0.one_by_one || report >= ended {
            continue;
        }
        if prefetched.is_none_or(|(_, end)| report >= end) {
            let end = batch_end(reports, report);
            prefetched = Some((report, end));
            new.push((report, (report..end).collect()));
        }
    }
    (old, new)
}

// Line PAUD SIS-1: `batch_end` gives, in one pass, what the walks' rescan of the reports between
// a batch's first report and each later one gave: a later report is of the batch exactly where
// it comes before the end (a report that names no batch is of the batch before; where the first
// names none, only reports that name none follow it; a batch that comes back later is another
// run of reports), and the walks prefetch at the same reports with the same sets, also where
// reports read one by one (whose test the walks skip) or the run's end come between.
#[test]
fn batch_end_gives_what_the_rescan_of_the_reports_between_gave() {
    let check = |batches: &[Option<usize>], one_by_one: &[bool]| {
        let reports = batch_reports(batches, one_by_one);
        for first in 0..reports.len() {
            let end = batch_end(&reports, first);
            assert!(first < end && end <= reports.len(), "{batches:?} {first}");
            for at in first + 1..reports.len() {
                assert_eq!(
                    at < end,
                    same_batch_oracle(&reports, first, at),
                    "{batches:?} {first} {at}"
                );
            }
            let old: Vec<usize> = (first..reports.len())
                .take_while(|&at| at == first || same_batch_oracle(&reports, first, at))
                .collect();
            assert_eq!(old, (first..end).collect::<Vec<_>>(), "{batches:?} {first}");
        }
        for ended in 0..=reports.len() {
            let (old, new) = prefetch_points(&reports, ended);
            assert_eq!(old, new, "{batches:?} {one_by_one:?} {ended}");
        }
    };
    let edges: [&[Option<usize>]; 9] = [
        &[],
        &[None],
        &[Some(0)],
        &[None, None, None],
        &[None, Some(0), None, Some(0)],
        &[Some(0), None, None, Some(1), None, Some(0), Some(0)],
        &[Some(2), Some(2), Some(1), Some(1), Some(2), None],
        &[Some(0), Some(1), Some(0), Some(1)],
        &[Some(3), None, Some(3), None, Some(4), None, None, Some(3)],
    ];
    for batches in edges {
        check(batches, &vec![false; batches.len()]);
        // Every other report read one by one, from the first or the second.
        for phase in 0..2 {
            let one_by_one: Vec<bool> = (0..batches.len()).map(|at| at % 2 == phase).collect();
            check(batches, &one_by_one);
        }
    }
    // Random runs: xorshift64, a fixed seed.
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    for _ in 0..2000 {
        let len = (next() % 20) as usize;
        let batches: Vec<Option<usize>> = (0..len)
            .map(|_| match next() % 6 {
                0 | 1 => None,
                n => Some((n - 2) as usize),
            })
            .collect();
        let one_by_one: Vec<bool> = (0..len).map(|_| next() % 4 == 0).collect();
        check(&batches, &one_by_one);
    }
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

// Line DBID item s7sort (probes `blastdb-ids-20261021/R/ad73/s7sort/p/`, blastp, blastn, blastx,
// tblastn and tblastx): a batch that reads one by one with a pairwise report that sorts its hits
// (`-sorthits` 1 to 4) reads each query's records in the sorted order, the queries in theirs; the
// other reports (none, `-sorthits 0`, `-sorthsps` alone) and a batch that prefetches leave the
// order to the Seq-aligns'. In the sorted order, `pir||ABCD` read before `pir|ABCD|` is found by
// it (b1s3: refused); `pir|ABCD|` first finds nothing after it (b1s1, b2s3: NCBI's bytes).
#[test]
fn a_pairwise_report_that_sorts_its_hits_reads_them_in_the_sorted_order() {
    use crate::report::hit_sort::ReportSort;
    use crate::report::pairwise::PairwiseReading;
    let reading = |hits: Option<u8>, hsps: Option<u8>| PairwiseReading {
        sort: ReportSort { hits, hsps },
        joining_sorts: [None; 2],
        shown: Shown {
            descriptions: 500,
            alignments: 250,
        },
    };
    // Query 0 reads subjects 3 then 1, query 1 reads 0, query 2 reads 2 then 3; the Seq-aligns'
    // order is 1, 3, 0, 3, 2.
    let order = |query: usize| match query {
        0 => vec![3, 1],
        1 => vec![0],
        _ => vec![2, 3],
    };
    let seq_aligns = [1, 3, 0, 3, 2];
    let mut asked = Vec::new();
    let reads = SeqAlignReads::of_batch(
        Some(reading(Some(1), None)),
        true,
        0..3,
        seq_aligns,
        |query, read| {
            asked.push(query);
            assert_eq!(read, reading(Some(1), None));
            let hits: Vec<Vec<usize>> = order(query).into_iter().map(|s| vec![s]).collect();
            Ok(PairwiseReads {
                described: (0..hits.len()).map(|hit| (hit, 0)).collect(),
                hits,
                aligned: 0,
            })
        },
    )
    .unwrap();
    assert_eq!(asked, [0, 1, 2]);
    assert_eq!(reads.iter().collect::<Vec<_>>(), [3, 1, 0, 2, 3]);
    for (unsorted, one_by_one) in [
        (None, true),
        (Some(reading(None, None)), true),
        (Some(reading(Some(0), None)), true),
        (Some(reading(None, Some(3))), true),
        (Some(reading(Some(2), None)), false),
    ] {
        assert_eq!(
            SeqAlignReads::of_batch(unsorted, one_by_one, 0..3, seq_aligns, |_, _| {
                unreachable!("{unsorted:?} {one_by_one}")
            })
            .unwrap(),
            SeqAlignReads::of_report(seq_aligns),
            "{unsorted:?} {one_by_one}"
        );
    }
    let error = SeqAlignReads::of_batch(Some(reading(Some(4), None)), true, 0..1, [0], |_, _| {
        Err(anyhow::anyhow!("read order"))
    });
    assert!(error.is_err());
    // The refusal takes the reads in that order, and the error of making them.
    let pir_acc = believed(vec![ParsedSeqId::Pir(crate::seqid::model::TextseqId {
        accession: Some(b"ABCD".to_vec()),
        ..Default::default()
    })]);
    let pir_name = believed(vec![name_alone(ParsedSeqId::Pir, "ABCD")]);
    let records = [Some(&pir_acc), Some(&pir_name)];
    let refuse = |reads: anyhow::Result<SeqAlignReads>| {
        refuse_weak_batches(
            &records,
            RecordLookups::PrefetchOff,
            ArchiveListing::own(),
            &mut RecordHits::default(),
            [(true, reads)],
            "BLASTP",
        )
    };
    assert!(refuse(Ok(SeqAlignReads::of_report([0, 1]))).is_ok());
    assert!(refuse(Ok(SeqAlignReads::of_report([1, 0]))).is_err());
    assert_eq!(refuse(error).unwrap_err().to_string(), "read order");
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1743-1766
// Line DBID item s7sort, review 1 S1 (`blastdb-ids-20261021/R/ad115/s7sort/rv1/review.md`): the
// sorted reads join two `-subject` records whose Seq-align ids match (S7's `emb||LOCUSY x` and
// `gb||LOCUSY y`, other definition lines) in one hit, as the writer joins them
// (`rank_search_joins`) and NCBI's sort does (consecutive Seq-aligns whose ids match,
// `HspListToHitList`): the hit reads the first at its description line, which loads its hit's first
// Seq-align id alone (showdefline.cpp:1096-1127), and the second at its alignments, after every
// line, wherever the sort puts the hit. Joined as
// copies only (`rank_joins_as_copy`, before the sort and in the reread), the two would be two
// hits that `-sorthits 3` puts apart.
#[test]
fn the_sorted_reads_join_matching_subject_records_as_the_writer_does() {
    use crate::report::hit_sort::{HspScores, ReportSort};
    use crate::report::pairwise::{PairwiseHit, PairwiseReading};
    use crate::report::x_pairwise_par::{writer_reads, QueryGroup};
    let record =
        |kind: fn(crate::seqid::model::TextseqId) -> ParsedSeqId, name: &str, title: &[u8]| {
            Some(std::sync::Arc::new(ParsedSubject::of_record(
                &believed(vec![name_alone(kind, name)]),
                title,
            )))
        };
    let parsed = vec![
        record(ParsedSeqId::Embl, "LOCUSY", b"x"),
        record(ParsedSeqId::Genbank, "LOCUSY", b"y"),
        record(ParsedSeqId::Genbank, "MIDDLE", b"z"),
    ];
    assert!(rank_joins_in_hit(&parsed, 0, 1));
    assert!(!rank_joins_as_copy(&parsed, 0, 1));
    assert!(!rank_joins_in_hit(&parsed, 1, 2));
    // The Seq-aligns in E-value order: subject 0 (50 % identity), 1 (100 %), 2 (80 %).
    let rows: Vec<PairwiseHit> = [
        (0u32, 90.0, 1e-20, 5u32),
        (1, 60.0, 1e-10, 10),
        (2, 30.0, 1e-5, 8),
    ]
    .into_iter()
    .map(|(s_idx, bit_score, e_value, num_ident)| {
        PairwiseHit::from(crate::common::Hit {
            identity: f64::from(num_ident) * 10.0,
            length: 10,
            mismatch: 10 - i64::from(num_ident),
            gapopen: 0,
            q_start: 1,
            q_end: 10,
            s_start: 1,
            s_end: 10,
            e_value,
            bit_score,
            num_ident: num_ident as usize,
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
            num_positives: num_ident as usize,
        })
    })
    .collect();
    let in_hit = rank_search_joins(&parsed);
    let as_copy =
        |previous: u32, s_idx: u32| rank_joins_as_copy(&parsed, previous as usize, s_idx as usize);
    for hits in 1..=4 {
        let reading = PairwiseReading {
            sort: ReportSort {
                hits: Some(hits),
                hsps: None,
            },
            joining_sorts: [None; 2],
            shown: Shown {
                descriptions: 500,
                alignments: 250,
            },
        };
        let model = |joins: &dyn Fn(u32, u32) -> bool| {
            SeqAlignReads::of_batch(Some(reading), true, 0..1, [0, 1, 2], |_, reading| {
                Ok(QueryGroup::read_order(
                    rows.iter().map(|row| (row.hit.s_idx, row)),
                    |row| HspScores::of(row),
                    joins,
                    crate::report::x_pairwise_par::SortReread::BY_SUBJECTS,
                    reading,
                    false,
                    None,
                ))
            })
            .unwrap()
            .iter()
            .collect::<Vec<_>>()
        };
        let reads = model(&in_hit);
        assert_eq!(
            reads,
            writer_reads(&rows, in_hit, reading, false, None).subjects(),
            "-sorthits {hits}"
        );
        // The two hits' lines read the first Seq-align's id of each, then the alignments the
        // joined hit's other record.
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1549-1556
        // `-sorthits 3` sorts the HSPs inside the hits that it compares too, by percent identity: 1
        // (100 %) stands before 0 (50 %), whose hit's percent identity, that of its best-scoring
        // HSP, puts it after 2 (80 %).
        let expected = if hits == 3 { [2, 1, 0] } else { [0, 2, 1] };
        assert_eq!(reads, expected, "-sorthits {hits}");
        if hits == 3 {
            assert_eq!(model(&as_copy), [1, 2, 0]);
        }
    }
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
