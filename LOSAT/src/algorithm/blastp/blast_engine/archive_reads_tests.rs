use super::*;
use crate::report::db_subject::FoundInstead;
use crate::seqid::model::TextseqId;
use crate::seqid::{BlastDefline, DeflineSet, ParsedSeqId};

fn text(accession: Option<&str>, name: Option<&str>, version: Option<i32>) -> TextseqId {
    TextseqId {
        name: name.map(|name| name.as_bytes().to_vec()),
        accession: accession.map(|accession| accession.as_bytes().to_vec()),
        release: None,
        version,
    }
}

/// `gb|ACC.v|`.
fn gb(accession: &str, version: i32) -> ParsedSeqId {
    ParsedSeqId::Genbank(text(Some(accession), None, Some(version)))
}

/// `ref|WP_...|`.
fn refseq(accession: &str) -> ParsedSeqId {
    ParsedSeqId::Other(text(Some(accession), None, Some(1)))
}

/// `sp|ACC.v|NAME`.
fn sp(accession: &str, name: &str) -> ParsedSeqId {
    ParsedSeqId::Swissprot(text(Some(accession), Some(name), Some(1)))
}

fn lines(lines: Vec<Vec<ParsedSeqId>>) -> ParsedSubject {
    ParsedSubject::new(DeflineSet {
        deflines: lines
            .into_iter()
            .map(|ids| BlastDefline {
                ids,
                ..BlastDefline::default()
            })
            .collect(),
        utf8: false,
    })
    .unwrap()
}

/// The read of the sequence `oid` of `subject`, which the first format's read gave and no load
/// posts for.
fn read(oid: u32, subject: &ParsedSubject) -> ReadKeys {
    ReadKeys::of(oid, Some(subject), false, false)
}

#[test]
fn subjects_without_parsed_ids_are_read_from_their_own_blobs() {
    let mut reads = ArchiveReads::new();
    assert!(reads.boundary(&[
        ReadKeys::of(3, None, false, false),
        ReadKeys::of(4, None, false, false)
    ]));
    assert!(
        reads.boundary(&[]),
        "no read at a boundary: nothing differs"
    );
}

#[test]
fn unique_ids_give_the_subjects_themselves() {
    let (a, b, c) = (
        lines(vec![vec![gb("AAA00001", 1)]]),
        lines(vec![vec![gb("BBB00001", 1)]]),
        lines(vec![vec![gb("CCC00001", 2)]]),
    );
    let mut reads = ArchiveReads::new();
    assert!(reads.boundary(&[read(0, &a), read(1, &b), read(2, &c)]));
}

/// `nr`'s `ref|WP_|` with the same sequence's other lines, and swissprot's
/// `sp|ACC.v|NAME`, merged: every accession and name is held by one sequence only.
#[test]
fn merged_deflines_of_nr_and_swissprot_say_same() {
    let nr = lines(vec![
        vec![refseq("WP_000001")],
        vec![refseq("WP_000002")],
        vec![gb("AAA00001", 1)],
    ]);
    let swiss = lines(vec![vec![sp("P12345", "NAMEA_HUMAN")]]);
    let other = lines(vec![
        vec![sp("Q99999", "NAMEB_HUMAN")],
        vec![gb("BBB00001", 1)],
    ]);
    let mut reads = ArchiveReads::new();
    assert!(reads.boundary(&[read(0, &nr), read(1, &swiss), read(2, &other)]));
}

/// A second subject whose loaded line holds a key of the first's id.
#[test]
fn another_subject_whose_loaded_line_holds_a_key_of_the_id_may_differ() {
    let first = lines(vec![vec![sp("P12345", "NAMEA_HUMAN")]]);
    // The loaded line of the second holds the first's id besides its own (its Seq-align id is
    // the first id of the line).
    let second = lines(vec![vec![
        sp("P55555", "NAMEB_HUMAN"),
        sp("P12345", "NAMEA_HUMAN"),
    ]]);
    assert!(ArchiveReads::new().boundary(&[read(0, &first)]));
    assert!(ArchiveReads::new().boundary(&[read(1, &second)]));
    assert!(!ArchiveReads::new().boundary(&[read(0, &first), read(1, &second)]));
}

/// A line other than the loaded one that holds the id's handle (the data loader's own index,
/// `Lines::Every`).
#[test]
fn another_subject_with_a_line_that_holds_the_handle_may_differ() {
    let first = lines(vec![vec![gb("AAA00001", 1)]]);
    let second = lines(vec![vec![gb("BBB00001", 1)], vec![gb("AAA00001", 1)]]);
    assert!(!ArchiveReads::new().boundary(&[read(0, &first), read(1, &second)]));
}

/// A weak match: the name alone of the first's id, held by another sequence.
#[test]
fn a_name_alone_id_of_another_subject_is_a_weak_match() {
    let first = lines(vec![vec![sp("P12345", "NAMEA_HUMAN")]]);
    let second = lines(vec![vec![ParsedSeqId::Swissprot(text(
        None,
        Some("NAMEA_HUMAN"),
        None,
    ))]]);
    assert!(!ArchiveReads::new().boundary(&[read(0, &first), read(1, &second)]));
}

/// The same sequence read for two queries is not another holder.
#[test]
fn a_subject_read_twice_is_its_own_holder() {
    let a = lines(vec![vec![gb("AAA00001", 1)], vec![gb("AAA00002", 1)]]);
    let mut reads = ArchiveReads::new();
    assert!(reads.boundary(&[read(5, &a), read(5, &a)]));
    assert!(reads.boundary(&[read(5, &a)]));
}

#[test]
fn two_sequences_with_the_same_id_may_differ() {
    let a = lines(vec![vec![gb("AAA00001", 1)]]);
    assert!(!ArchiveReads::new().boundary(&[read(0, &a), read(1, &a)]));
}

/// (c): the first format's read gave another sequence's letters.
#[test]
fn a_held_read_may_differ() {
    let a = lines(vec![vec![gb("AAA00001", 1)]]);
    assert!(!ArchiveReads::new().boundary(&[ReadKeys::of(0, Some(&a), true, false)]));
    assert!(!ArchiveReads::new().boundary(&[ReadKeys::of(0, None, true, false)]));
}

/// (d): a load that posts a text, or a UTF8String header at the lookup.
#[test]
fn a_load_that_posts_may_differ() {
    let a = lines(vec![vec![gb("AAA00001", 1)]]);
    assert!(!ArchiveReads::new().boundary(&[ReadKeys::of(0, Some(&a), false, true)]));
    assert!(!ArchiveReads::new().boundary(&[ReadKeys::of(0, None, false, true)]));
}

/// (b): the lookup gives another sequence, nothing, or fails; or an earlier call may hold the id.
#[test]
fn a_lookup_that_gives_another_sequence_may_differ() {
    let a = lines(vec![vec![gb("AAA00001", 1)]]);
    let found = a.clone().found_instead(Some(FoundInstead::Nothing));
    assert!(!ArchiveReads::new().boundary(&[read(0, &found)]));
    assert!(ArchiveReads::new().boundary(&[read(0, &a.clone().found_instead(None))]));
}

/// R carries across boundaries: a holder first read at boundary 1 makes a subject of boundary 2
/// differ, which alone it would not.
#[test]
fn the_reads_of_a_boundary_stay_in_r_for_the_next() {
    let first = lines(vec![vec![gb("AAA00001", 1)]]);
    let holder = lines(vec![vec![gb("BBB00001", 1)], vec![gb("AAA00001", 1)]]);
    let mut reads = ArchiveReads::new();
    assert!(reads.boundary(&[read(1, &holder)]));
    assert!(!reads.boundary(&[read(0, &first)]));
    assert!(ArchiveReads::new().boundary(&[read(0, &first)]));
}

/// R carries across the queries of a call (one `ArchiveReads`), and a "may differ" stays: the
/// archive runs alone from there.
#[test]
fn a_may_differ_stays_for_every_later_boundary() {
    let clean = lines(vec![vec![gb("CCC00001", 1)]]);
    let mut reads = ArchiveReads::new();
    assert!(!reads.boundary(&[ReadKeys::of(0, Some(&clean), true, false)]));
    assert!(!reads.boundary(&[read(1, &clean)]));
}

/// The whole boundary joins R before a subject is checked, so the order of the reads does not
/// matter.
#[test]
fn the_order_of_the_reads_of_a_boundary_does_not_matter() {
    let first = lines(vec![vec![gb("AAA00001", 1)]]);
    let second = lines(vec![vec![gb("BBB00001", 1)], vec![gb("AAA00001", 1)]]);
    assert!(!ArchiveReads::new().boundary(&[read(0, &first), read(1, &second)]));
    assert!(!ArchiveReads::new().boundary(&[read(1, &second), read(0, &first)]));
}

/// A giim id has a handle that depends on the other giim ids of the run: not known, so "may
/// differ".
#[test]
fn an_id_whose_handle_is_not_known_may_differ() {
    use crate::seqid::model::GiimportId;
    let giim = lines(vec![vec![ParsedSeqId::Giim(GiimportId {
        id: 77,
        db: None,
        release: None,
    })]]);
    assert!(!ArchiveReads::new().boundary(&[read(0, &giim)]));
}

/// The reads of a line apart of a query's rounds (`psi_round::ArchiveLines`): the line starts
/// from the first line's reads before the boundary that made its PSSM and judges its archives by
/// its own reads; where it ends, its reads join the first line's (`ArchiveReads::join`), so the
/// run's later queries, whose archives' runs read either line's subjects, prove "same" only where
/// no subject of either line holds a key of the read's id. A subject that both lines read is its
/// own holder, and the first line's verdict stays its own.
#[test]
fn a_line_apart_judges_by_its_own_reads_and_joins_the_first_lines() {
    let a = lines(vec![vec![gb("AAA00001", 1)]]);
    let b = lines(vec![vec![gb("BBB00001", 1)], vec![gb("AAA00001", 1)]]);
    let mut first = ArchiveReads::new();
    let mut apart = first.clone();
    assert!(first.boundary(&[read(0, &a)]));
    assert!(apart.boundary(&[read(1, &b)]));
    assert!(
        first.clone().boundary(&[read(0, &a)]),
        "the first line alone"
    );
    first.join(apart);
    assert!(
        !first.boundary(&[read(0, &a)]),
        "b, read apart, holds a's id"
    );
    let mut own = ArchiveReads::new();
    let mut own_apart = own.clone();
    assert!(own.boundary(&[read(5, &a)]));
    assert!(own_apart.boundary(&[read(5, &a)]));
    own.join(own_apart);
    assert!(
        own.boundary(&[read(5, &a)]),
        "one subject read in both lines"
    );
    let mut differing = ArchiveReads::new();
    assert!(!differing.boundary(&[read(0, &a), read(1, &a)]));
    let mut joined = ArchiveReads::new();
    joined.join(differing);
    assert!(joined.boundary(&[ReadKeys::of(9, None, false, false)]));
}
