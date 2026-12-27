use super::*;
use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};

/// The records of `fasta` read with `-parse_deflines`.
fn records(fasta: &str) -> Vec<FastaRecord> {
    let config = ReaderConfig::query("BLASTX", false, false).with_parse_deflines(true);
    let mut source = FastaInputSource::from_bytes(fasta.as_bytes(), config);
    let read = read_all(&mut source, &mut |_| Ok(())).unwrap();
    let blastx = |record: crate::blastinput::fasta_reader::FastaRecord| FastaRecord {
        sequence: record.seq().to_vec(),
        internal_id: record.local_id,
        title: record.title,
        lowercase_masks: Vec::new(),
        source: record.source,
        around: None,
        skipped: None,
    };
    read.into_iter().map(blastx).collect()
}

// Review RVPPOJ N2 (rows `db.ppn.bx.giname.*`): the view of a repeat holds the query's own Bioseq
// too where only the ids differ from the earlier record's, as `RepeatQuery::set_up_view` keeps it
// for the other programs' records: a sequence of the query's other id is found as it.
#[test]
fn a_repeats_view_is_its_own_bioseq_where_only_the_ids_differ() {
    let own = |later: &str| {
        let records = records(&format!(
            ">gi|77|gb|KCW91010.1|NMA t\nACGTAC\n>gi|77|gb|KCW91010.1| {later}\n"
        ));
        let repeat = RepeatQuery {
            past_end: None,
            first_input: 0,
            first_length: 6,
        };
        let mut view = records[1].clone();
        let first = HeldRecord::of(&records[0], false);
        set_up_repeat(&mut view, &first, repeat, 0);
        assert_eq!(view.believed(), records[0].believed());
        assert_eq!(view.query_ref().own_ids(), records[1].believed());
        view.query_ref().believed == records[1].believed()
    };
    assert!(own("t\nACGTAC"));
    assert!(!own("t\nACG"));
    assert!(!own("u\nACGTAC"));
}
