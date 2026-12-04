use super::records_joined_cut;
use crate::algorithm::blastp::hsp::{BlastpHitList, BlastpHspList};

/// The `-subject` records of `fasta` read with `-parse_deflines` for the tables (line DBID item s7v),
/// as `prefetch_call` gives them to `report_values`.
fn records(fasta: &[u8]) -> Vec<Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>> {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    let config = ReaderConfig::subject("BLASTP", true, false)
        .with_parse_deflines(true)
        .with_weak_subjects_answered(true);
    let mut source = FastaInputSource::from_bytes(fasta, config);
    let records = read_all(&mut source, &mut |_| Ok(())).unwrap();
    crate::report::db_subject::parsed_records(
        records
            .iter()
            .map(|record| (record.believed(), record.title.as_slice())),
        false,
    )
}

/// A query's hit list of the subjects `oids`, in that order.
fn hit_list(oids: &[u32]) -> Option<BlastpHitList> {
    let mut list = BlastpHitList::new(oids.len().max(1));
    list.hsplist_array = oids
        .iter()
        .map(|&oid| BlastpHspList {
            oid,
            query_index: 0,
            hsps: Vec::new(),
            best_evalue: 0.0,
        })
        .collect();
    list.hsplist_count = oids.len();
    Some(list)
}

// NCBI reference (598d8ae6): cited at `common::database::joined_cut` (`PruneSeqalign`)
#[test]
fn psiblast_cut_counts_following_matching_subject_records_as_one() {
    // gb|X| then gb|X.1| (one accession without and with a version), then an unrelated record.
    let parsed = records(b">gb|AAA00001| A\nACDE\n>gb|AAA00001.1| B\nACDE\n>lcl|rnd C\nACDE\n");
    assert_eq!(parsed.len(), 3);
    // NCBI keeps both records of the family at -max_target_seqs 1 (probe R/ad73/s7v/probe2 mts1),
    // and cuts the unrelated record that follows.
    assert_eq!(
        records_joined_cut(&[hit_list(&[0, 1, 2])], &parsed, 1),
        vec![2]
    );
    // The family's records apart: the second subject is another sequence.
    assert_eq!(
        records_joined_cut(&[hit_list(&[0, 2, 1])], &parsed, 1),
        vec![1]
    );
    // A list within the cut, and a query without hits, keep the cut itself.
    assert_eq!(
        records_joined_cut(&[hit_list(&[2]), None], &parsed, 1),
        vec![1, 1]
    );
    // emb||X after gb||X (one name under two types, item S7: s_u.fa).
    let parsed = records(b">gb||LOCUSZ X\nACDE\n>emb||LOCUSZ Y\nACDE\n");
    assert_eq!(
        records_joined_cut(&[hit_list(&[0, 1])], &parsed, 1),
        vec![2]
    );
}
