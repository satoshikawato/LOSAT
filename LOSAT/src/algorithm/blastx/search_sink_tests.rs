use super::*;
use crate::algorithm::blastx::{input::read_fasta, stage_c_tests::options};
use std::path::Path;

/// What the search gives its sink, in order.
struct Recorder {
    observed: bool,
    gapped: bool,
    /// The preliminary e-value.
    cutoff: f64,
    /// `chunk_start`, and each subject with its HSPs.
    calls: Vec<String>,
    /// The subjects of `subject`, chunk after chunk.
    oids: Vec<Vec<usize>>,
    purges: usize,
}

impl PreliminarySink for Recorder {
    fn x_wants_containment(&self) -> bool {
        self.observed
    }
    fn chunk_start(&mut self, chunk: &QueryChunk) -> Result<()> {
        self.calls.push(format!("chunk {:?}", chunk.range));
        self.oids.push(Vec::new());
        Ok(())
    }
    fn preliminary_purge(
        &mut self,
        _oid: usize,
        before: &[PreliminaryHsp],
        after: &[PreliminaryHsp],
    ) -> Result<()> {
        assert!(!before.is_empty() && !after.is_empty());
        self.purges += 1;
        Ok(())
    }
    fn subject(&mut self, oid: usize, hsps: Vec<Hsp>) -> Result<()> {
        assert!(!hsps.is_empty(), "subject {oid} without HSPs");
        for h in &hsps {
            assert!(h.num >= 1 && h.evalue <= self.cutoff, "{oid} {h:?}");
            assert_eq!(h.identity > 0 && h.bit_score > 0.0, !self.gapped, "{h:?}");
        }
        self.oids.last_mut().unwrap().push(oid);
        self.calls.push(format!("{oid} {hsps:?}"));
        Ok(())
    }
}

/// `length` letters of AP027131 from position 100,000, and the proteins of AP027131, AP027132 and
/// AP027133 (1,711) `copies` times.
fn inputs(length: usize, copies: usize) -> (Vec<FastaRecord>, Vec<FastaRecord>) {
    let read = |name: &str| {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fasta")
            .join(name);
        read_fasta(&path, false, false).unwrap()
    };
    let mut query = read("AP027131.fasta");
    query.truncate(1);
    query[0].sequence = query[0].sequence[100_000..100_000 + length].to_vec();
    let mut subjects = Vec::new();
    for _ in 0..copies {
        for name in ["AP027131.faa", "AP027132.faa", "AP027133.faa"] {
            subjects.extend(read(name));
        }
    }
    (query, subjects)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:171-179
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream.c:339-388
/// The sink gets the same subjects with the same HSPs (links, e-values, identities) in the order of
/// the subjects at every number of threads, whether or not it also reads the HSPs before the
/// statistics, and no subject without HSPs. (NCBI's values are the frozen reports' to check.) The
/// cases take the subject flow, the chunks of a split
/// query side by side, and those chunks in order; an ungapped search is not split.
#[test]
fn the_sink_gets_the_subjects_with_hsps_in_order_at_every_thread_count() {
    for (length, copies, gapped, chunks) in [
        (9_000, 1, true, 1),
        (9_000, 1, false, 1),
        (20_000, 1, true, 2),
        (20_000, 2, true, 2),
    ] {
        let (query, subjects) = inputs(length, copies);
        let mut first: Option<Vec<String>> = None;
        for (threads, observed) in [(1, false), (1, true), (2, false), (8, false), (8, true)] {
            let mut options = options();
            options.gapped = gapped;
            options.num_threads = threads;
            let mut sink = Recorder {
                observed,
                gapped,
                cutoff: crate::algorithm::blastx::statistics::prelim_evalue(&options, false),
                calls: Vec::new(),
                oids: Vec::new(),
                purges: 0,
            };
            crate::utils::threading::with_search_pool(threads as usize, "BLASTX", |pool| {
                search_core(
                    &query,
                    subjects.as_slice().into(),
                    &options,
                    &mut sink,
                    pool,
                    None,
                    None,
                )
            })
            .unwrap();
            let case = format!("{length} x {copies} gapped {gapped} {threads} t {observed}");
            assert_eq!(sink.oids.len(), chunks, "{case}");
            for oids in &sink.oids {
                assert!(!oids.is_empty() && oids.len() < subjects.len(), "{case}");
                assert!(oids.is_sorted_by(|a, b| a < b), "{case}");
            }
            assert_eq!(sink.purges > 0, observed && gapped, "{case}");
            match &first {
                None => first = Some(sink.calls),
                Some(first) => assert!(*first == sink.calls, "{case}"),
            }
        }
    }
}
