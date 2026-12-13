/// Where an HSP lies in the final hit lists: (query, HSP list, HSP).
type HspKey = (u32, u32, u32);

/// The engine's `(num_ident, num_positives)` of the HSPs whose counts the display recount
/// replaced (`recount_shown_identities`), which the Seq-aligns show (outfmt 8, 11, 12) and the
/// outfmt 0 report reads from them (`PairwiseHit::seqalign_num_ident`). The keys are kept sorted.
/// Empty unless a query or subject has pyrrolysine, a subject a stored gap character, or the
/// reports show a holder's letters for a subject (line DBID hr-2). PHI-BLAST's engine counts
/// nothing (`EngineCounts::of_call`).
pub(crate) struct EngineCounts {
    saved: Vec<(HspKey, (usize, usize))>,
    /// Every HSP's engine counts are 0: PHI-BLAST's call (`EngineCounts::of_call`).
    uncounted: bool,
}

impl EngineCounts {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:739-818
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:76-95
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:141-145
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1492-1496
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/psiblast_args.cpp:123-131
    /// The engine counts of a call, PHI-BLAST's (`phi`) or another's, which every reader of the
    /// call's counts reads: the rows and tables of its lists and of PHI-BLAST's occurrence lists,
    /// the Seq-aligns, the read orders and the checks of the queries found by a subject's id
    /// (`report_prep::GeneratedIdCheck`). Another call's are the HSPs' own counts, but those that
    /// a recount replaced (`keep`). PHI-BLAST's are 0 for every HSP: its traceback
    /// (`s_PHITracebackFromHSPList`) counts no identities (`Blast_HSPUpdateWithTraceback` sets the
    /// score and the ends only), so `num_ident` stays the 0 of `Blast_HSPNew`'s `calloc`; the
    /// Seq-align writes it as it is (the program is `eBlastTypePhiBlastp`, also for psiblast
    /// `-phi_pattern`, so the psiblast `0` to `-1` does not apply). The reports read 0
    /// (`6 qseqid sseqid nident` prints 0, and the tables open no alignment for it, so a query
    /// found by a subject's id is not read; the sorts by identity read none, `hit_sort`), and
    /// count the shown letters where they open the rows.
    pub(crate) fn of_call(phi: bool) -> Self {
        Self {
            saved: Vec::new(),
            uncounted: phi,
        }
    }

    /// Keeps `counts`, the engine's counts of the HSP at `key`, before they are replaced, unless
    /// they are kept already (a second recount, of a holder's letters, after the first: line DBID
    /// hr-2), in key order; none where the engine counted nothing (`EngineCounts::of_call`).
    pub(crate) fn keep(&mut self, key: HspKey, counts: (usize, usize)) {
        if self.uncounted {
            return;
        }
        if let Err(index) = self.saved.binary_search_by(|(saved, _)| saved.cmp(&key)) {
            self.saved.insert(index, (key, counts));
        }
    }

    /// The engine's counts of the HSP at `key`, if the recount replaced them or the engine counted
    /// none (`EngineCounts::of_call`).
    pub(crate) fn get(&self, key: HspKey) -> Option<(usize, usize)> {
        if self.uncounted {
            return Some((0, 0));
        }
        self.saved
            .binary_search_by(|(saved, _)| saved.cmp(&key))
            .ok()
            .map(|index| self.saved[index].1)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1199-1203
    /// The Seq-align's `num_ident` of the HSP at `key` whose identities are now `shown`: the
    /// engine's, if the recount replaced them (as `query_records` writes it).
    pub(crate) fn num_ident(&self, key: HspKey, shown: usize) -> usize {
        self.get(key).map_or(shown, |(num_ident, _)| num_ident)
    }
}
