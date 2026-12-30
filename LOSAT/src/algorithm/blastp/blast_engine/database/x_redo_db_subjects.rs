//! The listed subjects of a `-db` search without a copy of their residues; the redo reads each
//! match's subject from the database (`blastp/x_redo_subjects.rs`).

use std::marker::PhantomData;
use std::sync::atomic::Ordering;

use anyhow::Result;

use super::{
    listed_ordinals, rename_to_ranks, BlastpDatabase, BlastpHitList, EncodedProtein,
    ListedSubjects, XPrelimHsp, NCBISTDAA_GAP,
};
use crate::algorithm::blastp::x_redo_subjects::{XDbSubjects, XRedoSubjects};
use crate::algorithm::common::database::database_error;
use crate::utils::x_mapped::{XPool, X_BYTES};

/// The residues that the reports of a search read
/// (`ListedSubjects::x_read_shown`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(in crate::algorithm::blastp::blast_engine) enum XShownResidues {
    /// Those of the subjects of the final hit lists with a pyrrolysine (O) or a gap character, and
    /// of every subject of an HSP whose query has an O: the reports read the letters only to
    /// recount the HSPs whose query has an O or whose subject has an O or a gap character
    /// (`recount_shown_identities`; the tabular rows that show no alignment letters, the
    /// Seq-aligns).
    WithO,
    /// Those of every subject of the final hit lists: a report renders the alignments.
    Final,
    /// Those of every listed subject: the reports make records (`ListedSubjects::read_titles`).
    Listed,
}

/// The residues of the listed subjects that the reports read, by rank (`ListedSubjects::encoded`,
/// filled by `x_read_shown`), each between two sentinel bytes in the buffer that its read wrote
/// (no copy): an idle buffer of `utils::x_mapped::X_BYTES` that has touched the subject's bytes
/// already where there is one (its pages are resident, so the subject adds none; the longest
/// subjects take them first, `x_lend`), else a new buffer of exactly the subject's bytes. The
/// reports hold them all until they are done (dropped): the pool's buffers go back to it, the
/// others are freed.
///
/// No NCBI counterpart: where the bytes are kept; NCBI's formatter reads the residues of each
/// subject from its scope (cited above `report_prep::read_shown_residues`), which keeps every
/// subject of a query batch until its reports end.
pub(in crate::algorithm::blastp::blast_engine) struct XShownEncoded<P: XShownPool = XBytesPool> {
    pub(super) subjects: Vec<EncodedProtein>,
    /// The ranks whose buffer `P`'s pool lent.
    pub(super) lent: Vec<usize>,
    pool: PhantomData<P>,
}

/// No NCBI counterpart: the pool of an `XShownEncoded`, a type rather than a field, so that the
/// pool's address stays a constant in the code of every call of the pool (`XPool::give`,
/// `XPool::x_take_resident`): `XBytesPool` in the program, a pool of its own in a test.
pub(in crate::algorithm::blastp::blast_engine) trait XShownPool {
    fn pool() -> &'static XPool<u8>;
}

/// `utils::x_mapped::X_BYTES`, the pool of the database's reads.
pub(in crate::algorithm::blastp::blast_engine) struct XBytesPool;

impl XShownPool for XBytesPool {
    fn pool() -> &'static XPool<u8> {
        &X_BYTES
    }
}

impl<P: XShownPool> Default for XShownEncoded<P> {
    fn default() -> Self {
        Self {
            subjects: Vec::new(),
            lent: Vec::new(),
            pool: PhantomData,
        }
    }
}

impl<P: XShownPool> XShownEncoded<P> {
    /// `subjects` (by rank, with their lengths and no residues) with, for the ranks of `reads`,
    /// the idle buffers of `P`'s pool that have touched a subject's bytes (its residues and two
    /// sentinels) already (`XPool::x_take_resident`), given to the longest subjects first: in rank
    /// order a short subject could take the one idle buffer that a longer one needed, which would
    /// then take new pages.
    pub(super) fn x_lend(mut subjects: Vec<EncodedProtein>, reads: &[usize]) -> Self {
        let mut longest = reads.to_vec();
        longest.sort_by_key(|&rank| std::cmp::Reverse(subjects[rank].aa_len));
        let mut lent = Vec::new();
        for rank in longest {
            if let Some(buffer) = P::pool().x_take_resident(subjects[rank].aa_len + 2) {
                subjects[rank].aa_seq = buffer;
                lent.push(rank);
            }
        }
        Self {
            subjects,
            lent,
            pool: PhantomData,
        }
    }
}

impl<P: XShownPool> std::ops::Deref for XShownEncoded<P> {
    type Target = [EncodedProtein];

    fn deref(&self) -> &[EncodedProtein] {
        &self.subjects
    }
}

impl<P: XShownPool> Drop for XShownEncoded<P> {
    fn drop(&mut self) {
        for &rank in &self.lent {
            P::pool().give(&mut self.subjects[rank].aa_seq);
        }
    }
}

impl ListedSubjects {
    /// The ordinal ids of the subjects of `hit_lists` and `x_compact_hit_lists` (the lists not
    /// expanded yet, `x_prelim_compact.rs`) and their lengths, read from the index, without a copy
    /// of the residues; the subjects of both are renamed to their ranks. Where NCBI fetches the
    /// subjects (`fetched`: a gapped search, whose redo or traceback fetches them), those that its
    /// fetches exclude leave both lists first, each list leaving a mark of its place
    /// (`exclude_fetched`, `fetch_excluded`; a header that the fetch cannot read is LOSAT's
    /// refusal where the redo or the traceback fetches it, `note_fetched`); an ungapped search
    /// fetches none, and they leave at the Seq-aligns (`drop_unaligned`).
    pub(in crate::algorithm::blastp::blast_engine) fn x_list(
        database: &BlastpDatabase,
        hit_lists: &mut [Option<BlastpHitList>],
        x_compact_hit_lists: &mut [Option<BlastpHitList<XPrelimHsp>>],
        fetched: bool,
    ) -> Result<Self> {
        let (fetch_excluded, fetched_utf8) = if fetched {
            super::exclude_fetched(database, hit_lists, x_compact_hit_lists)
        } else {
            Default::default()
        };
        let ordinals = listed_ordinals(hit_lists, x_compact_hit_lists);
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:286-298
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1425-1432
        // No NCBI counterpart: cached subject lengths for LOSAT's redo and reports; NCBI's
        // `GetSeqLengthProt` is a signed 32-bit `int` and the preliminary loop skips subjects with
        // non-positive length, so clamping non-positive lengths to 0 preserves every listed length.
        let x_lengths = ordinals
            .iter()
            .map(|&ordinal| {
                database
                    .db
                    .protein_length_i32(ordinal)
                    .map(|len| len.max(0) as u32)
                    .map_err(|error| database_error(error, database.program))
            })
            .collect::<Result<Vec<u32>>>()?;
        rename_to_ranks(&ordinals, hit_lists, x_compact_hit_lists);
        Ok(Self {
            x_recounted: ordinals.iter().map(|_| Default::default()).collect(),
            ordinals,
            encoded: XShownEncoded::default(),
            x_lengths,
            fetched_utf8,
            earlier_utf8: Default::default(),
            fetch_excluded,
        })
    }

    /// The subjects as the redo reads them: the database by rank.
    /// `hard_mask`: the algorithm of `-db_hard_mask`, whose masks the redo's reads write `X`
    /// over (`XDbSubjects::mask_hard`).
    pub(in crate::algorithm::blastp::blast_engine) fn redo_subjects<'a>(
        &'a self,
        database: &'a BlastpDatabase,
        hard_mask: Option<i32>,
    ) -> XRedoSubjects<'a> {
        XRedoSubjects::Database(XDbSubjects {
            db: &database.db,
            ordinals: &self.ordinals,
            lengths: &self.x_lengths,
            recounted: &self.x_recounted,
            program: database.program,
            hard_mask,
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2302-2310, quoted
    // above `read_titles`: NCBI reads the database again when it formats the results of a batch.
    /// After the redo, `encoded` for the reports: every listed subject with its length, and with
    /// its residues read from the database where the reports read them (`residues`;
    /// `query_recounted`: whether the recount counts each query's HSPs again, by query index,
    /// `ShownLetters::recounted`, read with `WithO`).
    pub(in crate::algorithm::blastp::blast_engine) fn x_read_shown(
        &mut self,
        database: &BlastpDatabase,
        hit_lists: &[Option<BlastpHitList>],
        residues: XShownResidues,
        query_recounted: &[bool],
    ) -> Result<()> {
        let ranks = self.ordinals.len();
        let mut reported = vec![residues == XShownResidues::Listed; ranks];
        // With `WithO`, the subjects of the HSPs of a query that the recount counts again (an O, a
        // gap residue, Bioseq letters): it reads all their letters.
        let mut kept = vec![residues != XShownResidues::WithO; ranks];
        for hit_list in hit_lists.iter().flatten() {
            for hsp_list in &hit_list.hsplist_array {
                reported[hsp_list.oid as usize] = true;
                for hsp in &hsp_list.hsps {
                    reported[hsp.s_idx as usize] = true;
                    if query_recounted.get(hsp.q_idx as usize) == Some(&true) {
                        kept[hsp.s_idx as usize] = true;
                    }
                }
            }
        }
        // With `WithO`, a subject that no read of the redo found an O or a gap character in (the
        // redo read every subject of the final hit lists) and no HSP of a recounted query names
        // keeps its length only, without a read.
        let reads: Vec<usize> = (0..ranks)
            .filter(|&rank| {
                reported[rank] && (kept[rank] || self.x_recounted[rank].load(Ordering::Relaxed))
            })
            .collect();
        // The buffers of an earlier read go back first.
        self.encoded = XShownEncoded::default();
        let length_only = self
            .x_lengths
            .iter()
            .map(|&length| EncodedProtein {
                aa_seq: Vec::new(),
                aa_len: length as usize,
            })
            .collect();
        let mut shown: XShownEncoded = XShownEncoded::x_lend(length_only, &reads);
        let signal = crate::utils::stop::current();
        let stop = crate::utils::stop::Stop::of(&signal);
        for &rank in &reads {
            stop.check()?;
            #[cfg(test)]
            stop.note("shown subjects");
            // A subject without a buffer of the pool gets one of exactly its bytes. (A sequence
            // with a gap residue or a foreign byte never reaches a hit list:
            // `prepare_search_block` rejects its block.)
            let mut buffer = std::mem::take(&mut shown.subjects[rank].aa_seq);
            if buffer.capacity() == 0 {
                buffer.reserve_exact(shown.subjects[rank].aa_len + 2);
            }
            let stored = database
                .db
                .x_read_sequence_into(self.ordinals[rank], &mut buffer)
                .map_err(|error| database_error(error, database.program))?;
            let aa_len = stored.protein(0).len();
            shown.subjects[rank] = EncodedProtein {
                aa_seq: stored.x_into_protein_between(NCBISTDAA_GAP),
                aa_len,
            };
        }
        self.encoded = shown;
        Ok(())
    }
}
