//! The Bioseq that NCBI's database loader makes of the database sequence of a query location
//! (`CBlastDbDataLoader`, its `CCachedSequence`), which `-outfmt 11` writes for the queries of a
//! `seq-loc-list` with a local or general id (`CExportStrategy` of `GetBioseqSet`,
//! `archive_out::located_endpoint`). Its ids, title and descriptors are `CSeqDB::GetBioseq`'s
//! with the location's Seq-id as the target (`report::serial::bioseq::database_descr`, the one
//! owner of them with blastdbcmd `-outfmt %b`); its instance holds the letters of a short
//! sequence only, a longer one being split off into slices that the Bioseq does not hold.

use std::sync::Arc;

use anyhow::Result;

use super::refusals::ARCHIVE_FORMATS;
use super::tabular::{database_letters, refused_in, QueryEntry};
use super::PROGRAM;
use crate::algorithm::common::database::{database_error, HeaderReader};
use crate::report::archive::bioseq::pack_ncbi4na;
use crate::report::seqid::SeqId;
use crate::report::serial::bioseq::{
    database_descr, write_bioseq, OrgSource, SeqData, SeqInst, SeqRepr,
};
use crate::report::serial::encoder::Encoder;
use crate::seqdb::taxdb::SourceNames;
use crate::seqdb::{SeqDb, SeqType};
use crate::seqid::ParsedSeqId;

// NCBI reference (598d8ae6): c++/include/objtools/data_loaders/blastdb/blastdb_adapter.hpp:53-62
/// The longest sequence whose letters the loader's Bioseq holds (`kFastSequenceLoadSize`): a
/// longer one is loaded in slices of `SLICE_LENGTH` letters that the Bioseq does not hold.
const FAST_LOAD_LENGTH: u32 = 1024;

// NCBI reference (598d8ae6): c++/include/objtools/data_loaders/blastdb/blastdb_adapter.hpp:53-62
/// The length of the loader's slices of a sequence (`kSequenceSliceSize`).
const SLICE_LENGTH: u32 = 65_536;

/// The Bioseq of a query location's database sequence (`LoaderBioseq::of`).
pub(super) struct LoaderBioseq {
    /// The ids of the definition line that holds the location's Seq-id.
    ids: Vec<ParsedSeqId>,
    /// That line's title (empty where it has none).
    title: Vec<u8>,
    /// The stored definition lines (`x_GetFilteredBinaryHeader`).
    header: Vec<u8>,
    /// A source for each positive taxid of the lines, the target's line first, with the names
    /// that the taxonomy database gives it.
    sources: Vec<(i32, Option<Arc<SourceNames>>)>,
    protein: bool,
    length: u32,
    /// The letters of a sequence of at most `FAST_LOAD_LENGTH` letters: NCBI4na of a nucleotide
    /// (`ncbi4na`, the low bits after an odd last letter 0), NCBIstdaa of a protein.
    data: Option<Vec<u8>>,
    /// The slices' lengths of a sequence longer than `SLICE_LENGTH` (each `SLICE_LENGTH`, the
    /// last the rest); empty for a shorter one.
    slices: Vec<u32>,
}

impl LoaderBioseq {
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:46-66
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:112-150
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1306-1473
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:60-87
    /// The loader's Bioseq of the query `entry`, a location of the database `db`'s sequence
    /// (`tabular::located_queries`), whose sources' names `headers` looks up; `None` for a
    /// `-subject` Bioseq (written as read). `CCachedSequence` makes the instance: `raw` with the
    /// letters for a sequence of at most `kFastSequenceLoadSize` letters, `raw` without them up to
    /// `kSequenceSliceSize`, else `delta` of a literal of each slice's length. Refused: a source
    /// whose lookup NCBI faults on or whose names depend on NCBI's memory map.
    pub(super) fn of(
        db: &SeqDb,
        headers: &HeaderReader<'_>,
        entry: &QueryEntry<'_>,
    ) -> Result<Option<Self>> {
        let Some((ordinal, subject)) = entry.database_sequence() else {
            return Ok(None);
        };
        let failed = |error| database_error(error, PROGRAM);
        let defline = subject.bioseq_defline();
        // A located sequence has a stored header with bytes (`located_queries` takes a parsed
        // definition line only), so NCBI's `GetHdr` gives its set.
        let at = db
            .location_of(ordinal)
            .ok_or_else(|| failed(crate::seqdb::SeqDbError::Range("OID not found".into())))?;
        let header = db
            .defline_set_with_header_in(at, &mut Default::default())
            .map_err(failed)?
            .unwrap_or_default();
        let sources = subject
            .volume_lookups()
            .into_iter()
            .map(|taxid| match headers.source_names(taxid) {
                Ok(names) => Ok((taxid, names)),
                Err(_) => Err(refused_in(
                    ARCHIVE_FORMATS,
                    "a query location whose database sequence has a taxid whose lookup NCBI \
                     BLAST+ faults on or reads past its mapping of taxdb.btd (its result depends \
                     on NCBI BLAST+'s memory map)",
                )),
            })
            .collect::<Result<Vec<_>>>()?;
        let protein = db.seqtype() == SeqType::Protein;
        let length = u32::try_from(entry.length).map_err(|_| {
            failed(crate::seqdb::SeqDbError::Range(
                "sequence length past 4294967295".into(),
            ))
        })?;
        let data = if length <= FAST_LOAD_LENGTH {
            Some(if protein {
                db.read_sequence(ordinal)
                    .map_err(failed)?
                    .protein(0)
                    .to_vec()
            } else {
                pack_ncbi4na(&database_letters(db, ordinal).map_err(failed)?)
            })
        } else {
            None
        };
        let slices = if length > SLICE_LENGTH {
            let full = length / SLICE_LENGTH;
            let mut slices = vec![SLICE_LENGTH; full as usize];
            if !length.is_multiple_of(SLICE_LENGTH) {
                slices.push(length % SLICE_LENGTH);
            }
            slices
        } else {
            Vec::new()
        };
        Ok(Some(LoaderBioseq {
            ids: defline.ids.clone(),
            title: defline.title.clone().unwrap_or_default(),
            header,
            sources,
            protein,
            length,
            data,
            slices,
        }))
    }

    /// Writes the Bioseq (`report::serial::bioseq::write_bioseq`, with its `hand_on`).
    pub(super) fn write<E: Encoder>(&self, enc: &mut E, hand_on: &mut dyn FnMut(&mut E)) {
        let ids: Vec<SeqId<'_>> = self.ids.iter().map(SeqId::Db).collect();
        let descr = database_descr(
            &self.title,
            &self.header,
            self.sources.iter().map(|(taxid, names)| {
                OrgSource::of(*taxid, names.as_deref().and_then(SourceNames::names))
            }),
        );
        let repr = match (&self.data, self.slices.is_empty()) {
            (Some(data), _) => SeqRepr::Raw(Some(if self.protein {
                SeqData::Ncbistdaa(data)
            } else {
                SeqData::Ncbi4na(data)
            })),
            (None, true) => SeqRepr::Raw(None),
            (None, false) => SeqRepr::Delta(&self.slices),
        };
        // A database sequence's Bioseq has no history (`CSeqDB::GetBioseq`).
        let inst = SeqInst {
            protein: self.protein,
            length: self.length,
            repr,
            hist: None,
        };
        write_bioseq(enc, &ids, &descr, &inst, hand_on);
    }
}
