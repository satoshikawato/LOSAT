//! The ids that NCBI's scope maps where a report makes the title of a Bioseq without one, in a run
//! with `-subject` and `-parse_deflines` (line DBID item s7v, review 9 B2 and S1; the probes and the
//! model: `blastdb-ids-20261021/R/ad158/s7v/f15/b2/MODEL.md`).
//!
//! `CDeflineGenerator` of a Bioseq without a title reads its source features, which asks the scope
//! for the Bioseq's synonyms: each handle that matches one of its ids in reverse (an accession with
//! its version also gives the accession without one, where the process holds such a handle) is looked
//! up as this Bioseq's. A handle not looked up before is this Bioseq's for the rest of the run, so a
//! later batch that hits the record of that id shows this one; for a handle of another Bioseq NCBI
//! writes a warning. With `-subject` the scope is never emptied (blast_format.cpp:2295-2301).

use super::db_subject::PairwiseReads;
use crate::blastinput::fasta_reader::{believed::BelievedIds, FastaRecord};
use crate::seqid::mask_handle::{
    handle_seq_id, handle_tree, mask_handle_key, mask_info_key, textseq_packs,
};
use crate::seqid::model::{ParsedSeqId, TextseqId};
use rustc_hash::{FxHashMap, FxHashSet};

/// A Bioseq of the run's scope: a `-subject` record or a query, each by its index in the run.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Holder {
    Subject(usize),
    Query(usize),
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3136-3155
/// `CScope::GetSynonyms: Bioseq[..]: id .. is resolved to another Bioseq[..]`: the Bioseq whose
/// title was made, the id, and the Bioseq that the scope holds for it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SynonymWarning {
    pub titled: Holder,
    pub id: ParsedSeqId,
    pub holder: Holder,
}

/// A `-subject` record looked up by a batch's report, or a query by its search's set-up, and the
/// record that the scope finds for its id, by the title of `found` made in an earlier batch
/// ([`MadeTitles::batch_finds`]); all by their indices in the run.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RecordFind {
    pub looked_up: Holder,
    pub found: usize,
}

/// The finds of one format of a call, each with the queries (the call's numbers) of the batch that
/// reads them, and the refusal of the first, for a call that cannot show them.
#[derive(Debug, Default)]
pub(crate) struct FormatFinds {
    pub finds: Vec<(std::ops::Range<usize>, RecordFind)>,
    pub refusal: Option<anyhow::Error>,
}

/// The ids of a Bioseq of the scope, and whether a report makes its title.
#[derive(Clone, Debug)]
struct Bioseq {
    ids: Vec<ParsedSeqId>,
    /// Its Seq-align id.
    best: ParsedSeqId,
    /// The handle of its Seq-align id (`None`: a handle that no other id shares).
    alignment: Option<Vec<u8>>,
    makes_title: bool,
}

impl Bioseq {
    // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3994-4013
    /// Of the ids `ids` and whether the record has a title (`titled`). A pdb id with a chain and a
    /// patent get a title before NCBI reads the source.
    fn of(ids: &BelievedIds, titled: bool) -> Self {
        let titled_by_id = |id: &ParsedSeqId| match id {
            ParsedSeqId::Pdb(pdb) => pdb.chain_id.is_some() || pdb.chain.is_some(),
            ParsedSeqId::Patent(_) => true,
            _ => false,
        };
        Bioseq {
            alignment: mask_handle_key(&ids.best).ok().flatten(),
            makes_title: !titled && !ids.ids.iter().any(titled_by_id),
            ids: ids.ids.clone(),
            best: ids.best.clone(),
        }
    }
}

/// A record's ids and whether it has a title, as [`MadeTitles`] takes them.
pub fn ids_and_title(record: &FastaRecord) -> (Option<&BelievedIds>, bool) {
    (record.believed(), !record.title.is_empty())
}

/// The text Seq-id handles that the process holds (`CSeq_id_Textseq_Tree`), as far as a reverse
/// match reads them.
#[derive(Clone, Debug, Default)]
struct Handles {
    /// By info (`mask_info_key`), the first id of each packed accession: the info is shared by
    /// every accession of the same prefix, number of digits and version (`m_PackedMap`).
    packed: FxHashMap<Vec<u8>, ParsedSeqId>,
    /// By tree and accession without case, the ids that do not pack (`m_ByAcc`).
    plain: FxHashMap<(u8, Vec<u8>), Vec<ParsedSeqId>>,
}

/// `id` with the accession and the version `version` alone.
fn accession_id(id: &ParsedSeqId, version: Option<i32>) -> ParsedSeqId {
    let mut id = id.clone();
    if let Some(text) = id.textseq_mut() {
        *text = TextseqId {
            accession: text.accession.take(),
            version,
            ..TextseqId::default()
        };
    }
    id
}

impl Handles {
    fn add(&mut self, id: &ParsedSeqId) {
        let Some(text) = id.textseq() else {
            return;
        };
        if textseq_packs(text) {
            if let Ok(Some(key)) = mask_info_key(id) {
                self.packed.entry(key).or_insert_with(|| id.clone());
            }
        } else if let Some(accession) = text.accession.as_deref() {
            self.plain
                .entry((handle_tree(id), accession.to_ascii_lowercase()))
                .or_default()
                .push(id.clone());
        }
    }

    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1300-1352
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1581-1631
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3160-3200
    /// The handles that the process holds and the synonyms of a Bioseq with the id `id` look up,
    /// each once with the id that NCBI writes for it: its own and those of its accession in its
    /// tree with its version or without one, never one of its name (`x_FindRevMatchByName` finds
    /// none).
    fn reverse_matches(&self, id: &ParsedSeqId) -> Vec<(Vec<u8>, ParsedSeqId)> {
        let mut found: Vec<(Vec<u8>, ParsedSeqId)> = Vec::new();
        let mut take = |id: ParsedSeqId| {
            if let Ok(Some(key)) = mask_handle_key(&id) {
                if found.iter().all(|(held, _)| *held != key) {
                    found.push((key, id));
                }
            }
        };
        take(id.clone());
        let Some(text) = id.textseq() else {
            return found;
        };
        let Some(accession) = text.accession.as_deref() else {
            return found;
        };
        for version in [None, text.version] {
            let same = accession_id(id, version);
            if same.textseq().is_some_and(textseq_packs) {
                let first = mask_info_key(&same)
                    .ok()
                    .flatten()
                    .and_then(|key| self.packed.get(&key));
                if let Some(first) = first {
                    take(handle_seq_id(first, &same));
                }
            }
        }
        let key = (handle_tree(id), accession.to_ascii_lowercase());
        for held in self.plain.get(&key).into_iter().flatten() {
            let version = held.textseq().and_then(|held| held.version);
            if version.is_none() || version == text.version {
                take(held.clone());
            }
        }
        found
    }
}

/// The scope of one run and one format, as far as made titles change what a later lookup finds.
#[derive(Clone, Debug)]
pub struct MadeTitles {
    subjects: Vec<Option<Bioseq>>,
    queries: Vec<Bioseq>,
    handles: Handles,
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1768-1801
    /// `m_Seq_idMap`: a handle keeps the first Bioseq found for it.
    found: FxHashMap<Vec<u8>, Holder>,
    /// The Bioseqs whose synonyms are made (`m_SynCache`): once in a run.
    synonyms: FxHashSet<Holder>,
    /// The records whose titles the batch's report writes after its last lookup.
    pending: Vec<usize>,
}

/// The scopes of a run's formats (`MadeTitles`), each its command line's; nothing where no made
/// title looks up another id.
#[derive(Clone, Debug, Default)]
pub struct RunTitles {
    /// The scope before the first batch (`None`: not asked yet).
    start: Option<Option<Box<MadeTitles>>>,
    formats: Vec<(usize, MadeTitles)>,
}

impl RunTitles {
    /// The scope of the format `format` (its index among the run's), `None` where no title maps an
    /// id. `start` makes the run's scope before its first batch, once in the run.
    pub fn format(
        &mut self,
        format: usize,
        start: impl FnOnce() -> Option<MadeTitles>,
    ) -> Option<&mut MadeTitles> {
        let start = self.start.get_or_insert_with(|| start().map(Box::new));
        let start = start.as_deref()?;
        let at = match self.formats.iter().position(|(held, _)| *held == format) {
            Some(at) => at,
            None => {
                self.formats.push((format, start.clone()));
                self.formats.len() - 1
            }
        };
        Some(&mut self.formats[at].1)
    }
}

/// Which records a report titles, in its order, where it titles them batch by batch.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TitledBy {
    /// outfmt 0: the first of each hit of the description lines, then those of the alignments.
    LinesAndAlignments,
    /// outfmt 1 to 4: the description lines alone; the anchored rows show no title.
    Lines,
    /// outfmt 5: each `Hit`.
    Hits,
}

impl TitledBy {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2301
    /// Of the format number `number`; `None` for the tables and Seq-aligns, which make no title,
    /// and for outfmt 15 and 16, written at the run's end after the lookups of every batch (their
    /// titles map no id before a lookup). outfmt 18 makes titles, but its report shows the taxids
    /// alone, which a `-subject` record has none of.
    pub fn of(number: i32) -> Option<Self> {
        match number {
            0 => Some(TitledBy::LinesAndAlignments),
            1..=4 => Some(TitledBy::Lines),
            5 => Some(TitledBy::Hits),
            _ => None,
        }
    }

    /// The records titled, in order, of the queries `queries` whose Seq-aligns' records are `hits`
    /// and whose pairwise reports read them as `read` (each program's model of what its writer
    /// reads within -num_descriptions and -num_alignments).
    pub fn records(
        self,
        queries: std::ops::Range<usize>,
        hits: impl IntoIterator<Item = usize>,
        mut read: impl FnMut(usize) -> anyhow::Result<PairwiseReads>,
    ) -> anyhow::Result<Vec<usize>> {
        if self == TitledBy::Hits {
            return Ok(hits.into_iter().collect());
        }
        let mut titled = Vec::new();
        for query in queries {
            let reads = read(query)?;
            if self == TitledBy::LinesAndAlignments {
                titled.extend(reads.subjects());
            } else {
                let lines = reads.described.iter();
                titled.extend(lines.filter_map(|&hit| reads.hits[hit].first()));
            }
        }
        Ok(titled)
    }
}

impl MadeTitles {
    /// The scope of a run of the `-subject` records `subjects`, each with its ids and whether it
    /// has a title; `None` where no title made of one looks up another handle than its own, so
    /// that nothing is kept for the run.
    pub fn of<'r>(
        subjects: impl Iterator<Item = (Option<&'r BelievedIds>, bool)> + Clone,
    ) -> Option<Self> {
        // Most sets have titles or no text ids: no handle is made for them.
        let may_match =
            |id: &ParsedSeqId| id.textseq().is_some_and(|text| text.accession.is_some());
        subjects
            .clone()
            .any(|(ids, titled)| !titled && ids.is_some_and(|ids| ids.ids.iter().any(may_match)))
            .then_some(())?;
        let mut handles = Handles::default();
        let subjects: Vec<Option<Bioseq>> = subjects
            .map(|(ids, titled)| {
                let ids = ids?;
                ids.ids.iter().for_each(|id| handles.add(id));
                Some(Bioseq::of(ids, titled))
            })
            .collect();
        subjects
            .iter()
            .flatten()
            .filter(|bioseq| bioseq.makes_title)
            .flat_map(|bioseq| &bioseq.ids)
            .any(|id| handles.reverse_matches(id).len() > 1)
            .then(|| MadeTitles {
                subjects,
                queries: Vec::new(),
                pending: Vec::new(),
                handles,
                found: FxHashMap::default(),
                synonyms: FxHashSet::default(),
            })
    }

    /// `MadeTitles::of` the records `subjects`, read with `-parse_deflines`.
    pub fn of_records(subjects: &[FastaRecord]) -> Option<Self> {
        MadeTitles::of(subjects.iter().map(ids_and_title))
    }

    /// Adds the next query of the run, which its batch reads and looks up: the Bioseq found.
    pub fn add_query(&mut self, ids: &BelievedIds, titled: bool) -> Holder {
        ids.ids.iter().for_each(|id| self.handles.add(id));
        let query = Holder::Query(self.queries.len());
        self.queries.push(Bioseq::of(ids, titled));
        self.load(query)
    }

    /// [`MadeTitles::batch_finds`] of a program whose reports do not show the record found: LOSAT's
    /// refusal of the first record that another one is found for.
    pub fn refuse_batch<'r>(
        &mut self,
        queries: impl IntoIterator<Item = (Option<&'r BelievedIds>, bool)>,
        loads: impl IntoIterator<Item = usize>,
        titled: impl IntoIterator<Item = usize>,
        last: bool,
        program: &str,
    ) -> anyhow::Result<()> {
        match self.batch_finds(queries, loads, titled, last).first() {
            Some(&find) => Err(self.refusal(find, program)),
            None => Ok(()),
        }
    }

    /// One query batch of the run's report, or one of the calls that write it (`last`: its last):
    /// its queries `queries` (ids and whether each has a title), then the lookups of the records
    /// `loads` of its Seq-aligns, all before the batch's first title, then the titles of the records
    /// `titled` in the report's order. The records looked up where the title of another one, made
    /// in an earlier batch, holds their id, each once with that record: the batch's report shows
    /// it in their place, and titles it. A query whose id such a title holds comes first: NCBI's
    /// set-up reads the record found as that query, which no report of LOSAT's can show.
    pub fn batch_finds<'r>(
        &mut self,
        queries: impl IntoIterator<Item = (Option<&'r BelievedIds>, bool)>,
        loads: impl IntoIterator<Item = usize>,
        titled: impl IntoIterator<Item = usize>,
        last: bool,
    ) -> Vec<RecordFind> {
        let mut finds: Vec<RecordFind> = Vec::new();
        let mut note = |looked_up: Holder, found: Holder| match found {
            Holder::Subject(found) if looked_up != Holder::Subject(found) => {
                let find = RecordFind { looked_up, found };
                if !finds.contains(&find) {
                    finds.push(find);
                }
            }
            _ => {}
        };
        for (ids, titled) in queries {
            if let Some(ids) = ids {
                let query = Holder::Query(self.queries.len());
                note(query, self.add_query(ids, titled));
            }
        }
        for subject in loads {
            let subject = Holder::Subject(subject);
            note(subject, self.load(subject));
        }
        self.pending.extend(titled.into_iter().map(|subject| {
            let looked_up = Holder::Subject(subject);
            let find = finds.iter().find(|find| find.looked_up == looked_up);
            find.map_or(subject, |find| find.found)
        }));
        if last {
            for subject in std::mem::take(&mut self.pending) {
                self.title(Holder::Subject(subject));
            }
        }
        finds
    }

    /// The refusal of the record or query `looked_up`, in whose place NCBI finds the record `found`
    /// (`db_subject::weak_refusal`'s words).
    pub(crate) fn refusal(
        &self,
        RecordFind { looked_up, found }: RecordFind,
        program: &str,
    ) -> anyhow::Error {
        let name = |holder: Holder| {
            let bioseq = self.bioseq(holder);
            let mut fasta = Vec::new();
            crate::seqid::label::fasta(
                &bioseq.expect("a Bioseq looked up has ids").best,
                &mut fasta,
            );
            String::from_utf8_lossy(&fasta).into_owned()
        };
        let titled = name(Holder::Subject(found));
        let (pair, shown) = match looked_up {
            Holder::Subject(subject) => (
                format!(
                    "the subject records {} and {}",
                    name(Holder::Subject(subject.min(found))),
                    name(Holder::Subject(subject.max(found))),
                ),
                "a later batch's report shows the record found in the other's place",
            ),
            Holder::Query(_) => (
                format!(
                    "the query {} and the subject record {titled}",
                    name(looked_up)
                ),
                "a later batch searches the record found in the query's place",
            ),
        };
        crate::algorithm::common::database::parsed_records_refusal(format!(
            "{pair} have Seq-ids by which NCBI BLAST+ finds one for the other (where the report of an earlier query batch made a title for {titled}, which has none, {shown}); this is not supported by LOSAT's {program}",
        ))
    }

    fn bioseq(&self, holder: Holder) -> Option<&Bioseq> {
        match holder {
            Holder::Subject(index) => self.subjects.get(index)?.as_ref(),
            Holder::Query(index) => self.queries.get(index),
        }
    }

    /// Looks `holder` up by its Seq-align id: the Bioseq that the scope gives for it, itself where
    /// nothing was found for the id before.
    pub fn load(&mut self, holder: Holder) -> Holder {
        let Some(key) = self
            .bioseq(holder)
            .and_then(|bioseq| bioseq.alignment.clone())
        else {
            return holder;
        };
        *self.found.entry(key).or_insert(holder)
    }

    /// A report writes the title of `holder`: where it makes it, the ids found for this Bioseq from
    /// now on are held, and NCBI's warnings of those of another are returned.
    pub fn title(&mut self, holder: Holder) -> Vec<SynonymWarning> {
        let mut warnings = Vec::new();
        let Some(ids) = self
            .bioseq(holder)
            .filter(|bioseq| bioseq.makes_title && !self.synonyms.contains(&holder))
            .map(|bioseq| bioseq.ids.clone())
        else {
            return warnings;
        };
        self.synonyms.insert(holder);
        for id in &ids {
            let mut matches = self.handles.reverse_matches(id);
            // NCBI also makes the handle of the accession and the version alone.
            let named = |text: &TextseqId| {
                text.accession.is_some()
                    && text.version.is_some()
                    && (text.name.is_some() || text.release.is_some())
            };
            if id.textseq().is_some_and(named) {
                let alone = accession_id(id, id.textseq().and_then(|text| text.version));
                self.handles.add(&alone);
                if let Ok(Some(key)) = mask_handle_key(&alone) {
                    if matches.iter().all(|(held, _)| *held != key) {
                        matches.push((key, alone));
                    }
                }
            }
            for (key, id) in matches {
                let found = *self.found.entry(key).or_insert(holder);
                if found != holder {
                    warnings.push(SynonymWarning {
                        titled: holder,
                        id,
                        holder: found,
                    });
                }
            }
        }
        warnings
    }
}

#[cfg(test)]
#[path = "made_titles_tests.rs"]
mod tests;
