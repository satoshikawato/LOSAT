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
use super::defline::{bioseq_facts, bioseq_title_from_source, generate_bioseq_defline};
use crate::blastinput::fasta_reader::{believed::BelievedIds, FastaRecord};
use crate::seqid::defline_set::scope_keys;
use crate::seqid::mask_handle::{
    handle_seq_id, handle_tree, mask_handle_key, mask_info_key, textseq_packs,
};
use crate::seqid::model::{ParsedSeqId, TextseqId};
use crate::seqid::rank::{find_best, text_score};
use crate::seqid::relation::{kind_keys, weak_keys};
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
/// Bioseq that the scope finds for its id, whose title was made before
/// ([`MadeTitles::batch_finds`]); all by their indices in the run.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RecordFind {
    pub looked_up: Holder,
    pub found: Holder,
    pub read_by: ReadBy,
}

/// What reads a [`RecordFind`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReadBy {
    /// The batch's reports, each in the record's place.
    Reports,
    /// The title alone of the record's description line ([`Titled::Line`]), of the batch's query
    /// of this number; `None` where the line is an earlier call's, or that of a record shown in this
    /// one's place, which LOSAT does not write.
    Line(Option<usize>),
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
    /// The id that a description line shows (`FindBestChoice` by `WorstRank`: an accession before
    /// a gi), by which the line looks its title up, and its handle.
    line: Option<(Vec<u8>, ParsedSeqId)>,
    /// Its title in the FASTA file.
    title: Vec<u8>,
    makes_title: bool,
}

impl Bioseq {
    // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3994-4013
    /// Of the ids `ids` and the FASTA title `title`. A pdb id with a chain and a patent get a title
    /// before NCBI reads the source.
    fn of(ids: &BelievedIds, title: &[u8]) -> Self {
        Bioseq {
            alignment: mask_handle_key(&ids.best).ok().flatten(),
            line: find_best(&ids.ids, text_score)
                .and_then(|id| Some((mask_handle_key(id).ok().flatten()?, id.clone()))),
            title: title.to_vec(),
            makes_title: bioseq_title_from_source(title, || bioseq_facts(&ids.ids)),
            ids: ids.ids.clone(),
            best: ids.best.clone(),
        }
    }

    /// The title that a description line shows of this subject (`protein`: its molecule).
    fn line_title(&self, protein: bool) -> Option<Vec<u8>> {
        let facts = bioseq_facts(&self.ids);
        let defline = generate_bioseq_defline(&self.title, protein, true, &facts);
        defline.ok().map(|defline| defline.text)
    }

    /// Whether the scope finds this query by `id` (`QueryIds::find` of it alone).
    fn found_by(&self, id: &ParsedSeqId) -> bool {
        let mut ids = QueryIds::default();
        ids.add(&self.ids, 0);
        ids.find(id).is_some()
    }
}

/// A record's ids and its title, as [`MadeTitles`] takes them.
pub fn ids_and_title(record: &FastaRecord) -> (Option<&BelievedIds>, &[u8]) {
    (record.believed(), &record.title)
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

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471 (cited at
// `seqid::id_scope::IdScope::add_record`: a subject's id is looked up among the queries first)
/// The ids of the run's queries, by which a lookup finds one before any subject record: the query
/// with the id itself, else one that the id matches weakly (an accession without a version finds
/// its versions), the first read of several.
#[derive(Clone, Debug, Default)]
struct QueryIds {
    /// By `scope_keys`.
    own: FxHashMap<u64, usize>,
    /// By `kind_keys`.
    weak: FxHashMap<u64, usize>,
}

impl QueryIds {
    fn add(&mut self, ids: &[ParsedSeqId], query: usize) {
        let (mut own, mut weak) = (Vec::new(), Vec::new());
        for id in ids {
            scope_keys(id, &mut own);
            kind_keys(id, &mut weak);
        }
        for (held, keys) in [(&mut self.own, own), (&mut self.weak, weak)] {
            for key in keys {
                held.entry(key).or_insert(query);
            }
        }
    }

    fn find(&self, id: &ParsedSeqId) -> Option<usize> {
        let (mut own, mut weak) = (Vec::new(), Vec::new());
        scope_keys(id, &mut own);
        let found = own.iter().find_map(|key| self.own.get(key));
        let found = found.or_else(|| {
            weak_keys(id, &mut weak);
            weak.iter().find_map(|key| self.weak.get(key))
        });
        found.copied()
    }
}

/// The scope of one run and one format, as far as made titles change what a later lookup finds.
#[derive(Clone, Debug)]
pub struct MadeTitles {
    /// Whether the subjects are proteins.
    protein: bool,
    subjects: Vec<Option<Bioseq>>,
    queries: Vec<Bioseq>,
    query_ids: QueryIds,
    handles: Handles,
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1768-1801
    /// `m_Seq_idMap`: a handle keeps the first Bioseq found for it.
    found: FxHashMap<Vec<u8>, Holder>,
    /// The Bioseqs whose synonyms are made (`m_SynCache`): once in a run.
    synonyms: FxHashSet<Holder>,
    /// The reports whose titles are made after the lookups of a later result, in order.
    pending: Vec<QueryReport>,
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

    /// What one call finds in the scope of its format `format` ([`RunTitles::format`], `start`),
    /// whose `-outfmt` is `outfmt`: [`MadeTitles::batch_finds`] of each of the call's batches
    /// `batches` (the queries by the call's numbers, `query`: [`ids_and_title`] of each), whose
    /// Seq-aligns' records are `loads` and whose pairwise reports read them as `read`
    /// ([`TitledBy::records`]). `last`: the call is the last of its batch. Nothing for a format that makes no title, and in a run
    /// without such titles. The one loop of the programs over a call's batches for these finds.
    pub(crate) fn call_finds<'r, H: IntoIterator<Item = usize>>(
        &mut self,
        (format, outfmt): (usize, impl AsRef<[u8]>),
        start: impl FnOnce() -> Option<MadeTitles>,
        (batches, query): (
            impl Iterator<Item = std::ops::Range<usize>>,
            impl Fn(usize) -> (Option<&'r BelievedIds>, &'r [u8]),
        ),
        loads: impl Fn(std::ops::Range<usize>) -> H,
        mut read: impl FnMut(usize) -> anyhow::Result<PairwiseReads>,
        (last, program): (bool, &str),
    ) -> anyhow::Result<FormatFinds> {
        let mut call = FormatFinds::default();
        let number = crate::blastinput::app::parse_formatting_string(outfmt)?.number;
        let (Some(by), Some(titles)) = (TitledBy::of(number), self.format(format, start)) else {
            return Ok(call);
        };
        for batch in batches {
            let titled = by.records(batch.clone(), &loads, &mut read)?;
            let of_batch = batch.clone().map(&query);
            for find in titles.batch_finds(by, of_batch, loads(batch.clone()), titled, last) {
                call.refusal
                    .get_or_insert_with(|| titles.refusal(find, program));
                call.finds.push((batch.clone(), find));
            }
        }
        Ok(call)
    }
}

/// A record that a query's report titles.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Titled {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:463-498
    /// A description line: the Bioseq found by the hit's Seq-align id gives the line's id, and the
    /// line's title is that of the Bioseq found by this id (`sdl->id`, a second lookup).
    Line(usize),
    /// A heading of the alignments or a `Hit`: the title of the Bioseq found by the Seq-align id.
    Hit(usize),
}

/// The report of one query (`None`: a query without parsed ids) and the records it titles.
#[derive(Clone, Debug)]
struct QueryReport {
    query: Option<Holder>,
    titled: Vec<Titled>,
}

/// Which records a report titles, in its order, and when.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TitledBy {
    /// outfmt 0: the first of each hit of the description lines, then those of the alignments.
    LinesAndAlignments,
    /// outfmt 1 to 4: the description lines alone; the anchored rows show no title.
    Lines,
    /// outfmt 5: the query and each `Hit`.
    Hits,
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2358-2416
    /// outfmt 13 to 16: as outfmt 5, but with `-subject` a query's report is made where the result
    /// of the next query arrives (`x_PrintXML2Report`), after the lookups of that query's batch.
    HeldHits,
}

impl TitledBy {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2301
    /// Of the format number `number`; `None` for the tables and Seq-aligns, which make no title.
    /// outfmt 18 makes titles, but its report shows the taxids alone, which a `-subject` record has
    /// none of.
    pub fn of(number: i32) -> Option<Self> {
        match number {
            0 => Some(TitledBy::LinesAndAlignments),
            1..=4 => Some(TitledBy::Lines),
            5 => Some(TitledBy::Hits),
            13..=16 => Some(TitledBy::HeldHits),
            _ => None,
        }
    }

    /// The records titled, in order, by the report of each of the queries `queries`, whose
    /// Seq-aligns' records are `hits` and whose pairwise reports read them as `read` (each
    /// program's model of what its writer reads within -num_descriptions and -num_alignments).
    pub fn records<H: IntoIterator<Item = usize>>(
        self,
        queries: std::ops::Range<usize>,
        mut hits: impl FnMut(std::ops::Range<usize>) -> H,
        mut read: impl FnMut(usize) -> anyhow::Result<PairwiseReads>,
    ) -> anyhow::Result<Vec<Vec<Titled>>> {
        queries
            .map(|query| {
                if matches!(self, TitledBy::Hits | TitledBy::HeldHits) {
                    let hits = hits(query..query + 1).into_iter();
                    return Ok(hits.map(Titled::Hit).collect());
                }
                let reads = read(query)?;
                let lines = reads.described.iter();
                let mut titled: Vec<Titled> = lines
                    .filter_map(|&hit| reads.hits[hit].first().copied().map(Titled::Line))
                    .collect();
                if self == TitledBy::LinesAndAlignments {
                    let aligned = reads.hits.iter().take(reads.aligned).flatten();
                    titled.extend(aligned.copied().map(Titled::Hit));
                }
                Ok(titled)
            })
            .collect()
    }
}

impl MadeTitles {
    /// The scope of a run of the `-subject` records `subjects` (`protein`: their molecule), each with
    /// its ids and its title; `None` where no title made of one looks up another handle than its own, so
    /// that nothing is kept for the run.
    pub fn of<'r>(
        subjects: impl Iterator<Item = (Option<&'r BelievedIds>, &'r [u8])> + Clone,
        protein: bool,
    ) -> Option<Self> {
        // Most sets have titles or no text ids: no handle is made for them.
        let may_match =
            |id: &ParsedSeqId| id.textseq().is_some_and(|text| text.accession.is_some());
        subjects
            .clone()
            .any(|(ids, title)| {
                let made = |ids: &BelievedIds| {
                    bioseq_title_from_source(title, || bioseq_facts(&ids.ids))
                        && ids.ids.iter().any(may_match)
                };
                ids.is_some_and(made)
            })
            .then_some(())?;
        let mut handles = Handles::default();
        let subjects: Vec<Option<Bioseq>> = subjects
            .map(|(ids, title)| {
                let ids = ids?;
                ids.ids.iter().for_each(|id| handles.add(id));
                Some(Bioseq::of(ids, title))
            })
            .collect();
        subjects
            .iter()
            .flatten()
            .filter(|bioseq| bioseq.makes_title)
            .flat_map(|bioseq| &bioseq.ids)
            .any(|id| handles.reverse_matches(id).len() > 1)
            .then(|| MadeTitles {
                protein,
                subjects,
                queries: Vec::new(),
                query_ids: QueryIds::default(),
                pending: Vec::new(),
                handles,
                found: FxHashMap::default(),
                synonyms: FxHashSet::default(),
            })
    }

    /// `MadeTitles::of` the records `subjects`, read with `-parse_deflines`.
    pub fn of_records(subjects: &[FastaRecord], protein: bool) -> Option<Self> {
        MadeTitles::of(subjects.iter().map(ids_and_title), protein)
    }

    /// Adds the next query of the run, which its batch reads and looks up: the Bioseq found.
    pub fn add_query(&mut self, ids: &BelievedIds, title: &[u8]) -> Holder {
        ids.ids.iter().for_each(|id| self.handles.add(id));
        self.query_ids.add(&ids.ids, self.queries.len());
        let query = Holder::Query(self.queries.len());
        self.queries.push(Bioseq::of(ids, title));
        self.load(query)
    }

    /// [`MadeTitles::batch_finds`] of a program whose reports do not show the record found: LOSAT's
    /// refusal of the first record that another one is found for.
    pub fn refuse_batch<'r>(
        &mut self,
        by: TitledBy,
        queries: impl IntoIterator<Item = (Option<&'r BelievedIds>, &'r [u8])>,
        loads: impl IntoIterator<Item = usize>,
        titled: Vec<Vec<Titled>>,
        last: bool,
        program: &str,
    ) -> anyhow::Result<()> {
        let finds = self.batch_finds(by, queries, loads, titled, last);
        match finds.first() {
            Some(&find) => Err(self.refusal(find, program)),
            None => Ok(()),
        }
    }

    /// One query batch of the run's report by `by`, or one of the calls that write it (`last`: its
    /// last): its queries `queries` (the ids and the title of each), then the lookups of the
    /// records `loads` of its Seq-aligns, all before the batch's first title, then the titles
    /// `titled` of each query's report. What the batch finds in the place of a record or a query
    /// where a title made before holds its id, each find once: the batch's report shows that one in
    /// the record's place, and titles it. A query whose id such a title holds comes first: NCBI's
    /// set-up reads the record found as that query, which no report of LOSAT's can show.
    pub fn batch_finds<'r>(
        &mut self,
        by: TitledBy,
        queries: impl IntoIterator<Item = (Option<&'r BelievedIds>, &'r [u8])>,
        loads: impl IntoIterator<Item = usize>,
        titled: Vec<Vec<Titled>>,
        last: bool,
    ) -> Vec<RecordFind> {
        let mut finds: Vec<RecordFind> = Vec::new();
        let mut note = |looked_up: Holder, found: Holder| {
            let find = RecordFind {
                looked_up,
                found,
                read_by: ReadBy::Reports,
            };
            if !finds.contains(&find) {
                finds.push(find);
            }
        };
        // Every query of the batch is read before its first lookup.
        let mut batch: Vec<Option<Holder>> = Vec::new();
        for (ids, title) in queries {
            batch.push(ids.map(|ids| {
                let query = Holder::Query(self.queries.len());
                let found = self.add_query(ids, title);
                if matches!(found, Holder::Subject(_)) {
                    note(query, found);
                }
                query
            }));
        }
        for subject in loads {
            let subject = Holder::Subject(subject);
            let found = self.load(subject);
            let reported = self
                .bioseq(subject)
                .is_some_and(|record| self.query_found(found, &record.best));
            if found != subject && !reported {
                note(subject, found);
            }
        }
        let earlier = self.pending.len();
        for (at, titled) in titled.into_iter().enumerate() {
            let query = batch.get(at).copied().flatten();
            let joins = by == TitledBy::HeldHits
                && self
                    .pending
                    .last()
                    .is_some_and(|held| self.same_query(held.query, query));
            match self.pending.last_mut() {
                Some(held) if joins => held.titled.extend(titled),
                _ => self.pending.push(QueryReport { query, titled }),
            }
        }
        let made = match by {
            _ if !last => 0,
            TitledBy::HeldHits => self.pending.len().saturating_sub(1),
            _ => self.pending.len(),
        };
        let reports: Vec<_> = self.pending.drain(..made).collect();
        for (at, report) in reports.into_iter().enumerate() {
            self.make_report(by, report, at.checked_sub(earlier), &mut finds);
        }
        finds
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:552-559
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:584-590
    /// The titles of one query's report, in its order; the finds of its description lines go to
    /// `finds` (`at`: the query's number in the batch, `None` in an earlier call's). Only the XML and
    /// JSON reports make the query's own title (`AcknowledgeBlastQuery` of the others reads its
    /// descriptors alone).
    fn make_report(
        &mut self,
        by: TitledBy,
        report: QueryReport,
        at: Option<usize>,
        finds: &mut Vec<RecordFind>,
    ) {
        if matches!(by, TitledBy::Hits | TitledBy::HeldHits) {
            if let Some(query) = report.query {
                self.title(query);
            }
        }
        for titled in report.titled {
            let found = match titled {
                Titled::Hit(subject) => self.load(Holder::Subject(subject)),
                Titled::Line(subject) => {
                    let subject = Holder::Subject(subject);
                    let shown = self.load(subject);
                    let line = self.bioseq(shown).and_then(|bioseq| bioseq.line.clone());
                    let (found, reported) = line.map_or((shown, false), |(key, id)| {
                        let found = self.look_up(key, &id, shown);
                        (found, self.query_found(found, &id))
                    });
                    if found != shown && !reported && !self.same_line(shown, found) {
                        let find = RecordFind {
                            looked_up: subject,
                            found,
                            read_by: ReadBy::Line(at.filter(|_| shown == subject)),
                        };
                        if !finds.contains(&find) {
                            finds.push(find);
                        }
                    }
                    found
                }
            };
            self.title(found);
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2374-2378
    /// Whether the result of the query `query` joins the held report of `held`: by the queries' ids
    /// (psiblast's rounds and deltablast's subjects are results of one query, each read again).
    fn same_query(&self, held: Option<Holder>, query: Option<Holder>) -> bool {
        let best = |holder: Option<Holder>| Some(&self.bioseq(holder?)?.best);
        best(query).is_some_and(|query| best(held) == Some(query))
    }

    /// Whether `found` is a query that the lookup of `id` finds by the query's ids, without a made
    /// title: the reports find it on their own (`query_batch::SubjectFinds`, `report::query_bioseq`).
    fn query_found(&self, found: Holder, id: &ParsedSeqId) -> bool {
        matches!(found, Holder::Query(_))
            && self.bioseq(found).is_some_and(|query| query.found_by(id))
    }

    /// Whether a description line of `shown` with the title of `found` is NCBI's line of `shown`
    /// alone: two subjects with one title, as two records whose titles are both made have.
    fn same_line(&self, shown: Holder, found: Holder) -> bool {
        let title = |holder| match holder {
            Holder::Subject(_) => self.bioseq(holder)?.line_title(self.protein),
            Holder::Query(_) => None,
        };
        title(shown).is_some_and(|line| Some(line) == title(found))
    }

    /// The refusal of the find `find`, which the call does not show (`db_subject::weak_refusal`'s
    /// words).
    pub(crate) fn refusal(&self, find: RecordFind, program: &str) -> anyhow::Error {
        let name = |holder: Holder| {
            let mut fasta = Vec::new();
            let bioseq = self.bioseq(holder).expect("a Bioseq looked up has ids");
            crate::seqid::label::fasta(&bioseq.best, &mut fasta);
            String::from_utf8_lossy(&fasta).into_owned()
        };
        let (looked_up, found) = (name(find.looked_up), name(find.found));
        let (pair, shown) = match (find.looked_up, find.found) {
            (Holder::Subject(subject), Holder::Subject(other)) => {
                let (first, second) = if subject < other {
                    (&looked_up, &found)
                } else {
                    (&found, &looked_up)
                };
                (
                    format!("the subject records {first} and {second}"),
                    "a later line or query batch shows the record found in the other's place",
                )
            }
            (Holder::Subject(_), Holder::Query(_)) => (
                format!("the query record {found} and the subject record {looked_up}"),
                "a later line or query batch shows the record found in the other's place",
            ),
            (Holder::Query(_), _) => (
                format!("the query {looked_up} and the subject record {found}"),
                "a later query batch searches the record found in the query's place",
            ),
        };
        crate::algorithm::common::database::parsed_records_refusal(format!(
            "{pair} have Seq-ids by which NCBI BLAST+ finds one for the other (once a report made a title for {found}, which has none, {shown}); this is not supported by LOSAT's {program}",
        ))
    }

    fn bioseq(&self, holder: Holder) -> Option<&Bioseq> {
        match holder {
            Holder::Subject(index) => self.subjects.get(index)?.as_ref(),
            Holder::Query(index) => self.queries.get(index),
        }
    }

    /// Looks `holder` up by its Seq-align id (`look_up`).
    pub fn load(&mut self, holder: Holder) -> Holder {
        let id = self
            .bioseq(holder)
            .and_then(|bioseq| Some((bioseq.alignment.clone()?, bioseq.best.clone())));
        id.map_or(holder, |(key, id)| self.look_up(key, &id, holder))
    }

    /// The Bioseq that the scope gives for `id`, whose handle is `key`: the one found for it
    /// before, else the query that it finds (`QueryIds::find`), else `holder`, which has it.
    fn look_up(&mut self, key: Vec<u8>, id: &ParsedSeqId, holder: Holder) -> Holder {
        let query_ids = &self.query_ids;
        let find = || query_ids.find(id).map_or(holder, Holder::Query);
        *self.found.entry(key).or_insert_with(find)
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
