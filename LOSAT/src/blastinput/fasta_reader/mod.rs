//! NCBI BLAST+'s reading of FASTA input for BLASTN, TBLASTX, TBLASTN and BLASTP: the
//! input source (`CBlastFastaInputSource`, `CBlastInput`), the readers
//! (`CBlastInputReader`, `CCustomizedFastaReader`, `CFastaReader`) and the line reader
//! (`CStreamLineReader`). Nucleotide input uses `fAssumeNuc`, protein input `fAssumeProt`;
//! the other flags are the same.
//!
//! A record keeps what the search and the reports use: the generated local ID
//! (`Query_N`, `Subject_N`), the title bytes, the residues, and the reader's messages. The
//! lowercase mask (`x_OpenMask`/`x_CloseMask`) is kept as the case of the residues: a
//! residue in a masked interval is in lower case, every other residue in upper case.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:316-361
//! `-parse_deflines` (`fParseRawID`) is `believed`; `fSkipCheck` is not set by the BLAST programs.

pub mod believed;
pub(crate) mod reader;
pub(crate) mod seq_id;
pub(crate) mod stream;
#[cfg(test)]
mod tests;

use std::borrow::Cow;
use std::io::{Read, Seek};

pub(crate) use stream::FastaStream;
use stream::LineReader;

// The record and its public methods: `crate::record` (documented as `api::FastaRecord`).
pub use crate::record::FastaRecord;

/// How an input is read: the molecule, the role's local ID prefix and whether the data
/// loaders are configured (the Seq-id path of `CBlastInputReader`).
#[derive(Clone, Copy, Debug)]
pub struct ReaderConfig {
    /// `fAssumeProt` (protein input) or `fAssumeNuc`.
    pub protein: bool,
    /// `SetQueryLocalIdMode` (`Query_`) or `SetSubjectLocalIdMode` (`Subject_`).
    pub id_prefix: &'static str,
    /// `SDataLoaderConfig::UseDataLoaders()`: `CBlastInputReader` tries the first line of
    /// a record as a Seq-id.
    pub data_loaders: bool,
    /// The program and role named in LOSAT's rejections.
    pub program: &'static str,
    pub role: &'static str,
    /// Keep the defline line of each record (`FastaRecord::source`), for the BLAST archive.
    pub keep_defline: bool,
    /// `-parse_deflines` (`believed`).
    pub parse_deflines: bool,
    /// The strand of a query's Seq-loc (`CBlastInputSourceConfig::GetStrand`), read with
    /// `-parse_deflines`.
    pub strand: crate::report::archive::bioseq::SeqLocStrand,
    /// Whether the reader knows that the run writes the archive when it keeps the deflines
    /// (`keep_defline`), and refuses what the archive cannot write as it reads
    /// (`refuse_range_in_archive`). The library API reads before it knows the formats: its
    /// subject reader then leaves two records of one weak id family to the search as the
    /// archive's reader does (`writes_archive`), which refuses them where it writes another format
    /// (`api::input::check_subject_id_families`).
    pub archive_known: bool,
    /// Whether the run writes the archive (`-outfmt 11`), whose list of the `-subject` records
    /// answers two records of one accession with and without a version, or of one name with and
    /// without an accession (`report::db_subject::archive_listed`): the subject reader leaves them
    /// to it (`believed::duplicate_id`).
    pub writes_archive: bool,
    /// Whether the deflines are kept for an archive that the argv does not ask for and for nothing
    /// else (`RecordFiles::for_unasked_archive_only`), which fails alone where it cannot write a
    /// record: the reader refuses nothing for it.
    pub unasked_archive: bool,
}

impl ReaderConfig {
    /// The same reader, keeping the defline lines (`-outfmt 11`).
    pub fn with_defline(mut self, keep: bool) -> Self {
        self.keep_defline = keep;
        self
    }

    // No NCBI counterpart: NCBI reads for one format; a caller of the library reads the records
    // before it asks for its formats (`api::read_fasta`), and the refusal comes with the search.
    /// The reader of a caller that keeps every defline, whatever the formats of its searches, and
    /// reads two subject records of one weak id family as the archive's reader does
    /// (`archive_known`).
    pub fn with_archive_unknown(mut self) -> Self {
        self.archive_known = false;
        self
    }

    /// The reader of a run that writes the archive (`-outfmt 11`) or does not (`writes_archive`).
    pub fn with_archive(mut self, writes: bool) -> Self {
        self.writes_archive = writes;
        self
    }

    /// The reader of a run that writes `files` of its records: the deflines kept for the archive
    /// and the strategy (`RecordFiles::keeps_deflines`), and the archive's checks
    /// (`with_archive`).
    pub fn with_record_files(self, files: crate::api::input::RecordFiles) -> Self {
        Self {
            unasked_archive: files.for_unasked_archive_only(),
            ..self
                .with_defline(files.keeps_deflines())
                .with_archive(files.archive)
        }
    }

    /// The reader with `-parse_deflines` or without it (`believed`).
    pub fn with_parse_deflines(mut self, parse_deflines: bool) -> Self {
        self.parse_deflines = parse_deflines;
        self
    }

    /// The reader of a nucleotide query with `-strand value`.
    pub fn with_strand(mut self, value: &str) -> Self {
        self.strand = crate::report::archive::bioseq::SeqLocStrand::of_option(value);
        self
    }

    /// The query reader of `program`.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:66-74
    pub fn query(program: &'static str, protein: bool, data_loaders: bool) -> Self {
        Self {
            protein,
            id_prefix: "Query_",
            data_loaders,
            program,
            role: "query",
            keep_defline: false,
            archive_known: true,
            writes_archive: false,
            unasked_archive: false,
            parse_deflines: false,
            strand: if protein {
                crate::report::archive::bioseq::SeqLocStrand::Unknown
            } else {
                crate::report::archive::bioseq::SeqLocStrand::Both
            },
        }
    }

    /// The subject reader of `program`.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:230-237
    pub fn subject(program: &'static str, protein: bool, data_loaders: bool) -> Self {
        Self {
            protein,
            id_prefix: "Subject_",
            data_loaders,
            program,
            role: "subject",
            keep_defline: false,
            archive_known: true,
            writes_archive: false,
            unasked_archive: false,
            parse_deflines: false,
            strand: if protein {
                crate::report::archive::bioseq::SeqLocStrand::Unknown
            } else {
                crate::report::archive::bioseq::SeqLocStrand::Both
            },
        }
    }
}

/// The longest record that LOSAT reads, gaps included: NCBI keeps positions in `TSeqPos` (32
/// bits) and BLAST's sequence lengths in `Int4`.
pub const MAX_RECORD_LETTERS: u64 = i32::MAX as u64;

/// LOSAT's refusal of a record longer than [`MAX_RECORD_LETTERS`] letters, which the reader of
/// `config` gives as it reads one (`FastaReader::check_length`) and LOSAT Web's index scan as it
/// scans one (`web/adapter/src/scan/ncbi.rs`, which cannot read such a record into the reader).
pub fn record_too_long(config: &ReaderConfig) -> ReadError {
    ReadError::Unsupported(anyhow::anyhow!(
        "a {} record longer than {MAX_RECORD_LETTERS} letters is not supported by LOSAT's {}",
        config.role,
        config.program
    ))
}

/// The letters of the gap line `line` (`>?` and what follows on its line, after NCBI's
/// `TruncateSpaces` and its change of `>?_` into `>`): the run of `N` or `X` that the reader puts
/// in the record for it (`FastaReader::parse_gap_line`, `reader::gap_line_size`), without the
/// line's warnings; `None` for a line that does not start with `>?`. LOSAT Web's index scan
/// counts a gap line's letters with it, so that its lengths are the reader's
/// (`web/adapter/src/scan/ncbi.rs`).
pub fn gap_line_letters(line: &[u8]) -> Option<u32> {
    if !line.starts_with(b">?") {
        return None;
    }
    // Only the warnings can fail, and these are dropped.
    reader::gap_line_size(line, 0, &mut |_| Ok(())).ok()
}

// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:1386-1389
/// The letter of the run that the reader puts in a record for a gap line (`AssembleSeq` without
/// `fParseGaps`, which the BLAST input does not set): `X` in a protein record, `N` in a nucleotide
/// one (the input's molecule, `FastaReader::assemble_seq`). The one producer of that letter: the
/// record's mark takes the run so (`seqid::id_scope::RecordMark::new`), makeblastdb's reader puts
/// it in a record (`writedb::fasta_source`), and LOSAT Web's index scan counts it
/// (`web/adapter/src/scan/ncbi.rs`, through `web_adapter`).
pub const fn gap_letter(protein: bool) -> u8 {
    if protein {
        b'X'
    } else {
        b'N'
    }
}

/// The whole record's letters before a `-query_loc` cut (`letters`), and, for a query whose ids
/// repeat an earlier record's (`query_batch::RepeatQuery::set_up_source`), the lower-case runs
/// `[from, to]` of the query's own record (`own_runs`, whole record, record coordinates), which
/// NCBI's FASTA reader masks for `-lcase_masking` while the scope finds the earlier record's
/// Bioseq (`FastaRecord::archive_lowercase_runs`), and the Seq-ids of that query's own record
/// (`own_ids`), whose best is the id of its Seq-loc while its `believed` holds the earlier
/// record's. Held behind `Option<Arc<UncutSource>>` on `RecordSource` so `RecordSource` stays
/// three droppable fields and 48 bytes and drops via `Arc::drop_slow`, keeping
/// `Option<Box<RecordSource>>` drop glue inline in `FastaRecord`.
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct UncutSource {
    /// The whole record's letters (or, for a repeated query with deflines, the earlier record's);
    /// `None` for a repeated query whose source keeps no letters, only its `own_ids`.
    pub letters: Option<Vec<u8>>,
    /// The lower-case runs `[from, to]` of the record's own letters where `letters` holds an
    /// earlier record's (`None` for every other record).
    pub own_runs: Option<Vec<(i32, i32)>>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:462-463
    /// For a query whose ids repeat an earlier record's (`query_batch::RepeatQuery::
    /// set_up_source_of`, whose `believed` then holds the earlier record's): the Seq-ids that
    /// `-parse_deflines` read of its own record (`Some(None)`: none, its Seq-loc takes its local
    /// id), whose best NCBI's reader gives the query's Seq-loc whatever the scope holds
    /// (`FastaRecord::seq_loc_believed`); `None` for every other record.
    pub own_ids: Option<Option<std::sync::Arc<believed::BelievedIds>>>,
}

/// The parts of a record that only the BLAST archive writes.
///
/// NCBI keeps the defline line as read in the Bioseq's `CFastaReader` user object, and the
/// whole sequence in the Bioseq of a query that `-query_loc` cuts.
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct RecordSource {
    /// The defline line as read, with its `>`, without its line end (empty when not kept).
    pub defline: Vec<u8>,
    /// The record's letters before a cut to a range (`FastaRecord::cut`), and any repeated-query
    /// own lower-case runs (`UncutSource`).
    pub uncut: Option<std::sync::Arc<UncutSource>>,
    /// The Seq-ids `-parse_deflines` read (`believed`).
    pub believed: Option<std::sync::Arc<believed::BelievedIds>>,
    /// The start of the letters after a cut to a range, in the record.
    pub cut_from: u32,
    /// The length of the record before a cut to a range (0 for a record that no range cut);
    /// BLASTX's reports read where the letters lie in the record from it and `cut_from`. 32 bits
    /// hold every record LOSAT reads (`MAX_RECORD_LETTERS`, NCBI's `TSeqPos`).
    pub uncut_length: u32,
}

// A record source stays in glibc's 64-byte chunks (48 bytes and the chunk header) with three
// droppable fields so `Option<Box<RecordSource>>` drops stay inline in `FastaRecord`.
#[cfg(target_pointer_width = "64")]
const _: () = assert!(std::mem::size_of::<RecordSource>() <= 48);

impl RecordSource {
    /// The whole record's letters kept before a cut (or an earlier record's for a repeated query).
    #[inline]
    pub fn uncut_letters(&self) -> Option<&[u8]> {
        self.uncut.as_deref()?.letters.as_deref()
    }

    /// The lower-case runs `[from, to]` of the record's own letters where `uncut` holds an
    /// earlier record's letters (`UncutSource::own_runs`), `None` for every other record.
    #[inline]
    pub fn own_runs(&self) -> Option<&[(i32, i32)]> {
        self.uncut.as_deref()?.own_runs.as_deref()
    }

    /// The Seq-ids of a repeated query's own record where `believed` holds an earlier record's
    /// (`UncutSource::own_ids`; `Some(None)`: it has none), `None` for every other record.
    #[inline]
    pub fn own_ids(&self) -> Option<Option<&believed::BelievedIds>> {
        Some(self.uncut.as_deref()?.own_ids.as_ref()?.as_deref())
    }

    /// Store the whole record's letters (`letters`) without repeated-query own runs (a repeated
    /// query keeps its own ids).
    pub fn set_uncut(&mut self, letters: Vec<u8>) {
        self.set_letters(letters, None);
    }

    /// Store an earlier record's letters (`letters`) together with the repeated query's own
    /// lower-case runs (`own_runs`), keeping its own ids.
    pub fn set_repeat_uncut(&mut self, letters: Vec<u8>, own_runs: Vec<(i32, i32)>) {
        self.set_letters(letters, Some(own_runs));
    }

    fn set_letters(&mut self, letters: Vec<u8>, own_runs: Option<Vec<(i32, i32)>>) {
        let own_ids = self
            .uncut
            .as_deref()
            .and_then(|uncut| uncut.own_ids.clone());
        self.uncut = Some(std::sync::Arc::new(UncutSource {
            letters: Some(letters),
            own_runs,
            own_ids,
        }));
    }

    /// Keep the Seq-ids of a repeated query's own record (`own`, `UncutSource::own_ids`) before
    /// `believed` takes the earlier record's. A record already set up keeps those it has.
    #[cold]
    #[inline(never)]
    pub fn set_own_ids(&mut self, own: Option<std::sync::Arc<believed::BelievedIds>>) {
        if self.own_ids().is_none() {
            std::sync::Arc::make_mut(self.uncut.get_or_insert_with(Default::default)).own_ids =
                Some(own);
        }
    }

    /// The `uncut` of the record cut from the one of this source, whose letters are `letters`:
    /// the kept whole letters, else `letters`, with a repeated query's own ids.
    fn kept_whole(&self, letters: &[u8]) -> std::sync::Arc<UncutSource> {
        match self.uncut.as_ref() {
            Some(uncut) if uncut.letters.is_some() => uncut.clone(),
            kept => std::sync::Arc::new(UncutSource {
                letters: Some(letters.to_vec()),
                own_runs: None,
                own_ids: kept.and_then(|uncut| uncut.own_ids.clone()),
            }),
        }
    }

    /// The source of a part of the record (a chunk of a split query): all of it but the whole
    /// letters, which only the archive's Bioseq of the record reads (a repeated query keeps its
    /// own ids).
    pub fn without_uncut(&self) -> Box<Self> {
        Box::new(Self {
            defline: self.defline.clone(),
            uncut: self.uncut.as_deref().and_then(|uncut| {
                let own_ids = uncut.own_ids.clone()?;
                Some(std::sync::Arc::new(UncutSource {
                    own_ids: Some(own_ids),
                    ..UncutSource::default()
                }))
            }),
            believed: self.believed.clone(),
            cut_from: self.cut_from,
            uncut_length: self.uncut_length,
        })
    }
}

/// `records` with their Seq-ids ranked with the rank of a `gi` `rank` (`FastaRecord::ranked`),
/// `None` where every record's rank as they did (none read with `-parse_deflines`, or every one
/// read with `rank`): the records of a library call's inputs (`api::input::RankedInputs`).
pub(crate) fn ranked_records(
    records: &[FastaRecord],
    rank: crate::seqid::rank::Ranked,
) -> Option<Vec<FastaRecord>> {
    let mut ranked: Option<Vec<FastaRecord>> = None;
    for (index, record) in records.iter().enumerate() {
        let again = record.ranked(rank);
        if again.is_some() && ranked.is_none() {
            let mut before = Vec::with_capacity(records.len());
            before.extend_from_slice(&records[..index]);
            ranked = Some(before);
        }
        if let Some(out) = ranked.as_mut() {
            out.push(again.unwrap_or_else(|| record.clone()));
        }
    }
    ranked
}

// What the engine reads of a record: outside the library API (`api::FastaRecord`), whose types
// these would bring along.
#[doc(hidden)]
impl FastaRecord {
    /// The Seq-ids `-parse_deflines` read, `None` without the option (and for the ids that the
    /// reports do not show, `keeping_bioseq_ids`).
    pub fn believed(&self) -> Option<&believed::BelievedIds> {
        self.source
            .as_ref()?
            .believed
            .as_deref()
            .filter(|ids| ids.shown)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:462-463
    /// The Seq-ids whose best is the id of the record's Seq-loc (`None`: its local id): the best
    /// of its OWN record's ids, whatever NCBI's scope holds for them. `believed` for every record
    /// but a repeated query, whose `believed` holds the earlier record's ids (the Bioseq that the
    /// scope finds, whose ids its reports show) and whose own are `RecordSource::own_ids`. The
    /// one producer of the query's Seq-loc id: the Seq-aligns', the archive's, and the one NCBI's
    /// formatter asks its scope for (`RecordNames::seq_id`, `archive_seq_loc`,
    /// `blast_xml::names::dropped_query_text`).
    pub fn seq_loc_believed(&self) -> Option<&believed::BelievedIds> {
        match self.source.as_deref()?.own_ids() {
            Some(own) => own.filter(|ids| ids.shown),
            None => self.believed(),
        }
    }

    /// Whether the Seq-ids `-parse_deflines` read for this record (its own too,
    /// `RecordSource::own_ids`) hold a `gi`, whose rank a read of the run's rank moves: the
    /// records whose reading in the library call's run reads its rank (`api::input::RankedInputs`).
    pub(crate) fn has_gi(&self) -> bool {
        let Some(source) = self.source.as_deref() else {
            return false;
        };
        source.believed.as_deref().is_some_and(|ids| ids.has_gi())
            || source.own_ids().flatten().is_some_and(|ids| ids.has_gi())
    }

    /// This record with its Seq-ids ranked with the rank of a `gi` `rank`, read already
    /// (`believed::BelievedIds::ranked`, its own ids' too, `RecordSource::own_ids`): a record read
    /// before the library call whose run ranks with `rank` (`api::input::RankedInputs`); `None`
    /// where its ids rank as they did. The local ID of a record that shows its ids is the best of
    /// its own (`BelievedIds::bare_id`), as its reader named it.
    pub(crate) fn ranked(&self, rank: crate::seqid::rank::Ranked) -> Option<FastaRecord> {
        let source = self.source.as_deref()?;
        let believed = source.believed.as_deref().and_then(|ids| ids.ranked(rank));
        let own_ids = source.own_ids().flatten().and_then(|ids| ids.ranked(rank));
        if believed.is_none() && own_ids.is_none() {
            return None;
        }
        let mut record = self.clone();
        let named = match source.own_ids() {
            Some(_) => own_ids.as_ref(),
            None => believed.as_ref(),
        };
        if let Some(ids) = named.filter(|ids| ids.shown) {
            record.local_id = ids.bare_id();
        }
        let kept = record.source.as_deref_mut().expect("the record's source");
        if let Some(ids) = believed {
            kept.believed = Some(std::sync::Arc::new(ids));
        }
        if let Some(ids) = own_ids {
            let mut uncut = UncutSource::clone(kept.uncut.as_deref().expect("a repeated query"));
            uncut.own_ids = Some(Some(std::sync::Arc::new(ids)));
            kept.uncut = Some(std::sync::Arc::new(uncut));
        }
        Some(record)
    }

    /// `believed`, shared (for a reader of the records that does not hold them:
    /// `query_batch::BatchCount::next_batch`).
    pub fn believed_shared(&self) -> Option<std::sync::Arc<believed::BelievedIds>> {
        self.source
            .as_ref()?
            .believed
            .clone()
            .filter(|ids| ids.shown)
    }

    /// The Seq-ids of the Bioseq that the reports do not show (`keeping_bioseq_ids`).
    fn kept_bioseq_ids(&self) -> Option<&believed::BelievedIds> {
        self.source
            .as_ref()?
            .believed
            .as_deref()
            .filter(|ids| !ids.shown)
    }

    /// The record of the Bioseq whose Seq-ids are `ids` (at least one), shown as `-parse_deflines`
    /// shows the ids it read, whose Seq-aligns take the first (`BelievedIds::of_bioseq`): the query
    /// of psiblast's and tblastn's `-in_pssm`, the PSSM's Bioseq (`pssm_search::PsiSearch::
    /// query_record`; NCBI BLAST+ 2.17.0: `Query= gi|4504347 <title>`, `qseqid` `gi|4504347`, and
    /// with `-parse_deflines` `Query= Query_1 <title>` of a local id).
    pub fn believing(mut self, ids: Vec<crate::seqid::ParsedSeqId>) -> Self {
        let believed = believed::BelievedIds::of_bioseq(
            ids,
            crate::report::archive::bioseq::SeqLocStrand::Unknown,
        );
        self.local_id = believed.bare_id();
        self.source.get_or_insert_with(Default::default).believed =
            Some(std::sync::Arc::new(believed));
        self
    }

    /// The record of the Bioseq whose Seq-ids are `ids` (at least one) that the reports show as a
    /// record without them (its local id and title, as without `-parse_deflines`), and whose
    /// Seq-aligns take the first (`seq_id`): the query of psiblast's and tblastn's `-in_pssm` whose
    /// one Seq-id is an integer local id, without `-parse_deflines` (`pssm_search::PsiSearch::
    /// query_record`; NCBI BLAST+ 2.17.0 shows the title and writes `local id 5` in the Seq-aligns).
    pub fn keeping_bioseq_ids(mut self, ids: Vec<crate::seqid::ParsedSeqId>) -> Self {
        let mut kept = believed::BelievedIds::of_bioseq(
            ids,
            crate::report::archive::bioseq::SeqLocStrand::Unknown,
        );
        kept.shown = false;
        self.source.get_or_insert_with(Default::default).believed = Some(std::sync::Arc::new(kept));
        self
    }

    /// The record's names (`RecordNames`): its local ID, its title and the Seq-ids
    /// `-parse_deflines` read.
    pub fn names(&self) -> RecordNames<'_> {
        RecordNames {
            local_id: &self.local_id,
            title: &self.title,
            believed: self.believed(),
            seq_loc: self.seq_loc_believed(),
            bioseq_ids: self.kept_bioseq_ids(),
        }
    }

    /// What `Query=` and `# Query:` show (`RecordNames::query_line`).
    pub fn query_line(&self) -> Cow<'_, [u8]> {
        self.names().query_line()
    }

    /// The id of the record in NCBI's warnings (`RecordNames::warning_id`).
    pub fn warning_id(&self) -> &[u8] {
        self.names().warning_id()
    }

    /// The Seq-id of the record in the Seq-aligns and the archive (`RecordNames::seq_id`).
    pub fn seq_id(&self) -> crate::report::seqid::SeqId<'_> {
        self.names().seq_id()
    }

    /// The record as the Seq-loc of the archive's `seq-loc-list` (`-parse_deflines`, an id that is
    /// not local): the searched interval (`x_FastaToSeqLoc`; the `to` of an empty record is -1).
    pub fn archive_seq_loc(&self) -> Option<crate::report::archive::bioseq::QuerySeqLoc<'_>> {
        let from = self.source.as_ref()?.cut_from as i32;
        self.seq_loc_believed()?
            .seq_loc(from, from + self.sequence.len() as i32 - 1)
    }

    /// The ID that the tabular formats and the reports show (`RecordNames::shown_id`).
    pub fn shown_id(&self) -> &[u8] {
        self.names().shown_id()
    }

    /// The subject ID of the tabular formats of a `-subject` record that the default report
    /// prints (`RecordNames::subject_tabular_id`).
    pub fn subject_tabular_id(&self, protein: bool) -> Result<Option<Vec<u8>>, &'static str> {
        self.names().subject_tabular_id(protein)
    }

    /// The record cut to the residues `from..to_exclusive` of a range (`-query_loc`,
    /// `-subject_loc`): the same local ID and title, the letters (their case too) of the
    /// interval, and no messages (the reader wrote them when it read the whole record).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:458-466
    /// NCBI keeps the whole record and searches the interval of its location; LOSAT keeps
    /// the interval's letters and where it lies (`seq_range::Placements`).
    pub fn cut(&self, from: usize, to_exclusive: usize) -> Self {
        Self {
            local_id: self.local_id.clone(),
            title: self.title.clone(),
            sequence: self.sequence[from..to_exclusive].to_vec(),
            warnings: Vec::new(),
            source: self.source.as_ref().map(|source| {
                Box::new(RecordSource {
                    defline: source.defline.clone(),
                    uncut: Some(source.kept_whole(&self.sequence)),
                    believed: source.believed.clone(),
                    cut_from: source.cut_from + from as u32,
                    uncut_length: source.uncut_length.max(self.sequence.len() as u32),
                })
            }),
        }
    }

    /// The defline line as read (with its `>`), when the reader kept it and the record has one.
    pub fn archive_defline(&self) -> Option<&[u8]> {
        self.source
            .as_ref()
            .map(|source| source.defline.as_slice())
            .filter(|defline| !defline.is_empty())
    }

    /// The letters of the record as the archive's Bioseq holds them: the whole record
    /// even when a range cut it.
    pub fn archive_letters(&self) -> &[u8] {
        self.source
            .as_ref()
            .and_then(|source| source.uncut_letters())
            .unwrap_or(&self.sequence)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:856-874 (the reader's mask of
    // the record's own lower-case letters)
    /// The lower-case runs `[from, to]` of the record's own letters (whole record, record
    /// coordinates), as NCBI's FASTA reader makes the `-lcase_masking` mask that the archive's and
    /// the search strategy's `LCaseMask` hold: those of `archive_letters`, also for a query whose
    /// view holds an earlier record's letters (`RecordSource::own_runs`).
    pub fn archive_lowercase_runs(&self) -> Vec<(i32, i32)> {
        match self.source.as_ref().and_then(|source| source.own_runs()) {
            Some(runs) => runs.to_vec(),
            None => crate::algorithm::common::masks::lowercase_runs(self.archive_letters()),
        }
    }

    /// The record `cut` makes, in place: the letters before `from` and from `to_exclusive` on are
    /// dropped (the room of the whole letters stays until the sequence is replaced). A record that
    /// keeps its source for outfmt 11 keeps the whole letters there first, as `cut` does.
    pub fn cut_in_place(&mut self, from: usize, to_exclusive: usize) {
        if let Some(source) = self.source.as_mut() {
            if source.uncut_letters().is_none() {
                source.uncut = Some(source.kept_whole(&self.sequence));
            }
            source.uncut_length = source.uncut_length.max(self.sequence.len() as u32);
            source.cut_from += from as u32;
        }
        self.sequence.truncate(to_exclusive);
        self.sequence.drain(..from);
        self.warnings = Vec::new();
    }
}

/// The library's `Hit::subject_title` of a subject read from FASTA: its title after the first word
/// (lossy UTF-8), `None` for a title without a space. The one producer for every program; no
/// report reads it (the reports take the title bytes by subject index).
pub(crate) fn hit_subject_title(title: &[u8]) -> Option<String> {
    title
        .iter()
        .position(|&byte| byte == b' ')
        .map(|space| String::from_utf8_lossy(&title[space + 1..]).into_owned())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1478-1486
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:552-558
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:586-589
/// The id that the reports show for a query (`Query=`, `# Query:`, the XML family's query id): that
/// of the Bioseq that NCBI's scope finds for the query's Seq-loc id (`GetSeqIdString`). With
/// `-parse_deflines` the bare id of the Seq-ids of that Bioseq (`believed`,
/// `BelievedIds::bare_id`), which for a query whose ids repeat an earlier record's of its scope
/// are that record's (`query_batch::RepeatQuery::set_up_view`; NCBI BLAST+ 2.17.0, line RG-KB item
/// 7e: `>gb|AB000001.1|ref|NP_000001.1| q one` then `>ref|NP_000001.1| q two` in one batch shows
/// the second as `Query= AB000001.1 q one`); without the option the local id. The record's own
/// `local_id` (the bare id of its own Seq-ids) stays the run's key of the query.
pub(crate) fn query_id_of<'a>(
    local_id: &'a [u8],
    believed: Option<&believed::BelievedIds>,
) -> Cow<'a, [u8]> {
    match believed {
        Some(ids) => Cow::Owned(ids.bare_id().into_bytes()),
        None => Cow::Borrowed(local_id),
    }
}

/// The names of a record that the reports show, made from its local ID, its title bytes and the
/// Seq-ids `-parse_deflines` read: the one owner of these rules, for the shared reader's records
/// (`FastaRecord::names`) and BLASTX's (`algorithm::blastx::input::FastaRecord::names`).
#[derive(Clone, Copy, Debug)]
pub struct RecordNames<'a> {
    /// The generated local ID (`Query_N`, `Subject_N`), or with `-parse_deflines` the bare id
    /// (`BelievedIds::bare_id`).
    pub local_id: &'a str,
    /// The title as read, bytes (also bytes that are not UTF-8).
    pub title: &'a [u8],
    /// The Seq-ids `-parse_deflines` read, `None` without the option.
    pub believed: Option<&'a believed::BelievedIds>,
    /// The Seq-ids whose best is the id of the record's Seq-loc (`FastaRecord::seq_loc_believed`):
    /// `believed`, but a repeated query's own record's.
    pub seq_loc: Option<&'a believed::BelievedIds>,
    /// The Seq-ids of the record's Bioseq that the reports do not show
    /// (`FastaRecord::keeping_bioseq_ids`), which its Seq-id takes; `None` for other records.
    pub bioseq_ids: Option<&'a believed::BelievedIds>,
}

/// A record whose names are a `RecordNames`: the shared reader's (`FastaRecord`) and BLASTX's
/// (`algorithm::blastx::input::FastaRecord`), for code that reads the names of either. No NCBI
/// counterpart: LOSAT has two record types (as `report::archive::requests::RequestRecord`).
pub(crate) trait NamedRecord {
    /// The record's names (the types' own `names`).
    fn names(&self) -> RecordNames<'_>;
}

impl NamedRecord for FastaRecord {
    fn names(&self) -> RecordNames<'_> {
        FastaRecord::names(self)
    }
}

impl NamedRecord for crate::algorithm::blastx::input::FastaRecord {
    fn names(&self) -> RecordNames<'_> {
        crate::algorithm::blastx::input::FastaRecord::names(self)
    }
}

impl<'a> RecordNames<'a> {
    /// What `Query=` and `# Query:` show: the title, and with `-parse_deflines` the id before it
    /// (`query_id`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:732-734
    pub fn query_line(self) -> Cow<'a, [u8]> {
        if self.believed.is_none() {
            return Cow::Borrowed(self.title);
        }
        let mut line = self.query_id().into_owned();
        if !self.title.is_empty() {
            line.push(b' ');
            line.extend_from_slice(self.title);
        }
        Cow::Owned(line)
    }

    /// The id that the reports show for the record as a query (`query_id_of`).
    pub fn query_id(self) -> Cow<'a, [u8]> {
        query_id_of(self.local_id.as_bytes(), self.believed)
    }

    /// The id of the record in NCBI's warnings (`report::query_warnings::warning_query_id`).
    pub fn warning_id(self) -> &'a [u8] {
        match self.believed {
            Some(ids) => &ids.warning_id,
            None => self.local_id.as_bytes(),
        }
    }

    /// The query ID of NCBI's warnings of a query (`report::query_warnings::warning_query_id`):
    /// the id (`warning_id`), then a space and the title's bytes, cut to 25 bytes and `.. ` when
    /// longer than 35.
    pub fn warning_query_id(self) -> Vec<u8> {
        crate::report::query_warnings::warning_query_id(self.warning_id(), self.title)
    }

    /// The Seq-id of the record in the Seq-aligns and the archive: the id of its Seq-loc
    /// (`seq_loc`).
    pub fn seq_id(self) -> crate::report::seqid::SeqId<'a> {
        match self.seq_loc.or(self.bioseq_ids) {
            Some(ids) => crate::report::seqid::SeqId::Db(&ids.best),
            None => crate::report::seqid::SeqId::Local(self.local_id),
        }
    }

    /// The ID that the tabular formats and the reports show for a record with a local
    /// ID: the title up to its first space, or the local ID when there is no title. With
    /// `-parse_deflines` the `qaccver` of its ids.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:474-504
    /// (`s_ReplaceLocalId`; see `report::` for its callers)
    pub fn shown_id(self) -> &'a [u8] {
        if let Some(ids) = self.believed {
            return &ids.tabular[2];
        }
        if self.title.is_empty() {
            self.local_id.as_bytes()
        } else {
            let end = self
                .title
                .iter()
                .position(|&byte| byte == b' ')
                .unwrap_or(self.title.len());
            &self.title[..end]
        }
    }

    /// The subject ID of the tabular formats of a `-subject` record that the default report
    /// prints (`saccver`; also `sseqid` and `sacc` of a record read without `-parse_deflines`):
    /// `report::defline::tabular_subject_id`, or with `-parse_deflines` the `saccver` of the
    /// record's ids as `report::db_subject::ParsedSubject` makes them (NCBI keeps a parsed local
    /// id, `s_ReplaceLocalId` with `parse_local`, and `GetSeqIdList` replaces an `lcl|Subject_`
    /// one with the first word of the title generated from the rest of the defline).
    /// `Ok(None)` where `GetSeqIdList` throws (`GenerateDefline` cannot decode the title,
    /// `report::tabular::SubjectLookup::Failed`); `Err` where LOSAT refuses the ids of a record
    /// read with `-parse_deflines` (`ParsedSubject::tabular_ids`; never a nucleotide record's).
    pub fn subject_tabular_id(self, protein: bool) -> Result<Option<Vec<u8>>, &'static str> {
        match self.believed {
            Some(ids) => Ok(
                crate::report::db_subject::ParsedSubject::of_record(ids, self.title)
                    .tabular_ids(protein)?
                    .map(|[_, _, saccver]| saccver),
            ),
            None => Ok(crate::report::defline::tabular_subject_id(
                self.local_id.as_bytes(),
                self.title,
                protein,
            )
            .ok()),
        }
    }
}

/// A record as the programs use it: its residues, the record cut to a range, and its title
/// bytes (the ranges in `seq_range.rs`, the query warnings, the masks and the lookup
/// tables).
pub trait InputRecord: Sized {
    /// The residues (the search's letters, lower case where the lowercase mask covers
    /// them).
    fn seq(&self) -> &[u8];

    /// The record cut to the residues `from..to_exclusive` (`FastaRecord::cut`).
    fn cut(&self, from: usize, to_exclusive: usize) -> Self;

    /// The title (`CBlastQuerySourceOM::GetTitle`: the record's title descriptor; empty
    /// without one).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:366-372
    fn title_bytes(&self) -> Cow<'_, [u8]>;

    /// The id of the record in NCBI's warnings when `-parse_deflines` read it.
    fn believed_warning_id(&self) -> Option<&[u8]>;
}

impl InputRecord for FastaRecord {
    fn seq(&self) -> &[u8] {
        &self.sequence
    }

    fn cut(&self, from: usize, to_exclusive: usize) -> Self {
        FastaRecord::cut(self, from, to_exclusive)
    }

    fn title_bytes(&self) -> Cow<'_, [u8]> {
        Cow::Borrowed(&self.title)
    }

    fn believed_warning_id(&self) -> Option<&[u8]> {
        self.believed().map(|ids| ids.warning_id.as_slice())
    }
}

/// `CObjReaderParseException`'s codes that the reader throws with these flags.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ParseErrorCode {
    /// `eEOF`: the batch ends (`GetNextSeqBatch`, `GetAllSeqs`).
    Eof,
    /// `eFormat` (`CheckDataLine`).
    Format,
    /// `eNoDefline`: the first line that is neither blank nor a comment is not a defline, under
    /// `-parse_deflines` (a reader without `fDLOptional`). The queries end with it as with any
    /// reader error; the subjects end with `GetAllSeqs`'s own error (`ReadError::into_all_seqs_error`).
    NoDefline,
}

/// Why a record was not read.
#[derive(Debug)]
pub enum ReadError {
    /// A `CObjReaderParseException` with its message (`GetMsg()`) and line.
    Parse {
        code: ParseErrorCode,
        message: String,
        line: u64,
    },
    /// Input that LOSAT rejects explicitly (`not supported by LOSAT's <PROGRAM>`).
    Unsupported(anyhow::Error),
    /// The warnings could not be written.
    Write(std::io::Error),
    /// The run's first read of an unreadable `SEQ_ID_*` value, at a record whose `-parse_deflines`
    /// ids hold a `gi` (`believed::BelievedIds::read`): the end of the running application, its
    /// post and `CATCH_ALL`'s report (`cli::NativeError::rank`).
    Rank(crate::cli::NativeError),
}

impl std::fmt::Display for ReadError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ReadError::Parse { message, .. } => f.write_str(message),
            ReadError::Unsupported(error) => write!(f, "{error:#}"),
            ReadError::Write(error) => write!(f, "{error}"),
            ReadError::Rank(error) => write!(f, "{error}"),
        }
    }
}

impl std::error::Error for ReadError {}

impl ReadError {
    /// The reader's `eNoDefline` at line `line` (`-parse_deflines`): the first line that is
    /// neither blank nor a comment, where a record starts, is not a defline. The one producer of
    /// its text: the reader's (`FastaReader::read_fasta_seq`) and the library's replay of a
    /// reading that goes on after a failed rank of a `gi` (`api::input::RankedInputs`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:386-397
    pub(crate) fn no_defline(line: u64) -> Self {
        ReadError::Parse {
            code: ParseErrorCode::NoDefline,
            message: format!(
                "CFastaReader: Input doesn't start with a defline or comment around line {line}"
            ),
            line,
        }
    }

    /// The error as the programs end with it: a reader exception is NCBI's `BLAST query
    /// error: <message>` with exit 1 (`blastinput::app::query_error`, the one producer of that
    /// line), a rejection is LOSAT's, a failed write of the messages is the write error, and a
    /// failed read of the run's rank is its end.
    pub fn into_app_error(self) -> anyhow::Error {
        match self {
            ReadError::Parse { message, .. } => crate::blastinput::app::query_error(&message),
            ReadError::Unsupported(error) => error,
            ReadError::Write(error) => error.into(),
            ReadError::Rank(error) => error.into(),
        }
    }

    /// The error as the programs end with it when it stops a read of all records
    /// (`CBlastInput::GetAllSeqs`, the subjects): `eNoDefline` is `GetAllSeqs`'s own input
    /// error (`no_defline_error`), every other error is `into_app_error`'s.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:205-214
    pub fn into_all_seqs_error(self) -> anyhow::Error {
        match self {
            ReadError::Parse {
                code: ParseErrorCode::NoDefline,
                line,
                ..
            } => no_defline_error(line),
            error => error.into_app_error(),
        }
    }
}

/// The error of `CBlastInput::GetAllSeqs` (the subjects) whose reader stopped at line `line`
/// with `eNoDefline`: a `CInputException` (`BLAST query/options error: ...`, exit 1). The text
/// ends with the NUL that `ends` writes into the stream; the error archive drops it
/// (`report::diag_log::sanitize`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:209-214
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:172-176
pub fn no_defline_error(line: u64) -> anyhow::Error {
    crate::blastinput::app::options_error(&format!(
        "Query input doesn't start with a defline or comment, line {line}\0"
    ))
}

/// NCBI's `CBlastFastaInputSource` over one opened input.
pub struct FastaInputSource<R: Read> {
    reader: reader::FastaReader<R>,
}

impl FastaInputSource<crate::blastinput::input_files::InputFile> {
    /// An input source over an opened file or standard input (`CStreamLineReader` over
    /// the argument's stream, which reads as `stream::InputBackend::of` says).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:291-300
    /// `GetConvertGapsToNs` is set only by the mapper (magicblast).
    pub fn from_file(
        file: impl Into<crate::blastinput::input_files::InputFile>,
        config: ReaderConfig,
    ) -> Self {
        Self::from_stream(FastaStream::from_file(file), config)
    }
}

impl<'a> FastaInputSource<&'a [u8]> {
    /// An input source over bytes in memory (the ABI's registered inputs), read as a
    /// regular file with the same bytes (`FastaStream::from_bytes`; test
    /// `bytes_read_as_a_file_with_the_same_bytes`).
    pub fn from_bytes(bytes: &'a [u8], config: ReaderConfig) -> Self {
        Self::from_stream(FastaStream::from_bytes(bytes), config)
    }
}

#[cfg(test)]
impl<'a> FastaInputSource<&'a [u8]> {
    /// `from_bytes` with LOSAT's bulk paths off: one byte at a time, the reference that
    /// the tests compare the bulk paths with.
    pub(crate) fn from_bytes_byte_at_a_time(bytes: &'a [u8], config: ReaderConfig) -> Self {
        let mut stream = FastaStream::from_bytes(bytes);
        stream.bulk = false;
        Self::from_stream(stream, config)
    }
}

impl<R: Read + Seek> FastaInputSource<R> {
    /// `IsIStreamEmpty` on the input, which the programs call on the query's stream before
    /// they build the input source: true when the input has only white space (`Query is
    /// Empty!`), false for a stream without a position, such as a pipe, whatever it holds.
    /// Call it before the first record is read.
    ///
    /// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:845-875
    /// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:209-214
    /// LOSAT takes the Linux branch on every platform: the oracle is NCBI BLAST+ on Linux
    /// (`AUTHORITY.md` §C1).
    pub fn stream_is_empty(&mut self) -> bool {
        self.reader.lines.stream_is_empty()
    }
}

impl<R: Read> FastaInputSource<R> {
    fn from_stream(stream: FastaStream<R>, config: ReaderConfig) -> Self {
        Self {
            reader: reader::FastaReader::new(LineReader::new(stream), config),
        }
    }

    /// LOSAT_X_QSTREAM's first reading in parts: a reader over `input`, a part of a query file that
    /// starts at a record start (`x_query_scan_par.rs`); its stream is a file's without the
    /// readable-byte hint, which only the pushback of a `\r` reads.
    #[cfg_attr(not(all(unix, feature = "parallel")), allow(dead_code))]
    pub(crate) fn x_from_reader(input: R, config: ReaderConfig) -> Self {
        Self::from_stream(FastaStream::new(input), config)
    }

    /// LOSAT_X_QSTREAM's second reading in parts: `x_from_reader` for a part whose first record the
    /// file's reader reads after `lines` lines, with the local ID `next_id`.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:48-56
    /// The BLAST programs leave `local_id_counter` at 1 (`FastaReader::new`); a part's reader starts
    /// it where the file's one reader is (`FastaReader::x_start_at`).
    #[cfg_attr(not(all(unix, feature = "parallel")), allow(dead_code))]
    pub(crate) fn x_from_reader_at(
        input: R,
        config: ReaderConfig,
        lines: u64,
        next_id: i64,
    ) -> Self {
        let mut source = Self::x_from_reader(input, config);
        source.reader.x_start_at(lines, next_id);
        source
    }

    /// LOSAT_X_QSTREAM's reading in parts: the lines read so far (`GetLineNumber`,
    /// line_reader.cpp:208-216, `LineReader::line_number`).
    #[cfg_attr(not(all(unix, feature = "parallel")), allow(dead_code))]
    pub(crate) fn x_line_number(&self) -> u64 {
        self.reader.lines.line_number()
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:370-374
    pub fn end(&mut self) -> bool {
        self.reader.lines.at_eof()
    }

    /// Whether the input's stream has seen its end (NCBI's `eofbit`), without a read: its next
    /// read reads nothing.
    pub(crate) fn input_ended(&self) -> bool {
        self.reader.lines.stream_ended()
    }

    /// The input's stream went bad (`cin`, whose tie's flush failed in the sentry of its read):
    /// it reads nothing more; a line already read and put back is still read
    /// (`LineReader::end_stream`).
    pub(crate) fn end_input(&mut self) {
        self.reader.lines.end_stream();
    }

    /// The input this source reads, given back: the bytes its stream buffered are dropped, so the
    /// caller puts the input's position where its next reading starts
    /// (`algorithm::blastx::blast_xml::prescan_queries`, which reads the query file before the
    /// search and hands the same open file to the search).
    pub(crate) fn into_input(self) -> R {
        self.reader.lines.into_input()
    }

    /// This source is NCBI's reading of the queries at its stage, batch by batch (BLASTX's search
    /// stream, LOSAT Web's ABI v1 queries of BLASTX, BLASTN's live stream of LOSAT_X_QSTREAM): its
    /// reads of the rank of a `gi` read the run's, not the copy that a query reader reads
    /// (`seqid::rank::ReaderRank`).
    pub(crate) fn reading_run(mut self) -> Self {
        self.reader.read_run_rank();
        self
    }

    /// The copy of the run's rank that this source's reads read (`seqid::rank::ReaderRank::Copy`),
    /// for a reading that enters it around its other reads (BLASTX's read before the search);
    /// `None`: the run's.
    pub(crate) fn rank_copy(&self) -> Option<crate::seqid::rank::RunRank> {
        self.reader.rank_copy().cloned()
    }

    /// The search whose records this source reads under `-parse_deflines`: a query and a subject
    /// with one id are compared (`crate::seqid::id_scope::IdScope`).
    pub fn set_id_scope(
        &mut self,
        id_scope: Option<std::sync::Arc<crate::seqid::id_scope::IdScope>>,
    ) {
        self.reader.set_id_scope(id_scope);
    }

    /// The next record (`GetNextSequence`, without the range and strand of
    /// `x_FastaToSeqLoc`, which the programs apply: `seq_range.rs`). The reader's messages
    /// go to `warn` as NCBI writes them, and are also kept in the record.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:376-387
    /// The molecule checks after it (`Nucleotide FASTA provided for protein sequence` and
    /// the reverse) cannot fail: `AssignMolType` sets the molecule of the input.
    ///
    /// A line that NCBI's data loaders would fetch as a Seq-id gives
    /// `ReadError::Unsupported`; the source is then past that one line, with the local-ID
    /// counter unchanged, so a further call reads from the next line, as NCBI's next
    /// `ReadOneSeq` does. The programs stop at the rejection (`read_all`, `read_queries`),
    /// where NCBI skips a query it cannot fetch and fails on such a subject.
    /// EXPERIMENT (LOSAT_X_BNQPACK): pack the letters of the nucleotide records read from now on;
    /// a record whose letters packed has an empty `sequence`, and `x_take_packed` gives them.
    pub fn x_pack_letters(&mut self) {
        self.reader.x_pack_letters();
    }

    /// EXPERIMENT (LOSAT_X_BNQPACK): the packed letters of the record read last, if it was packed.
    pub fn x_take_packed(&mut self) -> Option<crate::sequence::packed_letters::PackedLetters> {
        self.reader.x_take_packed()
    }

    /// Where the reading would have gone on from the query record read last, had the run's first
    /// read of its rank of a `gi` failed at its defline (`ReadOn`); `None` for a record without a
    /// `gi`, and past the records that a run's failures can reach. Taken once.
    pub(crate) fn take_read_on(&mut self) -> Option<ReadOn> {
        self.reader.take_read_on()
    }

    pub fn next_sequence(
        &mut self,
        warn: &mut dyn FnMut(&[u8]) -> std::io::Result<()>,
    ) -> Result<FastaRecord, ReadError> {
        let mut warnings = Vec::new();
        let mut record = self.reader.read_one_seq(&mut |message: &[u8]| {
            warnings.extend_from_slice(message);
            warn(message)
        })?;
        record.warnings = warnings;
        Ok(record)
    }

    /// `next_sequence`, keeping `sequence` in upper case and returning its lowercase mask
    /// intervals directly when `keep_masks` is set, without retaining the warnings already written
    /// to `warn` (for `algorithm::blastx::input_source`).
    pub(crate) fn next_sequence_upper(
        &mut self,
        keep_masks: bool,
        warn: &mut dyn FnMut(&[u8]) -> std::io::Result<()>,
    ) -> Result<UpperRecord, ReadError> {
        self.reader.read_one_seq_upper(keep_masks, warn)
    }
}

/// A FASTA record with upper-case letters and its lowercase mask intervals
/// (`FastaInputSource::next_sequence_upper`).
pub(crate) type UpperRecord = (FastaRecord, Vec<(i32, i32)>);

/// All records of an input (`CBlastInput::GetAllSeqs`, the subjects): the messages go to
/// `warn` as they are written; a reader error stops the reading.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:198-219
/// `eNoDefline` needs a reader without `fDLOptional`; the error is returned as the reader gave
/// it, and a caller that reads subjects ends with `ReadError::into_all_seqs_error`.
pub fn read_all<R: Read>(
    source: &mut FastaInputSource<R>,
    warn: &mut dyn FnMut(&[u8]) -> std::io::Result<()>,
) -> Result<Vec<FastaRecord>, ReadError> {
    let mut records = Vec::new();
    while !source.end() {
        match source.next_sequence(warn) {
            Ok(record) => records.push(record),
            Err(ReadError::Parse {
                code: ParseErrorCode::Eof,
                ..
            }) => break,
            Err(error) => return Err(error),
        }
    }
    Ok(records)
}

/// The subjects of `-subject` as NCBI reads them while it processes the arguments
/// (`ReadSequencesToBlast`): every record, with the reader's messages written to `warn` as
/// each record is read; a record whose interval of `range` (`-subject_loc`) starts more than
/// one letter past its end stops the reading after that record, with NCBI's range error. The
/// records are returned whole (`seq_range::cut_subjects` cuts them to `range`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:221-247
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:198-219
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:450-453
/// `eNoDefline` needs a reader without `fDLOptional` (`-parse_deflines`): it is `GetAllSeqs`'s
/// `CInputException` (`no_defline_error`). The range's `CInputException` is also
/// `BLAST query/options error: ...` (`seq_range::record_interval`, `app::options_error`); any other
/// reader exception is `BLAST query error: ...` (`ReadError::into_all_seqs_error`). The source's
/// `ReaderConfig::subject` carries `read_proteins` and the data loaders of `dlconfig`;
/// `gaps_to_Ns` is the mapper's; LOSAT keeps the lowercase mask in every record
/// (`FastaRecord::sequence`).
pub fn read_subjects<R: Read>(
    source: &mut FastaInputSource<R>,
    range: Option<&crate::blastinput::seq_range::SequenceRange>,
    warn: &mut dyn FnMut(&[u8]) -> std::io::Result<()>,
) -> anyhow::Result<Vec<FastaRecord>> {
    read_subjects_map(source, range, warn, Ok)
}

/// `read_subjects`, with each record given to `convert` as soon as it has been read and its
/// range checked; the results are kept in record order. A caller that keeps a smaller form of a
/// record (`sequence::packed_subject`) never holds the letters of the whole set at once. An
/// error of `convert` ends the reading with that error.
pub fn read_subjects_map<R: Read, T>(
    source: &mut FastaInputSource<R>,
    range: Option<&crate::blastinput::seq_range::SequenceRange>,
    warn: &mut dyn FnMut(&[u8]) -> std::io::Result<()>,
    convert: impl FnMut(FastaRecord) -> anyhow::Result<T>,
) -> anyhow::Result<Vec<T>> {
    read_subjects_with(source, range, |source| source.next_sequence(warn), convert)
}

/// `read_subjects_map` reading each record with `FastaInputSource::next_sequence_upper` (upper-case
/// letters and direct mask intervals, without copying warnings into the record).
pub(crate) fn read_subjects_upper<R: Read, T>(
    source: &mut FastaInputSource<R>,
    range: Option<&crate::blastinput::seq_range::SequenceRange>,
    keep_masks: bool,
    warn: &mut dyn FnMut(&[u8]) -> std::io::Result<()>,
    mut convert: impl FnMut(FastaRecord, Vec<(i32, i32)>) -> anyhow::Result<T>,
) -> anyhow::Result<Vec<T>> {
    read_subjects_with(
        source,
        range,
        |source| source.next_sequence_upper(keep_masks, warn),
        |(record, masks)| convert(record, masks),
    )
}

fn read_subjects_with<R: Read, Raw, T>(
    source: &mut FastaInputSource<R>,
    range: Option<&crate::blastinput::seq_range::SequenceRange>,
    mut next: impl FnMut(&mut FastaInputSource<R>) -> Result<Raw, ReadError>,
    mut convert: impl FnMut(Raw) -> anyhow::Result<T>,
) -> anyhow::Result<Vec<T>>
where
    Raw: HasSequenceLen,
{
    use crate::blastinput::seq_range::{record_interval, RecordInterval};
    let mut records = Vec::new();
    while !source.end() {
        match next(source) {
            Ok(raw) => {
                if let Some(range) = range {
                    if record_interval(range, raw.sequence_len()) == RecordInterval::PastEnd {
                        return Err(crate::blastinput::app::options_error(
                            "Invalid from coordinate (greater than sequence length)",
                        ));
                    }
                }
                records.push(convert(raw)?);
            }
            Err(ReadError::Parse {
                code: ParseErrorCode::Eof,
                ..
            }) => break,
            Err(error) => return Err(error.into_all_seqs_error()),
        }
    }
    Ok(records)
}

trait HasSequenceLen {
    fn sequence_len(&self) -> usize;
}

impl HasSequenceLen for FastaRecord {
    fn sequence_len(&self) -> usize {
        self.sequence.len()
    }
}

impl HasSequenceLen for (FastaRecord, Vec<(i32, i32)>) {
    fn sequence_len(&self) -> usize {
        self.0.sequence.len()
    }
}

/// The queries of an input read to its end, as NCBI's batches read them one record at a
/// time (`CBlastInput::GetNextSeqBatch`): the records, and how the reading ended. The
/// caller cuts the batches (`query_batch.rs`) and writes each record's messages when its
/// batch is read.
#[derive(Debug)]
pub struct QueryRecords {
    pub records: Vec<FastaRecord>,
    pub end: QueryEnd,
}

/// How the reading of the queries ended.
#[derive(Debug)]
pub enum QueryEnd {
    /// `End()`: the line reader is at the end of the input.
    Input,
    /// `eEOF` from the reader (only blank and comment lines were left; no record follows):
    /// the batch being read ends there, after `warnings`, the messages that the reader wrote
    /// after the last record (a query defline whose rank of a `gi` failed, which NCBI's batch
    /// reader skips: `FastaReader::read_one_seq_inner`).
    EofError { warnings: Vec<u8> },
    /// Another reader error, thrown while reading the record after `records`, with the
    /// messages written before it.
    Error { error: ReadError, warnings: Vec<u8> },
}

/// Where NCBI's batch reader of the queries goes on from a query record whose `-parse_deflines`
/// ids hold a `gi`, had the run's read of its rank failed at the record's defline
/// (`FastaReader::read_one_seq_inner`): the reader posts the failure after the defline's
/// messages and reads on from the line after the defline as the start of a record. The reader
/// notes it for the queries' first records with a `gi` (`FastaReader::read_on_noted`; a run fails
/// at most twice, `seqid::rank::failures_left`), where a library call that reads the records with
/// its own rank later replays it (`api::input::RankedInputs`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct ReadOn {
    /// The bytes of the record's messages (`FastaRecord::warnings`) that its defline wrote before
    /// the read of the rank: the ones written before the post.
    pub(crate) defline_warnings: usize,
    /// The line of the record's first data or gap line, where the reading on stops with the
    /// reader's `eNoDefline` (`ReadError::no_defline`); `None`: the record has none, and the
    /// reading on skips it (the next record's defline or the end of the input follows).
    pub(crate) data_line: Option<u64>,
}

/// A note of `read_queries_noting`: where the reading would have gone on from a query record
/// (`ReadOn`).
#[derive(Clone, Debug)]
pub(crate) struct QueryReadOn {
    /// The record's ids, the handle that its `RecordSource::believed` holds (one per record read),
    /// by which a reader of the records finds it; `None`: the record whose reader error ended the
    /// reading (`QueryEnd::Error`), which has no record.
    pub(crate) ids: Option<std::sync::Arc<believed::BelievedIds>>,
    pub(crate) read_on: ReadOn,
}

/// `read_queries`, with the reader's notes of where the reading would have gone on after a failed
/// rank of a `gi` (`QueryReadOn`): the library's reading of the queries, before any call, outside
/// any run, whose call later reads its own rank (`api::input::RankedInputs`).
pub(crate) fn read_queries_noting<R: Read>(
    source: &mut FastaInputSource<R>,
) -> (QueryRecords, Vec<QueryReadOn>) {
    let mut noted = Vec::new();
    let records = read_queries_with(source, |source, index| {
        if let Some(read_on) = source.take_read_on() {
            noted.push((index, read_on));
        }
    });
    // The records' handles of their ids are cloned once the reading is over: the reader changes
    // the ids of the record it reads through its one handle (`FastaReader::add_to_id_scope`).
    let mut notes: Vec<QueryReadOn> = noted
        .into_iter()
        .filter_map(|(index, read_on)| {
            let ids = records.records[index].source.as_deref()?.believed.clone()?;
            Some(QueryReadOn {
                ids: Some(ids),
                read_on,
            })
        })
        .collect();
    if matches!(records.end, QueryEnd::Error { .. }) {
        if let Some(read_on) = source.take_read_on() {
            notes.push(QueryReadOn { ids: None, read_on });
        }
    }
    (records, notes)
}

/// Reads all queries (`GetNextSeqBatch` until `End()`): the messages are kept with the
/// records (written later, batch by batch, by the caller).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:134-171
/// The `catch` of `const exception&` skips a query whose Seq-id was not found or whose
/// range does not fit (`seq_range.rs`); LOSAT rejects Seq-id lines.
/// The programs read their queries ahead (`read_queries_ahead`); this reading, which reads the
/// reader's rank of a `gi` (a query reader's own copy of the run's, `seqid::rank::ReaderRank`)
/// and leaves no read for the run, is the tests' reading of the command line's records.
#[cfg(test)]
pub fn read_queries<R: Read>(source: &mut FastaInputSource<R>) -> QueryRecords {
    read_queries_with(source, |_, _| {})
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:134-171
/// `read_queries` of a run that reads its queries before its search, where NCBI reads them batch
/// by batch, each batch before its search and its loads of the database's subjects: the records
/// are read with the reader's copy of the run's rank of a `gi` as at its start
/// (`seqid::rank::ReaderRank::Copy`), whose reads give the records and posts that the run's
/// would, and the reads that failed there
/// are left for the run to make where its batch loop reaches them
/// (`seqid::rank::defer_query_reads`, `seqid::rank::read_queries_before`; line DBID item
/// seqrank-batch-order, review 3 B2).
pub(crate) fn read_queries_ahead<R: Read>(source: &mut FastaInputSource<R>) -> QueryRecords {
    let mut records = Vec::new();
    let end = read_queries_ahead_into(source, |_, record, _| records.push(record));
    QueryRecords { records, end }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:134-171
/// The reading of every run that reads its queries before its search (`read_queries_ahead`;
/// BLASTN's stores of the records, `x_read_queries_packed` and LOSAT_X_BNQPARTS's
/// `x_query_drop::read_parts`): `read_queries_into` with the reader's copy of the run's rank of a
/// `gi` as at its start (`FastaReader::ahead_rank`, taken where the reader was built), which the
/// reading's other reads read too, and the reads that failed there (counted on that copy, the one
/// the reader's reads move), each noted with the number of query records read before it, left
/// for the run's batch loop
/// (`seqid::rank::defer_query_reads`, `query_batch::read_batch_ranks`), which makes them where
/// NCBI's reading of their batch does (line DBID item seqrank-batch-order, review 3 B2). A
/// reading that made the run's reads itself would make them before the loads of the database's
/// subjects of the batches before (`SubjectRank::at_load`).
pub(crate) fn read_queries_ahead_into<R: Read>(
    source: &mut FastaInputSource<R>,
    mut take: impl FnMut(&mut FastaInputSource<R>, FastaRecord, usize),
) -> QueryEnd {
    let rank = source.reader.ahead_rank();
    let copy = crate::seqid::rank::enter(rank.clone());
    let mut deferred = Vec::new();
    let mut left = rank.failures_left();
    let mut note = |read: usize, deferred: &mut Vec<usize>| {
        let now = rank.failures_left();
        deferred.resize(deferred.len() + usize::from(left.saturating_sub(now)), read);
        left = now;
    };
    let (read, end) = read_queries_into(source, |source, record, index| {
        take(source, record, index);
        note(index, &mut deferred);
    });
    note(read, &mut deferred);
    drop(copy);
    crate::seqid::rank::defer_query_reads(&deferred);
    end
}

/// EXPERIMENT (LOSAT_X_BNQPACK): `read_queries_ahead` with the letters of each record packed as it
/// is read (`FastaInputSource::x_pack_letters`), so the letters of the whole input are never held:
/// the records (a packed one without letters) and the packed letters of the packed ones, with
/// their positions among the records, in order.
pub fn x_read_queries_packed<R: Read>(
    source: &mut FastaInputSource<R>,
) -> (
    QueryRecords,
    Vec<(usize, crate::sequence::packed_letters::PackedLetters)>,
) {
    source.x_pack_letters();
    let mut records = Vec::new();
    let mut packed = Vec::new();
    let end = read_queries_ahead_into(source, |source, record, index| {
        records.push(record);
        if let Some(letters) = source.x_take_packed() {
            packed.push((index, letters));
        }
    });
    packed.shrink_to_fit();
    (QueryRecords { records, end }, packed)
}

/// `read_queries`, with `read` called after each record is read (with its position), before the
/// next one.
fn read_queries_with<R: Read>(
    source: &mut FastaInputSource<R>,
    mut read: impl FnMut(&mut FastaInputSource<R>, usize),
) -> QueryRecords {
    let mut records = Vec::new();
    let (_, end) = read_queries_into(source, |source, record, index| {
        records.push(record);
        read(source, index);
    });
    QueryRecords { records, end }
}

/// The reading of the query records (`GetNextSeqBatch` until `End()`): each record read is handed
/// to `take` with its position, before the next one is read; gives how many were read and what
/// ended the reading.
fn read_queries_into<R: Read>(
    source: &mut FastaInputSource<R>,
    mut take: impl FnMut(&mut FastaInputSource<R>, FastaRecord, usize),
) -> (usize, QueryEnd) {
    let mut read = 0;
    loop {
        if source.end() {
            return (read, QueryEnd::Input);
        }
        let mut warnings = Vec::new();
        match source.next_sequence(&mut |message: &[u8]| {
            warnings.extend_from_slice(message);
            Ok(())
        }) {
            Ok(record) => {
                take(source, record, read);
                read += 1;
            }
            Err(ReadError::Parse {
                code: ParseErrorCode::Eof,
                ..
            }) => return (read, QueryEnd::EofError { warnings }),
            Err(error) => return (read, QueryEnd::Error { error, warnings }),
        }
    }
}
