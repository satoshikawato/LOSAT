//! The subjects of the tabular reports with a field list (outfmt 6 and 7 other than the default
//! `std` fields with a tab, outfmt 10 and 20; `report::tabular`), as the programs' adapters hand
//! them to the shared writer: the values of a FASTA subject or a database sequence that its rows
//! show, the taxonomy of the reported database sequences, and outfmt 20's line of the field names
//! with its formatter's warning. For the programs whose subjects are nucleotide sequences;
//! `program` names the program in LOSAT's refusals. BLASTN (line CLI C2, PR 1; its outfmt 20 line
//! and warning are its own, DECISIONS 6), TBLASTN and TBLASTX (PR 2) use it.
//!
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:837-851

use std::borrow::Cow;
use std::io::Write;
use std::sync::Arc;

use anyhow::Result;

use crate::blastinput::fasta_reader::FastaRecord;
use crate::report::db_subject::ParsedSubject;
use crate::report::tabular::{
    DeflineIds, TabularField, TabularKind, TabularNames, TabularSpec, TabularSubject,
    TabularTaxonomy,
};
use crate::seqdb::SeqDb;

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-908
/// The fields that enter `SetFields`' block of the coordinates, the rows and the counts
/// (`SetCounts`), besides `nident` with a positive engine count (`num_ident` of the Seq-align).
pub(crate) const COUNTS_BLOCK: [TabularField; 16] = [
    TabularField::QueryStart,
    TabularField::QueryEnd,
    TabularField::SubjectStart,
    TabularField::SubjectEnd,
    TabularField::AlignmentLength,
    TabularField::Gaps,
    TabularField::GapOpenings,
    TabularField::QuerySeq,
    TabularField::SubjectSeq,
    TabularField::Positives,
    TabularField::Mismatches,
    TabularField::PercentPositives,
    TabularField::PercentIdentical,
    TabularField::QueryFrame,
    TabularField::Btop,
    TabularField::SubjectStrand,
];

/// The tabular id of one subject that the default fields print (`saccver`; for a subject without
/// parsed Seq-ids also its `sseqid` and `sacc`), as the programs' lists of them hold it by subject
/// index or rank: `None` where NCBI's `GetSeqIdList` makes none and `SetSubjectId` throws
/// (`report::tabular::SubjectLookup::Failed`), whose rows NCBI writes with its catch's values or
/// stops at (`report::tabular::row_stop_end`).
pub(crate) type SubjectId = Option<Arc<[u8]>>;

/// The bytes of `ids[s_idx]` (`SubjectId`) that a row prints: empty where the lookup fails, whose
/// default fields' rows stop before them (`report::tabular::TabularRows::default_stop`), or where
/// `ids` has no such subject.
#[inline]
pub(crate) fn printed_id(ids: &[SubjectId], s_idx: usize) -> &[u8] {
    ids.get(s_idx)
        .and_then(Option::as_deref)
        .unwrap_or_default()
}

/// The subjects as the report shows them, by subject index (a subject set) or rank (the
/// reported sequences of a database).
pub(crate) enum TabularSubjects<'a> {
    /// The records of `-subject`: the tabular id of each (`sseqid`, `sacc`, `saccver`; the
    /// default report's), the length of its record, and the ones whose ids `-parse_deflines`
    /// read (empty without the option).
    Records {
        ids: &'a [SubjectId],
        /// `Sync`, so that the subjects are shared by the threads of a parallel writer.
        length: &'a (dyn Fn(usize) -> usize + Sync),
        parsed: &'a [Option<Arc<ParsedSubject>>],
        /// The records, by subject index: the Seq-align id (`FastaRecord::local_id`) of one whose
        /// lookup fails (`None` in `ids`) and the first word of the title that `sall*` print.
        records: &'a [FastaRecord],
        /// The queries whose Bioseqs NCBI's scope finds for records, by the call's query and the
        /// subject index as the ordinal (`report::query_bioseq::check` of a `-subject` run, line
        /// RG-XT item X7-6): such a row shows the query's, as `Database`'s `seen` does
        /// (`TabularSubjects::values_for`). The default finds none: the rows are the records'.
        seen: crate::report::query_bioseq::FoundFrom<'a>,
    },
    /// The reported sequences of a database: their tabular ids (`saccver`,
    /// `common::database::tabular_subject_ids`), ordinal ids, records (with
    /// the stored title of a sequence without parsed Seq-ids), parsed Seq-ids (empty when none
    /// has them), the names of the sources from which NCBI makes empty stored titles (empty when
    /// none has one), lengths, and taxonomy (empty when no field shows it).
    Database {
        ids: &'a [SubjectId],
        ordinals: &'a [u32],
        /// The OID of each ordinal id, which names a sequence without parsed Seq-ids.
        oids: crate::seqdb::OidMap<'a>,
        records: &'a [FastaRecord],
        parsed: &'a [Option<Arc<ParsedSubject>>],
        sources: &'a [crate::report::defline::SourceTaxname],
        lengths: &'a [usize],
        taxonomy: &'a [TabularTaxonomy],
        /// What the reports do at each subject (`report::db_subject::HitLoads`, by the subjects'
        /// key here): a subject whose load throws writes its rows as NCBI's `catch` leaves them
        /// (`report::tabular::SubjectLookup::Throws`).
        loads: &'a crate::report::db_subject::HitLoads,
        /// The queries whose Bioseqs NCBI's scope finds for reported sequences, by the call's
        /// query and the ordinal id (`report::query_bioseq`): such a row shows the query's
        /// (`TabularSubjects::values_for`).
        seen: crate::report::query_bioseq::FoundFrom<'a>,
    },
}

/// The values of one subject that its rows show (`TabularSubject` without the coverages).
pub(crate) struct SubjectValues<'a> {
    id: Cow<'a, [u8]>,
    accession: Cow<'a, [u8]>,
    accession_version: Cow<'a, [u8]>,
    gi: i64,
    all_ids: Vec<DeflineIds>,
    titles: Option<Vec<&'a [u8]>>,
    length: usize,
    taxonomy: Cow<'a, TabularTaxonomy>,
    /// How the lookups of a subject fail (`FailedLookup`), `None` where they do not.
    failed: Option<FailedValues<'a>>,
    /// The subject index (`TabularSubject::index`).
    index: usize,
}

/// The values of `FailedLookup` that a subject's rows show where its lookups fail.
pub(crate) struct FailedValues<'a> {
    /// The Seq-align id as `sallseqid` and `sallacc` print it (`FailedLookup::full`,
    /// `accession`).
    pub(crate) align_id: [Cow<'a, [u8]>; 2],
    /// Whether `SetSubjectId` throws (`FailedLookup::subject_id`).
    pub(crate) subject_id: bool,
    /// Whether `x_SetSubjectIds` throws, after the lines that `SubjectValues::all_ids` then holds
    /// (`FailedLookup::all_ids`).
    pub(crate) all_ids: bool,
    /// Where the load of the subject throws before both (`report::tabular::ThrownLookup`): the
    /// Seq-align id's GI, the exception, and whether only `GetBioseqNoData` throws
    /// (`ParsedSubject::bioseq_load_throws`).
    pub(crate) thrown: Option<(i64, &'a crate::ncbi_exception::NcbiException, bool)>,
    /// Whether the scope's Bioseq handle of the subject is empty (`FailedLookup::empty_handle`).
    pub(crate) empty_handle: bool,
}

impl<'a> FailedValues<'a> {
    /// The failure of a `-subject` record or a database sequence with parsed Seq-ids whose
    /// `SetSubjectId` throws where `subject_id` (`ParsedSubject::tabular_ids` gave none) and whose
    /// `x_SetSubjectIds` throws where `all_ids` (`AllTabularIds::failed`), `None` where neither.
    /// A database sequence whose Bioseq the scope does not get (`ParsedSubject::empty_handle`)
    /// fails on its empty handle instead (`FailedLookup::empty_handle`): `SetSubjectId` throws,
    /// and `GetBioseqLength` before `x_SetSubjectIds`.
    pub(crate) fn of_parsed(
        subject: &ParsedSubject,
        subject_id: bool,
        all_ids: bool,
    ) -> Option<Self> {
        let empty_handle = subject.empty_handle();
        (subject_id || all_ids || empty_handle).then(|| {
            let [full, accession] = subject.alignment_tabular_ids();
            FailedValues {
                align_id: [Cow::Owned(full), Cow::Owned(accession)],
                subject_id: subject_id || empty_handle,
                all_ids: all_ids && !empty_handle,
                thrown: None,
                empty_handle,
            }
        })
    }

    /// The failure of a database sequence with parsed Seq-ids whose load throws with `exception`
    /// where the query's batch has its prefetch off (`report::db_subject::HitLoads::thrown`), where
    /// `bioseq_only` only the build of its Bioseq throws while `sequence::GetLength` succeeds
    /// (`report::tabular::ThrownLookup::bioseq_only`: `ParsedSubject::throw_keeps_length` of its own
    /// load; a deltablast domain section's subject whose `-db` load throws,
    /// `HitLoads::section_thrown`, whose length the domain loader reads).
    pub(crate) fn thrown(
        subject: &ParsedSubject,
        exception: &'a crate::ncbi_exception::NcbiException,
        bioseq_only: bool,
    ) -> Self {
        let [full, accession] = subject.alignment_tabular_ids();
        FailedValues {
            align_id: [Cow::Owned(full), Cow::Owned(accession)],
            subject_id: false,
            all_ids: false,
            thrown: Some((subject.alignment_gi(), exception, bioseq_only)),
            empty_handle: false,
        }
    }

    /// The lookup of a subject that fails as these values say, with the definition lines' ids
    /// `all_ids` that `x_SetSubjectIds` pushed before it threw (`TabularSubject::lookup`).
    pub(crate) fn lookup<'s>(
        &'s self,
        all_ids: &'s [crate::report::tabular::DeflineIds],
    ) -> crate::report::tabular::SubjectLookup<'s> {
        match self.thrown {
            Some((gi, exception, bioseq_only)) => crate::report::tabular::SubjectLookup::Throws(
                crate::report::tabular::ThrownLookup {
                    full: &self.align_id[0],
                    gi,
                    accession: &self.align_id[1],
                    exception,
                    bioseq_only,
                },
            ),
            None => crate::report::tabular::SubjectLookup::Failed(
                crate::report::tabular::FailedLookup {
                    full: &self.align_id[0],
                    accession: &self.align_id[1],
                    subject_id: self.subject_id,
                    all_ids: self.all_ids.then_some(all_ids),
                    empty_handle: self.empty_handle,
                },
            ),
        }
    }
}

impl<'a> SubjectValues<'a> {
    /// The values of the database sequence `subject` (subject index `index`) whose load throws
    /// with `exception` (`FailedValues::thrown`): its rows print none of its own values (NCBI's
    /// `catch` leaves the subject block's members as the rows before set them), and NCBI reads
    /// none of its ids, titles or taxonomy, which LOSAT does not check; of `length`, its own
    /// length, the rows print the length that NCBI reads after the `catch`
    /// (`ParsedSubject::thrown_length`).
    pub(crate) fn thrown(
        subject: &ParsedSubject,
        exception: &'a crate::ncbi_exception::NcbiException,
        length: usize,
        index: usize,
    ) -> Self {
        SubjectValues {
            id: Cow::Borrowed(&[]),
            accession: Cow::Borrowed(&[]),
            accession_version: Cow::Borrowed(&[]),
            gi: 0,
            all_ids: Vec::new(),
            titles: None,
            // No domain database in these programs' scopes.
            length: subject.thrown_length(length, None),
            taxonomy: Cow::Owned(TabularTaxonomy::default()),
            failed: Some(FailedValues::thrown(
                subject,
                exception,
                subject.throw_keeps_length(),
            )),
            index,
        }
    }
}

impl<'a> SubjectValues<'a> {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:808-871
    /// The values of the subject `subject` with parsed Seq-ids (subject index `index`) that the
    /// fields of `spec` show: a database sequence's (`titles`: its definition lines' titles) or a
    /// `-subject` Bioseq's (no definition lines: `stitle` and `salltitles` `N/A`), of `length`
    /// letters (its own; `slen` prints the length that NCBI reads by the Seq-align id,
    /// `ParsedSubject::read_length`) and the taxonomy `taxonomy`, the ids of a protein's where
    /// `protein` (`ParsedSubject::tabular_ids`). `refused` is LOSAT's refusal of ids it does not
    /// write as NCBI. The one maker of such values for blast_formatter (decision F3-16 of line
    /// RG); the search programs' copies fold onto it (`TabularSubjects::values`, DESIGN_F3_TAB
    /// O7).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn of_parsed(
        subject: &'a ParsedSubject,
        spec: &TabularSpec,
        length: usize,
        taxonomy: Cow<'a, TabularTaxonomy>,
        protein: bool,
        titles: bool,
        index: usize,
        refused: impl Fn(&str) -> anyhow::Error,
    ) -> Result<Self> {
        let ids = subject.tabular_ids(protein).map_err(&refused)?;
        let all = if spec.needs().all_deflines {
            subject.all_tabular_ids(protein).map_err(&refused)?
        } else {
            Default::default()
        };
        let failed = FailedValues::of_parsed(subject, ids.is_none(), all.failed);
        let [id, accession, accession_version] = ids.unwrap_or_default();
        Ok(SubjectValues {
            id: Cow::Owned(id),
            accession: Cow::Owned(accession),
            accession_version: Cow::Owned(accession_version),
            gi: subject.tabular_gi(),
            all_ids: all.ids,
            titles: titles.then(|| {
                subject
                    .deflines()
                    .iter()
                    .map(|defline| defline.title.as_deref().unwrap_or_default())
                    .collect()
            }),
            // `GetSequenceLength`'s, by the Seq-align id.
            length: if spec.has(TabularField::SubjectLength) {
                subject.read_length(length)
            } else {
                0
            },
            taxonomy,
            failed,
            index,
        })
    }

    /// These values with the `sall` ids of `other` (blast_formatter's subject Bioseq whose
    /// local ids `s_ReplaceLocalId` replaces with another flag for `sall` than for the subject
    /// id; the `sall` ids of such a record, `ParsedSubject::of_record`, never fail).
    pub(crate) fn with_all_ids_of(mut self, other: SubjectValues<'a>) -> Self {
        self.all_ids = other.all_ids;
        self
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:534-596,853-860
    /// Gives these values of a request Bioseq that carries definition lines of its own (an
    /// `ASN1_BlastDefLine` user object) the `sall` ids, titles and taxonomy of `other`, the
    /// values of those lines as a database sequence's (`x_SetSubjectIds`, `stitle`, `x_SetTaxInfo`
    /// read them there); the subject id, accession and length stay the Bioseq's own.
    pub(crate) fn take_deflines_of(&mut self, other: SubjectValues<'a>) {
        self.all_ids = other.all_ids;
        self.titles = other.titles;
        self.taxonomy = other.taxonomy;
    }

    /// The values of the database sequence `oid` without parsed Seq-ids (subject index `index`)
    /// that blast_formatter shows: [`SubjectValues::stored`] of the id that its stored title
    /// `title` gives (`common::database::tabular_subject_id`).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn of_stored(
        title: &'a [u8],
        source: &crate::report::defline::SourceTaxname,
        oid: crate::seqdb::Oid,
        spec: &TabularSpec,
        length: usize,
        taxonomy: TabularTaxonomy,
        protein: bool,
        index: usize,
        program: &str,
    ) -> Result<Self> {
        use crate::algorithm::common::database::{tabular_subject_id, TabularSubjectId};
        let found = tabular_subject_id(title, source, oid, protein, program)?;
        let accession = match found {
            TabularSubjectId::Unknown(_) => None,
            found => Some(Cow::Owned(found.accession().into_owned())),
        };
        Ok(SubjectValues::stored(
            accession,
            title,
            source,
            oid,
            spec,
            length,
            Cow::Owned(taxonomy),
            protein,
            index,
        ))
    }

    /// The values of the database sequence `oid` without parsed Seq-ids (subject index `index`)
    /// whose stored title `title` (an empty one made from the name of its `source`) gives the
    /// accession `accession` (`common::database::TabularSubjectId::accession`: the title's first
    /// word, or the general id's content label), `None` where it gives none: the first word for
    /// every id, `gnl|BL_ORD_ID|n` for the general id's `sseqid` (`tabular_seqid`,
    /// `CShowBlastDefline::GetSeqIdList`), the lookup failing where there is no id (`GetSeqIdList`
    /// throws for the general id, in `SetSubjectId` and `x_SetSubjectIds`), its one definition
    /// line's title, `length` letters (`slen`) and the taxonomy `taxonomy`. The one maker of such
    /// values: the search programs' (`TabularSubjects::values`) and blast_formatter's
    /// (`of_stored`).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn stored(
        accession: Option<Cow<'a, [u8]>>,
        title: &'a [u8],
        source: &crate::report::defline::SourceTaxname,
        oid: crate::seqdb::Oid,
        spec: &TabularSpec,
        length: usize,
        taxonomy: Cow<'a, TabularTaxonomy>,
        protein: bool,
        index: usize,
    ) -> Self {
        let failed = accession.is_none().then(|| {
            let [full, accession] = crate::algorithm::common::database::failed_general_lookup(oid);
            FailedValues {
                align_id: [Cow::Owned(full), Cow::Owned(accession)],
                subject_id: true,
                all_ids: true,
                thrown: None,
                empty_handle: false,
            }
        });
        let accession = accession.unwrap_or(Cow::Borrowed(&[]));
        let id = match crate::algorithm::common::database::tabular_seqid(
            &accession, oid, title, source, protein,
        ) {
            Cow::Owned(id) => Cow::Owned(id),
            Cow::Borrowed(_) => accession.clone(),
        };
        SubjectValues {
            id,
            accession_version: accession.clone(),
            accession,
            gi: 0,
            all_ids: Vec::new(),
            titles: Some(vec![title]),
            length: if spec.has(TabularField::SubjectLength) {
                length
            } else {
                0
            },
            taxonomy,
            failed,
            index,
        }
    }

    /// The values of the query Bioseq `bioseq` that NCBI's scope finds for the reported sequence
    /// of subject index `index` (`report::shown_bioseq::FoundBioseq`): the query's ids (its one
    /// line for `sall*` where `all_deflines`), no title (`N/A`), the query record's length, no
    /// taxonomy, as a `-subject` record of those ids.
    pub(crate) fn of_query_bioseq(
        bioseq: &'a crate::report::shown_bioseq::FoundBioseq,
        all_deflines: bool,
        index: usize,
    ) -> Self {
        let [id, accession, accession_version] = bioseq.tabular_ids();
        SubjectValues {
            id: Cow::Borrowed(id.as_slice()),
            accession: Cow::Borrowed(accession.as_slice()),
            accession_version: Cow::Borrowed(accession_version.as_slice()),
            gi: bioseq.gi(),
            all_ids: if all_deflines {
                bioseq.all_ids().to_vec()
            } else {
                Vec::new()
            },
            titles: None,
            length: bioseq.length(),
            taxonomy: Cow::Borrowed(bioseq.taxonomy()),
            failed: None,
            index,
        }
    }
}

impl SubjectValues<'_> {
    /// The subject of the shared writer: a nucleotide sequence (`sstrand` is `plus` or `minus`)
    /// with the names of the taxonomy database that its rows look up (`None`: every lookup
    /// fails) and the coverages `qcovs` and `qcovus` of its HSPs (-1 for `N/A`).
    pub(crate) fn nucleotide_subject<'s>(
        &'s self,
        names: Option<&'s TabularNames>,
        qcovs: i32,
        qcovus: i32,
    ) -> TabularSubject<'s> {
        TabularSubject {
            id: &self.id,
            accession: &self.accession,
            accession_version: &self.accession_version,
            gi: self.gi,
            all_ids: &self.all_ids,
            length: self.length,
            titles: self.titles.as_deref(),
            taxonomy: &self.taxonomy,
            names,
            nucleotide: true,
            qcovs,
            qcovus,
            lookup: self.lookup(),
            index: self.index,
        }
    }

    /// The subject of the shared writer (`nucleotide_subject`), a nucleotide sequence where
    /// `nucleotide` (`sstrand` is `N/A` for a protein).
    pub(crate) fn subject<'s>(
        &'s self,
        names: Option<&'s TabularNames>,
        nucleotide: bool,
        qcovs: i32,
        qcovus: i32,
    ) -> TabularSubject<'s> {
        TabularSubject {
            nucleotide,
            ..self.nucleotide_subject(names, qcovs, qcovus)
        }
    }

    /// The taxonomy of the subject (`TabularSubject::taxonomy`), whose taxids its rows look up.
    pub(crate) fn taxonomy(&self) -> &TabularTaxonomy {
        &self.taxonomy
    }

    /// The lookup of the subject (`TabularSubject::lookup`).
    pub(crate) fn lookup(&self) -> crate::report::tabular::SubjectLookup<'_> {
        match &self.failed {
            Some(failed) => failed.lookup(&self.all_ids),
            None => crate::report::tabular::SubjectLookup::Found,
        }
    }

    /// Whether every lookup of the subject's rows finds what it asks, whatever the fields: its
    /// lookup is `SubjectLookup::Found` (no load throws, no id fails) and none of its definition
    /// lines lacks a Seq-id (where `sallacc` stops a row, `RowRefusal::LinelessAccession`). Its
    /// rows then neither stop nor read the subject of an earlier row (`TabularRows::last_found`).
    pub(crate) fn finds_every_lookup(&self) -> bool {
        matches!(self.lookup(), crate::report::tabular::SubjectLookup::Found)
            && !self.all_ids.iter().any(|ids| ids.lineless)
    }
}

/// Which lookups of subject `s_idx` fail for a row of the default fields
/// (`report::tabular::TabularRows::default_stop`): its load, where it throws (`thrown`,
/// `LookupFailure::thrown`), else `SetSubjectId` where its id among `ids` is `None`
/// (`SubjectId`); `None` where neither does (`sall*` are not among the default fields).
#[inline]
pub(crate) fn default_failure(
    ids: &[SubjectId],
    thrown: bool,
    s_idx: usize,
) -> Option<crate::report::tabular::LookupFailure> {
    if thrown {
        Some(crate::report::tabular::LookupFailure::thrown())
    } else if matches!(ids.get(s_idx), Some(None)) {
        Some(crate::report::tabular::LookupFailure {
            subject_id: true,
            ..Default::default()
        })
    } else {
        None
    }
}

impl<'a> TabularSubjects<'a> {
    /// How the end of the run at a row of subject `s_idx` in the report of the call's query
    /// `q_idx` where NCBI has no result (`report::tabular::RowStop`) names it (`report::tabular::StoppedSubject`): a `-subject`
    /// record's title
    /// (`report::tabular::failed_record_title`), or the database sequence and the load that throws
    /// or its definition line without a Seq-id (`report::tabular::failed_database_subject`).
    #[cold]
    pub(crate) fn stopped_subject(
        &self,
        (q_idx, s_idx): (usize, usize),
        lineless: bool,
    ) -> crate::report::tabular::StoppedSubject {
        match *self {
            TabularSubjects::Records { records, .. } => {
                crate::report::tabular::StoppedSubject::record(s_idx, records[s_idx].shown_id())
            }
            TabularSubjects::Database {
                ordinals,
                oids,
                parsed,
                loads,
                ..
            } => crate::report::tabular::StoppedSubject::database(
                oids.oid(ordinals[s_idx]),
                loads.thrown_in(q_idx, s_idx),
                parsed.get(s_idx).and_then(Option::as_deref),
                lineless,
            ),
        }
    }

    /// The parsed subjects by subject index (empty when none has parsed Seq-ids).
    pub(crate) fn parsed(&self) -> &'a [Option<Arc<ParsedSubject>>] {
        match *self {
            TabularSubjects::Records { parsed, .. } | TabularSubjects::Database { parsed, .. } => {
                parsed
            }
        }
    }

    /// What the reports load of each subject (`report::db_subject::HitLoads`; `None` for a
    /// subject set, whose subjects are all loaded).
    pub(crate) fn loads(&self) -> Option<&'a crate::report::db_subject::HitLoads> {
        match *self {
            TabularSubjects::Records { .. } => None,
            TabularSubjects::Database { loads, .. } => Some(loads),
        }
    }

    /// Subject `s_idx` without its parsed Seq-ids as the organism report (outfmt 18,
    /// `report::tax_report`) reads it; `records` are the records of a subject set (a database's
    /// are its own).
    pub(crate) fn tax_plain(
        &self,
        s_idx: usize,
        records: &'a [FastaRecord],
    ) -> crate::report::tax_report::TaxPlain<'a> {
        use crate::report::tax_report::TaxPlain;
        match *self {
            TabularSubjects::Records { .. } => TaxPlain::Record {
                local_id: records[s_idx].local_id.as_bytes(),
                title: &records[s_idx].title,
            },
            TabularSubjects::Database {
                ordinals,
                oids,
                records,
                sources,
                taxonomy,
                ..
            } => TaxPlain::Stored {
                oid: oids.oid(ordinals.get(s_idx).copied().unwrap_or_default()),
                title: records.get(s_idx).map_or(&[][..], |record| &record.title),
                source: sources
                    .get(s_idx)
                    .unwrap_or(&crate::report::defline::UNNAMED_SOURCE),
                taxid: taxonomy.get(s_idx).map_or(0, |taxonomy| taxonomy.taxid),
            },
        }
    }

    /// The query Bioseq that NCBI's scope finds for subject `s_idx` in the report of the call's
    /// query `q_idx` (`report::query_bioseq::FoundFrom::of`): by the database sequence's ordinal
    /// id, or by the `-subject` record's subject index (line RG-XT item X7-6). One test where no
    /// scope finds one.
    pub(crate) fn seen_at(
        &self,
        q_idx: usize,
        s_idx: usize,
    ) -> Option<&'a crate::report::shown_bioseq::FoundBioseq> {
        let (TabularSubjects::Records { seen, .. } | TabularSubjects::Database { seen, .. }) =
            *self;
        if !seen.any() {
            return None;
        }
        let ordinal = match *self {
            TabularSubjects::Records { .. } => u32::try_from(s_idx).ok()?,
            TabularSubjects::Database { ordinals, .. } => *ordinals.get(s_idx)?,
        };
        seen.of(q_idx, ordinal)
    }

    /// Whether the load of some subject throws (`HitLoads::any_throws`): the values of such a
    /// subject are of the query whose report shows it (`values`).
    pub(crate) fn any_throws(&self) -> bool {
        match self {
            TabularSubjects::Records { .. } => false,
            TabularSubjects::Database { loads, .. } => loads.any_throws(),
        }
    }

    /// `values` of subject `s_idx` in the report of the call's query `q_idx`: the values of the
    /// query Bioseq that NCBI's scope finds for it there (`seen_at`,
    /// `SubjectValues::of_query_bioseq`), else its own.
    pub(crate) fn values_for(
        &self,
        q_idx: usize,
        s_idx: usize,
        spec: &TabularSpec,
        program: &str,
    ) -> Result<SubjectValues<'a>> {
        self.values_seen(self.seen_at(q_idx, s_idx), q_idx, s_idx, spec, program)
    }

    /// [`values_for`](Self::values_for) of subject `s_idx` whose `seen_at` in the query's report
    /// is `seen`: a writer that reads `seen` for its rows' letters too looks it up once.
    pub(crate) fn values_seen(
        &self,
        seen: Option<&'a crate::report::shown_bioseq::FoundBioseq>,
        q_idx: usize,
        s_idx: usize,
        spec: &TabularSpec,
        program: &str,
    ) -> Result<SubjectValues<'a>> {
        match seen {
            Some(bioseq) => Ok(SubjectValues::of_query_bioseq(
                bioseq,
                spec.needs().all_deflines,
                s_idx,
            )),
            None => self.values(q_idx, s_idx, spec, program),
        }
    }

    /// The values of subject `s_idx` that the fields of `spec` show in the report of the call's
    /// query `q_idx` (a load that throws there, `HitLoads::thrown_in`: none where that query's
    /// scope finds the subject as a query, by a generated id too); `program` names the program
    /// in LOSAT's refusal of a sequence with parsed Seq-ids whose ids it does not write as NCBI.
    pub(crate) fn values(
        &self,
        q_idx: usize,
        s_idx: usize,
        spec: &TabularSpec,
        program: &str,
    ) -> Result<SubjectValues<'a>> {
        let needs = spec.needs();
        match *self {
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:560-565
            // A FASTA subject has no definition lines: its `sall*` are its own ids after
            // `s_ReplaceLocalId` (the title's first word, `FastaRecord::shown_id`, not the word of
            // `GetSeqIdList`), its title and taxonomy are empty (`N/A`).
            TabularSubjects::Records {
                ids,
                length,
                parsed,
                records,
                seen: _,
            } => {
                let length = if spec.has(TabularField::SubjectLength) {
                    length(s_idx)
                } else {
                    0
                };
                if let Some(subject) = parsed.get(s_idx).and_then(Option::as_deref) {
                    let refused = |problem: &str| {
                        anyhow::anyhow!(
                            "the subject record {} has {problem}, which is not supported by \
                             LOSAT's {program}",
                            String::from_utf8_lossy(&subject.alignment_fasta())
                        )
                    };
                    return SubjectValues::of_parsed(
                        subject,
                        spec,
                        length,
                        Cow::Owned(TabularTaxonomy::default()),
                        false,
                        false,
                        s_idx,
                        refused,
                    );
                }
                let found = ids.get(s_idx).map(Option::as_deref);
                let id: &[u8] = found.map_or(&b"unknown"[..], Option::unwrap_or_default);
                let record = records.get(s_idx);
                let all_ids = match record {
                    // Only where the word is not the id, which the writer prints for none.
                    Some(record) if needs.all_deflines && record.shown_id() != id => {
                        crate::report::tabular::DeflineIds::of_record(record.shown_id())
                    }
                    _ => Vec::new(),
                };
                // No id: `GetSeqIdList` throws in `SetSubjectId` (`FastaRecord::
                // subject_tabular_id`); the Seq-align id is the record's local id.
                let failed = match record {
                    Some(record) if found == Some(None) => {
                        let local = Cow::Borrowed(record.local_id.as_bytes());
                        Some(FailedValues {
                            align_id: [local.clone(), local],
                            subject_id: true,
                            all_ids: false,
                            thrown: None,
                            empty_handle: false,
                        })
                    }
                    _ => None,
                };
                Ok(SubjectValues {
                    id: Cow::Borrowed(id),
                    accession: Cow::Borrowed(id),
                    accession_version: Cow::Borrowed(id),
                    gi: 0,
                    all_ids,
                    titles: None,
                    length,
                    taxonomy: Cow::Owned(TabularTaxonomy::default()),
                    failed,
                    index: s_idx,
                })
            }
            TabularSubjects::Database {
                ids,
                ordinals,
                oids,
                records,
                parsed,
                sources,
                lengths,
                taxonomy,
                loads,
                seen: _,
            } => {
                // The call's answer is the report's here: a subject that the scope of the report's
                // batch finds as a query has that query's values (`values_seen`).
                if let (Some(exception), Some(subject)) = (
                    loads.thrown_in(q_idx, s_idx),
                    parsed.get(s_idx).and_then(Option::as_deref),
                ) {
                    let length = lengths.get(s_idx).copied().unwrap_or_default();
                    return Ok(SubjectValues::thrown(subject, exception, length, s_idx));
                }
                let length = lengths.get(s_idx).copied().unwrap_or_default();
                let taxonomy = match taxonomy.get(s_idx) {
                    Some(taxonomy) => Cow::Borrowed(taxonomy),
                    None => Cow::Owned(TabularTaxonomy::default()),
                };
                match parsed.get(s_idx).and_then(Option::as_deref) {
                    // A sequence with parsed Seq-ids: the ids of its Bioseq and of each
                    // definition line, and the titles of its definition lines.
                    Some(subject) => {
                        let refused = |problem: &str| {
                            crate::algorithm::common::database::parsed_refusal(
                                oids.oid(ordinals.get(s_idx).copied().unwrap_or_default()),
                                &format!("has {problem}"),
                                program,
                            )
                        };
                        SubjectValues::of_parsed(
                            subject, spec, length, taxonomy, false, true, s_idx, refused,
                        )
                    }
                    // A sequence without parsed Seq-ids (`SubjectValues::stored`).
                    None => {
                        let accession = match ids.get(s_idx) {
                            Some(found) => found.as_deref().map(Cow::Borrowed),
                            None => Some(Cow::Borrowed(&b"unknown"[..])),
                        };
                        let title = records
                            .get(s_idx)
                            .map_or(&[][..], |record| record.title.as_slice());
                        Ok(SubjectValues::stored(
                            accession,
                            title,
                            sources
                                .get(s_idx)
                                .unwrap_or(&crate::report::defline::UNNAMED_SOURCE),
                            oids.oid(ordinals.get(s_idx).copied().unwrap_or_default()),
                            spec,
                            length,
                            taxonomy,
                            false,
                            s_idx,
                        ))
                    }
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:844-851
/// The taxonomy of the tabular fields (`staxid`, `staxids`;
/// `report::tabular::TabularTaxonomy::of_deflines`) of the reported sequences `ordinals` of `db`,
/// by rank: from the definition lines of a sequence with parsed Seq-ids (`parsed[rank]`), else
/// from its stored ones (`SeqDb::defline_set`, which keeps whether a line has a `taxid`), for
/// the ranks `ranks` (the subjects of the report's rows) that a report loads (`loads`, by rank);
/// the others are left empty: NCBI reads no definition line of a subject whose load throws (its
/// rows keep the taxonomy of the rows before) nor of one that no report reaches, and looks none
/// of their taxids up (review 1 of line DBID pfoff-2, H1 and M1), nor of one that the scope of
/// each report finds as a query, whose rows are the query's (`HitLoads::loaded`). A header that does not decode
/// is refused before the report (`program` names the program).
pub(crate) fn tabular_taxonomy(
    db: &SeqDb,
    ordinals: &[u32],
    parsed: &[Option<Arc<ParsedSubject>>],
    ranks: impl IntoIterator<Item = usize>,
    loads: &crate::report::db_subject::HitLoads,
    program: &str,
) -> Result<Vec<TabularTaxonomy>> {
    let mut taxonomy = vec![TabularTaxonomy::default(); ordinals.len()];
    let mut read = vec![false; ordinals.len()];
    for rank in ranks {
        if rank >= ordinals.len() || !loads.loaded(rank) || std::mem::replace(&mut read[rank], true)
        {
            continue;
        }
        taxonomy[rank] = match parsed.get(rank).and_then(Option::as_deref) {
            Some(subject) => TabularTaxonomy::of_deflines(subject.deflines()),
            None => {
                let set = db.defline_set(ordinals[rank]).map_err(|error| {
                    crate::algorithm::common::database::database_error(error, program)
                })?;
                TabularTaxonomy::of_deflines(&set.deflines)
            }
        };
    }
    Ok(taxonomy)
}

/// Writes outfmt 20's line of the field names on `sink` (`PrintProlog`, before NCBI reads the
/// first query batch: `report::tabular::write_field_names`, flushed), after the taxonomy
/// database's warning of the formatter that NCBI makes for it when the field list checks it and
/// `taxdb.bti` is not found (`x_CheckTaxDB`); nothing for the other kinds. `program` is the
/// program's name in the warning (lower case). The programs write it with outfmt 0 to 4's
/// prolog, after LOSAT's refusals of the set-up and before those of a query batch or its report.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:348-357
pub(crate) fn write_tabular_prolog(
    spec: &TabularSpec,
    taxdb_found: bool,
    program_kind: crate::blastinput::app::Program,
    program: &str,
    sink: &mut crate::api::local_blast::OutputSink<'_>,
    diagnostics: &mut dyn Write,
) -> Result<()> {
    if spec.kind != TabularKind::CsvWithHeader {
        return Ok(());
    }
    if let Some(line) = spec.formatter_warning(taxdb_found, program) {
        diagnostics.write_all(line.as_bytes())?;
        diagnostics.flush()?;
    }
    crate::report::tabular::write_field_names(spec, program_kind, sink)?;
    Ok(())
}

/// Writes the organism report (outfmt 18, `report::tax_report`) of the queries `queries` (title,
/// record length and HSPs in report order) of a program whose adapter has the shared subjects
/// `subjects` (`records`: a subject set's records), each query's warnings before its report. The
/// report is made before the batch's first byte (`tax_report::report_batch`), so that LOSAT's
/// refusals come before it; `names` carries the run's taxonomy database (`None`: no `taxdb.bti`
/// on the search path). `protein`: the subjects are proteins. `html`: `-html`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn write_tax_report(
    subjects: &TabularSubjects<'_>,
    records: &[FastaRecord],
    protein: bool,
    names: Option<&TabularNames>,
    program: &str,
    app: &str,
    queries: &[crate::report::tax_report::TaxQuery<'_>],
    writer: &mut crate::cli::NcbiOstream<'_>,
    warnings: Option<&mut crate::report::query_warnings::QueryWarnings<'_>>,
    html: bool,
) -> Result<()> {
    use crate::report::tax_report::{report_batch, write_report};
    let seen = |q_idx: usize, s_idx: usize| subjects.seen_at(q_idx, s_idx);
    let report = report_batch(
        queries,
        subjects.parsed(),
        |s_idx| subjects.tax_plain(s_idx, records),
        protein,
        subjects.loads(),
        names,
        program,
        Some(app),
        html,
        Some(&seen),
        &[],
        None,
    )?;
    write_report(writer, warnings, queries, &report)?;
    Ok(())
}

#[cfg(test)]
#[path = "tabular_tests.rs"]
mod tests;
