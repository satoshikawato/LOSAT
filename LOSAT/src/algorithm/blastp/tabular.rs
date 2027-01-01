//! BLASTP's (and psiblast's) tabular reports with a field list or a delimiter (outfmt 6 and 7
//! other than the default `std` fields with a tab) and outfmt 10 and 20: the adapter of the shared
//! writer (`report::tabular`, NCBI's `CBlastTabularInfo`). For each query in order it writes the
//! query's warnings, outfmt 7's comment lines (psiblast's with its round) and one row per HSP of
//! the query's final hit list, in the list's order; outfmt 7's count of queries comes after the
//! last (outfmt 20's header line is the driver's, before the search,
//! `report::tabular::write_field_names`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:811-834
//! What `SetFields` reads of a BLASTP HSP is its Seq-align (a Dense-seg of two proteins): the
//! coordinates, the score, e-value and bit score, the alignment's lengths and gaps, and for
//! `qseq`, `sseq`, `btop`, `positive` and `ppos` the two rows (the rendered alignment that outfmt
//! 0 shows, `PairwiseHit`), from which it counts the identities and, with the formatter's matrix
//! (`GetAsciiProteinMatrix`), the positives again (`report::tabular::TabularWriter::row`). The
//! frames are 1, `sstrand` is `N/A` (a protein subject) and `qcovus` is `N/A` (NCBI computes it
//! for blastn only).

use std::borrow::Cow;
use std::io::Write;
use std::sync::Arc;

use anyhow::Result;

use super::args::BlastpApp;
use super::blast_engine::query_rows::QueryRows;
use super::hsp::{BlastpHitList, BlastpHsp};
use crate::algorithm::common::tabular::FailedValues;
use crate::algorithm::psiblast::rounds::{InclusionSet, SetKey};
use crate::api::local_blast::{FormatProbe, HspIndex};
use crate::blastinput::fasta_reader::FastaRecord;
use crate::config::ScoringMatrix;
use crate::report::db_subject::ParsedSubject;
use crate::report::pairwise::PairwiseHit;
use crate::report::query_bioseq::{CaughtLengthRead, DomainLoads, HeldBioseq, PrefetchBefore};
use crate::report::query_warnings::QueryWarnings;
use crate::report::tabular::{
    coverage_percent, subject_covered_length, DeflineIds, QueryCoveragePerHsp, SubjectLookup,
    TabularField, TabularHsp, TabularKind, TabularNames, TabularQuery, TabularRows, TabularSpec,
    TabularSubject, TabularTaxonomy, TabularWriter,
};
use crate::report::tax_report::HolderTaxLines;

/// What the report needs besides the final hit lists (`Copy`: PHI-BLAST's report writes one view
/// of it for each query, `report_write::write_custom_tabular`).
#[derive(Clone, Copy)]
pub(super) struct BlastpTabular<'a> {
    pub spec: &'a TabularSpec,
    /// The call's application: rpsblast for a domain section of deltablast's `-show_domain_hits`
    /// (its domain search's call), whose table writer writes the rows (`write_blastp_tabular`) and
    /// whose rows its gate reads (`needs_rows`); NCBI's messages name `formatter_app`
    /// (`post_name`).
    pub app: BlastpApp,
    /// The program that LOSAT's refusals name (`ResolvedBlastpArgs::program_name`): `app`'s, or
    /// DELTABLAST for a domain section of `-show_domain_hits`, as every refusal of a deltablast
    /// run names it.
    pub program: &'static str,
    /// The application whose formatter writes the report (`ResolvedBlastpArgs::formatter_app`):
    /// `app`, or deltablast for a domain section of `-show_domain_hits` (an rpsblast report
    /// that deltablast's formatter writes: its matrix counts the positives, NCBI's messages of
    /// the report name deltablast, `post_name`).
    pub formatter_app: BlastpApp,
    /// outfmt 7's `# BLASTP 2.17.0+` line (`# PSIBLAST 2.17.0+`).
    pub program_version: &'a str,
    /// psiblast's round (`# Iteration: 1`), `None` for blastp.
    pub iteration: Option<u32>,
    /// The formatter's matrix, which counts the positives of the rows
    /// (`ResolvedBlastpArgs::shown_matrix`).
    pub matrix: ScoringMatrix,
    /// By query: the shown id (the default outfmt 6 query id), the title (outfmt 7's
    /// `# Query:` line) and the searched length.
    pub query_ids: &'a [Arc<[u8]>],
    /// The query records (the ids `-parse_deflines` read).
    pub query_records: &'a [FastaRecord],
    pub query_titles: &'a [Arc<[u8]>],
    pub searched_lengths: &'a [usize],
    /// The length of the `-query_loc` range as given (NCBI's `m_QueryRange`), `None` without it.
    pub range_length: Option<usize>,
    /// Without `-query_loc`, in a call with a query whose ids repeat an earlier record's of another
    /// length, by query the length that the rows show: that record's for such a query, else the
    /// searched length (`query_batch::shown_lengths`); `None` in the other calls.
    pub repeat_lengths: Option<&'a [usize]>,
    /// An ungapped search (`-ungapped`), whose Seq-aligns are Dense-diags (`qcovhsp`,
    /// `report::tabular::QueryCoveragePerHsp`).
    pub ungapped: bool,
    /// Outfmt 7's `# Database:` text.
    pub database: &'a [u8],
    pub subjects: TabularSubjects<'a>,
    /// By query: whether NCBI did not search its batch (outfmt 7's lines without a count).
    pub unsearched: &'a [bool],
    /// psiblast's count of outfmt 7's `# N hits found` line by query (the HSPs of its larger
    /// traceback hit list), `None` for blastp (the HSPs of the final hit list).
    pub hits_found: Option<&'a [usize]>,
    /// The number of queries formatted (outfmt 7's last line), `None` without the epilog.
    pub epilog: Option<usize>,
    /// Whether `taxdb.bti` is on NCBI's search path (`SeqDB_ResolveDbPath`).
    pub taxdb_found: bool,
    /// The names of the taxonomy database that the rows look up (`None`: every lookup fails).
    pub names: Option<&'a TabularNames>,
    /// The Seq-aligns' `num_ident` of the HSPs whose counts the reports' recount replaced
    /// (`recount_shown_identities`): NCBI's formatter opens its alignment block, and reads the
    /// subject for `nident`, on the Seq-align's count (`TabularSpec::opens_counts`).
    pub engine_counts: &'a super::seqalign::EngineCounts,
    /// The query's molecule is `other` (`PsiSearch::query_other_coding`): the first row that reads
    /// the query's letters ends the run (`report::tabular::query_sequence_end`).
    pub query_other_coding: Option<i32>,
}

impl BlastpTabular<'_> {
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:261-283
    /// The application that NCBI's messages of the report name (`BlastpApp::ncbi_name`, the
    /// prefix of the posts of the program the user ran): `formatter_app`'s, deltablast for a
    /// domain section of `-show_domain_hits`, whose call (`app`) is rpsblast's. The one source of
    /// the taxonomy database's warning and of the organism report's posts (`./.ncbirc`'s).
    fn post_name(&self) -> &'static str {
        self.formatter_app.ncbi_name()
    }
}

/// The subjects as the report shows them, by subject index (a subject set) or rank (the
/// reported sequences of a database).
#[derive(Clone, Copy)]
pub(super) enum TabularSubjects<'a> {
    /// The records of `-subject`: the tabular id of each (`sseqid`, `sacc`, `saccver`; the
    /// default report's), the length of its record, and of the records whose ids `-parse_deflines`
    /// read their `sacc` and `saccver` and ids (both empty without the option).
    Records {
        records: &'a [FastaRecord],
        ids: &'a [crate::algorithm::common::tabular::SubjectId],
        accessions: &'a [Option<[Arc<[u8]>; 2]>],
        parsed: &'a [Option<Arc<ParsedSubject>>],
        length: &'a dyn Fn(usize) -> usize,
        /// The queries whose Bioseqs NCBI's scope finds for the records, by the call's query and
        /// the subject index as the ordinal (`report::query_bioseq::check` with `Named::Record`,
        /// line RG-XT item X7-6): such a row shows the query's, as `Database`'s `seen`.
        seen: crate::report::query_bioseq::FoundFrom<'a>,
    },
    /// The reported sequences of a database: their tabular ids (`sseqid`, and `sacc` and
    /// `saccver` of a sequence with parsed Seq-ids; the default report's), ordinal ids, stored
    /// titles (the title of the first definition line of a sequence with parsed Seq-ids), parsed
    /// Seq-ids (empty when none has them), the sources from which NCBI makes the empty stored
    /// titles of the others (empty when none has one), lengths, and taxonomy (empty when no field
    /// shows it).
    Database {
        ids: &'a [crate::algorithm::common::tabular::SubjectId],
        accessions: &'a [Option<[Arc<[u8]>; 2]>],
        ordinals: &'a [u32],
        /// The OID of each ordinal id, which names a sequence without parsed Seq-ids.
        oids: crate::seqdb::OidMap<'a>,
        titles: &'a [Arc<[u8]>],
        parsed: &'a [Option<Arc<ParsedSubject>>],
        sources: &'a [crate::report::defline::SourceTaxname],
        length: &'a dyn Fn(usize) -> usize,
        taxonomy: &'a [TabularTaxonomy],
        /// What the reports do at each subject, by rank (`report::db_subject::HitLoads`): a
        /// subject whose load throws writes its rows as NCBI's `catch` leaves them
        /// (`report::tabular::SubjectLookup::Throws`).
        loads: &'a crate::report::db_subject::HitLoads,
        /// The length that NCBI's scope reads by the Seq-align id of a subject (its parsed one,
        /// else `gnl|BL_ORD_ID|<OID>`) where it holds no Bioseq for it
        /// (`report::query_bioseq::CaughtLength`: the domain database of deltablast's
        /// `-show_domain_hits` first, in a `-db` report or a domain section), which the rows that
        /// read nothing else of that subject show as `slen` (`TabularSpec::light_length`): after
        /// the `catch` where its load throws (`CaughtLengthRead::thrown`), where its handle is empty
        /// (`CaughtLengthRead::given`), else where the scope of the report's batch holds nothing
        /// for it (`CaughtLengthRead::light`).
        caught: &'a dyn CaughtLengthRead,
        /// The union of the inclusion sets of the query's rounds before the report's
        /// (`IterationState::ever_found`; psiblast's and deltablast's rounds after one with a set,
        /// `None` otherwise): the PSSMs of those rounds read their subjects, which the query's
        /// scope then holds (`HeldBioseq::of`). A row looks its subject up in it by the subject's
        /// key (`SetKey::of_database`) only where that decides.
        pssm_read: Option<&'a InclusionSet>,
        /// The prefetch of `-db` that runs in the batch's scope before the report besides its own
        /// (`PrefetchBefore`: a domain section's of deltablast's `-show_domain_hits`).
        before: PrefetchBefore,
        /// The `-db` Bioseqs that the prefetch of the batch's domain results loads in its scope
        /// before a `-db` report of deltablast's `-show_domain_hits` with one round, by the
        /// Seq-ids that it asks (`DomainLoads`), which a row that reads a subject's length alone
        /// takes in place of `before` (`PrefetchBefore::Domain`); `None` otherwise.
        domain_loads: Option<&'a DomainLoads>,
        /// The queries whose Bioseqs NCBI's scope finds for reported sequences, by the call's
        /// query and the ordinal id (`report::query_bioseq`): such a row shows the query's
        /// (`TabularSubjects::values_for`).
        seen: crate::report::query_bioseq::FoundFrom<'a>,
        /// The holders that the reports of the call's query's batch only write for a subject, by
        /// the call's query and rank (`blast_engine::report_prep::HeldLetters::batch_holder`,
        /// line DBID hlb): their records (`HeldLetters::found_records`) and the lengths of the
        /// pairs whose letters the reports read (`None` for the other pairs); such a row shows the
        /// holder's (`holder_values`). `None` where the reports read no pair.
        held: Option<(
            crate::report::pairwise::FoundRecords<'a>,
            &'a dyn Fn(usize, usize) -> Option<usize>,
        )>,
        /// The call's query of every row where the rows are numbered otherwise (psiblast
        /// `-phi_pattern`'s occurrences, `of_occurrences`), by which `loads` and `held` answer;
        /// `None` where each row's query is the call's.
        rows_query: Option<usize>,
    },
}

/// The record that the reports of a query's batch write for a subject
/// (`TabularSubjects::pair_record`).
#[derive(Clone, Copy)]
enum PairRecord<'a> {
    /// The query Bioseq that NCBI's scope finds for it (`report::query_bioseq`).
    Found(&'a crate::report::shown_bioseq::FoundBioseq),
    /// The holder that those reports only write for it, with its length (line DBID hlb).
    Holder(usize, &'a ParsedSubject),
    /// Its own record.
    Own,
}

/// The values of one subject that its rows show (`TabularSubject` without the coverages).
struct SubjectValues<'a> {
    /// A batch holder's are its record's own (`holder_values`), else borrowed.
    id: Cow<'a, [u8]>,
    accession: Cow<'a, [u8]>,
    accession_version: Cow<'a, [u8]>,
    gi: i64,
    all_ids: Vec<DeflineIds>,
    titles: Option<Vec<&'a [u8]>>,
    length: usize,
    taxonomy: Cow<'a, TabularTaxonomy>,
    /// How the lookups of a subject fail (an empty id: `SetSubjectId`), `None` where they do not.
    failed: Option<FailedValues<'a>>,
}

impl<'a> SubjectValues<'a> {
    /// The values of the query Bioseq `bioseq` that NCBI's scope finds for a reported sequence
    /// (`common::tabular::SubjectValues::of_query_bioseq`).
    fn of_query_bioseq(
        bioseq: &'a crate::report::shown_bioseq::FoundBioseq,
        all_deflines: bool,
    ) -> Self {
        let [id, accession, accession_version] = bioseq.tabular_ids();
        SubjectValues {
            id: Cow::Borrowed(id),
            accession: Cow::Borrowed(accession),
            accession_version: Cow::Borrowed(accession_version),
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
        }
    }

    /// The values of the database sequence `subject` whose load throws with `exception`
    /// (`common::tabular::SubjectValues::thrown`): its rows print none of its own values, and
    /// NCBI reads none of its ids, titles or taxonomy; `length` is the length that NCBI reads
    /// after the `catch` (`CaughtLengthRead::thrown`), which the rows that print it show; where
    /// `bioseq_only`, only the build of its Bioseq throws (`FailedValues::thrown`).
    fn thrown(
        subject: &ParsedSubject,
        exception: &'a crate::ncbi_exception::NcbiException,
        (length, bioseq_only): (usize, bool),
    ) -> Self {
        SubjectValues {
            id: Cow::Borrowed(&[]),
            accession: Cow::Borrowed(&[]),
            accession_version: Cow::Borrowed(&[]),
            gi: 0,
            all_ids: Vec::new(),
            titles: None,
            length,
            taxonomy: Cow::Owned(TabularTaxonomy::default()),
            failed: Some(FailedValues::thrown(subject, exception, bioseq_only)),
        }
    }
}

impl SubjectValues<'_> {
    /// The subject of the shared writer, with the names of the taxonomy database (`None`: every
    /// lookup fails), `qcovs` of its HSPs (-1 for `N/A`) and its subject index `index`.
    fn subject<'s>(
        &'s self,
        names: Option<&'s TabularNames>,
        qcovs: i32,
        index: usize,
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
            nucleotide: false,
            qcovs,
            qcovus: -1,
            lookup: self.lookup(),
            index,
        }
    }

    /// The lookup of the subject's ids (`report::tabular::SubjectLookup`).
    fn lookup(&self) -> SubjectLookup<'_> {
        match &self.failed {
            Some(failed) => failed.lookup(&self.all_ids),
            None => SubjectLookup::Found,
        }
    }
}

/// How the rows of a call read `slen` of a database sequence without its Bioseq, the same for
/// every subject of the call ([`TabularSubjects::light_length`]).
#[derive(Clone, Copy)]
struct LightLength {
    /// The rows read the length alone (`TabularSpec::light_length`).
    alone: bool,
    /// Such rows' scope also has a domain database whose loader is asked
    /// (`CaughtLengthRead::has_domain`): only then does a row ask what the scope holds
    /// (`CaughtLengthRead::light`); without one, it shows the length that the report reads.
    domain: bool,
}

impl<'a> TabularSubjects<'a> {
    /// psiblast `-phi_pattern`: these subjects as the reports of the call's query `query`'s
    /// `results` pattern occurrences show them, each occurrence a result of its own
    /// (`report::query_bioseq::FoundFrom::of_occurrences`, whose value `occurrences` holds), with
    /// the throws and the holders of `query`'s batch (`loads` and `held`, by `rows_query`).
    #[cold]
    pub(crate) fn of_occurrences<'b>(
        &self,
        query: usize,
        results: usize,
        occurrences: &'b mut crate::report::query_bioseq::FoundShown,
    ) -> TabularSubjects<'b>
    where
        'a: 'b,
    {
        match *self {
            TabularSubjects::Records {
                records,
                ids,
                accessions,
                parsed,
                length,
                seen,
            } => {
                *occurrences = seen.of_occurrences(query, results);
                TabularSubjects::Records {
                    records,
                    ids,
                    accessions,
                    parsed,
                    length,
                    seen: occurrences.numbered_from(0),
                }
            }
            TabularSubjects::Database {
                ids,
                accessions,
                ordinals,
                oids,
                titles,
                parsed,
                sources,
                length,
                taxonomy,
                loads,
                caught,
                pssm_read,
                before,
                domain_loads,
                seen,
                held,
                rows_query: _,
            } => {
                *occurrences = seen.of_occurrences(query, results);
                TabularSubjects::Database {
                    ids,
                    accessions,
                    ordinals,
                    oids,
                    titles,
                    parsed,
                    sources,
                    length,
                    taxonomy,
                    loads,
                    caught,
                    pssm_read,
                    before,
                    domain_loads,
                    seen: occurrences.numbered_from(0),
                    held,
                    // Every occurrence is the call's query's.
                    rows_query: Some(query),
                }
            }
        }
    }

    /// The subjects with parsed Seq-ids by subject index: the records whose ids `-parse_deflines`
    /// read, or the reported database sequences with them (empty without them).
    pub(super) fn parsed(&self) -> &'a [Option<Arc<ParsedSubject>>] {
        match *self {
            TabularSubjects::Records { parsed, .. } | TabularSubjects::Database { parsed, .. } => {
                parsed
            }
        }
    }

    /// How the end of the run at a row of subject `s_idx` in the report of the rows' query
    /// `q_idx` where NCBI has no result (`report::tabular::RowStop`) names it
    /// (`report::tabular::StoppedSubject`): a `-subject` record's title
    /// (`failed_record_title`), or the database sequence and the load that throws in that
    /// report (`failed_database_subject`, `HitLoads::thrown_in` of `rows_query`).
    pub(super) fn stopped_subject(
        &self,
        q_idx: usize,
        s_idx: usize,
        lineless: bool,
    ) -> crate::report::tabular::StoppedSubject {
        match self {
            TabularSubjects::Records { records, .. } => {
                crate::report::tabular::StoppedSubject::record(s_idx, records[s_idx].shown_id())
            }
            TabularSubjects::Database {
                ordinals,
                oids,
                parsed,
                loads,
                rows_query,
                ..
            } => crate::report::tabular::StoppedSubject::database(
                oids.oid(ordinals[s_idx]),
                loads.thrown_in(rows_query.unwrap_or(q_idx), s_idx),
                parsed.get(s_idx).and_then(Option::as_deref),
                lineless,
            ),
        }
    }

    /// The query Bioseq that NCBI's scope finds for subject `s_idx` in the report of the rows'
    /// query `q_idx` (`report::query_bioseq::FoundFrom::of`, which `of_occurrences` renumbers for
    /// a table of pattern occurrences; a `-subject` record's by its subject index, line RG-XT item
    /// X7-6).
    pub(super) fn seen_at(
        &self,
        q_idx: usize,
        s_idx: usize,
    ) -> Option<&'a crate::report::shown_bioseq::FoundBioseq> {
        match *self {
            TabularSubjects::Records { seen, .. } => {
                if !seen.any() {
                    return None;
                }
                seen.of(q_idx, u32::try_from(s_idx).ok()?)
            }
            TabularSubjects::Database { ordinals, seen, .. } => {
                if !seen.any() {
                    return None;
                }
                seen.of(q_idx, *ordinals.get(s_idx)?)
            }
        }
    }

    /// [`LightLength`] of the rows of `spec`, the same for every subject of the call: asked once
    /// per call, not per reported subject.
    fn light_length(&self, spec: &TabularSpec) -> LightLength {
        let alone = spec.light_length();
        LightLength {
            alone,
            domain: alone
                && matches!(self, TabularSubjects::Database { caught, .. } if caught.has_domain()),
        }
    }

    /// `values` of subject `s_idx` in the report of the rows' query `q_idx`: the values of the
    /// record that the reports of that query's batch write for it (`pair_record`): a query
    /// Bioseq's, a holder's (`holder_values`) or its own.
    fn values_for(
        &self,
        q_idx: usize,
        s_idx: usize,
        spec: &TabularSpec,
        program: &str,
        iteration: Option<u32>,
        light: LightLength,
    ) -> Result<SubjectValues<'a>> {
        let holder = match self.pair_record(q_idx, s_idx) {
            PairRecord::Found(bioseq) => {
                return Ok(SubjectValues::of_query_bioseq(
                    bioseq,
                    spec.needs().all_deflines,
                ));
            }
            PairRecord::Holder(length, record) => Some((length, record)),
            PairRecord::Own => None,
        };
        self.values(
            self.call_query(q_idx),
            s_idx,
            holder,
            spec,
            program,
            iteration,
            light,
        )
    }

    /// The call's query of the rows' query `q_idx` (`rows_query`): the scope's finds are by the
    /// rows' numbers (`seen_at`), the throws and the holders by the call's query.
    fn call_query(&self, q_idx: usize) -> usize {
        match *self {
            TabularSubjects::Database { rows_query, .. } => rows_query.unwrap_or(q_idx),
            TabularSubjects::Records { .. } => q_idx,
        }
    }

    /// The record that the reports of the batch of the rows' query `q_idx` write for subject
    /// `s_idx` (`PairRecord`): the query Bioseq that NCBI's scope finds for it there (`seen_at`),
    /// else the holder that those reports only write for it (`batch_holder`), else its own. The
    /// one order of the rows (`values_for`) and the organism report (`TaxScopes`,
    /// `holder_tax_lines`).
    fn pair_record(&self, q_idx: usize, s_idx: usize) -> PairRecord<'a> {
        if let Some(bioseq) = self.seen_at(q_idx, s_idx) {
            return PairRecord::Found(bioseq);
        }
        match self.batch_holder(q_idx, s_idx) {
            Some((length, record)) => PairRecord::Holder(length, record),
            None => PairRecord::Own,
        }
    }

    /// The holder that the reports of the batch of the rows' query `q_idx` only write for subject
    /// `s_idx` (`held`; line DBID hlb, `blast_engine::report_prep::HeldLetters::batch_holder`) and
    /// its length: `None` where those reports write the subject's own record, and for a record of
    /// `held` whose pair's letters the reports do not read (a found query's description)
    /// (`pair_record`).
    fn batch_holder(&self, q_idx: usize, s_idx: usize) -> Option<(usize, &'a ParsedSubject)> {
        match *self {
            TabularSubjects::Database {
                held: Some((records, length)),
                ..
            } => {
                let q_idx = self.call_query(q_idx);
                length(q_idx, s_idx)
                    .zip(records.record(q_idx, s_idx as u32).map(|record| &**record))
            }
            _ => None,
        }
    }

    /// The values of subject `s_idx` that the fields of `spec` show in the report of the call's
    /// query `q_idx`: those of the catch where its load throws there (`HitLoads::thrown_in`: none
    /// where that query's scope finds the subject as a query, by a generated id too), else those
    /// of `holder`, the one that the reports of that query's batch only write for it
    /// (`pair_record`, `holder_values`), else its own. `iteration`: psiblast's round
    /// (`BlastpTabular::iteration`; `None`: blastp, or deltablast's one round); LOSAT's refusals
    /// name `program` (`BlastpTabular::program`). `light` is [`TabularSubjects::light_length`] of
    /// `spec`.
    fn values(
        &self,
        q_idx: usize,
        s_idx: usize,
        holder: Option<(usize, &'a ParsedSubject)>,
        spec: &TabularSpec,
        program: &str,
        iteration: Option<u32>,
        light: LightLength,
    ) -> Result<SubjectValues<'a>> {
        let needs = spec.needs();
        let shows_length = spec.has(TabularField::SubjectLength);
        match *self {
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:560-565
            // A FASTA subject has no definition lines: its `sall*` are its own ids after
            // `s_ReplaceLocalId` (the title's first word, `FastaRecord::shown_id`, not the word of
            // `GetSeqIdList`), its title and taxonomy are empty (`N/A`).
            TabularSubjects::Records {
                records,
                ids,
                accessions,
                parsed,
                length,
                ..
            } => {
                // `None`: the lookup throws (`common::tabular::SubjectId`).
                let found = ids.get(s_idx).and_then(Option::as_deref);
                let id: &[u8] = found.unwrap_or_default();
                if let Some(subject) = parsed.get(s_idx).and_then(Option::as_deref) {
                    let (accession, accession_version): (&[u8], &[u8]) =
                        match accessions.get(s_idx).and_then(Option::as_ref) {
                            Some([accession, version]) => (accession, version),
                            None => (id, id),
                        };
                    let all = if needs.all_deflines {
                        subject.all_tabular_ids(true).map_err(|problem| {
                            anyhow::anyhow!(
                                "the subject record {} has {problem}, which is not supported by \
                                 LOSAT's {}",
                                String::from_utf8_lossy(&subject.alignment_fasta()),
                                program
                            )
                        })?
                    } else {
                        Default::default()
                    };
                    return Ok(SubjectValues {
                        id: Cow::Borrowed(id),
                        accession: Cow::Borrowed(accession),
                        accession_version: Cow::Borrowed(accession_version),
                        gi: subject.tabular_gi(),
                        titles: None,
                        length: if shows_length { length(s_idx) } else { 0 },
                        taxonomy: Cow::Owned(TabularTaxonomy::default()),
                        failed: FailedValues::of_parsed(subject, found.is_none(), all.failed),
                        all_ids: all.ids,
                    });
                }
                // A record without a title: its `sseqid` is the first word of its generated title
                // (`unnamed`, `report::defline::tabular_subject_id`), its `sall*` its local id.
                let record = records.get(s_idx);
                let all_ids = match record {
                    // Only where the word is not the id, which the writer prints for none.
                    Some(record) if needs.all_deflines && record.shown_id() != id => {
                        DeflineIds::of_record(record.shown_id())
                    }
                    _ => Vec::new(),
                };
                // No id: `GetSeqIdList` throws (`FastaRecord::subject_tabular_id`).
                let failed = match record {
                    Some(record) if found.is_none() => {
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
                    length: if shows_length { length(s_idx) } else { 0 },
                    taxonomy: Cow::Owned(TabularTaxonomy::default()),
                    failed,
                })
            }
            TabularSubjects::Database {
                ids,
                accessions,
                ordinals,
                oids,
                titles,
                parsed,
                length,
                taxonomy,
                loads,
                caught,
                pssm_read,
                before,
                domain_loads,
                ..
            } => {
                // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297 (cited at
                // `HitLoads::thrown_in`)
                // NCBI's scope asks its loader for a subject that it holds as no query
                // (`values_for`); where that load throws, the row is the catch's. The order of
                // this test and the holder's below decides nothing: a subject with a throw in the
                // call has no holder in a report that LOSAT writes
                // (`HitLoads::writes_shown_records_in`), though NCBI's scope, where it holds the
                // holder already, asks no loader and writes the holder's row.
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:836-877
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:891-898
                // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
                // Also a deltablast domain section's subject whose `-db` load throws
                // (`HitLoads::section_thrown`; `section`), asked by the subject alone: a section
                // is one query's, and only a subject that no query of its scope finds is noted
                // (`ListedTitles::section_shown`). It is the `catch` of `GetBioseqHandle` alike,
                // where only `-db`'s build of the Bioseq throws and `sequence::GetLength`
                // reads what the domain loader's lookup gives for the id, the record itself
                // (`ListedTitles::throw_caught`: `ParsedSubject::found` is `None`), so that a row
                // of `slen` alone writes the record's own length and goes on.
                let thrown = match loads.thrown_in(q_idx, s_idx) {
                    Some(exception) => Some((exception, false)),
                    None => (loads.section_thrown(s_idx)).map(|exception| (exception, true)),
                };
                if let (Some((exception, section)), Some(subject)) =
                    (thrown, parsed.get(s_idx).and_then(Option::as_deref))
                {
                    // Only a row that reads nothing else of the subject prints its length
                    // (`TabularSpec::light_length`; the others print 0, the `catch`'s), so the
                    // domain database is asked for those rows alone.
                    let slen = match (light.alone, section) {
                        (false, _) => 0,
                        (true, true) => length(s_idx),
                        (true, false) => caught.thrown(subject, length(s_idx), program)?,
                    };
                    let bioseq_only = section || subject.throw_keeps_length();
                    return Ok(SubjectValues::thrown(
                        subject,
                        exception,
                        (slen, bioseq_only),
                    ));
                }
                let ordinal = ordinals.get(s_idx).copied().unwrap_or_default();
                // What the scope of the report's batch holds of the subject by its Seq-align id,
                // which `id` builds, where a row reads its length alone and the scope has a domain
                // database (`CaughtLengthRead::light`): each part asked only where it decides.
                let oid = || oids.oid(ordinal);
                let held = |id: &dyn Fn() -> Cow<'a, crate::seqid::ParsedSeqId>| {
                    HeldBioseq::of(
                        loads.prefetch_of_report(q_idx),
                        || spec.subject_fetch(crate::blastinput::app::Program::Blastp),
                        iteration.is_none_or(|round| round == 1),
                        || {
                            pssm_read.is_some_and(|sets| {
                                sets.contains(&SetKey::of_database(
                                    (parsed.get(s_idx))
                                        .and_then(Option::as_deref)
                                        .map(|subject| subject.alignment_id()),
                                    || oid().get(),
                                ))
                            })
                        },
                        || {
                            domain_loads.map_or(before, |domain| {
                                PrefetchBefore::Domain(domain.held(&id(), ordinal))
                            })
                        },
                    )
                };
                if let Some((own, holder)) = holder {
                    let read = ParsedLength {
                        own,
                        light,
                        caught,
                        held: &held,
                    };
                    return holder_values(holder, read, oid(), spec, program);
                }
                // `None`: the lookup throws (`common::tabular::SubjectId`).
                let found = ids.get(s_idx).and_then(Option::as_deref);
                let id: &[u8] = found.unwrap_or_default();
                let (accession, accession_version): (&[u8], &[u8]) =
                    match accessions.get(s_idx).and_then(Option::as_ref) {
                        Some([accession, version]) => (accession, version),
                        None => (id, id),
                    };
                let taxonomy = match taxonomy.get(s_idx) {
                    Some(taxonomy) => Cow::Borrowed(taxonomy),
                    None => Cow::Owned(TabularTaxonomy::default()),
                };
                let length = if shows_length { length(s_idx) } else { 0 };
                match parsed.get(s_idx).and_then(Option::as_deref) {
                    // A sequence with parsed Seq-ids: the ids of each definition line and their
                    // titles.
                    Some(subject) => parsed_values(
                        subject,
                        found.map(|_| {
                            [
                                Cow::Borrowed(id),
                                Cow::Borrowed(accession),
                                Cow::Borrowed(accession_version),
                            ]
                        }),
                        taxonomy,
                        ParsedLength {
                            own: length,
                            light,
                            caught,
                            held: &held,
                        },
                        oid(),
                        spec,
                        program,
                    ),
                    // A sequence without parsed Seq-ids: its one definition line's title; no id,
                    // where `GetSeqIdList` throws for the general id
                    // (`TabularSubjectId::Unknown`), in `SetSubjectId` and `x_SetSubjectIds`.
                    None => Ok(SubjectValues {
                        id: Cow::Borrowed(id),
                        accession: Cow::Borrowed(accession),
                        accession_version: Cow::Borrowed(accession_version),
                        gi: 0,
                        all_ids: Vec::new(),
                        titles: Some(vec![titles.get(s_idx).map_or(&[][..], |title| title)]),
                        // `GetSequenceLength`'s by the Seq-align id `gnl|BL_ORD_ID|<OID>` in a row
                        // that reads nothing else of the subject: as for a sequence with parsed
                        // Seq-ids (`CaughtLengthRead::light`, asked only where the scope has a
                        // domain database, `LightLength::domain`), the domain database's loader
                        // answering by its own OID of that number, kept or not.
                        length: if light.domain {
                            caught.light(
                                &|| {
                                    Cow::Owned(crate::algorithm::common::database::bl_ord_id(
                                        oid().get(),
                                    ))
                                },
                                length,
                                &held,
                                program,
                            )?
                        } else {
                            length
                        },
                        taxonomy,
                        failed: found.is_none().then(|| {
                            let [full, accession] =
                                crate::algorithm::common::database::failed_general_lookup(oid());
                            FailedValues {
                                align_id: [Cow::Owned(full), Cow::Owned(accession)],
                                subject_id: true,
                                all_ids: true,
                                thrown: None,
                                empty_handle: false,
                            }
                        }),
                    }),
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
/// The values of a database sequence (OID `oid`) in the rows of a query whose batch's scope loads
/// the holder `holder` (of `length`'s own letters) for its Seq-align id (line DBID hlb): NCBI's
/// formatter empties its scope after each query batch, so those rows show the holder's ids, titles, length
/// and taxonomy, as the rows of every batch show a holder's that every batch loads
/// (`ListedTitles::show_holders`): `parsed_values` with the holder's record in the subject's place.
#[cold]
#[inline(never)]
fn holder_values<'a>(
    holder: &'a ParsedSubject,
    length: ParsedLength<'_, 'a>,
    oid: crate::seqdb::Oid,
    spec: &TabularSpec,
    program: &str,
) -> Result<SubjectValues<'a>> {
    // Refused before the reports where a table reads them
    // (`ListedTitles::tabular_subject_ids`).
    let found = parsed_tabular_ids(holder, false).unwrap_or_default();
    let ids = found.map(|[id, accession, version]| {
        [Cow::Owned(id), Cow::Owned(accession), Cow::Owned(version)]
    });
    let taxonomy = if spec.needs().taxonomy {
        TabularTaxonomy::of_deflines(holder.deflines())
    } else {
        TabularTaxonomy::default()
    };
    parsed_values(
        holder,
        ids,
        Cow::Owned(taxonomy),
        length,
        oid,
        spec,
        program,
    )
}

/// The values that the fields of `spec` show of a database sequence with parsed Seq-ids whose
/// record in its place is `subject` (its own, or a holder's): its tabular ids (`ids`, `None` where
/// the lookup gives none, `parsed_tabular_ids`), `taxonomy`, the length read for it (`length`;
/// `GetSequenceLength`'s, by the Seq-align id) and the OID `oid` that LOSAT's refusals name.
fn parsed_values<'a>(
    subject: &'a ParsedSubject,
    ids: Option<[Cow<'a, [u8]>; 3]>,
    taxonomy: Cow<'a, TabularTaxonomy>,
    length: ParsedLength<'_, 'a>,
    oid: crate::seqdb::Oid,
    spec: &TabularSpec,
    program: &str,
) -> Result<SubjectValues<'a>> {
    let all = if spec.needs().all_deflines {
        subject.all_tabular_ids(true).map_err(|problem| {
            crate::algorithm::common::database::parsed_refusal(
                oid,
                &format!("has {problem}"),
                program,
            )
        })?
    } else {
        Default::default()
    };
    let failed = FailedValues::of_parsed(subject, ids.is_none(), all.failed);
    let [id, accession, accession_version] =
        ids.unwrap_or([Cow::Borrowed(&[]), Cow::Borrowed(&[]), Cow::Borrowed(&[])]);
    Ok(SubjectValues {
        id,
        accession,
        accession_version,
        gi: subject.tabular_gi(),
        all_ids: all.ids,
        titles: Some(
            subject
                .deflines()
                .iter()
                .map(|defline| defline.title.as_deref().unwrap_or_default())
                .collect(),
        ),
        length: length.of(subject, spec, program)?,
        taxonomy,
        failed,
    })
}

/// How a row reads `slen` of a database sequence with parsed Seq-ids ([`parsed_values`]).
#[derive(Clone, Copy)]
struct ParsedLength<'r, 'a> {
    /// The length of the record in the sequence's place (its own, or its holder's).
    own: usize,
    light: LightLength,
    caught: &'r dyn CaughtLengthRead,
    /// What the scope of the report's batch holds of the sequence by its Seq-align id
    /// (`HeldBioseq::of`), asked only where the scope has a domain database.
    held: &'r dyn Fn(&dyn Fn() -> Cow<'a, crate::seqid::ParsedSeqId>) -> HeldBioseq,
}

impl<'a> ParsedLength<'_, 'a> {
    /// `GetSequenceLength`'s, by the Seq-align id, of the sequence whose record in its place is
    /// `subject`: that of a subject whose Bioseq NCBI's scope never holds, whatever a prefetch or a
    /// PSSM asked before, as its load throws (no load in a row that reads nothing else of it, so
    /// no throw recorded) or gives an empty handle (`ParsedSubject::empty_handle`), in a row that
    /// reads nothing else of it, is the loaders', the domain database's first
    /// (`CaughtLengthRead::given`); that of another subject
    /// in such a row, the Bioseq's that the scope of the report's batch holds, else the domain
    /// database's first (`CaughtLengthRead::light`, where the scope has one:
    /// `LightLength::domain`; else the length that the report reads). 0 where no field shows it.
    fn of(self, subject: &'a ParsedSubject, spec: &TabularSpec, program: &str) -> Result<usize> {
        if self.light.alone && (subject.throw_keeps_length() || subject.empty_handle()) {
            Ok(self.caught.given(subject, program)?.unwrap_or(self.own))
        } else if self.light.domain {
            self.caught.light(
                &|| Cow::Borrowed(subject.alignment_id()),
                subject.read_length(self.own),
                self.held,
                program,
            )
        } else if spec.has(TabularField::SubjectLength) {
            Ok(subject.read_length(self.own))
        } else {
            Ok(0)
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:837-842
/// The tabular ids (`sseqid`, `sacc`, `saccver`) of a database sequence's record `subject` (its
/// own or a holder's): none where the scope gets no Bioseq (`empty_handle`) or the lookup gives
/// none (`ParsedSubject::tabular_ids`); empty ones where it throws and no table `reads` the
/// subject; else the problem, which LOSAT refuses.
pub(super) fn parsed_tabular_ids(
    subject: &ParsedSubject,
    reads: bool,
) -> std::result::Result<Option<[Vec<u8>; 3]>, &'static str> {
    if subject.empty_handle() {
        return Ok(None);
    }
    match subject.tabular_ids(true) {
        Err(_) if !reads => Ok(Some(Default::default())),
        found => found,
    }
}

/// Whether `app`'s tabular report of `spec` reads the alignment rows (`TabularHsp::rows`): the
/// fields that show them (`TabularNeeds::rows`), and rpsblast's `nident`, `pident` and `mismatch`.
/// NCBI's formatter counts those on the aligned sequences of its scope, inside its alignment block
/// (`TabularSpec::opens_counts`), while the RPS engine's count, the Seq-align's `num_ident` that
/// opens the block for `nident`, is on the masked query (`core/blast_traceback.c:589-594`, the
/// core's subject is the user query as searched): rpsblast's rows of such a report are rendered
/// and handed to the HSPs whose block opens. The other programs count on the letters as read in
/// their engines, so the rows and the engine agree.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:973-980
/// `rows` is `TabularNeeds::rows` of `spec`.
pub(super) fn needs_rows(rows: bool, spec: &TabularSpec, app: BlastpApp) -> bool {
    rows || (app == BlastpApp::Rpsblast
        && [
            TabularField::NumIdentical,
            TabularField::PercentIdentical,
            TabularField::Mismatches,
        ]
        .into_iter()
        .any(|field| spec.has(field)))
}

/// The spec of a tabular report with a field list or a delimiter, or of outfmt 10 or 20, of a
/// `-outfmt` value read as NCBI reads it (`app::parse_formatting_string`), as `app`'s formatter
/// writes it (`TabularSpec::of_app`: psiblast's and rpsblast's without the custom delimiter);
/// `None` for the other formats and for the default outfmt 6 and 7. Every report of the blastp
/// engine reads its spec here, from the value of the command line or the library's as given.
pub(super) fn custom_tabular_spec(
    outfmt: impl AsRef<[u8]>,
    app: BlastpApp,
) -> Option<&'static TabularSpec> {
    let choice = crate::blastinput::app::parse_formatting_string(outfmt).ok()?;
    let format = crate::blastinput::app::ReportFormat::from_number(choice.number)?;
    TabularSpec::of_app(format, &choice, app.request_kind()).map(TabularSpec::intern)
}

/// Writes the warning of the formatter that NCBI makes for outfmt 20's header line, which it
/// writes before it reads the first query batch (`PrintProlog`, blastp_app.cpp:253): the
/// taxonomy database's warning when the field list checks it and `taxdb.bti` is not found
/// (`x_CheckTaxDB`, `TabularSpec::checks_taxdb`). The line itself comes with outfmt 0 to 4's
/// prolog (`blast_engine::write_pairwise_prologs`, `report::tabular::write_field_names`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:348-357
pub(super) fn write_tabular_prolog_warning(
    spec: &TabularSpec,
    taxdb_found: bool,
    program: &str,
    diagnostics: &mut dyn Write,
) -> Result<()> {
    if let Some(line) = spec
        .formatter_warning(taxdb_found, program)
        .filter(|_| spec.kind == TabularKind::CsvWithHeader)
    {
        diagnostics.write_all(line.as_bytes())?;
        diagnostics.flush()?;
    }
    Ok(())
}

/// The reports of a run without a query batch: outfmt 7's count of 0 queries with the warning of
/// the epilog's formatter (`PrintEpilog`), nothing for outfmt 6, 10 and 20 (outfmt 20's line of
/// the field names came before, `report::tabular::write_field_names`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2233-2238
pub(super) fn write_tabular_without_queries(
    spec: &TabularSpec,
    taxdb_found: bool,
    program: &str,
    writer: &mut dyn crate::report::ostream::ReportWrite,
    diagnostics: &mut dyn Write,
) -> Result<()> {
    if spec.kind == TabularKind::Commented {
        if let Some(line) = spec.formatter_warning(taxdb_found, program) {
            writer.flush()?;
            diagnostics.write_all(line.as_bytes())?;
            diagnostics.flush()?;
        }
        TabularWriter::new(spec, crate::blastinput::app::Program::Blastp, "", None)
            .epilog(writer, 0)?;
        // The epilog's `CBlastTabularInfo` flushes the stream in its destructor.
        writer.ncbi_flush()?;
    }
    Ok(())
}

/// psiblast's epilog of a tabular report after its last round (`blast_engine::psi_round`): outfmt
/// 7's count of the rounds formatted, after the warning of the epilog's formatter, as
/// `write_blastp_tabular` writes it with `tab.epilog`; nothing for the other kinds.
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2233-2236 (cited at
// `write_blastp_tabular`)
#[cold]
#[inline(never)]
pub(super) fn write_tabular_round_epilog(
    spec: &TabularSpec,
    taxdb_found: bool,
    program: &str,
    writer: &mut dyn crate::report::ostream::ReportWrite,
    diagnostics: &mut dyn Write,
    rounds: usize,
) -> Result<()> {
    if spec.kind != TabularKind::Commented {
        return Ok(());
    }
    if let Some(line) = spec.formatter_warning(taxdb_found, program) {
        writer.flush()?;
        diagnostics.write_all(line.as_bytes())?;
        diagnostics.flush()?;
    }
    TabularWriter::new(spec, crate::blastinput::app::Program::Blastp, "", None)
        .epilog(writer, rounds)?;
    writer.ncbi_flush()?;
    Ok(())
}

/// Writes the report of every query of `hit_lists` (indexed by query) to `writer`, each query's
/// warnings (and the taxonomy database's warning of its formatter) before its lines, and outfmt 7's
/// last line after the last query when `tab.epilog`. `probe` marks each row (the format observer).
/// `rows` gives the rendered alignments of each query's HSPs, in the order of its lists, when a
/// field shows them (`TabularNeeds::rows`; rpsblast's identities, `needs_rows`).
pub(super) fn write_blastp_tabular(
    tab: &BlastpTabular<'_>,
    hit_lists: &[Option<BlastpHitList>],
    writer: &mut dyn crate::report::ostream::ReportWrite,
    warnings: Option<&mut QueryWarnings<'_>>,
    probe: Option<&mut FormatProbe<'_>>,
    rows: Option<&mut QueryRows<'_>>,
) -> Result<()> {
    if tab.app == BlastpApp::Rpsblast {
        return write_rpsblast_tabular(tab, hit_lists, writer, warnings, probe, rows);
    }
    write_tabular_rows::<false>(tab, hit_lists, writer, warnings, probe, rows)
}

/// Writes the organism report (outfmt 18, `report::tax_report`) of every query of `hit_lists`
/// (indexed by query) to `writer`, each query's warnings before its report: the caption, the
/// `Query=` block of its title (`tab.query_titles`) with the length of its record
/// (`record_lengths`), and the table of its reported HSPs in the hit lists' order. The report is
/// made before the batch's first byte (`tax_report::report_batch`), so that LOSAT's refusals come
/// before it; `tab.names` carries the run's taxonomy database; `html`: `-html`.
pub(super) fn write_blastp_tax_report(
    tab: &BlastpTabular<'_>,
    record_lengths: &[usize],
    hit_lists: &[Option<BlastpHitList>],
    writer: &mut crate::cli::NcbiOstream<'_>,
    warnings: Option<&mut QueryWarnings<'_>>,
    html: bool,
) -> Result<()> {
    use crate::report::tax_report::{name_joined_hits, report_batch, write_report, TaxQuery};
    let mut queries: Vec<TaxQuery<'_>> = hit_lists
        .iter()
        .enumerate()
        .map(|(q_idx, hit_list)| TaxQuery {
            title: tab
                .query_titles
                .get(q_idx)
                .map_or(&b""[..], |title| title.as_ref()),
            length: record_lengths.get(q_idx).copied().unwrap_or_default(),
            // A query of a batch that NCBI did not search has no Seq-align-set.
            hsps: (!tab.unsearched.get(q_idx).copied().unwrap_or(false))
                .then(|| tax_hsps(hit_list.as_ref())),
        })
        .collect();
    let (parsed, plain, loads) = tax_subjects(tab);
    name_joined_hits(&mut queries, parsed);
    let holders = holder_tax_lines(&tab.subjects, &queries, None);
    let seen = TaxScopes {
        subjects: &tab.subjects,
        query_of: None,
        holders: holders.as_ref(),
    };
    let report = report_batch(
        &queries,
        parsed,
        plain,
        true,
        loads,
        tab.names,
        tab.program,
        Some(tab.post_name()),
        html,
        Some(&seen),
        &[],
        None,
    )?;
    write_report(writer, warnings, &queries, &report)?;
    Ok(())
}

/// The records that NCBI's scope of each query's batch finds in subjects' places in the organism
/// report (`tax_report::SeenRecords`), as the rows read them (`TabularSubjects::pair_record`): a
/// query Bioseq, else the batch holder, whose definition lines `holders` holds (`None` where no
/// reported pair has one).
struct TaxScopes<'t, 's> {
    subjects: &'t TabularSubjects<'s>,
    /// The call's query of each report (psiblast `-phi_pattern`'s occurrences,
    /// `write_phi_tax_report`), `None` where each report is the call's query's.
    query_of: Option<&'t [usize]>,
    holders: Option<&'t HolderTaxLines>,
}

impl<'t, 's: 't> crate::report::tax_report::SeenRecords<'t> for TaxScopes<'t, 's> {
    #[inline]
    fn of(
        &self,
        query: usize,
        subject: usize,
    ) -> Option<crate::report::tax_report::SeenRecord<'t>> {
        use crate::report::tax_report::SeenRecord;
        let query = self.query_of.map_or(query, |query_of| query_of[query]);
        match self.subjects.pair_record(query, subject) {
            PairRecord::Found(bioseq) => Some(SeenRecord::Found(bioseq)),
            PairRecord::Holder(_, record) => Some(
                self.holders
                    .expect("`holder_tax_lines` adds the holder of every reported pair")
                    .seen(record),
            ),
            PairRecord::Own => None,
        }
    }

    fn may_have_lineless_holder(&self) -> bool {
        self.holders.is_some_and(HolderTaxLines::lineless)
    }
}

/// The definition lines of the batch holders of the pairs of `queries`' HSPs (`TaxScopes`;
/// `query_of` as there), `None` where the reports of `subjects` write no holder
/// (`TabularSubjects::batch_holder`): without `held`, no pair is read.
fn holder_tax_lines(
    subjects: &TabularSubjects<'_>,
    queries: &[crate::report::tax_report::TaxQuery<'_>],
    query_of: Option<&[usize]>,
) -> Option<HolderTaxLines> {
    if !matches!(subjects, TabularSubjects::Database { held: Some(_), .. }) {
        return None;
    }
    let mut lines = HolderTaxLines::default();
    for (report, query) in queries.iter().enumerate() {
        let q_idx = query_of.map_or(report, |query_of| query_of[report]);
        for hsp in query.hsps.iter().flatten() {
            if let PairRecord::Holder(_, record) = subjects.pair_record(q_idx, hsp.subject) {
                lines.add(record, true);
            }
        }
    }
    (!lines.is_empty()).then_some(lines)
}

/// The organism report's HSPs of the final hit list `hit_list` (`TaxHsp`), in its order.
#[inline(always)]
fn tax_hsps(hit_list: Option<&BlastpHitList>) -> Vec<crate::report::tax_report::TaxHsp> {
    hit_list
        .into_iter()
        .flat_map(reported)
        .flat_map(|hsp_list| &hsp_list.hsps)
        .map(|hsp| crate::report::tax_report::TaxHsp {
            subject: hsp.s_idx as usize,
            evalue: hsp.e_value,
            bit_score: hsp.bit_score,
        })
        .collect()
}

/// What the organism report reads of the subjects of `tab` (`tax_report::report_batch`): their
/// parsed Seq-ids, each subject's plain values (`TaxPlain`) and the database's loads.
#[inline(always)]
#[allow(clippy::type_complexity)]
fn tax_subjects<'t>(
    tab: &'t BlastpTabular<'t>,
) -> (
    &'t [Option<Arc<ParsedSubject>>],
    impl Fn(usize) -> crate::report::tax_report::TaxPlain<'t> + 't,
    Option<&'t crate::report::db_subject::HitLoads>,
) {
    use crate::report::tax_report::TaxPlain;
    let parsed = match &tab.subjects {
        TabularSubjects::Records { parsed, .. } | TabularSubjects::Database { parsed, .. } => {
            *parsed
        }
    };
    let plain = move |s_idx: usize| match &tab.subjects {
        TabularSubjects::Records { records, .. } => TaxPlain::Record {
            local_id: records[s_idx].local_id.as_bytes(),
            title: &records[s_idx].title,
        },
        TabularSubjects::Database {
            ordinals,
            oids,
            titles,
            sources,
            taxonomy,
            ..
        } => TaxPlain::Stored {
            oid: oids.oid(ordinals.get(s_idx).copied().unwrap_or_default()),
            title: titles.get(s_idx).map_or(&[][..], |title| title),
            source: crate::report::pairwise::stored_source(sources, s_idx as u32),
            taxid: taxonomy.get(s_idx).map_or(0, |taxonomy| taxonomy.taxid),
        },
    };
    let loads = match &tab.subjects {
        TabularSubjects::Records { .. } => None,
        TabularSubjects::Database { loads, .. } => Some(*loads),
    };
    (parsed, plain, loads)
}

/// One batch of PHI-BLAST's organism report (`write_phi_tax_report`): its queries (the call's),
/// its query with letters (`searched`), its messages, each result's query (whose title and record
/// length head its report) and final hit list (one for each occurrence), and whether NCBI
/// searched it.
pub(super) struct PhiTaxBatch {
    pub(super) queries: std::ops::Range<usize>,
    pub(super) searched: usize,
    pub(super) messages: Vec<u8>,
    pub(super) results: Vec<(usize, Option<BlastpHitList>)>,
    pub(super) unsearched: bool,
}

/// psiblast `-phi_pattern`: the organism report (outfmt 18) of PHI-BLAST's batches `batches`
/// (`PrintPhiResult`): for each, the warnings of its queries (`QueryWarnings::phi_batch`), its
/// messages, the caption once, then the report of each occurrence in turn
/// (`TaxReport::write_result`) under the title and length of its first query; a sequence that
/// the scope finds as the query shows it in each (`seen_at` of the batch's query with letters).
/// The reports are made before the first byte (`tax_report::report_batch`). Each occurrence's
/// report reads the subjects of the batch's query with letters (`QueryWarnings::phi_batch`).
/// Without NCBI's Karlin block for the matrix and gap costs (`no_statistics`, the message) no
/// batch is searched, and LOSAT refuses the report there, where NCBI's throws.
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2058-2065
#[cold]
pub(super) fn write_phi_tax_report(
    tab: &BlastpTabular<'_>,
    record_lengths: &[usize],
    batches: &[PhiTaxBatch],
    writer: &mut crate::cli::NcbiOstream<'_>,
    mut warnings: Option<&mut QueryWarnings<'_>>,
    html: bool,
    no_statistics: Option<&str>,
) -> Result<()> {
    use crate::report::tax_report::{report_batch, TaxQuery};
    let mut queries = Vec::new();
    let mut query_of = Vec::new();
    for batch in batches {
        for (q_idx, list) in &batch.results {
            queries.push(TaxQuery {
                title: tab
                    .query_titles
                    .get(*q_idx)
                    .map_or(&b""[..], |title| title.as_ref()),
                length: record_lengths.get(*q_idx).copied().unwrap_or_default(),
                hsps: (!batch.unsearched).then(|| tax_hsps(list.as_ref())),
            });
            query_of.push(batch.searched);
        }
    }
    let (parsed, plain, loads) = tax_subjects(tab);
    let holders = holder_tax_lines(&tab.subjects, &queries, Some(query_of.as_slice()));
    let seen = TaxScopes {
        subjects: &tab.subjects,
        query_of: Some(query_of.as_slice()),
        holders: holders.as_ref(),
    };
    let report = report_batch(
        &queries,
        parsed,
        plain,
        true,
        loads,
        tab.names,
        tab.program,
        Some(tab.post_name()),
        html,
        Some(&seen),
        &[],
        None,
    )?;
    let report = match no_statistics {
        Some(cause) => report.with_unsearched_cause(cause),
        None => report,
    };
    let mut result = 0;
    for batch in batches {
        // The batch's posts here; its results read the subjects of its query with letters.
        let mut batch_warnings = QueryWarnings::phi_batch(
            warnings.as_deref_mut(),
            batch.queries.clone(),
            batch.searched,
            &mut *writer,
        )?;
        writer.write_all(&batch.messages)?;
        report.write_caption(writer)?;
        for _ in &batch.results {
            let query = &queries[result];
            match batch_warnings.as_deref_mut() {
                Some(warnings) => {
                    let titles = warnings.title_decodes();
                    let (reads, sink) = warnings.reads_and_sink();
                    report.write_result(
                        result,
                        writer,
                        sink,
                        reads.map(|cursor| (cursor, result)),
                        titles,
                        query.title,
                        query.length,
                    )?;
                }
                None => report.write_result(
                    result,
                    writer,
                    &mut std::io::sink(),
                    None,
                    None,
                    query.title,
                    query.length,
                )?,
            }
            result += 1;
        }
    }
    if let Some(warnings) = warnings {
        warnings.after_last_query(batches.last().map_or(0, |batch| batch.queries.end), writer)?;
    }
    Ok(())
}

/// rpsblast's report (`write_tabular_rows` with the gate of its rows on NCBI's alignment block,
/// `needs_rows`). Cold and out of line (no NCBI counterpart: code placement only), so that
/// blastp's and psiblast's writer keeps the default path's code.
#[cold]
#[inline(never)]
fn write_rpsblast_tabular(
    tab: &BlastpTabular<'_>,
    hit_lists: &[Option<BlastpHitList>],
    writer: &mut dyn crate::report::ostream::ReportWrite,
    warnings: Option<&mut QueryWarnings<'_>>,
    probe: Option<&mut FormatProbe<'_>>,
    rows: Option<&mut QueryRows<'_>>,
) -> Result<()> {
    write_tabular_rows::<true>(tab, hit_lists, writer, warnings, probe, rows)
}

/// Bioseq length of a query in a call with a query whose ids repeat an earlier record's of another
/// length (`BlastpTabular::repeat_lengths`), kept out of line so that the queries of the other
/// calls test one `Option` in `write_tabular_rows`.
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:880-887
#[cold]
#[inline(never)]
fn repeat_query_length(repeat_lengths: &[usize], q_idx: usize, query_length: usize) -> usize {
    repeat_lengths.get(q_idx).copied().unwrap_or(query_length)
}

/// `write_blastp_tabular`; `RPS`: rpsblast's report, whose rows are read for its identities and
/// handed only to the HSPs whose alignment block opens (`needs_rows`).
fn write_tabular_rows<const RPS: bool>(
    tab: &BlastpTabular<'_>,
    hit_lists: &[Option<BlastpHitList>],
    writer: &mut dyn crate::report::ostream::ReportWrite,
    mut warnings: Option<&mut QueryWarnings<'_>>,
    mut probe: Option<&mut FormatProbe<'_>>,
    mut rows: Option<&mut QueryRows<'_>>,
) -> Result<()> {
    let spec = tab.spec;
    let needs = spec.needs();
    // Which rows read their subject (`TabularSpec::subject_fetch`).
    let fetch = spec.subject_fetch(crate::blastinput::app::Program::Blastp);
    let light = tab.subjects.light_length(spec);
    let rows_read = if RPS {
        needs_rows(needs.rows, spec, tab.app)
    } else {
        needs.rows
    };
    // The refusals of `sall*` (`ParsedSubject::all_tabular_ids`) come before the first byte;
    // those of the other ids are made with them (`tabular_subject_ids`).
    if needs.all_deflines {
        for (q_idx, hit_list) in hit_lists.iter().enumerate() {
            for hsp_list in hit_list.iter().flat_map(reported) {
                if let Some(first) = hsp_list.hsps.first() {
                    tab.subjects.values_for(
                        q_idx,
                        first.s_idx as usize,
                        spec,
                        tab.program,
                        tab.iteration,
                        light,
                    )?;
                }
            }
        }
    }
    // rpsblast's options carry no matrix name (the `.aux` matrix goes to the search's options
    // only), so NCBI's formatter has no matrix and counts the identities as the positives.
    // deltablast's formatter, which also writes the domain sections of `-show_domain_hits`, has
    // deltablast's `-matrix` (`formatter_app`).
    //
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:238
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3552-3556
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1017-1020
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:261-283
    let table = TabularWriter::new(
        spec,
        crate::blastinput::app::Program::Blastp,
        tab.program_version,
        (tab.formatter_app != BlastpApp::Rpsblast).then_some(tab.matrix),
    );
    // NCBI makes a formatter for each query's report and for outfmt 7's epilog, and each warns
    // when the field list asks for a name of the taxonomy database that it cannot find.
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:139-158
    let taxdb_warning = spec.formatter_warning(tab.taxdb_found, tab.post_name());
    let warn = |writer: &mut dyn Write, warnings: Option<&mut QueryWarnings<'_>>| -> Result<()> {
        if let (Some(line), Some(warnings)) = (taxdb_warning.as_deref(), warnings) {
            writer.flush()?;
            warnings.sink.write_all(line.as_bytes())?;
            warnings.sink.flush()?;
        }
        Ok(())
    };
    // The bytes of one comment block or one row, written to the report stream as soon as they
    // are made (as NCBI's insertions reach its stream): nothing of a query's report is held.
    let mut buf: Vec<u8> = Vec::new();
    let mut query_ranges: Vec<(u64, u64)> = Vec::new();
    // The index of the next HSP in the final hit lists (the probe's HSP number).
    let mut hsp_index: HspIndex = 0;
    for (q_idx, hit_list) in hit_lists.iter().enumerate() {
        // The query's warnings come before its lines (`QueryWarnings`), then the warning of its
        // formatter.
        if let Some(warnings) = warnings.as_deref_mut() {
            warnings.before_query(q_idx, &mut *writer)?;
        }
        warn(&mut *writer, warnings.as_deref_mut())?;
        let searched_length = tab.searched_lengths.get(q_idx).copied().unwrap_or_default();
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:787-790,880-887
        let mut query_length = tab.range_length.unwrap_or(searched_length);
        if let Some(repeat_lengths) = tab.repeat_lengths {
            query_length = repeat_query_length(repeat_lengths, q_idx, query_length);
        }
        let query = TabularQuery::of_ids(
            tab.query_records.get(q_idx).and_then(FastaRecord::believed),
            tab.query_ids.get(q_idx).map_or(&b""[..], |id| id.as_ref()),
            query_length,
        );
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1277-1278
        // A query of a batch that NCBI did not search has no Seq-align set, so no count.
        let num_hits = (!tab.unsearched.get(q_idx).copied().unwrap_or(false)).then(|| {
            tab.hits_found.map_or_else(
                || {
                    hit_list.as_ref().map_or(0, |hit_list| {
                        reported(hit_list).map(|hsp_list| hsp_list.hsps.len()).sum()
                    })
                },
                |found| found.get(q_idx).copied().unwrap_or_default(),
            )
        });
        table.round_query_header(
            &mut buf,
            tab.iteration,
            tab.query_titles
                .get(q_idx)
                .map_or(&b""[..], |title| title.as_ref()),
            tab.database,
            num_hits,
        )?;
        writer.write_all(&buf)?;
        buf.clear();
        let Some(hit_list) = hit_list else {
            // `~CBlastTabularInfo` of the query's report flushes the stream.
            writer.ncbi_flush()?;
            continue;
        };
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:973-986
        // The rows of the query's HSPs when a field shows them, and the next one's index.
        let query_rows: Option<&[PairwiseHit]> = match rows.as_deref_mut() {
            Some(rows) if rows_read => Some(rows.query(q_idx)?),
            _ => None,
        };
        let mut row_index = 0usize;
        // The query's (or round's) formatter (`TabularRows`).
        let mut table_rows = TabularRows::default();
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:595-605
        // The HSPs of one subject are one group of `InsertSubjectScores` (a hit list holds a
        // subject once), with those of the subjects that follow it in its hit
        // (`report::tabular::subject_coverage`); `qcovus` is blastn's only
        // (blast_format.cpp:818-820).
        let lists =
            &hit_list.hsplist_array[..hit_list.hsplist_count.min(hit_list.hsplist_array.len())];
        let coverage = if needs.qcovs {
            crate::report::tabular::subject_coverage(
                lists,
                |list| list.hsps.first().map(|hsp| hsp.s_idx as usize),
                tab.subjects.parsed(),
            )
        } else {
            Vec::new()
        };
        let mut group_qcovs = -1;
        for (list_index, hsp_list) in reported(hit_list).enumerate() {
            let Some(first) = hsp_list.hsps.first() else {
                continue;
            };
            let s_idx = first.s_idx as usize;
            let values =
                tab.subjects
                    .values_for(q_idx, s_idx, spec, tab.program, tab.iteration, light)?;
            let qcovs = match coverage.get(list_index) {
                Some(crate::report::tabular::SubjectCoverage::Group(range)) => {
                    query_ranges.clear();
                    // An HSP of length 0 has no letter to cover (its range is empty).
                    query_ranges.extend(
                        lists[range.clone()]
                            .iter()
                            .flat_map(|list| &list.hsps)
                            .filter(|hsp| hsp.length > 0)
                            .map(|hsp| (hsp.q_start as u64 - 1, hsp.seqalign_ends().0 as u64 - 1)),
                    );
                    group_qcovs =
                        coverage_percent(subject_covered_length(&mut query_ranges), query_length);
                    group_qcovs
                }
                Some(crate::report::tabular::SubjectCoverage::Kept) => group_qcovs,
                Some(crate::report::tabular::SubjectCoverage::Unset) | None => -1,
            };
            let subject = values.subject(tab.names, qcovs, s_idx);
            // A subject whose lookups fail shows what the last found subject set
            // (`TabularRows::last_found`), made again from its index.
            let kept_values = match table_rows.last_found() {
                Some(kept) if table.fails(&subject) => Some(tab.subjects.values_for(
                    q_idx,
                    kept,
                    spec,
                    tab.program,
                    tab.iteration,
                    light,
                )?),
                _ => None,
            };
            let kept = kept_values
                .as_ref()
                .zip(table_rows.last_found())
                .map(|(values, kept)| values.subject(tab.names, -1, kept));
            // The subject's `qcovhsp` rule: its rows only divide.
            let qcovhsp = QueryCoveragePerHsp::of_subject(
                tab.ungapped,
                hsp_list.hsps.len(),
                searched_length as i32,
                query_length as i32,
            );
            for (index_in_list, hsp) in hsp_list.hsps.iter().enumerate() {
                if let Some(coding) = tab.query_other_coding.filter(|_| spec.reads_sequences()) {
                    return Err(crate::report::tabular::query_sequence_end(
                        writer, &buf, coding,
                    ));
                }
                // The Seq-align's `num_ident` (the engine's count where the reports' recount
                // replaced it, `BlastpTabular::engine_counts`).
                let seqalign_num_ident = tab.engine_counts.num_ident(
                    (q_idx as u32, list_index as u32, index_in_list as u32),
                    hsp.num_ident,
                );
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:837-838
                // A row that reads the subject loads it first where the query's batch did not
                // prefetch it: the texts of its taxonomy lookups follow the rows before it
                // (`QueryWarnings::subject_read`), before those of the row's own lookups.
                if let Some(warnings) = warnings.as_deref_mut() {
                    if warnings.reads_with_texts(q_idx) && fetch.reads(seqalign_num_ident) {
                        warnings.subject_read(q_idx, hsp.s_idx, &mut *writer)?;
                    }
                }
                // A row that reads a subject whose load throws outside the subject block ends
                // the run (`TabularWriter::ends_run`).
                if let Some(exception) = table.ends_run(
                    &subject,
                    crate::blastinput::app::Program::Blastp,
                    seqalign_num_ident,
                ) {
                    return Err(crate::report::tabular::run_end(
                        writer,
                        &buf,
                        exception,
                        || {
                            if let Some(warnings) = warnings.as_deref_mut() {
                                warnings.end_run();
                            }
                        },
                    ));
                }
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:839-842
                // The row's read of the subject's definition line posts for the bytes of its
                // title that NCBI replaces (`QueryWarnings::title_read`), before the texts of the
                // row's lookups.
                if let Some(warnings) = warnings.as_deref_mut().filter(|warnings| {
                    table.title_posts(&subject, warnings.title_decodes(), hsp.s_idx)
                }) {
                    warnings.title_read(hsp.s_idx, &mut *writer)?;
                }
                // The texts of the row's lookups of the taxonomy database (`x_SetTaxInfoAll`,
                // `x_SetTaxInfo`) follow the rows before it.
                if let (Some(names), Some(warnings), true) = (
                    tab.names,
                    warnings.as_deref_mut(),
                    table.sets_subject(&subject),
                ) {
                    let text = names.row_messages(spec, &values.taxonomy);
                    if !text.is_empty() {
                        writer.flush()?;
                        warnings.sink.write_all(&text)?;
                        warnings.sink.flush()?;
                    }
                }
                let rows = match query_rows {
                    // rpsblast's identities: the rows inside NCBI's alignment block only (`nident`
                    // alone opens it on the engine's count, `needs_rows`).
                    Some(_) if RPS && !spec.opens_counts(&seqalign_num_ident) => None,
                    Some(rows) => Some(hsp_rows(rows, row_index, hsp)?),
                    None => None,
                };
                row_index += 1;
                let mut row = tabular_hsp(hsp, qcovhsp, rows);
                // Outside NCBI's alignment block `nident` is the 0 of `x_ResetFields`: with
                // `nident` the block stays closed only on a Seq-align count of 0, which is that 0.
                if !spec.opens_counts(&seqalign_num_ident) {
                    row.num_ident = seqalign_num_ident;
                }
                // One printed row is one HSP; the probe marks it without changing it.
                if let Some(probe) = probe.as_deref_mut() {
                    writer.flush()?;
                    probe.begin(hsp_index);
                }
                // A row where NCBI has no result ends the run after its bytes before the stop
                // (`report::tabular::RowStop`).
                if let Some(stop) = table.row(
                    &mut buf,
                    &mut table_rows,
                    &query,
                    &subject,
                    kept.as_ref(),
                    &row,
                ) {
                    return Err(crate::report::tabular::row_stop_end(
                        writer,
                        &buf,
                        stop,
                        tab.subjects
                            .stopped_subject(q_idx, stop.subject, stop.lineless),
                        tab.program,
                        || {
                            if let Some(warnings) = warnings.as_deref_mut() {
                                warnings.end_run();
                            }
                        },
                    ));
                }
                writer.write_all(&buf)?;
                buf.clear();
                if let Some(probe) = probe.as_deref_mut() {
                    writer.flush()?;
                    probe.end(hsp_index);
                }
                hsp_index += 1;
            }
        }
        writer.ncbi_flush()?;
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2233-2236
    // The warnings after the last query's report (`QueryWarnings::after_last_query`).
    if let Some(warnings) = warnings.as_deref_mut() {
        warnings.after_last_query(hit_lists.len(), &mut *writer)?;
    }
    if let (TabularKind::Commented, Some(num_queries)) = (spec.kind, tab.epilog) {
        warn(&mut *writer, warnings)?;
        table.epilog(writer, num_queries)?;
        writer.ncbi_flush()?;
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream.c:271-327
/// The HSP lists of a final hit list that the reports show (its first `hsplist_count`), as the
/// default report walks them (`write_blastp_tabular_hit_lists`).
fn reported(hit_list: &BlastpHitList) -> impl Iterator<Item = &super::hsp::BlastpHspList> {
    hit_list.hsplist_array.iter().take(hit_list.hsplist_count)
}

/// The rows of the HSP `hsp` (the `index`-th of its query's final list, whose rows are `rows`):
/// its rendered alignment, whose end gaps the table reads from the HSP's script
/// (`TabularHsp::ops`).
fn hsp_rows<'r>(
    rows: &'r [PairwiseHit],
    index: HspIndex,
    hsp: &BlastpHsp,
) -> Result<(&'r [u8], &'r [u8])> {
    let rendered = rows
        .get(index)
        .filter(|row| row.hit.q_idx == hsp.q_idx && row.hit.s_idx == hsp.s_idx);
    match rendered.and_then(|row| Some((row.query_seq.as_deref()?, row.subject_seq.as_deref()?))) {
        Some((query, subject)) => Ok((query.as_bytes(), subject.as_bytes())),
        None => anyhow::bail!("unimplemented BLASTP tabular rows of a final HSP"),
    }
}

/// The values of one HSP's row: its Seq-align's coordinates (`BlastpHsp::seqalign_ends`), scores
/// and lengths (`SetFields`), its `qcovhsp` by its subject's rule `coverage`, `rows` when a field
/// shows them.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1071-1094
/// The gaps are the alignment's columns that are neither identities nor mismatches
/// (`BlastpHsp::gap_letters`); the gap openings and the identities are the default row's. A
/// protein HSP runs forward on both sequences: the frames are 1.
fn tabular_hsp<'r>(
    hsp: &'r BlastpHsp,
    coverage: QueryCoveragePerHsp,
    rows: Option<(&'r [u8], &'r [u8])>,
) -> TabularHsp<'r> {
    let (q_end, s_end) = hsp.seqalign_ends();
    let ops = hsp.gap_info.as_deref().unwrap_or_default();
    let (length, gap_opens, gaps) = if hsp.raw_score < 0 {
        strip_trailing_both_gaps(hsp.length, hsp.gapopen, hsp.gap_letters(), ops)
    } else {
        (hsp.length, hsp.gapopen, hsp.gap_letters())
    };
    TabularHsp {
        q_start: hsp.q_start as i64,
        q_end: q_end as i64,
        s_start: hsp.s_start as i64,
        s_end: s_end as i64,
        evalue: crate::report::serial::seqalign::seqalign_evalue_read(hsp.e_value),
        bit_score: hsp.bit_score,
        score: hsp.raw_score,
        length,
        gap_opens,
        gaps,
        num_ident: hsp.num_ident,
        q_frame: 1,
        s_frame: 1,
        rows,
        ops,
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1222-1226
        // The HSP's query letters, in its context (its own ends: `Blast_HSPGetQueryCoverage` of
        // the BlastHSP) and in its Seq-align.
        qcovhsp: coverage.of_hsp(
            (hsp.q_end + 1 - hsp.q_start) as i32,
            (q_end + 1 - hsp.q_start) as i32,
        ),
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:1209-1229
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1100-1122
/// Strips any trailing all-gap segment (`length > sum(ops)`) of a remapped `-subject` PHI-BLAST
/// HSP (`raw_score < 0`) before `TabularHsp::within_query_range` removes query end gaps in `ops`.
#[cold]
#[inline(never)]
fn strip_trailing_both_gaps(
    length: usize,
    gap_opens: usize,
    gaps: usize,
    ops: &[crate::common::GapEditOp],
) -> (usize, usize, usize) {
    if !ops.is_empty() {
        let ops_len: usize = ops.iter().map(|op| op.num() as usize).sum();
        let both_gaps = length.saturating_sub(ops_len);
        if both_gaps > 0 {
            return (
                length.saturating_sub(both_gaps),
                gap_opens.saturating_sub(1),
                gaps.saturating_sub(both_gaps),
            );
        }
    }
    (length, gap_opens, gaps)
}

#[cfg(test)]
#[path = "tabular_tests.rs"]
mod tests;
