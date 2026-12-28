//! The organism report (`-outfmt 18`, with or without `-html`) of an archive's object: NCBI's
//! `CBlastFormat::PrintOneResultSet` of format 18 for each result set (the caption, the query's
//! `Query=` block and `CTaxFormat`'s report of its Seq-aligns), made by the search programs'
//! writer (`report::tax_report`) of the subjects that the Seq-aligns name, as the tabular and
//! pairwise formats find them (`tabular::Subjects`, `tabular::BioseqRecords`).

use std::borrow::Cow;
use std::collections::{BTreeSet, HashMap};
use std::io::{self, Write};
use std::ops::Range;
use std::sync::Arc;

use anyhow::Result;

use super::pairwise::{covered_program, PostOut, SinkCell, StreamOut, UNCOVERED_PROGRAM};
use super::refusals::{Refusal, ORGANISM_FORMAT};
use super::tabular::{
    first_read_texts, load_texts_of, object_queries, prefetch_object, refused_in, BioseqRecords,
    LoadsAt, ObjectInputs, PrefetchAligns, PrefetchRead, PreviousTaxId, QueryLookups, ReportSink,
    RowIds, ScopeBioseqs, ScopeInputs, SubjectRead, SubjectSource, Subjects, TaxSteps, TitlesRead,
    LOCAL_ELSEWHERE,
};
use super::PROGRAM;
use crate::algorithm::common::database::{
    check_reported_title, prefetch_warning_of, tabular_names, ReportedHeader, RowLookups, TaxdbRun,
    TaxdbSetting, TitleReads,
};
use crate::report::archive::read::request::Request;
use crate::report::archive::read::Stop;
use crate::report::db_subject::{joined_in_reports, ParsedSubject};
use crate::report::defline::SourceTaxname;
use crate::report::ostream::NcbiOstream;
use crate::report::query_warnings::{QueryReads, QueryWarnings};
use crate::report::serial::asn_types::view::V;
use crate::report::serial::seqalign_read::{read_set, ListReads, ReadStop};
use crate::report::tabular::{TabularKind, TabularNames, TabularSpec};
use crate::report::tax_report::{
    report_batch, write_report, TaxHsp, TaxPlain, TaxQuery, TaxReportStop,
};
use crate::report::use_this_seq::shows;
use crate::seqid::defline_set::{compare, match_keys, Sic};
use crate::seqid::model::{Dbtag, ObjectId};
use crate::seqid::{BlastDefline, ParsedSeqId};

/// The refusal of a form that the organism report does not write yet.
fn refused(what: &str) -> anyhow::Error {
    refused_in(ORGANISM_FORMAT, what)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:987-1000
/// The end of a query's report at a Seq-align whose subject id or scores do not read (`stop`):
/// the reads of the subject id (`GetSeq_id` of row 1) and of the scores (`GetAlnScores`) are
/// outside `x_InitTaxInfoMap`'s `try`, so NCBI's exception ends the run after the query's
/// `Query=` block (`archive::stop_error`). A null pointer, an `abort` and a read of memory the
/// input does not decide are refused before any byte.
fn report_stop(stop: Stop) -> Result<Stop> {
    match stop {
        Stop::Exception(_) | Stop::InvalidSelection { .. } | Stop::Unassigned { .. } => Ok(stop),
        other => Err(super::archive::stop_error(other)),
    }
}

/// LOSAT's reason where its report skips an HSP that NCBI's takes, by the HSP's subject.
const ONE_TAKEN_AS_TWO: &str = "Seq-aligns of one subject under ids that do not match, which \
     NCBI BLAST+ takes as two subjects";

/// LOSAT's reason where its report and NCBI's differ in the skip of an HSP of another subject.
const TWO_TAKEN_AS_ONE: &str = "Seq-aligns of two subjects whose ids match where the sequences \
     are not taken as one, or the other way";

// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:989-993
/// `check_skips` where the plan knows the HSP that NCBI's previous id is of (`PreviousTaxId`; no
/// database): `taken` holds, for each HSP that NCBI takes after one, that one's subject and its
/// own. The report's walk has the same previous HSP, so it differs only where it skips one of
/// these: an HSP that NCBI skips has the previous one's subject in the plan.
fn check_taken(taken: &[(usize, usize)], parsed: &[Option<Arc<ParsedSubject>>]) -> Result<()> {
    let parsed_of = |subject: usize| parsed.get(subject).and_then(Option::as_deref);
    for &(previous, subject) in taken {
        if previous == subject {
            return Err(refused(ONE_TAKEN_AS_TWO));
        }
        if let (Some(a), Some(b)) = (parsed_of(previous), parsed_of(subject)) {
            if joined_in_reports(a.alignment_id(), b.alignment_id()) {
                return Err(refused(TWO_TAKEN_AS_ONE));
            }
        }
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:989-993
/// The check that LOSAT's report skips the HSPs that NCBI's skips. NCBI's skips an HSP whose
/// Seq-align subject id matches that of the last HSP it took (`CSeq_id::Match`); LOSAT's one of
/// the subject of the last HSP it took, or of a subject whose Seq-align id matches it
/// (`tax_report::SubjectTable::same`: the subjects of one source, or
/// `db_subject::joined_in_reports` of the parsed subjects `parsed`). Of `pairs`, the distinct
/// Seq-align subject ids of one query with their subjects,
/// refused where the two can differ: two ids of one subject (an id with itself too) that do not
/// match, or ids of two subjects that match where the subjects do not join, or the other way.
fn check_skips(
    pairs: &[(&ParsedSeqId, usize)],
    parsed: &[Option<Arc<ParsedSubject>>],
) -> Result<()> {
    let mut by_subject: HashMap<usize, Vec<&ParsedSeqId>> = HashMap::new();
    for &(id, subject) in pairs {
        by_subject.entry(subject).or_default().push(id);
    }
    for ids in by_subject.values() {
        for (at, a) in ids.iter().enumerate() {
            if ids[at..].iter().any(|b| compare(a, b) != Sic::Yes) {
                return Err(refused(ONE_TAKEN_AS_TWO));
            }
        }
    }
    // Ids that match share a key (`match_keys`), as do the Seq-align ids of subjects that join.
    let parsed_of = |subject: usize| parsed.get(subject).and_then(Option::as_deref);
    let mut buckets: HashMap<u64, Vec<usize>> = HashMap::new();
    let mut keys = Vec::new();
    for (at, &(id, subject)) in pairs.iter().enumerate() {
        keys.clear();
        match_keys(id, &mut keys);
        if let Some(parsed) = parsed_of(subject) {
            match_keys(parsed.alignment_id(), &mut keys);
        }
        keys.sort_unstable();
        keys.dedup();
        for &key in &keys {
            buckets.entry(key).or_default().push(at);
        }
    }
    for members in buckets.values() {
        for (i, &a) in members.iter().enumerate() {
            for &b in &members[i + 1..] {
                let ((id_a, s_a), (id_b, s_b)) = (pairs[a], pairs[b]);
                if s_a == s_b {
                    continue;
                }
                let matched = compare(id_a, id_b) == Sic::Yes;
                let joined = matches!(
                    (parsed_of(s_a), parsed_of(s_b)),
                    (Some(x), Some(y)) if joined_in_reports(x.alignment_id(), y.alignment_id())
                );
                if matched != joined {
                    return Err(refused(TWO_TAKEN_AS_ONE));
                }
            }
        }
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:979-1034
/// The texts of the loads of the database subjects of `planned` (each query's HSPs) where the
/// prefetch is off, by query (`QueryWarnings::with_subject_reads`): NCBI's report loads a subject
/// where it first reads it (`GetBioseqHandle` in `x_InitTaxInfoMap`, after the query's
/// `Length=`), once per run, as its scope keeps the sequence; so each database subject is read in
/// the report of the query whose HSPs reach it first, in their order
/// (`common::database::subject_read_texts`, whose lookups look every row's taxid up).
fn read_texts_by_query(
    db: &crate::seqdb::SeqDb,
    taxdb: &TaxdbRun,
    planned: &[&[TaxHsp]],
    sources: &[SubjectSource],
    source_of: impl Fn(usize) -> usize,
) -> Result<Vec<QueryReads>> {
    let reads = planned
        .iter()
        .flat_map(|hsps| hsps.iter())
        .map(|hsp| source_of(hsp.subject));
    // The query whose report reads each source first, and the report's subject that reads it.
    let mut first_of: HashMap<usize, (usize, usize)> = HashMap::new();
    for (q, hsps) in planned.iter().enumerate() {
        for hsp in hsps.iter() {
            let source = source_of(hsp.subject);
            first_of.entry(source).or_insert((q, hsp.subject));
        }
    }
    let mut by_query: Vec<QueryReads> = vec![Vec::new(); planned.len()];
    for mut read in first_read_texts(db, taxdb, reads, sources, RowLookups::Every)? {
        let (q, subject) = first_of[&(read.subject as usize)];
        read.subject = u32::try_from(subject).unwrap_or(u32::MAX);
        by_query[q].push(read);
    }
    Ok(by_query)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:939-949
/// `subject` with the definition lines that the "use this seqid" list `list` of a Seq-align
/// keeps in the organism report, up to the one where NCBI throws at a string of the list
/// (`ParsedSubject::tax_deflines`).
fn listed_subject(subject: &ParsedSubject, list: &[Cow<'_, [u8]>]) -> Arc<ParsedSubject> {
    Arc::new(subject.under_hit_lists(list, &[]))
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:939-949
/// `use_this_seq::shows` of the one line, `gnl|BL_ORD_ID|<oid>`, of the database sequence `oid`
/// without parsed Seq-ids.
pub(super) fn list_shows_ordinal(oid: crate::seqdb::Oid, list: &[Cow<'_, [u8]>]) -> Option<bool> {
    let id = ParsedSeqId::General(Dbtag {
        db: b"BL_ORD_ID".to_vec(),
        tag: ObjectId::Str(oid.get().to_string().into_bytes()),
    });
    shows(
        list,
        &BlastDefline {
            ids: vec![id],
            ..BlastDefline::default()
        },
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1455-1467
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:873-902
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:452-467
/// The object's organism report (`-html`: `html`): the prefetch (`PrintProlog` writes nothing),
/// then each result set's `PrintOneResultSet`: the caption, `AcknowledgeBlastQuery` of the query
/// Bioseq and `CTaxFormat`'s report of its Seq-aligns (`PrepareBlastUngappedSeqalign` where the
/// search is ungapped; no `PruneSeqalign`: `-max_target_seqs` and `-num_alignments` change
/// nothing). Every refusal comes before the object's first byte.
pub(super) fn print_object(
    inputs: &ObjectInputs<'_>,
    html: bool,
    request: &Request,
    sets: &[Range<usize>],
    alignments: &[V<'_>],
    sink: &mut dyn ReportSink,
) -> Result<()> {
    let options = inputs.options;
    if !covered_program(options.program) {
        return Err(refused(UNCOVERED_PROGRAM));
    }
    let protein = !super::search_program::program_type(options.program).subject_nucleotide;
    let db = inputs.database.map(|(_, db)| db);

    // The queries' sequences: the request's Bioseqs, or what NCBI's scope gives for the locations
    // of a `seq-loc-list` (`object_queries`, the one lookup of every format).
    let subject_bioseqs = request.subject.bioseqs();
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:90-141
    // The taxonomy names: the run's one handle (`TaxdbRun`), over the files of its database (read
    // below, `tabular_names`), or for `-subject` sequences over the `taxdb.bti` on the search path
    // (`SubjectTaxdb`), which the report's lookups open. Which taxids it names decides which HSPs
    // NCBI's report skips, and so its lookups (`TaxSteps`, of `RowIds::TaxSubjects`, which a run
    // with a database does not replay).
    let subject_taxdb = match db {
        Some(_) => None,
        None => inputs
            .taxdb
            .request_report_taxdb(&TaxdbSetting::of(inputs.settings)),
    };
    let ungapped = !inputs.formatter.gapped;
    let steps = TaxSteps::new(subject_taxdb.clone(), ungapped);
    let prefetch_limit = crate::blastinput::app::prefetch_seqs_limit();
    let read = (prefetch_limit.as_ref().ok())
        .and_then(|limit| PrefetchRead::of(*limit, sets, alignments, None, inputs.formats()));
    let aligns = PrefetchAligns {
        sets,
        alignments,
        held: &[],
        locations: true,
        rows: RowIds::TaxSubjects(&steps),
        cut: inputs.hitlist,
        headers: None,
        kept: None,
        query_bioseqs: None,
        table: None,
        numbered: None,
    };
    let queries = object_queries(
        inputs,
        &request.queries,
        &subject_bioseqs,
        ORGANISM_FORMAT,
        Some((aligns, read.as_ref())),
    )?;
    if sets.len() > queries.len() {
        return Err(refused("a result set without its query Bioseq"));
    }
    let mut scope = ScopeBioseqs::of_object(inputs, &queries, &subject_bioseqs, sets, alignments);
    let mut subjects = Subjects::default();

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-690, 725-786
    // `BlastFormatter_PreFetchSequenceData` as the tabular driver reads it (`tabular`): a
    // `PRE_FETCH_SEQS_LIMIT` that is no integer ends the run here, before any byte (format 18 has
    // no prolog); `INT_MAX` prefetches as no value does (rows of18_prefetch_max*).
    prefetch_limit?;
    // The rows' lookups of the `-subject` Bioseqs read the object's scope.
    scope.replay_subjects(&aligns, read.as_ref(), None, ORGANISM_FORMAT)?;
    let prefetch = read
        .map(|read| prefetch_object(read, sets, alignments, &mut subjects, inputs, &scope, None))
        .transpose()?
        .unwrap_or_default();
    let prefetched = prefetch.loaded;
    // The texts of the loads of the database subjects at the prefetch.
    let load_texts = load_texts_of(inputs, &subjects.sources, LoadsAt::Prefetch)?;
    // The round of the first result set (`GetPsiNumberOfIterations`, `archive::psi_round`): a
    // `Web_StepNumber` that is no integer throws after the prefetch, before any byte.
    if let Err(error) = super::archive::psi_round(inputs.iteration, sets.len()) {
        sink.post(&load_texts);
        if prefetch.threw {
            sink.post(&prefetch_warning_of(None));
        }
        return Err(error);
    }

    // Each query's HSPs as `x_InitTaxInfoMap` reads them, up to a Seq-align whose subject id or
    // scores do not read (`report_stop`): the report ends in that query's, after the queries
    // before it.
    let mut planned: Vec<Vec<TaxHsp>> = Vec::with_capacity(sets.len());
    let mut pairs: Vec<Vec<(&ParsedSeqId, usize)>> = Vec::with_capacity(sets.len());
    // `check_taken`'s of every query.
    let mut taken: Vec<(usize, usize)> = Vec::new();
    // Per query, the Seq-aligns that do not read: the positions in its HSPs (`TaxReport::with_seen`'s
    // `unread`) and, in the same order, what NCBI's code stops on there.
    let mut unread: Vec<Vec<usize>> = Vec::with_capacity(sets.len());
    let mut stops: Vec<Vec<Stop>> = Vec::with_capacity(sets.len());
    // The HSPs whose Seq-aligns carry a "use this seqid" list (query and position), each with the
    // index in `lists` of its source and list: a report subject of its own (below).
    let mut listed: Vec<(usize, usize, usize)> = Vec::new();
    let mut lists: Vec<(usize, Vec<Cow<'_, [u8]>>)> = Vec::new();
    let mut list_of: HashMap<(usize, Vec<Cow<'_, [u8]>>), usize> = HashMap::new();
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1478-1486
    // Each query's sequence is the one that NCBI's scope gives for its result set's Seq-id
    // (`QueryLookups::block_query`, after the loads before it), as in the other formats: the
    // `Query=` block's title and whole length.
    let scope_inputs = ScopeInputs {
        format: ORGANISM_FORMAT,
        ..inputs.scope()
    };
    let mut lookups = QueryLookups::new();
    let mut blocks: Vec<usize> = Vec::with_capacity(sets.len());
    'queries: for (q, set) in sets.iter().enumerate() {
        let (block, found) = lookups.block_query_found(&scope, q, &scope_inputs, &mut subjects)?;
        blocks.push(block);
        // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2972-3006
        // A location of a local or SRA Seq-id that no place holds: NCBI's report reads the
        // null Bioseq handle that its scope gives (`CCoreException::eNullPtr`, a trace of the
        // run's addresses), as outfmt 7's header (`tabular::LOCAL_ELSEWHERE`).
        if !lookups.entry(&queries, block).found() {
            return Err(Refusal::Undecided(LOCAL_ELSEWHERE).into());
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2076-2112
        // The query's id in the results is the best of its Bioseq's (`FindBestChoice`), by
        // which `x_PrintTaxReport` finds the Bioseq of the `Query=` block in the scope (the
        // block's: the first query Bioseq that holds it, `block_query_found`, whose one lookup
        // tells whether the scope found it); a location's is its own Seq-id, whose sequence is
        // the block's. A best id that several query Bioseqs hold finds the first of them (item
        // L2Q of line RG-F3, rows `l2q_sev_18`, `l2q_lc1_18`): only a query Bioseq without a
        // best id, or whose best id that lookup does not resolve, is refused.
        if !found {
            return Err(refused(
                "a query Bioseq whose best id resolves to no query Bioseq of the request, or \
                 that has none",
            ));
        }
        let mut hsps: Vec<TaxHsp> = Vec::new();
        let mut distinct: BTreeSet<(&ParsedSeqId, usize)> = BTreeSet::new();
        let mut query_unread: Vec<usize> = Vec::new();
        let mut query_stops: Vec<Stop> = Vec::new();
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:989-997, 1030
        // NCBI's previous id (`previousId`) and its subject ([`PreviousTaxId`], the one rule
        // that the scope's replay reads too): an id that matches it is skipped before its
        // lookup, and the HSP is that subject's, which the report's walk skips (cells `Ob2_t`,
        // `Ob5_t` of WKFL3-16h, NCBI BLAST+ 2.17.0 rc 0).
        let mut previous = PreviousTaxId::new(&steps);
        for align in read_set(&alignments[set.clone()], ungapped && !set.is_empty()) {
            if align.variant() == "disc" {
                return Err(refused("discontinuous Seq-aligns"));
            }
            let id = match align.seq_id(1) {
                Ok(id) => id,
                Err(stop) => {
                    // `GetSeq_id` throws before the report's skip of a matching id.
                    query_unread.push(hsps.len());
                    query_stops.push(stop);
                    planned.push(hsps);
                    unread.push(query_unread);
                    stops.push(query_stops);
                    pairs.push(distinct.into_iter().collect());
                    break 'queries;
                }
            };
            let skipped = previous.skipped(id);
            let subject = match skipped {
                Some(subject) => subject,
                None => {
                    let subject = subjects.index_of(inputs, &scope, id)?;
                    // The report reads the subject's Bioseq (a skipped HSP's subject is the
                    // previous id's, which its own HSP read).
                    inputs.loaders.note_subject_read(
                        &subjects.sources[subject],
                        SubjectRead::Extracts(&scope),
                    );
                    subject
                }
            };
            // Noted before the scores are read: NCBI takes an HSP whose scores do not read too, and
            // throws there, where the walk could skip it.
            if skipped.is_none() {
                taken.extend(previous.held().map(|before| (before, subject)));
            }
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:989-995
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:1030-1034
            // NCBI skips an HSP whose id matches the previous id before it reads its scores
            // (`GetAlnScores`, outside the `try`), and sets that id only where the HSP's `try`
            // ends without an exception: where every lookup of its taxids found names. Which
            // HSP is the previous one follows from the lookups, which the report's walk makes
            // (`TaxReport::with_seen`): an HSP whose scores do not read goes into the walk when
            // an HSP before it has its id (one that the walk may skip), else it throws where
            // it stands.
            // The scores are read by the `GetAlnScores` that keeps the strings of the `ext`'s list:
            // each definition line converts them, inside the `try` (`listed_subject`).
            let scores = match align.display_scores() {
                Ok(scores) => scores,
                Err(ReadStop::Stop(stop)) => {
                    let may_skip = distinct
                        .iter()
                        .any(|&(before, at)| at == subject || compare(before, id) == Sic::Yes);
                    distinct.insert((id, subject));
                    query_stops.push(stop);
                    if may_skip {
                        query_unread.push(hsps.len());
                        hsps.push(TaxHsp {
                            subject,
                            evalue: 0.0,
                            bit_score: 0.0,
                        });
                        continue;
                    }
                    query_unread.push(hsps.len());
                    planned.push(hsps);
                    unread.push(query_unread);
                    stops.push(query_stops);
                    pairs.push(distinct.into_iter().collect());
                    break 'queries;
                }
                Err(ReadStop::Unsupported(what)) => return Err(refused(what)),
            };
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:996-1034
            // The one rule of the scope's replay too: whether this HSP's step ends.
            let source = &subjects.sources[subject];
            let found = match *source {
                SubjectSource::Bioseq(at) => Some(scope.subjects[at]),
                SubjectSource::Query(at) => scope.queries[at].bioseq(),
                SubjectSource::Database { .. } | SubjectSource::NoBioseq(_) => None,
            };
            if skipped.is_none() {
                let found = found.map(|bioseq| Some((bioseq, scope.deflines_field(source))));
                previous.step_ended(id, subject, found, &align);
            }
            distinct.insert((id, subject));
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:939-949,989-993
            // The read of the scores says whether there can be a list (`AlnScores::listed`).
            let list = if scores.listed.may() {
                align
                    .use_this_seq(ListReads::Scores)
                    .map_err(|stop| match stop {
                        ReadStop::Unsupported(what) => refused(what),
                        ReadStop::Stop(stop) => super::archive::stop_error(stop),
                    })?
            } else {
                Vec::new()
            };
            if !list.is_empty() {
                let next = lists.len();
                let at = *list_of
                    .entry((subject, list))
                    .or_insert_with_key(|(_, list)| {
                        lists.push((subject, list.clone()));
                        next
                    });
                listed.push((planned.len(), hsps.len(), at));
            }
            hsps.push(TaxHsp {
                subject,
                evalue: scores.evalue,
                bit_score: scores.bit_score,
            });
        }
        planned.push(hsps);
        unread.push(query_unread);
        stops.push(query_stops);
        pairs.push(distinct.into_iter().collect());
    }

    // The subjects as the report shows them, checked as the search programs check the subjects
    // that their organism reports show. The rows read no Bioseq's own taxid (a taxid comes from a
    // Blast-def-line alone, taxFormat.cpp:959-964).
    let records = BioseqRecords::of(
        &subjects.sources,
        &scope,
        inputs.believe,
        db.is_some(),
        false,
        inputs.formats(),
        TitlesRead::Every,
    )?;
    let mut parsed: Vec<Option<Arc<ParsedSubject>>> = Vec::with_capacity(subjects.sources.len());
    for (at, source) in subjects.sources.iter().enumerate() {
        match source {
            SubjectSource::Database {
                ordinal, header, ..
            } => {
                let db = db.expect("a database subject");
                let (replaced_bytes, subject) = match header {
                    ReportedHeader::Stored(stored) => (stored.replaced_bytes, None),
                    ReportedHeader::Parsed(subject) => {
                        (subject.replaced_title_bytes(), Some(Arc::clone(subject)))
                    }
                };
                check_reported_title(db, *ordinal, replaced_bytes, TitleReads::Reports, PROGRAM)?;
                parsed.push(subject);
            }
            // No Bioseq: the report leaves its HSPs out (`ParsedSubject::scope_finds_none`).
            SubjectSource::NoBioseq(subject) => parsed.push(Some(Arc::clone(subject))),
            SubjectSource::Bioseq(_) | SubjectSource::Query(_) => {
                if records.protein[at] != protein {
                    return Err(refused(
                        "a subject Bioseq of another residue type than the program's subjects",
                    ));
                }
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:979-1035
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:989-993
                // A Bioseq's own definition lines (`ExtractBlastDefline`) are listed as a
                // database sequence's, by their taxids (`TaxPlain::Bioseq`'s lines, `plain`); a
                // line whose title is unset or empty takes the Bioseq's generated title
                // (`GenerateDefline`, taxFormat.cpp:967-971), made by `BioseqRecords::of`, which
                // refuses a title that LOSAT does not make. The skip of an HSP compares the
                // Seq-align ids, which name the Bioseq whatever ids its lines hold: its parsed
                // subject is its own record, as that of a Bioseq without lines (two Bioseqs with
                // the same lines are two subjects).
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:926,1033-1035
                // The report drops a Bioseq without a Blast-def-line (taxid 0) whatever its
                // title, which decides only whether NCBI crashes, for a protein
                // (`TaxDefline::of_record`): a title that LOSAT does not make is refused there.
                if protein && records.request_deflines(at).is_none() {
                    if let Some(what) = records.title_refusal(at) {
                        return Err(refused(&format!("a subject Bioseq {what}")));
                    }
                }
                parsed.push(records.parsed[at].clone());
            }
        }
    }
    // A line without a Seq-id is read again by the subject alone (`tax_report::read_again`).
    let lineless = |at| {
        (records.request_deflines(at)).is_some_and(|lines| lines.tax_walk_meets_lineless_line())
    };
    if db.is_none() && !(0..parsed.len()).any(lineless) {
        check_taken(&taken, &parsed)?;
    } else {
        for query in &pairs {
            check_skips(query, &parsed)?;
        }
    }
    // The subjects of the HSPs with a list follow the sources' own (`listed_subject`): NCBI reads
    // the list of each Seq-align that starts a run, so one source may show other lines in
    // another query. The database's own positive list is not the report's.
    let sources = subjects.sources.len();
    for subject in parsed.iter_mut().flatten() {
        ParsedSubject::drop_positive_list(subject);
    }
    let mut listed_lines: Vec<Option<Arc<ParsedSubject>>> = Vec::with_capacity(lists.len());
    for (source, list) in &lists {
        let own = parsed[*source].clone();
        let (subject, lines) = match &subjects.sources[*source] {
            SubjectSource::Database { .. } => (own.map(|own| listed_subject(&own, list)), None),
            SubjectSource::Bioseq(_) | SubjectSource::Query(_) => (
                own,
                records
                    .request_deflines(*source)
                    .map(|lines| listed_subject(lines, list)),
            ),
            SubjectSource::NoBioseq(_) => (own, None),
        };
        parsed.push(subject);
        listed_lines.push(lines);
    }
    for (query, hsp, at) in listed {
        planned[query][hsp].subject = sources + at;
    }
    let source_of = |subject: usize| match subject.checked_sub(sources) {
        Some(at) => lists[at].0,
        None => subject,
    };
    let spec = TabularSpec {
        kind: TabularKind::TaxReport,
        fields: Vec::new(),
        delimiter: Vec::new(),
    };
    let names: Option<TabularNames> = match db {
        Some(db) => tabular_names(db, inputs.taxdb, &spec, std::iter::empty(), PROGRAM)?,
        None => subject_taxdb.map(|taxdb| taxdb.report_names(None)),
    };
    let empty_source = SourceTaxname::default();
    // The titles of a nucleotide Bioseq whose titles LOSAT does not make (above): the report
    // drops it whatever they are.
    let untitled = crate::report::defline::BioseqTitles::new(
        Ok(crate::report::defline::Defline {
            text: Vec::new(),
            reads_past_end: false,
        }),
        Ok(crate::report::defline::Defline {
            text: Vec::new(),
            reads_past_end: false,
        }),
    );
    let plain = |subject: usize| {
        let s = source_of(subject);
        let lines = match subject.checked_sub(sources) {
            Some(at) => listed_lines[at].as_ref(),
            None => records.request_deflines(s),
        };
        match &subjects.sources[s] {
            SubjectSource::Database {
                ordinal, header, ..
            } => {
                let oid = db.expect("a database subject").oid(*ordinal);
                let shown = match subject.checked_sub(sources) {
                    Some(at) => list_shows_ordinal(oid, &lists[at].1),
                    None => Some(true),
                };
                match header {
                    ReportedHeader::Stored(stored) if shown != Some(true) => {
                        TaxPlain::StoredUnlisted {
                            oid,
                            taxid: stored.taxid,
                            throws: shown.is_none(),
                        }
                    }
                    ReportedHeader::Stored(stored) => TaxPlain::Stored {
                        oid,
                        title: &stored.title,
                        source: &stored.source,
                        taxid: stored.taxid,
                    },
                    ReportedHeader::Parsed(_) => TaxPlain::Stored {
                        oid,
                        title: &[],
                        source: &empty_source,
                        taxid: 0,
                    },
                }
            }
            SubjectSource::Bioseq(_) | SubjectSource::Query(_) => TaxPlain::Bioseq {
                local_id: records.records[s].local_id.as_bytes(),
                title: &records.records[s].title,
                titles: records.titles_of(s).unwrap_or(&untitled),
                lines: lines.map(Arc::as_ref),
            },
            // No Bioseq to title: its parsed subject (above) gives its lines and its name.
            SubjectSource::NoBioseq(_) => TaxPlain::Record {
                local_id: records.records[s].local_id.as_bytes(),
                title: &records.records[s].title,
            },
        }
    };
    let tax_queries: Vec<TaxQuery<'_>> = planned
        .into_iter()
        .enumerate()
        .map(|(q, hsps)| {
            let block = lookups.entry(&queries, blocks[q]);
            TaxQuery {
                title: &block.title,
                length: usize::try_from(block.length).unwrap_or(0),
                hsps: Some(hsps),
            }
        })
        .collect();
    let report = report_batch(
        &tax_queries,
        &parsed,
        plain,
        protein,
        None,
        names.as_ref(),
        PROGRAM,
        None,
        html,
        None,
        &unread,
        Some(&source_of),
    )?;
    let stop = report.stop();
    if let Some(TaxReportStop { query, at }) = stop {
        // A stop that NCBI's code does not decide (`report_stop`) is refused before any byte, as
        // are the posts of `./.ncbirc`'s registry (`x_InitTaxFormat`, whose posts come before the
        // throw): written where neither posts anything.
        report_stop(stops[query][at].clone())?;
        let registry_posts = match crate::report::formatter_registry::read_cwd_ncbirc() {
            Ok(Some(read)) => {
                !crate::report::formatter_registry::registry_posts(&read, None).is_empty()
            }
            Ok(None) | Err(_) => false,
        };
        if registry_posts {
            return Err(refused(
                "a Seq-align whose subject id or scores do not read, after the texts that NCBI \
                 BLAST+'s report of its query posts",
            ));
        }
    }
    // Where the prefetch is off (`PRE_FETCH_SEQS_LIMIT`, or Seq-aligns that NCBI BLAST+'s
    // prefetch cannot read), the report loads the subjects at its reads, up to the Seq-align
    // where its run ends.
    let subject_reads = match db {
        Some(db) if !prefetched => {
            let reached: Vec<&[TaxHsp]> = tax_queries
                .iter()
                .enumerate()
                .map(|(q, query)| {
                    let hsps = query.hsps.as_deref().unwrap_or_default();
                    match stop {
                        Some(stop) if q == stop.query => {
                            &hsps[..unread[q][stop.at].min(hsps.len())]
                        }
                        Some(stop) if q > stop.query => &[][..],
                        _ => hsps,
                    }
                })
                .collect();
            read_texts_by_query(db, inputs.taxdb, &reached, &subjects.sources, source_of)?
        }
        _ => Vec::new(),
    };

    // The prefetch's warning and the texts of its loads, then each query's report.
    let cell = SinkCell::new(sink);
    cell.post(&load_texts);
    if prefetch.threw {
        cell.post(&prefetch_warning_of(None));
    }
    let mut posts = PostOut(&cell);
    let mut warnings =
        QueryWarnings::of_posts(&[], None, &mut posts).with_subject_reads(&subject_reads);
    let mut out = NcbiOstream::formatter(StreamOut(&cell));
    let written = write_report(&mut out, Some(&mut warnings), &tax_queries, &report);
    let Err(error) = written else {
        return Ok(());
    };
    let error = match error.downcast::<io::Error>() {
        Ok(error) => return Err(cell.error_of(error)),
        Err(error) => error,
    };
    match error.downcast_ref::<TaxReportStop>() {
        // The report of the query ends at the Seq-align that does not read, after its reads and
        // lookups, where NCBI's exception ends the run.
        Some(&TaxReportStop { query, at }) => {
            StreamOut(&cell)
                .flush()
                .map_err(|error| cell.error_of(error))?;
            Err(super::archive::stop_error(stops[query][at].clone()))
        }
        None => Err(error),
    }
}

#[cfg(test)]
#[path = "organism_tests.rs"]
mod organism_tests;
