//! The SAM report (`-outfmt 17`) of one archive object: NCBI's `CBlast_SAM_Formatter` that
//! `CBlastFormat` makes for the object, each query's Seq-aligns as the archive holds them
//! (`PrintOneResultSet`), the document at the object's end (`PrintEpilog`). The records are
//! `report::sam`'s, as the search writes them.

use std::collections::BTreeMap;
use std::ops::Range;

use anyhow::Result;
use rustc_hash::FxHashMap;

use super::refusals::{Refusal, SAM_FORMAT};
use super::tabular::{
    load_texts_of, object_queries, prefetch_object, read_bioseq, refused_in, BioseqKey, LetterEnd,
    LoadsAt, ObjectInputs, PrefetchAligns, PrefetchRead, QueryLookups, ReportSink, RowIds,
    ScopeBioseqs, ScopeInputs, SubjectRead, SubjectSource, Subjects, LOCAL_ELSEWHERE,
};
use super::PROGRAM;
use crate::algorithm::common::database::{database_error, prefetch_warning_of, ReportedHeader};
use crate::core::subject_pos::{SubjectLengths, SubjectPos};
use crate::ncbi_exception::NcbiException;
use crate::report::archive::read::request::{Bioseq, Request};
use crate::report::archive::read::Stop;
use crate::report::db_subject::{forced_accession, is_acc_ver};
use crate::report::record::{QueryRecord, SubjectRecord, NO_USE_THIS_SEQID};
use crate::report::sam::{
    in_start_order, EmptyHandle, MasterStart, SamAlign, SamDocument, SamId, SamKey, SamLetters,
    SamRow, SamScores, SamSequence, SamSpec,
};
use crate::report::seqid::SeqId;
use crate::report::serial::asn_types::view::V;
use crate::report::serial::seqalign::Segments;
use crate::report::serial::seqalign_read::{read_set, PairDenseg, ReadAlign, ReadStop};
use crate::seqdb::{NucleotideAmbiguity, RebuildDna, SeqDb};
use crate::seqid::ParsedSeqId;

/// The refusal of a form that the SAM format does not write yet.
fn refused(what: &str) -> anyhow::Error {
    refused_in(SAM_FORMAT, what)
}

/// A stop of a Seq-align's read as the run's error: where NCBI's code reads undecided memory, the
/// archive's refusal (`archive::stop_error`); else LOSAT's refusal: a Seq-align whose ids or
/// segments NCBI's SAM formatter does not read (a Dense-seg without its subject id: NCBI BLAST+
/// 2.17.0 writes the records before it, then a null-pointer report from its CIGAR formatter with
/// a stack trace of memory addresses, exit status 255; probes zz_ids_a2/a4 of agent 5B-F4).
fn read_stop(stop: ReadStop) -> anyhow::Error {
    match stop {
        ReadStop::Stop(
            stop @ (Stop::Undefined(_) | Stop::NullPointer(_) | Stop::Abort(_) | Stop::NullElement),
        ) => super::archive::stop_error(stop),
        ReadStop::Stop(_) => {
            refused("a Seq-align on which NCBI BLAST+'s SAM formatter throws an exception")
        }
        ReadStop::Unsupported(what) => refused(what),
    }
}

/// The exception that the scope's `GetBioseqHandle` of a subject throws
/// (`SubjectSource::load_throws`), which ends the object at the subject's first record in the
/// formatter's order (`ArchiveLetters::handle_throws`, `SamDocument::query_aligns`).
#[derive(Debug)]
struct HandleThrows(NcbiException);

impl std::fmt::Display for HandleThrows {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("the lookup of a subject's Seq-id in the database throws")
    }
}

impl std::error::Error for HandleThrows {}

impl HandleThrows {
    // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:131-142, 179-211
    // NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:554-611
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:506-529
    /// The post and the end of the run at the subject's record: `AdjustSeqIdType` asks the
    /// subject's accession first (`sequence::GetId`, which catches the exception and posts it),
    /// then `AddRow` asks its Bioseq handle, whose exception leaves the formatter
    /// (`archive::stop_error`: a serial exception ends the run as an invalid archive). NCBI
    /// BLAST+ 2.17.0, rows pigs_* of `cases.d/pig-bf-throws.tsv`.
    fn end(self) -> (Vec<u8>, anyhow::Error) {
        let post = crate::ncbi_exception::error_post_line(
            None,
            None,
            &[
                b"sequence::GetId(): exception: ".as_slice(),
                &self.0.ncbi_what(),
            ]
            .concat(),
        );
        (post, super::archive::stop_error(Stop::Exception(self.0)))
    }
}

/// One Seq-align of a query as the SAM formatter reads it: its subject's slot (`Slots`), its
/// Dense-seg, the scores of its tags and the e-value that the sort reads.
struct ReadRecord {
    slot: usize,
    dense_seg: PairDenseg,
    scores: SamScores,
    sort_evalue: Option<f64>,
}

/// The subjects' names of the object: one slot per distinct Seq-align subject id, or per distinct
/// name where the object's scope gives the names (`ScopeBioseqs::sam_names`), its name
/// (`forced_accession` of the id and its Bioseq's ids, owned), its subject index and its length
/// (`subject_reference_length`).
#[derive(Default)]
struct Slots<'a> {
    of_id: BTreeMap<&'a ParsedSeqId, usize>,
    names: Vec<ParsedSeqId>,
    sources: Vec<usize>,
    lengths: SubjectLengths,
    /// By subject index, its first slot.
    first_of_source: Vec<Option<usize>>,
}

/// The e-value that the default mode's sort reads of the Seq-align `align` (`GetAlnScores` of
/// `SortHspByMasterStartAscending`, which reads the scores of two records of the same start only;
/// `MasterStart`), `None` where it does not read.
fn sort_evalue(align: &ReadAlign<'_>) -> Option<f64> {
    align.sam_aln_scores().ok().map(|scores| scores.evalue)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/sam.cpp:54-65
// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:179-187, 208-210
/// One query's Seq-aligns `set` in the order of the records of NCBI's SAM report, which its
/// formatter makes one by one (`AddRow` looks the reference's name up, then the target's;
/// `RowIds::RefTarget`, whose lookups the object's scope replays in this order), each with its
/// place in the set: in the default
/// mode the order of its sort before the first record (`MasterStart::order`, the order in which
/// `SamDocument::query_aligns` writes them), with `SR` (`subject_reference`) the archive's.
/// `None` where that sort throws, or a Seq-align's Dense-seg does not read: the report ends in the
/// query before its first lookup (`print_object` refuses or ends there). Line RG-F3 item WKF-L3,
/// review 7 L-1: cell `Ss_17p0` (NCBI BLAST+ 2.17.0 rc 0, twice).
pub(super) fn record_order<'a>(
    set: &[V<'a>],
    subject_reference: bool,
) -> Option<Vec<(usize, ReadAlign<'a>)>> {
    let aligns = read_set(set, false);
    if subject_reference {
        return Some(aligns.into_iter().enumerate().collect());
    }
    let mut segments = Segments::default();
    let records = (aligns.iter())
        .map(|align| {
            let dense_seg = align.pair_dense_seg().ok()?;
            Some(MasterStart::of_archive(
                &dense_seg,
                sort_evalue(align),
                &mut segments,
            ))
        })
        .collect::<Option<Vec<_>>>()?;
    let order = MasterStart::order(&records)?;
    Some(order.into_iter().map(|at| (at, aligns[at])).collect())
}

/// Whether the scope `scope` of the object names the records of the result set `all`, whose first
/// Seq-align is the object's `first` ([`ScopeBioseqs::sam_names`]), and whether each Seq-id surely
/// is its own name, which needs none of the scope's lookups ([`ScopeBioseqs::sam_named_alike`]).
/// `subjects` keeps its answers between the sets of the object.
fn set_names<'a>(
    scope: &ScopeBioseqs<'_, '_>,
    all: &[ReadAlign<'a>],
    first: usize,
    subjects: &mut FxHashMap<&'a ParsedSeqId, bool>,
) -> (bool, bool) {
    let own_names = scope.sam_named_alike(all, subjects);
    let named = own_names || scope.sam_names(first).is_some();
    if named {
        // NCBI's formatter makes the handles of the Seq-aligns' own ids too.
        let ids = |row| all.iter().filter_map(move |align| align.seq_id(row).ok());
        scope.note_handles(ids(0).chain(ids(1)));
    }
    debug_assert!(
        !own_names
            || (all.iter().enumerate()).all(|(at, align)| {
                (scope.sam_names(first + at))
                    .is_none_or(|names| [0, 1].map(|row| align.seq_id(row).ok()) == names)
            })
    );
    (named, own_names)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:750-755, 2460-2466
// NCBI reference (598d8ae6): c++/src/algo/blast/format/sam.cpp:54-104
// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:178-279, 440-452
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-690, 716-786
/// The SAM report of one archive object (`blast_formatter -outfmt 17`): one document of the
/// object (`@HD`, the `@SQ` lines, `@PG` with the command line `command_line` where the run is
/// the command line's), each query whose result set has alignments (`HasAlignments`; no
/// `PruneSeqalign`, no per-query error or warning line) through `SamDocument::query_aligns`, its
/// Seq-aligns in the archive's order (a Dense-diag Seq-align's Dense-diags joined into one
/// record, `CreateDensegFromDendiag`), written at the object's end. The prefetch is the tabular
/// formats' (`BlastFormatter_PreFetchSequenceData`: SAM is a prefetch format). Every refusal
/// comes before the object's first byte.
pub(super) fn print_object(
    inputs: &ObjectInputs<'_>,
    request: &Request,
    sets: &[Range<usize>],
    alignments: &[V<'_>],
    command_line: Option<Vec<u8>>,
    sink: &mut dyn ReportSink,
) -> Result<()> {
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:430, 455
    // The prefetch, after `PrintProlog` (which writes nothing for SAM), converts
    // `PRE_FETCH_SEQS_LIMIT` first: a value that is no integer ends the run there.
    let prefetch_limit = crate::blastinput::app::prefetch_seqs_limit()?;

    // The queries' sequences: the request's Bioseqs, or what NCBI's scope gives for the locations
    // of a `seq-loc-list` (`object_queries`, the one lookup of every format).
    let subject_bioseqs = request.subject.bioseqs();
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:750-755
    // NCBI's SAM report looks no result set's query up: its formatter looks each Seq-align's
    // reference and target ids up (review 6 M-s of line RG-F3 item WKF-L3, cell `Sx2`).
    let read = PrefetchRead::of(prefetch_limit, sets, alignments, None, inputs.formats());
    let aligns = PrefetchAligns {
        sets,
        alignments,
        held: &[],
        locations: false,
        rows: RowIds::RefTarget {
            subject_reference: SamSpec::parse(&inputs.choice.spec).subject_as_reference,
        },
        cut: u32::MAX,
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
        SAM_FORMAT,
        Some((aligns, read.as_ref())),
    )?;
    if sets.len() > queries.len() {
        return Err(refused("a result set without its query Bioseq"));
    }
    let mut scope = ScopeBioseqs::of_object(inputs, &queries, &subject_bioseqs, sets, alignments);
    // The rows' lookups of the `-subject` Bioseqs read the object's scope.
    scope.replay_subjects(&aligns, read.as_ref(), None, SAM_FORMAT)?;
    let mut subjects = Subjects::default();

    // `BlastFormatter_PreFetchSequenceData` as the tabular driver reads it (`tabular`).
    let prefetch = read
        .map(|read| prefetch_object(read, sets, alignments, &mut subjects, inputs, &scope, None))
        .transpose()?
        .unwrap_or_default();
    let prefetched_subjects = subjects.sources.len();

    let spec = SamSpec::parse(&inputs.choice.spec);
    let mut document =
        SamDocument::new(spec, crate::wording::LOSAT_VERSION, command_line).of_application(PROGRAM);
    let db = inputs.database.map(|(_, db)| db);
    let mut slots = Slots::default();
    let mut store = LetterStore::default();
    let mut records: Vec<ReadRecord> = Vec::new();
    // By slot, its index among the current query's subjects (`u32::MAX`: none).
    let mut local_of: Vec<usize> = Vec::new();
    let mut local_slots: Vec<usize> = Vec::new();
    // The error of NCBI's formatter in a query (its exception), after the queries before it.
    let mut ended: Option<anyhow::Error> = None;
    // The post of that exception where a subject's Bioseq handle throws it (`HandleThrows`).
    let mut handle_post: Option<Vec<u8>> = None;
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1478-1486
    // Each query's sequence is the one that NCBI's scope gives for its result set's Seq-id
    // (`QueryLookups::block_query`, after the loads before it), as in the other formats.
    let scope_inputs = ScopeInputs {
        format: SAM_FORMAT,
        ..inputs.scope()
    };
    let mut lookups = QueryLookups::new();
    let mut subject_names = FxHashMap::default();
    for (q, set) in sets.iter().enumerate() {
        let first = set.start;
        let set = &alignments[set.clone()];
        if set.is_empty() {
            continue;
        }
        subjects.begin_query();
        // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2972-3006
        // A location of a local or SRA Seq-id that no place holds: NCBI's formatter reads the
        // null Bioseq handle that its scope gives (`CCoreException::eNullPtr`, a trace of the
        // run's addresses), as outfmt 7's header (`tabular::LOCAL_ELSEWHERE`).
        let block = lookups.block_query(&scope, q, &scope_inputs, &mut subjects)?;
        if !lookups.entry(&queries, block).found() {
            return Err(Refusal::Undecided(LOCAL_ELSEWHERE).into());
        }
        records.clear();
        let all = read_set(set, false);
        // `CBlast_SAM_Formatter::Print` converts every Seq-align where the first one is a
        // Dense-diag Seq-align.
        let dendiag = all[0].variant() == "dendiag";
        let (scope_names, own_names) = set_names(&scope, &all, first, &mut subject_names);
        let mut query_id: Option<(&ParsedSeqId, usize)> = None;
        for (at, align) in all.iter().enumerate() {
            match align.variant() {
                "dendiag" if dendiag => {}
                "denseg" if !dendiag => {}
                "std" | "disc" => {
                    return Err(refused(
                        "Std-seg or discontinuous Seq-aligns (those of a translated search)",
                    ))
                }
                _ => {
                    return Err(refused(
                        "a result set of Dense-diag and other Seq-aligns, which NCBI BLAST+'s \
                         SAM formatter converts as Dense-diags",
                    ))
                }
            }
            let id = align.seq_id(0).map_err(|stop| read_stop(stop.into()))?;
            let subject_id = align.seq_id(1).map_err(|stop| read_stop(stop.into()))?;
            let names = || scope.sam_names(first + at);
            let [id, subject_id] = match (!own_names).then(names).flatten() {
                Some([Some(name), Some(subject_name)]) => [name, subject_name],
                Some(_) => return Err(refused(NAMED_OTHERWISE)),
                None => [id, subject_id],
            };
            match query_id {
                None => {
                    // The sequence that NCBI's scope gives for the Seq-aligns' query id: a
                    // location's block's (the split of the results); for a query Bioseq's result
                    // also an earlier query Bioseq that holds the id (archive `l5_l2_na` of line
                    // RG-F3 item L2Q: `@SQ` and the records are that one's).
                    let row =
                        scope.row_query(id, None, &mut lookups, &scope_inputs, &mut subjects)?;
                    let block_sequence = lookups
                        .entry(&queries, row)
                        .is_sequence_of(lookups.entry(&queries, block));
                    if !scope_names && inputs.seq_loc_list && !block_sequence {
                        return Err(refused(
                            "a query id that names another query Bioseq of the request, or \
                             none, or several",
                        ));
                    }
                    query_id = Some((id, if block_sequence { block } else { row }));
                }
                Some((first, _)) if first != id => {
                    return Err(refused(if scope_names {
                        NAMED_OTHERWISE
                    } else {
                        "Seq-aligns of one query under different query ids, which NCBI \
                         BLAST+'s SAM formatter lists once in @SQ"
                    }))
                }
                Some(_) => {}
            }
            let source = subjects.index_of(inputs, &scope, subject_id)?;
            // `@SQ` and the record read the subject's Bioseq.
            inputs
                .loaders
                .note_subject_read(&subjects.sources[source], SubjectRead::Loads);
            let slot = match slots.of_id.get(subject_id) {
                Some(&slot) => slot,
                None => {
                    let named = if scope_names {
                        (subject_id.clone(), source)
                    } else {
                        let name = bioseq_name((subject_id, source), &subjects, &scope);
                        let of_request = BioseqKey::of_subject(&subjects.sources[source]).is_some();
                        // The formatter looks the name up for the length and the letters.
                        let source = if of_request && name != *subject_id {
                            subjects.index_of(inputs, &scope, &name)?
                        } else {
                            source
                        };
                        (name, source)
                    };
                    slots.add(subject_id, named, &subjects, spec)?
                }
            };
            records.push(ReadRecord {
                slot,
                dense_seg: align.pair_dense_seg().map_err(read_stop)?,
                scores: align.sam_tags().map_err(read_stop)?,
                sort_evalue: sort_evalue(align),
            });
        }
        let (query_id, row) = query_id.expect("a result set with alignments");
        // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:132-142, 181-185, 208-226
        // NCBI reference (598d8ae6): c++/src/objtools/format/cigar_formatter.cpp:166-168
        // The scope's names are the reference's (`query_id`). Without them
        // the reference is named by `CScope::GetAccVer` of the Seq-aligns' query id: an accession
        // with a version is itself, the row's sequence (`row`); another id names the sequence whose
        // accession the scope gives for it (`ScopeBioseqs::accver_query`). That accession's
        // handle is the query row's one sequence: `@SQ` gives its whole length
        // (`GetBioseqLength`, also of a location), the records its letters and hard clips.
        let named = if scope_names || is_acc_ver(query_id) {
            row
        } else {
            scope.accver_query(query_id, &mut lookups, &scope_inputs, &mut subjects)?
        };
        let name = if scope_names {
            query_id.clone()
        } else {
            forced_accession(query_id, lookups.entry(&queries, named).scope_ids()).clone()
        };
        // The records read the Bioseq that the scope gives for the name (`Slots::add`).
        let named = if db.is_some() || name == *query_id {
            named
        } else {
            scope.row_query(&name, None, &mut lookups, &scope_inputs, &mut subjects)?
        };
        let entry = lookups.entry(&queries, named);
        let length = query_reference_length(entry.length)?;
        let query = SamSequence {
            record: SamId::Query(QueryRecord {
                id: SeqId::Db(&name),
                // The search's range, which only the search's Dense-segs read (the archive's
                // are made; the records take `SamSequence::length`): a length past the `i32`
                // range keeps `i32::MAX`, never a negative value.
                searched_length: i32::try_from(length).unwrap_or(i32::MAX),
                offset: 0,
            }),
            key: SamKey::Own(named as u64),
            index: named,
            length: SubjectPos::from(length),
        };
        local_of.resize(slots.names.len(), usize::MAX);
        local_slots.clear();
        for record in &records {
            if local_of[record.slot] == usize::MAX {
                local_of[record.slot] = local_slots.len();
                local_slots.push(record.slot);
            }
        }
        let local: Vec<SamSequence<'_>> = local_slots
            .iter()
            .map(|&slot| slots.reference(slot, &subjects.sources))
            .collect();
        let aligns: Vec<SamAlign<'_>> = records
            .iter()
            .map(|record| SamAlign {
                subject: local_of[record.slot],
                dense_seg: &record.dense_seg,
                scores: record.scores,
                sort_evalue: record.sort_evalue,
            })
            .collect();
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/sam.cpp:54-65
        // The default mode sorts the Seq-aligns before it reads a subject; the lookups above are
        // in the archive's order.
        if !spec.subject_as_reference {
            let read = records.iter().map(|record| slots.sources[record.slot]);
            let refusal = subjects.refuse_registered_later(read, true, SAM_FORMAT);
            if refusal.is_err() && !in_start_order(&aligns) {
                return refusal;
            }
        }
        let mut letters = ArchiveLetters {
            scope: &scope,
            lookups: &lookups,
            sources: &subjects.sources,
            db,
            store: &mut store,
        };
        let added = document.query_aligns(&query, &local, &aligns, &mut letters);
        for &slot in &local_slots {
            local_of[slot] = usize::MAX;
        }
        match added {
            Ok(true) => {}
            // NCBI's sort comparator throws on a Seq-align without scores: the object ends with
            // the archive's error after the records of the queries before (NCBI BLAST+ 2.17.0,
            // probes zz_dup_e1 and zz_two_q2 of review R-5B-1).
            Ok(false) => {
                ended = Some(super::archive::invalid_archive());
                break;
            }
            Err(error) if error.downcast_ref::<Refusal>().is_some() => return Err(error),
            // NCBI's exception at a record: the records before it in the document, then the
            // exception, which a subject's Bioseq handle posts first.
            Err(error) => {
                ended = Some(match error.downcast::<HandleThrows>() {
                    Ok(thrown) => {
                        let (post, end) = thrown.end();
                        handle_post = Some(post);
                        end
                    }
                    Err(error) => error,
                });
                break;
            }
        }
    }

    // Where a subject's Bioseq handle throws, NCBI's formatter has loaded the subjects of the
    // records before it in its sorted order and loads none after it: which of the subjects that
    // the prefetch did not load wrote their texts is not `load_texts_of`'s. (A prefetch that
    // throws refuses such texts itself, `tabular::Subjects::prefetch`.)
    if handle_post.is_some()
        && db.is_some_and(|db| inputs.taxdb.subject_reads_can_post(db))
        && subjects.sources[prefetched_subjects..]
            .iter()
            .any(|source| matches!(source, SubjectSource::Database { .. }))
    {
        return Err(refused(HANDLE_THROW_TEXTS));
    }

    // The texts of the loads of the database subjects: the prefetch's (then its warning), then
    // those of the reads of the subjects that it does not load (all of them where it is off), all
    // before the records, which the formatter writes at its end (NCBI BLAST+ 2.17.0 with
    // `PRE_FETCH_SEQS_LIMIT=1`).
    let mut load_texts = load_texts_of(
        inputs,
        &subjects.sources[..prefetched_subjects],
        LoadsAt::Prefetch,
    )?;
    if prefetch.threw {
        load_texts.extend(prefetch_warning_of(None));
    }
    load_texts.extend(load_texts_of(
        inputs,
        &subjects.sources[prefetched_subjects..],
        LoadsAt::Reads,
    )?);
    load_texts.extend(handle_post.unwrap_or_default());
    sink.post(&load_texts);
    // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:313-316
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:318-324
    // `~CSAM_Formatter` (also where an exception of a query ends the object) writes the records
    // of the queries before, after the flush of `~CBlastFormat`'s body: they reach the device at
    // the next object's flush, or as the stream closes (NCBI BLAST+ 2.17.0 on a full `-out`: an
    // archive of two objects ends well, one of three as its third formatter finds the stream bad).
    sink.sam_records(document);
    match ended {
        Some(error) => Err(error),
        None => Ok(()),
    }
}

/// The refusal of a Seq-id whose name in the SAM report the archive alone does not decide
/// (`SubjectScope::sam_name`), or of a query whose records have different names of it.
const NAMED_OTHERWISE: &str = "a Seq-id whose name in the SAM records the archive alone does not \
     decide, or a query with two names in them";

// NCBI reference (598d8ae6): c++/src/objtools/format/cigar_formatter.cpp:166-172
// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:125-136, 208-231
/// The name that NCBI's formatter puts in the place of the Seq-align subject id `id` of the
/// subject `source`, that of the id's Bioseq (`forced_accession`), in a run whose scope gives no
/// names (`ScopeBioseqs::sam_names`: with a database, or without `-subject` Bioseqs).
fn bioseq_name(
    (id, source): (&ParsedSeqId, usize),
    subjects: &Subjects<'_>,
    scope: &ScopeBioseqs<'_, '_>,
) -> ParsedSeqId {
    match &subjects.sources[source] {
        SubjectSource::Database { header, .. } => match header {
            ReportedHeader::Parsed(subject) => {
                forced_accession(id, &subject.bioseq_defline().ids).clone()
            }
            ReportedHeader::Stored(_) => id.clone(),
        },
        // No Bioseq (`SamKey::Empty`; no record at all where its handle throws, `HandleThrows`).
        SubjectSource::NoBioseq(_) => id.clone(),
        SubjectSource::Bioseq(at) => forced_accession(id, scope.subjects[*at].ids()).clone(),
        SubjectSource::Query(at) => {
            let bioseq = scope.queries[*at]
                .bioseq()
                .expect("a subject that is a query is a Bioseq of the request");
            forced_accession(id, bioseq.ids()).clone()
        }
    }
}

/// The refusal of the texts of the loads around a subject whose Bioseq handle throws
/// (`HandleThrows`), where the prefetch did not load the subjects.
const HANDLE_THROW_TEXTS: &str = "database sequences that NCBI BLAST+'s SAM formatter loads \
     before or after a subject whose lookup in the database throws, where that order shows in the \
     texts of the loads";

/// The refusal of a Bioseq of the request declaring 4294967295 letters, whose length NCBI takes
/// from its sequence map where its scope made one (`tabular::read_bioseq_map`).
const DECLARES_INVALID: &str = "a Bioseq declaring 4294967295 letters";

/// `GetBioseqLength` of a query as the records take it (`SamSequence::length`): NCBI's `TSeqPos`,
/// as every query position. A length that it does not hold, or 4294967295, is refused
/// (`DECLARES_INVALID`).
fn query_reference_length(length: i64) -> Result<u32> {
    u32::try_from(length)
        .ok()
        .filter(|&length| length != u32::MAX)
        .ok_or_else(|| refused(DECLARES_INVALID))
}

/// `GetBioseqLength` of the subject `source` of the length `length` (`Subjects::facts`) as the
/// records take it (`SamSequence::length`): its true length, 2^32 letters or more too, as the
/// search's SAM and the archive's other formats write a subject's (`SubjectPos`; Owner
/// 2026-11-30 Q-LS-OUT=A). A Bioseq of the request declaring 4294967295 letters is refused as a
/// query's is (`DECLARES_INVALID`); a database sequence's length is its own, 4294967295 too, as
/// in the other formats, whose limit is the database reader's alone (`Subjects::facts`). (The
/// archive's reader holds a Bioseq's declared length to NCBI's `TSeqPos`: only a database
/// sequence has 2^32 letters or more.)
fn subject_reference_length(source: &SubjectSource, length: SubjectPos) -> Result<SubjectPos> {
    if length == SubjectPos::from(u32::MAX) && BioseqKey::of_subject(source).is_some() {
        return Err(refused(DECLARES_INVALID));
    }
    Ok(length)
}

impl<'a> Slots<'a> {
    /// Makes the slot of the Seq-align subject id `id` (or the name that stands for it), which no
    /// Seq-align before had, with its name and the subject that the formatter reads for it.
    ///
    /// With `SR` (the subjects are the references), a subject named by a second id is refused: NCBI
    /// lists a reference in `@SQ` once per Bioseq within a query (`m_KnownRefSeqs`) and once per
    /// Seq-id across the queries (`CSAM_Headers::AddSequence`).
    fn add(
        &mut self,
        id: &'a ParsedSeqId,
        (name, source): (ParsedSeqId, usize),
        subjects: &Subjects<'_>,
        spec: SamSpec,
    ) -> Result<usize> {
        if self.first_of_source.len() <= source {
            self.first_of_source.resize(source + 1, None);
        }
        if spec.subject_as_reference && self.first_of_source[source].is_some() {
            return Err(refused(
                "a subject named by two Seq-ids with the subjects as the references (SR), whose \
                 @SQ lines NCBI BLAST+ keeps per Bioseq within a query and per Seq-id across \
                 the queries",
            ));
        }
        let slot = self.names.len();
        self.of_id.insert(id, slot);
        self.names.push(name);
        self.sources.push(source);
        self.lengths.push(subject_reference_length(
            &subjects.sources[source],
            subjects.facts[source].1,
        )?);
        self.first_of_source[source].get_or_insert(slot);
        Ok(slot)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:179-187, 206-232
    /// The reference of the slot `slot` as the records read it: its name, its subject index (of
    /// `sources`) and its length (`subject_reference_length`). A subject that no Bioseq holds is
    /// an empty handle: `N` letters, and no `@SQ` line where it is the reference.
    fn reference<'s>(&'s self, slot: usize, sources: &'s [SubjectSource]) -> SamSequence<'s> {
        let length = self.lengths.get(slot);
        let key = match &sources[self.sources[slot]] {
            SubjectSource::NoBioseq(subject) => SamKey::Empty(EmptyHandle { subject, oid: None }),
            _ => SamKey::Own(slot as u64),
        };
        SamSequence {
            record: SamId::Subject(SubjectRecord {
                id: SeqId::Db(&self.names[slot]),
                // Unread, as the query's (`print_object`).
                searched_length: length,
                offset: 0,
                use_this_seqid: &NO_USE_THIS_SEQID,
            }),
            key,
            index: self.sources[slot],
            length,
        }
    }
}

/// The letters that the records' `SEQ` fields read, kept across the queries: a Bioseq of the
/// request whole (the last one read), and a database sequence's ambiguity runs (the last one).
#[derive(Default)]
struct LetterStore {
    /// The Bioseq (its index, and whether it is a query's or a `-subject` Bioseq) and its
    /// letters.
    bioseq: Option<(usize, bool, Vec<u8>)>,
    ambiguity: Option<(u32, NucleotideAmbiguity)>,
}

/// `SamLetters` of the archive: a query's sequence (`SamRow::Query`, by its index of
/// `QueryLookups::entry`: a Bioseq of the request, or a location's database sequence) or a
/// subject's (`SamRow::Subject`, by subject index): a Bioseq of the request through its sequence
/// map (`tabular::read_bioseq`), a database sequence's range (`nucleotide_iupac_range_with`).
struct ArchiveLetters<'s, 'b, 'r> {
    scope: &'s ScopeBioseqs<'b, 'r>,
    /// The queries that the result sets found (`QueryLookups::entry`; `SamRow::Query`'s index).
    lookups: &'s QueryLookups<'r>,
    sources: &'s [SubjectSource],
    db: Option<&'s SeqDb>,
    store: &'s mut LetterStore,
}

impl ArchiveLetters<'_, '_, '_> {
    /// The letters `[from, to)` of the Bioseq `bioseq` (a query's when `query`, of index `at`).
    fn bioseq_letters(
        &mut self,
        bioseq: Bioseq<'_>,
        query: bool,
        at: usize,
        from: usize,
        to: usize,
        out: &mut Vec<u8>,
    ) -> Result<()> {
        let held =
            matches!(&self.store.bioseq, Some((index, kind, _)) if *index == at && *kind == query);
        if !held {
            let what = if query {
                "a query Bioseq"
            } else {
                "a -subject Bioseq"
            };
            // NCBI's exception (`CSeqVector`'s, exit status 255) ends the object at the record
            // (`SamDocument::query_aligns`; NCBI BLAST+ 2.17.0, zz_qlong `-outfmt "17 SQ SR"` of
            // review R-5B-1).
            let letters = read_bioseq(bioseq, what).map_err(|end| match end {
                LetterEnd::Exception(exception) => {
                    crate::cli::NativeError::exception(&exception).into()
                }
                LetterEnd::Refusal(error) => error,
            })?;
            self.store.bioseq = Some((at, query, letters));
        }
        let (_, _, letters) = self.store.bioseq.as_ref().expect("read above");
        let range = letters
            .get(from..to)
            .ok_or_else(|| refused("a SAM record past the letters of its Bioseq"))?;
        out.extend_from_slice(range);
        Ok(())
    }

    /// The letters `[from, to)` of the database nucleotide `ordinal` (its ambiguity runs kept).
    fn database_letters(
        &mut self,
        ordinal: u32,
        from: usize,
        to: usize,
        out: &mut Vec<u8>,
    ) -> Result<()> {
        let db = self.db.expect("a database sequence");
        let held = matches!(&self.store.ambiguity, Some((at, _)) if *at == ordinal);
        if !held {
            let ambiguity = db
                .nucleotide_ambiguity(ordinal, RebuildDna::Na8)
                .map_err(|error| database_error(error, PROGRAM))?;
            self.store.ambiguity = Some((ordinal, ambiguity));
        }
        let (_, ambiguity) = self.store.ambiguity.as_ref().expect("read above");
        out.extend_from_slice(
            &db.nucleotide_iupac_range_with(ordinal, from, to, ambiguity)
                .map_err(|error| database_error(error, PROGRAM))?,
        );
        Ok(())
    }
}

impl SamLetters for ArchiveLetters<'_, '_, '_> {
    fn letters(
        &mut self,
        row: SamRow,
        index: usize,
        from: usize,
        to: usize,
        out: &mut Vec<u8>,
    ) -> Result<()> {
        let (scope, lookups) = (self.scope, self.lookups);
        match row {
            SamRow::Query => {
                let entry = lookups.entry(scope.queries, index);
                match (entry.bioseq(), entry.database_sequence()) {
                    (Some(bioseq), _) => self.bioseq_letters(bioseq, true, index, from, to, out),
                    (None, Some((ordinal, _))) => self.database_letters(ordinal, from, to, out),
                    (None, None) => unreachable!("a query that NCBI's scope gives (`found`)"),
                }
            }
            SamRow::Subject => match self.sources[index] {
                SubjectSource::Query(at) => {
                    let bioseq = scope.queries[at]
                        .bioseq()
                        .expect("a subject that is a query is a Bioseq of the request");
                    self.bioseq_letters(bioseq, true, at, from, to, out)
                }
                SubjectSource::Bioseq(at) => {
                    self.bioseq_letters(scope.subjects[at], false, at, from, to, out)
                }
                SubjectSource::Database { ordinal, .. } => {
                    self.database_letters(ordinal, from, to, out)
                }
                SubjectSource::NoBioseq(_) => {
                    unreachable!("an empty handle, which has no letters (`SamKey::Empty`)")
                }
            },
        }
    }

    fn handle_throws(&mut self, index: usize) -> Option<anyhow::Error> {
        let thrown = self.sources[index].load_throws()?;
        Some(HandleThrows(thrown.clone()).into())
    }
}

#[cfg(test)]
#[path = "sam_archive_tests.rs"]
mod tests;
