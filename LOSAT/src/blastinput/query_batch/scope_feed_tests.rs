//! Tests of `query_batch::scope_feed`.

use super::super::{
    none_loaded, BatchCount, DustAsks, EarlierQuery, QueryScopeSpan, QueryScopes, ScopeSubjects,
    ToldLines,
};
use super::Headers;
use crate::algorithm::common::database::ReportedHeader;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::seq_range::SequenceRange;
use crate::report::db_subject::{ArchiveListing, ArchiveQueries, ParsedSubject};
use crate::report::lookup_order::{CallShape, Lookups};
use crate::seqid::id_scope::IdScope;
use std::sync::Arc;

/// A query or a `-subject` record or database sequence of a run: its ids, whether it has a title,
/// its letters and whether DUST masks them, and the records that its report shows as hits.
#[derive(Clone, Debug)]
struct Case {
    ids: String,
    titled: bool,
    length: usize,
    masked: bool,
    hits: Vec<u32>,
}

/// A record `ids` without a title, of `length` letters.
fn untitled(ids: &str, length: usize, hits: &[u32]) -> Case {
    Case {
        ids: ids.to_owned(),
        titled: false,
        length,
        masked: false,
        hits: hits.to_vec(),
    }
}

fn titled(ids: &str, length: usize, hits: &[u32]) -> Case {
    Case {
        titled: true,
        ..untitled(ids, length, hits)
    }
}

/// DUST's stand-in: it masks a run of four A.
fn masks(letters: &[u8]) -> bool {
    letters.windows(4).any(|four| four == b"AAAA")
}

/// The records `subjects` and the queries `queries` as the readers of a search read them, in that
/// order, with the scope of their ids. `archive`: whether the run writes the archive, where
/// `subjects` are `-subject` records (`None`: a database's sequences).
fn inputs(
    queries: &[Case],
    subjects: &[Case],
    archive: Option<bool>,
) -> (Vec<FastaRecord>, Vec<FastaRecord>, Arc<IdScope>) {
    use crate::blastinput::fasta_reader::ReaderConfig;
    let scope = Arc::new(IdScope::new());
    let of_subjects = match archive {
        Some(archive) => ReaderConfig::subject("BLASTN", false, false).with_archive(archive),
        None => ReaderConfig::query("BLASTN", false, false),
    };
    let subjects = records(subjects, of_subjects, archive.map(|_| &scope));
    let queries = records(
        queries,
        ReaderConfig::query("BLASTN", false, false),
        Some(&scope),
    );
    (queries, subjects, scope)
}

/// The records `cases` as a reader of `config` reads them, whose ids `scope` takes.
fn records(
    cases: &[Case],
    config: crate::blastinput::fasta_reader::ReaderConfig,
    scope: Option<&Arc<IdScope>>,
) -> Vec<FastaRecord> {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource};
    let mut fasta = String::new();
    for case in cases {
        let title = if case.titled { " title" } else { "" };
        let letters = if case.masked { "AAAA" } else { "ACGT" };
        let letters = &letters.repeat(case.length / 4 + 1)[..case.length];
        fasta.push_str(&format!(">{}{title}\n{letters}\n", case.ids));
    }
    let config = config.with_parse_deflines(true);
    let mut source = FastaInputSource::from_bytes(fasta.as_bytes(), config);
    source.set_id_scope(scope.cloned());
    read_all(&mut source, &mut |_| Ok(())).unwrap()
}

/// A run of a program that reads its batches after the reports of those before.
struct Run<'c> {
    outfmts: &'c [i32],
    /// With `-subject`, else a database of `subjects`.
    subject: bool,
    dust: bool,
    batch_size: u32,
    range: Option<(usize, usize)>,
    queries: &'c [Case],
    subjects: &'c [Case],
}

/// How LOSAT reads the queries of a run: by input record the query that each is read as, up to the
/// first record of a refused batch, with its refusal; the warnings of NCBI's scope.
struct Read {
    queries: Vec<usize>,
    refused: Option<(std::ops::Range<usize>, String)>,
    warnings: String,
}

fn read(run: &Run<'_>) -> Read {
    let archive = run.subject.then(|| run.outfmts.contains(&11));
    let (queries, subjects, id_scope) = inputs(run.queries, run.subjects, archive);
    let mut headers = Headers::new();
    for (index, record) in (0..).zip(&subjects) {
        if !run.subject {
            let subject = ParsedSubject::of_record(record.believed().unwrap(), &record.title);
            headers.insert(index, ReportedHeader::Parsed(Arc::new(subject)));
        }
    }
    let shape = CallShape {
        subject: run.subject,
        iterative: false,
        archive_after_prefetch: false,
        sorted: false,
    };
    let outfmts = run.outfmts.iter().map(|outfmt| outfmt.to_string());
    let orders = Lookups::of_call(outfmts, shape);
    let earlier = |wanted: &[usize], masked: &dyn Fn(&[u8]) -> bool| {
        (wanted.iter())
            .map(|&at| EarlierQuery::of(&queries[at], masked))
            .collect()
    };
    let listing = ArchiveListing::of_run(
        subjects.iter().map(FastaRecord::believed),
        archive == Some(true),
        ArchiveQueries::Unknown,
    );
    let asks = DustAsks {
        masks: if run.dust { Some(&masks) } else { None },
        masks_wait: true,
        requested: false,
        archive: false,
        earlier: &earlier,
        subjects: ScopeSubjects {
            listed_by_others: listing.finds_others(),
            ..ScopeSubjects::of(if run.subject { &subjects[..] } else { &[] })
        },
        id_scope: run.subject.then_some(&id_scope),
        orders: &orders,
        loaded: &none_loaded,
    };
    let span = QueryScopeSpan::of(run.subject, run.outfmts.contains(&5));
    let range = run.range.map(|(from, to)| SequenceRange { from, to });
    // BLASTN reads an accession alone beside a version of it as no other program does.
    let program = if run.dust { "BLASTN" } else { "TBLASTX" };
    let mut scopes = QueryScopes::new(span, program)
        .with_subject_types(crate::seqid::mask_handle::TypesWritten::None, [])
        .with_batch_starts(true)
        .with_query_range(range);
    if !run.subject {
        scopes = scopes.with_whole_run_of(&queries);
    }
    let skipped: Vec<bool> = (queries.iter())
        .map(|record| {
            run.range
                .is_some_and(|(from, _)| from >= record.seq().len())
        })
        .collect();
    let lengths: Vec<usize> = queries.iter().map(|record| record.seq().len()).collect();
    let searched: Vec<usize> = (0..queries.len()).filter(|&at| !skipped[at]).collect();
    let mut count = BatchCount::of(Some(&scopes));
    let (mut start, mut first) = (0, 0);
    let mut warnings = Vec::new();
    let mut refused = None;
    while start < queries.len() {
        let (end, _) = BatchCount::next_dusted_batch(
            Some(&mut scopes),
            count.as_mut(),
            &|record| queries[record].believed_shared(),
            (&lengths, &skipped),
            start,
            run.batch_size,
            Some(&asks),
        );
        let mut counted = count.as_mut().unwrap().take_counted();
        let batch = &queries[start..end];
        warnings.extend(scopes.bind_dusted(&mut counted, batch, &skipped[start..end], &asks));
        let added = scopes.add_counted_batch(batch, &skipped[start..end], first, Some(counted));
        if let Err(refusal) = added {
            refused = Some((start..end, refusal.to_string()));
            break;
        }
        let of_batch = first..first + skipped[start..end].iter().filter(|&&skips| !skips).count();
        first = of_batch.end;
        let hits = of_batch.map(|query| (query, run.queries[searched[query]].hits.clone()));
        let lines = ToldLines {
            descriptions: 500,
            alignments: 250,
            sorted: false,
        };
        let told = scopes.told_results(hits, (!run.subject).then_some(&headers), lines, (None, 1));
        match scopes.tell_reports(&asks, &[told]) {
            Ok(asked) => warnings.extend(asked),
            Err(refusal) => {
                refused = Some((start..end, refusal.to_string()));
                break;
            }
        }
        start = end;
    }
    if refused.is_none() {
        warnings.extend(scopes.end_reports());
    }
    let mut read: Vec<usize> = (0..queries.len()).collect();
    for &(query, repeat) in QueryScopes::repeats_in(Some(&scopes), 0..queries.len()) {
        read[searched[query]] = repeat.first_input;
    }
    Read {
        queries: read,
        refused,
        warnings: String::from_utf8(warnings).unwrap(),
    }
}

/// The run of a line of `scope_feed_cases.txt` with the record that NCBI reads each query as.
fn parse(line: &str) -> (Vec<Case>, Vec<Case>, Vec<String>) {
    let (mut queries, mut subjects, mut expected) = (Vec::new(), Vec::new(), Vec::new());
    for field in line.split('\t').skip(1) {
        let parts: Vec<&str> = field.split(' ').collect();
        let case = |masked: bool, hits: &str| Case {
            ids: parts[1].to_owned(),
            titled: parts[2] == "t",
            length: parts[3].parse().unwrap(),
            masked,
            hits: hits.split(',').filter_map(|hit| hit.parse().ok()).collect(),
        };
        match parts[0] {
            "q" => queries.push(case(parts[4] == "m", parts[5])),
            "s" => subjects.push(case(false, "")),
            _ => expected = parts[1..].iter().map(|&of| of.to_owned()).collect(),
        }
    }
    (queries, subjects, expected)
}

// Runs as review RVD2's simulator of NCBI's lookups plays them (`sim3.py`, which agrees with 2,129
// runs of NCBI BLAST+ 2.17.0 over every format; the cases are `h/lead151/ST3D/p/gen3.py`'s, of
// which `h/lead152/ST3F/p/reach.py` keeps those whose `-subject` records the reader takes), one a
// line: `<outfmt> <-subject|-db> <batch size> <-query_loc> <d: DUST>`, the queries (their ids, `t`
// with a title, letters, `m` where DUST masks them, their hits), the `-subject` records or the
// database's sequences, and what NCBI's scope reads each query as: `q0` and so on, `.` for one
// that the range skips, and `s0` for a record or a sequence, of which LOSAT refuses the batch (that
// of a sequence in its report's check).
#[test]
fn later_queries_are_read_as_ncbis_scope_reads_them_after_the_reports() {
    let mut wrong = Vec::new();
    for (at, line) in include_str!("scope_feed_cases.txt").lines().enumerate() {
        let (queries, subjects, expected) = parse(line);
        let head: Vec<&str> = line.split('\t').next().unwrap().split(' ').collect();
        let range = (head[3].split_once('-'))
            .filter(|(from, _)| !from.is_empty())
            .map(|(from, to)| (from.parse().unwrap(), to.parse().unwrap()));
        let found = read(&Run {
            outfmts: &[head[0].parse().unwrap()],
            subject: head[1] == "-subject",
            dust: head[4] == "d",
            batch_size: head[2].parse().unwrap(),
            range,
            queries: &queries,
            subjects: &subjects,
        });
        // Of a loaded sequence the check of the later query's own report tells.
        let of_records = head[1] == "-subject";
        let refuses = expected.iter().position(|of| of.starts_with('s'));
        let read_to = refuses.unwrap_or(expected.len());
        let refused = (found.refused.as_ref()).map(|(batch, _)| batch.clone());
        let as_told = match (refuses, &refused) {
            (None, None) => true,
            (Some(at), Some(batch)) => batch.contains(&at) || !of_records && batch.start > at,
            (Some(_), None) => !of_records,
            _ => false,
        };
        let known = refused.map_or(read_to, |batch| batch.start.min(read_to));
        let same = (expected[..known].iter().zip(&found.queries).enumerate())
            .all(|(at, (of, &read))| of == "." && read == at || *of == format!("q{read}"));
        if !(as_told && same) {
            wrong.push(format!(
                "{at}: {line}\n    {:?} {:?}",
                found.queries, found.refused
            ));
        }
    }
    assert!(wrong.is_empty(), "{}\n{}", wrong.len(), wrong.join("\n"));
}

fn two(first: Case, second: Case) -> [Case; 2] {
    [first, second]
}

/// `read` of a `-subject` run without DUST whose batches hold one query each.
fn read_subject(outfmts: &[i32], queries: &[Case], subjects: &[Case]) -> Read {
    read(&Run {
        outfmts,
        subject: true,
        dust: false,
        batch_size: 1,
        range: None,
        queries,
        subjects,
    })
}

// Review RVD2 V13: the formats of one call read a later query alike, or the call is refused at the
// first query whose accession their reports left otherwise: `gb|X.1|` after the untitled
// `gb|X.1|KCNA` is that one in outfmt 5 at once, in 13 to 16 one batch later, in the tables never. A
// query of another accession, or of an id that every format looked up alike, is read on.
#[test]
fn formats_that_read_a_later_query_otherwise_are_refused_at_it() {
    let named = || untitled("gb|KCW99999.1|KCNA", 60, &[]);
    let bare = || titled("gb|KCW99999.1|", 50, &[]);
    let other = || titled("lcl|o", 55, &[]);
    let subjects = [titled("lcl|s", 70, &[])];
    let pair = two(named(), bare());
    assert_eq!(read_subject(&[5], &pair, &subjects).queries, [0, 0]);
    for outfmts in [&[6][..], &[7, 10], &[15], &[0], &[18, 11]] {
        let found = read_subject(outfmts, &pair, &subjects);
        assert_eq!((found.queries, found.refused), (vec![0, 1], None));
    }
    let spaced = [named(), other(), bare()];
    assert_eq!(read_subject(&[15], &spaced, &subjects).queries, [0, 1, 0]);
    let refused = |outfmts: &[i32], queries: &[Case]| {
        let found = read_subject(outfmts, queries, &subjects);
        found.refused.map(|(batch, text)| {
            assert!(text.contains("taken for another record"), "{text}");
            batch.start
        })
    };
    for outfmts in [&[5, 6][..], &[6, 5], &[15, 5], &[0, 5, 6]] {
        assert_eq!(refused(outfmts, &pair), Some(1), "{outfmts:?}");
        assert_eq!(refused(outfmts, &spaced), Some(2), "{outfmts:?}");
        // The first query's own id again, and other accessions.
        let again = [named(), named(), titled("gb|KCW88888.1|", 40, &[])];
        assert_eq!(refused(outfmts, &again), None, "{outfmts:?}");
        // With a title on the first nothing is bound.
        let with_title = [titled("gb|KCW99999.1|KCNA", 60, &[]), bare()];
        assert_eq!(refused(outfmts, &with_title), None, "{outfmts:?}");
        // A record found as the first query has the log follow the run from the start.
        let same = [titled("gb|KCW99999.1|KCNA", 70, &[])];
        let found = read_subject(outfmts, &again, &same);
        assert_eq!((found.queries, found.refused), (vec![0, 0, 2], None));
    }
}

// Review RVD2 V3: outfmt 5 and 13 to 16 look up and title the first query of the batch whose id
// matches the result's own: behind the titled `gb|X.1|KCNA` the untitled `gb|X.1|` binds nothing, and
// alone in its batch it does. V2: the report of outfmt 13 to 16 is made by the first result that
// does not join it, after its own batch's set-up.
#[test]
fn a_shown_query_is_titled_and_a_held_report_later() {
    let run = |outfmt: i32, batch_size: u32, queries: &[Case]| {
        read(&Run {
            outfmts: &[outfmt],
            subject: true,
            dust: false,
            batch_size,
            range: None,
            queries,
            subjects: &[titled("lcl|s", 70, &[])],
        })
        .queries
    };
    let queries = [
        titled("gb|KCW99999.1|KCNA", 60, &[]),
        untitled("gb|KCW99999.1|KCNB", 55, &[]),
        titled("gb|KCW99999.1|", 50, &[]),
    ];
    assert_eq!(run(5, 115, &queries), [0, 1, 2]);
    assert_eq!(run(5, 1, &queries), [0, 1, 1]);
    let queries = [
        untitled("gb|KCW99999.1|KCNA", 60, &[]),
        titled("lcl|a", 55, &[]),
        titled("gb|KCW99999.1|", 50, &[]),
        titled("lcl|b", 45, &[]),
        titled("gb|KCW99999.1|", 40, &[]),
    ];
    assert_eq!(run(15, 1, &queries), [0, 1, 0, 3, 0]);
    // The third query is set up before the report that the second one's result makes.
    assert_eq!(run(15, 60, &queries), [0, 1, 2, 3, 2]);
    // What joins the held report leaves it held.
    let joined = [
        queries[0].clone(),
        titled("gb|KCW99999.1|KCNB", 55, &[]),
        queries[2].clone(),
    ];
    assert_eq!(run(15, 1, &joined), [0, 1, 2]);
}

// G4 (review RVD V7): the title of an untitled `-subject` record `gb|X.1|KCNA` binds the accession
// alone, which no lookup of the record's own ids shows: the later query `gb|X|` is then the
// record, and refused; where no report titles the record, or the record has a title, or no handle
// `gb|X|` exists (an accession that does not pack before its query is read), it is itself.
#[test]
fn a_record_whose_title_binds_a_querys_accession_alone_is_refused() {
    let queries =
        |alone: &str, hits: &[u32]| two(titled("lcl|a", 60, hits), titled(alone, 50, &[]));
    let record = |ids: &str, has_title: bool| match has_title {
        true => [titled(ids, 70, &[])],
        false => [untitled(ids, 70, &[])],
    };
    let refused = |outfmt: i32, queries: &[Case], subjects: &[Case]| {
        read_subject(&[outfmt], queries, subjects).refused.is_some()
    };
    let (ids, alone) = ("gb|KCW99999.1|KCNA", "gb|KCW99999|");
    let mut hit = queries(alone, &[0]).to_vec();
    // Another accession of the prefix without a version makes the handle.
    hit[0].ids = "gi|7|gb|KCW55555|".to_owned();
    for outfmt in [0, 5, 18] {
        assert!(refused(outfmt, &hit, &record(ids, false)), "{outfmt}");
        assert!(!refused(outfmt, &hit, &record(ids, true)), "{outfmt}");
        let mut unhit = hit.clone();
        unhit[0].hits.clear();
        assert!(!refused(outfmt, &unhit, &record(ids, false)), "{outfmt}");
    }
    for outfmt in [1, 6, 7, 8, 11, 17] {
        let lines = outfmt == 1;
        assert_eq!(refused(outfmt, &hit, &record(ids, false)), lines);
    }
    // One batch later in outfmt 13 to 16.
    assert!(!refused(15, &hit, &record(ids, false)));
    let spaced = [hit[0].clone(), titled("lcl|b", 55, &[]), hit[1].clone()];
    assert!(refused(15, &spaced, &record(ids, false)));
    // The handle does not exist when the title is made.
    assert!(!refused(5, &queries(alone, &[0]), &record(ids, false)));
}

// NCBI's warning of a synonym that is another record's, which the reports write (row 11a of
// `h/lead148/PPOD/LOOKUPS.md`), after the batch's own; of the last held report, at the run's end.
#[test]
fn a_title_warns_of_a_synonym_that_is_another_records() {
    let queries = two(
        titled("gb|KCW99999.1|", 60, &[]),
        untitled("gb|KCW99999.1|KCNA", 50, &[]),
    );
    let lines = "Warning: (1202.17) [tblastx] Seq-id synonyms: Bioseq[gb|KCW99999.1|KCNA]: id \
        gb|KCW99999.1| is resolved to another Bioseq[gb|KCW99999.1|]\n"
        .repeat(2);
    let subjects = [titled("lcl|s", 70, &[])];
    let warnings = |outfmt: i32| read_subject(&[outfmt], &queries, &subjects).warnings;
    assert_eq!(warnings(5), lines);
    // The held report of both shows the first alone.
    assert_eq!(warnings(15), "");
    assert_eq!(warnings(6), "");
    // The two of one batch are both in the scope when it is first asked.
    let one_batch = Run {
        outfmts: &[5],
        subject: true,
        dust: false,
        batch_size: 1000,
        range: None,
        queries: &queries,
        subjects: &subjects,
    };
    assert_eq!(read(&one_batch).warnings, "");
    let [first, second] = queries;
    let spaced = [first, titled("lcl|o", 55, &[]), second];
    let found = read_subject(&[15], &spaced, &subjects);
    assert_eq!(found.warnings, lines, "at the run's end");
}

// A result that joins a held report is written under that report's first query. The log does not hold
// a repeat of a query of a batch before: the title is the first one's then too, not that of the query
// that joins (fuzz case atblastxcopy6 757: NCBI writes no line).
#[test]
fn a_result_that_joins_the_held_report_of_a_repeat_asks_for_no_title_of_its_own() {
    let first = titled("gb|KCW99999.1|", 60, &[]);
    let other = titled("lcl|o", 55, &[]);
    let joining = untitled("gb|KCW99999.1|KCNA", 50, &[]);
    let subjects = [titled("lcl|s", 70, &[])];
    let warnings = |queries: &[Case]| read_subject(&[15], queries, &subjects).warnings;
    let apart = [first.clone(), other.clone(), joining.clone()];
    assert_eq!(warnings(&apart).lines().count(), 2);
    let joined = [first.clone(), other.clone(), first, joining, other];
    assert_eq!(warnings(&joined), "");
    assert_eq!(warnings(&joined[..4]), "", "at the run's end");
}

// The handle that a title's synonyms made of the first query's accession without its name has that
// query's type, by which NCBI writes the later one's (fuzz case s1g 2062).
#[test]
fn a_warning_writes_the_type_of_the_handle_that_synonyms_of_a_batch_before_made() {
    let subjects = [titled("lcl|s", 70, &[])];
    let line = |of: &str| {
        format!(
            "Warning: (1202.17) [tblastx] Seq-id synonyms: Bioseq[{of}]: id gb|KCW99999.1| is \
             resolved to another Bioseq[gi|7 | gb|KCW99999.1|KCNA]\n"
        )
        .repeat(2)
    };
    let first = untitled("gi|7|gb|KCW99999.1|KCNA", 60, &[]);
    let later = untitled("gi|8|dbj|KCW99999.1|KCNB", 50, &[]);
    let found = read_subject(&[5], &two(first, later), &subjects);
    assert_eq!((found.queries, found.refused), (vec![0, 1], None));
    assert_eq!(found.warnings, line("gi|8 | dbj|KCW99999.1|KCNB"));
}

// The warning of a synonym that no record of the run holds: the id of a database sequence that a
// query was found for, which NCBI's scope never loads.
#[test]
fn a_title_warns_of_the_id_of_a_sequence_found_as_a_query() {
    let queries = two(
        titled("gb|KCW99999.1|", 60, &[0]),
        untitled("gb|KCW99999.1|KCNA", 50, &[]),
    );
    let warnings = |hits: &[u32]| {
        let mut queries = queries.clone();
        queries[0].hits = hits.to_vec();
        let found = read(&Run {
            outfmts: &[5],
            subject: false,
            dust: false,
            batch_size: 1,
            range: None,
            queries: &queries,
            subjects: &[titled("gb|KCW99999.1|KCNB", 70, &[])],
        });
        assert_eq!((found.queries, found.refused), (vec![0, 1], None));
        found.warnings
    };
    let line = |id: &str| {
        format!(
            "Warning: (1202.17) [tblastx] Seq-id synonyms: Bioseq[gb|KCW99999.1|KCNA]: id {id} is \
             resolved to another Bioseq[gb|KCW99999.1|]\n"
        )
    };
    let bare = line("gb|KCW99999.1|");
    assert_eq!(warnings(&[]), bare.repeat(2));
    let named = line("gb|KCW99999.1|KCNB");
    assert_eq!(warnings(&[0]), format!("{bare}{named}{bare}"));
}

// Review RVS2 W7: the archive's list looks every `-subject` record up at the run's first archive, in
// order; an accession alone behind records of it is the one of the highest version
// (`report::db_subject::archive_listed`), and DUST's synonyms of a later batch's query warn of it.
#[test]
fn an_archives_list_resolves_an_accession_alone() {
    let masked = |version: i32| Case {
        masked: true,
        ..titled(&format!("gb|KCW99999.{version}|"), 60, &[])
    };
    let plain = |version: i32| titled(&format!("gb|KCW99999.{version}|"), 60, &[]);
    let alone = || titled("gb|KCW99999|", 70, &[]);
    let line = |id: &str, held: &str| {
        format!(
            "Warning: (1202.17) [blastn] Seq-id synonyms: Bioseq[{id}]: id gb|KCW99999| is resolved \
             to another Bioseq[{held}]\n"
        )
    };
    let (one, two) = ("gb|KCW99999.1|", "gb|KCW99999.2|");
    for (queries, subjects, warnings) in [
        (
            [masked(1), plain(2)],
            [plain(1), plain(2), alone()],
            line(one, two),
        ),
        (
            [plain(1), masked(2)],
            [plain(1), plain(2), alone()],
            String::new(),
        ),
        (
            [masked(1), plain(2)],
            [alone(), plain(1), plain(2)],
            line(one, "gb|KCW99999|"),
        ),
        (
            [masked(1), plain(2)],
            [plain(1), alone(), plain(2)],
            String::new(),
        ),
    ] {
        // A record is a query's own where it has its letters.
        let own = |case: &Case| {
            let same = |query: &&Case| query.ids == case.ids;
            queries.iter().find(same).unwrap_or(case).clone()
        };
        let subjects = subjects.each_ref().map(own);
        let [first, second] = queries.clone();
        let found = read(&Run {
            outfmts: &[11],
            subject: true,
            dust: true,
            batch_size: 100,
            range: None,
            queries: &[
                titled("lcl|a", 70, &[]),
                titled("lcl|b", 55, &[]),
                first,
                second,
            ],
            subjects: &subjects,
        });
        assert_eq!((found.queries, found.refused), (vec![0, 1, 2, 3], None));
        assert_eq!(found.warnings, warnings);
    }
}

// A query that repeats one with a GI by its accession looks that id up, which the first did not: a
// masked query of the accession two batches later binds it no more. The log is made at that query,
// with the repeat's lookup played.
#[test]
fn a_repeat_by_another_id_is_played_too() {
    let run = |outfmt: i32| {
        read(&Run {
            outfmts: &[outfmt],
            subject: true,
            dust: true,
            batch_size: 1,
            range: None,
            queries: &[
                titled("gi|5|gb|KCW99999.1|", 60, &[]),
                titled("gb|KCW99999.1|", 55, &[]),
                Case {
                    masked: true,
                    ..titled("emb|KCW99999.1|KCNB", 50, &[])
                },
                titled("gb|KCW99999.1|", 45, &[]),
            ],
            subjects: &[titled("lcl|s", 70, &[])],
        })
    };
    for outfmt in [6, 5, 0] {
        let found = run(outfmt);
        assert_eq!((found.queries, found.refused), (vec![0, 0, 2, 0], None));
        let line = "Warning: (1202.17) [blastn] Seq-id synonyms: Bioseq[emb|KCW99999.1|KCNB]: id \
            gb|KCW99999.1| is resolved to another Bioseq[gi|5 | gb|KCW99999.1|]\n";
        assert_eq!(found.warnings, line.repeat(2), "{outfmt}");
    }
}

// A record that is a query is left out of the log where no other record has an id or an accession of
// it: another version of the accession, a GI alone, a repeat, or other letters keep it in.
#[test]
fn a_record_that_a_query_is_needs_no_log_where_no_other_has_its_ids() {
    let own = |queries: &[Case], subjects: &[Case]| {
        let (queries, subjects, _) = inputs(queries, subjects, Some(false));
        let ids = queries.iter().filter_map(FastaRecord::believed_shared);
        let own = super::own_links(&subjects, ids);
        let is_own = |record: &FastaRecord| super::of_own(&own, &record.believed().unwrap().ids);
        subjects.iter().map(is_own).collect::<Vec<bool>>()
    };
    let (a, b) = ("gb|KCW99999.1|", "gi|7|gb|KCW99998.1|KCNA");
    let whole = |ids: &str| titled(ids, 60, &[]);
    let both = [whole(a), whole(b)];
    assert_eq!(own(&both, &both), [true, true]);
    assert_eq!(own(&both, &[titled(a, 64, &[]), whole(b)]), [false, true]);
    assert_eq!(own(&both[..1], &both), [true, false]);
    for other in ["emb|KCW99999.1|KCNB", "gb|KCW99999.2|", "gb|KCW99999|"] {
        let three = [whole(a), whole(b), whole(other)];
        assert_eq!(own(&three, &both), [false, true], "{other}");
    }
    let three = [whole(a), whole(b), whole("gb|KCW99999.2|")];
    assert_eq!(own(&both, &three), [false, true, false]);
    let with_gi = [whole(a), whole(b), whole("gi|7")];
    assert_eq!(own(&with_gi, &both), [true, false]);
    let repeated = [whole(a), whole(b), whole(a)];
    assert_eq!(own(&repeated, &both), [false, true]);
}

// Review RVS3 B: a report looks up a record that a later query is (the same defline and letters):
// the scope has the query as that record from then on, and so each repeat of it. A query of the
// record's ids with other letters is refused, whichever query of the accession came before it.
#[test]
fn a_query_that_a_report_found_as_its_record_is_read_as_itself_and_so_is_its_repeat() {
    let first = titled("lcl|a", 70, &[0]);
    let copy = titled("gb|KCW99999.1|", 60, &[]);
    let named = |length: usize| titled("gb|KCW99999.1|KCNA", length, &[]);
    let differs = |length: usize| titled("gb|KCW88888.1|", length, &[]);
    let run = |queries: &[Case], subjects: &[Case]| {
        [true, false].map(|dust| {
            let found = read(&Run {
                outfmts: &[6],
                subject: true,
                dust,
                batch_size: 1,
                range: None,
                queries,
                subjects,
            });
            let place = found.refused.map(|(batch, _)| batch.start);
            (found.queries, place)
        })
    };
    let queries = [first.clone(), copy.clone(), copy.clone(), differs(64)];
    let read = (vec![0, 1, 1, 3], None);
    let found = run(&queries, &[copy.clone(), differs(68)]);
    assert_eq!(found, [read.clone(), read]);
    // The accession's first query is another record: the later one is the `-subject` record or not.
    for (length, refused) in [(60, None), (64, Some(2))] {
        let queries = [first.clone(), copy.clone(), named(length)];
        let read = (vec![0, 1, 2], refused);
        assert_eq!(run(&queries, &[named(60)]), [read.clone(), read]);
    }
}

// Review RVS3 N1 (h11 P1 to P5, h12 R1 and R3): a report looks up a record that query 2 is, whose
// synonyms DUST or its title then asks: a later query of the accession alone is that record, so a
// repeat of query 2, whatever its own letters, in a later batch as in query 2's. A longer one ends
// NCBI's set-up past query 2's end (h13 T4), so its batch is refused, and so is query 2 where it is
// not the record itself.
#[test]
fn a_later_query_that_the_scope_finds_as_the_record_of_a_query_is_its_repeat() {
    let run_of = |outfmt, dust, batch_size, second: &Case, third, record: &Case| {
        let queries = [
            titled("lcl|a", 70, &[0]),
            second.clone(),
            titled("gb|KCW99999.2|", third, &[0]),
            titled("gb|KCW99999.2|KCNA", 50, &[]),
            titled("gb|KCW99999.2|", 40, &[]),
        ];
        let found = read(&Run {
            outfmts: &[outfmt],
            subject: true,
            dust,
            batch_size,
            range: None,
            queries: &queries,
            subjects: std::slice::from_ref(record),
        });
        (found.queries, found.refused.map(|(batch, _)| batch.start))
    };
    let run = |outfmt, dust, batch_size, second: &Case, record: &Case| {
        run_of(outfmt, dust, batch_size, second, 55, record)
    };
    let masked = Case {
        masked: true,
        ..titled("gb|KCW99999.2|KCNB", 60, &[])
    };
    // Its synonyms are all the names of the accession and version.
    let repeats = (vec![0, 1, 1, 3, 1], None);
    for outfmt in [6, 5, 17, 0, 15] {
        for batch_size in [1, 70] {
            let found = run(outfmt, true, batch_size, &masked, &masked);
            assert_eq!(found, repeats, "{outfmt} {batch_size}");
        }
    }
    let longer = run_of(6, true, 1, &masked, 90, &masked);
    assert_eq!(longer, (vec![0, 1, 2, 3, 4], Some(2)));
    let plain = titled("gb|KCW99999.2|KCNB", 60, &[]);
    assert_eq!(run(6, true, 1, &plain, &plain), (vec![0, 1, 2, 3, 2], None));
    let bare = untitled("gb|KCW99999.2|KCNB", 60, &[0]);
    assert_eq!(run(5, false, 1, &bare, &bare), repeats);
    let other = titled("gb|KCW99999.2|KCNB", 64, &[]);
    assert_eq!(run(6, true, 1, &masked, &other).1, Some(1));
}

// Review RVS4 C1: NCBI's reader counts a query by the letters of the record that its Seq-id is
// resolved to, also in the batch of the first query that is that record. Here the title of the first
// query's hit bound `gb|X.2|` to the untitled record, and the last query is read before or after the
// title of the second record binds `gb|Y|` to it.
#[test]
fn a_query_counts_the_letters_of_the_record_that_its_id_is_resolved_to() {
    let record = untitled("gb|KCW99999.2|KCNB", 60, &[0, 1]);
    let other = untitled("gb|KCW88888.1|KCNA", 50, &[]);
    let run = |length, batch_size| {
        let queries = [
            titled("gb|KCW55555|", 160, &[0]),
            record.clone(),
            titled("gb|KCW99999.2|", length, &[0]),
            titled("gb|KCW88888|", 20, &[1]),
        ];
        let found = read(&Run {
            outfmts: &[5],
            subject: true,
            dust: false,
            batch_size,
            range: None,
            queries: &queries,
            subjects: &[record.clone(), other.clone()],
        });
        (found.queries, found.refused.map(|(batch, _)| batch))
    };
    // 60 letters and 60, not 20: the batch ends before the last query.
    assert_eq!(run(20, 100), (vec![0, 1, 1, 3], Some(3..4)));
    // 60 and 60, not 90: it holds the last query, which is itself.
    assert_eq!(run(90, 150), (vec![0, 1, 1, 3], None));
}

/// `read` of a database run in outfmt 5 without DUST.
fn read_database(batch_size: u32, queries: &[Case], subjects: &[Case]) -> Read {
    read(&Run {
        outfmts: &[5],
        subject: false,
        dust: false,
        batch_size,
        range: None,
        queries,
        subjects,
    })
}

// The archive's list gives the accession alone to the record with a version listed before it (NCBI's
// run of 2026-12-29: `h/lead153/ST3H/ws/x1.txt` A1 and A2): a later query of that accession alone is
// that record, though it is itself a `-subject` record, listed after it; listed before it, it is
// itself.
#[test]
fn a_query_that_is_a_record_is_another_where_the_archives_list_gave_its_id_away() {
    let (first, alone) = (titled("lcl|a", 70, &[]), titled("gb|KCW99999|", 60, &[]));
    let versioned = titled("gb|KCW99999.1|", 65, &[]);
    let refused = |subjects: [&Case; 2]| {
        let found = read(&Run {
            outfmts: &[11],
            subject: true,
            dust: true,
            batch_size: 1,
            range: None,
            queries: &[first.clone(), alone.clone()],
            subjects: &subjects.map(Case::clone),
        });
        found.refused.map(|(batch, _)| batch.start)
    };
    assert_eq!(refused([&versioned, &alone]), Some(1));
    assert_eq!(refused([&alone, &versioned]), None);
}

// A database sequence that the scope finds as a query is not loaded, whether or not the log holds
// that query: its other ids make no handle, here that of `gb|X|` for the synonyms of the untitled
// `gb|X.1|KCNA`. Loaded for another query's hit, it makes it (x1.txt M21 and M21c; TBLASTX).
#[test]
fn a_sequence_that_is_found_as_a_query_makes_no_handle() {
    let sequence = titled("gb|KCW88888.1||gb|KCW55555|", 60, &[]);
    let read_after = |first: &str| {
        let queries = [
            titled(first, 60, &[0]),
            untitled("gb|KCW99999.1|KCNA", 55, &[]),
            titled("gb|KCW99999|", 50, &[]),
        ];
        let found = read_database(1, &queries, std::slice::from_ref(&sequence));
        assert_eq!(found.refused, None, "{first}");
        found.queries
    };
    assert_eq!(read_after("gb|KCW88888.1|"), [0, 1, 2]);
    assert_eq!(read_after("gb|KCW88888.1|KCNB"), [0, 1, 2]);
    assert_eq!(read_after("lcl|a"), [0, 1, 1]);
}

// The first hit's sequence `gb|Y.1|KCNA` is found as the query `gb||KCNA` by the name alone, no
// record of a shared accession: the title of its hit asks for that query's synonyms before the
// query between them is titled (x1.txt N18; N18c with a sequence of another name).
#[test]
fn a_sequence_found_by_a_name_alone_titles_its_query() {
    let queries = [
        titled("lcl|z", 60, &[0]),
        untitled("ref|NP_000111.1|NMA", 55, &[]),
        untitled("gb||KCNA|ref|NP_000111.1|NMB", 52, &[]),
        titled("ref|NP_000111.1|", 40, &[]),
    ];
    let read_beside = |sequence: &str| {
        let found = read_database(150, &queries, &[titled(sequence, 70, &[])]);
        assert_eq!(found.refused, None, "{sequence}");
        found.queries
    };
    assert_eq!(read_beside("gb|KCW88888.1|KCNA"), [0, 1, 2, 2]);
    assert_eq!(read_beside("gb|KCW88888.1|KCNX"), [0, 1, 2, 1]);
}

// In outfmt 5 the log of a database search follows the accessions that two queries share from the
// first batch on: the sequence that it loads there holds its id (x2.txt M39b: NCBI writes this line;
// LOSAT's check of the first report refuses the run, `report::query_bioseq::check`).
#[test]
fn a_sequence_loaded_before_the_accessions_second_query_holds_its_id() {
    let own = titled("gb|KCW99999.1|KCNB", 50, &[]);
    let queries = [
        titled("lcl|a", 60, &[0]),
        untitled("gb|KCW99999.1|KCNA", 55, &[]),
        own.clone(),
    ];
    let found = read_database(1, &queries, &[own]);
    assert_eq!((found.queries, found.refused), (vec![0, 1, 2], None));
    let line = "Warning: (1202.17) [tblastx] Seq-id synonyms: Bioseq[gb|KCW99999.1|KCNA]: id \
        gb|KCW99999.1|KCNB is resolved to another Bioseq[gb|KCW99999.1|KCNB]\n";
    assert_eq!(found.warnings, line);
}

// The ids of a sequence of two definition lines: its Bioseq has those of the line of its Seq-align
// id (x2.txt M45b: `another Bioseq[gb|X.1|KCNB]`), the others make their handles alone.
#[test]
fn a_sequences_bioseq_has_the_ids_of_one_definition_line() {
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    let ids_of = |ids: &str| {
        let records = records(
            &[titled(ids, 40, &[])],
            crate::blastinput::fasta_reader::ReaderConfig::query("BLASTN", false, false),
            None,
        );
        records[0].believed().unwrap().ids.clone()
    };
    let (first, second) = (ids_of("gb|KCW99999.1|KCNB"), ids_of("gb|KCW88888.1|"));
    let line = |ids: &Vec<crate::seqid::ParsedSeqId>| BlastDefline {
        ids: ids.clone(),
        ..BlastDefline::default()
    };
    let set = DeflineSet {
        deflines: vec![line(&first), line(&second)],
        ..DeflineSet::default()
    };
    let subject = ParsedSubject::new(set).unwrap();
    let loaded = super::sequence_ids(&subject, false);
    assert_eq!((&loaded.bioseq.ids, &loaded.other), (&first, &second));
}

// NCBI's data loader holds its last 1,000 ids and its last ten sequences: nine others with fewer
// ids together leave no sequence held whose ids are gone.
#[test]
fn the_ids_of_nine_sequences_may_push_out_those_of_one_still_held() {
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::{model::ObjectId, ParsedSeqId};
    let headers = |ids: &[usize]| -> Headers {
        let subject = |ids: usize| {
            let id = |at: usize| ParsedSeqId::Local(ObjectId::Str(format!("s{at}").into_bytes()));
            let line = |at| BlastDefline {
                ids: vec![id(at)],
                ..BlastDefline::default()
            };
            let set = DeflineSet {
                deflines: (0..ids).map(line).collect(),
                ..DeflineSet::default()
            };
            ReportedHeader::Parsed(Arc::new(ParsedSubject::new(set).unwrap()))
        };
        let subjects = ids.iter().map(|&ids| subject(ids));
        (0..).zip(subjects).collect()
    };
    let drops = |ids: &[usize]| super::drops_ids_of_held(&headers(ids));
    assert!(!drops(&[111; 20]));
    assert!(drops(&[1, 111, 111, 111, 111, 111, 111, 111, 111, 112]));
    assert!(drops(&[1000]) && !drops(&[999]));
}

// NCBI reads a query whose Seq-id a report before resolved to a `-subject` record in that record's
// letters: one past the record's end has no hit, of which the tables without comments and SAM show
// nothing. The other reports show its record, and one whose own letters have a hit is refused, as is
// a batch of such queries alone, of which NCBI's set-up fails.
#[test]
fn a_query_past_the_end_of_the_record_that_it_is_is_searched_where_nothing_shows_it() {
    let subjects = [
        titled("gb|KCW99999.1|", 70, &[]),
        titled("gb|KCW88888.1|", 70, &[]),
    ];
    let refused = |outfmts: &[i32], batch_size: u32, queries: &[Case]| {
        let run = Run {
            outfmts,
            subject: true,
            dust: false,
            batch_size,
            range: None,
            queries,
            subjects: &subjects,
        };
        read(&run).refused
    };
    let first = || titled("lcl|a", 60, &[0, 1]);
    let past = |length: usize, hits: &[u32]| titled("gb|KCW99999.1|", length, hits);
    let refuses = |outfmts: &[i32], length: usize, beside: usize| {
        let queries = [first(), titled("lcl|b", beside, &[]), past(length, &[])];
        refused(outfmts, 60, &queries).is_some()
    };
    for hits in [&[0][..], &[1]] {
        let queries = [first(), titled("lcl|b", 30, &[1]), past(90, hits)];
        let (batch, text) = refused(&[6], 60, &queries).unwrap();
        assert_eq!(batch, 1..3);
        assert!(text.contains("have the Seq-id gb|KCW99999.1| "), "{text}");
    }
    let long = || titled("lcl|a", 160, &[0, 1]);
    let other = || titled("gb|KCW88888.1|", 90, &[]);
    for beside in [other(), titled("lcl|b", 2, &[])] {
        let queries = [long(), past(90, &[]), beside];
        assert_eq!(refused(&[6], 150, &queries).unwrap().0, 1..3);
    }
    let queries = [long(), past(90, &[]), titled("lcl|b", 3, &[]), other()];
    assert!(refused(&[6], 150, &queries).is_none());
    for outfmts in [&[6][..], &[10], &[17], &[6, 10, 17]] {
        assert!(!refuses(outfmts, 90, 30), "{outfmts:?}");
        assert!(
            refuses(outfmts, 60, 30) && refuses(outfmts, 90, 60),
            "{outfmts:?}"
        );
    }
    for outfmts in [&[0][..], &[5], &[7], &[15], &[6, 7]] {
        assert!(
            refuses(outfmts, 90, 30) && refuses(outfmts, 60, 30),
            "{outfmts:?}"
        );
    }
}

/// LOSAT's refusal of `queries`, one a batch, in the program `program`, which tells no report, in
/// outfmt `outfmts` with the `-subject` record `subject`.
fn untold_refusal(
    program: &'static str,
    outfmts: &[i32],
    queries: &[Case],
    subject: &Case,
) -> Option<String> {
    let (queries, _, _) = inputs(queries, std::slice::from_ref(subject), Some(false));
    let outfmts = outfmts.iter().map(|outfmt| outfmt.to_string());
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, program)
        .with_untitled_queries(outfmts, (true, false));
    let mut added = (queries.iter().enumerate())
        .map(|(at, query)| scopes.add_batch(std::slice::from_ref(query), &[false], at));
    added.find_map(|added| Some(added.err()?.to_string()))
}

/// The first queries as which a program that tells no report (BLASTP) reads `queries`, one a batch,
/// in outfmt `outfmts` with the `-subject` records `subjects`; `iterative`: psiblast's reports.
fn read_untold(
    outfmts: &[i32],
    iterative: bool,
    queries: &[Case],
    subjects: &[Case],
) -> Vec<usize> {
    let (queries, _, _) = inputs(queries, subjects, Some(false));
    let outfmts = outfmts.iter().map(|outfmt| outfmt.to_string());
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP")
        .with_untitled_queries(outfmts, (!iterative, iterative));
    for (at, query) in queries.iter().enumerate() {
        let added = scopes.add_batch(std::slice::from_ref(query), &[false], at);
        added.unwrap();
    }
    let first = |at: usize| {
        let repeat = QueryScopes::repeat(Some(&scopes), at);
        repeat.map_or(at, |repeat| repeat.first_input)
    };
    (0..queries.len()).map(first).collect()
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3136-3205
/// A program that tells the scope's log none of its reports reads the later `gb|X.1|` of an untitled
/// `gb|X.1|KCNA` as that one, by the own keys of its ids, from the batch on that comes after its title:
/// in outfmt 5 the next, in 13 to 16 the one after (psiblast's with a database too), in a report of
/// the hits' titles alone where a `-subject` record is the query, never in a table. Every other pair of that
/// key is two queries: with a title on the first, another name or another tree.
#[test]
fn a_program_that_tells_no_report_reads_the_query_after_an_untitled_one_by_its_own_keys() {
    let named = || untitled("gb|KCW99999.1|KCNA", 60, &[]);
    let bare = || titled("gb|KCW99999.1|", 50, &[]);
    let other = || titled("lcl|o", 55, &[]);
    let subjects = [titled("lcl|s", 70, &[])];
    let read = |outfmts: &[i32], queries: &[Case]| read_untold(outfmts, false, queries, &subjects);
    let pair = two(named(), bare());
    let spaced = [named(), other(), bare(), bare()];
    for (outfmts, next, after) in [
        (&[5][..], 0, 0),
        (&[15], 1, 0),
        (&[15, 6], 1, 0),
        (&[15, 5], 0, 0),
        (&[0], 1, 2),
        (&[6], 1, 2),
        (&[11], 1, 2),
    ] {
        assert_eq!(read(outfmts, &pair), [0, next], "{outfmts:?}");
        assert_eq!(read(outfmts, &spaced), [0, 1, after, after], "{outfmts:?}");
    }
    assert_eq!(read_untold(&[15], true, &spaced, &subjects), [0, 1, 0, 0]);
    // A record that is the first query is its hit. The held documents title the query alone.
    let of_record = |outfmt| read_untold(&[outfmt], false, &pair, &[named()]);
    assert_eq!(
        [0, 18, 6, 15].map(of_record),
        [[0, 0], [0, 0], [0, 1], [0, 1]]
    );
    // One with other contents that the scope finds as that query may be shown or not: refused, but in
    // the programs whose remap stops at most such pairs.
    let of_name = |ids: &str| titled(ids, 70, &[]);
    for ids in ["gb|KCW99999.1|KCNA", "gb|KCW99999.1|KCNB", "gb|KCW99999|"] {
        let refused = |program, outfmt, queries: &[Case]| {
            untold_refusal(program, &[outfmt], queries, &of_name(ids)).is_some()
        };
        for (outfmt, refuses) in [(0, true), (18, true), (5, false), (6, false), (15, false)] {
            assert_eq!(refused("BLASTP", outfmt, &pair), refuses, "{ids} {outfmt}");
            assert!(!refused("TBLASTN", outfmt, &pair), "{ids} {outfmt}");
        }
        assert!(!refused("BLASTP", 0, &two(bare(), named())), "{ids}");
        // A held document may have the title of a hit of the first batch by the third.
        let later = [other(), named(), bare()];
        for program in ["BLASTP", "TBLASTN"] {
            assert!(refused(program, 15, &later), "{ids}");
        }
    }
    let later = [other(), named(), bare()];
    assert_eq!(read_untold(&[15], false, &later, &[named()]), [0, 1, 1]);
    // A sequence of a database may have made the handle of a later query's name (`read_untold`'s
    // iterative searches one): read as every query of one accession.
    let name_later = |first| two(first, titled("gb|KCW99999.1|KCNB", 50, &[]));
    for (first, read) in [
        (untitled("gb|KCW99999.1|", 60, &[]), [0, 0]),
        (titled("gb|KCW99999.1|", 60, &[]), [0, 1]),
    ] {
        assert_eq!(read_untold(&[5], true, &name_later(first), &subjects), read);
    }
    // Two queries, whatever the key.
    let named_other = || titled("gb|KCW99999.1|KCNB", 50, &[]);
    for second in [named_other(), titled("ref|KCW99999.1|", 50, &[])] {
        let ids = second.ids.clone();
        assert_eq!(read(&[5], &two(named(), second)), [0, 1], "{ids}");
    }
    let with_title = two(titled("gb|KCW99999.1|KCNA", 60, &[]), bare());
    assert_eq!(read(&[5], &with_title), [0, 1]);
    // A `-subject` record made the handle of the other name before, or found it by another one.
    let queries = two(named(), named_other());
    for (record, first) in [
        (named_other(), 0),
        (of_name("gb|KCW99999.1|KCNB"), 0),
        (of_name("ref|NP_000777.1||gb|KCW99999.1|kcnb"), 0),
        (of_name("gb|KCW99999.1|"), 1),
        (of_name("gb|KCW99999|"), 1),
        (of_name("gb|KCW99999.1|KCNC"), 1),
    ] {
        let ids = record.ids.clone();
        let read = read_untold(&[5], false, &queries, &[record]);
        assert_eq!(read, [0, first], "{ids}");
    }
    // An accession that a query holds beside its Seq-loc id is bound by the title of a query with a name
    // as well: the later query of it is refused, but for one that a query's Seq-loc id is.
    let beside = || titled("gi|6|gb|KCW99999.1|", 60, &[]);
    let of_gi = || untitled("gi|5|gb|KCW99999.1|KCNA", 60, &[]);
    let alone = |length| titled("gb|KCW99999.1|", length, &[]);
    let with_name = || titled("gb|KCW99999.1|KCNB", 60, &[]);
    let refused = |outfmt, queries: &[Case]| {
        untold_refusal("BLASTP", &[outfmt], queries, &subjects[0]).is_some()
    };
    for queries in [
        [beside(), of_gi(), other(), alone(50)],
        [of_gi(), beside(), other(), alone(50)],
        [with_name(), of_gi(), beside(), alone(50)],
    ] {
        assert!(refused(5, &queries), "{queries:?}");
        assert!(!refused(6, &queries), "{queries:?}");
    }
    let has_title = || titled("gi|5|gb|KCW99999.1|KCNA", 60, &[]);
    for queries in [
        [beside(), has_title(), other(), alone(50)],
        [alone(60), of_gi(), other(), alone(50)],
        [beside(), other(), alone(50), of_gi()],
    ] {
        assert!(!refused(5, &queries), "{queries:?}");
    }
    // The first repeats a query with a title: that one's is written.
    let first = titled("gb|KCW99999.1|KCNA", 60, &[]);
    assert_eq!(read(&[5], &[first, named(), bare()]), [0, 0, 2]);
}
