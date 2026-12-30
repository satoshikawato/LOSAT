//! Tests of `report::lookup_order`.

use super::{set_up, CallShape, Dusted, Hit, Lookups, QueryResult, Reports};
use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::report::query_bioseq::Described;
use crate::seqid::scope_log::{links_of, Answer, ScopeLog, Taken};
use std::sync::Arc;

/// The queries and the records of the traced runs, all without a title.
const QUERIES: [&str; 2] = ["gi|5|gb|KCW91010.1|KCNA", "gi|6|gb|KCW91020.1|NB"];
const RECORDS: [&str; 2] = ["gi|9|gb|KCW91030.1|SA", "gi|8|gb|KCW91040.1|SB"];

fn believed(ids: &str) -> Arc<BelievedIds> {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    let config = ReaderConfig::query("BLASTP", false, false).with_parse_deflines(true);
    let fasta = format!(">{ids}\nMKV\n");
    let mut source = FastaInputSource::from_bytes(fasta.as_bytes(), config);
    let records = read_all(&mut source, &mut |_| Ok(())).unwrap();
    records[0].believed_shared().unwrap()
}

/// The askings of `log` in short: `5` for a lookup of `gi|5`, `d9` and `d8` for the records' other
/// ids, `n5` for the queries', and `+5` where the synonyms are asked.
fn short(log: &ScopeLog) -> String {
    let event = |event: &String| {
        let (kind, id) = event.split_once(' ').unwrap();
        let gi = |ids: &str| ids[3..4].to_owned();
        let named = |prefix: &str, all: &[&str]| {
            let of = all.iter().find(|ids| ids.ends_with(id));
            of.map(|ids| format!("{prefix}{}", gi(ids)))
        };
        let id = match id.strip_prefix("gi|") {
            Some(number) => number.to_owned(),
            None => (named("d", &RECORDS).or_else(|| named("n", &QUERIES))).unwrap(),
        };
        if kind == "S" {
            format!("+{id}")
        } else {
            id
        }
    };
    log.events.iter().map(event).collect::<Vec<_>>().join(" ")
}

const CLI: CallShape = CallShape {
    subject: true,
    iterative: false,
    archive_after_prefetch: false,
    sorted: false,
};

/// A log of the queries `QUERIES`, set up, with the records where the run has `-subject`.
fn log_of(subject: bool) -> ScopeLog {
    let mut log = ScopeLog::default();
    log.of_run(false, true, false);
    log.begin_batch(1);
    let all = || QUERIES.iter().chain(&RECORDS).map(|ids| believed(ids));
    for link in all().flat_map(|ids| links_of(&ids.ids)) {
        log.cover(&link);
    }
    for (index, ids) in (0..).zip(RECORDS).filter(|_| subject) {
        log.add(Taken::Record(index), &believed(ids), true);
    }
    for (number, ids) in QUERIES.iter().enumerate() {
        log.add(Taken::Query(number), &believed(ids), true);
    }
    let queries: Vec<_> = QUERIES.iter().map(|ids| believed(ids)).collect();
    let best = queries.iter().map(|ids| ((), &ids.best));
    set_up(&mut log, best, false, |_, (), _| Dusted::No);
    assert_eq!(short(&log), "5 6");
    log.events.clear();
    log
}

/// What the reports of the two queries' hits ask in the `-outfmt` `outfmt`: each hits both records,
/// of which `written` description lines and alignments are written.
fn asked(
    outfmt: i32,
    call: CallShape,
    limit: Option<i32>,
    (lines, alignments): (Described, Described),
) -> String {
    let mut log = log_of(call.subject);
    let ids = |ordinal: u32| Some(believed(RECORDS[ordinal as usize]).into());
    let hits = |index: u32| Hit {
        subject: match call.subject {
            true => Taken::Record(index),
            false => Taken::Sequence(index),
        },
        reported: true,
        line: lines,
        aligned: alignments,
        included: false,
    };
    let result = |query: usize| QueryResult {
        query,
        shown: query,
        joins: None,
        aligned: true,
        hits: vec![hits(0), hits(1)],
    };
    let mut reports = Reports::of(Lookups::of(outfmt, call));
    reports.report(&mut log, &[result(0), result(1)], &ids, (limit, 4));
    if !log.events.is_empty() {
        log.events.push("R gi|0".to_owned());
    }
    reports.make_held(&mut log, &ids);
    short(&log).trim_end_matches(" 0").to_owned()
}

// The order of the askings, by format: the first of each id, and the synonyms, as NCBI BLAST+
// 2.17.0's traced programs ask them (`h/lead148/PPOD/out/o.d8`: outfmt 0, 5, 6, 15 and 18 of `blastp
// -subject`, with and without the prefetch; rows 9 to 15, 22, 23 and 29 of its `LOOKUPS.md` for the
// others). `0` parts what the batch asks from what the run's end does.
#[test]
fn each_format_asks_the_scope_in_ncbis_order() {
    use Described::{No, Yes};
    let db = CallShape {
        subject: false,
        ..CLI
    };
    let iterative = CallShape {
        iterative: true,
        ..db
    };
    let (off, on) = (Some(1), None);
    let all = (Yes, Yes);
    let lines_only = "5 9 d9 +9 8 d8 +8 9 8 6 9 d9 8 d8 9 8";
    let structured = "5 +5 9 +9 8 +8 6 +6 9 8";
    let held = "5 +5 9 +9 8 +8 0 6 +6 9 8";
    let table = "5 9 8 6 9 8";
    for (outfmts, call, asks) in [
        (&[0, 1, 2, 3, 4][..], CLI, lines_only),
        (&[5], CLI, structured),
        (&[13, 14, 15, 16], CLI, held),
        (&[6, 7, 10], CLI, table),
        (&[18], CLI, "5 9 +9 8 +8 6 9 8"),
        // The accession with its version of each.
        (&[17], CLI, "n5 d9 d8 n6 d9 d8"),
        // A sequence of a database has the title of its definition line.
        (&[0, 1, 2, 3, 4], db, "5 9 d9 8 d8 9 8 6 9 d9 8 d8 9 8"),
        (&[5, 13, 14, 15, 16], db, "5 +5 9 8 6 +6 9 8"),
        (&[5], iterative, "5 +5 9 8 6 +6 9 8"),
        (&[13, 14, 15, 16], iterative, "5 +5 9 8 0 6 +6 9 8"),
        (&[6, 7, 10, 18], db, table),
        (&[17], db, "n5 d9 d8 n6 d9 d8"),
    ] {
        for &outfmt in outfmts {
            assert_eq!(asked(outfmt, call, off, all), asks, "{outfmt} {call:?}");
            let prefetched = format!("9 8 9 8 {asks}");
            assert_eq!(asked(outfmt, call, on, all), prefetched, "{outfmt}");
        }
    }
    // The formats of the Seq-aligns, which no prefetch comes before: the archive of a `-subject`
    // search holds every record, looked up as the first is written.
    for limit in [off, on] {
        for outfmt in [8, 9, 12] {
            assert_eq!(asked(outfmt, CLI, limit, all), "");
            assert_eq!(asked(outfmt, db, limit, all), "");
        }
        assert_eq!(asked(11, CLI, limit, all), "9 8");
        assert_eq!(asked(11, db, limit, all), "");
    }
    // At INT_MAX every format but the archive prefetches.
    assert_eq!(asked(8, CLI, Some(i32::MAX), all), "9 8 9 8");
    assert_eq!(asked(11, CLI, Some(i32::MAX), all), "9 8");
    let psiblast = CallShape {
        archive_after_prefetch: true,
        ..iterative
    };
    assert_eq!(asked(11, psiblast, Some(i32::MAX), all), "9 8 9 8");
    // Without description lines only outfmt 0 titles the records, in its alignments' headings
    // (review RVD2 V15); without alignments no format looks a record up for them.
    assert_eq!(asked(0, CLI, off, (No, Yes)), "5 9 +9 8 +8 6 9 8");
    for outfmt in [1, 2, 3, 4] {
        assert_eq!(asked(outfmt, CLI, off, (No, Yes)), table);
    }
    assert_eq!(
        asked(0, CLI, off, (Yes, No)),
        "5 9 d9 +9 8 d8 +8 6 9 d9 8 d8"
    );
    assert_eq!(asked(0, CLI, off, (No, No)), "5 6");
}

// The request of `-export_search_strategy` looks every searched query up before DUST does, which
// asks for the synonyms of what each lookup took, in the queries' order; the set-up ends where DUST
// reads past a record.
#[test]
fn the_set_up_asks_the_scope_in_ncbis_order() {
    for (requested, stops, asks) in [
        (false, false, "5 +5 6 +6"),
        (true, false, "5 6 5 +5 6 +6"),
        (false, true, "5"),
    ] {
        let mut log = ScopeLog::default();
        log.begin_batch(1);
        let queries: Vec<_> = QUERIES.iter().map(|ids| believed(ids)).collect();
        for (number, ids) in queries.iter().enumerate() {
            links_of(&ids.ids).iter().for_each(|link| {
                log.cover(link);
            });
            log.add(Taken::Query(number), ids, false);
        }
        let best = queries.iter().map(|ids| ((), &ids.best));
        set_up(&mut log, best, requested, |_, (), taken| match taken {
            Some(Answer::Of(of)) if !stops => Dusted::Masks(of),
            _ => Dusted::Stops,
        });
        assert_eq!(short(&log), asks);
    }
}

// What psiblast's and deltablast's reports cut is prefetched, no more; the PSSM looks up what it
// reads after the reports. A result that joins the held one before it is written with it, under
// the query that the first shows; a hit whose writing is not known leaves its askings untold.
#[test]
fn cut_joined_and_unsure_hits_ask_what_their_reports_do() {
    let hit = |index: u32, reported: bool| Hit {
        subject: Taken::Record(index),
        reported,
        line: Described::Yes,
        aligned: Described::Yes,
        included: true,
    };
    let result = |query: usize, shown: usize, joins: Option<usize>, hits: Vec<Hit>| QueryResult {
        query,
        shown,
        joins,
        aligned: !hits.is_empty(),
        hits,
    };
    let no_ids = |_: u32| None;
    let report = |outfmt: i32, limit: Option<i32>, results: &[QueryResult]| {
        let mut log = log_of(true);
        let mut reports = Reports::of(Lookups::of(outfmt, CLI));
        reports.report(&mut log, results, &no_ids, (limit, 4));
        (reports, log)
    };
    let cut = [result(0, 0, None, vec![hit(0, true), hit(1, false)])];
    assert_eq!(short(&report(6, None, &cut).1), "9 8 5 9 9 8");
    assert_eq!(short(&report(6, Some(1), &cut).1), "5 9 9 8");

    let pair = [
        result(0, 0, None, vec![]),
        result(1, 1, Some(0), vec![hit(0, true)]),
    ];
    let (mut reports, mut log) = report(15, Some(1), &pair);
    assert_eq!(short(&log), "9", "the PSSM alone");
    log.events.clear();
    reports.make_held(&mut log, &no_ids);
    assert_eq!(short(&log), "5 +5 5 9 +9");
    // A query without a hit has no row in SAM.
    assert_eq!(short(&report(17, Some(1), &pair[..1]).1), "");

    let unsure = [Hit {
        line: Described::Maybe,
        aligned: Described::Maybe,
        included: false,
        ..hit(0, true)
    }];
    let (_, mut log) = report(0, Some(1), &[result(0, 0, None, unsure.to_vec())]);
    assert_eq!(short(&log), "5");
    for id in ["gi|9", "gb|KCW91030.1|SA", "gb|KCW91030.1|"] {
        let best = believed(id).best.clone();
        assert_eq!(log.look_up(&best), Some(Answer::Untold), "{id}");
    }

    // So do two hits that `-sorthits` may write in another order; one alone has no other.
    let sorted = |hits: Vec<Hit>| {
        let call = CallShape {
            sorted: true,
            ..CLI
        };
        let mut log = log_of(true);
        let mut reports = Reports::of(Lookups::of(0, call));
        let results = [result(0, 0, None, hits)];
        reports.report(&mut log, &results, &no_ids, (Some(1), 4));
        log.look_up(&believed("gb|KCW91030.1|").best)
    };
    let bound = Some(Answer::Of(Taken::Record(0)));
    assert_eq!(sorted(vec![hit(0, true)]), bound);
    let two = vec![hit(0, true), hit(1, true)];
    assert_eq!(sorted(two), Some(Answer::Untold));
}

// Two formats of a call ask alike, or not: each order once.
#[test]
fn a_call_has_each_order_once() {
    let orders = |outfmts: &[&str]| Lookups::of_call(outfmts, CLI);
    assert_eq!(orders(&["6 qseqid", "7", "10"]).len(), 1);
    assert_eq!(orders(&["0", "1", "4"]).len(), 2);
    // One that shows a query without a hit stands for the tables beside it.
    let shows = |outfmts: &[&str]| orders(outfmts).iter().any(|order| order.shows_hitless());
    assert!(shows(&["6", "7"]) && shows(&["7", "10"]) && shows(&["17", "0"]));
    assert!(!shows(&["6", "10", "17"]));
    assert_eq!(orders(&["5", "15", "16", "6", "8", "x"]).len(), 4);
    let held = orders(&["15"])[0];
    assert_eq!(held.titles_queries(), Some(true));
    assert_eq!(orders(&["5"])[0].titles_queries(), Some(false));
    assert_eq!(orders(&["0"])[0].titles_queries(), None);
    assert!(orders(&["17"])[0].names_queries() && !held.names_queries());
}
