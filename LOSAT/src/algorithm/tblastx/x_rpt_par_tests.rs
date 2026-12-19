use super::*;
use crate::common::Hit;
use std::io::Write;

/// An HSP of query `q_idx` and subject `s_idx` whose values differ from row to row (`seed`), so
/// that its fields have different widths.
fn hsp(q_idx: u32, s_idx: u32, seed: u64) -> TblastxHsp {
    let length = 1 + (seed * 7919 % 400) as usize;
    let num_ident = (seed * 104_729 % (length as u64 + 1)) as usize;
    let q_start = 1 + (seed * 15_485_863 % 6000) as usize;
    let s_start = 1 + (seed * 32_452_843 % 3_000_000) as usize;
    TblastxHsp {
        hit: Hit {
            identity: 100.0 * num_ident as f64 / length as f64,
            length,
            mismatch: (length - num_ident) as i64,
            gapopen: 0,
            q_start,
            q_end: q_start + 3 * length - 1,
            s_start,
            s_end: s_start + 3 * length - 1,
            e_value: 10f64.powi(-((seed % 190) as i32)) * (1 + seed % 9) as f64,
            bit_score: (seed % 6000) as f64 / 3.0 + 0.5,
            num_ident,
            query_frame: 1,
            query_length: 0,
            q_idx,
            s_idx,
            raw_score: (seed % 3000) as i32,
            sort_query_offset: q_start,
            sort_query_end: q_start + length,
            sort_subject_offset: s_start,
            sort_subject_end: s_start + length,
            has_sort_offsets: true,
            gap_info: None,
            num_positives: num_ident,
        },
        subject_frame: 1,
        num: 1,
    }
}

/// What the report's writer and the warnings' sink saw, in order: each write of the report (one
/// insertion of NCBI's, `ReportWrite::insert_cut_run`), NCBI's flushes of the report and the
/// sink's bytes (writes one after another joined).
#[derive(Debug, PartialEq)]
enum Event {
    Report(Vec<u8>),
    Flush,
    Sink(Vec<u8>),
}

/// The report's writer (`sink` false) or the warnings' sink, both adding to one log.
struct Side {
    log: Arc<std::sync::Mutex<Vec<Event>>>,
    sink: bool,
}

impl crate::report::ostream::ReportWrite for Side {
    fn ncbi_flush(&mut self) -> io::Result<()> {
        self.log.lock().unwrap().push(Event::Flush);
        Ok(())
    }
}

impl Write for Side {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let mut events = self.log.lock().unwrap();
        match (self.sink, events.last_mut()) {
            (true, Some(Event::Sink(bytes))) => bytes.extend_from_slice(buf),
            (false, _) => events.push(Event::Report(buf.to_vec())),
            (true, _) => events.push(Event::Sink(buf.to_vec())),
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// The log of the serial stage (`report::write_tabular`, `pool` `None`) or of the pool's
/// (`write_tabular`) for the rows `hits` of `queries` queries.
fn run(
    hits: &[TblastxHsp],
    queries: usize,
    comments: bool,
    pool: Option<&SearchPool<'_>>,
) -> Vec<Event> {
    let query_titles: Vec<Vec<u8>> = (0..queries)
        .map(|q| format!("query title {q}").into_bytes())
        .collect();
    let query_titles: Vec<&[u8]> = query_titles.iter().map(|title| &title[..]).collect();
    let query_ids: Vec<Arc<[u8]>> = (0..queries)
        .map(|q| Arc::<[u8]>::from(format!("query_{q}").into_bytes()))
        .collect();
    let subject_ids: Vec<crate::algorithm::common::tabular::SubjectId> = (0..5)
        .map(|s| Some(Arc::<[u8]>::from(format!("lcl|subject_{s}").into_bytes())))
        .collect();
    let posts: Vec<crate::report::diag_log::Posts> = (0..queries)
        .map(|q| {
            crate::report::diag_log::Posts::of_lines(
                format!("Warning: [tblastx] Query_{q} warning\n").into_bytes(),
            )
        })
        .collect();
    let unsearched = vec![false; queries];
    let log = Arc::new(std::sync::Mutex::new(Vec::new()));
    let mut report = Side {
        log: log.clone(),
        sink: false,
    };
    let mut sink = Side {
        log: log.clone(),
        sink: true,
    };
    let mut warnings =
        crate::report::query_warnings::QueryWarnings::of_posts(&posts, None, &mut sink);
    let database = b"User specified sequence set (Input: subject.fa)";
    match pool {
        Some(pool) => write_tabular(
            pool,
            hits,
            &mut report,
            comments,
            &query_titles,
            database,
            &query_ids,
            &subject_ids,
            &unsearched,
            Some(0),
            Some(&mut warnings),
        ),
        None => report::write_tabular(
            hits,
            &mut report,
            comments,
            &query_titles,
            database,
            &query_ids,
            &subject_ids,
            report::FoundIds::default(),
            &crate::report::db_subject::HitLoads::default(),
            &unsearched,
            Some(0),
            None,
            Some(&mut warnings),
        )
        .map(|stop| assert!(stop.is_none())),
    }
    .unwrap();
    drop(warnings);
    drop((report, sink));
    Arc::try_unwrap(log).unwrap().into_inner().unwrap()
}

// The rows of a query of more than `CHUNK` rows are formatted on the pool; the stream receives
// the serial stage's insertions (each write of `report::write_tabular_row`), not one per chunk,
// so that its buffer writes where the serial stage's does.
#[test]
fn rows_on_the_pool_are_the_serial_stages_insertions() {
    let threads = 2;
    // Query 0: more than two windows; query 1: the serial rows (at most `CHUNK`); query 2: one
    // chunk and a few rows; subjects change every 700 rows.
    let sizes = [CHUNK * WINDOW_CHUNKS * threads * 2 + 37, 5, CHUNK + 3];
    let mut hits = Vec::new();
    let mut seed = 1u64;
    for (q_idx, &rows) in sizes.iter().enumerate() {
        for row in 0..rows {
            seed += 1;
            hits.push(hsp(q_idx as u32, (row / 700 % 5) as u32, seed));
        }
    }
    crate::utils::threading::with_search_pool(threads, "tblastx", |pool| {
        for comments in [false, true] {
            let serial = run(&hits, sizes.len(), comments, None);
            let pooled = run(&hits, sizes.len(), comments, Some(pool));
            let writes = serial
                .iter()
                .filter(|event| matches!(event, Event::Report(_)))
                .count();
            // Several insertions per row (the fields and the tabs).
            assert!(writes > hits.len() * 10, "{writes} writes");
            for (at, (serial, pooled)) in serial.iter().zip(&pooled).enumerate() {
                assert_eq!(serial, pooled, "comments {comments} event {at}");
            }
            assert_eq!(serial.len(), pooled.len(), "comments {comments}");
        }
        Ok(())
    })
    .unwrap();
}
