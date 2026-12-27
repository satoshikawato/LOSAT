use super::{seq_range, FastaRecord, KeptFind, RunQueries, Together, Walks};
use crate::algorithm::blastn::blast_engine::QueryReading;
use crate::blastinput::query_batch::{
    read_query_batches, repeat_views, QueryScopeSpan, QueryScopes,
};

/// The queries `records`, in batches of `batch_size` letters, read by `finds` in the scope of the
/// run (outfmt 5).
fn read_run<'r>(records: &'r [FastaRecord], batch_size: u32, finds: &[KeptFind]) -> RunQueries<'r> {
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP")
        .with_batch_starts(true)
        .with_finds_kept(true);
    scopes.keep_finds(finds.to_vec());
    let input = seq_range::QueryInput::whole(records);
    let batches = read_query_batches(
        records,
        records,
        &input,
        QueryReading::Records,
        batch_size,
        true,
        Some(scopes),
    );
    let views = repeat_views(batches.query_scopes.as_ref(), records, |query| query, false);
    RunQueries {
        records: views.map_or(std::borrow::Cow::Borrowed(records), std::borrow::Cow::Owned),
        cut: None,
        input,
        batches,
    }
}

/// The queries of `fasta` read with `-parse_deflines` (BLASTP's reader).
fn records(fasta: &str) -> Vec<FastaRecord> {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    let config = ReaderConfig::query("BLASTP", true, false).with_parse_deflines(true);
    let mut source = FastaInputSource::from_bytes(fasta.as_bytes(), config);
    read_all(&mut source, &mut |_| Ok(())).unwrap()
}

/// The finds that the reports of the run `base` of `records` may tell.
fn expected(base: &RunQueries<'_>, records: &[FastaRecord]) -> Vec<KeptFind> {
    let scopes = base.batches.query_scopes.as_ref();
    scopes.unwrap().finds_to_expect(records, |_| true)
}

/// `count` pairs of queries of one accession, the first with a name; `first` and `later` make
/// their letters of 20 that no other pair has.
fn pairs(count: usize, first: impl Fn(&str) -> String, later: impl Fn(&str) -> String) -> String {
    let own = |pair: usize| -> String {
        let of = |place: usize| char::from(b"ACDEFGHIKLMNPQRS"[(pair >> (4 * place)) & 15]);
        format!("MKVLWDERSTMKVLWD{}{}{}{}", of(0), of(1), of(2), of(3))
    };
    (0..count)
        .map(|pair| {
            let own = own(pair);
            let id = format!("KCX{pair:05}.1");
            let (first, later) = (first(&own), later(&own));
            format!(">gb|{id}|NAME a\n{first}\n>gb|{id}| b\n{later}\n")
        })
        .collect()
}

// Review RVPPNY H5 (line RG-XT item pp-names-distinct-bioseq): a run in which the report of each
// first query tells how the next one is read is searched once, whatever the number of the pairs:
// its batches as read without a find and, of those that the finds give other letters, the ones
// that no batch has.
#[test]
fn the_batches_of_both_readings_of_a_run_are_searched_together() {
    let count = 300;
    let once = |letters: &str| letters.to_string();
    let other = |letters: &str| letters.chars().rev().collect::<String>();
    let twice = |letters: &str| letters.repeat(2);
    // The batches that a pair's second reading adds: none where the later query is as long as the
    // first, whose batch it then repeats; else the first's letters up to its own length.
    for (fasta, added) in [
        (pairs(count, once, once), 0),
        (pairs(count, once, other), 0),
        (pairs(count, twice, other), 1),
    ] {
        let records = records(&fasta);
        let base = read_run(&records, 1, &[]);
        let expected = expected(&base, &records);
        assert_eq!(expected.len(), count);
        let ahead = read_run(&records, 1, &expected);
        let together = Together::of((&base, &ahead), (0, usize::MAX), 1);
        assert_eq!(together.starts.len(), count * (2 + added));
        // Every batch of either reading is one of them, with its own letters.
        for run in [&base, &ahead] {
            let (homes, end) = together.homes(run, usize::MAX);
            assert_eq!(end, records.len());
            for (query, home) in homes.iter().enumerate() {
                let found = &together.records[home.unwrap()];
                assert_eq!(found.seq(), run.searched()[query].seq());
            }
        }
        // The call reads them as its batches.
        let input = seq_range::QueryInput {
            input_lengths: together.lengths.clone(),
            ..seq_range::QueryInput::whole(&together.records)
        };
        assert_eq!(input.batches(1).len(), together.starts.len());
        // Those from a batch that fails on wait; those read as NCBI reads them have one reading.
        let two_pairs = Together::of((&base, &ahead), (0, 4), 1);
        assert_eq!(two_pairs.starts.len(), 4 + 2 * added);
        let read_through = Together::of((&base, &ahead), (records.len(), usize::MAX), 1);
        assert_eq!(read_through.starts.len(), records.len());
    }
}

// Review RVPPOC N1 (rows `db.ppn.*.ginameoff.*`): a query that repeats the first by its Seq-loc id,
// the gi, and is the first with the handle of its other id. The first query's report looks that id
// up, so its find is expected, by the query's own ids and not by those of the record that its view
// shows; read by it, the run is the same, and nothing more is searched.
#[test]
fn a_find_of_an_id_beside_a_repeated_gi_is_expected() {
    let records = records(
        ">gi|77|gb|KCX00001.1|NAME a\nMKVLWDERSTMKVLWD\n>gi|77|gb|KCX00001.1| b\nMKVLWDERST\n",
    );
    let base = read_run(&records, 1, &[]);
    let finds = expected(&base, base.searched());
    assert_eq!(finds.len(), 1);
    assert_eq!(finds[0].query, 0);
    let ahead = read_run(&records, 1, &finds);
    let scopes = ahead.batches.query_scopes.as_ref().unwrap();
    assert!(scopes.reads_by(&finds) && expected(&ahead, ahead.searched()).is_empty());
    for (read, again) in base.searched().iter().zip(ahead.searched()) {
        assert_eq!(read.seq(), again.seq());
        assert_eq!(read.title, again.title);
    }
    let together = Together::of((&base, &ahead), (0, usize::MAX), 1);
    assert_eq!(together.starts.len(), 2);
}

// The redo and the query split read all of a batch's queries: a query read otherwise makes its
// batch another one.
#[test]
fn a_batch_with_a_query_read_otherwise_is_another_batch() {
    let pair = pairs(1, |own| own.to_string(), |_| "DDDDDDDDDD".to_string());
    let records = records(&format!("{pair}>lcl|last c\nWWWWWWWWWW\n"));
    // The first query fills a batch, the two others the next.
    let base = read_run(&records, 20, &[]);
    let ahead = read_run(&records, 20, &expected(&base, &records));
    let together = Together::of((&base, &base), (0, usize::MAX), 20);
    let (homes, end) = together.homes(&ahead, usize::MAX);
    assert_eq!(end, 1);
    // The first query read again fills its batch alone: the last query is a batch of its own.
    assert_eq!((homes[0], homes[1]), (Some(0), None));
    assert_eq!(
        homes[2],
        Some(2),
        "its own letters tell its hits before the search"
    );
}

// Fuzz `f2` 526 of the item: the first walk told a find, by which LOSAT refuses the run before its
// first report (two types of one accession's prefix); that walk told none, whose reading led to the
// first one again, without end.
#[test]
fn walks_that_a_refusal_leads_back_end_in_it() {
    let own = |letters: &str| letters.to_string();
    let records = records(&pairs(2, own, own));
    let finds = expected(&read_run(&records, 1, &[]), &records);
    assert_eq!(finds.len(), 2);
    let refused = || Some(anyhow::anyhow!("refused"));
    let mut walks = Walks::default();
    let told = walks.next(Vec::new(), (finds.clone(), None)).unwrap();
    assert_eq!(told, finds);
    let ended = walks.next(told, (Vec::new(), refused())).unwrap_err();
    assert_eq!(ended.to_string(), "refused");
    // A walk that a refusal ended tells another reading: the refusal may not be that one's.
    let mut walks = Walks::default();
    let told = walks.next(Vec::new(), (finds[..1].to_vec(), refused()));
    let told = walks.next(told.unwrap(), (finds.clone(), None));
    assert_eq!(told.unwrap(), finds);
}
