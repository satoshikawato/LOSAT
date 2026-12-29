use super::super::{
    none_loaded, BatchCount, DustAsks, EarlierQuery, QueryScopeSpan, QueryScopes, RepeatQuery,
    ScopeSubjects, ToldLines,
};
use crate::blastinput::fasta_reader::FastaRecord;
use crate::report::query_bioseq::HolderRecord;

fn nucleotides(fasta: &[u8]) -> Vec<FastaRecord> {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    let config = ReaderConfig::query("BLASTN", false, false).with_parse_deflines(true);
    let mut source = FastaInputSource::from_bytes(fasta, config);
    read_all(&mut source, &mut |_| Ok(())).unwrap()
}

/// DUST's stand-in: it masks a run of four A.
fn masks(letters: &[u8]) -> bool {
    letters.windows(4).any(|four| four == b"AAAA")
}

/// Whether the range of a run skips the record `record`: one of the title `skipped`.
fn skips(record: &FastaRecord) -> bool {
    record.title == b"skipped"
}

/// Reads the batches `batches` as BLASTN's loop does: the letters that its reader counts of each
/// record, and the refusal of a batch.
fn read(scopes: &mut QueryScopes, batches: &[Vec<FastaRecord>]) -> (Vec<usize>, Option<String>) {
    let (letters, refusal, _) = read_batches(scopes, batches, (false, false));
    (letters, refusal)
}

/// `read` with the warnings of NCBI's scope, `requested` in a run that writes each batch's request
/// before its set-up, `archive` in one that writes the BLAST archive.
fn read_batches(
    scopes: &mut QueryScopes,
    batches: &[Vec<FastaRecord>],
    asks: (bool, bool),
) -> (Vec<usize>, Option<String>, String) {
    read_beside(scopes, (&[], None), batches, asks)
}

/// `read_batches` of a run whose `-subject` records are `subjects`. `hits`: those that the reports
/// of each query, in the tables, show; `None` in a run that tells the scopes of none.
fn read_beside(
    scopes: &mut QueryScopes,
    (subjects, hits): (&[FastaRecord], Option<&[&[u32]]>),
    batches: &[Vec<FastaRecord>],
    (requested, archive): (bool, bool),
) -> (Vec<usize>, Option<String>, String) {
    use crate::report::lookup_order::{CallShape, Lookups};
    use crate::seqid::id_scope::{IdScope, RecordMark};
    let queries: Vec<&FastaRecord> = batches.iter().flatten().collect();
    let id_scope = IdScope::new();
    let of_role = |record: &FastaRecord, role: &str| {
        let mark = RecordMark::new(&record.title, false, record.seq(), std::iter::empty());
        id_scope.add_record(&record.believed().unwrap().ids, Some(mark), role);
    };
    queries.iter().for_each(|record| of_role(record, "query"));
    subjects
        .iter()
        .for_each(|record| of_role(record, "subject"));
    let shape = CallShape {
        subject: true,
        iterative: false,
        archive_after_prefetch: false,
        sorted: false,
    };
    let orders = hits.map_or_else(Vec::new, |_| vec![Lookups::of(6, shape)]);
    let mut warnings = Vec::new();
    let earlier = |wanted: &[usize], masked: &dyn Fn(&[u8]) -> bool| {
        let query = |&record: &usize| EarlierQuery::of(queries.get(record)?, masked);
        wanted.iter().map(query).collect::<Vec<_>>()
    };
    let asks = DustAsks {
        masks: Some(&masks),
        masks_wait: true,
        requested,
        archive,
        earlier: &earlier,
        subjects: ScopeSubjects::of(subjects),
        id_scope: Some(&id_scope),
        orders: &orders,
        loaded: &none_loaded,
    };
    let believed = |record: usize| queries[record].believed_shared();
    scopes.open_log(&asks, &believed, (queries.len(), 0));
    let mut count = BatchCount::of(Some(&*scopes)).unwrap();
    let mut letters = Vec::new();
    let mut first = 0;
    let mut before = 0..0;
    for batch in batches {
        if let Some(hits) = hits.filter(|_| !before.is_empty()) {
            let lines = ToldLines {
                descriptions: 500,
                alignments: 250,
                sorted: false,
            };
            let queries = before.map(|query| (query, hits[query].to_vec()));
            let told = scopes.told_results(queries, None, lines, (None, 1));
            warnings.extend(scopes.tell_reports(&asks, &[told]).unwrap());
        }
        letters.extend(scopes.count_dusted(&mut count, &asks, |count, scopes| {
            let mut letters = Vec::new();
            for record in batch {
                letters.push(count.count(
                    record.believed(),
                    record.seq().len(),
                    skips(record),
                    scopes.run_scope(),
                ));
            }
            letters
        }));
        let mut counted = count.take_counted();
        count.end_batch();
        let skipped: Vec<bool> = batch.iter().map(skips).collect();
        warnings.extend(scopes.bind_dusted(&mut counted, batch, &skipped, &asks));
        if let Err(refusal) = scopes.add_counted_batch(batch, &skipped, first, Some(counted)) {
            let warnings = String::from_utf8(warnings).unwrap();
            return (letters, Some(refusal.to_string()), warnings);
        }
        let start = first;
        first += skipped.iter().filter(|&&skips| !skips).count();
        before = start..first;
    }
    (letters, None, String::from_utf8(warnings).unwrap())
}

/// NCBI's warning, in LOSAT's words, of the id `id` that the Bioseq `asks` shares with the Bioseq
/// `held`.
fn warning(asks: &str, id: &str, held: &str) -> String {
    format!(
        "Warning: (1202.17) [blastn] Seq-id synonyms: Bioseq[{asks}]: id {id} is resolved to \
         another Bioseq[{held}]\n"
    )
}

fn id(text: &str) -> crate::seqid::ParsedSeqId {
    let records = nucleotides(format!(">{text} x\nACGT\n").as_bytes());
    records[0].believed().unwrap().best.clone()
}

fn repeat_of(first_input: usize, first_length: usize) -> RepeatQuery {
    RepeatQuery {
        past_end: None,
        first_input,
        first_length,
    }
}

// Line RG-XT item pp-names-distinct-bioseq, review RVPPNW G1 (rows `db.ppn.bn.dust*`; NCBI BLAST+
// 2.17.0's answer in each pair): in one batch, a query that shares the accession and version of
// one before it whose letters DUST masks is that one's repeat, whatever their names, in either
// scope span; of another tree or version, or where DUST masks neither, it is itself; where DUST
// masks the later one alone, it is itself too, and NCBI writes a warning.
#[test]
fn a_query_of_one_accession_is_a_repeat_of_the_one_before_that_dust_masks() {
    for (first, second, dusted, expected) in [
        (
            "gb|ZZZ91010.1|KCNA",
            "gb|ZZZ91010.1|",
            [true, false],
            Some(true),
        ),
        (
            "gb|ZZZ91010.1|KCNA",
            "gb|ZZZ91010.1|KCNB",
            [true, false],
            Some(true),
        ),
        (
            "gb|ZZZ91010.1|",
            "gb|ZZZ91010.1|KCNA",
            [true, false],
            Some(true),
        ),
        (
            "gb|ZZZ91010.1|KCNA",
            "emb|ZZZ91010.1|KCNA",
            [true, true],
            Some(true),
        ),
        (
            "gb|ZZZ91010.1|KCNA",
            "gb|ZZZ91010.1|",
            [false, false],
            Some(false),
        ),
        (
            "gb|ZZZ91010.1|",
            "ref|ZZZ91010.1|",
            [true, true],
            Some(false),
        ),
        (
            "gb|ZZZ91010.1|KCNA",
            "gb|ZZZ91010.2|",
            [true, true],
            Some(false),
        ),
        ("gb|ZZZ91010.1|KCNA", "gb|ZZZ91010.1|", [false, true], None),
        ("gb|ZZZ91010.1|", "gb|ZZZ91010.1|KCNA", [false, true], None),
    ] {
        let letters = |dusted: bool| if dusted { "ACGTAAAACG" } else { "ACGTACGTCG" };
        let fasta = format!(
            ">{first} a\n{}\n>{second} b\n{}\n",
            letters(dusted[0]),
            &letters(dusted[1])[..9]
        );
        let batch = nucleotides(fasta.as_bytes());
        for span in [QueryScopeSpan::Batch, QueryScopeSpan::Run] {
            let mut scopes = QueryScopes::new(span, "BLASTN");
            // The archive of a scope of the run is refused with a line (`Texts::exact`).
            let archive = span == QueryScopeSpan::Batch;
            let (counted, refusal, warnings) =
                read_batches(&mut scopes, std::slice::from_ref(&batch), (false, archive));
            assert_eq!(counted, [10, 9], "the reader looks no id up: {second}");
            assert_eq!(refusal, None, "{first} {second} {span:?}");
            // An id without its name is a handle that exists, then a synonym of its own.
            let lines = match expected {
                Some(_) => 0,
                None => 1 + usize::from(second.ends_with("KCNA")),
            };
            assert_eq!(warnings, warning(second, first, first).repeat(lines));
            let repeats = expected.unwrap_or(false);
            assert_eq!(
                QueryScopes::repeats_in(Some(&scopes), 0..2),
                repeats.then_some((1, repeat_of(0, 10))).as_slice(),
                "{first} {second} {span:?}"
            );
            // The reports take the first query for a sequence of either id, and a masked one
            // that is no repeat for its own, where DUST was asked (one version).
            let bound = if repeats {
                Some(0)
            } else {
                (dusted[1] && !second.ends_with(".2|")).then_some(1)
            };
            let bound = bound.map(HolderRecord::Searched);
            assert_eq!(scopes.dust_bound((1, 1), &id(second)), bound, "{second}");
        }
    }
}

// #2186 joined with #2244: DUST's bind is of a record of the scope, the reports ask for the searched
// query, which the records that a `-query_loc` range skips before it leave behind: in the batch that
// binds the id, by the batch's scope and by the run's, and for a later batch.
#[test]
fn a_query_that_dust_bound_an_id_to_goes_by_its_number_among_the_searched_ones() {
    let first = b">lcl|s0 skipped\nAC\n>lcl|o o\nACGT\n>lcl|s1 skipped\nAC\n\
        >gb|ZZZ91010.1|KCNA a\nACGTAAAACG\n>gb|ZZZ91010.1|KCNB b\nACGTACGTC\n";
    let batches = [
        nucleotides(b">lcl|s2 skipped\nAC\n>lcl|p p\nACGT\n"),
        nucleotides(first),
        nucleotides(b">lcl|s3 skipped\nAC\n>lcl|q q\nACGT\n"),
    ];
    let bare = id("gb|ZZZ91010.1|");
    for span in [QueryScopeSpan::Batch, QueryScopeSpan::Run] {
        let mut scopes = QueryScopes::new(span, "BLASTN").with_batch_starts(true);
        assert_eq!(read(&mut scopes, &batches).1, None);
        let bound = Some(HolderRecord::Searched(2));
        for query in 1..4 {
            assert_eq!(scopes.dust_bound((query, query), &bare), bound, "{span:?}");
            assert_eq!(scopes.dust_bound_in_batch(query, &bare), bound, "{span:?}");
        }
        assert_eq!(scopes.dust_bound((0, 0), &bare), None, "{span:?}");
        // By the run's scope alone, for the later batch's report.
        let later = bound.filter(|_| span == QueryScopeSpan::Run);
        assert_eq!(scopes.dust_bound((4, 4), &bare), later, "{span:?}");
        assert_eq!(scopes.dust_bound_in_batch(4, &bare), None, "{span:?}");
    }
}

// Review RVD2 V10 (rows `db.ppn.bn.dustvers*`): two versions of one accession, where the handle of the
// accession alone exists by another accession's, whichever record comes first: DUST binds it to the
// first query that it masks, which NCBI's walk of the handles (the higher version) need not be.
#[test]
fn dust_binds_an_accession_alone_to_the_version_that_it_masks() {
    let (other, two, one) = (
        ">gb|ZZZ55555| t\nACGT\n",
        ">gb|ZZZ91010.2| b\nACGTACGTC\n",
        ">gb|ZZZ91010.1| a\nACGTAAAACG\n",
    );
    let bare = id("gb|ZZZ91010|");
    for span in [QueryScopeSpan::Batch, QueryScopeSpan::Run] {
        for (records, bound) in [
            ([other, two, one], Some(2)),
            ([two, one, other], Some(1)),
            ([">lcl|o t\nACGT\n", two, one], None),
            ([other, two, ">gb|ZZZ91010.1| a\nACGTACGT\n"], None),
        ] {
            let batch = nucleotides(records.concat().as_bytes());
            let mut scopes = QueryScopes::new(span, "BLASTN").with_batch_starts(true);
            assert_eq!(read(&mut scopes, &[batch]).1, None);
            let bound = bound.map(HolderRecord::Searched);
            assert_eq!(scopes.dust_bound((0, 0), &bare), bound, "{records:?}");
        }
    }
    // Both masked: the first keeps it, and NCBI warns of the second.
    let two = ">gb|ZZZ91010.2| b\nACGTAAAAC\n";
    let batch = nucleotides([other, two, one].concat().as_bytes());
    let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTN").with_batch_starts(true);
    let (_, refusal, warnings) = read_batches(&mut scopes, &[batch], (false, false));
    assert_eq!(refusal, None);
    let bound = Some(HolderRecord::Searched(1));
    assert_eq!(scopes.dust_bound((0, 0), &bare), bound);
    let failed = warning("gb|ZZZ91010.1|", "gb|ZZZ91010|", "gb|ZZZ91010.2|");
    assert_eq!(warnings, failed);
    // A `-subject` record's id of another accession alone makes the handle too, for each batch.
    let batches = || [two, one].map(|query| nucleotides(query.as_bytes()));
    for (subject, failed) in [
        (">gb|ZZZ55555| s\nACGT\n", &failed[..]),
        (">lcl|o s\nACGT\n", ""),
    ] {
        let subjects = nucleotides(subject.as_bytes());
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN").with_batch_starts(true);
        let (_, refusal, warnings) =
            read_beside(&mut scopes, (&subjects, None), &batches(), (false, false));
        assert_eq!((refusal, &warnings[..]), (None, failed), "{subject}");
    }
}

// The queries of which the scope asks after the batch's reports whether DUST masks them, as the
// search's masks tell it, or DUST read again as the next batch is read.
#[test]
fn the_search_tells_the_masks_of_the_queries_of_a_subject_record() {
    let subjects = nucleotides(b">gb|ZZZ91010.1|KCNB s\nACGTACGT\n");
    let batch = nucleotides(b">gb|ZZZ91010.1|KCNA a\nACGTAAAACG\n>lcl|o o\nACGT\n");
    let named = id("gb|ZZZ91010.1|KCNB");
    let told = (&subjects[..], Some(&[&[][..]; 2][..]));
    for masked in [true, false] {
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN").with_batch_starts(true);
        let batches = [batch.clone()];
        assert_eq!(
            read_beside(&mut scopes, told, &batches, (false, false)).1,
            None
        );
        assert!(scopes.defers());
        assert!(!scopes.dust_may_bind(&named));
        scopes.ask_deferred(|record| masked && record == 0);
        assert!(!scopes.defers());
        assert_eq!(scopes.dust_may_bind(&named), masked);
    }
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN").with_batch_starts(true);
    let batches = [batch, nucleotides(b">lcl|p p\nACGT\n")];
    assert_eq!(
        read_beside(&mut scopes, told, &batches, (false, false)).1,
        None
    );
    assert!(scopes.dust_may_bind(&named));
}

// Review RVPPNY H1: the request of `-export_search_strategy` looks each query's id up before DUST
// does, so a query that DUST would bind is its own record, and NCBI writes the warning.
#[test]
fn a_request_resolves_the_queries_before_dust_binds_them() {
    let batch = nucleotides(
        b">gb|ZZZ91010.1|KCNA a\nACGTAAAACG\n>gb|ZZZ91010.1| b\nACGTACGTC\n>lcl|o\nACGT\n",
    );
    let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTN");
    let (_, refusal, warnings) =
        read_batches(&mut scopes, std::slice::from_ref(&batch), (true, false));
    assert_eq!(refusal, None);
    let line = warning("gb|ZZZ91010.1|KCNA", "gb|ZZZ91010.1|", "gb|ZZZ91010.1|");
    assert_eq!(warnings, line.repeat(2));
    assert!(QueryScopes::repeats_in(Some(&scopes), 0..3).is_empty());
}

// The same scope in a later batch, which only outfmt 5 and `-subject` keep: the reader finds the
// masked query for the id without its name, and counts the later query by its letters; a query of
// another name is itself, as its handle did not exist when DUST asked for the synonyms.
#[test]
fn a_later_batchs_query_is_a_repeat_of_the_masked_one_whose_id_without_a_name_it_has() {
    let batches = |second: &str, first_letters: &str| {
        let first = format!(">gb|ZZZ91010.1|KCNA a\n{first_letters}\n>lcl|o\nACGT\n");
        let later = format!(">{second} b\nACGTACG\n");
        [nucleotides(first.as_bytes()), nucleotides(later.as_bytes())]
    };
    for (second, letters, repeats) in [
        ("gb|ZZZ91010.1|", "ACGTAAAACG", true),
        ("gb|ZZZ91010.1|", "ACGTACGTCG", false),
        ("gb|ZZZ91010.1|KCNB", "ACGTAAAACG", false),
    ] {
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN").with_batch_starts(true);
        let (counted, refusal) = read(&mut scopes, &batches(second, letters));
        assert_eq!(refusal, None);
        assert_eq!(counted, [10, 4, if repeats { 10 } else { 7 }], "{second}");
        assert_eq!(
            QueryScopes::repeats_in(Some(&scopes), 0..3),
            repeats.then_some((2, repeat_of(0, 10))).as_slice(),
            "{second} {letters}"
        );
        let bare = id("gb|ZZZ91010.1|");
        // The id without a name is the masked query's, whatever the later one is.
        let masked = letters == "ACGTAAAACG";
        let bound = masked.then_some(HolderRecord::Searched(0));
        assert_eq!(scopes.dust_bound((2, 2), &bare), bound);
        // A scope of one batch forgets the first query.
        let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTN");
        let (counted, refusal) = read(&mut scopes, &batches(second, letters));
        assert_eq!((counted, refusal), (vec![10, 4, 7], None));
        assert!(QueryScopes::repeats_in(Some(&scopes), 0..3).is_empty());
    }
    // A query that DUST bound in its own batch stays bound: a later one of its id is the masked
    // one's repeat, not its own.
    let pair =
        nucleotides(b">gb|ZZZ91010.1|KCNA a\nACGTAAAACG\n>gb|ZZZ91010.1|KCNB b\nACGTACGTC\n");
    let later = nucleotides(b">gb|ZZZ91010.1|KCNB c\nACGTAC\n");
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN").with_batch_starts(true);
    let (counted, refusal) = read(&mut scopes, &[pair, later]);
    assert_eq!((counted, refusal), (vec![10, 9, 10], None));
    assert_eq!(
        QueryScopes::repeats_in(Some(&scopes), 0..3),
        [(1, repeat_of(0, 10)), (2, repeat_of(0, 10))]
    );
    // DUST masks the later batch's query of another name: the earlier one's handle is its own.
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN");
    let masked = nucleotides(b">gb|ZZZ91010.1|KCNB b\nACGTAAAACG\n");
    let [first, _] = batches("lcl|x", "ACGTACGTCG");
    let (_, refusal, warnings) =
        read_batches(&mut scopes, &[first, masked.clone()], (false, false));
    let line = warning(
        "gb|ZZZ91010.1|KCNB",
        "gb|ZZZ91010.1|KCNA",
        "gb|ZZZ91010.1|KCNA",
    );
    assert_eq!((refusal, warnings), (None, line));
    // The earlier one masked too: its id without its name, which packs, comes first in the set.
    let first = nucleotides(b">gb|ZZZ91010.1|KCNA a\nACGTAAAACG\n");
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN").with_batch_starts(true);
    let (_, refusal, warnings) =
        read_batches(&mut scopes, &[first, masked.clone()], (false, false));
    let line = |id| warning("gb|ZZZ91010.1|KCNB", id, "gb|ZZZ91010.1|KCNA");
    let nameless = line("gb|ZZZ91010.1|");
    let lines = nameless.clone() + &line("gb|ZZZ91010.1|KCNA") + &nameless;
    assert_eq!((refusal, warnings), (None, lines));
    // An unnamed query, then the masked one of a name: a later unnamed one is the first's repeat.
    let plain = |letters: &str| nucleotides(format!(">gb|ZZZ91010.1| a\n{letters}\n").as_bytes());
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN").with_batch_starts(true);
    let run = [plain("ACGTACG"), masked, plain("ACGTA")];
    let (_, refusal, warnings) = read_batches(&mut scopes, &run, (false, false));
    let line = warning("gb|ZZZ91010.1|KCNB", "gb|ZZZ91010.1|", "gb|ZZZ91010.1|");
    assert_eq!((refusal, warnings), (None, line.repeat(2)));
    assert_eq!(
        QueryScopes::repeats_in(Some(&scopes), 0..3),
        [(2, repeat_of(0, 7))]
    );
    // The archive holds the lines on standard output, where the text of a handle may be that of a
    // `-subject` record's id (NCBI BLAST+ 2.17.0: `emb|ZZZ91010.1|` for the query `gb|ZZZ91010.1|`
    // beside the record `emb|ZZZ91011.1|`), which the scope of the run does not know.
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN");
    let (_, refusal, _) = read_batches(&mut scopes, &run, (false, true));
    assert!(refusal.is_some_and(|text| text.contains("a warning of its scope")));
}

// Review RVPPNY H3: the order of the warnings of several handles that do not pack is not NCBI's
// for certain, and neither is an archive that holds them; nor what became of an id that no report
// or set-up surely looked up.
#[test]
fn an_archive_of_warnings_in_no_sure_order_is_refused() {
    let batch = nucleotides(
        b">gb|ZZZ91010.1|A a\nACGT\n>gb|ZZZ91010.1|B b\nACGT\n>gb|ZZZ91010.1|C c\nACGTAAAACG\n",
    );
    for archive in [false, true] {
        let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTN");
        let batches = std::slice::from_ref(&batch);
        let (_, refusal, warnings) = read_batches(&mut scopes, batches, (false, archive));
        let line = |held: &str| warning("gb|ZZZ91010.1|C", held, held);
        let lines = line("gb|ZZZ91010.1|A") + &line("gb|ZZZ91010.1|B");
        match archive {
            false => assert_eq!((refusal, warnings), (None, lines)),
            true => assert!(refusal.is_some_and(|text| text.contains("a warning of its scope"))),
        }
    }
    let later = nucleotides(b">gb|ZZZ91010.1|B b\nACGTAAAACG\n");
    let first = nucleotides(b">gi|7|gb|ZZZ91010.1|A a\nACGT\n");
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN");
    let (_, refusal) = read(&mut scopes, &[first, later]);
    assert!(refusal.is_some_and(|text| text.contains("a warning of its scope")));
}

// Review RVPPOC N2: every line that NCBI writes, with NCBI's text. The id without its name that one
// query's synonyms made is a handle that the next one's ids match; a handle's text has the type,
// and in the set of an id's matches the letter case, of the id that made its info.
#[test]
fn the_warnings_have_each_handle_with_the_text_of_the_id_that_made_it() {
    let lines_of = |fasta: &[u8], asks: (bool, bool)| {
        let batch = nucleotides(fasta);
        let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTN");
        let (_, refusal, warnings) = read_batches(&mut scopes, std::slice::from_ref(&batch), asks);
        (refusal.is_some(), warnings)
    };
    let two = b">gb|ZZZ91010.1|C c\nACGTAAAACG\n>gb|ZZZ91010.1|A a\nACGTAAAACG\n";
    let (c, a) = ("gb|ZZZ91010.1|C", "gb|ZZZ91010.1|A");
    let nameless = warning(a, "gb|ZZZ91010.1|", c);
    let lines = warning(c, a, a) + &nameless + &warning(a, c, c) + &nameless;
    assert_eq!(lines_of(two, (true, true)), (false, lines));
    let cased = b">gb|ZZZ91010.1| a\nACGT\n>gb|zzz91010.1|a b\nACGTAAAACG\n";
    let line = |id| warning("gb|zzz91010.1|a", id, "gb|ZZZ91010.1|");
    let lines = line("gb|ZZZ91010.1|") + &line("gb|zzz91010.1|");
    assert_eq!(lines_of(cased, (false, false)), (false, lines));
    let typed =
        b">gb|ZZZ91011.1| a\nACG\n>emb|ZZZ91010.1| b\nACGT\n>gb|ZZZ91010.1|A c\nACGTAAAACG\n";
    let line = warning(a, "gb|ZZZ91010.1|", "gb|ZZZ91010.1|");
    assert_eq!(lines_of(typed, (false, false)), (false, line.repeat(2)));
    // The archive holds them only where no id of the run may give a handle another text.
    for fasta in [&cased[..], typed] {
        assert!(lines_of(fasta, (false, true)).0);
    }
}

// Review RVPPOC N4: under `-query_loc` an earlier record with letters in the range was looked up, a
// skipped one was not; a handle that DUST bound to another record has that record's own text.
#[test]
fn the_warnings_know_the_earlier_batches_handles() {
    let read = |batches: &[&[u8]], range| {
        let batches: Vec<_> = batches.iter().map(|batch| nucleotides(batch)).collect();
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN").with_query_range(range);
        let (_, refusal, warnings) = read_batches(&mut scopes, &batches, (false, false));
        (refusal.is_some(), warnings)
    };
    let range = |from, to| Some(crate::blastinput::seq_range::SequenceRange { from, to });
    let later = b">gb|ZZZ91010.1|B b\nACGTAAAACG\n";
    let first = b">gb|ZZZ91010.1|A a\nACGT\n";
    let line = |id, held| warning("gb|ZZZ91010.1|B", id, held);
    let of_a = line("gb|ZZZ91010.1|A", "gb|ZZZ91010.1|A");
    assert_eq!(read(&[first, later], range(0, 9)), (false, of_a));
    assert!(read(&[first, later], range(4, 9)).0);
    let pair = b">gb|ZZZ91010.1| a\nACGTAAAACG\n>gb|ZZZ91010.1|A b\nACGT\n";
    let bare = line("gb|ZZZ91010.1|", "gb|ZZZ91010.1|");
    let lines = bare.clone() + &line("gb|ZZZ91010.1|A", "gb|ZZZ91010.1|") + &bare;
    assert_eq!(read(&[pair, later], None), (false, lines));
}

// #2186 joined with #2244, fuzz case rblans 233 (row `db.ppn.bn.subdustkept.sub.loc.b1.f6.reject`): a
// `-query_loc` range's reports tell no find of a `-subject` record, so DUST's bind of the record's id
// may come after a report that found another query for it, which NCBI keeps: the later query of the
// id is one whose reading LOSAT does not know. Without a range, or a look-up, DUST's bind stands; a
// later record that the range skips is not read (fuzz case qs2 45).
#[test]
fn dusts_bind_does_not_tell_the_reading_of_a_later_query_where_no_find_is_told() {
    let batches = |last: &'static [u8]| {
        [
            &b">gb|ZZZ91010.1|KCNA a\nACGTACGTCG\n"[..],
            b">gb|ZZZ91010.1|KCNB b\nACGTAAAACG\n",
            last,
        ]
        .map(nucleotides)
    };
    let bare = id("gb|ZZZ91010.1|");
    let range = crate::blastinput::seq_range::SequenceRange { from: 0, to: 9 };
    let (searched, skipped) = (
        batches(b">gb|ZZZ91010.1| c\nACGTACGTC\n"),
        batches(b">gb|ZZZ91010.1| skipped\nACGTACGTC\n>lcl|o d\nACGTACGTC\n"),
    );
    for (batches, range, looks_up, later) in [
        (&searched, None, true, None),
        (&searched, Some(range), true, Some(2)),
        (&searched, Some(range), false, None),
        (&skipped, Some(range), true, None),
    ] {
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN")
            .with_batch_starts(true)
            .with_query_range(range)
            .with_record_finds(true, looks_up, false);
        assert_eq!(read(&mut scopes, batches).1, None);
        let run = batches.concat();
        let best = |item: usize| Some(&run[item].believed()?.best);
        assert_eq!(scopes.later_read_by_report(&bare, &best), later);
        // DUST's own find, of an id that no report looks up, stands (fuzz case dust2 49).
        assert_eq!(scopes.later_own_handle(&bare, &best), None);
    }
}

// Handles that a `-subject` record holds, or that another accession made, exist when DUST asks for
// the synonyms of a batch's query (NCBI BLAST+ 2.17.0, `h/lead149/ST2B/p`): in the first batch each
// is the masked query from then on; past it a report may have looked the record up before, which
// the scopes know only where the reports are told: else a later query of the record's id is refused.
#[test]
fn a_later_query_is_the_masked_one_whose_synonym_existed_before_it() {
    let record = nucleotides(b">gb|ZZZ91010.1|KCNB s\nACGTT\n");
    let masked = ">gb|ZZZ91010.1|KCNA a\nACGTAAAACG\n";
    let told = |subjects: &[FastaRecord], batches: &[&str], hits: Option<&[&[u32]]>| {
        let batches: Vec<_> = (batches.iter())
            .map(|batch| nucleotides(batch.as_bytes()))
            .collect();
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN");
        let (letters, refusal, _) =
            read_beside(&mut scopes, (subjects, hits), &batches, (false, false));
        let repeats = QueryScopes::repeats_in(Some(&scopes), 0..9).to_vec();
        (letters, refusal.is_some(), repeats)
    };
    let run = |subjects: &[FastaRecord], batches: &[&str]| told(subjects, batches, None);
    let named = ">gb|ZZZ91010.1|KCNB b\nACGT\n";
    let first = |query| vec![(query, repeat_of(0, 10))];
    assert_eq!(
        run(&record, &[masked, named]),
        (vec![10, 10], false, first(1))
    );
    assert_eq!(run(&[], &[masked, named]), (vec![10, 4], false, vec![]));
    let other = ">lcl|o o\nACG\n";
    let (letters, refused, _) = run(&record, &[other, masked, named]);
    assert_eq!((letters, refused), (vec![3, 10, 4], true));
    // Told that no report showed the record, or that one did.
    let batches = [other, masked, named];
    assert_eq!(
        told(&record, &batches, Some(&[&[], &[], &[]])),
        (vec![3, 10, 10], false, vec![(2, repeat_of(1, 10))])
    );
    // The record itself then, whose letters the reader counts.
    let (letters, refused, _) = told(&record, &batches, Some(&[&[0], &[], &[]]));
    assert_eq!((letters, refused), (vec![3, 10, 5], true));
    // The accession alone is refused, whether or not another accession made its handle.
    let bare = ">gb|ZZZ91010| b\nACGT\n";
    let like = nucleotides(b">emb|ZZZ55555| s\nACGTT\n");
    for subjects in [&like[..], &[]] {
        assert!(run(subjects, &[masked, bare]).1);
    }
}

// A later query that repeats an earlier one by its GI is that one, though they share no accession,
// also where the log is made late; and the find that a report told is of a query of another tree
// (fuzz `dust3` 114 and `st2` 106 of `h/lead149/ST2B/p/blastn.plan`).
#[test]
fn the_log_holds_the_queries_that_its_records_repeat_or_were_found_as() {
    let gi = b">gi|7 a\nACGTACGTCG\n";
    let both = b">gi|7|gb|ZZZ91010.1| b\nACGTAAAACG\n";
    let own = b">gb|ZZZ91010.1| c\nACGTC\n";
    let named = b">gb|ZZZ91010.1|KCNA d\nACGTAAAA\n";
    let run = [&gi[..], own, both, named].map(nucleotides);
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN");
    let (_, refusal, warnings) = read_batches(&mut scopes, &run, (false, false));
    let line = warning("gb|ZZZ91010.1|KCNA", "gb|ZZZ91010.1|", "gb|ZZZ91010.1|");
    assert_eq!((refusal, warnings), (None, line.repeat(2)));
    assert_eq!(
        QueryScopes::repeats_in(Some(&scopes), 0..4),
        [(2, repeat_of(0, 10))]
    );
    // The GI alone and the pair in one batch.
    let pair = nucleotides(&[&own[..], gi, both].concat());
    let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTN");
    let (_, refusal, _) = read_batches(&mut scopes, &[pair], (false, false));
    assert_eq!(refusal, None);
    assert_eq!(
        QueryScopes::repeats_in(Some(&scopes), 0..3),
        [(2, repeat_of(1, 10))]
    );
    // `ref|X.1|`, which a report took for a sequence `gb|X.1|`, then a masked query of that one.
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN");
    let mut handle = Vec::new();
    crate::seqid::relation::query_handle_into(&id("gb|ZZZ91010.1|"), &mut handle);
    scopes.keep_finds(vec![super::super::KeptFind { handle, query: 0 }]);
    let run = [b">ref|ZZZ91010.1| a\nACGT\n", &named[..]].map(nucleotides);
    let (_, refusal, warnings) = read_batches(&mut scopes, &run, (false, false));
    let line = warning("gb|ZZZ91010.1|KCNA", "gb|ZZZ91010.1|", "ref|ZZZ91010.1|");
    assert_eq!((refusal, warnings), (None, line.repeat(2)));
}

// Review RVS2: in a scope with an id of an accession alone, a repeat of a query's version is no
// second version: such a run (each query twice) has no log.
#[test]
fn a_repeat_of_one_version_makes_no_log() {
    let logs = |fastas: &[&str]| {
        let batches: Vec<_> = (fastas.iter())
            .map(|fasta| nucleotides(fasta.as_bytes()))
            .collect();
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN").with_batch_starts(true);
        assert_eq!(read(&mut scopes, &batches).1, None);
        scopes.adding.log.is_some()
    };
    let alone = ">gb|ZZZ55555| o\nACGT\n";
    let one = ">gb|ZZZ91010.1| a\nACGTAAAACG\n";
    let two = ">gb|ZZZ91010.2| b\nACGTAAAAC\n";
    let other = ">gb|ZZZ91011.1| c\nACGT\n";
    assert!(!logs(&[alone, one, one, other, one]));
    assert!(!logs(&[one, two, other]));
    assert!(logs(&[alone, one, one, two]));
    assert!(logs(&[one, two, alone, one]));
}

// Review RVS4 COST: ids of an accession with and without a version, of no accession that two queries
// share, make no log and no question of the versions, whatever tells the queries' ids.
#[test]
fn ids_of_both_forms_alone_make_no_log() {
    let run = |ids: &[&str]| {
        let fasta = |id: &&str| nucleotides(format!(">{id} t\nACGTAAAACG\n").as_bytes());
        ids.iter().map(fasta).collect::<Vec<_>>()
    };
    let apart = run(&["gb|ZZZ91010.1|", "gb|ZZZ55555|", "gb|ZZZ91011.2|"]);
    let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTN").with_batch_starts(true);
    let found = read_beside(&mut scopes, (&[], None), &apart, (false, false));
    assert_eq!(found.1, None);
    assert!(scopes.adding.log.is_none());
    let whole = |ids: &[&str]| {
        QueryScopes::new(QueryScopeSpan::Run, "BLASTN").with_whole_run_of(&run(ids).concat())
    };
    let scopes = whole(&["gb|ZZZ91010.1|", "gb|ZZZ55555|", "gb|ZZZ91011.2|"]);
    assert_eq!(
        (scopes.whole_run_shares, scopes.logs_from_start),
        (Some(false), false)
    );
    for shared in ["gb|ZZZ55555.1|", "gb|ZZZ91010|KCNA", "gb|ZZZ91010.3|"] {
        assert!(whole(&["gb|ZZZ91010.1|", "gb|ZZZ55555|", shared]).logs_from_start);
    }
}

// Review RVS5 H1 and H6: what the batches before left of a versionless id makes the handle of each
// accession alone, which DUST binds to the first masked query; the archive beside another format,
// or SAM, did not leave the same, so that LOSAT does not know the bind, and a report that asks for
// that handle refuses, not the batch.
#[test]
fn a_handle_that_the_formats_left_otherwise_is_not_known_to_the_reports() {
    use crate::report::lookup_order::{CallShape, Lookups};
    let batch = nucleotides(b">gb|ZZZ91010.1| a\nACGTAAAACG\n>gb|ZZZ91010.2| b\nACGTAAAACC\n");
    let (alone, bare) = (id("gb|ZZZ55555|"), id("gb|ZZZ91010|"));
    let run = |outfmts: &[i32], left: Option<bool>| {
        let shape = CallShape {
            subject: false,
            iterative: false,
            archive_after_prefetch: false,
            sorted: false,
        };
        let orders: Vec<_> = (outfmts.iter())
            .map(|&outfmt| Lookups::of(outfmt, shape))
            .collect();
        let asks = DustAsks {
            masks: Some(&masks),
            masks_wait: true,
            requested: false,
            archive: outfmts.contains(&11),
            earlier: &|_, _| Vec::new(),
            subjects: ScopeSubjects::of(&[]),
            id_scope: None,
            orders: &orders,
            loaded: &|give| {
                left.iter().for_each(|&sure| give(&alone, sure));
            },
        };
        let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTN");
        let mut count = BatchCount::of(Some(&scopes)).unwrap();
        for record in &batch {
            count.count(record.believed(), record.seq().len(), false, None);
        }
        let mut counted = count.take_counted();
        count.end_batch();
        let skipped = [false; 2];
        scopes.bind_dusted(&mut counted, &batch, &skipped, &asks);
        let added = scopes.add_counted_batch(&batch, &skipped, 0, Some(counted));
        added.unwrap();
        (
            scopes.dust_bound((1, 0), &bare),
            scopes.dust_unsure(1, &bare),
        )
    };
    let first = Some(HolderRecord::Searched(0));
    assert_eq!(run(&[6], Some(true)), (first, false));
    assert_eq!(run(&[17], Some(true)), (first, false));
    assert_eq!(run(&[6], None), (None, false));
    assert_eq!(run(&[6], Some(false)), (None, true));
    for outfmts in [[11, 6], [6, 17]] {
        assert_eq!(run(&outfmts, Some(true)), (None, true));
    }
}
