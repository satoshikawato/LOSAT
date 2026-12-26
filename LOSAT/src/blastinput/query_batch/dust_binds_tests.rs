use super::super::{BatchCount, QueryScopeSpan, QueryScopes, RepeatQuery};
use crate::blastinput::fasta_reader::FastaRecord;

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

/// Reads the batches `batches` as BLASTN's loop does: the letters that its reader counts of each
/// record, and the refusal of a batch.
fn read(scopes: &mut QueryScopes, batches: &[Vec<FastaRecord>]) -> (Vec<usize>, Option<String>) {
    read_batches(scopes, batches, false)
}

/// `read`, with `requested` in a run that writes each batch's request before its set-up.
fn read_batches(
    scopes: &mut QueryScopes,
    batches: &[Vec<FastaRecord>],
    requested: bool,
) -> (Vec<usize>, Option<String>) {
    let mut count = BatchCount::of(Some(&*scopes)).unwrap();
    let mut letters = Vec::new();
    let mut first = 0;
    for batch in batches {
        for record in batch {
            letters.push(count.count(
                record.believed(),
                record.seq().len(),
                false,
                scopes.run_scope(),
            ));
        }
        let mut counted = count.take_counted();
        count.end_batch();
        let skipped = vec![false; batch.len()];
        scopes.bind_dusted(&mut counted, batch, &skipped, first, (&masks, requested));
        if let Err(refusal) = scopes.add_counted_batch(batch, &skipped, first, Some(counted)) {
            return (letters, Some(refusal.to_string()));
        }
        for (at, record) in batch.iter().enumerate() {
            if QueryScopes::repeat(Some(&*scopes), first + at).is_none() {
                scopes.note_dusted(first + at, record, |_| masks(record.seq()));
            }
        }
        first += batch.len();
    }
    (letters, None)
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
// masks the later one alone, NCBI writes a warning, which LOSAT refuses.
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
            let (counted, refusal) = read(&mut scopes, std::slice::from_ref(&batch));
            assert_eq!(counted, [10, 9], "the reader looks no id up: {second}");
            let Some(repeats) = expected else {
                let refusal = refusal.expect("a warning of NCBI's scope");
                assert!(
                    refusal.contains("writes a warning of its scope"),
                    "{refusal}"
                );
                continue;
            };
            assert_eq!(refusal, None, "{first} {second} {span:?}");
            assert_eq!(
                QueryScopes::repeats_in(Some(&scopes), 0..2),
                repeats.then_some((1, repeat_of(0, 10))).as_slice(),
                "{first} {second} {span:?}"
            );
            // The reports take the first query for a sequence of either id, and a masked one
            // that is no repeat for its own.
            let bound = if repeats {
                Some(0)
            } else {
                dusted[1].then_some(1)
            };
            assert_eq!(scopes.dust_bound((1, 1), &id(second)), bound, "{second}");
        }
    }
}

// Review RVPPNY H1: the request of `-export_search_strategy` looks each query's id up before DUST
// does, so a query that DUST would bind is its own record, and NCBI writes the warning.
#[test]
fn a_request_resolves_the_queries_before_dust_binds_them() {
    let batch = nucleotides(
        b">gb|ZZZ91010.1|KCNA a\nACGTAAAACG\n>gb|ZZZ91010.1| b\nACGTACGTC\n>lcl|o\nACGT\n",
    );
    let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTN");
    let (_, refusal) = read_batches(&mut scopes, std::slice::from_ref(&batch), true);
    assert!(refusal.is_some_and(|refusal| refusal.contains("writes a warning of its scope")));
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
        assert_eq!(scopes.dust_bound((2, 2), &bare), masked.then_some(0));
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
    let (_, refusal) = read(&mut scopes, &[first, masked]);
    assert!(refusal.is_some_and(|refusal| refusal.contains("writes a warning of its scope")));
}
