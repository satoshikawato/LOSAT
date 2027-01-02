//! Which formats of a call have a run of their own (`OwnRuns::new`).

use super::*;

fn reads(outfmt: i32, copies: CopyReads) -> (AloneReads, RowReads) {
    let batches = PrefetchFormat::of(outfmt, false);
    let rows = RowReads {
        fetch: SubjectFetch::Every,
        lookups: RowLookups::None,
        pairwise: matches!(outfmt, 0..=4),
    };
    (AloneReads { batches, copies }, rows)
}

/// The formats of a run of their own, and whether each prefetches by the other answer.
fn own(formats: &[(AloneReads, RowReads)]) -> Vec<(usize, bool)> {
    let runs = OwnRuns::new(formats.iter().copied());
    for format in 0..formats.len() {
        let own = runs.each().any(|own| own.format == format);
        assert_eq!(runs.own_run(format), own.then_some(format));
    }
    (runs.each())
        .map(|own| (own.format, own.other_batches))
        .collect()
}

#[test]
fn a_later_format_that_reads_as_the_first_has_no_run_of_its_own() {
    use CopyReads::{AtHit, Each};
    let (pairwise, xml, table) = (reads(0, AtHit), reads(5, AtHit), reads(6, Each));
    let anchored = reads(3, AtHit);
    assert!(own(&[]).is_empty());
    assert!(own(&[table]).is_empty());
    assert!(own(&[pairwise, anchored]).is_empty());
    assert!(own(&[xml, reads(15, AtHit)]).is_empty());
    // `-sorthits` can join two hits of outfmt 5 into one of outfmt 0 to 4.
    assert_eq!(own(&[pairwise, xml, anchored]), [(1, false)]);
    assert_eq!(own(&[xml, table, xml, table]), [(1, false), (3, false)]);
    // The BLAST archive's batches prefetch nothing.
    let archive = reads(11, AtHit);
    assert_eq!(own(&[archive, pairwise, archive]), [(1, true)]);
    // Rows that fetch otherwise, and a later format whose rows look taxids up.
    let fetches = |fetch| (table.0, RowReads { fetch, ..table.1 });
    assert_eq!(
        own(&[table, fetches(SubjectFetch::Never), table]),
        [(1, false)]
    );
    let looks_up = (
        xml.0,
        RowReads {
            lookups: RowLookups::Taxids,
            ..xml.1
        },
    );
    assert_eq!(own(&[xml, looks_up, xml]), [(1, false)]);
    // Behind a first format whose rows look taxids up, every format.
    assert_eq!(own(&[looks_up, looks_up, xml]), [(1, false), (2, false)]);
}
