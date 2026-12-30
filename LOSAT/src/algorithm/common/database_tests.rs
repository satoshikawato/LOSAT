// NCBI BLAST+ 2.17.0 (review 1 of line DBID ordname, `R/ordname/review1`): a title of a
// space at OID 1 prints `gnl|BL_ORD_ID|1` for sseqid and `BL_ORD_ID:1` for sacc; the title
// `BL_ORD_ID:1 own` at OID 1 prints its first word `BL_ORD_ID:1` for both.
#[test]
fn the_general_id_has_two_forms_and_a_word_of_that_form_stays_a_word() {
    let unnamed = &crate::report::defline::UNNAMED_SOURCE;
    let oid = crate::seqdb::Oid::of_unrestricted(1);
    let general = tabular_subject_id(b" ", unnamed, oid, false, "BLASTN").unwrap();
    assert_eq!(general, TabularSubjectId::General(oid));
    assert_eq!(&*general.id(), b"gnl|BL_ORD_ID|1");
    assert_eq!(&*general.accession(), b"BL_ORD_ID:1");
    assert_eq!(
        &*tabular_seqid(&general.accession(), oid, b" ", unnamed, false),
        b"gnl|BL_ORD_ID|1"
    );
    let word = tabular_subject_id(b"BL_ORD_ID:1 own", unnamed, oid, false, "BLASTN").unwrap();
    assert_eq!(word, TabularSubjectId::Word(b"BL_ORD_ID:1".to_vec()));
    assert_eq!(
        &*tabular_seqid(&word.accession(), oid, b"BL_ORD_ID:1 own", unnamed, false),
        b"BL_ORD_ID:1"
    );
    // Another sequence's accession of that form is a word of its title.
    let other = crate::seqdb::Oid::of_unrestricted(2);
    assert_eq!(
        &*tabular_seqid(b"BL_ORD_ID:1", other, b"BL_ORD_ID:1", unnamed, false),
        b"BL_ORD_ID:1"
    );
    assert!(tabular_subject_id(b", ,", unnamed, oid, true, "BLASTP")
        .unwrap_err()
        .to_string()
        .starts_with("database sequence 1 has a title"));
}

// A nucleotide's empty title whose taxid the taxonomy database names is made from the name
// (NCBI BLAST+ 2.17.0 prints `Homo` for taxid 9606 in the place of the id, line RG T5 and
// line DBID ordname); without a name it keeps the general id; a source LOSAT refuses is
// refused with the sequence's OID.
#[test]
fn an_empty_nucleotide_title_takes_the_first_word_of_its_source() {
    use crate::report::defline::SourceTaxname;
    let oid = crate::seqdb::Oid::of_unrestricted(3);
    let named = SourceTaxname::Named(std::sync::Arc::from(&b"Homo sapiens"[..]));
    let id = tabular_subject_id(b"", &named, oid, false, "BLASTN").unwrap();
    assert_eq!(id, TabularSubjectId::Word(b"Homo".to_vec()));
    assert_eq!(
        &*tabular_seqid(&id.accession(), oid, b"", &named, false),
        b"Homo"
    );
    // A protein's empty title is `unnamed protein product [name]` with or without a name.
    assert_eq!(
        tabular_subject_id(b"", &named, oid, true, "BLASTP").unwrap(),
        TabularSubjectId::Word(b"unnamed".to_vec())
    );
    assert_eq!(
        tabular_subject_id(b"", &SourceTaxname::Unnamed, oid, false, "BLASTN").unwrap(),
        TabularSubjectId::General(oid)
    );
    assert!(
        tabular_subject_id(b"", &SourceTaxname::Refused("x"), oid, false, "BLASTN")
            .unwrap_err()
            .to_string()
            .starts_with("database sequence 3 has x")
    );
}

// NCBI BLAST+ 2.17.0 (probe of the review of line RG item T5c,
// `remaining-gaps-20261112/T/t5c/review/out/ncbi/sall.blastp.f6.*`): the protein title
// `MAG: (plastid) [ ]` of a sequence whose taxid no taxonomy database names (a source without
// a name) is cut to `MAG:` by `x_AdjustProteinTitleSuffix` and keeps the general id in both
// forms (`gnl|BL_ORD_ID|7`, `BL_ORD_ID:7`); without a source it gives `(plastid)`.
#[test]
fn a_rewritten_protein_title_without_a_word_keeps_the_general_id() {
    use crate::report::defline::SourceTaxname;
    let oid = crate::seqdb::Oid::of_unrestricted(7);
    let title = b"MAG: (plastid) [ ]";
    let id = tabular_subject_id(title, &SourceTaxname::Nameless, oid, true, "BLASTP").unwrap();
    assert_eq!(id, TabularSubjectId::General(oid));
    assert_eq!(
        &*tabular_seqid(&id.accession(), oid, title, &SourceTaxname::Nameless, true),
        b"gnl|BL_ORD_ID|7"
    );
    assert_eq!(
        tabular_subject_id(title, &SourceTaxname::Unnamed, oid, true, "BLASTP").unwrap(),
        TabularSubjectId::Word(b"(plastid)".to_vec())
    );
}

use super::*;

// Probes p5_pr_sum2, p5b_sum_int and p5_neg_2p63 of line RG D1a-3 (NCBI 2.17.0 prints the
// wrapped sums and `-0`): the report counts LOSAT refuses, by format (not -2^63, whose digits
// it writes: approved exception 17, Int8 -2^63 written as digits); the prolog's (outfmt 0 to
// 4) at open (`check_report_sums`), the documents' when they are written (`report_sum_refusal`,
// after NCBI's own errors of the search: p5_pr_sum2#6).
#[test]
fn report_sums_past_ncbis_types_are_refused_for_the_formats_that_sum_them() {
    let info = |num_sequences: i32, total_letters: i64| DatabaseInfo {
        definition: b"t".to_vec(),
        date: Vec::new(),
        num_sequences,
        total_letters,
        filt_algorithm_name: String::new(),
        filt_algorithm_options: String::new(),
    };
    let two = |a: DatabaseInfo, b: DatabaseInfo| PairwiseDatabase::new(vec![a, b]);
    let refused = |database: &PairwiseDatabase, outfmt: i32| {
        report_sum_refusal(
            database.num_sequences,
            database.total_letters_overflow,
            outfmt,
        )
        .is_some()
    };
    let lengths = two(
        info(23, 5_000_000_000_000_000_000),
        info(23, 5_000_000_000_000_000_000),
    );
    assert!(lengths.total_letters_overflow);
    for outfmt in [0, 1, 4] {
        assert!(
            check_report_sums(&lengths, outfmt, "BLASTP").is_err(),
            "{outfmt}"
        );
    }
    for outfmt in [5, 13, 14, 15, 16, 6, 7, 8, 10, 11, 17] {
        assert!(
            check_report_sums(&lengths, outfmt, "BLASTP").is_ok(),
            "{outfmt}"
        );
    }
    for outfmt in [0, 1, 4, 5, 13, 14, 15, 16] {
        assert!(refused(&lengths, outfmt), "{outfmt}");
    }
    for outfmt in [6, 7, 8, 10, 11, 17] {
        assert!(!refused(&lengths, outfmt), "{outfmt}");
    }
    let counts = two(info(2_000_000_000, 3263), info(2_000_000_000, 3263));
    assert!(refused(&counts, 5));
    assert!(check_report_sums(&counts, 5, "BLASTP").is_ok());
    for outfmt in [0, 15, 16] {
        assert!(!refused(&counts, outfmt), "{outfmt}");
    }
    // Two lengths of 2^64 - 1 (-1 as NCBI's Int8) sum to -2 without an overflow.
    assert!(check_report_sums(&two(info(23, -1), info(23, -1)), 0, "BLASTP").is_ok());
    // A length of exactly -2^63 is written as its digits (PD-LOSAT-NCBI-DEFECTS approved
    // exception 17, Int8 -2^63 written as digits: NCBI's XML writer prints -0).
    let int64_min = PairwiseDatabase::new(vec![info(23, i64::MIN)]);
    for outfmt in [0, 5, 6, 13, 14, 15, 16] {
        assert!(!refused(&int64_min, outfmt), "{outfmt}");
    }
}

// The report-sum check of the prolog of outfmt 0 to 4 at open goes through each format's
// refusal (`FormatRefusal::check`, line RG T7-W): the command line's format fails the call, a
// format of LOSAT Web's that fails alone is refused and the others stay; the database's
// report is made once, only where a format prints its sums.
#[test]
fn the_report_sums_of_each_format_go_to_its_refusal() {
    use crate::api::local_blast::FormatRefusal;
    let info = |total_letters: i64| DatabaseInfo {
        definition: b"t".to_vec(),
        date: Vec::new(),
        num_sequences: 23,
        total_letters,
        filt_algorithm_name: String::new(),
        filt_algorithm_options: String::new(),
    };
    let made = std::cell::Cell::new(0);
    let overflow = || {
        made.set(made.get() + 1);
        PairwiseDatabase::new(vec![
            info(5_000_000_000_000_000_000),
            info(5_000_000_000_000_000_000),
        ])
    };
    let mut call = FormatRefusal::FailsCall;
    let error = check_formats_report_sums(overflow, [("0", &mut call)], "BLASTN").unwrap_err();
    assert!(error.is::<ReportSumRefusal>());
    let (mut pairwise, mut tabular, mut query_anchored) = (
        FormatRefusal::FailsAlone,
        FormatRefusal::FailsCall,
        FormatRefusal::FailsAlone,
    );
    check_formats_report_sums(
        overflow,
        [
            ("0", &mut pairwise),
            ("6", &mut tabular),
            ("3", &mut query_anchored),
        ],
        "BLASTN",
    )
    .unwrap();
    assert!(pairwise.refused() && query_anchored.refused());
    assert!(matches!(tabular, FormatRefusal::FailsCall));
    assert!(pairwise
        .take_refused()
        .is_some_and(|error| error.is::<ReportSumRefusal>()));
    assert_eq!(made.get(), 2);
    let mut alone = FormatRefusal::FailsAlone;
    check_formats_report_sums(overflow, [("6", &mut alone), ("5", &mut call)], "BLASTN").unwrap();
    assert!(!alone.refused());
    assert_eq!(
        made.get(),
        2,
        "no format printing the prolog's sums: not made"
    );
}
use crate::utils::matrix::BLASTAA_SIZE;

// `check_shown_protein_title` asks for no source name: the title that NCBI makes from the
// source of a protein without parsed Seq-ids (an empty stored title) is `unnamed protein
// product` and ` [name]`, which no name of punctuation makes read past its end, while a
// RefSeq record's (parsed Seq-ids), the name alone, can: that one is checked from its own
// source (`check_shown_parsed_subject`).
#[test]
fn a_stored_protein_title_from_any_source_ends_in_its_own_text() {
    use crate::report::defline::{generate_bioseq_defline, BioseqFacts};
    let reads_past_end = |title: &[u8], facts: &BioseqFacts| {
        [false, true].into_iter().any(|leave| {
            generate_bioseq_defline(title, true, leave, facts)
                .is_ok_and(|defline| defline.reads_past_end)
        })
    };
    for name in [
        &b", ,"[..],
        b"; ;",
        b",, ,",
        b"~, ,",
        b", , ,",
        b" , ",
        b"&#44; ,",
        b"x, ,",
    ] {
        let stored = BioseqFacts::of_source(Some(std::sync::Arc::from(name)));
        assert!(!reads_past_end(b"", &stored), "{name:?}");
    }
    assert!(
        check_shown_protein_title(b"", || crate::seqdb::Oid::of_unrestricted(0), "BLASTP").is_ok()
    );
    for name in [&b", ,"[..], b"; ;", b"~, ,", b", , ,", b"&#44; ,"] {
        let refseq = BioseqFacts {
            refseq_chromosome_or_ncrna: true,
            ..BioseqFacts::of_source(Some(std::sync::Arc::from(name)))
        };
        assert!(reads_past_end(b"", &refseq), "{name:?}");
    }
    // A stored title of punctuation is not made from the source: it is refused whatever the
    // source is.
    assert!(
        check_shown_protein_title(b", ,", || crate::seqdb::Oid::of_unrestricted(7), "BLASTP")
            .is_err()
    );
    assert!(!crate::report::defline::bioseq_title_from_source(
        b", ,",
        BioseqFacts::default
    ));
}

// Line DBID pfbatch: each batch's prefetch counts its own Seq-aligns against a positive
// `PRE_FETCH_SEQS_LIMIT` (`s_PreFetchSeqs`, cited at `prefetch_may_be_off`).
#[test]
fn each_batch_prefetches_by_its_own_seq_aligns() {
    // Seq-aligns of the queries 0 to 4 of a call.
    let counts = [2, 1, 0, 3, 1];
    let table = PrefetchFormat::of(6, false);
    let of_format = |limit, format, first, batches: &[std::ops::Range<usize>]| {
        let seq_aligns = |span: std::ops::Range<usize>| counts[span].iter().sum();
        let prefetch = BatchPrefetch::at(
            limit,
            format,
            counts.len(),
            first,
            batches,
            (seq_aligns, |_| false),
        );
        // A query of no batch (`None`, taken both ways) shows as `true`.
        (0..counts.len() + 1)
            .map(|query| prefetch.batch_of(query).unwrap_or(true))
            .collect::<Vec<_>>()
    };
    let of =
        |limit, first, batches: &[std::ops::Range<usize>]| of_format(limit, table, first, batches);
    let every = vec![true; counts.len() + 1];
    // No limit and `INT_MAX`: every batch prefetches; 0 or below: none does.
    for limit in [None, Some(i32::MAX)] {
        assert_eq!(of(limit, 0, &[0..2, 2..5]), every, "{limit:?}");
    }
    for limit in [Some(0), Some(-1)] {
        assert_eq!(of(limit, 0, &[0..2, 2..5]), [false; 6], "{limit:?}");
    }
    // Batches of 3 and 4 Seq-aligns: limit 3 turns the second off; a query beyond the call
    // is of no batch.
    assert_eq!(
        of(Some(3), 0, &[0..2, 2..5]),
        [true, true, false, false, false, true]
    );
    assert_eq!(of(Some(4), 0, &[0..2, 2..5]), every);
    // No batches: the call is one batch of 7 Seq-aligns.
    assert_eq!(
        of(Some(6), 0, &[]),
        [false, false, false, false, false, true]
    );
    assert_eq!(of(Some(7), 0, &[]), every);
    // Ranges numbered from the call's first query 10; a batch before it is not this call's.
    assert_eq!(
        of(Some(1), 10, &[3..10, 10..11, 11..13, 13..15]),
        [false, true, true, false, false, true]
    );
    // Review 5 of line DBID pfoff-4, M2 and H2: the Seq-annots and archives written after
    // prefetch (psiblast, multi-round deltablast) prefetch only at `INT_MAX`, whatever the count;
    // archives written without prefetch never.
    for outfmt in [8, 9, 12] {
        for archive_after_prefetch in [false, true] {
            let format = PrefetchFormat::of(outfmt, archive_after_prefetch);
            for limit in [None, Some(4), Some(7), Some(0)] {
                assert_eq!(
                    of_format(limit, format, 0, &[0..2, 2..5]),
                    [false; 6],
                    "{outfmt} {archive_after_prefetch} {limit:?}"
                );
            }
            assert_eq!(of_format(Some(i32::MAX), format, 0, &[0..2, 2..5]), every);
        }
    }
    assert_eq!(
        of_format(None, PrefetchFormat::of(11, true), 0, &[0..2, 2..5]),
        [false; 6]
    );
    assert_eq!(
        of_format(Some(i32::MAX), PrefetchFormat::of(11, true), 0, &[0..2]),
        every
    );
    assert_eq!(
        of_format(Some(i32::MAX), PrefetchFormat::of(11, false), 0, &[0..2]),
        [false; 6]
    );
    // The XML2 and JSON formats prefetch as outfmt 0 does.
    for outfmt in [0, 5, 7, 13, 16, 17, 18] {
        let format = PrefetchFormat::of(outfmt, true);
        assert_eq!(
            of_format(Some(3), format, 0, &[0..2, 2..5]),
            of(Some(3), 0, &[0..2, 2..5])
        );
        assert_eq!(of_format(None, format, 0, &[]), every);
    }
    // Line DBID weakbatch: what the batches read of each subject they report, by ordinal id:
    // 7 in both batches, 8 in the first (3 Seq-aligns, on under limit 3), 9 in the second
    // (4, off), whose reports read it one by one (the walk's, `report::db_subject::ScopeWalk`).
    let sum = |span: std::ops::Range<usize>| counts[span].iter().sum();
    let never = |_: std::ops::Range<usize>| false;
    let reads = BatchPrefetch::at(Some(3), table, 5, 0, &[0..2, 2..5], (sum, never)).reads([
        (0, 7),
        (4, 7),
        (1, 8),
        (3, 9),
    ]);
    assert!(reads.prefetched(7));
    assert!(reads.prefetched(8));
    assert!(!reads.prefetched(9));
    let every = BatchPrefetch::at(None, table, 5, 0, &[0..2, 2..5], (sum, never)).reads([(3, 9)]);
    assert!(every.prefetched(9));
    let none = BatchPrefetch::at(Some(0), table, 5, 0, &[0..2, 2..5], (sum, never)).reads([(0, 7)]);
    assert!(!none.prefetched(7));
    // Review 5 of line DBID pfoff-4, H3: psiblast's outfmt 8 reads its subjects one by one.
    let seq_annot = PrefetchFormat::of(8, true);
    let annot =
        BatchPrefetch::at(None, seq_annot, 5, 0, &[0..2, 2..5], (sum, never)).reads([(3, 9)]);
    assert!(!annot.prefetched(9));
    // Review 1 M1: a query of no batch (5, beyond the call's 5) is taken both ways.
    let beyond =
        BatchPrefetch::at(Some(3), table, 5, 0, &[0..2, 2..5], (sum, never)).reads([(5, 6)]);
    assert!(beyond.prefetched(6));
    // Line DBID pfoff-7: a batch whose prefetch fails at a subject whose lookup throws on the id
    // (the second, `2..5`) prefetches, and its reports load its subjects one by one after it; the
    // reads whose texts its reports write stay the prefetch's. A batch whose prefetch is off is
    // not asked.
    let second = |span: std::ops::Range<usize>| span.start == 2;
    let failing = BatchPrefetch::at(None, table, 5, 0, &[0..2, 2..5], (sum, second));
    assert!(failing.prefetches(3) && failing.loads_one_by_one(3));
    assert!(!failing.loads_one_by_one(1));
    assert_eq!(
        (
            failing.report_read(3, 0).one_by_one,
            failing.report_read(3, 0).prefetch_fails
        ),
        (true, true)
    );
    assert_eq!(
        (
            failing.report_read(0, 0).one_by_one,
            failing.report_read(0, 0).prefetch_fails
        ),
        (false, false)
    );
    let fails_reads = failing.reads([(0, 7), (4, 7), (1, 8), (3, 9)]);
    assert!(fails_reads.prefetched(9));
    assert!(fails_reads.prefetched(8));
    assert!(fails_reads.prefetched(7));
    let off = BatchPrefetch::at(
        Some(0),
        table,
        5,
        0,
        &[0..2, 2..5],
        (sum, |_| unreachable!()),
    );
    assert!(off.loads_one_by_one(3) && !off.report_read(3, 0).prefetch_fails);
    // Line DBID item S7 (review 1 B1): each batch, with whether its reports load their subjects
    // one by one (the refusal of a weak family, `report::db_subject::refuse_weak_batches`): the
    // second (off under limit 3, or failing), both (limit 0), none (no limit); a query of no batch
    // range (4) is a batch of its own, taken both ways.
    let batches = |prefetch: &BatchPrefetch| prefetch.report_batches().collect::<Vec<_>>();
    let limited = BatchPrefetch::at(Some(3), table, 5, 0, &[0..2, 2..5], (sum, never));
    assert_eq!(batches(&limited), [(0..2, false), (2..5, true)]);
    assert_eq!(batches(&failing), [(0..2, false), (2..5, true)]);
    assert_eq!(batches(&off), [(0..2, true), (2..5, true)]);
    let every = BatchPrefetch::at(None, table, 5, 0, &[0..2, 2..5], (sum, never));
    assert_eq!(batches(&every), [(0..2, false), (2..5, false)]);
    let beyond = BatchPrefetch::at(Some(3), table, 5, 0, &[0..2, 2..4], (sum, never));
    assert_eq!(
        batches(&beyond),
        [(0..2, false), (2..4, false), (4..5, true)]
    );
    let shown = ParsedShown {
        prefetched: true,
        ..ParsedShown::default()
    };
    let of_9 = reads.shown(shown, 9);
    assert!(!of_9.prefetched);
    assert!(prefetch_off_at(Some(1), 2) && !prefetch_off_at(Some(2), 2));
    assert!(prefetch_off_at(Some(0), 0) && !prefetch_off_at(Some(i32::MAX), usize::MAX));
    assert!(!prefetch_off_at(None, usize::MAX));
    // The format's part of the rule (`PrefetchFormat::reads_at`) and its one-by-one question.
    assert!(table.reads_at(None) && table.reads_at(Some(0)));
    assert!(!seq_annot.reads_at(None) && !seq_annot.reads_at(Some(1)));
    assert!(seq_annot.reads_at(Some(i32::MAX)));
    assert!(!table.runs_at(Some(0), 0) && !seq_annot.runs_at(None, 0));
    assert!(table.runs_at(None, usize::MAX) && seq_annot.runs_at(Some(i32::MAX), usize::MAX));
}

// Line DBID hlb-mix5-scope: a call of several formats walks the loads of the first that reads the
// subjects, and asks the stop of the first that prefetches where the call's first does not (at the
// limit `INT_MAX` outfmt 8 after an archive).
#[test]
fn a_calls_loads_and_later_stop_are_of_its_formats() {
    let of = |outfmts: &[i32]| -> Vec<PrefetchFormat> {
        outfmts
            .iter()
            .map(|&outfmt| PrefetchFormat::of(outfmt, false))
            .collect()
    };
    for (outfmts, loads, later, unlimited) in [
        (&[8, 6, 0][..], 1, Some(6), None),
        (&[11, 8, 5], 2, Some(5), Some(8)),
        (&[11, 8], 0, None, Some(8)),
        (&[6, 8], 0, None, None),
        (&[6], 0, None, None),
        (&[], 0, None, None),
    ] {
        assert_eq!(
            FormatBatches::loads_index(of(outfmts)),
            loads,
            "{outfmts:?}"
        );
        for (limit, expected) in [(None, later), (Some(1), later), (Some(i32::MAX), unlimited)] {
            let found = FormatBatches::later_prefetch(of(outfmts), limit);
            assert_eq!(
                found.map(PrefetchFormat::outfmt),
                expected,
                "{outfmts:?} {limit:?}"
            );
        }
    }
    // Outfmt 5 keeps one scope for the run; beside it a format that reads or prefetches the
    // subjects reads them in another (outfmt 8 at the limit `INT_MAX` alone, the archive never).
    for (outfmts, apart, unlimited) in [
        (&[5, 6][..], true, true),
        (&[17, 8, 5], true, true),
        (&[5, 8], false, true),
        (&[5, 11], false, false),
        (&[5, 5], false, false),
        (&[0, 6], false, false),
        (&[5], false, false),
    ] {
        for (limit, expected) in [(None, apart), (Some(1), apart), (Some(i32::MAX), unlimited)] {
            assert_eq!(
                FormatBatches::scopes_apart(of(outfmts), limit),
                expected,
                "{outfmts:?} {limit:?}"
            );
        }
    }
}

// Line WQA D35, item E2: NCBI BLAST+ 2.17.0 looks `taxdb.bti` up where its run loads a subject
// (traced or read from the source: which cells the open traces that a row names cover is in the
// decision record of #2478).
#[test]
fn names_are_looked_up_where_the_search_loads_its_subjects() {
    const ALL: Option<i32> = Some(i32::MAX);
    let none = TaxNameReads::NONE;
    let psiblast = TaxNameReads {
        archive_after_prefetch: true,
        ..none
    };
    let rounds = |lookups| TaxNameReads {
        one_round: false,
        ..lookups
    };
    let save_last = TaxNameReads {
        save_last: true,
        ..psiblast
    };
    let phi = TaxNameReads {
        phi: true,
        ..psiblast
    };
    for (case, lookups, outfmts, limit, looks_up) in [
        (
            "bp-p5t-0, bp-6-noread",
            none,
            &[0, 5, 6, 7, 10, 15, 16, 17, 18, 20][..],
            None,
            true,
        ),
        ("bp-6-pf0-std", none, &[0, 6], Some(0), true),
        (
            "bp-8, bp-9, bp-11, bp-12",
            none,
            &[8, 9, 11, 12],
            None,
            false,
        ),
        (
            "bp-8-max, bp-9-max, bp-12-max",
            none,
            &[8, 9, 12],
            ALL,
            true,
        ),
        ("bp-11-max", none, &[11], ALL, false),
        ("psi-11-it1", psiblast, &[8, 9, 11, 12], None, false),
        ("", psiblast, &[11], ALL, true),
        (
            "psi-11-it0, psi-11-it2",
            rounds(psiblast),
            &[8, 9, 11, 12],
            None,
            true,
        ),
        ("psi-11-it1-save", save_last, &[8, 9, 11, 12], None, true),
        ("dl-11-it2", rounds(none), &[8, 9, 11, 12], None, true),
        ("psi-11-phi", phi, &[0, 11], None, true),
        ("psi-8-phi, psi-12-phi", phi, &[8, 9, 12], None, false),
        ("", rounds(phi), &[8, 9, 12], None, false),
    ] {
        for &outfmt in outfmts {
            assert_eq!(
                lookups.of_format(outfmt, limit),
                looks_up,
                "{case}: {lookups:?} {outfmt} {limit:?}"
            );
        }
    }
    // The engines' question: any format of the call; a call without formats looks up (deltablast's
    // domain database takes the run's answer: `DeltaRun::open_side`).
    assert!(!none.of_formats([&b"11"[..], b"8"]));
    assert!(none.of_formats([&b"11"[..], b"6 qseqid"]));
    assert!(none.of_formats([]));
}

// Line DBID dlz-thr-f0: a batch's prefetch fails at a reported subject whose lookup throws on its
// id only where the batch's scope does not find it as a query (NCBI's scope gives the query's
// Bioseq before its data loader is asked, so nothing throws).
#[test]
fn a_prefetch_fails_only_at_a_throwing_subject_that_the_scope_does_not_find() {
    use crate::report::db_subject::{FoundInstead, ParsedSubject};
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    let subject = |accession: &str, throws: bool| {
        let id = crate::seqid::model::ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
            accession: Some(accession.as_bytes().to_vec()),
            version: Some(1),
            ..Default::default()
        });
        ParsedSubject::new(DeflineSet {
            deflines: vec![BlastDefline {
                title: Some(b"t".to_vec()),
                ids: vec![id],
                ..BlastDefline::default()
            }],
            utf8: false,
        })
        .unwrap()
        .found_instead(throws.then(|| {
            FoundInstead::ThrowsOnId(crate::ncbi_exception::NcbiException::new(
                crate::seqdb::isam::OBJECT_ID_GET_ID,
                "Invalid choice selection",
            ))
        }))
    };
    let (throwing, plain, other) = (
        subject("AAA00001", true),
        subject("AAA00002", false),
        subject("AAA00003", true),
    );
    assert!(throwing.prefetch_fails() && !plain.prefetch_fails());
    // The run's query 1 is the database's sequence of ordinal 4: the scope of a batch of query 1
    // finds it, that of query 0 does not.
    let mut seen = crate::report::query_bioseq::FoundShown::default();
    seen.note_generated((1, 4), None, true);
    let fails = |subjects: &[(u32, Option<&ParsedSubject>)], batch: std::ops::Range<usize>| {
        BatchPrefetch::prefetch_fails_in(
            subjects.iter().copied(),
            std::convert::identity,
            &PrefetchQueries::of_finds(seen.numbered_from(0), batch),
        )
    };
    // 4 throws on its id, 5 does not, 6 has no parsed Seq-ids.
    let reported = [(4, Some(&throwing)), (5, Some(&plain)), (6, None)];
    assert!(!fails(&reported, 1..3));
    assert!(fails(&reported, 0..1));
    // Another subject that throws on its id, unfound, fails it.
    assert!(fails(&[(4, Some(&throwing)), (7, Some(&other))], 1..3));
    // Without finds, as before them (`prefetch_fails_among`).
    assert!(BatchPrefetch::prefetch_fails_in(
        reported,
        std::convert::identity,
        &PrefetchQueries::of_finds(Default::default(), 0..3)
    ));
    assert!(BatchPrefetch::prefetch_fails_among(
        reported.map(|(_, parsed)| parsed)
    ));
    // No subject throws on its id.
    assert!(!fails(&[(5, Some(&plain)), (6, None)], 0..3));
}

// Review 3 of line DBID loadord, H2 (kit cases `P.off.*`): NCBI's data loader holds what a
// batch loaded, not what it reported. A batch whose prefetch is on loads every subject of its
// Seq-aligns; one whose prefetch `PRE_FETCH_SEQS_LIMIT` turns off loads what its reports' rows
// read (`6 qseqid evalue`: nothing).
#[test]
fn a_batch_loads_its_seq_aligns_subjects_or_what_its_reports_read() {
    use crate::report::tabular::SubjectFetch::{Every, Never, WithIdentities};
    use BatchLoads::{Prefetched, Read};
    let table = PrefetchFormat::of(6, false);
    for rows in [Every, Never, WithIdentities] {
        // No limit, `INT_MAX`, a batch of no more Seq-aligns than the limit: the prefetch.
        assert_eq!(batch_loads_at(None, table, 4, rows), Prefetched);
        assert_eq!(batch_loads_at(Some(i32::MAX), table, 4, rows), Prefetched);
        assert_eq!(batch_loads_at(Some(4), table, 4, rows), Prefetched);
        // Above the limit, or a limit of 0: the reports' rows. Review 6, H1: a prefetch-off
        // batch whose rows read every subject is not a prefetched one (psiblast's prefetch
        // reads its traceback beyond `-max_target_seqs`, its reports the cut lists).
        assert_eq!(batch_loads_at(Some(2), table, 4, rows), Read(rows));
        assert_eq!(batch_loads_at(Some(0), table, 0, rows), Read(rows));
        assert_ne!(batch_loads_at(Some(2), table, 4, rows), Prefetched);
        // Review 5 of line DBID pfoff-4, H2: psiblast's outfmt 8 and 11 load only what their
        // reports read (nothing) and the PSSM, but at `INT_MAX`.
        for outfmt in [8, 11] {
            let format = PrefetchFormat::of(outfmt, true);
            assert_eq!(batch_loads_at(None, format, 4, rows), Read(rows));
            assert_eq!(batch_loads_at(Some(4), format, 4, rows), Read(rows));
            assert_eq!(batch_loads_at(Some(i32::MAX), format, 4, rows), Prefetched);
        }
        // Review 7, L2: where the prefetched set is the reported set, the loads read every
        // reported subject where the prefetch ran, else what the rows read.
        assert_eq!(Prefetched.reported_rows(), Every);
        assert_eq!(Read(rows).reported_rows(), rows);
    }
    // Review 4, L4: the one walk of the held batches (`LoadedBefore::subjects`), in their
    // order, each batch's loads from its own Seq-aligns; a batch past the held hits is not
    // held.
    let hits = [2usize, 1, 0, 3];
    let counted = std::cell::RefCell::new(Vec::new());
    let walk = |limit: Option<i32>, cuts: XmlCuts<'_>| -> Vec<_> {
        counted.borrow_mut().clear();
        LoadedBefore {
            hits: &hits,
            spans: &[0..2, 2..4, 4..6],
            format: table,
            limit,
            rows: Never,
            cuts,
        }
        .subjects(
            |hits, span| hits.get(span),
            |span, hits| {
                counted.borrow_mut().push(span);
                hits.iter().sum()
            },
            |span, hits, loads| [(span, hits.to_vec(), loads)],
        )
        .map(|(batch, (span, hits, loads))| {
            // Each subject carries its batch's number, the batch's first query (`TaxdbRun::
            // loads_at_stop` notes each batch alone), also a query's reads of a batch whose
            // prefetch is off.
            assert_eq!(batch, span.start - span.start % 2, "{span:?}");
            (span, hits, loads)
        })
        .collect()
    };
    assert_eq!(
        walk(None, XmlCuts::NONE),
        [
            (0..2, vec![2, 1], Prefetched),
            (2..4, vec![0, 3], Prefetched)
        ]
    );
    assert_eq!(*counted.borrow(), [0..2, 2..4]);
    // The prefetch off (limit 2: batch 0..2 has 3 Seq-aligns, 2..4 has 3): each query's
    // report reads, by query.
    assert_eq!(
        walk(Some(2), XmlCuts::NONE),
        [
            (0..1, vec![2], Read(Never)),
            (1..2, vec![1], Read(Never)),
            (2..3, vec![0], Read(Never)),
            (3..4, vec![3], Read(Never)),
        ]
    );
    // Review 6, H2: an outfmt 5 report that NCBI's XML stream cut before its hits (query 1)
    // makes none of its loads; the cut does not touch a batch whose prefetch ran (limit 3:
    // batch 0..2 prefetches, batch 2..4 too).
    let cut = |query: usize| query == 1 || query == 2;
    assert_eq!(
        walk(Some(2), XmlCuts::of(true, &cut)),
        [(0..1, vec![2], Read(Never)), (3..4, vec![3], Read(Never))]
    );
    assert_eq!(
        walk(Some(3), XmlCuts::of(true, &cut)),
        [
            (0..2, vec![2, 1], Prefetched),
            (2..4, vec![0, 3], Prefetched)
        ]
    );
    // Without outfmt 5 first nothing is cut.
    assert_eq!(walk(Some(2), XmlCuts::of(false, &cut)).len(), 4);
    // Review 7, L2: the one walk of a batch's reports (`BatchLoads::report_spans`, which
    // BLASTX's record walks too), also of a batch that does not start at query 0 (BLASTX's
    // search batches, by query of the reader batch).
    let spans = |loads: BatchLoads, cuts: XmlCuts<'_>, span| -> Vec<std::ops::Range<usize>> {
        loads.report_spans(cuts, span).collect()
    };
    assert_eq!(spans(Prefetched, XmlCuts::of(true, &cut), 1..3), [1..3]);
    assert_eq!(spans(Read(Every), XmlCuts::of(true, &cut), 1..4), [3..4]);
    assert_eq!(spans(Read(Every), XmlCuts::NONE, 1..3), [1..2, 2..3]);
    assert_eq!(spans(Read(Never), XmlCuts::NONE, 2..2), []);
}

/// The subjects of the database `name` of `tests/db_search/ids` by ordinal id.
fn parsed_subjects(name: &str) -> Vec<crate::report::db_subject::ParsedSubject> {
    let base = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/db_search/ids")
        .join(name);
    let db = SeqDb::open(base.to_str().unwrap(), SeqType::Protein).unwrap();
    (0..db.num_seqs())
        .map(|ordinal| {
            crate::report::db_subject::ParsedSubject::new(db.defline_set(ordinal).unwrap()).unwrap()
        })
        .collect()
}

// Line DBID N3 review 1 M1: the joined copies' letters are the same because `copy_of` reads
// them: the definition lines of r1 and r3 with other letters (pjoin_x: four substitutions, ten
// more letters) are no copies, those with other taxids (pjoin_abt) are.
#[test]
fn a_copy_has_the_same_letters_and_definition_lines_but_for_taxids() {
    let open = |name: &str| {
        let base = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/ids")
            .join(name);
        SeqDb::open(base.to_str().unwrap(), SeqType::Protein).unwrap()
    };
    let copy = |db: &SeqDb, a: u32, b: u32| {
        let subject = match db.read_header(a).unwrap() {
            crate::seqdb::SequenceHeader::Parsed(set) => {
                crate::report::db_subject::ParsedSubject::new(set).unwrap()
            }
            _ => panic!("parsed Seq-ids"),
        };
        HeaderReader::new(db, false).copy_of(&subject, a, b)
    };
    // pjoin_ax: a (r1 0, r2 1, r3 2), x (r1 3, r3 4).
    let ax = open("pjoin_ax");
    assert_eq!(copy(&ax, 0, 3), RecordCopy::Differs);
    assert_eq!(copy(&ax, 2, 4), RecordCopy::Differs);
    // pjoin_abc / pjoin_abt: a (r1 0, r2 1, r3 2), b (r1 3, r3 4, r4 5, r6 6), c (r1 7).
    let abc = open("pjoin_abc");
    assert_eq!(copy(&abc, 0, 3), RecordCopy::Same);
    assert_eq!(copy(&abc, 2, 4), RecordCopy::Same);
    assert_eq!(copy(&abc, 0, 6), RecordCopy::Differs);
    let abt = open("pjoin_abt");
    assert_eq!(copy(&abt, 0, 3), RecordCopy::OtherTaxids);
    assert_eq!(copy(&abt, 0, 7), RecordCopy::Same);
}

// Line RG D1a-4 (fix round 7, review F N3): the one count of NCBI's cut (`PruneSeqalign`),
// which `joined_cut` and RPS-BLAST's `formatter_kept` take: following entries of one subject
// count once, the entry past the cut ends the count unread by `joined`, and an error of an
// entry or of `joined` ends it.
#[test]
fn the_cut_counts_following_entries_of_one_subject_once() {
    let ids = ["a", "a", "b", "c", "c", "c", "d"];
    let count =
        |cut: usize| pruned_kept(cut, ids.iter().map(Ok::<_, ()>), |a, b| Ok(a == b)).unwrap();
    let kept: Vec<usize> = (0..6).map(count).collect();
    assert_eq!(kept, [0, 2, 3, 6, 7, 7]);
    let mut asked = Vec::new();
    assert_eq!(
        pruned_kept(2, ids.iter().map(Ok::<_, ()>), |a, b| {
            asked.push((**a, **b));
            Ok(a == b)
        }),
        Ok(3)
    );
    assert_eq!(asked, [("a", "a"), ("a", "b"), ("b", "c")]);
    assert_eq!(
        pruned_kept(9, ids.iter().map(Ok), |_, b| if **b == "c" {
            Err(4)
        } else {
            Ok(false)
        }),
        Err(4)
    );
    let entries = [Ok("a"), Err(5), Ok("b")];
    assert_eq!(pruned_kept(9, entries, |a, b| Ok(a == b)), Err(5));
}

// Line DBID N3: in NCBI's order of pjoin_abc's hits (r1 of c, r6, r1 of b and a, r2, r4,
// r3 of b and a; `make_join_fasta.py`) the cut to N subjects keeps the copies that follow a
// kept subject (psiblast, `PruneSeqalign`), and the hits show them in one hit; pfound_v5's
// pair 4 (gb|DDD00004| then gb|DDD00004.1|) is refused where the count reaches it.
#[test]
fn copies_count_as_one_subject_in_the_cut_and_other_matching_ids_are_refused() {
    let s = parsed_subjects("pjoin_abc");
    let order = [7u32, 6, 3, 0, 1, 5, 4, 2];
    let hits = || {
        order
            .iter()
            .map(|&ordinal| Some((ordinal, &s[ordinal as usize])))
    };
    for (max, kept) in [(1, 1), (2, 2), (3, 4), (4, 5), (5, 6), (6, 8), (7, 8)] {
        assert_eq!(
            joined_cut(
                0,
                max,
                hits(),
                crate::seqdb::OidMap::unrestricted(),
                "PSIBLAST"
            )
            .unwrap(),
            kept,
            "{max}"
        );
    }
    assert_eq!(
        joined_cut(
            0,
            0,
            hits(),
            crate::seqdb::OidMap::unrestricted(),
            "PSIBLAST"
        )
        .unwrap(),
        0
    );
    let every = usize::MAX;
    refuse_joined_hits(
        0,
        hits().map(|hit| hit.map(listed)),
        (every, BY_FIRST),
        None,
        (crate::seqdb::OidMap::unrestricted(), "BLASTP"),
    )
    .unwrap();
    // The same order as a sort of a pairwise report gives it: the copies are one hit there too, and
    // none has an empty handle to ask the order for.
    let subjects: Vec<_> = hits().flatten().collect();
    for sort in 1..=4 {
        let (result, asked) = ordered_refusal(&subjects, &order, 0, sort);
        result.unwrap();
        assert!(!asked, "{sort}");
    }
    // A subject without parsed Seq-ids between copies parts them.
    let parted = [Some((3, &s[3])), None, Some((0, &s[0]))];
    assert_eq!(
        joined_cut(
            0,
            1,
            parted,
            crate::seqdb::OidMap::unrestricted(),
            "PSIBLAST"
        )
        .unwrap(),
        1
    );
    let f = parsed_subjects("pfound_v5");
    let pair = f
        .iter()
        .enumerate()
        .filter(|(_, subject)| subject.alignment_fasta().starts_with(b"gb|DDD00004"))
        .map(|(ordinal, subject)| Some((ordinal as u32, subject)))
        .collect::<Vec<_>>();
    assert_eq!(pair.len(), 2);
    let error = refuse_joined_hits(
        1,
        pair.iter().map(|&hit| hit.map(listed)),
        (every, BY_PREVIOUS),
        None,
        (crate::seqdb::OidMap::unrestricted(), "BLASTP"),
    )
    .unwrap_err()
    .to_string();
    assert!(
        error.contains("but are not copies of one record"),
        "{error}"
    );
    // The cut to one subject reaches the second of the pair: NCBI would keep both.
    let error = joined_cut(
        1,
        1,
        pair.clone(),
        crate::seqdb::OidMap::unrestricted(),
        "PSIBLAST",
    )
    .unwrap_err()
    .to_string();
    assert!(
        error.contains("the cut to -max_target_seqs 1 counts"),
        "{error}"
    );
    // A cut that ends before the pair does not reach it.
    let before = [Some((7, &s[7]))].into_iter().chain(pair);
    assert_eq!(
        joined_cut(
            1,
            1,
            before,
            crate::seqdb::OidMap::unrestricted(),
            "PSIBLAST"
        )
        .unwrap(),
        1
    );
}

/// How the pairwise formats join hits, and how outfmt 5 and 13 to 16 and the tables with `qcovs` do.
const BY_PREVIOUS: JoinedHits = JoinedHits {
    by_previous: true,
    by_first: false,
};
const BY_FIRST: JoinedHits = JoinedHits {
    by_previous: false,
    by_first: true,
};

/// The records of a subject that every load gives itself: its own is what the reports write.
fn listed(
    (ordinal, subject): (u32, &crate::report::db_subject::ParsedSubject),
) -> ListedRecord<'_> {
    ListedRecord {
        ordinal,
        own: subject,
        written: subject,
    }
}

/// `subject` with an empty Bioseq handle: the lookup of its Seq-align id gives the database
/// sequence `first` first, whose Bioseq NCBI's scope does not get for that id.
fn with_empty_handle(
    subject: crate::report::db_subject::ParsedSubject,
    first: u32,
) -> crate::report::db_subject::ParsedSubject {
    use crate::report::db_subject::{FoundInstead, GivenBuild, ScopeResolution};
    let first = crate::seqdb::DbSequence::of_unrestricted(first);
    let subject = subject.resolved(ScopeResolution {
        found: Some(FoundInstead::Sequence(first)),
        gives: Some(first),
        gives_build: GivenBuild::Null(320),
        ..ScopeResolution::default()
    });
    assert!(subject.scope_finds_none_of_other());
    subject
}

/// `[pdb|1ABC|A, gb|JHT00002.1|, pdb|1ABC|]` of tests/db_search/kb12i/pv4, the last with the empty
/// handle that NCBI gives it (its lookup gives pdb|1ABC|A, here sequence `chain`, first). The ids
/// of the first and the last match.
fn blank_chain_subjects(chain: u32) -> [crate::report::db_subject::ParsedSubject; 3] {
    let mut subjects = parsed_subjects("../kb12i/pv4").into_iter();
    let mut next = || subjects.next().unwrap();
    [next(), next(), with_empty_handle(next(), chain)]
}

/// The check's refusal of `subject`, whose handle is empty (`with_empty_handle` of `first`), next
/// to sequence `other` in the hits of query 2 as `-sorthits` orders them.
fn empty_handle_refusal(
    subject: (u32, &crate::report::db_subject::ParsedSubject),
    first: u32,
    other: u32,
) -> String {
    sorted_handle_refusal("-sorthits", subject, first, other)
}

/// `empty_handle_refusal` in the order of `sort`: `-sorthits`, or `-sorthsps` where it alone sorts.
fn sorted_handle_refusal(
    sort: &str,
    (ordinal, subject): (u32, &crate::report::db_subject::ParsedSubject),
    first: u32,
    other: u32,
) -> String {
    let id = subject.alignment_fasta();
    format!(
        "database sequence {ordinal} has the Seq-align id {}, by which NCBI BLAST+'s lookup gives \
         database sequence {first} first, whose Bioseq NCBI BLAST+'s scope does not get for that \
         id; the {sort} order of NCBI BLAST+ 2.17.0's outfmt 0 to 4 puts it next to database \
         sequence {other}, another hit of query 2 whose Seq-align id matches it, and the report \
         shows the two as one hit; this is not supported by LOSAT's BLASTP",
        String::from_utf8_lossy(&id)
    )
}

/// `check_joined_hits` for `subjects`, one HSP each, under `sort` (`-sorthits`, `-sorthsps`), and
/// whether it asked for the query's reads in the sort's order. The bit scores and the query starts
/// fall as the ordinal ids rise.
fn sorted_refusal(
    subjects: &[(u32, &crate::report::db_subject::ParsedSubject)],
    (hits, hsps): (Option<u8>, Option<u8>),
) -> (Result<()>, bool) {
    formats_refusal(subjects, &[0], (hits, hsps), 500)
}

/// `sorted_refusal` of a call that writes the pairwise formats `outfmts`, in that order, with
/// `-num_descriptions descriptions`.
fn formats_refusal(
    subjects: &[(u32, &crate::report::db_subject::ParsedSubject)],
    outfmts: &[i32],
    sort: (Option<u8>, Option<u8>),
    descriptions: usize,
) -> (Result<()>, bool) {
    loads_refusal(subjects, outfmts, sort, descriptions, &Default::default())
}

/// `formats_refusal` of the call's second query, whose reports load as `loads`.
fn loads_refusal(
    subjects: &[(u32, &crate::report::db_subject::ParsedSubject)],
    outfmts: &[i32],
    (hits, hsps): (Option<u8>, Option<u8>),
    descriptions: usize,
    loads: &crate::report::db_subject::HitLoads,
) -> (Result<()>, bool) {
    use crate::report::hit_sort::HspScores;
    let scores = |ordinal: u32| {
        let bits = 100.0 - f64::from(ordinal);
        let start = 100 - ordinal as usize;
        HspScores::of_values(bits, 1e-9, 30, 30, (start, start + 29), (1, 30))
    };
    scored_refusal(
        subjects,
        outfmts,
        (hits, hsps),
        (descriptions, loads),
        scores,
    )
}

/// `sorted_refusal` of a call of `-outfmt outfmt` and `-sorthits sort`, 1 to 4, which puts the
/// subjects in the order `order` of their ordinal ids: the bit scores, the identities and the query
/// cover fall in that order.
fn ordered_refusal(
    subjects: &[(u32, &crate::report::db_subject::ParsedSubject)],
    order: &[u32],
    outfmt: i32,
    sort: u8,
) -> (Result<()>, bool) {
    use crate::report::hit_sort::HspScores;
    let scores = |ordinal: u32| {
        let place = order.iter().position(|&own| own == ordinal).unwrap();
        let bits = 100.0 - place as f64;
        HspScores::of_values(bits, 1e-9, 30 - place as i64, 30, (1, 100 - place), (1, 30))
    };
    let loads = Default::default();
    scored_refusal(
        subjects,
        &[outfmt],
        (Some(sort), None),
        (500, &loads),
        scores,
    )
}

/// `loads_refusal` with the values `scores` of the HSP of each ordinal id.
fn scored_refusal(
    subjects: &[(u32, &crate::report::db_subject::ParsedSubject)],
    outfmts: &[i32],
    (hits, hsps): (Option<u8>, Option<u8>),
    (descriptions, loads): (usize, &crate::report::db_subject::HitLoads),
    scores: impl Fn(u32) -> crate::report::hit_sort::HspScores,
) -> (Result<()>, bool) {
    use crate::report::hit_sort::ReportSort;
    use crate::report::pairwise::{PairwiseReading, PairwiseView};
    use crate::report::x_pairwise_par::{QueryGroup, SortReread};
    let shown = crate::report::db_subject::Shown {
        descriptions,
        alignments: 250,
    };
    let reading = outfmts
        .iter()
        .filter_map(|&outfmt| {
            let format = crate::blastinput::app::ReportFormat::from_number(outfmt)?;
            Some(PairwiseView::of(format)?.reading(ReportSort { hits, hsps }, shown))
        })
        .reduce(PairwiseReading::with_later)
        .unwrap();
    let parsed = |ordinal: u32| {
        let mut subjects = subjects.iter();
        Some(subjects.find(|&&(own, _)| own == ordinal)?.1)
    };
    let asked = std::cell::Cell::new(false);
    let throws =
        |ordinal: u32| loads.load(ordinal as usize) == crate::report::db_subject::HitLoad::Throws;
    let finds: FindsInHits<'_> = Some(&throws);
    // The query's reads in the order of a sort, as every program's `pairwise_read_order` makes
    // them.
    let reads = |reading: PairwiseReading| {
        asked.set(true);
        Ok(QueryGroup::read_order(
            subjects.iter().map(|&(ordinal, _)| (ordinal, ordinal)),
            |&ordinal: &u32| scores(ordinal),
            crate::report::db_subject::read_joins(parsed),
            SortReread::BY_SUBJECTS,
            reading,
            false,
            None,
        ))
    };
    let result = check_joined_hits(
        1,
        (loads, 1, BY_PREVIOUS, finds),
        subjects.iter().map(|&(ordinal, _)| ordinal as usize),
        |key| Some(listed((key as u32, parsed(key as u32)?))),
        (Some(reading), reads),
        (crate::seqdb::OidMap::unrestricted(), "BLASTP"),
    );
    (result, asked.get())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1743-1766
// Pair 4 of pfound_v5 (6 and 7) with 8 between them in the search's order: `-sorthits 1` puts
// 7 right after 6, and NCBI's reread of the sorted Seq-aligns joins them, as LOSAT's does
// (`db_subject::rejoins_in_hit`), so they are written, and no order is built for the check. Next to
// each other in the search's order they are refused in every sort.
#[test]
fn matching_ids_that_other_hits_part_are_written_where_the_sort_joins_them() {
    let f = parsed_subjects("pfound_v5");
    let of = |ordinals: [u32; 3]| ordinals.map(|ordinal| (ordinal, &f[ordinal as usize]));
    for sort in [(Some(1), None), (Some(1), Some(2))] {
        let (result, asked) = sorted_refusal(&of([6, 8, 7]), sort);
        result.unwrap();
        assert!(!asked, "{sort:?}");
    }
    for sort in [(None, None), (Some(1), None), (None, Some(1))] {
        let (result, asked) = sorted_refusal(&of([8, 6, 7]), sort);
        let error = result.unwrap_err().to_string();
        assert!(
            error.contains("database sequences 6 and 7 follow each other in the hits of query 2"),
            "{sort:?}: {error}"
        );
        assert!(!asked, "{sort:?}");
    }
}

// `-sorthsps` alone keeps the order of the hits, and none of them shows two subjects: the parted
// pair stays apart, whether both have their Bioseqs (no order built) or one's handle is empty.
#[test]
fn a_sort_of_the_hsps_alone_joins_no_pair_that_other_hits_part() {
    let f = parsed_subjects("pfound_v5");
    let [chain, record, blank] = blank_chain_subjects(6);
    let full = [6u32, 8, 7].map(|ordinal| (ordinal, &f[ordinal as usize]));
    let empty = [(6, &chain), (8, &record), (7, &blank)];
    for sort in [(None, Some(1)), (Some(0), Some(2))] {
        for (hits, reads) in [(&full, false), (&empty, true)] {
            let (result, asked) = sorted_refusal(hits, sort);
            result.unwrap();
            assert_eq!(asked, reads, "{sort:?}");
        }
    }
}

// psort_hs: gb|JHT00001| finds gb|JHT00001.1|, a copy for the report; gb|JHT00001.2| matches the
// first, not the one before it. Formats that compare with the hit's first are refused, outfmt 0 is
// not. In the order gb|JHT00001.1|, gb|JHT00001|, gb|JHT00001.2| it is the other way round: the
// third matches the one before it alone, which NCBI's outfmt 5 shows in a hit of its own.
#[test]
fn a_subject_is_refused_by_the_subject_of_the_hit_that_each_format_compares_it_with() {
    let bare = genbank_subject("JHT00001", None);
    let first = genbank_subject("JHT00001", Some(1));
    let held = crate::report::db_subject::ParsedSubject::shown_by(&first, 0, &bare).unwrap();
    let second = genbank_subject("JHT00001", Some(2));
    let refused_records = |subjects: &[ListedRecord<'_>], joined| {
        refuse_joined_hits(
            0,
            subjects.iter().copied().map(Some),
            (usize::MAX, joined),
            None,
            (crate::seqdb::OidMap::unrestricted(), "BLASTP"),
        )
        .map_err(|error| error.to_string())
    };
    let refused = |subjects: [(u32, &crate::report::db_subject::ParsedSubject); 3], joined| {
        refused_records(&subjects.map(listed), joined)
    };
    // Not refused, and no subject has an empty handle.
    let hits = [(1, &held), (0, &first), (2, &second)];
    assert_eq!(refused(hits, BY_PREVIOUS), Ok(false));
    assert_eq!(
        refused(hits, BY_FIRST.or(BY_PREVIOUS)),
        refused(hits, BY_FIRST)
    );
    let error = refused(hits, BY_FIRST).unwrap_err();
    assert!(
        error.contains(
            "database sequences 1 and 2 are in the hits of query 1 with only sequences between \
             them that NCBI BLAST+ shows in the hit of the first, and have Seq-align ids that it \
             takes for one sequence (its outfmt 5 and 13 to 16 reports show their alignments as \
             one hit, its tabular qcovs and BLASTN's qcovus count them as one) but are not copies"
        ),
        "{error}"
    );
    let hits = [(0, &first), (1, &held), (2, &second)];
    assert_eq!(refused(hits, BY_FIRST), Ok(false));
    for joined in [BY_PREVIOUS, BY_PREVIOUS.or(BY_FIRST)] {
        let error = refused(hits, joined).unwrap_err();
        assert!(
            error.contains(
                "database sequences 1 and 2 follow each other in the hits of query 1 and have \
                 Seq-align ids that NCBI BLAST+ takes for one sequence (its outfmt 0 to 4 reports \
                 show their alignments as one hit) but are not copies"
            ),
            "{error}"
        );
    }
    // The hit's first and its neighbour at once: every format that joins them.
    let error = refused([(0, &first), (1, &bare), (2, &second)], BY_FIRST).unwrap_err();
    assert!(
        error.contains(
            "database sequences 0 and 1 follow each other in the hits of query 1 and have \
             Seq-align ids that NCBI BLAST+ takes for one sequence (its outfmt 0 to 5 and 13 to 16 \
             reports show their alignments as one hit, its tabular qcovs and BLASTN's qcovus count \
             them as one) but are not copies"
        ),
        "{error}"
    );
    for joined in [BY_FIRST, BY_PREVIOUS] {
        assert_eq!(
            refused([(2, &second), (0, &first), (1, &held)], joined),
            Ok(false)
        );
    }
    // The record that the reports write tells copies: gb|JHT00001| written as the record of
    // gb|JHT00001.1| is its copy, written as its own is not.
    let own_bare = |written| ListedRecord {
        ordinal: 1,
        own: &bare,
        written,
    };
    for joined in [BY_FIRST, BY_PREVIOUS] {
        assert_eq!(
            refused_records(&[own_bare(&held), listed((0, &first))], joined),
            Ok(false)
        );
        refused_records(&[own_bare(&bare), listed((0, &first))], joined).unwrap_err();
        // Its own record tells whether the ids match: gb|JHT00001| matches gb|JHT00001.2|, the id
        // of the record written for it (gb|JHT00001.1|) does not.
        let error = refused_records(&[listed((2, &second)), own_bare(&first)], joined).unwrap_err();
        assert!(
            error.contains("database sequences 2 and 1 follow each other in the hits of query 1"),
            "{error}"
        );
    }
}

/// The subject `gb|<accession>|` with the version `version`.
fn genbank_subject(
    accession: &str,
    version: Option<i32>,
) -> crate::report::db_subject::ParsedSubject {
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::model::{ParsedSeqId, TextseqId};
    crate::report::db_subject::ParsedSubject::new(DeflineSet {
        deflines: vec![BlastDefline {
            title: Some(b"t".to_vec()),
            ids: vec![ParsedSeqId::Genbank(TextseqId {
                accession: Some(accession.as_bytes().to_vec()),
                version,
                ..Default::default()
            })],
            ..BlastDefline::default()
        }],
        utf8: false,
    })
    .unwrap()
}

// NCBI BLAST+ 2.17.0 (`-parse_seqids` database of gb|AAA11111|, .1 and .2): the ID of the first
// finds the second, so the two are one hit, and .1 does not match .2. `-sorthsps 2` puts the HSP
// of the ID without a version last in that hit; it matches .2, which NCBI then shows in the hit, as
// LOSAT does. Only where .2's handle is empty is it refused there, so `-sorthsps` alone is asked
// too.
#[test]
fn a_joined_hit_that_ends_on_its_other_subject_is_checked_against_the_next_hit() {
    use crate::report::db_subject::ParsedSubject;
    let subject = |version| genbank_subject("AAA11111", version);
    let (first, second) = (subject(Some(1)), subject(Some(2)));
    let found = ParsedSubject::shown_by(&first, 0, &subject(None)).unwrap();
    let hits = [(0u32, &found), (1, &first), (2, &second)];
    for hsps in [None, Some(1), Some(2)] {
        for sort in [(None, hsps), (Some(0), hsps)] {
            let (result, asked) = sorted_refusal(&hits, sort);
            result.unwrap();
            assert!(!asked, "{sort:?}");
        }
    }
    let empty = with_empty_handle(second, 1);
    let hits = [(0u32, &found), (1, &first), (2, &empty)];
    for sort in [(None, None), (Some(0), None)] {
        let (result, asked) = sorted_refusal(&hits, sort);
        result.unwrap();
        assert!(!asked, "{sort:?}");
    }
    // By the score, the hit still ends on .1.
    let (result, asked) = sorted_refusal(&hits, (None, Some(1)));
    result.unwrap();
    assert!(asked);
    for sort in [(None, Some(2)), (Some(0), Some(2))] {
        let error = sorted_refusal(&hits, sort).0.unwrap_err().to_string();
        let refusal = sorted_handle_refusal("-sorthsps", (2, &empty), 1, 0);
        assert_eq!(error, refusal, "{sort:?}");
    }
}

// The rule of a hit that shows a sequence found as a query (`gb|JHT00001|` here): NCBI's
// `HspListToHitList` joins each subject to the one before it, so `.1`, the found one and `.2` are
// one hit in the search's order. LOSAT writes the found sequence beside copies of one record alone
// in that order, and refuses the rest. Sequences that the sort alone joins, to each other or to
// such a hit, are written, each compared with the one before it, as any others
// (`db_subject::rejoins_in_hit`), and no order is built for the check.
#[test]
fn a_found_sequence_is_joined_to_copies_of_one_record_alone() {
    let first = genbank_subject("JHT00001", Some(1));
    let second = genbank_subject("JHT00001", Some(2));
    let found = genbank_subject("JHT00001", None).found_as_query();
    let other = genbank_subject("BBB22222", Some(1));
    let sorts = [
        (None, None),
        (None, Some(2)),
        (Some(1), None),
        (Some(3), Some(2)),
    ];
    for hits in [
        &[(0u32, &first), (1, &found)][..],
        &[(0, &found), (1, &first)],
        &[(0, &first), (1, &found), (2, &first)],
        &[(0, &found), (1, &found)],
        // Two sequences found as a query and two copies of the record that matches both.
        &[(0, &found), (1, &first), (2, &first), (3, &found)],
        &[(0, &first), (1, &found), (2, &found), (3, &first)],
    ] {
        for sort in sorts {
            for outfmt in [0, 1] {
                (formats_refusal(hits, &[outfmt], sort, 500).0)
                    .unwrap_or_else(|error| panic!("{hits:?} {sort:?} {outfmt}: {error}"));
            }
        }
    }
    let refusal = |hits: &[_], outfmt, sort| {
        let (result, _) = formats_refusal(hits, &[outfmt], sort, 500);
        result.unwrap_err().to_string()
    };
    // The first two of the hit are named, as where neither is found as a query.
    let chain = [(0, &first), (1, &found), (2, &second)];
    let unmarked = genbank_subject("JHT00001", None);
    let alone = refusal(&[(0, &first), (1, &unmarked)], 0, (None, None));
    for sort in sorts {
        for outfmt in [0, 1] {
            assert_eq!(refusal(&chain, outfmt, sort), alone, "{sort:?} {outfmt}");
        }
    }
    // The search's order parts the three; the sort alone puts them next to each other.
    let parted = [
        (0, &first),
        (3, &other),
        (2, &second),
        (4, &other),
        (1, &found),
    ];
    let order = [0, 1, 2, 3, 4];
    let (result, asked) = ordered_refusal(&parted, &order, 0, 3);
    result.unwrap();
    assert!(!asked);
    // The search's order has the found one and `.1` in one hit, next to which the sort puts `.2`,
    // or a copy of `.1`.
    let third = [(0, &first), (1, &found), (3, &other), (2, &second)];
    let copy = [(0, &first), (1, &found), (3, &other), (2, &first)];
    for outfmt in [0, 1] {
        for hits in [&third, &copy] {
            let (result, asked) = ordered_refusal(hits, &order, outfmt, 3);
            result.unwrap();
            assert!(!asked, "{outfmt}");
        }
    }
    // The found one first: `.2` is in no hit of it until `-sorthsps` puts the found one after `.1`.
    let after = [(0, &found), (1, &first), (2, &second)];
    for sort in sorts {
        let (result, asked) = sorted_refusal(&after, sort);
        result.unwrap();
        assert!(!asked, "{sort:?}");
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1952-1981
// NCBI loads each alignment's subject by its own Seq-align id, so a sequence whose lookup throws
// beside one found as a query has the line of a skipped alignment (outfmt 0), or ends the run
// (outfmt 1). LOSAT refuses such a hit of the search's order and writes that of a sort. It refuses
// also a sequence for which NCBI's scope gets no Bioseq. The coverage of a table's hit reads no
// Bioseq.
#[test]
fn a_found_sequence_is_not_joined_to_one_whose_load_throws() {
    use crate::ncbi_exception::NcbiException;
    let first = genbank_subject("JHT00001", Some(1));
    let found = genbank_subject("JHT00001", None).found_as_query();
    let other = genbank_subject("BBB22222", Some(1));
    let throws = |key| {
        let message = "DB contains no accession info.";
        let site = crate::seqdb::lookup_throw_site(message.as_bytes()).unwrap();
        let exception = NcbiException::new(site, message);
        crate::report::db_subject::HitLoads::of_throws([(key, exception)])
    };
    let hits = [(0u32, &found), (1, &first)];
    for sort in [(None, None), (None, Some(2)), (Some(1), None)] {
        for outfmt in [0, 1] {
            let (result, _) = loads_refusal(&hits, &[outfmt], sort, 500, &throws(1));
            let error = result.unwrap_err().to_string();
            assert!(
                error.contains("database sequences 0 and 1 follow each other"),
                "{sort:?} {outfmt}: {error}"
            );
        }
    }
    // Another sequence's throw does not concern the hit.
    let three = [(0u32, &found), (1, &first), (2, &other)];
    (loads_refusal(&three, &[0], (None, None), 500, &throws(2)).0).unwrap();
    // The sort alone joins the two: written, each alignment by its own subject's load.
    let parted = [(0u32, &found), (2, &other), (1, &first)];
    (loads_refusal(&parted, &[0], (Some(1), None), 500, &throws(1)).0).unwrap();
    let throwing = |ordinal: u32| ordinal == 1;
    let covered = |joined| {
        refuse_joined_hits(
            0,
            hits.map(|hit| Some(listed(hit))),
            (usize::MAX, joined),
            Some(&throwing),
            (crate::seqdb::OidMap::unrestricted(), "BLASTX"),
        )
        .is_ok()
    };
    assert!(covered(BY_FIRST));
    assert!(!covered(BY_PREVIOUS));
}

// A sequence found as a query is joined to any other by the ids (`joins_as_copy`), which does not
// tell the hits of the search's order from those that the sort alone makes: beside an empty handle
// that the sort puts next to it, the hit is refused as where no query is found. The found one's own
// lookup is never made, so it has no empty handle.
#[test]
fn a_found_sequence_that_a_sort_puts_next_to_an_empty_handle_is_refused() {
    let [chain, record, blank] = blank_chain_subjects(6);
    let found = chain.found_as_query();
    for chain in [&chain, &found] {
        let hits = [(6u32, chain), (8, &record), (7, &blank)];
        let (result, asked) = sorted_refusal(&hits, (Some(1), None));
        assert_eq!(
            result.unwrap_err().to_string(),
            empty_handle_refusal((7, &blank), 6, 6)
        );
        assert!(asked);
    }
    let found = blank.found_as_query();
    let hits = [(6u32, &chain), (8, &record), (7, &found)];
    let (result, asked) = sorted_refusal(&hits, (Some(1), None));
    result.unwrap();
    assert!(!asked);
}

// Outfmt 1 to 4 do not read `-sorthsps`, so a call of outfmt 0 and one of them has two sorts, and
// each is checked for an empty handle's hit (.2's here), whichever format is first.
#[test]
fn a_call_of_several_pairwise_formats_is_checked_in_the_sort_of_each() {
    use crate::report::db_subject::ParsedSubject;
    let subject = |version| genbank_subject("AAA11111", version);
    let (first, second) = (subject(Some(1)), with_empty_handle(subject(Some(2)), 1));
    let found = ParsedSubject::shown_by(&first, 0, &subject(None)).unwrap();
    let apart = genbank_subject("BBB22222", Some(1));
    // `-sorthsps 2` ends the joined hit on the ID without a version in outfmt 0 only.
    let outfmt_0 = [(0u32, &found), (1, &first), (2, &second)];
    // `-sorthits 2` puts .2 right after the joined hit, which ends on the ID without a version in
    // outfmt 1 and, by `-sorthsps 1`, on .1 in outfmt 0.
    let outfmt_1 = [(1u32, &first), (0, &found), (3, &apart), (2, &second)];
    for (hits, sort, by, joins, other) in [
        (&outfmt_0[..], (None, Some(2)), "-sorthsps", 0, 1),
        (&outfmt_1[..], (Some(2), Some(1)), "-sorthits", 1, 0),
    ] {
        formats_refusal(hits, &[other], sort, 500).0.unwrap();
        for outfmts in [&[joins][..], &[joins, other], &[other, joins]] {
            let error = formats_refusal(hits, outfmts, sort, 500).0.unwrap_err();
            assert_eq!(
                error.to_string(),
                sorted_handle_refusal(by, (2, &second), 1, 0),
                "{outfmts:?}"
            );
        }
    }
}

// NCBI BLAST+ 2.17.0 (rows db.sortjoin.*.m2.sh2.nd0.1): outfmt 1 to 4 show which hits are joined
// in the description table alone, so without descriptions the sort's join of an empty handle's hit
// is not refused; outfmt 0 shows it in the headings of the alignments too, whichever format is
// first.
#[test]
fn the_sort_of_a_query_anchored_report_without_descriptions_is_not_checked() {
    let [chain, record, blank] = blank_chain_subjects(6);
    // `-sorthits 1`: the chain, then the blank chain.
    let hits = [(6u32, &chain), (8, &record), (7, &blank)];
    let sort = (Some(1), None);
    for outfmts in [&[1][..], &[2], &[3], &[4], &[1, 3]] {
        let (result, asked) = formats_refusal(&hits, outfmts, sort, 0);
        result.unwrap();
        assert!(!asked, "{outfmts:?}");
        formats_refusal(&hits, outfmts, sort, 1).0.unwrap_err();
    }
    for outfmts in [&[0][..], &[0, 1], &[1, 0], &[1, 3, 0]] {
        formats_refusal(&hits, outfmts, sort, 0).0.unwrap_err();
    }
}

// NCBI BLAST+ 2.17.0 (rows db.sortjoin.*.m2.sh2.nd1.1, .nd2.1): the description table takes
// the Seq-aligns after its last line's into that line while their ids match, so a pair on the last
// line is joined there and one behind it is not shown. Outfmt 0 shows the pair in the headings of
// the alignments, whichever format is first. The pair here is one with an empty handle, which alone
// is refused after a sort.
#[test]
fn a_pair_behind_the_description_table_of_a_query_anchored_report_is_not_refused() {
    let [chain, record, blank] = blank_chain_subjects(6);
    let other = genbank_subject("BBB22222", Some(1));
    // `-sorthits 1`: 0, then the pair 6 and 7, then 8.
    let hits = [(6u32, &chain), (8, &record), (7, &blank), (0, &other)];
    let sort = (Some(1), None);
    let refused = |outfmts: &[i32], descriptions| {
        let error = formats_refusal(&hits, outfmts, sort, descriptions)
            .0
            .err()?;
        Some(error.to_string())
    };
    for outfmts in [&[1][..], &[2], &[3], &[4], &[1, 3]] {
        assert_eq!(refused(outfmts, 1), None, "{outfmts:?}");
        let error = refused(outfmts, 2).unwrap();
        assert_eq!(
            error,
            empty_handle_refusal((7, &blank), 6, 6),
            "{outfmts:?}"
        );
    }
    // One sort, two numbers of hits: the larger one holds.
    for outfmts in [&[0][..], &[0, 1], &[1, 0], &[1, 3, 0]] {
        assert!(refused(outfmts, 1).is_some(), "{outfmts:?}");
    }
}

// NCBI BLAST+ 2.17.0 (psort_m2 searched with a copy of its gb|JHT00002.1|, `-sorthits 2`): copies of
// one record before the pair are one line of the description table (the pair's second here with an
// empty handle, which alone is refused after a sort).
#[test]
fn copies_before_the_pair_count_as_one_line_of_the_description_table() {
    let copy = genbank_subject("BBB22222", Some(1));
    let (first, second) = (
        genbank_subject("AAA11111", None),
        with_empty_handle(genbank_subject("AAA11111", Some(1)), 2),
    );
    // `-sorthits 1`: the two copies, then the pair.
    let hits = [(0u32, &copy), (2, &first), (1, &copy), (3, &second)];
    formats_refusal(&hits, &[1], (Some(1), None), 1).0.unwrap();
    let error = formats_refusal(&hits, &[1], (Some(1), None), 2)
        .0
        .unwrap_err()
        .to_string();
    assert_eq!(error, empty_handle_refusal((3, &second), 2, 2));
}

/// The loads of a call of an outfmt 0 whose run ended in the report `report`, at its first
/// alignment, after `lines` description lines.
fn run_ended_in(report: usize, lines: usize) -> crate::report::db_subject::HitLoads {
    use crate::report::db_subject::{
        AfterThrow, FoundInstead, HitLoads, LoadsBefore, LookupFailure, PairwiseReads, ReportKeys,
        RunThrow,
    };
    let throws = genbank_subject("CCC33333", Some(1)).found_instead(Some(FoundInstead::Failed(
        LookupFailure::ncbi(crate::seqdb::tax_files::NO_ACCESSION_INFO),
    )));
    let loads = HitLoads::of(
        LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::SkipsAlignment {
            html: false,
        })),
        (0..=report).map(|number| {
            let reads = if number == report {
                PairwiseReads {
                    hits: (0..lines.max(1)).map(|hit| vec![hit]).collect(),
                    described: (0..lines).map(|hit| (hit, 0)).collect(),
                    aligned: 1,
                }
            } else {
                PairwiseReads::default()
            };
            (true, ReportKeys::Pairwise(reads))
        }),
        |key| (key == 0).then_some(&throws),
        |_, _| 0,
    );
    assert!(loads.reaches(report) && !loads.reaches(report + 1));
    loads
}

// NCBI BLAST+ 2.17.0 (t5/ppig1 with ids/psort_m2, `-sorthits 2`): the application ends at the
// report whose load throws, so a pair of a later query's hits is in no output: neither one that is
// refused in the search's order nor one of an empty handle that a sort joins.
#[test]
fn a_pair_of_a_query_after_the_end_of_the_run_is_not_refused() {
    let [chain, record, blank] = blank_chain_subjects(6);
    let next = [(6u32, &chain), (7, &blank)];
    let parted = [(6u32, &chain), (8, &record), (7, &blank)];
    for (hits, sort) in [
        (&next[..], (None, None)),
        (&next, (None, Some(2))),
        (&next, (Some(1), None)),
        (&parted, (Some(1), None)),
    ] {
        for outfmt in [0, 1] {
            let refused = |loads| loads_refusal(hits, &[outfmt], sort, 500, &loads);
            let (result, asked) = refused(run_ended_in(0, 9));
            result.unwrap();
            assert!(!asked, "{outfmt} {sort:?}");
            // The run reaches a query before its end.
            refused(run_ended_in(2, 0)).0.unwrap_err();
            refused(Default::default()).0.unwrap_err();
        }
    }
}

// NCBI BLAST+ 2.17.0 (one query that finds ids/pdupe_at and the pair of ids/pfound_v5,
// PRE_FETCH_SEQS_LIMIT=0): the report that ends at its first alignment shows the pair as one
// description line, which `-num_descriptions` 0 and 1 leave out.
#[test]
fn a_pair_of_the_query_that_ends_the_run_is_refused_on_its_description_lines_alone() {
    let f = parsed_subjects("pfound_v5");
    let of = |ordinals: [u32; 3]| ordinals.map(|ordinal| (ordinal, &f[ordinal as usize]));
    // The pair (6 and 7) is the second hit in the search's order.
    let next = of([0, 6, 7]);
    for sort in [(None, None), (Some(0), None)] {
        for lines in 0..4 {
            let (result, _) = loads_refusal(&next, &[0], sort, lines, &run_ended_in(1, lines));
            assert_eq!(result.is_err(), lines > 1, "{sort:?} {lines}");
        }
    }
    // Only `-sorthits 1` makes it the first (6, 7, 8): refused where a handle is empty.
    let [chain, record, blank] = blank_chain_subjects(6);
    let parted = [(6u32, &chain), (8, &record), (7, &blank)];
    for lines in 0..3 {
        let sort = (Some(1), None);
        let (result, _) = loads_refusal(&parted, &[0], sort, lines, &run_ended_in(1, lines));
        assert_eq!(result.is_err(), lines > 0, "{lines}");
    }
    // NCBI sorts the pair of the search's order as one hit, by its total score and with the HSPs
    // of both, so the lines and the first alignment may be others than LOSAT's: refused whatever
    // the lines.
    for sort in [(Some(2), None), (None, Some(2)), (Some(0), Some(1))] {
        let (result, _) = loads_refusal(&next, &[0], sort, 0, &run_ended_in(1, 0));
        result.unwrap_err();
    }
}

// The report wrote one line, .2's. `-sorthsps 1` begins the next hit, a joined one of .1 and the
// ID without a version, with the latter, which NCBI takes into that line, as LOSAT does; refused
// where .2's handle is empty.
#[test]
fn a_hit_after_the_written_lines_that_begins_with_its_other_subject_is_checked() {
    use crate::report::db_subject::ParsedSubject;
    let subject = |version| genbank_subject("AAA11111", version);
    let (first, second) = (subject(Some(1)), subject(Some(2)));
    let found = ParsedSubject::shown_by(&first, 0, &subject(None)).unwrap();
    let hits = [(2u32, &second), (1, &first), (0, &found)];
    let (result, asked) = loads_refusal(&hits, &[0], (None, Some(1)), 1, &run_ended_in(1, 1));
    result.unwrap();
    assert!(!asked);
    let empty = with_empty_handle(second.clone(), 1);
    let hits = [(2u32, &empty), (1, &first), (0, &found)];
    let refused = |sort, lines| loads_refusal(&hits, &[0], sort, lines, &run_ended_in(1, lines)).0;
    let error = refused((None, Some(1)), 1).unwrap_err().to_string();
    let refusal = sorted_handle_refusal("-sorthsps", (2, &empty), 1, 0);
    assert_eq!(error, refusal);
    refused((None, Some(1)), 0).unwrap();
    // In the search's order the hit begins with .1.
    refused((None, None), 1).unwrap();
    // The same where .1 and the ID without a version are two records: NCBI joins them before it
    // sorts their HSPs, LOSAT refuses them.
    let apart = subject(None);
    let hits = [(2u32, &second), (1, &first), (0, &apart)];
    let (result, _) = loads_refusal(&hits, &[0], (None, Some(1)), 1, &run_ended_in(1, 1));
    let error = result.unwrap_err().to_string();
    assert!(
        error.contains("database sequences 1 and 0 follow each other in the hits of query 2"),
        "{error}"
    );
}

// One subject of each pair, and both of one: LOSAT joins them in the sort's order as NCBI does
// where they have their Bioseqs, so no order is built for the check.
#[test]
fn the_check_of_the_sort_reads_no_hsp_where_no_handle_is_empty() {
    let f = parsed_subjects("pfound_v5");
    for ordinals in [[0u32, 2, 6, 8], [6, 2, 7, 8]] {
        let hits = ordinals.map(|ordinal| (ordinal, &f[ordinal as usize]));
        for sort in [(Some(1), None), (Some(4), Some(2)), (None, Some(2))] {
            let (result, asked) = sorted_refusal(&hits, sort);
            result.unwrap();
            assert!(!asked, "{ordinals:?} {sort:?}");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1743-1766
// Line DBID item pdbblank, reviews 2 (S2) and 3 (S-a) (rows db.kb12i.blastp.pv4.f0s1 to f0s4, and
// db.id.blastn.look.all.0s2): an empty Bioseq handle whose lookup gives another sequence first is
// written as any subject, and with -sorthits 1 to 4 refused where the sort puts it next to a hit
// whose Seq-align id matches its own, which NCBI then shows with it as one hit. Where the sort
// keeps the two apart (pv4's -sorthits 1 and 3: pdb|1ABC|, gb|JHT00002.1|, pdb|1ABC|A) and where no
// hit's id matches (`lcl|300` beside `bbs|300`), it is written, and so are two subjects that have
// their Bioseqs, which LOSAT joins as NCBI does (line WQA D63-sh1).
#[test]
fn a_sorted_report_refuses_an_empty_handle_only_next_to_a_hit_of_a_matching_id() {
    // pv4 holds pdb|1ABC|A (0), gb|JHT00002.1| (1) and pdb|1ABC| (2).
    let [chain, record, blank] = blank_chain_subjects(0);
    // The blank chain two hits after pdb|1ABC|A: no neighbours whose ids match in the hit list.
    let apart = [(0, &chain), (1, &record), (2, &blank)];
    sorted_refusal(&apart, (None, None)).0.unwrap();
    // The same with a blank chain that its own lookup finds.
    let own = parsed_subjects("../kb12i/pv4").pop().unwrap();
    let found = [(0, &chain), (1, &record), (2, &own)];
    // No other hit whose id matches the blank chain's.
    let alone = [(1, &record), (2, &blank)];
    // An empty handle whose Seq-align id matches no hit's (gb|JHT00002.1| beside pdb|1ABC|A, as
    // lcl|300 beside bbs|300).
    let unmatched = with_empty_handle(record.clone(), 0);
    let lone = [(0, &chain), (1, &unmatched)];
    for (outfmt, sort) in (0..=4).flat_map(|outfmt| (1..=4).map(move |sort| (outfmt, sort))) {
        // NCBI's -sorthits 1 and 3 of pv4 (pdb|1ABC|, gb|JHT00002.1|, pdb|1ABC|A, rows f0s1 and
        // f0s3) and any other order that keeps the two apart: written.
        for order in [[2, 1, 0], [0, 1, 2]] {
            let (result, asked) = ordered_refusal(&apart, &order, outfmt, sort);
            result.unwrap();
            assert!(asked, "{outfmt} {sort} {order:?}");
        }
        // NCBI's -sorthits 2 and 4 (gb|JHT00002.1|, then pdb|1ABC| next to pdb|1ABC|A, rows f0s2
        // and f0s4), and the blank chain after pdb|1ABC|A: refused, whichever comes first.
        for order in [[1, 2, 0], [0, 2, 1]] {
            let (result, _) = ordered_refusal(&apart, &order, outfmt, sort);
            assert_eq!(
                result.unwrap_err().to_string(),
                empty_handle_refusal((2, &blank), 0, 0),
                "{outfmt} {sort} {order:?}"
            );
        }
        // No two ids match: written in any order.
        for (hits, orders) in [(&alone, [[1, 2], [2, 1]]), (&lone, [[0, 1], [1, 0]])] {
            for order in orders {
                let (result, asked) = ordered_refusal(hits, &order, outfmt, sort);
                result.unwrap();
                assert!(asked, "{outfmt} {sort} {order:?}");
            }
        }
        // A hit list none of whose subjects has such an empty handle builds no order (review 4 N-4
        // of the item), also where the sort joins two of its hits: written.
        for order in [[2, 1, 0], [0, 1, 2], [1, 2, 0], [0, 2, 1]] {
            for hits in [&found[..], &found[..2]] {
                let (result, asked) = ordered_refusal(hits, &order, outfmt, sort);
                result.unwrap();
                assert!(!asked, "{outfmt} {sort} {order:?}");
            }
        }
    }
}

/// The residues between the two sentinel bytes.
fn stored(residues: &[u8]) -> Vec<u8> {
    let mut bytes = vec![NCBISTDAA_GAP];
    bytes.extend_from_slice(residues);
    bytes.push(NCBISTDAA_GAP);
    bytes
}

fn check(residues: &[u8]) -> std::result::Result<(), String> {
    protein_defect(&stored(residues)).map_err(|defect| {
        defect
            .refusal(crate::seqdb::Oid::of_unrestricted(7), "BLASTX")
            .to_string()
    })
}

/// The check as an `all` over the residues.
fn accepted_by_all(residues: &[u8]) -> bool {
    residues
        .iter()
        .all(|&residue| usize::from(residue) < BLASTAA_SIZE)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:1559-1593 (cited at
// `protein_defect`): the bytes past the matrix are what the check refuses; the gap
// byte is a residue of the matrix. Not a port of an NCBI unit case.
#[test]
fn the_check_accepts_the_letters_and_names_the_first_bad_byte() {
    let first = NCBISTDAA_GAP + 1;
    let last = (BLASTAA_SIZE - 1) as u8;
    assert_eq!(check(&[]), Ok(()));
    assert_eq!(check(&[first]), Ok(()));
    assert_eq!(check(&[last]), Ok(()));
    assert_eq!(check(&[NCBISTDAA_GAP]), Ok(()));
    let letters: Vec<u8> = (0..1_000)
        .map(|i| [first, last, NCBISTDAA_GAP][i % 3])
        .collect();
    assert_eq!(check(&letters), Ok(()));
    for bad in [BLASTAA_SIZE as u8, 255] {
        for length in [1, 2, 31, 32, 33, 100, 1_000] {
            for at in [0, length / 2, length - 1] {
                let mut residues = letters[..length].to_vec();
                residues[at] = bad;
                let error = check(&residues).unwrap_err();
                assert!(
                    error.contains("no NCBIstdaa residue")
                        && error.contains(&format!("position {},", at + 1)),
                    "byte {bad} at {at} of {length}: {error}"
                );
            }
        }
    }
    // The sentinels.
    assert_eq!(
        protein_defect(&[1, first, 0]),
        Err(ProteinDefect::Sentinels)
    );
    assert_eq!(
        protein_defect(&[0, first, 1]),
        Err(ProteinDefect::Sentinels)
    );
}

// Random residues around the letters' bounds: the single pass accepts exactly what an `all`
// accepts.
#[test]
fn the_check_accepts_what_the_check_before_it_accepted() {
    let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed
    };
    for case in 0..2_000 {
        let length = (next() % 200) as usize;
        let mut residues: Vec<u8> = (0..length).map(|_| 1 + (next() % 27) as u8).collect();
        if case % 2 == 0 && length > 0 {
            let at = (next() as usize) % length;
            residues[at] = [0, 27, 28, 29, 254, 255][(next() % 6) as usize];
        }
        assert_eq!(
            check(&residues).is_ok(),
            accepted_by_all(&residues),
            "{residues:?}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1146-1155
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:768-788
/// A load of a subject with a taxid where a file of the taxonomy database does not open
/// (`SeqDbError::TaxdbThrows`) is LOSAT's refusal, in words that say what the user can do, which
/// the batch's prefetch alone catches (`batch_prefetch`, in a run whose formats NCBI writes the
/// same: `db_subject::unchanged_by_load_throws`); any other refusal of the taxonomy database is
/// not caught there (line WQA D18b, 2026-11-21; review 1, L1: `slen` and the organism report are
/// written the same).
#[test]
fn a_taxonomy_file_that_throws_is_a_refusal_that_the_prefetch_alone_catches() {
    use crate::blastinput::app::Program;
    let path = std::path::PathBuf::from("/d/taxdb.bti");
    // The exception that `SeqDbError::memory_file_exception` makes on Unix for this file. It is
    // written out here because `memory_file_exception` makes none on Windows, where LOSAT does not
    // have NCBI's system text (`ncbi_strerror`).
    let exception = crate::ncbi_exception::NcbiException::new(
        crate::ncbi_exception::ThrowSite {
            file: "src/corelib/ncbifile.cpp",
            line: 5945,
            kind: "CFileException::eMemoryMap",
            function: Some("ncbi::CMemoryFileMap::x_Open"),
        },
        "CMemoryFile: Cannot memory map file '/d/taxdb.bti':Permission denied",
    );
    #[cfg(unix)]
    assert_eq!(
        Some(&exception),
        SeqDbError::Open {
            path: path.clone(),
            source: std::io::Error::from_raw_os_error(13),
        }
        .memory_file_exception()
        .as_ref()
    );
    let error = taxdb_error(
        SeqDbError::TaxdbThrows {
            path: path.clone(),
            reason: "Permission denied".to_owned(),
            exception: Box::new(exception),
        },
        "BLASTP",
    );
    assert!(error.is::<TaxonomyRefusal>());
    assert!(TaxonomyRefusal::of_load_that_throws(&error));
    assert_eq!(
        format!("{error:#}"),
        "/d/taxdb.bti cannot be opened: Permission denied; NCBI BLAST+ 2.17.0 then fails at \
         each taxonomy lookup and writes this output differently or stops, which LOSAT's BLASTP \
         does not support; make the file readable, or move it off the BLASTDB path"
    );
    let other = taxdb_error(
        SeqDbError::Unsupported {
            path,
            message: "Permission denied (os error 13)".to_owned(),
        },
        "BLASTP",
    );
    assert!(other.is::<TaxonomyRefusal>());
    assert!(!TaxonomyRefusal::of_load_that_throws(&other));
    // The formats that NCBI writes the same: a table of fields that load no subject (`slen` and
    // the coordinates included, not the letters or the subject's ids), the organism report, the
    // Seq-annots.
    for (outfmts, unchanged) in [
        (&["6 qseqid evalue bitscore"][..], true),
        (&["6 qseqid slen"][..], true),
        (&["6 qseqid sstart send length"][..], true),
        (&["18"][..], true),
        (&["8"][..], true),
        (&["6 qseqid sseqid"][..], false),
        (&["6 qseqid pident"][..], false),
        (&["6"][..], false),
        (&["6 qseqid evalue bitscore", "0"][..], false),
        (&["5"][..], false),
        (&["15"][..], false),
    ] {
        assert_eq!(
            crate::report::db_subject::unchanged_by_load_throws_outfmts(
                outfmts.iter().copied(),
                Program::Blastp,
                crate::report::archive::options::RequestKind::Blastp,
            ),
            unchanged,
            "{outfmts:?}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:259-277
/// A lookup that reads a record of an empty taxdb.btd (NCBI maps it as a null pointer and
/// crashes there) fails the query batch whose loads make it, after the reports of the batches
/// before (`batch_loads_error`, line DBID rf-1), in the words of LOSAT's refusal of the database;
/// a record past the mapping of a file that is not empty (NCBI's bytes depend on its memory map),
/// a file that throws, and any other error are returned as they are.
#[test]
fn a_lookup_of_a_null_mapped_record_fails_its_batch_after_the_reports_before() {
    let path = std::path::PathBuf::from("/d/taxdb.btd");
    let message = "the taxonomy record of taxid 9606 (bytes 0..9) reaches past the mapped end of \
                   the file (0 bytes); NCBI BLAST+ reads unmapped memory (it maps the empty file \
                   as a null pointer)";
    let crash = taxdb_error(
        SeqDbError::TaxdbNullMap {
            path: path.clone(),
            message: message.to_owned(),
        },
        "TBLASTN",
    );
    let words = format!("{crash:#}");
    let unsupported = taxdb_error(
        SeqDbError::Unsupported {
            path: path.clone(),
            message: message.to_owned(),
        },
        "TBLASTN",
    );
    // The words of the refusal are the database refusal's.
    assert_eq!(words, format!("{unsupported:#}"));
    let failed = batch_loads_error(3, crash);
    let failure = failed
        .downcast_ref::<ErrorAfterBatchReports>()
        .expect("the failure of the batch");
    assert_eq!(failure.query, Some(3));
    assert!(failure.error.is::<TaxonomyRefusal>());
    assert_eq!(format!("{failed:#}"), words);
    // NCBI's mapping of a file that is not empty: a refusal, not a failure of the batch.
    let past = batch_loads_error(3, unsupported);
    assert!(past.is::<TaxonomyRefusal>(), "{past:#}");
    let throws = batch_loads_error(
        3,
        taxdb_error(
            SeqDbError::TaxdbThrows {
                path: path.clone(),
                reason: "Permission denied".to_owned(),
                exception: Box::new(crate::ncbi_exception::NcbiException::new(
                    crate::ncbi_exception::ThrowSite {
                        file: "src/corelib/ncbifile.cpp",
                        line: 5945,
                        kind: "CFileException::eMemoryMap",
                        function: Some("ncbi::CMemoryFileMap::x_Open"),
                    },
                    "CMemoryFile: Cannot memory map file '/d/taxdb.btd':Permission denied",
                )),
            },
            "TBLASTN",
        ),
    );
    assert!(TaxonomyRefusal::of_load_that_throws(&throws));
    let other = batch_loads_error(3, anyhow::anyhow!("another error"));
    assert!(!other.is::<ErrorAfterBatchReports>());
    assert_eq!(other.to_string(), "another error");
    // A title made from the source that such a lookup names (`SourceTaxname::NullMapped`): NCBI
    // crashes at the sequence's load, before any title is made, so the refusal is the load's, in
    // its words, and fails the batch that shows the title (TBLASTN's `title_stop`, through
    // `batch_loads_failure`; line DBID rf-1 review 1 M1).
    use crate::report::defline::{NullMappedLookup, SourceTaxname};
    let oid = crate::seqdb::Oid::of_unrestricted(3);
    let lookup = NullMappedLookup {
        path: path.as_path().into(),
        message: message.into(),
    };
    let null_mapped = SourceTaxname::NullMapped(lookup);
    let title = source_name(&null_mapped, || oid, "TBLASTN").unwrap_err();
    assert_eq!(format!("{title:#}"), words);
    let (span, failure) = batch_loads_failure(2..4, title).expect("the failure of the batch");
    assert_eq!(span, 2..4);
    assert!(TaxonomyRefusal::fails_its_batch(&failure));
    // A title made from a record past NCBI's mapping of a file that is not empty: a refusal, not a
    // failure of the batch.
    let past = source_name(&SourceTaxname::Refused("a record"), || oid, "TBLASTN").unwrap_err();
    let past = batch_loads_failure(2..4, past).expect_err("not a failure of the batch");
    assert!(!past.is::<TaxonomyRefusal>(), "{past:#}");
}

/// Line DBID rf-2: the same title of a sequence with parsed Seq-ids (an empty title with taxid
/// 9606, as `tests/db_search/multidb/rf2n`), which outfmt 0 to 4 make from its source: the pairwise
/// check refuses it with the refusal of the sequence's load, in the words of a sequence without
/// parsed Seq-ids, as a failure of the batch that shows it (`null_mapped_refusal`); a source that
/// LOSAT refuses for another reason stays a `ParsedRefusal`, which comes before the run's first
/// byte, and a load that throws shows no title (NCBI loads nothing, so it does not crash).
#[test]
fn a_parsed_title_made_from_a_null_mapped_source_fails_its_batch() {
    use crate::report::db_subject::{HitLoad, ParsedSubject};
    use crate::report::defline::{NullMappedLookup, SourceTaxname};
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    let subject = |source: SourceTaxname| {
        let id = crate::seqid::model::ParsedSeqId::Other(crate::seqid::model::TextseqId {
            accession: Some(b"XM_820003".to_vec()),
            version: Some(1),
            ..Default::default()
        });
        let defline = BlastDefline {
            title: Some(Vec::new()),
            ids: vec![id],
            taxid: Some(9606),
            ..BlastDefline::default()
        };
        ParsedSubject::new(DeflineSet {
            deflines: vec![defline],
            utf8: false,
        })
        .unwrap()
        .with_source(false, |taxid| {
            assert_eq!(taxid, 9606);
            source
        })
    };
    let oid = crate::seqdb::Oid::of_unrestricted(0);
    let check = |source, load| {
        check_pairwise_parsed(&subject(source), load, false, false, || oid, "TBLASTN")
    };
    let error = SeqDbError::TaxdbNullMap {
        path: "/d/taxdb.btd".into(),
        message: "the taxonomy record of taxid 9606 (bytes 0..9) reaches past the mapped end"
            .to_owned(),
    };
    let null_mapped = SourceTaxname::NullMapped(NullMappedLookup {
        path: std::path::Path::new("/d/taxdb.btd").into(),
        message: "the taxonomy record of taxid 9606 (bytes 0..9) reaches past the mapped end"
            .into(),
    });
    let crash = check(null_mapped.clone(), HitLoad::Loaded).unwrap_err();
    assert!(TaxonomyRefusal::fails_its_batch(&crash));
    let stored = source_name(&null_mapped, || oid, "TBLASTN").unwrap_err();
    assert_eq!(format!("{crash:#}"), format!("{stored:#}"));
    let load = taxdb_error(error, "TBLASTN");
    assert_eq!(format!("{crash:#}"), format!("{load:#}"));
    let (span, failure) = batch_loads_failure(1..2, crash).expect("the failure of the batch");
    assert_eq!(span, 1..2);
    assert!(TaxonomyRefusal::fails_its_batch(&failure));
    let refused = check(SourceTaxname::Refused("a record"), HitLoad::Loaded).unwrap_err();
    assert!(refused.is::<ParsedRefusal>(), "{refused:#}");
    assert!(check(null_mapped, HitLoad::Throws).is_ok());
}

// RG-KB 9(b), 9b-2: only NCBI's Seq-aligns read a reported subject's definition line where every
// format writes them as they are (outfmt 8, 9, 11, 12) and the first does not prefetch the
// subjects (8, 9 and 12 prefetch with a PRE_FETCH_SEQS_LIMIT of INT_MAX, which the test process
// may set), for the five search programs (not psiblast, rpsblast or rpstblastn); a run of one
// format (any: LOSAT writes NCBI's posts of every formatter's reads) whose batches all prefetch
// is `TitleReads::Prefetched`; the others read it again (`TitleReads::Reports`, LOSAT's refusal).
#[test]
fn only_the_seq_align_formats_read_titles_at_the_seq_aligns_alone() {
    use crate::report::archive::options::RequestKind;
    // The run's limit, which the caller reads once (review 3 of line RG-KB item 9b-2, R3-L2):
    // unset, 0, a negative count (as 0), a positive count and `INT_MAX`.
    let limits = [None, Some(0), Some(-1), Some(3), Some(i32::MAX)];
    for (app, limit) in [
        RequestKind::Blastn,
        RequestKind::Blastp,
        RequestKind::Blastx,
        RequestKind::Tblastn,
        RequestKind::Tblastx,
    ]
    .into_iter()
    .flat_map(|app| limits.map(|limit| (app, limit)))
    {
        let of = |outfmts: &[i32]| {
            TitleReads::of_outfmts(app, outfmts.iter().map(|&number| (number, true)), limit)
        };
        assert_eq!(of(&[11]), TitleReads::SeqAligns, "{app:?}");
        assert_eq!(of(&[11, 11]), TitleReads::SeqAligns, "{app:?}");
        for outfmts in [&[][..], &[11, 6], &[11, 0], &[6, 6], &[6, 11], &[0, 0]] {
            assert_eq!(of(outfmts), TitleReads::Reports, "{app:?} {outfmts:?}");
        }
        // Every batch prefetches where the limit is unset or `INT_MAX`; a positive count, 0 or a
        // negative one may turn a batch's prefetch off. The tables 10 and 20 and the organism
        // report 18 prefetch as 6 does; the pairwise reports read at their lines, the structured ones at their `Hit`s
        // (the expected values are written out, not made by the helpers under test: review 5 of
        // line RG-KB item 9b-2, R5b-N2).
        let every_batch = match limit {
            None | Some(i32::MAX) => TitleReads::Prefetched,
            Some(_) => TitleReads::Reports,
        };
        for outfmt in [6, 7, 10, 20, 18, 17, 0, 1, 2, 3, 4, 5, 13, 14, 15, 16] {
            assert_eq!(of(&[outfmt]), every_batch, "{app:?} {outfmt} {limit:?}");
        }
        // A table whose rows load no subject: no batch reads a title again at the limit 0 or
        // below.
        for outfmt in [6, 7, 10, 20] {
            let of = |outfmts: &[(i32, bool)]| {
                TitleReads::of_outfmts(app, outfmts.iter().copied(), limit)
            };
            let alone = match limit {
                Some(0 | -1) => TitleReads::SeqAligns,
                _ => every_batch,
            };
            assert_eq!(of(&[(outfmt, false)]), alone, "{app:?} {outfmt} {limit:?}");
            assert_eq!(of(&[(outfmt, false); 2]), TitleReads::Reports, "{app:?}");
        }
        // Only `INT_MAX` prefetches the Seq-aligns 8, 9 and 12, and every batch then; alone they
        // read the titles there, with the archive 11 (written without the prefetch) again; at any
        // other limit only their Seq-aligns read them.
        let (alone, with_archive) = match limit {
            Some(i32::MAX) => (TitleReads::Prefetched, TitleReads::Reports),
            _ => (TitleReads::SeqAligns, TitleReads::SeqAligns),
        };
        for outfmt in [8, 9, 12] {
            assert_eq!(of(&[outfmt]), alone, "{app:?} {outfmt} {limit:?}");
            assert_eq!(
                of(&[outfmt, 11]),
                with_archive,
                "{app:?} {outfmt} {limit:?}"
            );
        }
    }
    // psiblast, deltablast, rpsblast and rpstblastn always stay `TitleReads::Reports`.
    for app in [
        RequestKind::Psiblast,
        RequestKind::Deltablast,
        RequestKind::Rpsblast,
        RequestKind::Rpstblastn,
    ] {
        for outfmts in [&[][..], &[8], &[9], &[11], &[12], &[8, 11], &[0], &[6]] {
            assert_eq!(
                TitleReads::of_outfmts(app, outfmts.iter().map(|&number| (number, false)), Some(0)),
                TitleReads::Reports,
                "{app:?} {outfmts:?}"
            );
        }
    }
    assert_eq!(TitleReads::default(), TitleReads::Reports);
}

// Line RG D1c-1c (review 2 G2 of D1c-1b): under a negative seqid list, a list of a redo's stream
// whose subject's header cannot be read (lr's sequence 1, `gnl|BL_ORD_ID|xyz` in its second
// volume, a string tag that NCBI's read of a later volume cannot make an OID of) stays in the
// stream, marked as kept and noted as unreadable, so that the redo tests its early termination
// as NCBI's does; the ordinary traceback, which fetches every subject, still fails at it, and the
// refusal of a fetch that reaches it gives the read's error.
#[test]
fn an_unreadable_header_stays_in_the_redo_stream_and_ends_the_traceback() {
    let base = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/idlist/lr");
    let mut db = SeqDb::open(base.to_str().unwrap(), SeqType::Protein).unwrap();
    let mut warnings = Vec::new();
    let list = crate::seqdb::SeqidList {
        negative: true,
        file: crate::seqdb::seqidlist::read_si_list(b"gi|102\n", &mut warnings).unwrap(),
    };
    db.restrict(&crate::seqdb::DbList::Seqids(list), &mut Vec::new())
        .unwrap();
    assert!(db.excludes_lineless_at_fetch());
    let fetch = FetchExcluded::of(&db).expect("a negative seqid list");
    // The stream's order: the strong subject, the weak one, the filler.
    let stream = [2u32, 1, 0];
    let (marks, reads) = fetch.marks_noting(&stream, |&ordinal| Some(ordinal), |&ordinal| ordinal);
    assert!((0..stream.len()).all(|index| !marks.excluded(index)));
    assert!(reads.utf8.is_empty());
    let unreadable: Vec<_> = reads
        .unreadable
        .iter()
        .map(|(read, noted)| (read.index, read.kept, read.before, read.ordinal, *noted))
        .collect();
    assert_eq!(unreadable, [(1, true, 1, 1, 1)]);
    // The ordinary traceback fetches every subject: the read fails, the items stay as they were.
    let mut items = stream.to_vec();
    let (ordinal, _) = fetch
        .retain(&mut items, |&ordinal| Some(ordinal))
        .unwrap_err();
    assert_eq!((ordinal, items.as_slice()), (1, stream.as_slice()));
    // A composition-based redo's stream keeps the list.
    let mut items = stream.to_vec();
    let reads = fetch.retain_noting(&mut items, |&ordinal| Some(ordinal), |_| ());
    assert_eq!(
        (items.as_slice(), reads.unreadable.len()),
        (stream.as_slice(), 1)
    );
    let refusal = FetchExcluded::refusal_at(&db, 1, "BLASTP").to_string();
    assert!(
        refusal.contains("those of sequence 1 cannot be read") && refusal.contains("string tag"),
        "{refusal}"
    );
}

/// What `posts` writes as the run's writers write it (`Posts::write`): standard error's bytes
/// without the BLAST archive, and with it those bytes and the messages (severity, text) that the
/// archive saves.
fn written(
    posts: &crate::report::diag_log::Posts,
) -> (Vec<u8>, Vec<u8>, Vec<crate::report::diag_log::Message>) {
    use crate::report::archive::{ArchiveEncoding, ArchiveHandle, ArchiveRequest, OptionsHandle};
    let mut shown = Vec::new();
    posts.write(&mut shown, None).unwrap();
    let handle = ArchiveHandle::new(
        ArchiveEncoding::Text,
        ArchiveRequest {
            program: "blastp",
            application: "blastp",
            service: "plain",
            algorithm: Vec::new(),
            database: Some(b"tc_dmg_p".to_vec()),
            subjects: None,
            step_number: None,
        },
        OptionsHandle::default(),
    );
    let mut archived = Vec::new();
    posts.write(&mut archived, Some(&handle)).unwrap();
    (shown, archived, handle.take_messages())
}

// RG-KB 9(b) review 1 (F1): NCBI BLAST+ 2.17.0 (`db.tchar.*.dmg.*`) posts the 803.7 of the
// title of OID 0 (0xE9), which the batch's Seq-aligns read before OID 1, whose title tag it
// cannot read, and then fails; a later read of OID 0 finds it in the cache of header records.
#[test]
fn a_failed_header_read_keeps_the_posts_of_the_seq_aligns_before_it() {
    let base =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/tchar/tc_dmg_p");
    let db = SeqDb::open(base.to_str().unwrap(), SeqType::Protein).unwrap();
    use crate::blastinput::app::ErrorAfterBatchReports;
    let failure = |title_reads: Vec<u32>| {
        anyhow::Error::new(ErrorAfterBatchReports {
            query: Some(0),
            error: anyhow::anyhow!("unreadable"),
            utf8: None,
            title_reads,
            prefetch_posts: Default::default(),
            made_first_walk: None,
        })
    };
    // The reads of the batch's Seq-aligns before the first read of the failed one, then it.
    let error = ErrorAfterBatchReports::after_seq_aligns(failure(vec![1]), [2, 0, 1, 2, 1]);
    let failed = error.downcast_ref::<ErrorAfterBatchReports>().unwrap();
    assert_eq!(failed.title_reads, [2, 0, 1]);
    // A failure elsewhere (a fetch) has no such reads; the prefetch's takes them all
    // (`of_seq_aligns`).
    let elsewhere = ErrorAfterBatchReports::after_seq_aligns(failure(Vec::new()), [0, 1]);
    let elsewhere = elsewhere.downcast_ref::<ErrorAfterBatchReports>().unwrap();
    assert!(elsewhere.title_reads.is_empty());
    assert_eq!(
        elsewhere.title_posts(&db, false, "BLASTP").unwrap(),
        Default::default()
    );
    assert!(!db.replaced_titles());
    // With NCBI's warning of a UTF8String header in the batch: LOSAT's refusal.
    let utf8 = failed
        .title_posts(&db, true, "BLASTP")
        .unwrap_err()
        .to_string();
    assert!(
        utf8.contains("database sequence 0 has a stored title"),
        "{utf8}"
    );
    db.restart_header_reads();
    let ncbi: &[u8] = b"Error: (803.7) [blastp] Blast-def-line-set.E.title\nBad char [0xE9] in \
          string at byte 18\nd0 fam\xe9one\n";
    let mut posted = crate::report::diag_log::Posts::default();
    posted.post(crate::report::diag_log::ERROR, ncbi.to_vec());
    // The posts hold the read's replaced bytes (`Posts::replaced`), whose texts are made where
    // they are written: what they write is NCBI's one post, with and without the archive.
    let got = written(&failed.title_posts(&db, false, "BLASTP").unwrap());
    assert_eq!(got.0, ncbi);
    assert_eq!(got, written(&posted));
    assert!(db.replaced_titles());
    assert_eq!(
        failed.title_posts(&db, false, "BLASTP").unwrap(),
        Default::default()
    );
}

// Line RG-XT unit U10 (review RV-L2RF1 F1, F2): LOSAT's refusals of a batch's loads' posts are
// held with them (`TitlePosts::loads`), which a stop of the batch's prefetch drops, as it drops
// the posts (NCBI makes no load after the stop): the refusal where NCBI's data source may still hold
// a sequence of `tc_fam`'s family A in the third batch of A, B, A (rule 3), also in the batch's
// first form (TBLASTN's, `batch_title_posts_before_loads`, which returned it at once), and the
// refusal of the order of NCBI's warning of a UTF8String header (803.10) among the loads' posts
// alone. That warning among the Seq-aligns' posts refuses the batch at once: it writes them where
// its prefetch stops too.
#[test]
fn a_batch_holds_the_refusals_of_its_loads_posts_with_them() {
    let base =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/tchar/tc_fam_p");
    let db = SeqDb::open(base.to_str().unwrap(), SeqType::Protein).unwrap();
    db.note_replaced_title();
    let (a, b) = (0..=5u32, 6..=10u32);
    let parts = |reads: std::ops::RangeInclusive<u32>, utf8| {
        let subjects = BatchSubjects::of(reads.clone());
        let loads = (TitleReads::Prefetched, subjects.listed(), ParsedOf::NONE);
        batch_title_posts_before_loads(&db, reads, utf8, loads, "TBLASTN")
    };
    const ORDER: &str = "also post NCBI BLAST+'s warning of a UTF8String header (803.10)";
    const HELD: &str = "NCBI's data source may still hold its sequence from a batch before";
    // The Seq-aligns' posts (the first reads of A's records) with the warning: at once.
    let Err(at_once) = parts(a.clone(), true) else {
        panic!("the Seq-aligns' posts with the warning refuse the batch at once");
    };
    let at_once = at_once.to_string();
    assert!(
        at_once.starts_with("database sequence 0 has a stored title") && at_once.contains(ORDER),
        "{at_once}"
    );
    // A's records are in the cache now: the loads' posts alone with the warning (the first batch of
    // NCBI's cache of released blobs, which holds none of them): held.
    let (first, _) = parts(a.clone(), true).unwrap();
    assert!(first.seq_aligns.is_empty());
    let order = first.loads.unwrap_err().to_string();
    assert!(order.contains(ORDER), "{order}");
    let (second, _) = parts(b, false).unwrap();
    assert!(!second.seq_aligns.is_empty());
    assert!(!second.loads.as_ref().unwrap().is_empty());
    // A again, with the warning: the data source's refusal, held, before the warning's order.
    let (third, unasked) = parts(a, true).unwrap();
    assert!(third.seq_aligns.is_empty() && unasked.is_none());
    let held = third.loads.as_ref().unwrap_err().to_string();
    assert!(
        held.starts_with("database sequence 0 has a stored title") && held.contains(HELD),
        "{held}"
    );
    // Where the prefetch does not stop, the batch's posts raise it.
    assert!(third.joined().unwrap_err().to_string().contains(HELD));
}

// Line RG-XT unit U10 (review RV-L2RF1 F4): the loads of a stopping prefetch that may read a title
// that posts before its stop (`stop_load_title_refusal`): those before the stop, then those of
// unknown order with the reason, then the sequences given instead of a stopping id.
#[test]
fn a_prefetch_stop_asks_its_loads_before_the_stop_of_unknown_order_and_given_instead() {
    let subjects: Vec<PrefetchSubject<'_>> = [10, 11, 12, 13]
        .into_iter()
        .map(|ordinal| PrefetchSubject {
            ordinal,
            parsed: None,
            flipped: false,
            load: None,
        })
        .collect();
    let before = [
        LoadBeforeStop::Yes,
        LoadBeforeStop::No,
        LoadBeforeStop::Unknown("its order"),
        LoadBeforeStop::Yes,
    ];
    let instead = [(1, vec![20, 21])];
    assert_eq!(
        stop_loads(&before, &subjects, &instead).collect::<Vec<_>>(),
        [
            (10, None),
            (13, None),
            (12, Some("its order")),
            (20, Some(INSTEAD)),
            (21, Some(INSTEAD)),
        ]
    );
}

// Line RG-XT L2R-F1 (X7-2h PR 2): NCBI BLAST+ 2.17.0 makes all of a batch's Seq-aligns before its
// prefetch, so a batch whose prefetch stops posts the titles of all of their reads before the stop
// error (`tests/prefetch_stop_title_posts.rs`), and none of the loads after the stop; a load
// before the stop that reads a title that posts is refused (no fixture stops after one).
#[test]
fn a_prefetch_stop_posts_its_seq_align_reads_and_refuses_a_posting_load_before_it() {
    let base =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/tchar/tc_dmg_p");
    let db = SeqDb::open(base.to_str().unwrap(), SeqType::Protein).unwrap();
    use crate::blastinput::app::ErrorAfterBatchReports;
    let failure = |title_reads: Vec<u32>| {
        anyhow::Error::new(ErrorAfterBatchReports {
            query: Some(0),
            error: anyhow::anyhow!("stop"),
            utf8: None,
            title_reads,
            prefetch_posts: Default::default(),
            made_first_walk: None,
        })
    };
    // OID 1's title tag cannot be read: its header record posts nothing (`title_posts_at`).
    assert!(stop_load_title_refusal(&db, [(1, None)], "BLASTP").is_none());
    let sure = stop_load_title_refusal(&db, [(1, None), (0, None)], "BLASTP")
        .unwrap()
        .to_string();
    assert!(
        sure.starts_with("database sequence 0 has a stored title")
            && sure.contains("does not model: the prefetch loads it before its stop")
            && sure.ends_with("LOSAT's BLASTP"),
        "{sure}"
    );
    let maybe = stop_load_title_refusal(&db, [(0, Some("its order"))], "BLASTP")
        .unwrap()
        .to_string();
    assert!(
        maybe.contains("NCBI's prefetch may load it before its stop (its order)"),
        "{maybe}"
    );
    // A failure that names its read keeps it; another error is left as it is.
    let named = ErrorAfterBatchReports::of_seq_aligns(failure(vec![1]), [0, 1]);
    let named = named.downcast_ref::<ErrorAfterBatchReports>().unwrap();
    assert_eq!(named.title_reads, [1]);
    let plain = ErrorAfterBatchReports::of_seq_aligns(anyhow::anyhow!("plain"), [0]);
    assert!(plain.downcast_ref::<ErrorAfterBatchReports>().is_none());
    assert_eq!(plain.to_string(), "plain");
    let stopped = ErrorAfterBatchReports::of_seq_aligns(failure(Vec::new()), [0, 0]);
    let stopped = stopped.downcast_ref::<ErrorAfterBatchReports>().unwrap();
    assert_eq!(stopped.title_reads, [0, 0]);
    // The first read of OID 0 posts; the second finds the record in the cache of header records.
    let ncbi: &[u8] = b"Error: (803.7) [blastp] Blast-def-line-set.E.title\nBad char [0xE9] in \
          string at byte 18\nd0 fam\xe9one\n";
    assert_eq!(
        written(&stopped.title_posts(&db, false, "BLASTP").unwrap()).0,
        ncbi
    );
}

// RG-KB 9(b) review 1 (F3): a call's first UTF8String read posts NCBI's warning in its own
// batch alone.
#[test]
fn the_utf8_read_of_a_call_is_of_its_batch_alone() {
    let call = CallUtf8::default();
    assert!(!call.of_batch(0));
    let read = Utf8Read {
        query: 1,
        path: "Blast-def-line-set.E.title".to_string(),
    };
    call.note(2, Some(&read));
    call.note(4, Some(&read));
    assert!(call.of_batch(2));
    assert!(!call.of_batch(0) && !call.of_batch(4));
}

#[test]
fn outfmts_need_subject_taxdb_where_a_report_looks_every_taxid_up() {
    // Line WQA D35: the formats whose report looks the taxonomy database up without a database
    // (`-subject`), which the native open trace shows looking for `taxdb.bti`: the plural names
    // of the tabular formats and the organism report; no other (XML2 and JSON, the pairwise
    // formats, the singular names and the taxids look nothing up for `-subject`).
    use super::outfmts_need_subject_taxdb;
    use crate::report::archive::options::RequestKind;
    let looks = |fmt: &str| outfmts_need_subject_taxdb([fmt], RequestKind::Blastp);
    for fmt in [
        "6 qseqid sseqid sscinames",
        "6 qseqid sseqid scomnames",
        "6 qseqid sseqid sblastnames",
        "6 qseqid sseqid sskingdoms",
        "7 qseqid sseqid sscinames",
        "10 qseqid sseqid sscinames",
        "20 qseqid sseqid sscinames",
        "18",
    ] {
        assert!(looks(fmt), "{fmt}");
    }
    for fmt in [
        "0",
        "4",
        "5",
        "6",
        "6 std",
        "7",
        "8",
        "11",
        "13",
        "15",
        "16",
        "6 qseqid sseqid ssciname",
        "6 qseqid sseqid sblastname",
        "6 qseqid staxid",
        "6 qseqid staxids",
        "not a format",
    ] {
        assert!(!looks(fmt), "{fmt}");
    }
    assert!(outfmts_need_subject_taxdb(["6", "18"], RequestKind::Blastn));
}

// Line DBID hr-2 (fixtures db.id.pcs.*): NCBI's handles take `gb||locusy` and `gb||LOCUSY` for one,
// so a holder whose own Seq-align id is the subject's in other letter case is refused
// (`ShownHolders::shown`); the same spelling, or another id, is not.
#[test]
fn a_loaded_line_holds_the_seq_align_id_in_other_letter_case() {
    let local = |id: &str| {
        crate::seqid::ParsedSeqId::Local(crate::seqid::model::ObjectId::Str(id.as_bytes().to_vec()))
    };
    assert!(differs_in_case_only(b"lcl|abc", &[local("ABC")]));
    assert!(differs_in_case_only(
        b"lcl|abc",
        &[local("x"), local("Abc")]
    ));
    assert!(!differs_in_case_only(b"lcl|abc", &[local("abc")]));
    assert!(!differs_in_case_only(
        b"lcl|abc",
        &[local("abd"), local("abc")]
    ));
    assert!(!differs_in_case_only(b"lcl|abc", &[]));
}

// Line DBID hr-2 (rows db.hr2.bp.zpA.{txbm,txbm0,txoe}.*): a load looks the positive tax ids of
// its record's lines up, so the texts of a taxonomy database's opening differ between the held
// subject's load and the holder's where one of them looks a tax id up and the other none (both:
// the text at the same load), its offset error where one holds the error tax id; line DBID item
// pcnc (review of session 5, F1): the holder writer asks the shared check's question.
#[test]
fn taxonomy_texts_need_a_tax_id_that_a_load_looks_up() {
    let record = |name: &str, ordinal: u32| {
        let base = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/hr2")
            .join(name);
        let db = SeqDb::open(base.to_str().unwrap(), SeqType::Protein).unwrap();
        crate::report::db_subject::ParsedSubject::new(db.defline_set(ordinal).unwrap())
            .unwrap()
            .volume_taxids()
    };
    // pP4 and zpApP4 have no tax id; pPt4 has 100001, zpApPt4 100002 and 100003.
    let (plain, holder) = (record("pP4", 1), record("zpApP4", 0));
    let (taxed, taxed_holder) = (record("pPt4", 1), record("zpApPt4", 0));
    assert_eq!(
        (&taxed[..], &taxed_holder[..]),
        (&[100_001][..], &[100_002, 100_003][..])
    );
    let open = LookupTexts {
        open: true,
        ..LookupTexts::default()
    };
    assert!(!open.differ(&plain, &holder));
    assert!(open.differ(&plain, &taxed_holder));
    assert!(open.differ(&taxed, &holder));
    assert!(!open.differ(&taxed, &taxed_holder));
    let unknown = LookupTexts {
        unknown: true,
        ..LookupTexts::default()
    };
    assert!(!unknown.differ(&plain, &holder));
    assert!(unknown.differ(&taxed, &taxed_holder));
    let error = |taxid| LookupTexts {
        offset_error_taxid: Some(taxid),
        ..LookupTexts::default()
    };
    assert!(error(100_003).differ(&plain, &taxed_holder));
    assert!(error(100_001).differ(&taxed, &holder));
    // Another tax id of the error's slot (`100_001 + 256`) differs only under a taxonomy cache
    // collision (`PrefetchLookups::differ`).
    assert!(!error(100_001 + 256).differ(&taxed, &holder));
    assert!(!error(100_004).differ(&taxed, &taxed_holder));
    assert!(!LookupTexts::default().differ(&taxed, &taxed_holder));
}

#[test]
fn linux_online_cpu_parsers_match_sysfs_and_proc_stat() {
    assert_eq!(parse_linux_cpu_list("0\n"), Some(1));
    assert_eq!(parse_linux_cpu_list("0-31\n"), Some(32));
    assert_eq!(parse_linux_cpu_list("0,2-5\n"), Some(5));
    assert_eq!(parse_linux_cpu_list("0-3,8,10-11"), Some(7));
    assert_eq!(parse_linux_cpu_list(""), None);
    assert_eq!(parse_linux_cpu_list("   \n"), None);
    assert_eq!(parse_linux_cpu_list("5-2"), None);
    assert_eq!(parse_linux_cpu_list("0,"), None);
    assert_eq!(parse_linux_cpu_list("abc"), None);

    let proc_stat = "cpu  10 20 30 40\ncpu0 1 2 3 4\ncpu1 5 6 7 8\ncpu12 1 1 1 1\nintr 0\n";
    assert_eq!(parse_linux_proc_stat_cpus(proc_stat), Some(3));
    assert_eq!(
        parse_linux_proc_stat_cpus("cpu  10 20 30 40\nintr 0\n"),
        None
    );

    assert_eq!(ncbi_effective_threads(1), 1);
    #[cfg(target_os = "linux")]
    assert!(ncbi_online_cpu_count() >= 1);
}

// Line DBID hr-2 (review 1 M2): one decision of what the tables read of a holder besides its
// record, for every program: a table whose only field of the subject is `slen` writes the light
// length; identities counted on the search's letters are TBLASTN's alone (the default fields too),
// and a table with the aligned letters counts them on its rows.
#[test]
fn the_tables_read_of_a_holder_by_one_rule() {
    use crate::blastinput::app::{FormatChoice, Program, ReportFormat};
    let spec = |fields: &str| {
        crate::report::tabular::TabularSpec::of_app(
            ReportFormat::Tabular,
            &FormatChoice {
                number: 6,
                spec: fields.as_bytes().to_vec(),
                delimiter: Vec::new(),
            },
            crate::report::archive::options::RequestKind::Blastp,
        )
        .unwrap()
    };
    let (light, ids) = (spec("qseqid slen evalue"), spec("qseqid sseqid pident"));
    let rows = spec("qseqid pident sseq");
    for program in [
        Program::Blastn,
        Program::Blastp,
        Program::Blastx,
        Program::Tblastn,
        Program::Tblastx,
    ] {
        let tables = |specs: &[Option<&crate::report::tabular::TabularSpec>]| {
            HolderTables::of(program, specs.iter().copied())
        };
        assert_eq!(tables(&[]), HolderTables::default());
        assert!(tables(&[Some(&ids), Some(&light)]).light_length);
        assert!(!tables(&[Some(&ids), None]).light_length);
        let search = program == Program::Tblastn;
        assert_eq!(tables(&[None]).search_identities, search, "{program:?}");
        assert_eq!(tables(&[Some(&ids)]).search_identities, search);
        assert!(!tables(&[Some(&rows), Some(&light)]).search_identities);
    }
}

// Review 1 of item DBID hr2c3, fix round 1 (probe tn/tx.0aP_a.3, 0mP_m.3): a query-anchored row
// of a holder (751 bases, ordinal 0) and its copy (600 bases, its letters placed at 600) reads the
// holder's store, which holds the holder's HSPs past base 600; of two placed copies of an
// unreported holder, the one that holds more of its letters; a sequence of its own reads itself.
#[test]
fn a_bioseq_is_read_from_the_rank_that_holds_most_of_it() {
    assert_eq!(bioseq_ranks(&[(0, 751), (0, 600)]), [0, 0]);
    assert_eq!(bioseq_ranks(&[(0, 600), (0, 751)]), [1, 1]);
    assert_eq!(
        bioseq_ranks(&[(5, 520), (5, 751), (5, 751), (3, 9)]),
        [1, 1, 1, 3]
    );
    assert!(bioseq_ranks(&[]).is_empty());
}

// Line DBID hr2dl, review B1 and N1: the refusal of a description line's display id that is a
// query's id reads the record that the reports write. A subject `gi|9001|ref|XX_000001.1|` whose
// Seq-align id `gi|9001` the holder's line `gi|9001|ref|XX_000009.1|` holds is written as that
// line: a query `ref|XX_000009.1|` is refused (NCBI writes the query's title there), a query
// `ref|XX_000001.1|`, the subject's own display id, is not (NCBI writes the holder's line).
#[test]
fn the_display_id_refusal_reads_the_holders_line_where_the_reports_write_it() {
    use crate::blastinput::query_batch::index_of_shown_records;
    use crate::report::db_subject::ParsedSubject;
    use crate::report::shown_bioseq::ShownBioseq;
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::model::{ParsedSeqId, TextseqId};
    let refseq = |accession: &str| {
        ParsedSeqId::Other(TextseqId {
            accession: Some(accession.as_bytes().to_vec()),
            version: Some(1),
            ..Default::default()
        })
    };
    let record = |lines: Vec<Vec<ParsedSeqId>>| {
        ParsedSubject::new(DeflineSet {
            deflines: lines
                .into_iter()
                .map(|ids| BlastDefline {
                    title: Some(b"t".to_vec()),
                    ids,
                    ..BlastDefline::default()
                })
                .collect(),
            utf8: false,
        })
        .unwrap()
    };
    let alignment_id = ParsedSeqId::Gi(9001);
    let own = record(vec![vec![alignment_id.clone(), refseq("XX_000001")]]);
    let holder = crate::seqdb::DbSequence::of_unrestricted(1);
    let holder_record = record(vec![
        vec![refseq("YA_000001")],
        vec![alignment_id.clone(), refseq("XX_000009")],
    ])
    .in_database(holder);
    let held = [(
        0,
        ShownBioseq::new(&holder_record, holder, 1, &own).unwrap(),
    )];
    let parsed = [Some(std::sync::Arc::new(own))];
    let query = |id: &str| {
        let config = crate::blastinput::fasta_reader::ReaderConfig::query("BLASTP", true, false)
            .with_parse_deflines(true);
        let fasta = format!(">ref|{id}| q\n{}\n", "A".repeat(60));
        let mut source =
            crate::blastinput::fasta_reader::FastaInputSource::from_bytes(fasta.as_bytes(), config);
        let records =
            crate::blastinput::fasta_reader::read_all(&mut source, &mut |_| Ok(())).unwrap();
        index_of_shown_records(&records)
    };
    let refuse = |scope: &crate::seqid::relation::QueryIndex, held: &[(usize, ShownBioseq)]| {
        refuse_display_ids_of_queries(
            0..1,
            |_| vec![0],
            |_| Ok(vec![0]),
            (&parsed, held),
            |_| crate::seqdb::Oid::of_unrestricted(2),
            |_| DisplayIdScope::of_batch(scope),
            false,
            "BLASTP",
        )
    };
    let (holders, owns) = (query("XX_000009.1"), query("XX_000001.1"));
    let refused = refuse(&holders, &held).unwrap_err();
    assert!(
        format!("{refused:#}").contains("has the display id ref|XX_000009.1|"),
        "{refused:#}"
    );
    refuse(&owns, &held).unwrap();
    // Without a holder's record (BLASTN, BLASTX, TBLASTN and TBLASTX place the written records
    // in `parsed` themselves), the subject's own display id is read.
    refuse(&holders, &[]).unwrap();
    assert!(refuse(&owns, &[]).is_err());
}

// Line RG item X7-3 b-6b, CI fix f1 (rows `db.hr2.dl.*.qz.f0.reject`): BLASTN's, BLASTX's,
// TBLASTN's and TBLASTX's refusal asks the run's scopes of queries read with `-parse_deflines`
// about any display id (here `ref|XX_000009.1|`, a query's own id), and the generated ids of a
// run without scopes only about a local one.
#[test]
fn the_run_scopes_are_asked_about_a_display_id_that_is_not_local() {
    use crate::blastinput::query_batch::{AnchoredBatchScopes, QueryScopeSpan, QueryScopes};
    use crate::report::db_subject::ParsedSubject;
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::model::{ParsedSeqId, TextseqId};
    let subject = ParsedSubject::new(DeflineSet {
        deflines: vec![BlastDefline {
            title: Some(b"t".to_vec()),
            ids: vec![ParsedSeqId::Other(TextseqId {
                accession: Some(b"XX_000009".to_vec()),
                version: Some(1),
                ..Default::default()
            })],
            ..BlastDefline::default()
        }],
        utf8: false,
    })
    .unwrap();
    let parsed = [Some(std::sync::Arc::new(subject))];
    let config = crate::blastinput::fasta_reader::ReaderConfig::query("BLASTX", false, false)
        .with_parse_deflines(true);
    let fasta = format!(">ref|XX_000009.1| qZ\n{}\n", "ACGT".repeat(15));
    let mut source =
        crate::blastinput::fasta_reader::FastaInputSource::from_bytes(fasta.as_bytes(), config);
    let records = crate::blastinput::fasta_reader::read_all(&mut source, &mut |_| Ok(())).unwrap();
    let mut scopes = QueryScopes::new(QueryScopeSpan::Batch, "BLASTX");
    scopes.add_batch(&records, &[false], 0).unwrap();
    let local_ids = ["Query_1"];
    let shown = AnchoredBatchScopes::of_local_ids(&local_ids, vec![0..1]);
    let refuse = |run: Option<crate::blastinput::query_batch::QueryScopesFrom<'_>>| {
        refuse_display_ids_in_run_scopes(
            0..1,
            |_| vec![0],
            |_| Ok(vec![0]),
            &parsed,
            |_| crate::seqdb::Oid::of_unrestricted(1),
            (run, &shown),
            "BLASTX",
        )
    };
    let refused = refuse(Some(scopes.numbered_from(0))).unwrap_err();
    let text = format!("{refused:#}");
    assert!(
        text.contains("has the display id ref|XX_000009.1| (the id of its description line)"),
        "{text}"
    );
    assert!(
        text.contains("the id of a query read with -parse_deflines"),
        "{text}"
    );
    refuse(None).unwrap();
}

// Line RG item X7-2h, review RV2H-1 B2-1: beside outfmt 5 the description lines of BLASTN,
// BLASTX, TBLASTN and TBLASTX (and of BLASTP, `ListedTitles::refuse_display_ids_of_queries`) ask
// the run's scope (`QueryScopes::with_batch_starts`), where outfmt 0 to 4 alone hold one batch's:
// a query of the batch that reports the sequence keeps the refusal of outfmt 0 alone; one of an
// earlier batch, and several, get the words of that find; one of a later batch is none, which
// each format alone writes. An id of another batch's query does not hide a query of the reporting
// batch that outfmt 0 alone finds weakly. Without the batches' starts (outfmt 5 alone, or a
// format beside it that keeps the run's scope) every find is the batch's own. Where the batches
// keep their keys (`QueryScopes::with_batch_keys`, every program's database search with a
// description table beside outfmt 5), several queries of the run are looked up in the reporting
// batch's keys alone, as outfmt 0 alone finds them (review rv2011b M2 of line RG-KB): one of them
// in it keeps the refusal of outfmt 0 alone, none is nothing found; every other find is judged as
// without the keys.
#[test]
fn a_display_id_beside_outfmt_5_is_judged_by_the_batch_of_the_query_it_finds() {
    use crate::blastinput::query_batch::{AnchoredBatchScopes, QueryScopeSpan, QueryScopes};
    use crate::report::db_subject::ParsedSubject;
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::model::{ParsedSeqId, TextseqId};
    const BATCH: &str = "in the query batch that reports it, or an id that NCBI BLAST+'s scope \
                         matches weakly to it: NCBI BLAST+ shows that query's title in its \
                         description line (outfmt 0 to 4)";
    const EARLIER: &str = "has the display id gb|AAQ00001.1| (the id of its description line), \
                           the id of an earlier query batch's query read with -parse_deflines: \
                           NCBI BLAST+ keeps the run's scope, which holds that query, only for \
                           outfmt 5, and shows the sequence itself in the formats whose scope \
                           holds one batch";
    const EARLIER_WEAK: &str = "has the display id gb|AAQ00001| (the id of its description line), \
                                which NCBI BLAST+'s scope can match weakly to the id of an \
                                earlier query batch's query read with -parse_deflines: NCBI BLAST+ \
                                keeps the run's scope, which holds that query, only for outfmt 5, \
                                and shows the sequence itself in the formats whose scope holds \
                                one batch";
    const SEVERAL: &str =
        "has the display id gb|AAQ00001| (the id of its description line), which \
                           NCBI BLAST+'s scope can match weakly to the ids of several queries of \
                           the run read with -parse_deflines: NCBI BLAST+ keeps the run's scope, \
                           which holds them, only for outfmt 5, and in the description lines \
                           (outfmt 0 to 4), whose scope holds one batch, can show the title of \
                           one of them where the query batch that reports it holds one, else \
                           shows the sequence's own title";
    let config = crate::blastinput::fasta_reader::ReaderConfig::query("BLASTP", true, false)
        .with_parse_deflines(true);
    let read = |id: &str| {
        let fasta = format!(">{id} q\nMKV\n");
        let mut source =
            crate::blastinput::fasta_reader::FastaInputSource::from_bytes(fasta.as_bytes(), config);
        crate::blastinput::fasta_reader::read_all(&mut source, &mut |_| Ok(())).unwrap()
    };
    let local_ids = ["Query_1"; 3];
    let shown = AnchoredBatchScopes::of_local_ids(&local_ids, vec![0..3]);
    // Three batches of one query each; the second reports the sequence `gb|AAQ00001` with the
    // version `version`.
    let judged = |ids: [&str; 3], version: Option<i32>, (both_spans, keys): (bool, bool)| {
        let mut scopes = QueryScopes::new(QueryScopeSpan::Run, "BLASTP")
            .with_batch_starts(both_spans)
            .with_batch_keys(keys);
        for (first, id) in ids.into_iter().enumerate() {
            scopes.add_batch(&read(id), &[false], first).unwrap();
        }
        let subject = ParsedSubject::new(DeflineSet {
            deflines: vec![BlastDefline {
                title: Some(b"t".to_vec()),
                ids: vec![ParsedSeqId::Genbank(TextseqId {
                    accession: Some(b"AAQ00001".to_vec()),
                    version,
                    ..Default::default()
                })],
                ..BlastDefline::default()
            }],
            utf8: false,
        })
        .unwrap();
        let parsed = [Some(std::sync::Arc::new(subject))];
        // The call's one query is the run's second.
        refuse_display_ids_in_run_scopes(
            0..1,
            |_| vec![0],
            |_| Ok(vec![0]),
            &parsed,
            |_| crate::seqdb::Oid::of_unrestricted(1),
            (Some(scopes.numbered_from(1)), &shown),
            "BLASTP",
        )
        .map_err(|refusal| format!("{refusal:#}"))
    };
    let (one, two, other, last) = (
        "gb|AAQ00001.1|",
        "gb|AAQ00001.2|",
        "gb|AAQ00008.1|",
        "gb|AAQ00009.1|",
    );
    // The words without the batches' keys, then with them.
    for (ids, version, words, keyed) in [
        ([other, one, last], Some(1), Some(BATCH), Some(BATCH)),
        ([one, other, last], Some(1), Some(EARLIER), Some(EARLIER)),
        ([other, last, one], Some(1), None, None),
        ([other, one, last], None, Some(BATCH), Some(BATCH)),
        (
            [one, other, last],
            None,
            Some(EARLIER_WEAK),
            Some(EARLIER_WEAK),
        ),
        ([other, last, one], None, None, None),
        ([one, two, last], None, Some(SEVERAL), Some(BATCH)),
        ([other, one, two], None, Some(SEVERAL), Some(BATCH)),
        ([one, last, two], None, Some(SEVERAL), None),
        // The id itself in another batch, and a weak match in the one that reports.
        (["gb|AAQ00001|", one, last], None, Some(BATCH), Some(BATCH)),
        ([other, one, "gb|AAQ00001|"], None, Some(BATCH), Some(BATCH)),
        // The id itself in a later batch, and a weak match in an earlier one: the reporting
        // batch's scope finds neither.
        ([one, other, "gb|AAQ00001|"], None, None, None),
    ] {
        for (keys, words) in [(false, words), (true, keyed)] {
            let case = format!("{ids:?} {version:?} keys {keys}");
            match (judged(ids, version, (true, keys)), words) {
                (Ok(()), None) => {}
                (Err(refusal), Some(words)) => {
                    assert!(refusal.contains(words), "{case}: {refusal}");
                }
                (judged, _) => panic!("{case}: {judged:?}"),
            }
            let refusal = judged(ids, version, (false, keys)).unwrap_err();
            assert!(refusal.contains(BATCH), "{case}: {refusal}");
        }
    }
}

// blast_seqsrc.c:467-519: each HSP widened by 1024 bases within the sequence, sorted by
// start, merged unless it starts more than 1024 bases after the range before.
#[test]
fn partial_ranges_are_ncbis() {
    assert_eq!(x_partial_ranges_padded([], 100, 1024), vec![]);
    assert_eq!(
        x_partial_ranges_padded([(10, 20)], 100, 1024),
        vec![(0, 100)]
    );
    // 3976..7024, 5476..8024, 8976..11124: each within 1024 of the one before.
    assert_eq!(
        x_partial_ranges_padded([(6500, 7000), (5000, 6000), (10000, 10100)], 20000, 1024),
        vec![(3976, 11124)]
    );
    // 0..1124 and 3172..6124: 3172 > 1124 + 1024.
    assert_eq!(
        x_partial_ranges_padded([(4196, 5100), (0, 100)], 5500, 1024),
        vec![(0, 1124), (3172, 5500)]
    );
    // 0..1124 and 2148..: exactly 1024 apart merges.
    assert_eq!(
        x_partial_ranges_padded([(0, 100), (3172, 3200)], 10000, 1024),
        vec![(0, 4224)]
    );
    // A range inside the one before.
    assert_eq!(
        x_partial_ranges_padded([(5000, 9000), (6000, 6100)], 20000, 1024),
        vec![(3976, 10024)]
    );
}

// blast_traceback.c:1346-1363: a translated HSP's span, turned over the sequence for a frame
// below 0, clipped to it.
#[test]
fn translated_partial_spans_are_ncbis() {
    assert_eq!(translated_partial_span(10, 20, 1, 100), (24, 66));
    assert_eq!(translated_partial_span(0, 20, 2, 100), (0, 66));
    assert_eq!(translated_partial_span(10, 33, 3, 100), (24, 100));
    // 24..66 turned over 100 bases.
    assert_eq!(translated_partial_span(10, 20, -1, 100), (34, 76));
    assert_eq!(translated_partial_span(0, 31, -3, 100), (1, 100));
}

#[test]
fn loaded_parts_reach_the_flipped_and_mirrored_ends() {
    // A plus range [4465, 4705) of 70,000 bases: read as it is, flipped by a prefetch to end at
    // L - s + 2, mirrored by a minus subject row's strings to end at L - s.
    let read = |prefetch, strings| {
        let mut parts = LoadedParts::default();
        parts.add((4465, 4705), prefetch, strings);
        parts.to(70_000)
    };
    assert_eq!(LoadedParts::default().to(70_000), 0);
    assert_eq!(read(Some(false), None), 4705);
    assert_eq!(read(Some(true), None), 65_537);
    assert_eq!(read(None, Some(false)), 4705);
    assert_eq!(read(None, Some(true)), 65_535);
    // A flipped prefetch reads no plus range; the ends stay inside the sequence.
    let mut right = LoadedParts::default();
    right.add((65_400, 65_640), Some(true), None);
    assert_eq!(right.to(70_000), 4602);
    right.add((0, 240), Some(true), None);
    assert_eq!(right.to(70_000), 70_000);
    let mut merged = LoadedParts::default();
    merged.merge(right);
    assert_eq!(merged, right);
}

/// A lookup's error that the refusal of a Seq-align id's other holders quotes (`error_words`):
/// NCBI's message in LOSAT's words (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12); LOSAT's
/// own error as it is.
#[test]
fn a_lookups_error_is_quoted_in_losats_words() {
    let mapped = SeqDbError::MemoryMap(
        b"CMemoryFile: Cannot memory map file '/d/x.pin':Permission denied".to_vec(),
    );
    assert_eq!(
        error_words(&mapped),
        "Database memory map file error - Cannot memory map file '/d/x.pin':Permission denied"
    );
    let own = SeqDbError::Internal("a lookup file that ends early".to_owned());
    assert_eq!(error_words(&own), "a lookup file that ends early");
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:397-414
// `x_GetOid` serves the sequence its lookup gives only where one of its ids compares equal to the
// asked id (`CSeq_id::Compare` gives `e_YES`); else the scope asks its next loader (review 1 of
// line DBID item dlz, B1: probes `pl` and `pll`). A sequence without parsed Seq-ids holds its
// `gnl|BL_ORD_ID|n` alone.
#[test]
fn loader_keeps_header_compares_as_x_get_oid() {
    use crate::seqdb::{OrdinalDefline, SequenceHeader};
    use crate::seqid::{BlastDefline, DeflineSet, ParsedSeqId};
    let id = |text: &str| -> ParsedSeqId {
        crate::seqid::parse::parse_ids(text.as_bytes(), 0, &mut |_| {}).unwrap()[0]
            .clone()
            .unwrap()
    };
    let parsed = |text: &str| {
        let set = DeflineSet {
            deflines: vec![BlastDefline {
                title: Some(b"t".to_vec()),
                ids: vec![id(text)],
                ..BlastDefline::default()
            }],
            utf8: false,
        };
        SequenceHeader::Parsed(set)
    };
    // `lcl|AB000001` for `gb|AB000001|`: the line that NCBI builds the Bioseq of holds it (its local
    // form of the content label), but no id compares equal, so `-db` answers (probe `pl`).
    let local = parsed("lcl|AB000001");
    let SequenceHeader::Parsed(set) = &local else {
        unreachable!()
    };
    assert!(set.bioseq_defline(&id("gb|AB000001|")).is_some());
    assert!(!loader_keeps_header(&local, &id("gb|AB000001|")));
    // `gb|AB000001.1|` for `lcl|AB000001` (probe `pll`).
    assert!(!loader_keeps_header(
        &parsed("gb|AB000001.1|"),
        &id("lcl|AB000001")
    ));
    // An accession without a version compares equal to the versioned one.
    assert!(loader_keeps_header(
        &parsed("gb|AB000001.1|"),
        &id("gb|AB000001|")
    ));
    assert!(loader_keeps_header(
        &parsed("gb|AB000001.1|"),
        &id("gb|AB000001.1|")
    ));
    // A sequence without parsed Seq-ids is asked for by its `gnl|BL_ORD_ID|n`.
    let ordinal = SequenceHeader::Ordinal(vec![OrdinalDefline {
        title: b"t".to_vec(),
        bl_ord_id: 7,
        replaced_title_bytes: 0,
        taxid: 0,
        utf8: false,
    }]);
    assert!(loader_keeps_header(&ordinal, &id("gnl|BL_ORD_ID|7")));
    assert!(!loader_keeps_header(&ordinal, &id("gnl|BL_ORD_ID|8")));
    assert!(!loader_keeps_header(&ordinal, &id("lcl|7")));
}

/// The first Seq-id of `text`, as the loader tests ask for it.
fn loader_test_id(text: &str) -> crate::seqid::ParsedSeqId {
    crate::seqid::parse::parse_ids(text.as_bytes(), 0, &mut |_| {}).unwrap()[0]
        .clone()
        .unwrap()
}

/// The protein databases `names` of `tests/db_search`, opened as one list.
fn loader_test_db(names: &[&str]) -> SeqDb {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search");
    let list: Vec<String> = names
        .iter()
        .map(|name| dir.join(name).to_str().unwrap().to_owned())
        .collect();
    SeqDb::open(&list.join(" "), SeqType::Protein).unwrap()
}

/// [`loader_oid`] of `db` for the handle of the Seq-id `text` (`db_subject::loader_seq_id`).
fn loader_test_answer(
    db: &SeqDb,
    lookup: &crate::seqdb::lookup::SeqidLookup<'_>,
    text: &str,
    utf8_posted: bool,
) -> LoaderOid {
    let id = loader_test_id(text);
    let loader_id = crate::report::db_subject::loader_seq_id(&id);
    loader_oid(db, lookup, &id, &loader_id, utf8_posted).unwrap()
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:380-424
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:903-916
/// `loader_oid` where several sequences hold the id (review 36 of line RG item X7-2c, m1):
/// `x_GetOid` tests the first OID of the lookup (`SeqidToOid`) alone. `ids/pshare_v5`'s `lcl|555`
/// (OIDs 0 and 1) is OID 0's, which it keeps, with the Bioseq of its definition line.
#[test]
fn loader_oid_keeps_the_lookups_first_oid_of_several_holders() {
    let db = loader_test_db(&["ids/pshare_v5"]);
    let lookup = db.seqid_lookup().unwrap();
    assert_eq!(
        lookup
            .seqid_to_oids(&loader_test_id("lcl|555"), true)
            .unwrap(),
        vec![0, 1]
    );
    let answer = loader_test_answer(&db, &lookup, "lcl|555", false);
    let LoaderOid::Kept(KeptOid {
        oid: 0,
        ordinal: 0,
        header: KeptHeader::Parsed(set, read),
    }) = &answer
    else {
        panic!("{answer:?}");
    };
    assert_eq!(set.deflines.len(), 1);
    assert_eq!(
        (read.blob, read.bioseq, read.throws),
        (Some(0), crate::seqid::relation::LoadedFind::Found, false)
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-425
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2219-2241
/// `loader_oid` and `KeptHeader::into_bioseq` of a sequence without parsed Seq-ids (line RG-KB
/// item 12i-b, carried into the loader's front end by slice M5 of line RG item X7-2c):
/// `multidb/pU`'s OID 1 (`ptitle 3 of the protein set`) for `gnl|BL_ORD_ID|1`, whose ordinal id
/// compares equal. The loader keeps it and builds its Bioseq of its whole set, whose line holds
/// the id (NCBI BLAST+ 2.17.0 shows it as `BL_ORD_ID:1` with that title for a dropped query of
/// that id, probe `o1.15` of slice M5), so the dropped query's find serves it.
#[test]
fn loader_oid_builds_the_bioseq_of_a_kept_ordinal_header() {
    use crate::report::query_bioseq::{LoaderLoads, ScopeDatabase, Served, DATABASE_SEQUENCE};
    let db = loader_test_db(&["multidb/pU"]);
    let lookup = db.seqid_lookup().unwrap();
    let header = match loader_test_answer(&db, &lookup, "gnl|BL_ORD_ID|1", false) {
        LoaderOid::Kept(KeptOid {
            oid: 1,
            ordinal: 1,
            header: header @ KeptHeader::Ordinal(_),
        }) => header,
        answer => panic!("{answer:?}"),
    };
    let id = loader_test_id("gnl|BL_ORD_ID|1");
    let (set, read) = header.into_bioseq(&db, 1, &id).unwrap();
    assert_eq!(set.deflines.len(), 1);
    assert_eq!(set.deflines[0].ids, vec![id.clone()]);
    assert_eq!(
        set.deflines[0].title.as_deref(),
        Some(&b"ptitle 3 of the protein set"[..])
    );
    assert_eq!(
        (read.blob, read.bioseq, read.throws),
        (Some(1), crate::seqid::relation::LoadedFind::Found, false)
    );
    let database = ScopeDatabase {
        sequence: DATABASE_SEQUENCE,
        seqdb: &db,
        lookup: Some(&lookup),
        indexed: None,
    };
    for several_batches in [false, true] {
        assert_eq!(
            database
                .serves(&id, LoaderLoads::of_batches(several_batches))
                .unwrap(),
            Served::Kept(1)
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:380-424
/// `loader_oid` where the lookup's first OID is a sequence that `x_GetOid` does not keep and a
/// later one holds the id (the layout of cell `s1.lcl.f15` of review 36 of line RG item X7-2c,
/// m1): the loader tries no other OID. In the list `dlz/pq dlz/pz` (NCBI's `blastdbcmd -entry`
/// gives the same OIDs for either order), `lcl|QUERY_1` is the key of `pq`'s `gb|QUERY_1|` (OID
/// 0: makeblastdb writes the accession in upper case) and the upper-case key of `pz`'s
/// `lcl|Query_1` (OID 4), which compares equal to it (local string ids compare in any letter
/// case): the lookup gives OID 0 first, which the loader does not keep, so the scope asks its next
/// loader; in a run of several query batches the dropped query's find is unsure of OID 4
/// (`ScopeDatabase::serves`). `gb|Query_1|` gives OID 0 too, which the loader keeps, and
/// `lcl|Query_1` OID 4 alone; `gb|AB000001|` gives `pq`'s `lcl|AB000001` (OID 1) alone, which it
/// does not keep.
#[test]
fn loader_oid_does_not_keep_a_first_oid_that_another_holder_follows() {
    use crate::report::query_bioseq::{
        LoaderLoads, ScopeDatabase, Served, Unsure, DATABASE_SEQUENCE,
    };
    let db = loader_test_db(&["dlz/pq", "dlz/pz"]);
    let lookup = db.seqid_lookup().unwrap();
    assert_eq!(
        lookup
            .seqid_to_oids(&loader_test_id("lcl|QUERY_1"), true)
            .unwrap(),
        vec![0, 4]
    );
    let answer = loader_test_answer(&db, &lookup, "lcl|QUERY_1", false);
    assert!(matches!(answer, LoaderOid::NotKept), "{answer:?}");
    for (text, oid) in [("gb|Query_1|", 0), ("lcl|Query_1", 4)] {
        let answer = loader_test_answer(&db, &lookup, text, false);
        assert!(
            matches!(answer, LoaderOid::Kept(KeptOid { oid: kept, .. }) if kept == oid),
            "{text}: {answer:?}"
        );
    }
    assert_eq!(
        lookup
            .seqid_to_oid(&loader_test_id("gb|AB000001|"))
            .unwrap(),
        Some(1)
    );
    let answer = loader_test_answer(&db, &lookup, "gb|AB000001|", false);
    assert!(matches!(answer, LoaderOid::NotKept), "{answer:?}");
    let answer = loader_test_answer(&db, &lookup, "lcl|Query_9", false);
    assert!(matches!(answer, LoaderOid::NotFound), "{answer:?}");
    let database = ScopeDatabase {
        sequence: DATABASE_SEQUENCE,
        seqdb: &db,
        lookup: Some(&lookup),
        indexed: None,
    };
    let serves = |several_batches: bool| {
        database
            .serves(
                &loader_test_id("lcl|QUERY_1"),
                LoaderLoads::of_batches(several_batches),
            )
            .unwrap()
    };
    assert_eq!(serves(false), Served::Nothing);
    assert_eq!(serves(true), Served::Unsure(Unsure::OtherBatch(4)));
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:404-416
/// `loader_oid` where the header of the lookup's first OID holds a UTF8String (review 36 of line
/// RG item X7-2c, B1): `dlz/u8dom`'s OID 0 (`lcl|Query_1`, whose lookup `gb|Query_1|` gives too).
/// `GetSeqIDs` posts NCBI's warning before the test of the ids, so the answer is that record while
/// the run has not posted it, kept or not; once it has, the test's.
#[test]
fn loader_oid_answers_the_header_utf8_string_before_the_test() {
    let db = loader_test_db(&["dlz/u8dom"]);
    let lookup = db.seqid_lookup().unwrap();
    let record = crate::seqdb::VolumeRecord::of_one_volume(0);
    for text in ["lcl|Query_1", "gb|Query_1|"] {
        let answer = loader_test_answer(&db, &lookup, text, false);
        assert!(
            matches!(answer, LoaderOid::HeaderUtf8(at) if at == record),
            "{text}: {answer:?}"
        );
    }
    let answer = loader_test_answer(&db, &lookup, "lcl|Query_1", true);
    assert!(
        matches!(answer, LoaderOid::Kept(KeptOid { oid: 0, .. })),
        "{answer:?}"
    );
    assert_eq!(
        lookup.seqid_to_oid(&loader_test_id("gb|Query_1|")).unwrap(),
        Some(0)
    );
    let answer = loader_test_answer(&db, &lookup, "gb|Query_1|", true);
    assert!(matches!(answer, LoaderOid::NotKept), "{answer:?}");
    // OID 1 holds no UTF8String.
    let answer = loader_test_answer(&db, &lookup, "lcl|myprof", false);
    assert!(
        matches!(answer, LoaderOid::Kept(KeptOid { oid: 1, .. })),
        "{answer:?}"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2735-2789
/// `loader_oid` where the lookup itself reads a header with a UTF8String (review 36b of line RG
/// item X7-2c, F1): the version check of an accession in a version 4 database (`x_CheckVersions`)
/// reads each candidate's header, and NCBI posts its warning there whether the lookup then gives
/// a sequence or not. `tests/blastdbcmd/db/d4` with the title of OID 1 (`XP_800001.1`) made a
/// UTF8String: `ref|XP_800001.3|`, a version that no sequence holds, answers that record while the
/// run has not posted the warning, and no sequence once it has; the note is taken either way, and
/// a note of an earlier lookup is no answer of the next. The dropped query's find
/// (`ScopeDatabase::serves`) is unsure of it.
#[cfg(unix)]
#[test]
fn loader_oid_answers_the_lookups_own_utf8_string_read() {
    use crate::report::query_bioseq::{
        LoaderLoads, ScopeDatabase, Served, Unsure, DATABASE_SEQUENCE,
    };
    // The title tag of OID 1 (`XP_800001.1 dup one a`) made a UTF8String's.
    let dir = crate::utils::test_dir::d4_with_utf8_title("loader-oid-utf8");
    let db = SeqDb::open(dir.join("d4").to_str().unwrap(), SeqType::Protein).unwrap();
    let lookup = db.seqid_lookup().unwrap();
    let record = crate::seqdb::VolumeRecord::of_one_volume(1);
    let answer = loader_test_answer(&db, &lookup, "ref|XP_800001.3|", false);
    assert!(
        matches!(answer, LoaderOid::LookupUtf8(at) if at == record),
        "{answer:?}"
    );
    assert!(lookup.take_utf8().is_none());
    let answer = loader_test_answer(&db, &lookup, "ref|XP_800001.3|", true);
    assert!(matches!(answer, LoaderOid::NotFound), "{answer:?}");
    assert!(lookup.take_utf8().is_none());
    // A note that an earlier lookup left is not this ask's.
    assert!(lookup
        .seqid_to_oid(&loader_test_id("ref|XP_800001.3|"))
        .unwrap()
        .is_none());
    let answer = loader_test_answer(&db, &lookup, "ref|XP_999999.1|", false);
    assert!(matches!(answer, LoaderOid::NotFound), "{answer:?}");
    let database = ScopeDatabase {
        sequence: DATABASE_SEQUENCE,
        seqdb: &db,
        lookup: Some(&lookup),
        indexed: None,
    };
    for several_batches in [false, true] {
        assert_eq!(
            database
                .serves(
                    &loader_test_id("ref|XP_800001.3|"),
                    LoaderLoads::of_batches(several_batches)
                )
                .unwrap(),
            Served::Unsure(Unsure::Utf8(record))
        );
        assert!(lookup.take_utf8().is_none());
    }
}

// Line RG-KB item 12i-c: what the scope gets by a Seq-align id in the Bioseq of the database
// sequence that `x_GetOid` keeps (`kept_bioseq`). The Bioseq is built from the first line that
// holds the id or its local form (`lcl|AB12` for `pir|AB12|`); NCBI 2.17.0's scope gets it for
// `pir|AB12|` by the name alone `gb||AB12` of that line where the tree of that name holds no
// unpacked accession of the prefix `AB`: one on a line of the sequence (`gb|AB34|NAMEX`, whose
// handle the load registers) blocks it; else the handles of the rest of the run decide
// (`unsure`, refused).
#[test]
fn kept_bioseq_finds_the_id_in_the_line_it_builds_the_bioseq_of() {
    use crate::seqid::{BlastDefline, DeflineSet, ParsedSeqId};
    let id = |text: &str| -> ParsedSeqId {
        crate::seqid::parse::seq_id_from_text(
            text.as_bytes(),
            crate::seqid::accguide::parse_flags::ANY_RAW,
            &mut |_| {},
        )
        .expect("a Seq-id")
    };
    let set = |lines: &[&[&str]]| DeflineSet {
        deflines: lines
            .iter()
            .map(|ids| BlastDefline {
                title: Some(b"t".to_vec()),
                ids: ids.iter().map(|&text| id(text)).collect(),
                ..BlastDefline::default()
            })
            .collect(),
        utf8: false,
    };
    use crate::seqid::relation::LoadedFind::{self, Found, NotFound, Unsure};
    let read = |bioseq: LoadedFind, throws: bool| ScopeBioseq {
        blob: Some(3),
        bioseq,
        throws,
    };
    let pir = id("pir|AB12|");
    let name_alone: &[&str] = &["lcl|AB12", "gb||AB12"];
    assert_eq!(
        kept_bioseq(&set(&[name_alone, &["pir|AB12|"]]), 3, &pir),
        read(Unsure, false)
    );
    // Its reader gets no sure answer, which it refuses (`scope_bioseq`).
    assert_eq!(
        kept_bioseq(&set(&[name_alone, &["pir|AB12|"]]), 3, &pir).sure(),
        None
    );
    assert_eq!(
        kept_bioseq(
            &set(&[name_alone, &["pir|AB12|"], &["gb|AB34|NAMEX"]]),
            3,
            &pir
        ),
        read(NotFound, false)
    );
    // An accession that does not pack: the weak match surely holds.
    let pirw = id("pir|PIRW1|");
    assert_eq!(
        kept_bioseq(
            &set(&[&["lcl|PIRW1", "gb||PIRW1"], &["pir|PIRW1|"]]),
            3,
            &pirw
        ),
        read(Found, false)
    );
    // Its own handle on the first line that holds it.
    assert_eq!(
        kept_bioseq(&set(&[&["gb|AB000001.1|"]]), 3, &id("gb|AB000001.1|")),
        read(Found, false)
    );
    assert_eq!(
        kept_bioseq(&set(&[&["gb|AB000001.1|"]]), 3, &id("gb|AB000001.1|")).sure(),
        Some(ScopeBioseq {
            blob: Some(3),
            bioseq: true,
            throws: false,
        })
    );
    // A local form's line that holds no id the scope takes (`lcl|888 ^A gi|888`), and no line
    // that holds the id or its local form (the load throws).
    assert_eq!(
        kept_bioseq(&set(&[&["lcl|888"], &["gi|888"]]), 3, &id("gi|888")),
        read(NotFound, false)
    );
    assert_eq!(
        kept_bioseq(&set(&[&["gb|AB000001.1|"]]), 3, &id("gb|AB000002|")),
        read(NotFound, true)
    );
}

// Line PAUD SIS-1: without a list (`SeqDb::drops_lineless_hits` false), the line check reads each
// sequence's header once (the walk to its first Seq-id, `seqdb::header::holds_a_seqid`) and keeps
// its answer, as under a list: once the header file is emptied, a new read fails, while the check
// gives the answers of its first reads; a read that fails is not kept, so the check reads again
// once the file is back. lnn's sequence 0 has one line, with no Seq-id (filter_tests.rs).
#[cfg(unix)]
#[test]
fn the_line_check_reads_each_header_once_without_a_list() {
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/idlist");
    let dir = crate::utils::test_dir::TempDir::unique("line-check-once");
    for entry in std::fs::read_dir(&source).unwrap() {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_str().unwrap().to_owned();
        if name.starts_with("lnn.") {
            std::fs::copy(&path, dir.join(&name)).unwrap();
        }
    }
    let db = SeqDb::open(dir.join("lnn").to_str().unwrap(), SeqType::Nucleotide).unwrap();
    assert!(!db.drops_lineless_hits());
    let fresh: Vec<(bool, bool)> = (0..db.num_seqs())
        .map(|ordinal| db.line_read(ordinal).unwrap())
        .collect();
    assert_eq!(fresh, [(false, false), (true, false), (true, false)]);
    let answer = |read: LineRead| (read.kept, read.utf8);
    let check = LineCheck::new(&db);
    for ordinal in (0..db.num_seqs()).chain((0..db.num_seqs()).rev()) {
        assert_eq!(
            answer(check.read(ordinal).unwrap()),
            fresh[ordinal as usize]
        );
    }
    // The same file, which the database holds open, emptied.
    let header = dir.join("lnn.nhr");
    let bytes = std::fs::read(&header).unwrap();
    std::fs::File::create(&header).unwrap();
    for ordinal in 0..db.num_seqs() {
        assert!(
            db.line_read(ordinal).is_err(),
            "ordinal {ordinal} still reads"
        );
    }
    for ordinal in 0..db.num_seqs() {
        assert_eq!(
            answer(check.read(ordinal).unwrap()),
            fresh[ordinal as usize]
        );
    }
    let other = LineCheck::new(&db);
    assert!(other.read(1).is_err());
    std::fs::write(&header, &bytes).unwrap();
    assert_eq!(answer(other.read(1).unwrap()), fresh[1]);
}

// Line PAUD PRE-RPSLINE: a check by OID (`LineCheck::reading`, the Seq-aligns of an RPS search,
// `rps_search::volumes::report_ordinal_ids`) answers for each sequence, included or not, as the
// read it keeps (`SeqDb::keeps_line_of_oid`, `SeqDb::erases_a_line_of_oid`), in any order and
// again; once read, from its cache (the header file emptied: a new read fails); a read's error,
// with the same words, each time, and not kept (the file back: the check reads it). ompx: the
// alias files' OID_MASK_TYPE over omp, with OIDs 1 and 5 left out of its OIDLIST
// (`seqdb::alias_tests`).
#[cfg(unix)]
#[test]
fn a_check_by_oid_answers_as_each_read_of_the_header() {
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/oidmask");
    let dir = crate::utils::test_dir::TempDir::unique("line-check-oid");
    for entry in std::fs::read_dir(&source).unwrap() {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_str().unwrap().to_owned();
        if name.starts_with("omp.") || name == "ompx.pal" {
            std::fs::copy(&path, dir.join(&name)).unwrap();
        }
    }
    let db = SeqDb::open(dir.join("ompx").to_str().unwrap(), SeqType::Protein).unwrap();
    assert!(db.drops_lineless_hits());
    let keeps: Vec<bool> = (0..8)
        .map(|oid| db.keeps_line_of_oid(oid).unwrap())
        .collect();
    let erases: Vec<bool> = (0..8)
        .map(|oid| db.erases_a_line_of_oid(oid).unwrap())
        .collect();
    assert_eq!(erases, [false, true, true, true, false, true, false, false]);
    assert!(keeps.contains(&true) && keeps.contains(&false), "{keeps:?}");
    let keep_check = LineCheck::reading(&db, SeqDb::keeps_line_of_oid);
    let erase_check = LineCheck::reading(&db, SeqDb::erases_a_line_of_oid);
    for oid in (0..8).chain((0..8).rev()) {
        assert_eq!(keep_check.read(oid).unwrap(), keeps[oid as usize], "{oid}");
        assert_eq!(
            erase_check.read(oid).unwrap(),
            erases[oid as usize],
            "{oid}"
        );
    }
    // Past the volumes: the read's error, each time.
    let past = db.keeps_line_of_oid(1000).unwrap_err().to_string();
    for _ in 0..2 {
        assert_eq!(keep_check.read(1000).unwrap_err().to_string(), past);
    }
    // The same file, which the database holds open, emptied.
    let header = dir.join("omp.phr");
    let bytes = std::fs::read(&header).unwrap();
    std::fs::File::create(&header).unwrap();
    for oid in 0..8 {
        assert!(db.keeps_line_of_oid(oid).is_err(), "OID {oid} still reads");
        assert!(
            db.erases_a_line_of_oid(oid).is_err(),
            "OID {oid} still reads"
        );
    }
    for oid in 0..8 {
        assert_eq!(keep_check.read(oid).unwrap(), keeps[oid as usize], "{oid}");
        assert_eq!(
            erase_check.read(oid).unwrap(),
            erases[oid as usize],
            "{oid}"
        );
    }
    let other = LineCheck::reading(&db, SeqDb::keeps_line_of_oid);
    let failed = db.keeps_line_of_oid(2).unwrap_err().to_string();
    assert_eq!(other.read(2).unwrap_err().to_string(), failed);
    std::fs::write(&header, &bytes).unwrap();
    assert_eq!(other.read(2).unwrap(), keeps[2]);
}

// Line RG-XT unit U10 (K-N and review RV_U10 F1, F2) and item X7-2h-U12 (review RVU12A F2: the one
// form of TBLASTN, TBLASTX, BLASTP and psiblast, `RunReads`): what NCBI's run reads of each rank,
// the most that a query that reports it reads, each query asking with its batch's first query
// (whether the run reaches that batch, `HitLoads::prefetches` there); a query in no batch range
// asks by itself. The titles that a rank's reads check: none where the run reads nothing of it,
// the Seq-aligns' where no load reads it, the reports' where one does. A walk that leaves no
// subject unread asks nothing: every rank is loaded.
#[test]
fn what_the_run_reads_of_a_rank_is_the_most_that_a_query_that_reports_it_reads() {
    use RankReads::{Loaded, Never, SeqAligns};
    // Queries 0 and 1 in one batch, 2 and 3 in the next, 4 in none; ranks 0 to 5: query 0 reports
    // rank 0, query 1 rank 1, query 2 ranks 2 and 0, query 3 rank 3, query 4 rank 4.
    let reports = [(0, 0), (1, 1), (2, 2), (2, 0), (3, 3), (4, 4)];
    let batches = [0..2, 2..4];
    assert_eq!(
        (0..5)
            .map(|query| batch_first(&batches, query))
            .collect::<Vec<_>>(),
        [0, 0, 2, 2, 4]
    );
    let by_batch = |reached: fn(usize) -> bool| {
        move |_: usize, first: usize, _: usize| if reached(first) { Loaded } else { Never }
    };
    // The run ends at query 1's report: the batch of query 2 is not reached; query 4 asks itself.
    let reads = rank_reads(
        reports,
        &batches,
        by_batch(|first| first < 2 || first == 4),
        6,
    );
    assert_eq!(reads, [Loaded, Loaded, Never, Never, Loaded, Never]);
    // Query 3 asks with its batch's first query, 2.
    let reads = rank_reads(reports, &batches, by_batch(|first| first == 2), 6);
    assert_eq!(reads, [Loaded, Never, Loaded, Loaded, Never, Never]);
    // Rank 0: query 0's Seq-aligns, then query 2's load; then the other way round.
    let by_query = |of: [RankReads; 5]| move |query: usize, _: usize, _: usize| of[query];
    let reads = rank_reads(
        reports,
        &batches,
        by_query([SeqAligns, SeqAligns, Loaded, Never, SeqAligns]),
        6,
    );
    assert_eq!(reads, [Loaded, SeqAligns, Loaded, Never, SeqAligns, Never]);
    let reads = rank_reads(
        reports,
        &batches,
        by_query([Loaded, Never, SeqAligns, SeqAligns, Never]),
        6,
    );
    assert_eq!(reads, [Loaded, Never, SeqAligns, SeqAligns, Never, Never]);
    // Rank 0: query 0's Seq-aligns, then query 2's batch, which the run does not reach: a later
    // query that reads less leaves what an earlier one read.
    let reads = rank_reads(
        reports,
        &batches,
        by_query([SeqAligns, Loaded, Never, Never, Never]),
        6,
    );
    assert_eq!(reads, [SeqAligns, Loaded, Never, Never, Never, Never]);
    // The titles checked.
    let titles = TitleReads::Reports;
    assert_eq!(Never.titles(titles), None);
    assert_eq!(SeqAligns.titles(titles), Some(TitleReads::SeqAligns));
    assert_eq!(Loaded.titles(titles), Some(titles));
    // A walk that leaves no subject unread: every rank is loaded, and the reports are not asked.
    let loads = crate::report::db_subject::HitLoads::default();
    let prefetch = BatchPrefetch::at(
        Some(0),
        PrefetchFormat::of(6, false),
        5,
        0,
        &batches,
        (
            |_: std::ops::Range<usize>| 0,
            |_: std::ops::Range<usize>| false,
        ),
    );
    let mut run = RunReads::new(&loads, &prefetch, &batches, |rank: usize| rank, 6);
    let unasked = || -> [(usize, usize); 0] { panic!("no subject is unread") };
    assert_eq!(run.of(5, unasked), Loaded);
}

// Line RG-XT unit U10 (U10G's KNOWN 1, row `db.tchar.tblastn.u10.titlesrc.0`) and item X7-2h-U12
// (the one form of TBLASTN, TBLASTX, BLASTP and psiblast): what LOSAT's refusals of a rank check
// (`RankReads::shown`): nothing where the run reads nothing of it; where its batch's Seq-aligns
// alone read it, their title read and nothing that a report shows (no row, description, `Hit`,
// name or prefetch of it is written or made); the run's reports where a load reads it.
#[test]
fn what_the_reports_show_of_a_rank_is_what_its_read_reads() {
    use RankReads::{Loaded, Never, SeqAligns};
    let printed = crate::report::tabular::PrintedIds {
        subject: true,
        all: true,
    };
    let shown = ParsedShown {
        tabular: true,
        pairwise: true,
        structured: true,
        joined: BY_FIRST,
        sam: true,
        taxonomy: true,
        words: printed,
        prefetched: true,
        titles: TitleReads::Reports,
        holder_tables: HolderTables::default(),
        scopes_apart: false,
    };
    assert!(Never.shown(shown).is_none());
    let seq_aligns = SeqAligns.shown(shown).unwrap();
    assert_eq!(seq_aligns.titles, TitleReads::SeqAligns);
    assert!(!seq_aligns.reads_bioseq());
    assert!(!seq_aligns.resolves_subject());
    assert!(!seq_aligns.pairwise && !seq_aligns.tabular && !seq_aligns.prefetched);
    assert_eq!(
        seq_aligns.words,
        crate::report::tabular::PrintedIds::default()
    );
    let loaded = Loaded.shown(shown).unwrap();
    assert_eq!(loaded.titles, TitleReads::Reports);
    assert!(loaded.pairwise && loaded.tabular && loaded.structured && loaded.sam);
    assert!(loaded.taxonomy && loaded.prefetched && loaded.joined.any());
    assert_eq!(loaded.words, printed);
}

// Line RG-XT unit U10 (review RV_U10 F1, F2; run 4 mutation never_off) and item X7-2h-U12 (the one
// form): what NCBI's run reads of a subject that a query reports (`rank_read`): nothing in a batch
// that the run does not reach, whatever its prefetch or its loads would read (the CLI test of a
// run restricted by a taxid list,
// `tblastn_refuses_no_title_of_the_batches_after_a_load_that_ends_a_restricted_run`, and the rows
// `db.runend.bp.nva.6s` and `db.runend.tx.nvw.6s` tell Never from SeqAligns too:
// `SeqDb::filters_header_sets` holds there); a load where the batch's prefetch or a report's load
// reads it; the Seq-aligns alone where neither does.
#[test]
fn a_subject_of_a_batch_that_the_run_does_not_reach_is_read_by_nothing() {
    use crate::report::db_subject::HitLoad;
    use RankReads::{Loaded, Never, SeqAligns};
    for prefetched in [false, true] {
        for load in [HitLoad::Unread, HitLoad::Loaded, HitLoad::Throws] {
            assert_eq!(
                rank_read(false, prefetched, load),
                Never,
                "{prefetched} {load:?}"
            );
        }
    }
    assert_eq!(rank_read(true, true, HitLoad::Unread), Loaded);
    assert_eq!(rank_read(true, false, HitLoad::Loaded), Loaded);
    assert_eq!(rank_read(true, false, HitLoad::Throws), Loaded);
    assert_eq!(rank_read(true, false, HitLoad::Unread), SeqAligns);
}

// Line RG-XT item X7-2h-U12 (U10G's KNOWN 1 in the other programs, rows `db.runend.*.src.0`): the
// stored title of a reported subject is checked as NCBI's run reads it (`StoredTitle::check_reported`,
// the one check of TBLASTN's, TBLASTX's and BLASTN's stored titles): outfmt 0's title made from a
// source that LOSAT refuses only where a report that the run makes shows the subject (a load
// reads it, `RankReads::shows`), a title with a replaced byte with the title reads of
// `RankReads::shown` (the Seq-aligns' alone of a subject that no load reads, which a database
// without a filtered header set does not refuse), and the run's reads are not asked where neither
// can refuse.
#[test]
fn a_stored_title_is_refused_only_as_the_run_reads_it() {
    use RankReads::{Loaded, Never, SeqAligns};
    let base =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/tchar/tc_dmg_p");
    let db = SeqDb::open(base.to_str().unwrap(), SeqType::Protein).unwrap();
    let check = |stored: &StoredTitle, shown: ParsedShown, read: RankReads| {
        stored.check_reported(&db, 0, (shown, || read), "BLASTN")
    };
    let refused = StoredTitle {
        source: crate::report::defline::SourceTaxname::Refused("a source refused here"),
        ..StoredTitle::default()
    };
    let pairwise = ParsedShown {
        pairwise: true,
        titles: TitleReads::Reports,
        ..ParsedShown::default()
    };
    assert!(check(&refused, pairwise, Never).is_ok());
    assert!(check(&refused, pairwise, SeqAligns).is_ok());
    let error = check(&refused, pairwise, Loaded).unwrap_err().to_string();
    assert!(error.contains("a source refused here"), "{error}");
    let table = ParsedShown {
        tabular: true,
        titles: TitleReads::Reports,
        ..ParsedShown::default()
    };
    let unasked = || -> RankReads { panic!("nothing can be refused") };
    assert!(refused
        .check_reported(&db, 0, (table, unasked), "BLASTN")
        .is_ok());
    let replaced = StoredTitle {
        replaced_bytes: true,
        ..StoredTitle::default()
    };
    assert!(check(&replaced, table, Never).is_ok());
    assert!(check(&replaced, table, SeqAligns).is_ok());
    let error = check(&replaced, table, Loaded).unwrap_err().to_string();
    assert!(
        error.contains("a stored title with a byte outside"),
        "{error}"
    );
}

// Line RG-XT item X7-2h-U12 (U10G's KNOWN 1 in BLASTN, BLASTP and psiblast): what the run reads of
// every rank, for a check that asks them apart from the reads (`RunReads::reads`: BLASTN's records
// on the search's pool, BLASTP's pairwise shown titles of each format): `None` where every subject
// is loaded, else each rank's `RunReads::of`, with `RankReads::shows` true for a loaded one alone.
#[test]
fn every_ranks_read_is_its_read_where_a_subject_may_be_read_by_no_load() {
    use crate::report::db_subject::{FoundInstead, HitLoads, LookupFailure};
    use RankReads::{Loaded, Never, SeqAligns};
    let set = |accession: &str| crate::seqid::DeflineSet {
        deflines: vec![crate::seqid::BlastDefline {
            title: Some(b"t".to_vec()),
            ids: vec![crate::seqid::ParsedSeqId::Genbank(
                crate::seqid::model::TextseqId {
                    accession: Some(accession.as_bytes().to_vec()),
                    version: Some(1),
                    ..Default::default()
                },
            )],
            ..Default::default()
        }],
        utf8: false,
    };
    let failure = LookupFailure::ncbi(crate::seqdb::tax_files::NO_ACCESSION_INFO);
    let thrown = crate::report::db_subject::ParsedSubject::new(set("AAA00001"))
        .unwrap()
        .found_instead(Some(FoundInstead::Failed(failure)));
    let found = |accession| crate::report::db_subject::ParsedSubject::new(set(accession)).unwrap();
    let parsed = [thrown, found("AAA00002"), found("AAA00003")];
    let batches = [0..1];
    let prefetch = BatchPrefetch::at(
        Some(0),
        PrefetchFormat::of(6, false),
        1,
        0,
        &batches,
        (
            |_: std::ops::Range<usize>| 0,
            |_: std::ops::Range<usize>| false,
        ),
    );
    let reports = || [(0, 1), (0, 0), (0, 2)];
    // Every subject loaded: nothing to ask.
    let loaded = HitLoads::default();
    let unasked = || -> [(usize, usize); 0] { panic!("no subject is unread") };
    let run = RunReads::new(&loaded, &prefetch, &batches, |rank: usize| rank, 4);
    assert_eq!(run.reads(unasked), None);
    // One report read one by one: rank 1, then rank 0 (whose lookup throws and ends the report),
    // then rank 2, which no load reads; rank 3 no report shows.
    let loads = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        Some(crate::report::db_subject::RunThrow::every_row(
            crate::report::db_subject::AfterThrow::EndsReport,
        )),
        [(true, vec![Some(1), Some(0), Some(2)])],
        |rank: usize| parsed.get(rank),
        |_, _| 0,
    );
    assert!(loads.leaves_unread());
    let mut run = RunReads::new(&loads, &prefetch, &batches, |rank: usize| rank, 4);
    assert_eq!(run.of(2, reports), SeqAligns);
    let reads = run.reads(reports).unwrap();
    assert_eq!(reads, [Loaded, Loaded, SeqAligns, Never]);
    assert_eq!(
        reads.iter().map(|read| read.shows()).collect::<Vec<_>>(),
        [true, true, false, false]
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2735-2790
// #2201 with #2492: beside outfmt 5, whose scope finds the subject as an earlier batch's query, a
// table's scope loads it, and the lookup of that load reads the headers of the id's other
// versions: one whose title posts (`tc_dmg_p`'s sequence 0) is refused as in the table's run alone.
#[test]
fn a_subject_found_in_one_scope_is_asked_for_the_titles_of_its_versions_in_the_other() {
    use crate::report::db_subject::{CallReads, FormatThrow, HitLoads, LoadsBefore, ThrowRefusal};
    let base =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/tchar/tc_dmg_p");
    let db = SeqDb::open(base.to_str().unwrap(), SeqType::Protein).unwrap();
    let subject = genbank_subject("AAA00001", Some(2))
        .in_database(crate::seqdb::DbSequence::of_unrestricted(2));
    let refusal = |why, found: &[(usize, usize)]| {
        let call = CallReads {
            found: found.iter().copied().collect(),
            ..CallReads::default()
        };
        let parsed = |key: usize| (key == 2).then_some(&subject);
        let loads = HitLoads::of_call(
            LoadsBefore::none(),
            FormatThrow::Refused(why),
            [(true, vec![Some(2)])],
            parsed,
            |_, _| 0,
            (&call, crate::report::db_subject::NO_HOLDER_LINES),
        );
        let refused = refuse_found_apart(&db, [(0, 2)], &loads, parsed, "BLASTN");
        refused.err().map(|error| error.to_string())
    };
    db.note_replaced_title();
    assert_eq!(refusal(ThrowRefusal::Scopes, &[(0, 2)]), None);
    db.note_version_reads(2, vec![0]);
    let text = refusal(ThrowRefusal::Scopes, &[(0, 2)]).unwrap();
    assert!(
        text.starts_with("database sequence 0 has a stored title"),
        "{text}"
    );
    // A subject that no query hides is asked by the checks of the loads themselves, and formats of
    // one scope load nothing of a found one.
    assert_eq!(refusal(ThrowRefusal::Scopes, &[]), None);
    assert_eq!(refusal(ThrowRefusal::Mixed, &[(0, 2)]), None);
}

// Line RG-X BP-HDR-SERIAL (review R2 F-R2-1): the file-order reads before a batch's checks
// (`LineCheck::read_in_file_order`) take ids that the hit lists name again and again (one item
// per query and list): each id is read once, in ascending order, an id whose read fails once
// too (its error is not kept), and the ids are those that sorting every item and dropping the
// repeats gives (`ascending_distinct`, which holds each id once, in a set whose room grows with
// the distinct ids, not with the items, whatever length the iterator reports).
#[cfg(unix)]
#[test]
fn file_order_reads_take_each_listed_id_once_in_ascending_order() {
    thread_local! {
        static READS: std::cell::RefCell<Vec<u32>> = const { std::cell::RefCell::new(Vec::new()) };
    }
    fn noted_read(db: &SeqDb, oid: u32) -> Result<bool, SeqDbError> {
        READS.with(|reads| reads.borrow_mut().push(oid));
        db.keeps_line_of_oid(oid)
    }
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/oidmask");
    let dir = crate::utils::test_dir::TempDir::unique("line-check-file-order");
    for entry in std::fs::read_dir(&source).unwrap() {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_str().unwrap().to_owned();
        if name.starts_with("omp.") || name == "ompx.pal" {
            std::fs::copy(&path, dir.join(&name)).unwrap();
        }
    }
    let db = SeqDb::open(dir.join("ompx").to_str().unwrap(), SeqType::Protein).unwrap();
    let keeps: Vec<bool> = (0..8)
        .map(|oid| db.keeps_line_of_oid(oid).unwrap())
        .collect();
    assert!(db.keeps_line_of_oid(1000).is_err());
    // 300 "queries" of 7 items each over OIDs 0..8 and 1000 (past the volumes), in an order
    // that is not the files'.
    let mut items = Vec::new();
    for query in 0..300u32 {
        for k in 0..7u32 {
            let pick = (query * 5 + k * 3) % 9;
            items.push(if pick == 8 { 1000 } else { 7 - pick });
        }
    }
    let check = LineCheck::reading(&db, noted_read);
    check.read_in_file_order(items.iter().copied());
    let reads = READS.with(|reads| reads.take());
    assert_eq!(reads, [0, 1, 2, 3, 4, 5, 6, 7, 1000]);
    // The checks then take the kept answers; the failed read is read again there.
    for oid in (0..8).rev() {
        assert_eq!(check.read(oid).unwrap(), keeps[oid as usize], "{oid}");
    }
    assert!(check.read(1000).is_err());
    assert_eq!(READS.with(|reads| reads.take()), [1000]);
    // Many items over many ids, the full range of u32 included: the ids of a sort of every
    // item with its repeats dropped.
    let mut state: u32 = 0x2545_f491;
    let mut many: Vec<u32> = (0..200_000)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 17;
            state ^= state << 5;
            state % 30_011 * 143_107
        })
        .collect();
    many.extend([u32::MAX, 0, u32::MAX, 0]);
    let mut sorted = many.clone();
    sorted.sort_unstable();
    sorted.dedup();
    assert!(sorted.len() * 6 < many.len());
    // The set grows with the distinct ids even from an iterator that reports every item as its
    // length (room for all 200,004 would be a capacity of 229,376 ids, a 262,144-slot table: over
    // 7 ids of room per distinct id).
    let distinct = super::distinct_ids(many.iter().copied());
    assert_eq!(distinct.len(), sorted.len());
    let room = distinct.capacity();
    assert!(room <= sorted.len() * 4, "{room}");
    assert_eq!(super::ascending_distinct(many), sorted);
    assert!(super::ascending_distinct(std::iter::empty()).is_empty());
}
