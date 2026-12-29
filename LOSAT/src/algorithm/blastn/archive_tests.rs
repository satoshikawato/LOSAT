use super::*;
use crate::cli::{try_parse_from, Cli, Commands};
use crate::report::archive::options::{self, algorithm_options, ParamValue};
use crate::report::serial::real::double_to_string_posix;

// The `algorithm-options` that NCBI BLAST+ 2.17.0 wrote in the OF8 design's probes
// (S/probe8/out, `check_archive_layout.py opts`), without the `EffectiveSearchSpace` that
// each archive adds: the probe's name, the options given besides the inputs, and the
// list as `Name=variant:value`.
const CASES: &[(&str, &[&str], &str)] = &[
("b_n_allN_db_fmt11", &[], "EvalueThreshold=cutoff:e-value:10 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
// DI-6 (the frozen archives xdrop.*.11 of tests/outfmt0_manifest.tsv): the X-drops and the window
// as given, -no_greedy's algorithms (eDynProgScoreOnly, eDynProgTbck = 0), the window of
// dc-megablast replaced in its place, pyani ANIb's options.
("di6_nogreedy", &["-no_greedy", "-gapopen", "5", "-gapextend", "2"], "EvalueThreshold=cutoff:e-value:10 GapOpeningCost=integer:5 GapExtensionCost=integer:2 GapExtnAlgorithm=integer:0 GapTracebackAlgorithm=integer:0 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
("di6_xdrops", &["-xdrop_ungap", "5", "-xdrop_gap", "12.5", "-xdrop_gap_final", "150", "-window_size", "40"], "EvalueThreshold=cutoff:e-value:10 GapXDropoff=real:12.5 GapXDropoffFinal=real:150 MaskAtHash=boolean:True UngappedMode=boolean:False WindowSize=integer:40 HitlistSize=integer:500"),
("di6_dc_win0", &["-task", "dc-megablast", "-window_size", "0"], "EvalueThreshold=cutoff:e-value:10 MBTemplateType=integer:0 MBTemplateLength=integer:18 WordSize=integer:11 WindowSize=integer:0 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
("di6_anib", &["-task", "blastn", "-xdrop_gap_final", "150", "-dust", "no", "-evalue", "1e-15", "-max_target_seqs", "1"], "EvalueThreshold=cutoff:e-value:1e-15 GapXDropoffFinal=real:150 MaskAtHash=boolean:True DustFiltering=boolean:False UngappedMode=boolean:False HitlistSize=integer:1"),
// DI-6b (the frozen archives minraw.*.11): the value is not recorded (the remote options'
// eBlastOpt_CutoffScore sits under a condition that is always false, api/blast_options_cxx.cpp:435-442).
("di6b_minraw", &["-min_raw_gapped_score", "15"], "EvalueThreshold=cutoff:e-value:10 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
("e_n_badpair_fmt11", &["-reward", "2", "-penalty", "-7"], "EvalueThreshold=cutoff:e-value:10 MismatchPenalty=integer:-7 MatchReward=integer:2 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
("in_n_dust_minus_fmt11", &["-strand", "minus"], "EvalueThreshold=cutoff:e-value:10 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
("in_n_lcase_mask_fmt11", &["-lcase_masking"], "EvalueThreshold=cutoff:e-value:10 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
// SM-3 (the frozen archives sm3.*.11 of tests/outfmt0_manifest.tsv): the value as given.
("sm3_hard", &["-soft_masking", "false"], "EvalueThreshold=cutoff:e-value:10 MaskAtHash=boolean:False UngappedMode=boolean:False HitlistSize=integer:500"),
("sm3_soft", &["-soft_masking", "true"], "EvalueThreshold=cutoff:e-value:10 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
("in_n_mts1_fmt11", &["-task", "blastn", "-max_target_seqs", "1"], "EvalueThreshold=cutoff:e-value:10 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:1"),
("in_n_qloc_fmt11", &["-query_loc", "10-300"], "EvalueThreshold=cutoff:e-value:10 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
("in_n_qloc_full_fmt11", &["-query_loc", "1-480"], "EvalueThreshold=cutoff:e-value:10 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
("m_n_dust_plus_fmt11", &["-strand", "plus"], "EvalueThreshold=cutoff:e-value:10 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
("m_n_lc_minus_fmt11", &["-lcase_masking", "-strand", "minus"], "EvalueThreshold=cutoff:e-value:10 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
("opt_blastn_g1", &["-word_size", "20", "-evalue", "1e-5", "-perc_identity", "90", "-max_hsps", "1", "-qcov_hsp_perc", "50"], "EvalueThreshold=cutoff:e-value:1e-05 WordSize=integer:20 PercentIdentity=real:90 QueryCovHspPerc=real:50 MaxHspsPerSubject=integer:1 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
("opt_blastn_g10", &["-gapopen", "2", "-gapextend", "2"], "EvalueThreshold=cutoff:e-value:10 GapOpeningCost=integer:2 GapExtensionCost=integer:2 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
("opt_blastn_g1rev", &["-qcov_hsp_perc", "50", "-max_hsps", "1", "-perc_identity", "90", "-evalue", "1e-5", "-word_size", "20"], "EvalueThreshold=cutoff:e-value:1e-05 WordSize=integer:20 PercentIdentity=real:90 QueryCovHspPerc=real:50 MaxHspsPerSubject=integer:1 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
("opt_blastn_g2", &["-penalty", "-3", "-culling_limit", "1", "-strand", "plus", "-dust", "no"], "EvalueThreshold=cutoff:e-value:10 MismatchPenalty=integer:-3 MaskAtHash=boolean:True DustFiltering=boolean:False UngappedMode=boolean:False Culling=integer:1 HitlistSize=integer:500"),
// NP O6a (NCBI BLAST+ 2.17.0, O/O6/probe_a): each best hit option when given, between
// `Culling` (which they exclude) and `UseSubjectBestHit`.
("o6a_besthit_both", &["-subject_besthit", "-best_hit_score_edge", "0.05", "-best_hit_overhang", "0.2"], "EvalueThreshold=cutoff:e-value:10 MaskAtHash=boolean:True UngappedMode=boolean:False BestHitOverhang=real:0.2 BestHitScoreEdge=real:0.05 UseSubjectBestHit=boolean:True HitlistSize=integer:500"),
("o6a_besthit_edge", &["-best_hit_score_edge", "0.3"], "EvalueThreshold=cutoff:e-value:10 MaskAtHash=boolean:True UngappedMode=boolean:False BestHitScoreEdge=real:0.3 HitlistSize=integer:500"),
("opt_blastn_g3", &["-reward", "2", "-penalty", "-3", "-gapopen", "5", "-gapextend", "2", "-subject_besthit", "-lcase_masking"], "EvalueThreshold=cutoff:e-value:10 GapOpeningCost=integer:5 GapExtensionCost=integer:2 MismatchPenalty=integer:-3 MatchReward=integer:2 MaskAtHash=boolean:True UngappedMode=boolean:False UseSubjectBestHit=boolean:True HitlistSize=integer:500"),
("opt_blastn_g4", &["-max_target_seqs", "1", "-dust", "20 64 1", "-query_loc", "10-300", "-subject_loc", "10-300", "-dbsize", "1000000"], "EvalueThreshold=cutoff:e-value:10 DbLength=big-integer:1000000 MaskAtHash=boolean:True DustFilteringLevel=integer:20 DustFilteringWindow=integer:64 DustFilteringLinker=integer:1 UngappedMode=boolean:False HitlistSize=integer:1"),
("opt_blastn_g5", &["-num_descriptions", "5", "-num_alignments", "5", "-strand", "minus"], "EvalueThreshold=cutoff:e-value:10 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:5"),
("opt_blastn_g6", &["-task", "dc-megablast", "-template_type", "coding", "-template_length", "16", "-word_size", "12"], "EvalueThreshold=cutoff:e-value:10 MBTemplateType=integer:0 MBTemplateLength=integer:16 WordSize=integer:12 WindowSize=integer:40 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
("opt_blastn_g7", &["-task", "blastn-short"], "EvalueThreshold=cutoff:e-value:1000 MatchReward=integer:1 MismatchPenalty=integer:-3 WordSize=integer:7 DustFiltering=boolean:False SegFiltering=boolean:False RepeatFiltering=boolean:False MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
("short_max_hsps1", &["-task", "blastn-short", "-max_hsps", "1"], "EvalueThreshold=cutoff:e-value:1000 MatchReward=integer:1 MismatchPenalty=integer:-3 WordSize=integer:7 DustFiltering=boolean:False SegFiltering=boolean:False RepeatFiltering=boolean:False MaskAtHash=boolean:True MaxHspsPerSubject=integer:1 UngappedMode=boolean:False HitlistSize=integer:500"),
("short_perc_identity90", &["-task", "blastn-short", "-perc_identity", "90"], "EvalueThreshold=cutoff:e-value:1000 MatchReward=integer:1 MismatchPenalty=integer:-3 WordSize=integer:7 DustFiltering=boolean:False SegFiltering=boolean:False RepeatFiltering=boolean:False MaskAtHash=boolean:True PercentIdentity=real:90 UngappedMode=boolean:False HitlistSize=integer:500"),
("opt_blastn_g8", &["-task", "blastn", "-word_size", "7", "-dust", "yes"], "EvalueThreshold=cutoff:e-value:10 WordSize=integer:7 MaskAtHash=boolean:True DustFiltering=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
("opt_blastn_g9", &["-task", "megablast", "-word_size", "28", "-evalue", "10", "-strand", "both", "-dust", "yes"], "EvalueThreshold=cutoff:e-value:10 WordSize=integer:28 MaskAtHash=boolean:True DustFiltering=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
("optdb_blastn_g4", &["-max_target_seqs", "1", "-dust", "20 64 1", "-query_loc", "10-300", "-dbsize", "1000000"], "EvalueThreshold=cutoff:e-value:10 DbLength=big-integer:1000000 MaskAtHash=boolean:True DustFilteringLevel=integer:20 DustFilteringWindow=integer:64 DustFilteringLinker=integer:1 UngappedMode=boolean:False HitlistSize=integer:1"),
("t_n_cull0_fmt11", &["-culling_limit", "0"], "EvalueThreshold=cutoff:e-value:10 MaskAtHash=boolean:True UngappedMode=boolean:False Culling=integer:0 HitlistSize=integer:500"),
("t_n_dmb_opt_fmt11", &["-task", "dc-megablast", "-template_type", "optimal", "-template_length", "21"], "EvalueThreshold=cutoff:e-value:10 MBTemplateType=integer:1 MBTemplateLength=integer:21 WordSize=integer:11 WindowSize=integer:40 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
("t_n_naln_fmt11", &["-num_alignments", "3"], "EvalueThreshold=cutoff:e-value:10 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:3"),
("t_n_ndesc_fmt11", &["-num_descriptions", "3"], "EvalueThreshold=cutoff:e-value:10 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
("t_n_pid0_fmt11", &["-perc_identity", "0"], "EvalueThreshold=cutoff:e-value:10 PercentIdentity=real:0 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
("t_n_strandplus_lc_fmt11", &["-lcase_masking", "-strand", "plus"], "EvalueThreshold=cutoff:e-value:10 MaskAtHash=boolean:True UngappedMode=boolean:False HitlistSize=integer:500"),
];

fn posix(value: f64) -> String {
    let mut digits = Vec::new();
    double_to_string_posix(value, 15, &mut digits);
    String::from_utf8(digits).unwrap()
}

fn render(params: &[crate::report::archive::options::Param]) -> String {
    params
        .iter()
        .map(|param| {
            let value = match &param.value {
                ParamValue::Evalue(value) => format!("cutoff:e-value:{}", posix(*value)),
                ParamValue::Integer(value) => format!("integer:{value}"),
                ParamValue::BigInteger(value) => format!("big-integer:{value}"),
                ParamValue::Boolean(true) => "boolean:True".to_string(),
                ParamValue::Boolean(false) => "boolean:False".to_string(),
                ParamValue::Real(value) => format!("real:{}", posix(*value)),
                ParamValue::Str(value) => format!("string:{}", String::from_utf8_lossy(value)),
                ParamValue::IntegerList(values) => format!("integer-list:{values:?}"),
                ParamValue::StrandType(value) => format!("strand-type:{value}"),
                ParamValue::BigIntegerList(values) => format!("big-integer-list:{values:?}"),
            };
            format!("{}={value}", param.name())
        })
        .collect::<Vec<_>>()
        .join(" ")
}

fn parse(extra: &[&str]) -> Option<BlastnArgs> {
    let mut argv = vec!["losat", "blastn", "-query", "q.fa", "-subject", "s.fa"];
    argv.extend_from_slice(extra);
    argv.extend_from_slice(&["-outfmt", "11"]);
    let cli: Cli = try_parse_from(argv).ok()?;
    match cli.command {
        Commands::Blastn(args) => Some(args),
        _ => None,
    }
}

#[test]
fn the_option_lists_equal_those_of_ncbis_probes() {
    let mut compared = 0;
    for &(name, extra, expected) in CASES {
        let args = parse(extra).unwrap_or_else(|| panic!("{name} {extra:?} does not parse"));
        let dust = args.dust_filtering.clone();
        let inputs = option_inputs(&args, dust.as_deref());
        assert_eq!(
            render(&algorithm_options(&inputs)),
            expected,
            "{name} {extra:?}"
        );
        compared += 1;
    }
    assert!(compared >= 27, "{compared}");
}

fn dust(ranges: &[(usize, usize)]) -> Vec<MaskedInterval> {
    ranges
        .iter()
        .map(|&(start, end)| MaskedInterval::new(start, end))
        .collect()
}

#[test]
fn lcase_mask_is_the_query_vector_mask() {
    use crate::blastinput::fasta_reader::RecordSource;
    // Lower case at 0..20 of the record, the range starts at 29: the lower case outside
    // the range is kept, in record coordinates, once per strand.
    let mut whole = vec![b'a'; 20];
    whole.extend(std::iter::repeat_n(b'C', 280));
    let mut record = FastaRecord::new("Query_1", b"q", &whole[29..]);
    let mut source = RecordSource {
        defline: b">q".to_vec(),
        ..RecordSource::default()
    };
    source.set_uncut(whole);
    record.source = Some(Box::new(source));
    assert_eq!(
        lcase_mask_intervals(&record, &[], 29, true, false, true, false),
        vec![(0, 19), (0, 19)]
    );
    // Without -lcase_masking there is no user mask.
    assert!(lcase_mask_intervals(&record, &[], 29, false, false, true, false).is_empty());
    // DUST intervals of the range are mapped by the range's start, merged with the lower
    // case when they overlap or abut, and sorted.
    assert_eq!(
        lcase_mask_intervals(
            &record,
            &dust(&[(0, 5), (30, 40)]),
            20,
            true,
            false,
            true,
            false
        ),
        vec![(0, 24), (0, 24), (50, 59), (50, 59)]
    );
    // A DUST-only mask: ascending once on a single strand, descending with -strand minus,
    // twice with both strands.
    let plain = FastaRecord::new("Query_2", b"q", &[b'A'; 100]);
    let intervals = dust(&[(5, 10), (20, 30)]);
    assert_eq!(
        lcase_mask_intervals(&plain, &intervals, 0, false, false, false, false),
        vec![(5, 9), (20, 29)]
    );
    assert_eq!(
        lcase_mask_intervals(&plain, &intervals, 0, false, false, false, true),
        vec![(20, 29), (5, 9)]
    );
    assert_eq!(
        lcase_mask_intervals(&plain, &intervals, 0, false, false, true, false),
        vec![(5, 9), (5, 9), (20, 29), (20, 29)]
    );
    // A query with lower case is ascending even with -strand minus.
    let mut lower = vec![b'A'; 100];
    lower[50] = b'c';
    let lower = FastaRecord::new("Query_3", b"q", &lower);
    assert_eq!(
        lcase_mask_intervals(&lower, &intervals, 0, true, false, false, true),
        vec![(5, 9), (5, 9), (20, 29), (20, 29), (50, 50), (50, 50)]
    );
    // WindowMasker's masks replace the others: each interval twice (the plus and minus
    // frames), in the masker's order, with every strand option (NCBI 2.17.0's archives of
    // `-window_masker_db`, line NP M2).
    for (both, minus) in [(true, false), (false, false), (false, true)] {
        assert_eq!(
            lcase_mask_intervals(&lower, &intervals, 3, true, true, both, minus),
            vec![(8, 12), (8, 12), (23, 32), (23, 32)]
        );
    }
}

#[test]
fn the_service_follows_the_task() {
    for (task, service) in [
        ("megablast", "megablast"),
        ("dc-megablast", "megablast"),
        ("blastn", "plain"),
        ("blastn-short", "plain"),
    ] {
        assert_eq!(options::service(Program::Blastn, task), service);
    }
}

#[test]
fn error_lines_are_ncbis_error_texts_only() {
    let native = |message: &str| {
        anyhow::Error::from(crate::cli::NativeError {
            exit: 1,
            message: message.to_string().into(),
        })
    };
    let lines = error_lines(
        &native("LOSAT query/options error: bad  option\nPlease refer to the LOSAT user manual.\n"),
        false,
    )
    .unwrap();
    assert_eq!(
        lines,
        vec![
            (ERROR, b"LOSAT query/options error: bad option".to_vec()),
            (ERROR, b"Please refer to the LOSAT user manual.".to_vec()),
        ]
    );
    assert!(error_lines(&native("Command line argument error: x\n"), false).is_none());
    let subject = error_lines(
        &native(
            "Command line argument error: Argument \"subject\". File is not accessible:  `a.fa'\n",
        ),
        true,
    )
    .unwrap();
    assert_eq!(
        subject,
        vec![(
            ERROR,
            b"Command line argument error: Argument \"subject\". File is not accessible: `a.fa'"
                .to_vec()
        )]
    );
    assert!(error_lines(&anyhow::anyhow!("unsupported by LOSAT"), false).is_none());
    // `CATCH_ALL`'s report of a `std::exception` (exit status 255, blast_app_util.hpp:260-263):
    // one error message (line RG D3-1, `Error: vector::reserve` of the `-in_pssm` reader), NCBI's
    // text in LOSAT's words (`crate::wording::losat_text`).
    let std_exception =
        anyhow::Error::from(crate::cli::NativeError::std_exception("vector::reserve"));
    assert_eq!(
        error_lines(&std_exception, false).unwrap(),
        vec![(
            ERROR,
            crate::wording::losat_text("Error: vector::reserve")
                .as_bytes()
                .to_vec()
        )]
    );
    // A text with `Error: ` and another exit status is not one of `CATCH_ALL`'s reports.
    assert!(error_lines(&native("Error: something\n"), false).is_none());
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:167-229
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:256-259
// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:327-332
// Line RL4 item mbidx-later-volume-unopenable: the error archive follows every report of
// `CATCH_ALL` whose prefix LOSAT rewords (`wording::ERROR_PREFIXES`), a MegaBLAST index's
// (`ncbi/old_v2_version_archive.out` of tests/blastn_mb_index) among them, and a failed
// allocation's (row `db.ber.tbn.len88_huge.11` of tests/db_search_manifest).
#[test]
fn every_reworded_error_prefix_has_an_error_archive() {
    let lines = |error: crate::cli::NativeError| error_lines(&error.into(), false);
    for (_, prefix) in crate::wording::ERROR_PREFIXES {
        let error = crate::cli::NativeError {
            exit: 2,
            message: format!("{prefix} a text\n").into(),
        };
        assert_eq!(
            lines(error),
            Some(vec![(ERROR, format!("{prefix} a text").into_bytes())])
        );
    }
    let index = crate::ncbi_exception::NcbiException::new(
        crate::ncbi_exception::ThrowSite {
            file: "src/algo/blast/api/blast_dbindex.cpp",
            line: 1054,
            kind: "CIndexedDbException::eIndexInitError",
            function: Some("BLAST::ncbi::blast::CIndexedDb_Old::PreSearch"),
        },
        b"CIndexedDb: could not load index/i/oidx.01.idx: wrong index version".to_vec(),
    );
    assert_eq!(
        lines(crate::cli::NativeError::exception(&index)),
        Some(vec![(
            ERROR,
            b"LOSAT indexed database error: Database index: could not load index/i/oidx.01.idx: \
              wrong index version"
                .to_vec()
        )])
    );
    assert_eq!(
        lines(crate::cli::NativeError::out_of_memory()),
        Some(vec![(ERROR, b"BLAST ran out of memory".to_vec())])
    );
}

// No NCBI counterpart: EXPERIMENT (LOSAT_X_ARCHDUST). The BLAST archive reads a query's masks as
// the search made them (`coordination::query_masks`: DUST's, joined with `-lcase_masking`'s lower
// case and `-filtering_db`'s repeat hits) in place of its DUST masks made again. The tests below
// prove that both give the same `LCaseMask` (`lcase_mask_intervals`, `repeat_mask_intervals`) for
// a query whose searched letters are its own record's at its offset, and show the queries where
// they do not.

/// Fixed pseudo-random numbers (xorshift) for the letters, lower case and hits below.
struct Random(u64);

impl Random {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn below(&mut self, bound: usize) -> usize {
        (self.next() % bound as u64) as usize
    }

    fn letters(&mut self, length: usize) -> Vec<u8> {
        (0..length).map(|_| b"ACGT"[self.below(4)]).collect()
    }
}

fn lower_case(mut letters: Vec<u8>, ranges: &[Range<usize>]) -> Vec<u8> {
    for range in ranges {
        letters[range.clone()].make_ascii_lowercase();
    }
    letters
}

/// A query record of the `whole` letters with its source kept, as the reader keeps it for the
/// archive, cut to `range` (`-query_loc`) where that is not the whole record.
fn source_record(index: usize, whole: &[u8], range: Range<usize>) -> FastaRecord {
    let mut record = FastaRecord::new(format!("Query_{}", index + 1), b"q", whole);
    record.source = Some(Box::new(crate::blastinput::fasta_reader::RecordSource {
        defline: b">q".to_vec(),
        ..Default::default()
    }));
    if range == (0..whole.len()) {
        record
    } else {
        record.cut(range.start, range.end)
    }
}

/// The archive's `LCaseMask` intervals of a query (`for_each_batch`) with `dust` as its DUST
/// masks and `hits` as its repeat hits.
fn archive_mask(
    record: &FastaRecord,
    dust: &[MaskedInterval],
    offset: usize,
    args: &BlastnArgs,
    hits: &[(usize, usize)],
) -> Vec<(i32, i32)> {
    if hits.is_empty() {
        lcase_mask_intervals(
            record,
            dust,
            offset,
            args.lcase_masking,
            false,
            args.strand == "both",
            crate::algorithm::blastn::args::QueryStrand::from_option(&args.strand)
                == crate::algorithm::blastn::args::QueryStrand::Minus,
        )
    } else {
        repeat_mask_intervals(record, dust, offset, args.lcase_masking, hits)
    }
}

/// The letters of `masks` (in the searched letters).
fn masked(masks: &[MaskedInterval]) -> std::collections::BTreeSet<usize> {
    masks.iter().flat_map(|mask| mask.start..mask.end).collect()
}

/// `parse` with `-dust` resolved (as the run does) and, with `-filtering_db`, its repeat search.
fn search_args(extra: &[&str]) -> BlastnArgs {
    let mut args = parse(extra).expect("valid arguments");
    args.resolve_dust().unwrap();
    args.resolve_repeat_filter(
        &crate::blastinput::ncbi_environment::ApplicationSettings::default(),
    );
    args
}

// Proof (b): with `-lcase_masking`, a query's search masks are its DUST masks merged with the
// lower case of its searched letters (`query_masks`), which lies inside its record's lower case
// at its offset (`FastaRecord::archive_lowercase_runs`). The archive writes the union of the
// record's lower case and the DUST masks, merged, so the search masks give the same intervals.
// The queries: a DUST run (CA) with lower case inside it, over its start, over its end, ending
// where it starts, starting where it ends, one letter apart, far apart, around it and on both
// sides; two DUST runs with lower case between them; all lower case; none; each whole and cut to
// a `-query_loc` interval with lower case outside it; on each strand, with other DUST parameters
// and `-dust no`.
#[test]
fn the_search_masks_give_the_archive_masks_with_the_lower_case() {
    let mut random = Random(0x9e37_79b9_7f4a_7c15);
    let base = [random.letters(60), b"CA".repeat(40), random.letters(60)].concat();
    let double = [
        random.letters(40),
        b"CA".repeat(30),
        random.letters(60),
        b"A".repeat(50),
        random.letters(40),
    ]
    .concat();
    let args = search_args(&["-lcase_masking"]);
    let dust = crate::utils::threading::with_search_pool(1, "blastn", |pool| {
        Ok(crate::algorithm::blastn::coordination::apply_dust_masking(
            &args,
            &[base.as_slice(), double.as_slice()][..],
            pool,
        ))
    })
    .unwrap();
    let (start, end) = (dust[0][0].start, dust[0][0].end);
    assert!(start >= 20 && end + 20 <= base.len(), "{:?}", dust[0]);
    // Between the two runs (or, where DUST joined them, after the one interval).
    let between = match &dust[1][..] {
        [first, second, ..] => first.end..second.start,
        [only] => only.end + 4..only.end + 14,
        [] => panic!("no DUST masks"),
    };
    let classes: Vec<Vec<Range<usize>>> = vec![
        vec![start + 5..end - 5],
        vec![start - 6..start + 4],
        vec![end - 4..end + 6],
        vec![start - 8..start],
        vec![end..end + 8],
        vec![start - 9..start - 1],
        vec![end + 1..end + 9],
        vec![2..12],
        vec![start - 3..end + 3],
        vec![start - 8..start - 2, end + 2..end + 9],
        vec![0..base.len()],
        vec![],
    ];
    let mut wholes: Vec<Vec<u8>> = classes
        .iter()
        .map(|ranges| lower_case(base.clone(), ranges))
        .collect();
    wholes.push(lower_case(double.clone(), std::slice::from_ref(&between)));
    wholes.push(lower_case(
        double.clone(),
        &[between.start - 3..between.end + 3],
    ));
    // The `-query_loc` cut: from 11 letters in (lower case 0..12 of each whole reaches it) to
    // 20 letters before the end.
    let mut records: Vec<FastaRecord> = Vec::new();
    for (index, whole) in wholes.iter().enumerate() {
        let mut whole = whole.clone();
        let index = 2 * index;
        records.push(source_record(index, &whole, 0..whole.len()));
        whole[..12].make_ascii_lowercase();
        let to = whole.len() - 20;
        records.push(source_record(index + 1, &whole, 11..to));
    }
    let offsets: Vec<usize> = (0..records.len())
        .map(|index| if index % 2 == 0 { 0 } else { 11 })
        .collect();
    let letters: Vec<&[u8]> = records.iter().map(FastaRecord::seq).collect();
    for extra in [
        &["-lcase_masking"][..],
        &["-lcase_masking", "-strand", "minus"][..],
        &["-lcase_masking", "-strand", "plus"][..],
        &["-lcase_masking", "-dust", "10 32 1"][..],
        &["-lcase_masking", "-dust", "no"][..],
    ] {
        let args = search_args(extra);
        crate::utils::threading::with_search_pool(1, "blastn", |pool| {
            let made = crate::algorithm::blastn::coordination::query_masks(
                &args,
                &letters[..],
                &mut [],
                pool,
            )
            .map_err(|error| anyhow::anyhow!("{error:?}"))?;
            let (masks, hits) = (made.masks, made.repeat_hits);
            let dust = crate::algorithm::blastn::coordination::apply_dust_masking(
                &args,
                &letters[..],
                pool,
            );
            assert!(hits.is_empty());
            let mut joined = 0;
            for (index, record) in records.iter().enumerate() {
                let offset = offsets[index];
                assert_eq!(
                    archive_mask(record, &masks[index], offset, &args, &[]),
                    archive_mask(record, &dust[index], offset, &args, &[]),
                    "{extra:?} query {index}"
                );
                joined += usize::from(masks[index] != dust[index]);
            }
            // The lower case changed the masks of every query with lower case but the one with
            // it inside the DUST run (whole and cut).
            let expected = if extra.contains(&"no") {
                records.len() - 1
            } else {
                records.len() - 3
            };
            assert!(
                joined >= expected,
                "{extra:?}: {joined} of {}",
                records.len()
            );
            Ok(())
        })
        .unwrap();
    }
}

// Proof (c): with `-filtering_db`, a query's search masks are its masks of proof (b) joined with
// its repeat hits (`repeat_filter::join`: `combine` with the masks next to its `-query_loc`
// interval, which are lower case of its record, then cut to the interval). `combine` joins the
// intervals that lie less than `REPEAT_MASK_LINK_VALUE` letters apart, which is a closure (more
// letters masked join no fewer; joined twice is joined once), so joining the record's lower
// case, the hits and masks that lie between the DUST masks and their joined masks gives the
// same intervals as joining the lower case, the hits and the DUST masks. The queries: the
// repeat of `-filtering_db`'s `rep` with lower case and a DUST run less than 5 letters before
// and after it, and cut to `-query_loc` intervals with lower case less than 5 letters outside
// them, and cut 1 letter before or after the repeat with lower case right outside; with and
// without `-lcase_masking`, on each strand (with `-strand minus` the repeat search finds no hit
// in these queries).
#[test]
fn the_search_masks_give_the_archive_masks_with_the_repeat_hits() {
    let fixtures = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/blastdbcheck/nonasc_xprog");
    let fdb_query = std::fs::read(fixtures.join("fdb_q.fna")).expect("read fdb_q.fna");
    let in_repeat: Vec<u8> = fdb_query
        .split(|&byte| byte == b'\n')
        .skip(1)
        .flatten()
        .copied()
        .take(150)
        .collect();
    assert_eq!(in_repeat.len(), 150);
    let repeats = fixtures.join("fdb/rep");
    let repeats = repeats.to_str().expect("UTF-8 path");
    let mut random = Random(0x2545_f491_4f6c_dd1d);
    let plain = [random.letters(30), in_repeat.clone(), random.letters(40)].concat();
    let dusted = [
        random.letters(20),
        in_repeat.clone(),
        random.letters(3),
        b"CA".repeat(40),
        random.letters(30),
    ]
    .concat();
    let wholes: Vec<(Vec<u8>, Range<usize>)> = vec![
        (plain.clone(), 0..plain.len()),
        (lower_case(plain.clone(), &[26..28]), 0..plain.len()),
        (lower_case(plain.clone(), &[182..186]), 0..plain.len()),
        (
            lower_case(plain.clone(), &[20..28, 182..200]),
            0..plain.len(),
        ),
        (dusted.clone(), 0..dusted.len()),
        (
            lower_case(dusted.clone(), &[0..10, 160..175]),
            0..dusted.len(),
        ),
        (lower_case(plain.clone(), &[25..29]), 30..plain.len()),
        (lower_case(plain.clone(), &[176..181]), 0..176),
        (lower_case(plain.clone(), &[27..28, 190..192]), 30..186),
        (lower_case(dusted.clone(), &[15..19]), 20..dusted.len() - 10),
        (lower_case(random.letters(120), &[10..30]), 5..110),
        // Cut 1 letter before the repeat's start or after its end (`plain`: 30..=179; `dusted`:
        // 20..=169), with lower case right outside: the gap that the join bridges lies partly
        // inside the interval, so the masks outside change the join.
        (lower_case(plain.clone(), &[25..29]), 29..plain.len()),
        (lower_case(plain.clone(), &[181..185]), 0..181),
        (lower_case(dusted.clone(), &[15..18]), 19..dusted.len() - 10),
    ];
    let records: Vec<FastaRecord> = wholes
        .iter()
        .enumerate()
        .map(|(index, (whole, range))| source_record(index, whole, range.clone()))
        .collect();
    let letters: Vec<&[u8]> = records.iter().map(FastaRecord::seq).collect();
    for extra in [
        &["-lcase_masking"][..],
        &[][..],
        &["-lcase_masking", "-strand", "minus"][..],
        &["-lcase_masking", "-strand", "plus"][..],
    ] {
        let mut words = vec!["-filtering_db", repeats];
        words.extend_from_slice(extra);
        let args = search_args(&words);
        // The masks before the repeat hits: those of the same options without `-filtering_db`.
        let before = search_args(extra);
        // The masks next to each interval, as the batch loop makes them with `-lcase_masking`
        // (`repeat_batch_masks`).
        let outside = |index: usize| {
            let (whole, range) = &wholes[index];
            crate::algorithm::blastn::repeat_filter::MasksOutside::lower_case(
                whole,
                range.start,
                range.len(),
            )
        };
        crate::utils::threading::with_search_pool(1, "blastn", |pool| {
            let mut outsides: Vec<_> = if args.lcase_masking {
                (0..records.len()).map(outside).collect()
            } else {
                Vec::new()
            };
            let made = crate::algorithm::blastn::coordination::query_masks(
                &args,
                &letters[..],
                &mut outsides,
                pool,
            )
            .map_err(|error| anyhow::anyhow!("{error:?}"))?;
            let (masks, hits) = (made.masks, made.repeat_hits);
            let joined = crate::algorithm::blastn::coordination::query_masks(
                &before,
                &letters[..],
                &mut [],
                pool,
            )
            .map_err(|error| anyhow::anyhow!("{error:?}"))?
            .masks;
            let dust = crate::algorithm::blastn::coordination::apply_dust_masking(
                &args,
                &letters[..],
                pool,
            );
            let (mut hit, mut linked, mut reached) = (0, 0, 0);
            for (index, record) in records.iter().enumerate() {
                let offset = wholes[index].1.start;
                assert_eq!(
                    archive_mask(record, &masks[index], offset, &args, &hits[index]),
                    archive_mask(record, &dust[index], offset, &args, &hits[index]),
                    "{extra:?} query {index}"
                );
                if hits[index].is_empty() {
                    assert_eq!(masks[index], joined[index], "{extra:?} query {index}");
                    continue;
                }
                hit += 1;
                // The search's masks are the join of `the_search_masks_give_the_archive_masks_at_random`.
                let length = letters[index].len();
                let mut next = args.lcase_masking.then(|| outside(index));
                let join = crate::algorithm::blastn::repeat_filter::join(
                    &hits[index],
                    &joined[index],
                    length,
                    next.as_mut(),
                );
                assert_eq!(masks[index], join, "{extra:?} query {index}");
                // Letters that the join masked beyond the masks before it and the hits.
                let mut parts = masked(&joined[index]);
                parts.extend(hits[index].iter().flat_map(|&(from, to)| from..=to));
                linked += usize::from(!masked(&masks[index]).is_subset(&parts));
                // The masks outside the interval changed the join.
                if next.is_some() {
                    let without = crate::algorithm::blastn::repeat_filter::join(
                        &hits[index],
                        &joined[index],
                        length,
                        None,
                    );
                    reached += usize::from(join != without);
                }
            }
            // With `-strand minus` the repeat search reads the minus strand, where these queries
            // hold no repeat: no hits, so the search's masks are those before (asserted above).
            if extra.contains(&"minus") {
                return Ok(());
            }
            assert!(hit >= 9, "{extra:?}: {hit} queries with hits");
            assert!(linked >= 3, "{extra:?}: {linked} joins beyond the parts");
            if args.lcase_masking {
                assert!(
                    reached >= 2,
                    "{extra:?}: {reached} joins of the masks outside; hits {hits:?}"
                );
            }
            Ok(())
        })
        .unwrap();
    }
}

// Proofs (b) and (c) over random queries: records of 1 to 160 letters with DUST runs and lower
// case at random places, whole or cut to a random interval, with 0 to 3 random repeat hits each
// joined to the search's masks as `RepeatFilter::add_masks` joins them (`repeat_filter::join`
// with the masks outside the interval), with and without `-lcase_masking`, on each strand.
#[test]
fn the_search_masks_give_the_archive_masks_at_random() {
    let mut random = Random(0x0123_4567_89ab_cdef);
    let units: [&[u8]; 4] = [b"CA", b"A", b"T", b"GAT"];
    let mut wholes: Vec<(Vec<u8>, Range<usize>)> = Vec::new();
    for _ in 0..3000 {
        let length = 1 + random.below(160);
        let mut whole = random.letters(length);
        for _ in 0..random.below(3) {
            let unit = units[random.below(units.len())];
            let run: Vec<u8> = unit
                .iter()
                .copied()
                .cycle()
                .take(10 + random.below(50))
                .collect();
            let at = random.below(length);
            let end = (at + run.len()).min(length);
            whole[at..end].copy_from_slice(&run[..end - at]);
        }
        for _ in 0..random.below(5) {
            let at = random.below(length);
            let end = (at + 1 + random.below(15)).min(length);
            whole[at..end].make_ascii_lowercase();
        }
        let range = if random.below(2) == 0 {
            0..length
        } else {
            let from = random.below(length);
            from..from + 1 + random.below(length - from)
        };
        wholes.push((whole, range));
    }
    let records: Vec<FastaRecord> = wholes
        .iter()
        .enumerate()
        .map(|(index, (whole, range))| source_record(index, whole, range.clone()))
        .collect();
    let letters: Vec<&[u8]> = records.iter().map(FastaRecord::seq).collect();
    let hits: Vec<Vec<(usize, usize)>> = letters
        .iter()
        .map(|letters| {
            (0..random.below(4))
                .map(|_| {
                    let from = random.below(letters.len());
                    (from, from + random.below(letters.len() - from))
                })
                .collect()
        })
        .collect();
    let (mut joined, mut linked, mut reached) = (0, 0, 0);
    for extra in [
        &["-lcase_masking"][..],
        &["-lcase_masking", "-strand", "minus"][..],
        &["-lcase_masking", "-strand", "plus"][..],
        &[][..],
        &["-strand", "minus"][..],
    ] {
        let args = search_args(extra);
        crate::utils::threading::with_search_pool(1, "blastn", |pool| {
            let masks = crate::algorithm::blastn::coordination::query_masks(
                &args,
                &letters[..],
                &mut [],
                pool,
            )
            .map_err(|error| anyhow::anyhow!("{error:?}"))?
            .masks;
            let dust = crate::algorithm::blastn::coordination::apply_dust_masking(
                &args,
                &letters[..],
                pool,
            );
            for (index, record) in records.iter().enumerate() {
                let (whole, range) = &wholes[index];
                let length = letters[index].len();
                let hits = &hits[index];
                // `add_masks`'s join of a query with hits.
                let search = if hits.is_empty() {
                    masks[index].clone()
                } else {
                    let mut outside = args.lcase_masking.then(|| {
                        crate::algorithm::blastn::repeat_filter::MasksOutside::lower_case(
                            whole,
                            range.start,
                            length,
                        )
                    });
                    let search = crate::algorithm::blastn::repeat_filter::join(
                        hits,
                        &masks[index],
                        length,
                        outside.as_mut(),
                    );
                    if outside.is_some() {
                        let without = crate::algorithm::blastn::repeat_filter::join(
                            hits,
                            &masks[index],
                            length,
                            None,
                        );
                        reached += usize::from(search != without);
                    }
                    let mut parts = masked(&masks[index]);
                    parts.extend(hits.iter().flat_map(|&(from, to)| from..=to));
                    linked += usize::from(!masked(&search).is_subset(&parts));
                    search
                };
                joined += usize::from(search != dust[index]);
                assert_eq!(
                    archive_mask(record, &search, range.start, &args, hits),
                    archive_mask(record, &dust[index], range.start, &args, hits),
                    "{extra:?} query {index}: {:?} {range:?} hits {hits:?}",
                    String::from_utf8_lossy(whole)
                );
            }
            Ok(())
        })
        .unwrap();
    }
    assert!(
        joined > 1000 && linked > 300 && reached > 10,
        "{joined} {linked} {reached}"
    );
}

// The queries where the search's masks are not the archive's: a query whose letters are an earlier
// record's (`RecordSource::own_runs`, `-parse_deflines` with a repeated id), whose search reads
// the earlier record's lower case while the archive writes the query's own; and a query cut to a
// `-query_loc` interval without its source (no whole letters kept), whose archive reads the lower
// case of the cut letters at the record's start (`archive_letters`) while the masks are placed at
// the interval's start. These make their DUST masks again.
#[test]
fn the_search_masks_are_not_the_archives_of_a_repeated_or_bare_cut_query() {
    let mut random = Random(0x6a09_e667_f3bc_c908);
    let earlier = lower_case(random.letters(80), &[10..20]);
    let mut view = FastaRecord::new("Query_2", b"q", &earlier);
    let mut source = crate::blastinput::fasta_reader::RecordSource {
        defline: b">q".to_vec(),
        ..Default::default()
    };
    source.set_repeat_uncut(earlier.clone(), vec![(40, 44)]);
    view.source = Some(Box::new(source));
    let whole = lower_case(random.letters(80), &[30..40]);
    let bare = FastaRecord::new("Query_3", b"q", &whole).cut(20, 70);
    assert!(bare.source.is_none());
    let records = [view, bare];
    let offsets = [0, 20];
    let letters: Vec<&[u8]> = records.iter().map(FastaRecord::seq).collect();
    let args = search_args(&["-lcase_masking"]);
    crate::utils::threading::with_search_pool(1, "blastn", |pool| {
        let masks =
            crate::algorithm::blastn::coordination::query_masks(&args, &letters[..], &mut [], pool)
                .map_err(|error| anyhow::anyhow!("{error:?}"))?
                .masks;
        let dust =
            crate::algorithm::blastn::coordination::apply_dust_masking(&args, &letters[..], pool);
        for (index, record) in records.iter().enumerate() {
            assert_ne!(
                archive_mask(record, &masks[index], offsets[index], &args, &[]),
                archive_mask(record, &dust[index], offsets[index], &args, &[]),
                "query {index}"
            );
        }
        Ok(())
    })
    .unwrap();
}

// No NCBI counterpart: EXPERIMENT (LOSAT_X_ARCHDUST). The reports take a query's search masks for
// the archive where they serve (`search_masks_serve`) and make DUST again only for the other
// queries (`dust_again`), which `DustMasks::of` reads in their place, so every query's `LCaseMask`
// is the one that DUST made again for every query (`=0`) gives. The queries: plain, lower case
// over the DUST run, cut to an interval with its whole letters kept, a repeated-id view whose
// letters are an earlier record's (`RecordSource::own_runs`), and a record cut without a source;
// with and without `-lcase_masking`, on each strand.
#[test]
fn the_archive_reads_the_search_masks_where_they_serve_and_dust_made_again_elsewhere() {
    let mut random = Random(0x2545_f491_4f6c_dd1d);
    let base = [random.letters(60), b"CA".repeat(40), random.letters(60)].concat();
    let lower = lower_case(base.clone(), &[50..75, 130..150]);
    let mut view = FastaRecord::new("Query_4", b"q", &lower);
    let mut source = crate::blastinput::fasta_reader::RecordSource {
        defline: b">q".to_vec(),
        ..Default::default()
    };
    source.set_repeat_uncut(lower.clone(), vec![(0, 9)]);
    view.source = Some(Box::new(source));
    let bare = FastaRecord::new("Query_5", b"q", &lower).cut(40, 180);
    assert!(bare.source.is_none());
    let records = vec![
        source_record(0, &base, 0..base.len()),
        source_record(1, &lower, 0..lower.len()),
        source_record(2, &lower, 40..180),
        view,
        bare,
    ];
    let offsets = [0, 0, 40, 0, 40];
    let placements = crate::blastinput::seq_range::Placements(
        records
            .iter()
            .zip(offsets)
            .map(
                |(record, offset)| crate::blastinput::seq_range::RecordPlacement {
                    offset,
                    length: record.archive_letters().len(),
                },
            )
            .collect(),
    );
    // With `-window_masker_db` the search's masks are WindowMasker's as they are.
    for (index, record) in records.iter().enumerate() {
        assert!(search_masks_serve(record, offsets[index], true, true));
        assert!(search_masks_serve(record, offsets[index], false, false));
    }
    let letters: Vec<&[u8]> = records.iter().map(FastaRecord::seq).collect();
    for lcase in [false, true] {
        for strand in ["both", "plus", "minus"] {
            let mut extra = vec!["-strand", strand];
            if lcase {
                extra.push("-lcase_masking");
            }
            let args = search_args(&extra);
            let serve: Vec<bool> = records
                .iter()
                .zip(offsets)
                .map(|(record, offset)| search_masks_serve(record, offset, lcase, false))
                .collect();
            let expected = if lcase {
                vec![true, true, true, false, false]
            } else {
                vec![true; 5]
            };
            assert_eq!(serve, expected, "{extra:?}");
            for threads in [1, 2] {
                crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
                    let masks = crate::algorithm::blastn::coordination::query_masks(
                        &args,
                        &letters[..],
                        &mut [],
                        pool,
                    )
                    .map_err(|error| anyhow::anyhow!("{error:?}"))?
                    .masks;
                    let dust = crate::algorithm::blastn::coordination::apply_dust_masking(
                        &args,
                        &letters[..],
                        pool,
                    );
                    let again = dust_again(&args, &records, &placements, pool);
                    let indices: Vec<usize> = again.iter().map(|(index, _)| *index).collect();
                    let expected: Vec<usize> = if lcase { vec![3, 4] } else { Vec::new() };
                    assert_eq!(indices, expected, "{extra:?}");
                    for (index, made) in &again {
                        assert_eq!(made, &dust[*index], "{extra:?} query {index}");
                    }
                    let read = DustMasks {
                        masks: &masks,
                        again: &again,
                    };
                    for (index, record) in records.iter().enumerate() {
                        assert_eq!(
                            archive_mask(record, read.of(index), offsets[index], &args, &[]),
                            archive_mask(record, &dust[index], offsets[index], &args, &[]),
                            "{extra:?} query {index}"
                        );
                    }
                    if lcase {
                        // Without `dust_again`, the view and the bare cut would differ.
                        for index in [3, 4] {
                            assert_ne!(
                                archive_mask(
                                    &records[index],
                                    &masks[index],
                                    offsets[index],
                                    &args,
                                    &[]
                                ),
                                archive_mask(
                                    &records[index],
                                    &dust[index],
                                    offsets[index],
                                    &args,
                                    &[]
                                ),
                                "{extra:?} query {index}"
                            );
                        }
                    }
                    Ok(())
                })
                .unwrap();
            }
        }
    }
}
