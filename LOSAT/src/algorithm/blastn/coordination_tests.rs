use super::*;

// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:867-949
fn blastn_args(words: &[&str]) -> BlastnArgs {
    let argv = [
        "losat", "blastn", "-query", "q", "-subject", "s", "-outfmt", "6",
    ];
    let cli: crate::cli::Cli =
        crate::cli::try_parse_from(argv.iter().chain(words)).expect("valid arguments");
    let crate::cli::Commands::Blastn(args) = cli.command else {
        panic!("blastn")
    };
    args
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_handle.cpp:344-380
// NCBI reference (598d8ae6): c++/src/algo/blast/api/disc_nucl_options.cpp:55-84
// DI-6b: a value above 0 replaces the cutoff of the e-value; 0 and below are unset
// (blast_parameters.c:876), in every task.
#[test]
fn min_raw_gapped_score_above_zero_is_kept() {
    for task in ["megablast", "dc-megablast", "blastn", "blastn-short"] {
        let config = configure_task(&blastn_args(&["-task", task]));
        assert_eq!(config.min_raw_gapped_score, None, "{task}");
        for (value, expected) in [
            ("15", Some(15)),
            ("2147483647", Some(i32::MAX)),
            ("0", None),
            ("-5", None),
        ] {
            let config = configure_task(&blastn_args(&[
                "-task",
                task,
                "-min_raw_gapped_score",
                value,
            ]));
            assert_eq!(config.min_raw_gapped_score, expected, "{task} {value}");
        }
    }
}

// DI-6: the given options replace the task's values; the defaults stay the handles'
// (api/blast_nucl_options.cpp:163-193, blast_args.cpp:276-286,487-489,518-522,681-685).
#[test]
fn xdrop_window_and_greedy_options_replace_the_task_values() {
    let config = configure_task(&blastn_args(&[]));
    assert_eq!(
        (
            config.x_drop_gapped,
            config.x_drop_final,
            config.x_drop_ungapped
        ),
        (25.0, 100.0, 0.0)
    );
    assert_eq!(
        (config.window_size, config.scan_range, config.use_dp),
        (0, 0, false)
    );
    let config = configure_task(&blastn_args(&[
        "-xdrop_gap",
        "12.5",
        "-xdrop_gap_final",
        "150",
        "-xdrop_ungap",
        "7",
        "-window_size",
        "40",
        "-off_diagonal_range",
        "2",
        "-no_greedy",
        "-gapopen",
        "5",
        "-gapextend",
        "2",
    ]));
    assert_eq!(
        (
            config.x_drop_gapped,
            config.x_drop_final,
            config.x_drop_ungapped
        ),
        (12.5, 150.0, 7.0)
    );
    assert_eq!(
        (config.window_size, config.scan_range, config.use_dp),
        (40, 2, true)
    );
    let config = configure_task(&blastn_args(&[
        "-task",
        "dc-megablast",
        "-window_size",
        "0",
    ]));
    assert_eq!((config.window_size, config.x_drop_ungapped), (0, 20.0));
    assert_eq!(
        determine_window_size(&blastn_args(&["-task", "dc-megablast"])),
        40
    );
    assert_eq!(determine_window_size(&blastn_args(&["-task", "blastn"])), 0);
}

#[test]
fn rmblastn_is_blastn_with_matrix_only_scoring() {
    // NCBI blast_options_handle.cpp:365-370: rmblastn is the blastn handle with reward 0 and
    // penalty 0; blast_setup.c:359-368: the engine then scores with BLAST_REWARD and
    // BLAST_PENALTY (1/-3) while the options keep 0/0.
    assert_eq!(engine_scoring_pair(0, 0), (true, 1, -3));
    assert_eq!(engine_scoring_pair(2, -3), (false, 2, -3));
    assert_eq!(engine_scoring_pair(0, -2), (false, 0, -2));
    let blastn = configure_task(&blastn_args(&["-task", "blastn"]));
    for words in [
        &["-task", "rmblastn"][..],
        &["-task", "blastn", "-reward", "0", "-penalty", "0"],
    ] {
        let args = blastn_args(words);
        let config = configure_task(&args);
        assert_eq!((config.reward, config.penalty), (0, 0), "{words:?}");
        assert!(config.matrix_only, "{words:?}");
        assert_eq!((config.score_reward, config.score_penalty), (1, -3));
        assert_eq!(
            (
                config.effective_word_size,
                config.gap_open,
                config.gap_extend
            ),
            (11, 5, 2)
        );
        assert!(config.use_dp);
        assert_eq!(
            (
                config.x_drop_ungapped,
                config.x_drop_gapped,
                config.x_drop_final
            ),
            (20.0, 30.0, 100.0)
        );
        assert_eq!(
            (config.min_diag_separation, config.window_size),
            (blastn.min_diag_separation, blastn.window_size)
        );
        assert_eq!(determine_evalue(&args), 10.0);
    }
    assert!(task_dust_by_default("rmblastn"));
    assert!(!task_uses_megablast_chunks("rmblastn"));
    // The other tasks keep the option pair as the engine's.
    assert!(!blastn.matrix_only);
    assert_eq!((blastn.score_reward, blastn.score_penalty), (2, -3));
}

#[test]
fn task_defaults_follow_ncbi_handles() {
    let config = configure_task(&blastn_args(&["-task", "dc-megablast"]));
    assert_eq!(
        (config.effective_word_size, config.reward, config.penalty),
        (11, 2, -3)
    );
    assert_eq!((config.gap_open, config.gap_extend), (5, 2));
    assert!(config.use_dp);
    assert_eq!((config.x_drop_gapped, config.x_drop_final), (30.0, 100.0));
    assert_eq!(config.x_drop_ungapped, 20.0);
    assert_eq!(config.min_diag_separation, 6);
    assert_eq!(config.window_size, 40);
    assert_eq!(
        (config.mb_template_type, config.mb_template_length),
        (DiscWordType::Coding, 18)
    );

    let args = blastn_args(&["-task", "blastn-short"]);
    let config = configure_task(&args);
    assert_eq!(
        (config.effective_word_size, config.reward, config.penalty),
        (7, 1, -3)
    );
    assert_eq!((config.gap_open, config.gap_extend), (5, 2));
    assert!(config.use_dp);
    assert_eq!(config.min_diag_separation, 50);
    assert_eq!((config.window_size, config.mb_template_length), (0, 0));
    assert_eq!(determine_evalue(&args), 1000.0);
    assert!(!task_dust_by_default("blastn-short"));
    assert!(!task_uses_megablast_chunks("blastn-short"));
    assert!(task_uses_megablast_chunks("dc-megablast"));

    // Given options replace the task's values; the template applies to any task.
    let args = blastn_args(&[
        "-task",
        "megablast",
        "-word_size",
        "12",
        "-evalue",
        "5",
        "-template_type",
        "coding_and_optimal",
        "-template_length",
        "21",
    ]);
    let config = configure_task(&args);
    assert_eq!(config.effective_word_size, 12);
    assert!(!config.use_dp);
    assert_eq!(config.window_size, 0);
    assert_eq!(
        (config.mb_template_type, config.mb_template_length),
        (DiscWordType::TwoTemplates, 21)
    );
    assert_eq!(determine_evalue(&args), 5.0);
    for task in ["megablast", "blastn", "dc-megablast"] {
        assert!(task_dust_by_default(task));
        assert_eq!(determine_evalue(&blastn_args(&["-task", task])), 10.0);
    }
}

#[test]
fn test_collect_lowercase_masks() {
    let masks = collect_lowercase_masks(b"AAaaBBbC");
    assert_eq!(
        masks,
        vec![MaskedInterval::new(2, 4), MaskedInterval::new(6, 7)]
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/dust_filter.cpp:121-127
#[test]
fn test_merge_mask_intervals() {
    let merged = merge_mask_intervals(vec![
        MaskedInterval::new(0, 2),
        MaskedInterval::new(2, 5),
        MaskedInterval::new(6, 7),
    ]);
    assert_eq!(
        merged,
        vec![MaskedInterval::new(0, 5), MaskedInterval::new(6, 7)]
    );
}

// No NCBI counterpart: the name of LOSAT's debug and trace lines (`subject_trace_id`).
#[test]
fn subject_trace_id_is_the_title_up_to_its_first_space() {
    assert_eq!(
        subject_trace_id(b"NR_181915.1 Pseudomonas abyssi"),
        "NR_181915.1"
    );
    assert_eq!(subject_trace_id(b"no_space"), "no_space");
    assert_eq!(subject_trace_id(b""), "unknown");
    assert_eq!(subject_trace_id(b" leading space"), "unknown");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/dust_filter.cpp:171-180,91-117
// NCBI reference (598d8ae6): c++/include/algo/dustmask/symdust.hpp:76-84
// A query with ambiguity codes (letters other than C, G, T read as A, N at random) has
// other DUST intervals on its reverse complement; `-strand minus` dusts the reverse
// complement and maps the intervals back. The query is the first line of
// O2a `results/dust_asym/asym_s12_2.txt`; the intervals are the ones that file lists for the
// plus strand and for the mapped reverse complement (inclusive there, [start, end) here).
// The NCBI binary's Query rows agree with the mapped reverse complement
// (`results/ncbi_dustasym`).
#[test]
fn dust_of_the_minus_strand_is_that_of_the_reverse_complement() {
    const QUERY: &str = "AGACCAANCCACCMCCCCCCCKNCCCYCCCCCCCCCCCNCCCCCCAMCCCCKCCCCCCCGMCCCCCTACCKCCNMKCYCCCNCCCCNGAAGAGAAGAGAAGAGAAGAGAAGAGAAGAGAAGAGAAGAGAAGAGAAGWGAAGAGAAGAGAAGAGATAAACTTGGTGCGCAACCGGGKCGGGASGGGYCGGGACAGMAWGGG";
    let fasta = format!(">dq\n{QUERY}\n");
    let records = crate::blastinput::fasta_reader::read_all(
        &mut crate::blastinput::fasta_reader::FastaInputSource::from_bytes(
            fasta.as_bytes(),
            crate::blastinput::fasta_reader::ReaderConfig::query("BLASTN", false, false),
        ),
        &mut |_| Ok(()),
    )
    .unwrap();
    let masks = |strand: &str| {
        let args = blastn_args(&["-strand", strand]);
        crate::utils::threading::with_search_pool(1, "blastn", |pool| {
            Ok(apply_dust_masking(&args, &records[..], pool))
        })
        .unwrap()
        .remove(0)
        .into_iter()
        .map(|mask| (mask.start, mask.end))
        .collect::<Vec<_>>()
    };
    let plus = masks("plus");
    assert_eq!(plus, [(2, 154)]);
    assert_eq!(masks("both"), plus);
    assert_eq!(masks("minus"), [(14, 86), (87, 154)]);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_multiseq.cpp:175-181 (cited at
// `subject_metadata_from_records`)
// The total of a subject set is NCBI's `Int8` sum: two records of 3,000,000,000 letters each
// (each length below 2^32, as on wasm32) give 6,000,000,000, which a 32-bit `usize` sum would
// overflow.
#[test]
fn subject_set_total_is_ncbis_int8_sum() {
    let records = [
        FastaRecord::new("Subject_1", b"", b"A"),
        FastaRecord::new("Subject_2", b"", b"C"),
    ];
    let metadata = subject_metadata_from_records(&records, |_| 3_000_000_000);
    assert_eq!(metadata.db_len_total, 6_000_000_000);
    assert!(metadata.db_len_total > i64::from(u32::MAX));
    assert_eq!(metadata.db_num_seqs, 2);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:479-497
// An imported search strategy carries any `Int4` `WindowSize`: the window stays signed from the
// import to the word finder.
#[test]
fn window_size_below_zero_is_kept_signed() {
    for task in ["megablast", "dc-megablast", "blastn", "blastn-short"] {
        for window in [-1, -40, i32::MIN, i32::MAX] {
            let mut args = blastn_args(&["-task", task]);
            args.window_size = Some(window);
            assert_eq!(determine_window_size(&args), window, "{task} {window}");
            assert_eq!(configure_task(&args).window_size, window, "{task} {window}");
        }
    }
}

// No NCBI counterpart: EXPERIMENT (LOSAT_X_ARCHDUST) keeps for the BLAST archive the DUST masks
// that the search made (`query_masks`'s `dust_apart`, `DustApart`), where `=0` makes them again
// (`apply_dust_masking`, run.rs `write_reports_untimed`). For every query, the archive's read of
// the kept masks (`archive::DustMasks::of`) is the DUST masks made again, with and without
// `-lcase_masking`, on each strand, with `-dust no` and other DUST parameters, on 1 and 2
// threads; and the search's masks do not depend on `dust_apart`. The queries: random letters,
// low-complexity runs (which DUST masks), lower-case runs inside, across and outside them,
// ambiguity codes, an empty query and a query of one letter.
#[test]
fn the_kept_dust_masks_are_the_dust_masks_made_again() {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut random = |length: usize| -> Vec<u8> {
        (0..length)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state % 4) as usize]
            })
            .collect()
    };
    let repeat = |unit: &[u8], length: usize| -> Vec<u8> {
        unit.iter().copied().cycle().take(length).collect()
    };
    let lower = |mut letters: Vec<u8>, ranges: &[std::ops::Range<usize>]| {
        for range in ranges {
            letters[range.clone()].make_ascii_lowercase();
        }
        letters
    };
    let mut queries: Vec<Vec<u8>> = vec![
        [random(60), repeat(b"CA", 80), random(60)].concat(),
        lower(
            [random(50), repeat(b"A", 70), random(50)].concat(),
            &[60..90],
        ),
        lower(
            [random(40), repeat(b"GAT", 90), random(40)].concat(),
            &[0..20, 120..170],
        ),
        lower(random(200), &[10..40]),
        random(150),
        lower(repeat(b"TTAGGG", 120), &[0..120]),
        [
            random(30),
            b"NNNNRYKM".to_vec(),
            repeat(b"AC", 60),
            random(30),
        ]
        .concat(),
        Vec::new(),
        b"a".to_vec(),
    ];
    for (index, query) in queries.clone().into_iter().enumerate() {
        queries.push(lower(query.clone(), &[0..query.len() / (index + 2)]));
    }
    let letters: Vec<&[u8]> = queries.iter().map(Vec::as_slice).collect();
    for words in [
        &[][..],
        &["-lcase_masking"][..],
        &["-lcase_masking", "-strand", "minus"][..],
        &["-lcase_masking", "-strand", "plus"][..],
        &["-strand", "minus"][..],
        &["-dust", "no", "-lcase_masking"][..],
        &["-dust", "10 32 1", "-lcase_masking"][..],
    ] {
        let mut args = blastn_args(words);
        // The run reads `-dust` where NCBI's filtering handler reads it (`resolve_dust`, run.rs),
        // after the parser; without it `args.dust` keeps its default (20 64 1).
        args.resolve_dust().unwrap();
        let given = words.iter().skip_while(|word| **word != "-dust").nth(1);
        let expected = match given {
            Some(&"no") => None,
            Some(_) => Some((10, 32, 1)),
            None => Some((20, 64, 1)),
        };
        assert_eq!(args.dust.params(), expected, "{words:?}");
        for threads in [1, 2] {
            crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
                let mut apart = DustApart::new();
                let (masks, hits) =
                    query_masks(&args, &letters[..], &mut [], pool, Some(&mut apart))
                        .map_err(|error| anyhow::anyhow!("{error:?}"))?;
                let (search, _) = query_masks(&args, &letters[..], &mut [], pool, None)
                    .map_err(|error| anyhow::anyhow!("{error:?}"))?;
                let dust = apply_dust_masking(&args, &letters[..], pool);
                assert_eq!(masks, search, "{words:?}");
                assert!(hits.is_empty(), "{words:?}");
                assert!(
                    apart.windows(2).all(|pair| pair[0].0 < pair[1].0),
                    "{words:?}"
                );
                for (index, kept) in &apart {
                    assert_ne!(kept, &masks[*index], "{words:?} {index}");
                }
                let kept = crate::algorithm::blastn::archive::DustMasks {
                    masks: &masks,
                    apart: &apart,
                };
                for (index, dust) in dust.iter().enumerate() {
                    assert_eq!(kept.of(index), &dust[..], "{words:?} {threads} {index}");
                }
                // The cases reach both reads: masks that the lower case joined, and DUST masks.
                let dusted = dust.iter().any(|masks| !masks.is_empty());
                assert_eq!(dusted, !words.contains(&"no"), "{words:?}");
                assert_eq!(
                    !apart.is_empty(),
                    words.contains(&"-lcase_masking"),
                    "{words:?}"
                );
                Ok(())
            })
            .unwrap();
        }
    }
}

// No NCBI counterpart: EXPERIMENT (LOSAT_X_ARCHDUST) with `-filtering_db` and `-lcase_masking`,
// the repeat hits of a query (`RepeatFilter::add_masks`) keep its DUST masks after those of the
// later queries whose masks the lower case joined, so `add_masks` sorts `DustApart` again by
// query: the archive's read of the kept masks (`archive::DustMasks::of`) searches it by query.
// The queries of one batch: the repeat of `-filtering_db`'s `rep` (the first 150 letters of
// `fdb_q.fna`, `blastdbcheck_fixtures.rs`) in upper case first, then lower case, the repeat with
// lower case (which the lower case kept), a low-complexity run, and the repeat again last.
#[test]
fn the_kept_dust_masks_stay_sorted_after_the_repeat_hits() {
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
    let mut state = 0x2545_f491_4f6c_dd1d_u64;
    let mut random = |length: usize| -> Vec<u8> {
        (0..length)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state % 4) as usize]
            })
            .collect()
    };
    let lower = |mut letters: Vec<u8>, ranges: &[std::ops::Range<usize>]| {
        for range in ranges {
            letters[range.clone()].make_ascii_lowercase();
        }
        letters
    };
    let queries: Vec<Vec<u8>> = vec![
        [random(30), in_repeat.clone(), random(40)].concat(),
        lower(random(200), &[10..40]),
        lower(
            [random(20), in_repeat.clone(), random(50)].concat(),
            &[0..10, 150..190],
        ),
        [random(50), b"CA".repeat(40), random(50)].concat(),
        lower(
            [random(60), b"A".repeat(70), random(60)].concat(),
            &[50..80],
        ),
        [random(10), in_repeat.clone(), random(10)].concat(),
    ];
    let letters: Vec<&[u8]> = queries.iter().map(Vec::as_slice).collect();
    let repeats = fixtures.join("fdb/rep");
    let repeats = repeats.to_str().expect("UTF-8 path");
    let mut args = blastn_args(&["-filtering_db", repeats, "-lcase_masking"]);
    args.resolve_dust().unwrap();
    args.resolve_repeat_filter(
        &crate::blastinput::ncbi_environment::ApplicationSettings::default(),
    );
    for threads in [1, 2] {
        crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
            let mut apart = DustApart::new();
            let (masks, hits) = query_masks(&args, &letters[..], &mut [], pool, Some(&mut apart))
                .map_err(|error| anyhow::anyhow!("{error:?}"))?;
            let (search, search_hits) = query_masks(&args, &letters[..], &mut [], pool, None)
                .map_err(|error| anyhow::anyhow!("{error:?}"))?;
            assert_eq!(masks, search, "{threads}");
            assert_eq!(hits, search_hits, "{threads}");
            // The repeat hits reach the first query and the queries with the repeat; the lower
            // case kept queries after the first.
            let hit: Vec<usize> = (0..hits.len()).filter(|&i| !hits[i].is_empty()).collect();
            assert_eq!(hit, [0, 2, 5], "{threads}");
            let kept: Vec<usize> = apart.iter().map(|(query, _)| *query).collect();
            assert_eq!(kept, [0, 1, 2, 4, 5], "{threads}");
            let dust = apply_dust_masking(&args, &letters[..], pool);
            let read = crate::algorithm::blastn::archive::DustMasks {
                masks: &masks,
                apart: &apart,
            };
            for (index, dust) in dust.iter().enumerate() {
                assert_eq!(read.of(index), &dust[..], "{threads} {index}");
            }
            Ok(())
        })
        .unwrap();
    }
}
