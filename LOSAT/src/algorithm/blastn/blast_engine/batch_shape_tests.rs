use super::super::{
    batch_setup, compute_lookup_query_stats, configure_task, prepare_sequence_data, query_masks,
    x_query_drop::BatchQueries, x_query_prep_par, BlastnArgs, NuclScoringSpec, SubjectMetadata,
};
use super::{BatchShape, ShapeInputs};
use crate::algorithm::blastn::coordination::LookupShape;
use crate::algorithm::blastn::coordination::LookupTableKind::{Mb, Na, Small};
use crate::algorithm::blastn::scoring::context_blocks;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::utils::threading::SearchPool;

fn args(extra: &[&str]) -> BlastnArgs {
    let mut argv = vec!["losat", "blastn", "-query", "q", "-subject", "s"];
    argv.extend_from_slice(extra);
    crate::cli::try_parse_from(argv).unwrap().blastn()
}

/// The shape of a batch of one query, `letters`, from the values that `search_query_batch` makes
/// for it.
fn shape_of(args: &BlastnArgs, letters: Vec<u8>) -> BatchShape {
    let records = [FastaRecord {
        local_id: "q".into(),
        title: b"q".to_vec(),
        sequence: letters,
        warnings: Vec::new(),
        source: Default::default(),
    }];
    let queries = BatchQueries::Shared(&records);
    let letters = queries.letters();
    let pool = SearchPool::x_serial();
    let (masks, _) =
        query_masks(args, &letters, &mut [], &pool).unwrap_or_else(|_| panic!("masks"));
    let subjects = SubjectMetadata {
        db_len_total: 1_000,
        db_num_seqs: 1,
    };
    let seq_data = prepare_sequence_data(&records[..], masks, subjects);
    let mut block = batch_setup::query_block(args, &letters, &seq_data);
    let mut buffer = Vec::new();
    batch_setup::encode_query_block(args, &letters, &pool, &mut block, &mut buffer);
    let contexts: Vec<&[u8]> = block
        .query_contexts
        .iter()
        .map(|context| {
            let start = context.query_offset as usize + 1;
            &buffer[start..start + context.len]
        })
        .collect();
    let config = configure_task(args);
    let scores = NuclScoringSpec {
        reward: config.score_reward,
        penalty: config.score_penalty,
        gap_open: config.gap_open,
        gap_extend: config.gap_extend,
    };
    let ungapped = x_query_prep_par::ungapped_blocks(&contexts, &scores, &pool);
    let (context_karlin, _) = context_blocks(&ungapped, &scores).expect("a table row");
    BatchShape::of(&ShapeInputs {
        config: &config,
        table_stats: compute_lookup_query_stats(&block.query_contexts, &block.query_context_masks),
        diag_container_query_length: block.diag_container_query_length,
        split: false,
        context_karlin: &context_karlin,
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:45-185
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:166-233
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:455-463
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_options.h:130-146
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:660-661,674-681
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:130-141,181-184
// Each batch's shape follows from its own queries. One query of `L` letters without masks has
// two contexts of `L` letters (offsets 0 and `L + 1`): `2 * (L - 1)` table entries, the last
// offset `2 * L`, and a diagonal container chosen by `2 * L + 1` (an array up to 8000). The
// table: MegaBLAST's word 28 takes a width of 12 from 300,000 entries, 11 from 8,500, else
// NCBI's small table of width 8; BLASTN's word 11 takes the small table of width 8 below
// 12,000 entries and a width of 11 from 180,000. NCBI's small table holds fewer than 32,767
// entries and offsets below 32,768; past either the batch takes the ordinary table (`Na`) of the
// same width. A BLASTN query of 16,384 letters with `-lcase_masking`, lowercase but for its
// first letter and its last 100, has 198 entries and its last unmasked offset at the minus
// strand's last letter, 32,768: the ordinary table; with its first letter lowercase and its
// second not, that offset is 32,767: the small table. Each scan step is the word less the width,
// plus 1. The X-dropoffs are the task's bits (BLASTN 30 and 100, MegaBLAST 25 and 100) times ln 2
// over the gapped lambda of the scores (2/-3 with gaps 5/2: 0.625; 1/-2 with linear gaps: 1.28),
// cut to an integer: BLASTN 33 and 110, MegaBLAST 13 and 54.
#[test]
fn each_batch_has_the_shape_of_its_own_queries() {
    let mut state = 0x2545_F491_4F6C_DD1Du64;
    let mut random = |length: usize| -> Vec<u8> {
        (0..length)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state >> 33) as usize % 4]
            })
            .collect()
    };
    let shape = |kind, width, word: usize, diag_array, x_drops| BatchShape {
        lookup: LookupShape {
            kind,
            width,
            two_stage: true,
            direct: false,
            scan_step: word - width + 1,
        },
        diag_array,
        split: false,
        x_drops,
    };
    let megablast = |width, kind, array| shape(kind, width, 28, array, (13, 54));
    let blastn = |width, kind, array| shape(kind, width, 11, array, (33, 110));
    // (task, query letters, the letters written lowercase, the batch's shape)
    let cases: [(&str, usize, &[std::ops::Range<usize>], BatchShape); 8] = [
        ("megablast", 160_000, &[], megablast(12, Mb, false)),
        ("megablast", 10_000, &[], megablast(11, Mb, false)),
        ("megablast", 3_000, &[], megablast(8, Small, true)),
        ("blastn", 4_000, &[], blastn(8, Small, false)),
        ("blastn", 3_999, &[], blastn(8, Small, true)),
        ("blastn", 200_000, &[], blastn(11, Mb, false)),
        ("blastn", 16_384, &[1..16_284], blastn(8, Na, false)),
        (
            "blastn",
            16_384,
            &[0..1, 2..16_284],
            blastn(8, Small, false),
        ),
    ];
    for (task, letters, lowercase, expected) in cases {
        let mut query = random(letters);
        for range in lowercase {
            query[range.clone()].make_ascii_lowercase();
        }
        let args = args(&["-task", task, "-dust", "no", "-lcase_masking"]);
        assert_eq!(
            shape_of(&args, query),
            expected,
            "{task} {letters} {lowercase:?}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:455-482
// Under matrix-only scoring (reward 0 and penalty 0) the options' X-dropoffs are the raw scores,
// each cut to an integer, and the final one can be the smaller.
#[test]
fn matrix_only_x_dropoffs_are_the_options_values() {
    let args = args(&[
        "-task",
        "rmblastn",
        "-xdrop_gap",
        "40.9",
        "-xdrop_gap_final",
        "20.5",
    ]);
    let shape = shape_of(&args, b"ACGTTGCAAC".repeat(10));
    assert_eq!(shape.x_drops, (40, 20));
}
