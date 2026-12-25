use super::*;
use crate::algorithm::blastp::blast_engine::empty_aa_lookup;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use std::sync::Mutex;

struct List(Vec<usize>);

impl PrelimSink for List {
    fn add(&mut self, result: &mut BlastpSubjectResult) {
        assert!(result.x_compact_hsp_lists.is_empty());
        self.0.push(result.subject_index);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1407-1458
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-173
// LOSAT scheduling test, no NCBI test analogue. Deliberately populate only the presence
// vector: the observation kernel records its input and performs the no-seed diagonal exit.
#[test]
fn word_index_repeated_protein_pass_reprobes_each_table_and_keeps_offsets() {
    for name in ["prot_v4", "prot_mv"] {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/seqdb/db")
            .join(name);
        let database = BlastpDatabase::open(
            path.to_str().unwrap(),
            &ApplicationSettings::default(),
            "BLASTP",
        )
        .unwrap();
        let scan = |lookup: &BlastpRuntimeLookup| {
            let seen = Mutex::new(Vec::new());
            let mut sink = List(Vec::new());
            crate::utils::threading::with_search_pool(1, "blastp", |pool| {
                search_by_lookup(
                    &database,
                    pool,
                    40,
                    &|| BlastpSubjectScratch::new(16, 64, 40, 21),
                    &|scratch: &mut BlastpSubjectScratch,
                      oid: usize,
                      subject: BlastpSubjectRef<'_>,
                      result: &mut BlastpSubjectResult| {
                        result.reset(oid);
                        seen.lock().unwrap().push((oid, scratch.diag_offset));
                        scratch.finish_subject(subject.aa_len, 40);
                    },
                    &mut sink,
                    Some((lookup, None)),
                )
            })
            .unwrap();
            assert_eq!(sink.0, (0..10).collect::<Vec<_>>());
            seen.into_inner().unwrap()
        };
        for width in [2usize, 3, 4] {
            let mut lookup = empty_aa_lookup(width);
            let BlastpRuntimeLookup::Aa(table) = &mut lookup else {
                unreachable!()
            };
            table.mask = (1 << (5 * width)) - 1;
            table.pv = vec![0; (table.mask as usize >> 5) + 1];
            let first = scan(&lookup);
            assert_eq!(first.len(), 10);
            // Ordinal 1 is shorter than the word; preserve NCBI's two-hit clamp there.
            assert_eq!(scan(&lookup), vec![first[1]]);
            let BlastpRuntimeLookup::Aa(table) = &mut lookup else {
                unreachable!()
            };
            table.pv.fill(!0);
            assert_eq!(scan(&lookup), first);
            // Match the last sequence. Its diagonal offset includes all earlier negatives.
            let final_block = database.seqdb().read_sequence(9).unwrap();
            let key = final_block.protein(0)[..width]
                .iter()
                .fold(0usize, |x, &letter| (x << 5) | usize::from(letter));
            let BlastpRuntimeLookup::Aa(table) = &mut lookup else {
                unreachable!()
            };
            table.pv.fill(0);
            table.pv[key >> 5] |= 1u32 << (key & 31);
            let kept = scan(&lookup);
            assert_eq!(kept.last(), first.last());
            for &(ordinal, offset) in &kept {
                assert_eq!(first[ordinal], (ordinal, offset));
            }
        }
    }
}
