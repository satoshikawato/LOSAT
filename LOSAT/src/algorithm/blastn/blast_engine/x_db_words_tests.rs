use super::super::{search_blocks, BlastnDatabase, BlastnSubjectRef};
use super::*;
use crate::algorithm::blastn::disc_lookup::{
    choose_disc_scan_subject, disc_word_scan_subject, get_disc_template_type, DiscWordType,
};
use crate::algorithm::blastn::lookup::build_pv_direct_lookup;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::utils::threading::with_search_pool;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:2202-2273,2617-2627
// Compare every start and both templates against the scan used to feed the finder.
#[test]
fn word_index_nucleotide_discontiguous_all_starts() {
    let packed: Vec<u8> = (0..32).map(|i| (i * i + 73 * i + 57) as u8).collect();
    for width in [16usize, 18, 21] {
        for weight in [11, 12] {
            for kind in [
                DiscWordType::Coding,
                DiscWordType::Optimal,
                DiscWordType::TwoTemplates,
            ] {
                let first = get_disc_template_type(weight, width as u8, kind);
                let paired = kind == DiscWordType::TwoTemplates;
                let second = if paired {
                    first.next()
                } else {
                    DiscTemplateType::Contiguous
                };
                let shape = Shape {
                    width,
                    first,
                    second,
                };
                for length in width..=111 {
                    let mut got = Vec::new();
                    assert!(shape.enumerate(&packed, length, |k| {
                        got.push(k);
                        true
                    }));
                    let mut want = Vec::new();
                    disc_word_scan_subject(
                        choose_disc_scan_subject(first, paired),
                        &packed,
                        first,
                        second,
                        width as i32,
                        [0, (length - width) as i32],
                        &mut |_, k, other| {
                            want.push(u64::from(k));
                            if let Some(k) = other {
                                want.push(u64::from(k));
                            }
                        },
                    );
                    assert_eq!(got, want, "{width} {weight} {kind:?} {length}");
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1624-1667
#[test]
fn word_index_nucleotide_packed_ends_and_incomplete_builds() {
    let bytes = [0x1bu8, 0xf3, 0x5c, 0x90, 0xde, 0x01, 0x7c, 0x55];
    let bases: Vec<u64> = bytes
        .iter()
        .flat_map(|&b| [6, 4, 2, 0].map(move |s| u64::from((b >> s) & 3u8)))
        .collect();
    for width in 4..=12 {
        let shape = Shape {
            width,
            first: DiscTemplateType::Contiguous,
            second: DiscTemplateType::Contiguous,
        };
        for length in 0..=bases.len() {
            let mut got = Vec::new();
            assert!(shape.enumerate(&bytes, length, |k| {
                got.push(k);
                true
            }));
            let want: Vec<_> = bases[..length]
                .windows(width)
                .map(|window| window.iter().fold(0u64, |v, &c| v * 4 + c))
                .collect();
            assert_eq!(got, want);
        }
        assert!(!shape.enumerate(&[], width, |_| true));
        assert!(!shape.enumerate(&bytes, width, |_| false));
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1407-1443
// A cold pass visits every subject, a warm pass can reject all of them, then a
// different query's table against the same open database must recover the hits.
#[test]
fn word_index_nucleotide_reads_cold_elides_warm_rechecks_current_table() {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db/nucl_mv");
    let database =
        BlastnDatabase::open(path.to_str().unwrap(), &ApplicationSettings::default()).unwrap();
    let empty = build_pv_direct_lookup(&[&[14; 4]], &[0], 4, 4, &[], None, 0, 4, false);
    let all: Vec<u8> = (0..256u32)
        .flat_map(|i| [6, 4, 2, 0].map(move |s| ((i >> s) & 3) as u8))
        .collect();
    let full = build_pv_direct_lookup(&[&all], &[0], 4, 4, &[], None, 0, all.len(), false);
    let pass = |table: &PvDirectLookup, threads: usize| {
        let mut kept = Vec::new();
        let probe = Probe {
            table: Table::Direct(table),
            shape: Shape {
                width: 4,
                first: DiscTemplateType::Contiguous,
                second: DiscTemplateType::Contiguous,
            },
        };
        with_search_pool(threads, "blastn", |pool| {
            search_blocks(
                &database,
                Some(probe),
                pool,
                threads > 1,
                &|| (),
                &|_: &mut (), ordinal: u32, subject: BlastnSubjectRef<'_>| {
                    (subject.length >= 4).then_some(ordinal)
                },
                &mut |ordinal, kept_ordinal| {
                    assert_eq!(ordinal, kept_ordinal);
                    kept.push(ordinal);
                },
            )
        })
        .unwrap();
        kept
    };
    let cold = pass(&empty, 1);
    assert!(!cold.is_empty());
    assert!(pass(&empty, 1).is_empty());
    assert_eq!(pass(&full, 1), cold);
    assert_eq!(pass(&full, 2), cold);
}
