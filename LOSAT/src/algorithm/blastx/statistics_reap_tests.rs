use super::*;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:643-669
/// NCBI deletes an HSP where `evalue > cutoff` holds: one at the cutoff stays, and so does one whose
/// e-value is NaN, or any with a cutoff of NaN.
#[test]
fn the_preliminary_reap_keeps_what_does_not_compare_greater() {
    let kept = |cutoff: f64| {
        let hsps = [0.5, 10.0, 10.5, f64::NAN, f64::INFINITY]
            .into_iter()
            .enumerate()
            .map(|(source_index, evalue)| LinkedHsp {
                hsp: PreliminaryHsp {
                    context: 0,
                    frame: 1,
                    score: 40,
                    q_start: 0,
                    q_end: 10,
                    q_gapped_start: 0,
                    s_start: 0,
                    s_end: 10,
                    s_gapped_start: 0,
                },
                num: 1,
                evalue,
                source_index,
            })
            .collect();
        let mut list = LinkedHspList {
            hsps,
            best_evalue: 0.5,
        };
        reap_preliminary(&mut list, cutoff);
        list.hsps.iter().map(|h| h.source_index).collect::<Vec<_>>()
    };
    assert_eq!(kept(10.0), [0, 1, 3]);
    assert_eq!(kept(f64::NAN), [0, 1, 2, 3, 4]);
    assert_eq!(kept(f64::INFINITY), [0, 1, 2, 3, 4]);
}
