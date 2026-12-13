use super::*;

#[test]
fn visit_proof_respects_stretch_threshold_and_nan() {
    for threshold in [1, 3, 16, 500] {
        let mut heap = BlastCompoHeap::new(threshold, 0.005);
        for index in [0, 1, 2, 3, 15, 16, 499, 500, 1024] {
            for n in [0, index / 2, index] {
                heap.n = n;
                for worst in [0.0, 0.005, 0.05, f64::NAN] {
                    heap.worst_evalue = worst;
                    for value in [0.0, 0.025, 0.0251, f64::INFINITY, f64::NAN] {
                        let stopped = early_termination(value, std::slice::from_ref(&heap));
                        assert!(!must_visit(&heap, index, value) || !stopped);
                    }
                }
            }
        }
    }
}
