use super::*;

// No NCBI counterpart: compare both real wrapper paths without mutating the process environment.
// The native unwinding test checks the public debug assertion before any output write.
// Both assertion modes can check the selected bodies' zip semantics; WASI avoids deliberate
// public-entry debug panics that could abort the whole test process.
#[test]
fn log_slice_dispatch_preserves_public_semantics() {
    let src = [0.0, -0.0, 1.0, 0.5, 2.0, f64::from_bits(1), f64::INFINITY];
    for bulk in [false, true] {
        for (src_len, out_len) in [
            (0, 0),
            (1, 1),
            (7, 7),
            (0, 5),
            (5, 0),
            (1, 4),
            (7, 3),
            (3, 7),
        ] {
            let mut actual = vec![f64::from_bits(0x7ff8_0000_0000_8217); out_len];
            let mut expected = actual.clone();
            for (output, &input) in expected.iter_mut().zip(&src[..src_len]) {
                *output = input.glibc_ln();
            }
            log_slice_with(&src[..src_len], &mut actual, bulk);
            for (index, (&got, &want)) in actual.iter().zip(&expected).enumerate() {
                assert_eq!(
                    got.to_bits(),
                    want.to_bits(),
                    "bulk={bulk} src_len={src_len} out_len={out_len} slot={index}",
                );
            }
        }
    }
    // Exercise the actual once-per-process switch entry under each harness process's state.
    let mut out = [0.0; 7];
    log_slice(&src, &mut out);
    for (&input, &actual) in src.iter().zip(&out) {
        assert_eq!(actual.to_bits(), input.glibc_ln().to_bits());
    }
    #[cfg(all(debug_assertions, not(target_arch = "wasm32"), panic = "unwind"))]
    for (src_len, out_len) in [(0, 5), (5, 0), (1, 4), (7, 3), (3, 7)] {
        let mut actual = vec![f64::from_bits(0x7ff8_0000_0000_8217); out_len];
        let before: Vec<u64> = actual.iter().map(|x| x.to_bits()).collect();
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            log_slice(&src[..src_len], &mut actual);
        }));
        assert!(result.is_err(), "debug length assertion must remain");
        assert_eq!(
            actual.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
            before
        );
    }
}
