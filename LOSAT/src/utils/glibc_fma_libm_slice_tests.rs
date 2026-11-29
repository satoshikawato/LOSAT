use super::*;

// No NCBI counterpart: deterministic IEEE-754 edge, reduction-boundary and raw-bit inputs.
// These test the existing log implementation's behavior, including its NaN result bits.
fn corpus() -> Vec<f64> {
    let mut bits = vec![
        0x0000_0000_0000_0000,
        0x8000_0000_0000_0000,
        0x3ff0_0000_0000_0000,
        0x3fef_ffff_ffff_ffff,
        0x3ff0_0000_0000_0001,
        0x7ff0_0000_0000_0000,
        0xfff0_0000_0000_0000,
        0x7fef_ffff_ffff_ffff,
        0xffef_ffff_ffff_ffff,
        0x0000_0000_0000_0001,
        0x000f_ffff_ffff_ffff,
        0x0010_0000_0000_0000,
        0x0010_0000_0000_0001,
        0x7ff8_0000_0000_0001,
        0xfff8_0000_0000_0001,
        0x7ff0_0000_0000_0001,
        0xfff0_0000_0000_0001,
        0x7fff_ffff_ffff_ffff,
        0xffff_ffff_ffff_ffff,
        0xbff0_0000_0000_0000,
        0x8000_0000_0000_0001,
        0x8010_0000_0000_0000,
        0x3fee_0000_0000_0000,
        0x3fed_ffff_ffff_ffff,
        0x3fee_0000_0000_0001,
        0x3ff1_0900_0000_0000,
        0x3ff1_08ff_ffff_ffff,
        0x3ff1_0900_0000_0001,
        0x3fe0_0000_0000_0000,
        0x4000_0000_0000_0000,
    ];
    // Every normal power of two and its immediate bit neighbors.
    for exponent in 1u64..=2046 {
        let center = exponent << 52;
        bits.extend([center - 1, center, center + 1]);
    }
    // The existing OFF and 128 table-index boundaries at three exponent offsets.
    for offset in [-4i64, 0, 4] {
        for index in 0u64..128 {
            let center = (0x3fe6_0000_0000_0000i64 + (offset << 52)) as u64 + (index << 45);
            bits.extend([center - 1, center, center + 1]);
        }
    }
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    for _ in 0..32768 {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        bits.push(state);
    }
    assert_eq!(bits.len(), 40088);
    bits.into_iter().map(f64::from_bits).collect()
}

// No NCBI counterpart: keep the reference Emulated scalar call separate from the slice loop.
#[inline(never)]
fn emulated_scalar(x: f64) -> f64 {
    ln_impl::<Emulated>(x)
}

fn check_bits(label: &str, src: &[f64], want: &[f64], got: &[f64]) {
    assert_eq!(want.len(), got.len());
    for (index, ((&input, &expected), &actual)) in src.iter().zip(want).zip(got).enumerate() {
        assert_eq!(
            actual.to_bits(),
            expected.to_bits(),
            "{label} case {index}, input={:016x}",
            input.to_bits(),
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/optimize_target_freq.c:636,679
// The same scalar algorithm is reached through the old per-value entry and new per-slice
// entry. The Emulated loop is also checked directly on FMA hosts, so its fallback is covered.
#[test]
fn ln_slice_matches_scalar_bitwise() {
    let src = corpus();
    let want: Vec<f64> = src.iter().map(|&x| ln(std::hint::black_box(x))).collect();
    let mut got = vec![f64::from_bits(0x7ff8_0000_0000_51a7); src.len()];
    ln_slice(std::hint::black_box(&src), std::hint::black_box(&mut got));
    check_bits("selected", &src, &want, &got);

    let want_emulated: Vec<f64> = src
        .iter()
        .map(|&x| emulated_scalar(std::hint::black_box(x)))
        .collect();
    ln_slice_impl::<Emulated>(std::hint::black_box(&src), std::hint::black_box(&mut got));
    check_bits("emulated", &src, &want_emulated, &got);

    // Exercise repeated entry calls at the production Newton slice size as well.
    for (inputs, outputs) in src.chunks(400).zip(got.chunks_mut(400)) {
        ln_slice(std::hint::black_box(inputs), std::hint::black_box(outputs));
    }
    check_bits("selected repeated", &src, &want, &got);
    let mode = ln_slice_mode();
    #[cfg(target_arch = "x86_64")]
    let fma_executed = mode == "fused" && std::arch::is_x86_feature_detected!("fma");
    #[cfg(not(target_arch = "x86_64"))]
    let fma_executed = false;
    eprintln!(
        "[LOG_SLICE_TEST] exact_bits=1 selected_mode={} fma_executed={} cases={}",
        mode,
        u8::from(fma_executed),
        src.len(),
    );
}

// No NCBI counterpart: the bulk helper retains the scalar zip contract, including empty slices,
// a shorter output, a longer output's untouched suffix, and guards around the borrowed output.
#[test]
fn ln_slice_zip_semantics() {
    let src = [0.0, -0.0, 1.0, 0.5, 2.0, f64::from_bits(1), f64::INFINITY];
    for (src_len, out_len) in [(0, 0), (0, 5), (5, 0), (1, 4), (7, 3), (3, 7), (7, 7)] {
        let mut actual = vec![f64::from_bits(0x7ff8_0000_0000_7341); out_len + 2];
        let mut expected = actual.clone();
        for (output, &input) in expected[1..out_len + 1].iter_mut().zip(&src[..src_len]) {
            *output = ln(std::hint::black_box(input));
        }
        ln_slice(&src[..src_len], &mut actual[1..out_len + 1]);
        for (index, (&got, &want)) in actual.iter().zip(&expected).enumerate() {
            assert_eq!(
                got.to_bits(),
                want.to_bits(),
                "src_len={src_len} out_len={out_len} slot={index}",
            );
        }
    }
}
