use super::*;

// C's `%e`: six digits after the point, a two-digit exponent at least, glibc's words for the
// infinities and NaN (survey case S_kappa).
#[test]
fn kappa_is_written_as_c_scientific() {
    assert_eq!(c_scientific(0.0), "0.000000e+00");
    assert_eq!(c_scientific(1.2345675e200), "1.234568e+200");
    assert_eq!(c_scientific(-2.5), "-2.500000e+00");
    assert_eq!(c_scientific(0.12345675), "1.234568e-01");
    assert_eq!(c_scientific(f64::MIN_POSITIVE), "2.225074e-308");
    assert_eq!(c_scientific(f64::INFINITY), "inf");
    assert_eq!(c_scientific(f64::NEG_INFINITY), "-inf");
}

// `BLAST_Nint` of `x` cast to `Int4`: halves away from zero, then the low 32 bits of the `long`; no
// value where the conversion to `long` is undefined (survey cases S_fredge, S_frhuge).
#[test]
fn frequency_ratios_round_half_away_and_wrap_to_32_bits() {
    assert_eq!(nint_int4(0.5 * FREQ_RATIO_SCALE), Some(500_000_000));
    assert_eq!(nint_int4(-1.5 * FREQ_RATIO_SCALE), Some(-1_500_000_000));
    assert_eq!(nint_int4(2.5), Some(3));
    assert_eq!(nint_int4(-2.5), Some(-3));
    assert_eq!(nint_int4(7e5 * FREQ_RATIO_SCALE), Some(1_935_130_624));
    assert_eq!(nint_int4(1e300 * FREQ_RATIO_SCALE), None);
    assert_eq!(nint_int4(f64::NAN), None);
}

// `(Int4)` of the scaled word threshold, kept in 64 bits: truncation toward zero, the mathematical
// value past `Int4` (survey cases V25, S_cwstbig), a NaN refused.
#[test]
fn word_thresholds_truncate_and_keep_their_value_past_int4() {
    assert_eq!(word_threshold(982.5).unwrap(), 982);
    assert_eq!(word_threshold(9.82).unwrap(), 9);
    assert_eq!(word_threshold(-5.5).unwrap(), -5);
    assert_eq!(word_threshold(3e9).unwrap(), 3_000_000_000);
    assert_eq!(word_threshold(1e14).unwrap(), 100_000_000_000_000);
    assert!(matches!(
        word_threshold(f64::NAN),
        Err(RpsError::Refused(_))
    ));
}

// The scores by position (`numRows` per position, the rest `INT2_MIN`) or by row, the extra row
// of `-BLAST_SCORE_MAX`, and NCBI's two errors of a list of the wrong length.
#[test]
fn pssm_rows_follow_the_profile_layout() {
    let by_position: Vec<i32> = (0..2 * 26).collect();
    let rows = pssm_rows(&by_position, 26, false, 2).unwrap();
    assert_eq!(rows.rows.len(), 3);
    assert_eq!(rows.rows[1][0], 26);
    assert_eq!(rows.rows[1][25], 51);
    assert_eq!(rows.rows[1][26], INT2_MIN);
    assert_eq!(rows.rows[2], [-BLAST_SCORE_MAX; BLASTAA_SIZE]);

    let by_row: Vec<i32> = (0..2 * 28).collect();
    let rows = pssm_rows(&by_row, 28, true, 2).unwrap();
    assert_eq!(rows.rows[0][1], 2);
    assert_eq!(rows.rows[1][0], 1);

    assert!(matches!(
        pssm_rows(&by_position[..51], 26, false, 2),
        Err(RpsError::Blast("PSSM was truncated early"))
    ));
    assert!(matches!(
        pssm_rows(&[0; 53], 26, false, 2),
        Err(RpsError::Blast("PSSM too large for this sequence"))
    ));
}

// `GetFreqRatios`: 28 rows of `numColumns` ratios stored row by row, filled by row or by column;
// the `runtime_error` of an empty list; a short list refused.
#[test]
fn freq_ratio_matrix_is_stored_row_by_row() {
    let ratios: Vec<f64> = (0..2 * 28).map(f64::from).collect();
    let by_column = freq_ratio_matrix(&ratios, 28, 2, false).unwrap();
    assert_eq!(by_column.len(), 56);
    assert_eq!(by_column[1], 28.0);
    assert_eq!(by_column[2], 1.0);
    let by_row = freq_ratio_matrix(&ratios, 28, 2, true).unwrap();
    assert_eq!(by_row[1], 1.0);
    assert!(matches!(
        freq_ratio_matrix(&[], 28, 2, false),
        Err(RpsError::Unknown)
    ));
    assert!(matches!(
        freq_ratio_matrix(&ratios[..55], 28, 2, false),
        Err(RpsError::Refused(_))
    ));
}

// A query length past `INT_MAX` that `numColumns` matches (rows RL02-RL05): -1 leaves no row, so
// by position the scores are short and by row they are too many; below -1 the array size is
// negative (the handler's unknown exception); by row without scores NCBI writes before its
// matrix, which LOSAT refuses.
#[test]
fn a_negative_query_length_stops_as_ncbi_s_matrix_does() {
    assert!(matches!(
        negative_length_error(-1, false, &[1, 2]),
        RpsError::Blast("PSSM was truncated early")
    ));
    assert!(matches!(
        negative_length_error(-1, false, &[]),
        RpsError::Blast("PSSM was truncated early")
    ));
    assert!(matches!(
        negative_length_error(-1, true, &[1]),
        RpsError::Blast("PSSM too large for this sequence")
    ));
    assert!(matches!(
        negative_length_error(-1, true, &[]),
        RpsError::Refused(_)
    ));
    for by_row in [false, true] {
        assert!(matches!(
            negative_length_error(-3, by_row, &[]),
            RpsError::Unknown
        ));
        assert!(matches!(
            negative_length_error(i32::MIN, by_row, &[1]),
            RpsError::Unknown
        ));
    }
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:725-783
/// The files of a volume of one profile, written with the line ends of `line_ends`: the bytes
/// of `.rps`, `.loo`, `.aux` and `.freq`.
fn volume_files(line_ends: LineEnds) -> [Vec<u8>; 4] {
    let tmp = crate::utils::test_dir::TempDir::unique(&format!("rps-files-{line_ends:?}"));
    let name = tmp.join("db").to_string_lossy().into_owned().into_bytes();
    let params = VolumeParams {
        gap_open: 11,
        gap_extend: 1,
        matrix: b"BLOSUM62".to_vec(),
        scale_factor: 1,
    };
    let mut volume = open_volume(&name, 1, params, line_ends).unwrap();
    volume.add_first(11.0).unwrap();
    let scores: Vec<i32> = (0..2 * 28).map(|score| score % 7 - 3).collect();
    let freq_ratios: Vec<f64> = (0..2 * 28).map(|ratio| f64::from(ratio) / 56.0).collect();
    let profile = ProfileData {
        seq_size: 2,
        num_rows: 28,
        by_row: true,
        scores: &scores,
        freq_ratios: &freq_ratios,
        kappa: 0.25,
    };
    volume.add_profile(&profile).unwrap();
    volume.close().unwrap();
    ["rps", "loo", "aux", "freq"]
        .map(|extension| std::fs::read(tmp.join(format!("db.{extension}"))).unwrap())
}

// makeprofiledb opens `.aux` without `ios::binary` (its `ofstream` opened by name only) and the
// other three files with it: on Windows the C runtime writes each `\n` of `.aux` as `\r\n`, and
// the bytes of the binary files as they are; whatever platform the test runs on.
#[test]
fn on_windows_only_the_aux_file_s_lines_end_in_crlf() {
    let [rps, loo, aux, freq] = volume_files(LineEnds::Unix);
    assert_eq!(
        String::from_utf8(aux.clone()).unwrap(),
        "BLOSUM62\n11\n1\n0.000000e+00\n0.000000e+00\n0\n0\n1.000000\n2\n2.500000e-01\n"
    );
    assert_eq!(
        volume_files(LineEnds::Darwin),
        [&rps, &loo, &aux, &freq].map(Vec::clone)
    );
    let crlf: Vec<u8> = aux
        .iter()
        .flat_map(|&byte| match byte {
            b'\n' => b"\r\n".to_vec(),
            _ => vec![byte],
        })
        .collect();
    assert_eq!(volume_files(LineEnds::Windows), [rps, loo, crlf, freq]);
}
