use super::*;
use crate::ncbi_app::files::LineEnds;

/// A temporary directory of this test (tests of one binary run in parallel).
fn scratch(name: &str) -> crate::utils::test_dir::TempDir {
    crate::utils::test_dir::TempDir::unique(&format!("rps-{name}"))
}

fn words(values: &[i32]) -> Vec<u8> {
    values.iter().flat_map(|v| v.to_le_bytes()).collect()
}

/// A volume of two profiles (lengths 3 and 2), with `columns` columns, whose table holds
/// the word ending at row 2 in a cell and three words in one overflow run.
pub(crate) fn write_volume(dir: &Path, columns: usize, aux: impl AsRef<[u8]>) -> PathBuf {
    let base = dir.join("v");
    let magic = if columns == 26 {
        RPS_MAGIC_NUM
    } else {
        RPS_MAGIC_NUM_28
    };
    let offsets = [0, 4, 7];
    let mut rps = vec![magic, 2];
    rps.extend_from_slice(&offsets);
    for row in 0..7 {
        for column in 0..columns {
            rps.push((row * 100 + column) as i32);
        }
    }
    std::fs::write(base.with_extension("rps"), words(&rps)).unwrap();
    let mut loo = vec![magic, 1, 0, 0, 0, 0, 0, 0, 40, 0];
    let mut cells = vec![[0i32; 4]; RPS_BACKBONE_SIZE + 1];
    cells[5] = [1, 2, 0, 0];
    cells[9] = [4, 2, 4, 0];
    for cell in &cells {
        loo.extend_from_slice(cell);
    }
    loo.extend_from_slice(&[99, 3, 5, 6]);
    std::fs::write(base.with_extension("loo"), words(&loo)).unwrap();
    std::fs::write(base.with_extension("aux"), aux).unwrap();
    base
}

const AUX: &str =
    "BLOSUM62\n11\n1\n0.000000e+00\n0.000000e+00\n0\n0\n100.000000\n3\n4.1e-02\n2\n3.9e-02\n";

#[test]
fn the_aux_text_is_read_as_the_streams_do() {
    let aux = parse_aux(AUX.as_bytes()).unwrap();
    assert_eq!(aux.matrix, b"BLOSUM62");
    assert_eq!((aux.gap_open, aux.gap_extend, aux.scale), (11, 1, 100.0));
    assert_eq!(aux.karlin_k, vec![0.041, 0.039]);
    // Any white space separates the tokens: that of the C locale's `isspace`, `\v` too.
    assert_eq!(parse_aux(AUX.replace('\n', " \t").as_bytes()).unwrap(), aux);
    assert_eq!(
        parse_aux(AUX.replace('\n', "\x0b\x0c\r").as_bytes()).unwrap(),
        aux
    );
    // The pairs are read as NCBI's loop reads them while its stream has not failed: up to the
    // first read that fails. A last length without its K, or a length that is not a number,
    // adds no K; a K that is not a number adds the 0 that its failed read writes (review N1 of
    // #2044 round 2: `7 K` gives the K values 0.041, 0.039 and 0).
    let tails: [(&str, &[f64]); 4] = [
        ("7\n", &[]),
        ("junk\n", &[]),
        ("7\nK\n", &[0.0]),
        ("7\n1.5\nmore\n", &[1.5]),
    ];
    for (tail, more) in tails {
        let kept = parse_aux(format!("{AUX}{tail}").as_bytes()).unwrap();
        assert_eq!(
            kept.karlin_k,
            [&aux.karlin_k[..], more].concat(),
            "{tail:?}"
        );
    }
    // A read of the header that fails, or a header that is not complete: no values. (`11.5`
    // reads 11, and the next read, an integer, fails at `.5`; a scale that does not read writes
    // 0 and fails the stream before the pairs.)
    for text in [
        AUX.replace("\n11\n", "\neleven\n"),
        AUX.replace("\n11\n", "\n11.5\n"),
        AUX.replace("100.000000", "x"),
        "BLOSUM62\n11\n1\n0.0\n0.0\n0\n0\n".to_string(),
        "BLOSUM62\n".to_string(),
    ] {
        assert_eq!(
            parse_aux(text.as_bytes()),
            Err(AuxFault::NotText),
            "{text:?}"
        );
    }
    // No token: no matrix name.
    for text in ["", " \x0b\r\n"] {
        assert_eq!(
            parse_aux(text.as_bytes()),
            Err(AuxFault::NoMatrix),
            "{text:?}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:108
/// The matrix name is the C string of the first word: it ends at the word's first NUL byte
/// (review 1 L2 of #2189: NCBI 2.17.0 searches `rps_mini` whose first word is `BLOSUM62\0x`,
/// rc 0, the hits of the unchanged database). The bytes after the NUL are still part of the word,
/// so the next read starts after them. A first word that begins with a NUL is no name: the
/// volume opens without a matrix, as an empty `.aux` does, whatever follows the word (review 2 L3
/// of #2189: NCBI 2.17.0 on `rps_mini` with a NUL before its `.aux` and on an `.aux` of `\0\n`
/// alone writes the engine error of an empty `.aux`, rc 3).
#[test]
fn the_matrix_name_ends_at_its_first_nul() {
    let aux = parse_aux(AUX.as_bytes()).unwrap();
    for word in ["BLOSUM62\0x", "BLOSUM62\0", "BLOSUM62\0PAM30\0"] {
        let text = AUX.replacen("BLOSUM62", word, 1);
        assert_eq!(parse_aux(text.as_bytes()).unwrap(), aux, "{word:?}");
    }
    let dir = scratch("nul-name");
    let leading = AUX.replacen("BLOSUM62", "\0BLOSUM62", 1);
    for text in [leading.as_str(), "\0\n", "\0"] {
        assert_eq!(
            parse_aux(text.as_bytes()),
            Err(AuxFault::NoMatrix),
            "{text:?}"
        );
        let opened = RpsVolumeFiles::open_for_in_pool(
            &write_volume(&dir, 28, text),
            VolumeNamed::AsRecorded,
            &[3, 2],
            "RPSBLAST",
            None,
            None,
            false,
        );
        assert!(matches!(opened, Err(RpsVolumeFault::NoMatrix)), "{text:?}");
    }
}

/// The `.aux` of `AUX`'s header and the pairs `pairs`.
fn aux_of_pairs(pairs: &str) -> Vec<u8> {
    let header = AUX.strip_suffix("3\n4.1e-02\n2\n3.9e-02\n").unwrap();
    format!("{header}{pairs}").into_bytes()
}

/// The K values of the `.aux` of `AUX`'s header and the pairs `pairs`.
fn k_of_pairs(pairs: &str) -> Vec<f64> {
    parse_aux(&aux_of_pairs(pairs)).unwrap().karlin_k
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:207-218
/// A number is read as the longest prefix of the bytes that has a number's form, and the rest
/// stays for the next read, as NCBI's stream reads it on Linux (libstdc++), on every platform:
/// a length `3.5` is 3, and `.5` is the K after it, so each K moves one pair on (NCBI BLAST+
/// 2.17.0 rpsblast writes the E-values of the K values 0.5, 0.00197753 and 0.04267151 for such a
/// `.aux` of three profiles: rows `db.rps.auxpre.*` of `tests/db_search_manifest/rpsblast.tsv`).
#[test]
fn a_number_is_read_up_to_the_first_byte_not_of_its_form() {
    assert_eq!(
        k_of_pairs("3.5\n4.1e-02\n2\n3.9e-02\n"),
        [0.5, 0.001, 0.039]
    );
    // A K with bytes after its number: the number; the next length's read fails at them.
    assert_eq!(k_of_pairs("3\n4.1e-02\n2\n3.9e-02x\n"), [0.041, 0.039]);
    assert_eq!(k_of_pairs("3\n4.1e-02\n2\n3.9e-02\u{a0}\n"), [0.041, 0.039]);
    assert_eq!(k_of_pairs("3\n4.1e-02\n2\n1e5abc\n"), [0.041, 100000.0]);
    // `0x10` is the number 0, and `x10` ends the pairs.
    assert_eq!(k_of_pairs("3\n0x10\n2\n3.9e-02\n"), [0.0]);
    // A length with bytes after its number: the K's read starts at them, and fails (0).
    assert_eq!(k_of_pairs("3\n4.1e-02\n2x\n3.9e-02\n"), [0.041, 0.0]);
    // Signs, leading zeros, a `.` with no digit after it, an exponent after either.
    assert_eq!(
        k_of_pairs("+3\n.5e-1\n-002\n4.e-2\n0003\n+0.125\n"),
        [0.05, 0.04, 0.125]
    );
    // A length outside the integers of 32 bits ends the pairs without a K.
    assert_eq!(k_of_pairs("3\n4.1e-02\n2147483648\n3.9e-02\n"), [0.041]);
    assert_eq!(
        k_of_pairs("3\n4.1e-02\n-2147483648\n3.9e-02\n"),
        [0.041, 0.039]
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:216-217
/// A K whose read fails is the value that the failed read writes, and ends the pairs: 0 for a
/// text that is not a whole number (`inf`, `nan`, `1e`, `.`, `-`), `f64::MAX` with its sign for
/// a number beyond the range of `f64`; a number below the range is 0 or the subnormal number,
/// and the pairs go on.
#[test]
fn a_k_that_does_not_read_is_the_value_of_its_failed_read() {
    for k in ["inf", "nan", "infinity", "1e", "1e+", ".", "-", ".e5", "e5"] {
        assert_eq!(k_of_pairs(&format!("3\n{k}\n2\n3.9e-02\n")), [0.0], "{k}");
    }
    assert_eq!(k_of_pairs("3\n1e400\n2\n3.9e-02\n"), [f64::MAX]);
    assert_eq!(k_of_pairs("3\n-1e400\n2\n3.9e-02\n"), [-f64::MAX]);
    assert_eq!(k_of_pairs("3\n1e-400\n2\n3.9e-02\n"), [0.0, 0.039]);
    let subnormal = k_of_pairs("3\n1e-310\n2\n3.9e-02\n");
    assert_eq!(subnormal, [1e-310, 0.039]);
    assert!(subnormal[0].is_subnormal());
    // A last K cut short at the end of the file: its read fails (0).
    assert_eq!(k_of_pairs("3\n4.1e-02\n2\n3.9e"), [0.041, 0.0]);
}

/// Bytes after the pairs (a byte that is not UTF-8 there too) no longer make LOSAT refuse the
/// volume: they are read as NCBI's loop reads them, up to the first read that fails. Every K that
/// the reader gives opens, as NCBI searches with it: 0 (a K that does not read, as of a length
/// `2x`, or a K of 0) and one below 0 (rows `db.rps.auxk0.*`, `db.rps.auxkneg.*`: the E-values of
/// that profile's hits are 0 and its bit scores inf, or -1 in the reports), and one whose search's
/// K (1.2 times it) is infinite (rows `db.rps.auxpre.kbig.6`, `db.rps.auxpre.kover.0`: the
/// E-values of that profile's hits are infinite, and they are dropped). Only too few K values for
/// the profiles are refused.
#[test]
fn a_volume_opens_with_any_bytes_after_its_pairs_and_any_k() {
    let dir = scratch("aux-k");
    let open = |pairs: &[u8]| {
        let mut aux = aux_of_pairs("");
        aux.extend_from_slice(pairs);
        let base = write_volume(&dir, 28, aux);
        RpsVolumeFiles::open(&base, &[3, 2]).map(|files| files.aux.karlin_k.clone())
    };
    assert_eq!(
        open(b"3\n4.1e-02\n2\n3.9e-02\n\xff\n"),
        Ok(vec![0.041, 0.039])
    );
    assert_eq!(
        open(b"3\n4.1e-02\n2\n3.9e-02\xe9t\xe9\n"),
        Ok(vec![0.041, 0.039])
    );
    assert_eq!(open(b"3\n4.1e-02\n2\n1.4e308\n"), Ok(vec![0.041, 1.4e308]));
    assert_eq!(open(b"3\n4.1e-02\n2\n1.6e308\n"), Ok(vec![0.041, 1.6e308]));
    assert_eq!(open(b"3\n4.1e-02\n2\n1e400\n"), Ok(vec![0.041, f64::MAX]));
    assert_eq!(open(b"3\n4.1e-02\n2x\n3.9e-02\n"), Ok(vec![0.041, 0.0]));
    assert_eq!(open(b"3\n4.1e-02\n2\nK\n"), Ok(vec![0.041, 0.0]));
    assert_eq!(open(b"3\n4.1e-02\n2\n0\n"), Ok(vec![0.041, 0.0]));
    let negative_zero = open(b"3\n4.1e-02\n2\n-0\n").unwrap();
    assert!(negative_zero[1] == 0.0 && negative_zero[1].is_sign_negative());
    assert_eq!(
        open(b"3\n4.1e-02\n2\n-4.163980e-02\n"),
        Ok(vec![0.041, -4.163980e-02])
    );
    assert_eq!(open(b"3\n4.1e-02\n2\n-1e400\n"), Ok(vec![0.041, -f64::MAX]));
    match open(b"3\nK\n2\n3.9e-02\n") {
        Err(RpsOpenError::Refused(text)) => assert!(
            text.contains("has 1 Karlin-Altschul K values for 2 profiles"),
            "{text}"
        ),
        other => panic!("{other:?}"),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:180-191
// The input file stream made for `.aux`, given only its name, opens it in the C runtime's text
// mode: on Windows (MSVC, the official build) each `\r\n` is read as `\n` and the stream ends at
// a Ctrl-Z; elsewhere the stream reads the file's bytes. `>>` skips any white space of the C
// locale.
/// The `.aux` that makeprofiledb writes on Windows (`\r\n`) reads as the one it writes on Linux,
/// on every platform; one whose separators are only `\v` too; the bytes from a Ctrl-Z on are not
/// read on Windows only (elsewhere the byte is part of the token it is in).
#[test]
fn the_aux_file_is_read_in_the_text_mode_of_the_platform() {
    let dir = scratch("aux-text");
    let aux = |text: &str| {
        let base = write_volume(&dir, 28, text);
        RpsVolumeFiles::open(&base, &[3, 2]).map(|files| files.aux.clone())
    };
    let linux = aux(AUX).unwrap();
    assert_eq!(aux(&AUX.replace('\n', "\r\n")), Ok(linux.clone()));
    assert_eq!(aux(&AUX.replace('\n', "\x0b")), Ok(linux.clone()));
    // Windows' stream ends at the first Ctrl-Z; elsewhere the byte is read as any byte that is
    // not white space. A Ctrl-Z behind the matrix name: on Windows the text ends there, so the
    // header is not complete (no values); elsewhere it is the last byte of the name, which `>>`
    // of a string reads up to the white space after it, and the rest of the file reads as before.
    let cut = AUX.replacen("BLOSUM62\n", "BLOSUM62\x1a\n", 1);
    let read_as =
        |line_ends: LineEnds| parse_aux(&line_ends.text_mode_read(cut.clone().into_bytes()));
    assert_eq!(read_as(LineEnds::Windows), Err(AuxFault::NotText));
    let named = RpsAux {
        matrix: b"BLOSUM62\x1a".to_vec(),
        ..linux.clone()
    };
    assert_eq!(read_as(LineEnds::Unix), Ok(named.clone()));
    assert_eq!(read_as(LineEnds::Darwin), Ok(named));
    // The file's stream of this platform reads it as that platform's text mode does.
    let path = dir.join("cut.aux");
    std::fs::write(&path, &cut).unwrap();
    let read = crate::ncbi_app::files::read_text_file(&path).unwrap();
    assert_eq!(read, LineEnds::HOST.text_mode_read(cut.into_bytes()));
    // Only white space (`\v` among it): no matrix.
    assert!(matches!(
        RpsVolumeFiles::open_for_in_pool(
            &write_volume(&dir, 28, " \x0b\r\n"),
            VolumeNamed::AsRecorded,
            &[3, 2],
            "RPSBLAST",
            None,
            None,
            false,
        ),
        Err(RpsVolumeFault::NoMatrix)
    ));
}

#[test]
fn a_volume_of_28_columns_is_viewed_in_place() {
    let dir = scratch("v28");
    let base = write_volume(&dir, 28, AUX);
    let files = RpsVolumeFiles::open(&base, &[3, 2]).unwrap();
    assert_eq!(files.alphabet, 28);
    assert_eq!(files.offsets(), &[0, 4, 7]);
    assert_eq!(files.rows().len(), 7);
    assert_eq!(files.rows()[5][27], 527);
    assert_eq!(files.cells().unwrap()[9], [4, 2, 4, 0]);
    assert_eq!(files.overflow().unwrap(), &[99, 3, 5, 6]);
    assert_eq!(files.pv()[0], (1 << 5) | (1 << 9));
}

// Review C of line RG D1a-4 (SF2 c): NCBI's row after the rows (`rps_pssm[num_pssm_rows]`,
// `row_after_rows`) is the file's own bytes after the rows, then the zeros of its last memory
// page, and a letter whose bytes lie past that page is `None` (NCBI's read faults: SIGBUS).
#[test]
fn the_row_after_the_rows_reads_the_files_bytes_then_its_last_pages_zeros() {
    let dir = scratch("past");
    let base = write_volume(&dir, 28, AUX);
    let path = base.with_extension("rps");
    let rows = std::fs::read(&path).unwrap();
    // The file ends with the rows (byte 804): the page's zeros.
    let files = RpsVolumeFiles::open(&base, &[3, 2]).unwrap();
    assert_eq!(files.row_after_rows(), [Some(0); 28]);
    drop(files);
    // A row's 112 bytes after the rows are read as written; 8 bytes: two letters, then zeros.
    let after = words(&(1000..1028).collect::<Vec<i32>>());
    for (bytes, read) in [(112, 28), (8, 2)] {
        std::fs::write(&path, [rows.as_slice(), &after[..bytes]].concat()).unwrap();
        let files = RpsVolumeFiles::open(&base, &[3, 2]).unwrap();
        let expected: [Option<i32>; 28] = std::array::from_fn(|letter| {
            Some(if letter < read {
                1000 + letter as i32
            } else {
                0
            })
        });
        assert_eq!(
            files.row_after_rows(),
            expected,
            "{bytes} bytes after the rows"
        );
        drop(files);
    }
    // Three profiles of 36 rows, whose rows and file end 40 bytes before the end of the page
    // (24 + 36 * 112 = 4056 bytes): letters 0 to 9 read its zeros, 10 to 27 lie past it.
    let mut page = vec![RPS_MAGIC_NUM_28, 3, 0, 12, 24, 36];
    page.extend((0..36 * 28).map(|value: i32| value + 1));
    std::fs::write(&path, words(&page)).unwrap();
    assert_eq!(std::fs::metadata(&path).unwrap().len(), 4056);
    std::fs::write(
        base.with_extension("aux"),
        AUX.replace(
            "3\n4.1e-02\n2\n3.9e-02\n",
            "11\n4.1e-02\n11\n3.9e-02\n11\n4.0e-02\n",
        ),
    )
    .unwrap();
    let files = RpsVolumeFiles::open(&base, &[11, 11, 11]).unwrap();
    let row = files.row_after_rows();
    assert_eq!(row[..10], [Some(0); 10]);
    assert_eq!(row[10..], [None; 18]);
    drop(files);
}

#[test]
fn a_volume_of_26_columns_reads_the_next_rows_first_columns() {
    let dir = scratch("v26");
    let base = write_volume(&dir, 26, AUX);
    let files = RpsVolumeFiles::open(&base, &[3, 2]).unwrap();
    assert_eq!(files.alphabet, 26);
    let rows = files.rows();
    assert_eq!(rows[2][25], 225);
    // Letters 26 and 27 read the next row's columns 0 and 1 (stride 26).
    assert_eq!((rows[2][26], rows[2][27]), (300, 301));
    assert_eq!((rows[6][26], rows[6][27]), (0, 0));
}

/// A `.freq` file of `columns` columns for the two profiles of `write_volume` (rows 0 to
/// 6): the ratio of row `r`, column `c` is `r * 1000 + c` over 10^9.
fn write_freq(base: &Path, columns: usize) {
    let magic = if columns == 26 {
        RPS_MAGIC_NUM
    } else {
        RPS_MAGIC_NUM_28
    };
    let mut freq = vec![magic, 2, 0, 4, 7];
    for row in 0..7 {
        for column in 0..columns {
            freq.push((row * 1000 + column) as i32);
        }
    }
    std::fs::write(base.with_extension("freq"), words(&freq)).unwrap();
}

/// `RpsVolumeFiles::open` of a set-up with composition-based statistics: the `.freq` file opens
/// too, named in its error as `named` says.
fn open_cbs(
    base: &Path,
    program: &str,
    named: FreqNamed<'_>,
) -> Result<RpsVolumeFiles, RpsVolumeFault> {
    RpsVolumeFiles::open_for_in_pool(
        base,
        VolumeNamed::AsRecorded,
        &[3, 2],
        program,
        Some(named),
        None,
        false,
    )
}

#[test]
fn the_freq_rows_have_the_rps_alphabets_stride() {
    let dir = scratch("freq");
    let mut bytes = Vec::new();
    // 28 columns on both sides: rows as written, ÷ 10^9.
    let base = write_volume(&dir, 28, AUX);
    write_freq(&base, 28);
    let files = open_cbs(&base, "RPSBLAST", FreqNamed::Volume).unwrap();
    let rows = files.freq_ratios(4, 2, &mut bytes).unwrap().unwrap();
    let ratios: Vec<_> = rows.collect();
    assert_eq!(ratios.len(), 2);
    assert_eq!(ratios[0][0], 4000.0 / 1e9);
    assert_eq!(ratios[1][27], 5027.0 / 1e9);
    // The next volume is written over these files. (Windows does not write a mapped file.)
    drop(files);
    // A 26-column `.rps` with a 28-column `.freq` reads rows two integers early: row r
    // starts at integer 26 r of the rows (NCBI's drift), and columns 26 and 27 are 0.0.
    let base = write_volume(&dir, 26, AUX);
    write_freq(&base, 28);
    let files = open_cbs(&base, "RPSBLAST", FreqNamed::Volume).unwrap();
    let rows = files.freq_ratios(2, 1, &mut bytes).unwrap().unwrap();
    let ratios: Vec<_> = rows.collect();
    let flat: Vec<i32> = (0..7)
        .flat_map(|row| (0..28).map(move |column| row * 1000 + column))
        .collect();
    assert_eq!(ratios[0][0], f64::from(flat[52]) / 1e9);
    assert_eq!(ratios[0][25], f64::from(flat[77]) / 1e9);
    assert_eq!((ratios[0][26], ratios[0][27]), (0.0, 0.0));
}

/// The frequency-ratio rows as the redo kept them before it read them from the `.freq` bytes: an
/// `f64` copy of the `count` rows from row `start` of the `.freq` file `file`, at the stride of
/// the `.rps` alphabet, zeros after the file's end.
fn copied_freq_rows(file: &[u8], alphabet: usize, start: usize, count: usize) -> Vec<[f64; 28]> {
    let mut out = vec![[0.0; 28]; count];
    for (row, ratios) in out.iter_mut().enumerate() {
        for (column, ratio) in ratios.iter_mut().enumerate().take(alphabet) {
            // The header: magic, number of profiles, three offsets.
            let at = (5 + (start + row) * alphabet + column) * 4;
            let mut value = [0u8; 4];
            if let Some(held) = file.get(at..at + 4) {
                value.copy_from_slice(held);
            }
            *ratio = f64::from(i32::from_le_bytes(value)) / 1_000_000_000.0;
        }
    }
    out
}

/// The redo's matrix information (`PosMatrixInfo`) made from the `.freq` bytes is, bit for bit,
/// the one made from an `f64` copy of the rows: random ratios (some 0, some around the 1e-4 below
/// which a cell keeps the matrix's ratio), a 28-column volume and a 26-column `.rps` with a
/// 28-column `.freq` (its rows two integers early), a profile that reads the row after the rows
/// (zeros after the file's end for the 28-column volume, across that end for the 26-column one),
/// and a short profile after a long one in the same buffer. A wrong stride, scale or padding, and
/// bytes of the longer profile left in the buffer, fail here.
#[test]
fn the_redos_matrix_information_from_the_freq_bytes_is_that_of_the_copied_rows() {
    use crate::core::composition_adjustment::compo_scale::PosMatrixInfo;
    use crate::core::psi::KarlinBlk;
    let sbp = crate::algorithm::pssm_search::in_pssm::score_block(
        crate::config::ScoringMatrix::Blosum62,
        KarlinBlk {
            lambda: 0.267,
            k: 0.041,
            h: 0.14,
        },
    )
    .unwrap();
    let kbp_psi = KarlinBlk {
        lambda: 0.3176,
        k: 0.134,
        h: 0.4012,
    };
    // Marsaglia's xorshift64.
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut random = move |below: u64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state % below
    };
    let dir = scratch("freq-info");
    // Of the 80 profiles of each alphabet, this generator's ratios give a negative mean score or
    // no usable score range (the given block stays), so matrix information, for all 80 of 26
    // columns, and for the 60 of 28 columns that do not read the row after the rows (all zeros
    // there). Three quarters of each are asked for.
    for (alphabet, least) in [(28, 45), (26, 60)] {
        let mut compared = 0;
        for _ in 0..20 {
            let base = write_volume(&dir, alphabet, AUX);
            let mut freq = vec![RPS_MAGIC_NUM_28, 2, 0, 4, 7];
            freq.extend((0..7 * 28).map(|_| match random(8) {
                0 => 0,
                1 => random(200_000) as i32,
                _ => random(100_000_000) as i32,
            }));
            let file = words(&freq);
            std::fs::write(base.with_extension("freq"), &file).unwrap();
            let files = open_cbs(&base, "RPSBLAST", FreqNamed::Volume).unwrap();
            let mut bytes = Vec::new();
            for (start, count) in [(0, 7), (4, 4), (2, 3), (6, 1)] {
                // Letters of NCBIstdaa from A to Y, X among them.
                let query: Vec<u8> = (0..count).map(|_| random(22) as u8 + 1).collect();
                let copied = copied_freq_rows(&file, alphabet, start, count);
                let rows = files.freq_ratios(start, count, &mut bytes).unwrap();
                let rows = rows.unwrap();
                let shown = format!("{alphabet} columns, rows {start} + {count}, {query:?}");
                assert_eq!(rows.len(), count, "{shown}");
                let made = PosMatrixInfo::new(&query, rows, &sbp, 32.0, kbp_psi);
                let copy = PosMatrixInfo::new(&query, copied.iter().copied(), &sbp, 32.0, kbp_psi);
                let bits = |info: PosMatrixInfo| {
                    let ratios = info.start_freq_ratios.iter().flatten();
                    (
                        ratios.map(|ratio| ratio.to_bits()).collect::<Vec<_>>(),
                        info.start_matrix,
                        info.ungapped_lambda.to_bits(),
                        info.gapped_k.to_bits(),
                    )
                };
                // (Both are `None` where the random scores give no Karlin-Altschul parameters.)
                let (made, copy) = (made.map(bits), copy.map(bits));
                assert_eq!(made, copy, "{shown}");
                compared += usize::from(made.is_some());
            }
            // The next volume is written over these files. (Windows does not write a mapped file.)
            drop(files);
        }
        assert!(
            compared >= least,
            "{alphabet} columns: {compared} of 80 profiles had matrix information"
        );
    }
}

#[test]
fn the_score_bound_of_a_profile_sums_its_rows_positive_maxima() {
    let dir = scratch("bounds");
    let base = write_volume(&dir, 28, AUX);
    let files = RpsVolumeFiles::open(&base, &[3, 2]).unwrap();
    // Row r holds r * 100 + c: the maximum of a row is r * 100 + 27. Profile 0 has rows
    // 0..=3 (the last is its sentinel row), profile 1 rows 4..=6.
    let (bounds, too_low) = files.profile_score_bounds(&base).unwrap();
    assert_eq!(bounds, vec![27 + 127 + 227 + 327, 427 + 527 + 627]);
    assert_eq!(too_low, None);
}

/// The sums and the limit against the plain reading of every score, with the score that decides at
/// each place of a row and of the groups that the loops take, for both alphabets of the format.
#[test]
fn the_score_bounds_are_those_of_every_single_score() {
    for alphabet in [26, 28] {
        // Three rows: more than one group of 64 bytes and a rest.
        let mut cells: Vec<i32> = (0..3 * alphabet).map(|cell| cell % 7 * 300 - 900).collect();
        cells[5] = -32768;
        let bytes =
            |cells: &[i32]| -> Vec<u8> { cells.iter().flat_map(|c| c.to_le_bytes()).collect() };
        assert_eq!(score_below_limit(&bytes(&cells)), None);
        for place in 0..cells.len() {
            let kept = cells[place];
            // The limit itself shares its upper half with scores on both sides of it.
            for score in [
                i32::MIN,
                LOWEST_SCORE - 1,
                LOWEST_SCORE,
                LOWEST_SCORE + 1,
                i32::MAX,
            ] {
                cells[place] = score;
                let below = (score < LOWEST_SCORE).then_some(score);
                assert_eq!(score_below_limit(&bytes(&cells)), below, "{place} {score}");
                for row in cells.chunks_exact(alphabet as usize) {
                    let best = row.iter().copied().max().unwrap().max(0);
                    assert_eq!(row_maximum(&bytes(row)), best, "{place} {score}");
                }
            }
            cells[place] = kept;
        }
        assert_eq!(row_maximum(&bytes(&vec![-1; alphabet as usize])), 0);
        // Of two such scores the lower one, not the first.
        (cells[3], cells[40]) = (LOWEST_SCORE - 1, LOWEST_SCORE - 2);
        assert_eq!(score_below_limit(&bytes(&cells)), Some(LOWEST_SCORE - 2));
    }
}

/// A volume of more rows than one read of the file takes (8,192), with a score below the limit in
/// its first and its last row: the lowest score is that of all reads, and the sums go on.
#[test]
fn the_score_bounds_cover_every_read_of_the_file() {
    let dir = scratch("bounds-reads");
    let base = write_volume(&dir, 28, AUX);
    const ROWS: usize = 8196;
    let mut scores = vec![1i32; ROWS * 28];
    scores[0] = LOWEST_SCORE - 2;
    scores[ROWS * 28 - 1] = LOWEST_SCORE - 1;
    let header = [RPS_MAGIC_NUM_28, 2, 0, 4, ROWS as i32];
    let rps = [words(&header), words(&scores)].concat();
    std::fs::write(base.with_extension("rps"), rps).unwrap();
    let files = RpsVolumeFiles::open(&base, &[3, ROWS as u32 - 5]).unwrap();
    let (bounds, too_low) = files.profile_score_bounds(&base).unwrap();
    assert_eq!(bounds, vec![4, ROWS as i64 - 4]);
    assert_eq!(too_low, Some(LOWEST_SCORE - 2));
}

#[test]
fn a_missing_or_bad_freq_file_is_ncbis_error_and_an_empty_or_short_one_is_refused() {
    let dir = scratch("freqerr");
    let base = write_volume(&dir, 28, AUX);
    let shown = base.display().to_string();
    let text = format!(
        "{shown} contains no frequency ratios needed for composition-based statistics.\nPlease disable composition-based statistics when searching against {shown}."
    );
    let ncbi = |text: String| Some(RpsVolumeFault::Files(RpsOpenError::Ncbi(text.into_bytes())));
    let refused = |text: &str| {
        Some(RpsVolumeFault::Files(RpsOpenError::Refused(format!(
            "a profile database whose .freq file {text} is not supported by LOSAT's RPSBLAST"
        ))))
    };
    let open = |program, named| open_cbs(&base, program, named).err();
    assert_eq!(open("RPSBLAST", FreqNamed::Volume), ncbi(text.clone()));
    // An empty `.freq`: NCBI maps nothing and reads its magic number through a null pointer.
    std::fs::write(base.with_extension("freq"), b"").unwrap();
    assert_eq!(
        open("RPSBLAST", FreqNamed::Volume),
        refused("is empty (NCBI BLAST+ crashes on a null mapping)")
    );
    // A file of 1 to 3 bytes reads its magic number with the zeros of its page: `ab` is not
    // NCBI's (its error), `16 1e` is (`0x1e16`), and NCBI reads the rows past the file's end.
    for short in [&b"a"[..], b"ab", b"abc", b"\x17\x1e\x01"] {
        std::fs::write(base.with_extension("freq"), short).unwrap();
        assert_eq!(open("RPSBLAST", FreqNamed::Volume), ncbi(text.clone()));
    }
    for magic in [&b"\x16\x1e"[..], b"\x17\x1e\x00"] {
        std::fs::write(base.with_extension("freq"), magic).unwrap();
        assert_eq!(
            open("RPSBLAST", FreqNamed::Volume),
            refused("is shorter than its rows (NCBI BLAST+ reads past it)")
        );
    }
    std::fs::write(base.with_extension("freq"), words(&[7, 2, 0, 4, 7])).unwrap();
    assert_eq!(open("RPSBLAST", FreqNamed::Volume), ncbi(text));
    // A database of one volume: its `-db` value as given (`RpsVolumeSetup::with_database`).
    assert_eq!(
        open("RPSTBLASTN", FreqNamed::Database(b"./cdd")),
        ncbi("./cdd contains no frequency ratios needed for composition-based statistics.\nPlease disable composition-based statistics when searching against ./cdd.".into())
    );
    write_freq(&base, 28);
    let freq = std::fs::read(base.with_extension("freq")).unwrap();
    std::fs::write(base.with_extension("freq"), &freq[..freq.len() - 4]).unwrap();
    assert!(matches!(
        open("RPSBLAST", FreqNamed::Volume),
        Some(RpsVolumeFault::Files(RpsOpenError::Refused(_)))
    ));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:546-601
/// With composition-based statistics NCBI's set-up maps the `.freq` file right after `.loo` and
/// `.rps`, before the `.aux` values are used (the score block of an `.aux` without a matrix name
/// fails later): a missing or foreign `.freq` is NCBI's error before the `.aux`'s fault and
/// before LOSAT's refusals of the files; without them the `.freq` is not opened.
#[test]
fn the_freq_file_opens_after_the_rps_file_and_before_the_aux_is_read() {
    let dir = scratch("freqorder");
    let base = write_volume(&dir, 28, "");
    let shown = base.display().to_string();
    let freq_error = Some(RpsVolumeFault::Files(RpsOpenError::Ncbi(
        format!(
            "{shown} contains no frequency ratios needed for composition-based statistics.\nPlease disable composition-based statistics when searching against {shown}."
        )
        .into_bytes(),
    )));
    let open = || open_cbs(&base, "RPSBLAST", FreqNamed::Volume).err();
    let open_without = || RpsVolumeFiles::open(&base, &[3, 2]).err();
    // An `.aux` without a matrix name.
    assert_eq!(open(), freq_error);
    assert_eq!(
        RpsVolumeFiles::open_checked(
            &base,
            VolumeNamed::AsRecorded,
            &[3, 2],
            "RPSBLAST",
            Some(FreqNamed::Volume),
            false
        )
        .err(),
        freq_error
    );
    std::fs::write(base.with_extension("freq"), words(&[7, 2, 0, 4, 7])).unwrap();
    assert_eq!(open(), freq_error);
    write_freq(&base, 28);
    assert_eq!(open(), Some(RpsVolumeFault::NoMatrix));
    // An `.aux` that is not NCBI's text (LOSAT's refusal), and `.rps` profiles that LOSAT refuses.
    std::fs::remove_file(base.with_extension("freq")).unwrap();
    std::fs::write(base.with_extension("aux"), "BLOSUM62\n").unwrap();
    assert_eq!(open(), freq_error);
    assert!(matches!(open_without(), Some(RpsOpenError::Refused(_))));
    std::fs::write(base.with_extension("aux"), AUX).unwrap();
    std::fs::write(base.with_extension("rps"), words(&[RPS_MAGIC_NUM_28, 3])).unwrap();
    assert_eq!(open(), freq_error);
    assert!(matches!(open_without(), Some(RpsOpenError::Refused(_))));
    // The `.rps` file's error comes first.
    std::fs::write(base.with_extension("rps"), words(&[7, 2])).unwrap();
    assert_eq!(
        open(),
        Some(RpsVolumeFault::Files(RpsOpenError::Ncbi(format!(
            "RPS BLAST profile file ({shown}.rps) is either corrupt or constructed for an incompatible architecture"
        ).into_bytes())))
    );
}

#[test]
fn ncbis_errors_come_in_ncbis_file_order() {
    let dir = scratch("errors");
    let base = write_volume(&dir, 28, AUX);
    let shown = base.display().to_string();
    let open = || RpsVolumeFiles::open(&base, &[3, 2]).err();
    std::fs::write(base.with_extension("rps"), words(&[7, 2])).unwrap();
    assert_eq!(
        open(),
        Some(RpsOpenError::Ncbi(format!(
            "RPS BLAST profile file ({shown}.rps) is either corrupt or constructed for an incompatible architecture"
        ).into_bytes()))
    );
    std::fs::remove_file(base.with_extension("loo")).unwrap();
    assert_eq!(
        open(),
        Some(RpsOpenError::Ncbi(
            format!("Cannot memory map RPS-BLAST database file: {shown}.loo").into_bytes()
        ))
    );
    std::fs::remove_file(base.with_extension("aux")).unwrap();
    assert_eq!(
        open(),
        Some(RpsOpenError::Ncbi(
            format!("Cannot open RPS-BLAST auxiliary file: {shown}.aux").into_bytes()
        ))
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:255-262
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:594-601
// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:3204-3216
/// Line RL4 item rps-files-not-regular (review 1 of docs-refusals-unreadable-rps-files, F2): a
/// `.loo`, `.rps` or `.freq` that is not a regular file is NCBI's error of a file its map refuses
/// (`CFile::GetLength`): a directory of 0 bytes (an empty one on btrfs), which was refused as a
/// file shorter than its header, and a FIFO, whose `open` waited for a writer. Probe of the review
/// (NCBI BLAST+ 2.17.0, rpsblast): rc 3, "Cannot memory map RPS-BLAST database file: ...loo" for
/// both kinds of `.loo`, the same for a `.rps` of 0 bytes.
#[cfg(unix)]
#[test]
fn a_profile_file_that_is_not_a_regular_file_is_ncbis_error_of_its_map() {
    let dir = scratch("not-regular");
    let base = write_volume(&dir, 28, AUX);
    write_freq(&base, 28);
    let shown = base.display().to_string();
    let open = || RpsVolumeFiles::open(&base, &[3, 2]).err();
    let mmap_error = |extension: &str| {
        Some(RpsOpenError::Ncbi(
            format!("Cannot memory map RPS-BLAST database file: {shown}{extension}").into_bytes(),
        ))
    };
    let moved = |path: &Path| {
        let mut aside = path.as_os_str().to_os_string();
        aside.push(".kept");
        std::fs::rename(path, &aside).unwrap();
        PathBuf::from(aside)
    };
    for extension in [".loo", ".rps"] {
        let path = base.with_extension(&extension[1..]);
        let kept = moved(&path);
        if crate::utils::test_dir::link_a_directory_of_0_bytes(&path) {
            assert_eq!(open(), mmap_error(extension), "{extension} of 0 bytes");
            std::fs::remove_file(&path).unwrap();
        }
        if crate::utils::test_dir::make_fifo(&path) {
            assert_eq!(open(), mmap_error(extension), "FIFO {extension}");
            std::fs::remove_file(&path).unwrap();
        }
        std::fs::rename(&kept, &path).unwrap();
    }
    let freq_error = Some(RpsVolumeFault::Files(RpsOpenError::Ncbi(
        format!(
            "{shown} contains no frequency ratios needed for composition-based statistics.\nPlease disable composition-based statistics when searching against {shown}."
        )
        .into_bytes(),
    )));
    let open_freq = || open_cbs(&base, "RPSBLAST", FreqNamed::Volume).err();
    assert_eq!(open_freq(), None);
    let path = base.with_extension("freq");
    let kept = moved(&path);
    if crate::utils::test_dir::link_a_directory_of_0_bytes(&path) {
        assert_eq!(open_freq(), freq_error);
        std::fs::remove_file(&path).unwrap();
    }
    if crate::utils::test_dir::make_fifo(&path) {
        assert_eq!(open_freq(), freq_error);
        std::fs::remove_file(&path).unwrap();
    }
    std::fs::rename(&kept, &path).unwrap();
    assert_eq!(open_freq(), None);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:255-262
// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5747-5771
/// Line RL4 item rps-files-not-regular (review 1 of PR #2340, L1): a `.loo`, `.rps` or `.freq` of
/// 0 bytes is not opened, as NCBI's `CMemoryFile` does not open it, so one that cannot be opened
/// gives what a readable one gives (the refusal of an empty file), not the error of a file that
/// does not map (for a `.freq`, of a database without frequency ratios).
#[cfg(unix)]
#[test]
fn a_profile_file_of_0_bytes_that_cannot_be_opened_is_an_empty_file() {
    use std::os::unix::fs::PermissionsExt;
    let dir = scratch("empty-unreadable");
    let base = write_volume(&dir, 28, AUX);
    write_freq(&base, 28);
    let open = || RpsVolumeFiles::open(&base, &[3, 2]).err();
    let unreadable = |path: &Path| {
        std::fs::set_permissions(path, std::fs::Permissions::from_mode(0o000)).unwrap();
    };
    let moved = |path: &Path| {
        let mut aside = path.as_os_str().to_os_string();
        aside.push(".kept");
        std::fs::rename(path, &aside).unwrap();
        PathBuf::from(aside)
    };
    for extension in [".loo", ".rps"] {
        let path = base.with_extension(&extension[1..]);
        let kept = moved(&path);
        std::fs::write(&path, []).unwrap();
        let readable = open();
        assert!(
            matches!(readable, Some(RpsOpenError::Refused(_))),
            "{extension}: {readable:?}"
        );
        unreadable(&path);
        assert_eq!(open(), readable, "{extension} of 0 bytes, mode 000");
        std::fs::remove_file(&path).unwrap();
        std::fs::rename(&kept, &path).unwrap();
    }
    let refused = Some(RpsVolumeFault::Files(RpsOpenError::Refused(
        "a profile database whose .freq file is empty (NCBI BLAST+ crashes on a null mapping) is not supported by LOSAT's RPSBLAST".to_string(),
    )));
    let open_freq = || open_cbs(&base, "RPSBLAST", FreqNamed::Volume).err();
    let path = base.with_extension("freq");
    let kept = moved(&path);
    std::fs::write(&path, []).unwrap();
    assert_eq!(open_freq(), refused);
    unreadable(&path);
    assert_eq!(open_freq(), refused);
    std::fs::remove_file(&path).unwrap();
    std::fs::rename(&kept, &path).unwrap();
    assert_eq!(open_freq(), None);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:253-262
// NCBI reference (598d8ae6): c++/src/corelib/ncbifile.cpp:5747-5771
/// Line RL4 item rps-files-not-regular (review 2 of PR #2340, L2): `blastdbcheck -cdd_delta`
/// reads the header of a `.loo` or `.wcounts` of 0 bytes as the searches read their files
/// (`utils::mapped_file::open_regular_file`): it is not opened, so one that cannot be opened gives
/// what a readable one gives (LOSAT's refusal of an empty file; NCBI BLAST+ 2.17.0 crashes,
/// exit status 139, on both), not NCBI's error of a file that does not map, which a file of more
/// bytes that cannot be opened still gives.
#[cfg(unix)]
#[test]
fn blastdbcheck_reads_a_profile_file_of_0_bytes_that_cannot_be_opened_as_an_empty_file() {
    use std::os::unix::fs::PermissionsExt;
    let dir = scratch("cdd-empty-unreadable");
    let sp = crate::seqdb::alias::SearchPath::new(&dir, None, None);
    let base = dir.join("c");
    std::fs::copy(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/blastdbcheck/files/cdd/db.pin"),
        base.with_extension("pin"),
    )
    .unwrap();
    std::fs::write(base.with_extension("aux"), b"").unwrap();
    let read = |extension: &str| match extension {
        ".loo" => read_cdd_rps_header(b"c", &sp, "BLASTDBCHECK"),
        _ => read_cdd_freqs_header(b"c", &sp, CddFreqsKind::Wcounts, 2, "BLASTDBCHECK"),
    };
    let text = |result: RpsHeaderResult| match result {
        Ok(header) => format!("{header:?}"),
        Err(RpsHeaderError::Refused(text)) => text,
        Err(RpsHeaderError::Ncbi(exception)) => String::from_utf8(exception.ncbi_what()).unwrap(),
    };
    let unreadable = |path: &Path| {
        std::fs::set_permissions(path, std::fs::Permissions::from_mode(0o000)).unwrap();
    };
    for extension in [".loo", ".wcounts"] {
        let path = base.with_extension(&extension[1..]);
        std::fs::write(&path, []).unwrap();
        let readable = read(extension);
        assert!(
            matches!(readable, Err(RpsHeaderError::Refused(_))),
            "{extension}: {readable:?}"
        );
        let readable = text(readable);
        unreadable(&path);
        assert_eq!(
            text(read(extension)),
            readable,
            "{extension} of 0 bytes, mode 000"
        );
        std::fs::remove_file(&path).unwrap();
        std::fs::write(&path, RPS_MAGIC_NUM.to_le_bytes()).unwrap();
        unreadable(&path);
        if std::fs::File::open(&path).is_err() {
            let error = read(extension);
            assert!(
                matches!(error, Err(RpsHeaderError::Ncbi(_))),
                "{extension} of 4 bytes, mode 000: {error:?}"
            );
        }
        std::fs::remove_file(&path).unwrap();
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:184-188
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:207-215
/// An `.aux` that is a directory: off Windows its stream opens and its first read fails, so it is
/// an `.aux` of no token, after which `.loo` and `.rps` open (no matrix; probe aux-dir of line
/// RL4, 2026-12-10: NCBI BLAST+ 2.17.0 on Linux writes for it what it writes for an empty
/// `.aux`); on Windows it does not open (NCBI's error, before `.loo`).
#[test]
fn an_aux_that_is_a_directory_has_no_token_where_a_directory_opens() {
    let dir = scratch("aux-dir");
    let base = write_volume(&dir, 28, AUX);
    std::fs::remove_file(base.with_extension("aux")).unwrap();
    std::fs::create_dir(base.with_extension("aux")).unwrap();
    let shown = base.display().to_string();
    let open = || {
        RpsVolumeFiles::open_for_in_pool(
            &base,
            VolumeNamed::AsRecorded,
            &[3, 2],
            "RPSBLAST",
            None,
            None,
            false,
        )
        .err()
    };
    let ncbi = |message: String| {
        Some(RpsVolumeFault::Files(RpsOpenError::Ncbi(
            message.into_bytes(),
        )))
    };
    let aux_error = ncbi(format!("Cannot open RPS-BLAST auxiliary file: {shown}.aux"));
    if cfg!(windows) {
        assert_eq!(open(), aux_error);
    } else {
        assert_eq!(open(), Some(RpsVolumeFault::NoMatrix));
    }
    std::fs::remove_file(base.with_extension("loo")).unwrap();
    if cfg!(windows) {
        assert_eq!(open(), aux_error);
    } else {
        assert_eq!(
            open(),
            ncbi(format!(
                "Cannot memory map RPS-BLAST database file: {shown}.loo"
            ))
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:380-399
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:518-529
#[test]
fn a_volume_of_several_is_named_as_found_again_from_the_current_directory() {
    // NCBI's search of a database of several volumes opens each by its recorded path, which
    // `FindVolumePaths` finds again in the current directory, the search path's first: the
    // errors of its files name the current directory joined to it, `..` removed (and links
    // followed outside Windows). The volume of one volume keeps the recorded path. Unit tests
    // run in the package's directory.
    let base = Path::new("tests/db_search/delta/../delta/deltatest");
    assert!(base.with_extension("rps").is_file(), "run from LOSAT/");
    assert_eq!(
        VolumeNamed::AsRecorded.path(base),
        b"tests/db_search/delta/../delta/deltatest"
    );
    let cwd = std::env::current_dir().unwrap();
    let cwd = if cfg!(windows) {
        cwd
    } else {
        std::fs::canonicalize(cwd).unwrap()
    };
    let found = cwd
        .join("tests")
        .join("db_search")
        .join("delta")
        .join("deltatest");
    assert_eq!(
        VolumeNamed::FoundAgain.path(base),
        crate::utils::os_bytes::path_bytes(&found).into_owned()
    );
}

#[test]
fn inconsistent_files_are_refused() {
    let dir = scratch("refused");
    let base = write_volume(&dir, 28, AUX);
    // `.pin` lengths other than the profiles' columns open: NCBI reads them only in the traceback,
    // where `rps_search::profile` asks each read (series PR, item PS10e).
    let files = RpsVolumeFiles::open(&base, &[3, 3]).unwrap();
    drop(files);
    // A profile without its sentinel row: offsets that do not ascend.
    let rps = std::fs::read(base.with_extension("rps")).unwrap();
    let mut flat = rps.clone();
    flat[12..16].copy_from_slice(&0i32.to_le_bytes());
    std::fs::write(base.with_extension("rps"), &flat).unwrap();
    let Err(RpsOpenError::Refused(text)) = RpsVolumeFiles::open(&base, &[3, 2]) else {
        panic!("offsets that do not ascend are refused");
    };
    assert!(
        text.contains(
            ".rps profile 0 has no rows, not even its sentinel row (its offsets 0 and 0 do not ascend)"
        ),
        "{text}"
    );
    // Offsets that descend (a hand-edited `.rps`): the same text, no row count below 0.
    let mut descending = rps.clone();
    descending[12..16].copy_from_slice(&(-3i32).to_le_bytes());
    std::fs::write(base.with_extension("rps"), &descending).unwrap();
    let Err(RpsOpenError::Refused(text)) = RpsVolumeFiles::open(&base, &[3, 2]) else {
        panic!("offsets that descend are refused");
    };
    assert!(
        text.contains(
            ".rps profile 0 has no rows, not even its sentinel row (its offsets 0 and -3 do not ascend)"
        ),
        "{text}"
    );
    std::fs::write(base.with_extension("rps"), &rps).unwrap();
    // Too few K values.
    std::fs::write(base.with_extension("aux"), AUX.replace("2\n3.9e-02\n", "")).unwrap();
    assert!(matches!(
        RpsVolumeFiles::open(&base, &[3, 2]),
        Err(RpsOpenError::Refused(_))
    ));
    // A .rps cut inside its rows (NCBI crashes).
    let base = write_volume(&dir, 28, AUX);
    let rps = std::fs::read(base.with_extension("rps")).unwrap();
    std::fs::write(base.with_extension("rps"), &rps[..rps.len() - 4]).unwrap();
    assert!(matches!(
        RpsVolumeFiles::open(&base, &[3, 2]),
        Err(RpsOpenError::Refused(_))
    ));
    // Bytes after the last row are not read (NCBI searches the file).
    let mut longer = rps.clone();
    longer.extend_from_slice(&[0x7f; 112]);
    std::fs::write(base.with_extension("rps"), &longer).unwrap();
    let files = RpsVolumeFiles::open(&base, &[3, 2]).unwrap();
    assert_eq!(files.rows().len(), 7);
    // (Windows does not write a mapped file.)
    drop(files);
    // An empty .rps (NCBI crashes).
    let base = write_volume(&dir, 28, AUX);
    std::fs::write(base.with_extension("rps"), b"").unwrap();
    assert!(matches!(
        RpsVolumeFiles::open(&base, &[3, 2]),
        Err(RpsOpenError::Refused(_))
    ));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:294-301, 341-348
/// The magic numbers of `.loo` and `.rps` are read as NCBI reads them through the mapping
/// (`rps_magic`): an empty file is LOSAT's refusal (NCBI crashes), a file of 1 to 3 bytes reads
/// with the zeros of its page (NCBI's magic error, or past the magic number LOSAT's refusal of a
/// file shorter than its header).
#[test]
fn an_empty_loo_or_rps_is_refused_and_a_short_one_reads_its_magic_number_zero_padded() {
    let dir = scratch("shortfiles");
    let base = write_volume(&dir, 28, AUX);
    let shown = base.display().to_string();
    let open = || RpsVolumeFiles::open(&base, &[3, 2]).err();
    let refused = |extension: &str, text: &str| {
        Some(RpsOpenError::Refused(format!(
            "a profile database whose {extension} file {text} is not supported by LOSAT's RPSBLAST"
        )))
    };
    for extension in ["loo", "rps"] {
        let kept = std::fs::read(base.with_extension(extension)).unwrap();
        std::fs::write(base.with_extension(extension), b"").unwrap();
        assert_eq!(
            open(),
            refused(
                &format!(".{extension}"),
                "is empty (NCBI BLAST+ crashes on a null mapping)"
            )
        );
        for short in [&b"a"[..], b"ab", b"abc"] {
            std::fs::write(base.with_extension(extension), short).unwrap();
            assert_eq!(
                open(),
                Some(RpsOpenError::Ncbi(
                    format!(
                        "RPS BLAST profile file ({shown}.{extension}) is either corrupt or constructed for an incompatible architecture"
                    )
                    .into_bytes()
                ))
            );
        }
        std::fs::write(base.with_extension(extension), b"\x17\x1e").unwrap();
        assert_eq!(
            open(),
            refused(
                &format!(".{extension}"),
                "is shorter than its header (NCBI BLAST+ reads past it)"
            )
        );
        std::fs::write(base.with_extension(extension), kept).unwrap();
    }
    assert!(open().is_none());
}

// D6 of PS12s: the files of a volume checked once in the run open again without LOSAT's check of
// the table's hits (`open_checked`): the presence bits are the same, and a hit outside the
// rows, which `open_for` refuses, is not read again.
#[test]
fn files_checked_in_the_run_open_without_the_check_of_the_hits() {
    let dir = scratch("checked");
    let base = write_volume(&dir, 28, AUX);
    let checked = RpsVolumeFiles::open(&base, &[3, 2]).unwrap();
    let reopened = RpsVolumeFiles::open_checked(
        &base,
        VolumeNamed::AsRecorded,
        &[3, 2],
        "RPSBLAST",
        None,
        false,
    )
    .unwrap();
    assert_eq!(reopened.pv(), checked.pv());
    assert_eq!(reopened.rows(), checked.rows());
    drop((checked, reopened));
    // The hit of word 5 at row 99 of 7 (cell 5's first entry, byte 40 + 5 * 16 + 4).
    let mut loo = std::fs::read(base.with_extension("loo")).unwrap();
    loo[124..128].copy_from_slice(&99i32.to_le_bytes());
    std::fs::write(base.with_extension("loo"), &loo).unwrap();
    assert!(matches!(
        RpsVolumeFiles::open(&base, &[3, 2]),
        Err(RpsOpenError::Refused(text)) if text.contains(".loo word 5 names a position")
    ));
    let reopened = RpsVolumeFiles::open_checked(
        &base,
        VolumeNamed::AsRecorded,
        &[3, 2],
        "RPSBLAST",
        None,
        false,
    )
    .unwrap();
    assert_ne!(reopened.pv()[0] & (1 << 5), 0);
    drop(reopened);
    // NCBI's own errors of the files stay: a missing .loo.
    std::fs::remove_file(base.with_extension("loo")).unwrap();
    assert!(matches!(
        RpsVolumeFiles::open_checked(
            &base,
            VolumeNamed::AsRecorded,
            &[3, 2],
            "RPSBLAST",
            None,
            false
        ),
        Err(RpsVolumeFault::Files(RpsOpenError::Ncbi(_)))
    ));
}

/// A volume of two profiles of 140,000 and 100 letters (140,102 rows: 69 buckets, so two groups
/// of `RPS_GROUP_BUCKETS`) whose table holds the given cells' hits (word, hits in the cell's
/// order), the long lists in the overflow array.
fn write_wide_volume(dir: &Path, cell_hits: &[(usize, &[i32])]) -> PathBuf {
    let base = dir.join("wide");
    let (a, b) = (140_000usize, 100usize);
    let mut rps = vec![RPS_MAGIC_NUM_28, 2, 0, (a + 1) as i32, (a + b + 2) as i32];
    rps.extend(std::iter::repeat_n(3i32, (a + b + 2) * 28));
    std::fs::write(base.with_extension("rps"), words(&rps)).unwrap();
    let mut cells = vec![[0i32; 4]; RPS_BACKBONE_SIZE + 1];
    let mut overflow = Vec::new();
    for &(word, hits) in cell_hits {
        let mut cell = [hits.len() as i32, 0, 0, 0];
        if hits.len() as i32 <= RPS_HITS_PER_CELL {
            cell[1..=hits.len()].copy_from_slice(hits);
        } else {
            cell[1] = hits[0];
            cell[2] = (overflow.len() * 4) as i32;
            overflow.extend_from_slice(&hits[1..]);
        }
        cells[word] = cell;
    }
    let mut loo = vec![RPS_MAGIC_NUM_28, 1, 0, 0, 0, 0, 0, 0, 40, 0];
    loo.extend(cells.iter().flatten());
    loo.extend(overflow);
    std::fs::write(base.with_extension("loo"), words(&loo)).unwrap();
    std::fs::write(base.with_extension("aux"), AUX).unwrap();
    base
}

// PS12m: the walk of `check_cells` (`hits_in_rows_and_groups`) and the regroup's test
// (`list_is_grouped`) are one predicate: they agree on random cells, ordered and not, in
// a cell's head and run, with entries in and out of the rows.
#[test]
fn the_check_walk_and_the_regroup_test_agree_on_grouped_cells() {
    let mut state = 12345u64;
    let mut next = move || {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (state >> 33) as u32
    };
    let (mut grouped, mut ungrouped) = (0, 0);
    for case in 0..4_000 {
        let len = 1 + next() as usize % 40;
        let rows = 140_000u32;
        let mut list: Vec<i32> = (0..len).map(|_| 2 + (next() % (rows - 2)) as i32).collect();
        if case % 3 != 0 {
            // Ascending by group (what makeprofiledb writes), the order inside a group free.
            list.sort_by_key(|&entry| entry_group(entry, RPS_GROUP_BUCKETS));
        }
        if case % 11 == 0 {
            list[len / 2] = 1; // a hit outside the rows
        }
        let split = 1.min(len);
        let (head, run) = list.split_at(split);
        let mut walk_ungrouped = false;
        let in_rows = hits_in_rows_and_groups(head, run, rows - 2, &mut walk_ungrouped);
        assert_eq!(in_rows, list.iter().all(|&e| (2..rows as i32).contains(&e)));
        assert_eq!(
            !walk_ungrouped,
            list_is_grouped(head, run, RPS_GROUP_BUCKETS),
            "{list:?}"
        );
        if walk_ungrouped {
            ungrouped += 1;
        } else {
            grouped += 1;
        }
    }
    assert!(grouped > 500 && ungrouped > 500, "{grouped} {ungrouped}");
}

// PS12m: the groups of a cell's hits (entry - 2, per 2,048 rows, per 64 buckets) are
// non-decreasing in every table that makeprofiledb writes; a table that lists a cell otherwise
// is regrouped by a stable sort of the cell (the hits of one group keep their order), the copy
// read in place of the file's cells and overflow array; the other cells, and the cells whose
// buckets are unordered inside a group, are not touched, and grouped files are not copied.
#[test]
fn cells_not_in_groups_of_buckets_are_regrouped_stably() {
    let dir = scratch("regroup");
    const G1: i32 = 2 + 65 * 2048; // the first entry of bucket 65: group 1
                                   // Group 1 is entries from 2 + 64 * 2048 = 131,074.
    let drop_in_cell = [G1 + 5, 10];
    let drop_after_first = [G1 + 5, 10, 20, G1 + 7]; // the drop is between the cell and the run
    let drop_in_run = [10, G1, 20, G1 + 9, 30];
    let grouped = [10, 20, G1];
    let unordered_in_group = [3000, 10, 2500, 40_000, G1, G1 + 1]; // buckets drop, groups do not
    let cells: [(usize, &[i32]); 5] = [
        (5, &drop_in_cell),
        (9, &drop_in_run),
        (11, &grouped),
        (13, &unordered_in_group),
        (15, &drop_after_first),
    ];
    let base = write_wide_volume(&dir, &cells);
    let lengths = [140_000, 100];
    let files = RpsVolumeFiles::open(&base, &lengths).unwrap();
    assert!(files.is_regrouped());
    let (cells, overflow) = (files.cells().unwrap(), files.overflow().unwrap());
    assert_eq!(cells[5], [2, 10, G1 + 5, 0]);
    // The long list: 10 20 30 (group 0), then G1 and G1 + 9 in their order.
    assert_eq!(&cells[9][..2], &[5, 10]);
    let (head, run) = cell_hits(&cells[9], overflow).unwrap();
    assert_eq!((head, run), (&[10][..], &[20, 30, G1, G1 + 9][..]));
    assert_eq!(cells[11], [3, 10, 20, G1]);
    // Unordered buckets inside group 0 stay as they are.
    let (head, run) = cell_hits(&cells[13], overflow).unwrap();
    assert_eq!(
        (head, run),
        (&[3000][..], &[10, 2500, 40_000, G1, G1 + 1][..])
    );
    // The drop between the cell's first hit and the run's first.
    let (head, run) = cell_hits(&cells[15], overflow).unwrap();
    assert_eq!((head, run), (&[10][..], &[20, G1 + 5, G1 + 7][..]));
    // The reopening of a file checked in the run: regrouped when told so, as it was.
    let reopened = RpsVolumeFiles::open_checked(
        &base,
        VolumeNamed::AsRecorded,
        &lengths,
        "RPSBLAST",
        None,
        true,
    )
    .unwrap();
    assert_eq!(reopened.cells(), files.cells());
    assert_eq!(reopened.overflow(), files.overflow());
    let raw = RpsVolumeFiles::open_checked(
        &base,
        VolumeNamed::AsRecorded,
        &lengths,
        "RPSBLAST",
        None,
        false,
    )
    .unwrap();
    assert!(!raw.is_regrouped());
    assert_eq!(raw.cells().unwrap()[5], [2, G1 + 5, 10, 0]);
    drop((files, reopened, raw));
    // A table whose cells are grouped (a bucket drop inside a group is not a drop) is read in place.
    let cells: [(usize, &[i32]); 2] = [
        (9, &[10, 20, 3000, 2500, 40_000]),
        (13, &unordered_in_group),
    ];
    let base = write_wide_volume(&dir, &cells);
    let files = RpsVolumeFiles::open(&base, &lengths).unwrap();
    assert!(!files.is_regrouped());
    assert_eq!(files.cells().unwrap()[9][1], 10);
}

// The sort of one cell: stable, so a group's hits keep the order they had, and idempotent on
// a grouped list; the regrouping works at any group size.
#[test]
fn a_cells_hits_are_sorted_by_group_and_keep_their_order_inside_one() {
    // Buckets (entry - 2) / 2048: 2, 0, 1, 0, 2, 1, 0.
    let original = [5000, 12, 2100, 30, 5001, 2050, 20];
    for (group_buckets, sorted) in [
        (1, [12, 30, 20, 2100, 2050, 5000, 5001]),
        (2, [12, 2100, 30, 2050, 20, 5000, 5001]),
    ] {
        let mut hits = original;
        assert!(!list_is_grouped(&hits[..1], &hits[1..], group_buckets));
        regroup_cell(&mut hits, group_buckets);
        assert_eq!(hits, sorted, "{group_buckets} buckets a group");
        assert!(list_is_grouped(&hits[..1], &hits[1..], group_buckets));
        let again = hits;
        regroup_cell(&mut hits, group_buckets);
        assert_eq!(hits, again);
    }
    assert_eq!(q_off_bucket(entry_q_off(2)), 0);
    assert_eq!(q_off_bucket(entry_q_off(2049)), 0);
    assert_eq!(q_off_bucket(entry_q_off(2050)), 1);
    assert_eq!(entry_group(2 + 64 * 2048, 64), 1);
    assert_eq!(entry_group(1 + 64 * 2048, 64), 0);
}

#[test]
fn buffered_loo_check_matches_mapped_check_for_grouped_ungrouped_and_bad_entries() {
    const G1: i32 = 2 + 64 * 2048;
    let dir = scratch("buffered_check");
    let lengths = [140_000u32, 100];
    let grouped_cells: [(usize, &[i32]); 2] = [
        (3, &[10, 20, 30, 40, 50]),
        (9, &[10, 20, 3000, 2500, 40_000]),
    ];
    let base_grouped = write_wide_volume(&dir, &grouped_cells);
    let mapped = RpsVolumeFiles::open_for_in_pool(
        &base_grouped,
        VolumeNamed::AsRecorded,
        &lengths,
        "RPSBLAST",
        None,
        None,
        false,
    )
    .unwrap();
    let buffered = RpsVolumeFiles::open_for_in_pool(
        &base_grouped,
        VolumeNamed::AsRecorded,
        &lengths,
        "DELTABLAST",
        None,
        None,
        true,
    )
    .unwrap();
    assert_eq!(buffered.pv(), mapped.pv());
    assert_eq!(buffered.is_regrouped(), mapped.is_regrouped());
    assert!(!buffered.is_regrouped());
    // Windows refuses to write a file that a mapping holds (os error 1224): the volumes are
    // dropped before the files are written again.
    drop((mapped, buffered));

    let ungrouped_cells: [(usize, &[i32]); 2] =
        [(5, &[G1 + 5, 10]), (11, &[10, G1 + 5, 20, G1 + 7])];
    let base_ungrouped = write_wide_volume(&dir, &ungrouped_cells);
    let mapped_u = RpsVolumeFiles::open_for_in_pool(
        &base_ungrouped,
        VolumeNamed::AsRecorded,
        &lengths,
        "RPSBLAST",
        None,
        None,
        false,
    )
    .unwrap();
    let buffered_u = RpsVolumeFiles::open_for_in_pool(
        &base_ungrouped,
        VolumeNamed::AsRecorded,
        &lengths,
        "DELTABLAST",
        None,
        None,
        true,
    )
    .unwrap();
    assert_eq!(buffered_u.pv(), mapped_u.pv());
    assert!(buffered_u.is_regrouped());
    assert_eq!(buffered_u.cells(), mapped_u.cells());
    assert_eq!(buffered_u.overflow(), mapped_u.overflow());
    drop((mapped_u, buffered_u));

    let bad_cells: [(usize, &[i32]); 1] = [(7, &[10, 20, 30, 300_000])];
    let base_bad = write_wide_volume(&dir, &bad_cells);
    let err_m = RpsVolumeFiles::open_for_in_pool(
        &base_bad,
        VolumeNamed::AsRecorded,
        &lengths,
        "DELTABLAST",
        None,
        None,
        false,
    )
    .err()
    .unwrap();
    let err_b = RpsVolumeFiles::open_for_in_pool(
        &base_bad,
        VolumeNamed::AsRecorded,
        &lengths,
        "DELTABLAST",
        None,
        None,
        true,
    )
    .err()
    .unwrap();
    assert_eq!(err_b, err_m);
}

#[test]
fn cdd_header_readers_match_ncbi_exceptions_zero_page_and_refusals() {
    let dir = crate::utils::test_dir::TempDir::unique("cdd-headers");
    let sp = crate::seqdb::alias::SearchPath::new(&dir, None, None);
    let base = dir.join("c");
    // Minimal protein volume index so `resolve_rps_volume` finds `c.pin`.
    std::fs::copy(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/blastdbcheck/files/cdd/db.pin"),
        base.with_extension("pin"),
    )
    .unwrap();
    let read_rps = || read_cdd_rps_header(b"c", &sp, "BLASTDBCHECK");
    let assert_ncbi = |res: RpsHeaderResult, parts: &[&str]| {
        let RpsHeaderError::Ncbi(exc) = res.unwrap_err() else {
            panic!("expected Ncbi error for {parts:?}");
        };
        let text = String::from_utf8(exc.ncbi_what()).unwrap();
        for part in parts {
            assert!(text.contains(part), "missing {part:?} in:\n{text}");
        }
    };
    const PROFILE_FILE_PREFIX: &str = "RPS BLAST profile file (";

    // Missing `.aux` fails at rps_aux.cpp:186.
    assert_ncbi(
        read_rps(),
        &[
            "rps_aux.cpp\", line 186",
            "Cannot open RPS-BLAST auxiliary file: ",
        ],
    );

    // Empty `.aux` is accepted by `read_cdd_rps_header`; missing `.loo` chains mmap error.
    std::fs::write(base.with_extension("aux"), b"").unwrap();
    assert_ncbi(
        read_rps(),
        &["ncbifile.cpp\", line 5754", "rps_aux.cpp\", line 259"],
    );

    // 0-byte `.loo` is refused (NCBI crashes dereferencing NULL mmap), in the words of the
    // searches' refusal (`rps_magic`, the one reader of the RPS files' magic numbers).
    let empty = |ext: &str| {
        format!(
            "a profile database whose {ext} file is empty (NCBI BLAST+ crashes on a null mapping) is not supported by LOSAT's BLASTDBCHECK"
        )
    };
    std::fs::write(base.with_extension("loo"), b"").unwrap();
    assert!(matches!(read_rps(), Err(RpsHeaderError::Refused(text)) if text == empty(".loo")));

    // 2-byte `.loo` reads zeros from the first 4 KiB page and fails magic check.
    std::fs::write(base.with_extension("loo"), b"\x01\x02").unwrap();
    assert_ncbi(
        read_rps(),
        &[
            "rps_aux.cpp\", line 298",
            PROFILE_FILE_PREFIX,
            ".loo) is either corrupt or constructed for an incompatible architecture",
        ],
    );

    // Valid `.loo` + valid `.rps` (2 profiles, offsets [10, 20]).
    let mut rps = Vec::new();
    rps.extend_from_slice(&RPS_MAGIC_NUM.to_le_bytes());
    rps.extend_from_slice(&2i32.to_le_bytes());
    rps.extend_from_slice(&10i32.to_le_bytes());
    rps.extend_from_slice(&20i32.to_le_bytes());
    std::fs::write(base.with_extension("loo"), RPS_MAGIC_NUM.to_le_bytes()).unwrap();
    std::fs::write(base.with_extension("rps"), &rps).unwrap();
    let hdr = read_rps().unwrap();
    assert_eq!(hdr.magic, RPS_MAGIC_NUM);
    assert_eq!(hdr.num_profiles, 2);
    assert_eq!(hdr.offsets, vec![10, 20]);

    // Missing `.freq` rethrows at rps_aux.cpp:601; bad `.wcounts` magic uses profile-file message.
    assert_ncbi(
        read_cdd_freqs_header(b"c", &sp, CddFreqsKind::Freq, 2, "BLASTDBCHECK"),
        &[
            "rps_aux.cpp\", line 601",
            "contains no frequency ratios needed for composition-based statistics",
        ],
    );

    // An empty `.freq` is the same refusal; its first 2 bytes of NCBI's magic number read the
    // zeros of the page (no profiles, zero offsets), as NCBI's blastdbcheck does (row `c_freq2`).
    std::fs::write(base.with_extension("freq"), b"").unwrap();
    assert!(matches!(
        read_cdd_freqs_header(b"c", &sp, CddFreqsKind::Freq, 2, "BLASTDBCHECK"),
        Err(RpsHeaderError::Refused(text)) if text == empty(".freq")
    ));
    std::fs::write(
        base.with_extension("freq"),
        &RPS_MAGIC_NUM.to_le_bytes()[..2],
    )
    .unwrap();
    let freq_hdr = read_cdd_freqs_header(b"c", &sp, CddFreqsKind::Freq, 2, "BLASTDBCHECK").unwrap();
    assert_eq!(
        (freq_hdr.magic, freq_hdr.num_profiles, freq_hdr.offsets),
        (RPS_MAGIC_NUM, 0, vec![0, 0])
    );

    std::fs::write(base.with_extension("wcounts"), b"\x01\x02").unwrap();
    assert_ncbi(
        read_cdd_freqs_header(b"c", &sp, CddFreqsKind::Wcounts, 2, "BLASTDBCHECK"),
        &[
            "rps_aux.cpp\", line 395",
            PROFILE_FILE_PREFIX,
            ".wcounts) is either corrupt or constructed for an incompatible architecture",
        ],
    );

    // Valid `.obsr` with magic 28 reads num_profiles without reading offsets.
    let mut obsr = Vec::new();
    obsr.extend_from_slice(&RPS_MAGIC_NUM_28.to_le_bytes());
    obsr.extend_from_slice(&2i32.to_le_bytes());
    std::fs::write(base.with_extension("obsr"), &obsr).unwrap();
    let obsr_hdr = read_cdd_freqs_header(b"c", &sp, CddFreqsKind::Obsr, 2, "BLASTDBCHECK").unwrap();
    assert_eq!(obsr_hdr.magic, RPS_MAGIC_NUM_28);
    assert_eq!(obsr_hdr.num_profiles, 2);
    assert!(obsr_hdr.offsets.is_empty());

    // `.wcounts` whose requested offset table passes the 4 KiB page is refused.
    std::fs::write(base.with_extension("wcounts"), &rps).unwrap();
    assert!(matches!(
        read_cdd_freqs_header(b"c", &sp, CddFreqsKind::Wcounts, 2000, "BLASTDBCHECK"),
        Err(RpsHeaderError::Refused(_))
    ));
}
