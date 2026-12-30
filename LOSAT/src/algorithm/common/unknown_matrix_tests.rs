use super::*;

/// BLOSUM62's scores as a matrix file, without the letter J (`fix-idmx/probe/bm/MYMAT` of line
/// WQA's log, which NCBI BLAST+ 2.17.0 read in the probes of row D35-E1-IDMX).
const BLOSUM62_FILE: &str = include_str!("../../../tests/fixtures/unlisted_matrix/MYMAT");
/// A matrix file whose scores are all 1.
const ALL_1_FILE: &str = include_str!("../../../tests/fixtures/unlisted_matrix/ALL1");

fn read(text: &str) -> Result<BlockScores, &'static [u8]> {
    BlockScores::read(text.as_bytes())
}

/// Whether the context of the letters `letters` is valid.
fn valid(scores: &BlockScores, letters: &str) -> bool {
    let mut sequence = vec![0];
    sequence.extend(letters.bytes().map(aa_char_to_ncbistdaa));
    sequence.push(0);
    scores.is_valid_context(&sequence, letters.len())
}

/// NCBISTDAA of the letter J.
const J: u8 = 27;
const PROTEIN: &str = "MKVLAAGIVGLLLAQWERTYIPASDFGHKLCVNM";

#[test]
fn a_matrix_file_gives_its_scores() {
    let scores = read(BLOSUM62_FILE).unwrap();
    for a in 0..BLASTAA_SIZE as u8 {
        for b in 0..BLASTAA_SIZE as u8 {
            // The file has no J; U has the scores of C and O those of X, as in the tables.
            let expected = if [a, b].contains(&J) {
                BLAST_SCORE_MIN
            } else {
                protein_score(ScoringMatrix::Blosum62, a, b)
            };
            assert_eq!(scores.0[a as usize][b as usize], expected, "{a} {b}");
        }
    }
}

// NCBI BLAST+ 2.17.0 (probes of row D35-E1-IDMX): "Unknown error code 2" for the empty file, text,
// a cell that is not a number, a row too long and a last line without its newline.
#[test]
fn another_file_has_the_status_of_ncbis_reader() {
    let bad_cell = BLOSUM62_FILE.replacen(" 6 ", " zz ", 1);
    let long_row = BLOSUM62_FILE.replacen("\nR", " 5\nR", 1);
    assert!(bad_cell != BLOSUM62_FILE && long_row != BLOSUM62_FILE);
    let long_line = format!("#{}\n{BLOSUM62_FILE}", "x".repeat(513));
    let many_columns = format!("{}\nA 1\nR 1\n", "A ".repeat(29));
    for text in [
        "",
        "this is not a matrix\nat all\n",
        &bad_cell,
        &long_row,
        BLOSUM62_FILE.trim_end(),
        &long_line,
        &many_columns,
        "A\nA 1\nR 1\n",
        "A R\nA 1 1\n",
        "A R\nA\nR 1\n",
        "A R\nA 40000 1\nR 1 1\n",
        "A R\nA 1 1\nR 1 \0\n",
        "A R\n\u{e9} 1 1\nR 1 1\n",
    ] {
        assert_eq!(read(text), Err(NOT_A_MATRIX), "{text:?}");
    }
}

#[test]
fn the_reader_takes_what_ncbis_takes() {
    let text = "# a comment\n\n a\tr # more\nA 1.5 -1.5\r\n\nr na 4abc\nC 0x10\n";
    let scores = read(text).unwrap();
    let at = |a: u8, b: u8| scores.0[a as usize][b as usize];
    let (a, r, c) = (1, 16, ncbistdaa::C);
    assert_eq!((at(a, a), at(a, r)), (2, -2));
    assert_eq!((at(r, a), at(r, r)), (BLAST_SCORE_MIN, 4));
    assert_eq!((at(c, a), at(ncbistdaa::U, a)), (16, 16));
    assert_eq!(at(c, r), BLAST_SCORE_MIN);
    let comment = format!("#{}\n{BLOSUM62_FILE}", "x".repeat(512));
    assert_eq!(read(&comment), read(BLOSUM62_FILE));
}

// NCBI BLAST+ 2.17.0 (the same probes): a query of `X`, or of `*`, has no valid context; `BZ` has
// one with BLOSUM62's scores and none with IDENTITY's; no query has one where every score is 1.
#[test]
fn the_scores_decide_whether_a_context_is_valid() {
    let file = read(BLOSUM62_FILE).unwrap();
    let identity = BlockScores::identity();
    let all_1 = read(ALL_1_FILE).unwrap();
    for (letters, by_file, by_identity) in [
        (PROTEIN, true, true),
        ("BZBZBZBZBZ", true, false),
        ("XXXXXXXXXX", false, false),
        ("**********", false, false),
        ("", false, false),
    ] {
        assert_eq!(valid(&file, letters), by_file, "{letters:?} file");
        assert_eq!(valid(&identity, letters), by_identity, "{letters:?} name");
        assert!(!valid(&all_1, letters), "{letters:?} all 1");
    }
}

#[test]
fn the_rule_of_a_batch() {
    let fixture = |name: &str| {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/unlisted_matrix")
            .join(name)
    };
    let (matrix, text, none) = (fixture("MYMAT"), fixture("TEXTF"), fixture("no_such_file"));
    let error_at = |compressed_word, name: &str, file: Option<&Path>, answer: Option<bool>| {
        batch_error(
            NamedMatrix {
                name: name.as_bytes(),
                file,
                compressed_word,
                program: "TBLASTX",
            },
            |_| Ok(answer.expect("the contexts are not asked for")),
            [vec![], vec!["Sequence contains no data".to_owned()]],
        )
        .map(|error| error.to_string())
    };
    let error = |name: &str, file, answer| error_at(None, name, file, answer);
    assert_eq!(error("pam30", None, None), None);
    for (name, file, status) in [
        ("FOO", None, -1),
        ("MYMAT", Some(&*none), -1),
        ("TEXTF", Some(&*text), 2),
    ] {
        let message = error(name, file, None).unwrap();
        assert_eq!(
            message
                .matches(&format!("Error: Unknown error code {status} "))
                .count(),
            2,
            "{name}: {message}"
        );
        assert!(
            message.contains("Warning: Sequence contains no data"),
            "{name}: {message}"
        );
    }
    for (name, file, text) in [
        ("identityx", None, "-matrix identityx is read as IDENTITY"),
        (
            "mymat",
            Some(&*matrix),
            "-matrix mymat is not a matrix of NCBI BLAST+'s tables",
        ),
    ] {
        assert_eq!(error(name, file, Some(false)), None, "{name}");
        let refusal = error(name, file, Some(true)).unwrap();
        assert!(
            refusal.starts_with(text) && refusal.ends_with("not supported by LOSAT's TBLASTX"),
            "{name}: {refusal}"
        );
        // The compressed lookup table, on which NCBI crashes without a valid context too.
        let refusal = error_at(Some(5), name, file, Some(false)).unwrap();
        assert_eq!(
            refusal,
            format!("-matrix {name} with the compressed lookup table (-word_size 5), with which NCBI BLAST+'s tblastx crashes, is not supported by LOSAT's TBLASTX")
        );
        let refusal = error_at(Some(5), name, file, Some(true)).unwrap();
        assert!(refusal.starts_with(text), "{name}: {refusal}");
    }
    assert_eq!(error_at(Some(5), "pam30", None, None), None);
    let message = error_at(Some(5), "FOO", None, None).unwrap();
    assert!(message.contains("Unknown error code -1"), "{message}");
}
