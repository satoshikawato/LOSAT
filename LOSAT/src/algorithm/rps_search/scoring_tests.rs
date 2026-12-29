use super::*;

fn named(name: &str, costs: (i32, i32)) -> std::result::Result<RpsScoring, ScoreBlockErrors> {
    RpsScoring::named(name.as_bytes(), costs, &MatrixSearch::default(), "RPSBLAST").unwrap()
}

fn text(errors: ScoreBlockErrors) -> String {
    String::from_utf8(errors.join(&b"|"[..])).unwrap()
}

// NCBI BLAST+ 2.17.0 (probe T10, T11, T13, T19 of rps-other-matrix-databases).
#[test]
fn an_aux_names_its_scoring_or_ncbis_errors() {
    for (name, matrix, costs) in [
        ("BLOSUM62", ScoringMatrix::Blosum62, (11, 1)),
        ("BLOSUM62", ScoringMatrix::Blosum62, (32767, 32767)),
        ("BLOSUM45", ScoringMatrix::Blosum45, (14, 2)),
        ("blosum45", ScoringMatrix::Blosum45, (14, 2)),
        ("PAM250", ScoringMatrix::Pam250, (14, 2)),
    ] {
        let scoring = named(name, costs).unwrap();
        assert_eq!(scoring.name, name);
        assert_eq!(scoring.spec.matrix, matrix);
        assert_eq!((scoring.spec.gap_open, scoring.spec.gap_extend), costs);
    }
    for name in ["FOO", "PAM120", "BLOSUM62_20"] {
        assert_eq!(
            text(named(name, (3, 3)).unwrap_err()),
            "Unknown error code -1"
        );
    }
    let row = |costs: &str| format!("Gap existence and extension values of {costs} are supported");
    let expected = [
        row("10 and 1"),
        row("10 and 2"),
        row("11 and 1"),
        row("11 and 2"),
        row("12 and 1"),
        row("13 and 1"),
        "Gap existence and extension values of 3 and 3 not supported for BLOSUM62".to_string(),
        row("32767 and 32767"),
        row("6 and 2"),
        row("7 and 2"),
        row("8 and 2"),
        row("9 and 1"),
        row("9 and 2"),
    ];
    assert_eq!(
        text(named("BLOSUM62", (3, 3)).unwrap_err()),
        expected.join("|")
    );
    assert_eq!(named("blosum62", (3, 3)), named("BLOSUM62", (3, 3)));
    for costs in [(15, 2), (11, 1)] {
        assert!(
            RpsScoring::named(b"IDENTITY", costs, &MatrixSearch::default(), "RPSBLAST").is_err()
        );
    }
    assert_eq!(named("identityx", (15, 2)), named("IDENTITYX", (15, 2)));
    assert_eq!(
        text(named("IDENTITYX", (15, 2)).unwrap_err()),
        "BLOSUM45 is a supported matrix|BLOSUM50 is a supported matrix|BLOSUM62 is a supported matrix|BLOSUM80 is a supported matrix|BLOSUM90 is a supported matrix|IDENTITY is a supported matrix|IDENTITYX is not a supported matrix|PAM250 is a supported matrix|PAM30 is a supported matrix|PAM70 is a supported matrix"
    );
}

#[test]
fn the_head_of_an_aux_gives_the_runs_scoring() {
    let of = |head: &str| RpsScoring::of_head(head.as_bytes(), "RPSBLAST").map(|s| s.name);
    assert_eq!(of("PAM30\n9\n1\n0.0"), Some("PAM30".to_string()));
    // A head that ends inside a value may cut it.
    assert_eq!(of("PAM30\n9\n1"), None);
    assert_eq!(of("PAM30\n9"), None);
    assert_eq!(of("FOO\n9\n1\n"), None);
    assert_eq!(of("BLOSUM62\n3\n3\n"), None);
    assert_eq!(of(""), None);
}

// NCBI reads the file and its search then fails, with other messages (probe `xrt.unk.mat`).
#[test]
fn an_unknown_name_with_a_matrix_file_is_refused() {
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-rps-scoring-blastmat-{}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("FOO"), "").unwrap();
    let search = MatrixSearch::of_blastmat(&dir);
    let refusal = RpsScoring::named(b"foo", (11, 1), &search, "RPSBLAST").unwrap_err();
    let text = refusal.to_string();
    assert!(
        text.starts_with("the profile database's .aux names the matrix foo,"),
        "{text}"
    );
    assert!(
        text.ends_with("this is not supported by LOSAT's RPSBLAST"),
        "{text}"
    );
    assert_eq!(
        RpsScoring::named(b"BAR", (11, 1), &search, "RPSBLAST").unwrap(),
        Err(vec![UNKNOWN_MATRIX.to_vec()])
    );
    let _ = std::fs::remove_dir_all(&dir);
}
