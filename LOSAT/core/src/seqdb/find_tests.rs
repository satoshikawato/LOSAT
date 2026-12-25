use super::*;

fn found(name: &str, seqtype: SeqType) -> FoundDb {
    FoundDb {
        quoted: format!("\"{name}\"").into_bytes(),
        seqtype,
    }
}

#[test]
fn the_list_sorts_on_the_quoted_names() {
    let mut dbs = [
        found("d/a!", SeqType::Nucleotide),
        found("d/zz", SeqType::Protein),
        found("d/x.00", SeqType::Protein),
        found("d/a b", SeqType::Protein),
        found("d/x", SeqType::Protein),
        found("d/zz", SeqType::Nucleotide),
        found("d/.h", SeqType::Protein),
    ];
    let rank = |seqtype: SeqType| matches!(seqtype, SeqType::Nucleotide) as u8;
    dbs.sort_by(|a, b| {
        a.quoted
            .cmp(&b.quoted)
            .then(rank(a.seqtype).cmp(&rank(b.seqtype)))
    });
    let names: Vec<String> = dbs
        .iter()
        .map(|db| String::from_utf8(db.file_name()).unwrap())
        .collect();
    assert_eq!(
        names,
        ["d/.h", "d/a b", "d/a!", "d/x", "d/x.00", "d/zz", "d/zz"]
    );
    assert_eq!(dbs[5].seqtype, SeqType::Protein);
}

#[test]
fn a_dblist_name_removes_every_name_that_holds_it() {
    assert!(contains(b"\"db/p5\"", b"\"db/p5\""));
    assert!(!contains(b"\"db/p5n\"", b"\"db/p5\""));
    assert!(!contains(b"\"db/j/lst/p5\"", b"\"p5\""));
    assert!(contains(b"\"db/n55\"", b"n5"));
    assert!(contains(b"\"db/s18mv.00\"", b"s18mv.00"));
}

/// The `CDir` of the directory drops its trailing separators, so the names have one separator
/// after it (review F2 of row RG-D2b: NCBI `"sub/bad"` for `-dir sub//`), the platform's
/// (`CDir::GetEntriesPtr`: `AddTrailingPathSeparator`; `ncbi_platform_path`).
#[test]
fn the_directory_loses_its_trailing_separators() {
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../tests/fixtures/blastdb_aliastool/in"
    );
    let names = |given: &str| -> Vec<Vec<u8>> {
        find_blast_dbs(given.as_bytes(), "prot", false, false, None)
            .iter()
            .map(FoundDb::file_name)
            .collect()
    };
    let plain = names(dir);
    let p5 = crate::utils::test_dir::ncbi_platform_path("/p5");
    assert!(plain.contains(&format!("{dir}{p5}").into_bytes()));
    assert_eq!(names(&format!("{dir}//")), plain);
    assert_eq!(names(&format!("{dir}///")), plain);
}
