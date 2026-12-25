// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:272-320
use super::*;

#[test]
fn word_index_replaced_file_loses_coverage_even_at_same_length() {
    use std::fs;
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db");
    let name = format!(
        "losat-index-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    );
    let tmp = std::env::temp_dir().join(name);
    fs::create_dir(&tmp).unwrap();
    for ext in ["pin", "phr", "psq"] {
        fs::copy(source.join(format!("prot_v4.{ext}")), tmp.join(format!("db.{ext}"))).unwrap();
    }
    let base = tmp.join("db");
    let open = || SeqDb::open(base.to_str().unwrap(), SeqType::Protein).unwrap().word_index;
    with_database_word_index(|| {
        let first = open();
        assert!(Arc::ptr_eq(&first, &open()));
        for ext in ["psq", "pin"] {
            let previous = open();
            let path = tmp.join(format!("db.{ext}"));
            fs::copy(&path, tmp.join("replacement")).unwrap();
            fs::rename(tmp.join("replacement"), path).unwrap();
            assert!(!Arc::ptr_eq(&previous, &open()));
        }
    });
    fs::remove_dir_all(tmp).unwrap();
}
