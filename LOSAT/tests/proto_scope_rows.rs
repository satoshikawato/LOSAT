//! Prototype of line RG-ID: runs the rows of `tests/proto_scope/ids.txt` three ways
//! (`tests/proto_scope/run.py`) and leaves the table in `tests/proto_scope/rows.tsv`.

#[test]
#[ignore = "a measurement of the prototype"]
fn rows() {
    let root = env!("CARGO_MANIFEST_DIR");
    let at = |name: &str| format!("{root}/tests/proto_scope/{name}");
    // A step's own rows, not committed.
    let own = std::path::Path::new(&at("ids_own.txt")).exists();
    let ids = if own { "ids_own.txt" } else { "ids.txt" };
    let status = std::process::Command::new("python3")
        .args([&at("run.py"), root, env!("CARGO_BIN_EXE_losat")])
        .args([at(ids), at("rows.tsv")])
        .status()
        .unwrap();
    assert!(status.success());
}
