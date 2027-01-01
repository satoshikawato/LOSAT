//! The loading of the MegaBLAST index of a database that the fuzz targets (`LOSAT/fuzz`, through
//! `crate::fuzz_entry`) and a test share. Compiled for tests and under `cfg(losat_fuzz)`, never in a
//! build of the product. No NCBI counterpart: test plumbing.

use super::*;
use crate::read_trace_tests::Trace;

/// `blastn -use_index true` of the database `name` up to its search: the super header and the headers
/// of the index volumes of a new-style index, then, as an old-style index, the volumes themselves.
pub(crate) fn load_index(name: &Path, trace: &mut Trace) {
    let name = name.to_str().unwrap();
    let database = BlastnDatabase::open(name, &Default::default()).expect("an intact database");
    for old_style in [false, true] {
        let mut loader = Loader {
            database: &database,
            posts: Vec::new(),
            text_mode: LineEnds::HOST,
        };
        match loader.db_index_init(name.as_bytes(), old_style, 28) {
            Init::NotUsed(text) => trace.note(&text),
            Init::Refused(what) => trace.note(&what),
            Init::Used(loaded) => match loaded.into_index(&database) {
                Ok(index) => {
                    trace.opened += 1;
                    trace.note(&index);
                }
                Err(why) => trace.note(&why),
            },
        }
    }
}

#[test]
fn an_intact_index_loads_in_both_styles() {
    let dir = crate::utils::test_dir::TempDir::unique("mb-index-exercise");
    let from = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db");
    let stem = crate::dbindex::exercise_tests::STEM;
    crate::seqdb::damaged_files_tests::copy_fixtures(&dir, &from, &[stem]);
    for (_, files) in crate::dbindex::exercise_tests::index_files() {
        for (file, bytes) in files {
            std::fs::write(dir.join(file), bytes).unwrap();
        }
        let mut trace = Trace::default();
        load_index(&dir.join(stem), &mut trace);
        assert_eq!(trace.opened, 2);
    }
}
