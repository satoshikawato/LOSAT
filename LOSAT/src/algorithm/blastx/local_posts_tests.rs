//! The starts of documents that wait in a call's writers (`NcbiOstream::begin`) and its posts
//! (`Posts`).

use super::*;
use crate::api::local_blast::OutputSink;
use crate::cli::NcbiOstream;

/// What two documents and a table between them hold after `run`, which has the writers and the
/// posts.
fn outputs(
    run: impl FnOnce(&RefCell<Vec<NcbiOstream<'_>>>, &mut dyn Write) -> io::Result<()>,
) -> [String; 3] {
    let mut bytes: [Vec<u8>; 3] = Default::default();
    {
        let mut sinks = bytes.each_mut().map(|bytes| OutputSink::Writer(bytes));
        let mut writers: Vec<_> = sinks
            .iter_mut()
            .map(|sink| NcbiOstream::sink(sink).unwrap())
            .collect();
        writers[0].begin(b"start 0".to_vec()).unwrap();
        writers[2].begin(b"start 2".to_vec()).unwrap();
        let writers = RefCell::new(writers);
        let mut posts = Posts {
            writers: &writers,
            diagnostics: &mut Vec::new(),
        };
        run(&writers, &mut posts).unwrap();
    }
    bytes.map(|bytes| String::from_utf8(bytes).unwrap())
}

/// A text between the reports writes the starts that wait, an empty one none; one of a format's
/// own report, which flushes its writer first, that format's alone; and a format that a refusal
/// ended has none to write.
#[test]
fn a_post_writes_the_starts_of_the_formats_that_make_it() {
    let posted = outputs(|_, posts| posts.write_all(b"text"));
    assert_eq!(posted, ["start 0", "", "start 2"]);
    let own = outputs(|writers, posts| {
        let mut writers = writers.borrow_mut();
        writers[2].flush()?;
        posts.write_all(b"text")
    });
    assert_eq!(own, ["", "", "start 2"]);
    let empty = outputs(|_, posts| {
        posts.write_all(b"")?;
        posts.flush()
    });
    assert_eq!(empty, ["", "", ""]);
    let report = outputs(|writers, _| {
        let mut writers = writers.borrow_mut();
        writers[0].write_all(b"")?;
        writers[2].write_all(b" report")
    });
    assert_eq!(report, ["", "", "start 2 report"]);
    let ended = outputs(|writers, posts| {
        writers.borrow_mut()[0].lose_start();
        writers.borrow_mut()[2].release()?;
        posts.write_all(b"text")
    });
    assert_eq!(ended, ["", "", "start 2"]);
}
