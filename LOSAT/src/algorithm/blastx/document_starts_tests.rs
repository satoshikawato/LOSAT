use super::*;
use crate::api::local_blast::OutputSink;

/// What two documents and a table hold after `run`, the third format a file where `file`.
fn outputs(file: bool, run: impl FnOnce(&DocumentStarts<'_>, &mut dyn Write)) -> [String; 3] {
    let mut bytes: [Vec<u8>; 3] = Default::default();
    {
        let mut sinks = bytes.each_mut().map(|bytes| OutputSink::Writer(bytes));
        let mut starts = DocumentStarts::new(3);
        let _writers: Vec<_> = sinks
            .iter_mut()
            .enumerate()
            .map(|(format, sink)| {
                let output = NcbiOstream::sink(sink).unwrap();
                starts.output(output, format != 1, file && format == 2)
            })
            .collect();
        starts.begin(0, b"start 0".to_vec()).unwrap();
        starts.begin(2, b"start 2".to_vec()).unwrap();
        let mut diagnostics = Vec::new();
        let mut posts = starts.before(&mut diagnostics);
        run(&starts, &mut posts);
    }
    bytes.map(|bytes| String::from_utf8(bytes).unwrap())
}

/// A text of every format's run writes the starts that wait, but a file's; one of a format's
/// own report that format's alone; an empty text none; and a format that a refusal ended has
/// none to write.
#[test]
fn a_post_writes_the_starts_of_the_formats_that_make_it() {
    let posted = outputs(false, |_, posts| posts.write_all(b"text").unwrap());
    assert_eq!(posted, ["start 0", "", "start 2"]);
    let file = outputs(true, |_, posts| posts.write_all(b"text").unwrap());
    assert_eq!(file, ["start 0", "", ""]);
    let own = outputs(false, |starts, posts| {
        starts.posted_by(Some(2));
        posts.write_all(b"text").unwrap();
    });
    assert_eq!(own, ["", "", "start 2"]);
    let empty = outputs(false, |_, posts| {
        posts.write_all(b"").unwrap();
        posts.flush().unwrap();
    });
    assert_eq!(empty, ["", "", ""]);
    let ended = outputs(false, |starts, posts| {
        starts.end(0, false).unwrap();
        starts.end(2, true).unwrap();
        posts.write_all(b"text").unwrap();
    });
    assert_eq!(ended, ["", "", "start 2"]);
}
