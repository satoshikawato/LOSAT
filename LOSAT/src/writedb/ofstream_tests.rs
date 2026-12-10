use std::cell::RefCell;
use std::io;
use std::path::Path;
use std::rc::Rc;

use super::{BasicStream, FileBuf, RawFile, Stream, TextBuf, TextOfStream, BUFSIZ};
use crate::ncbi_app::files::LineEnds;
use crate::utils::test_dir::TempDir;

/// The output functions of a stream that a test runs on a binary stream and on a text stream.
macro_rules! write_lines {
    ($stream:expr) => {{
        let stream = &mut $stream;
        stream.write(b"#\nTITLE a\rb\n");
        stream.insert(b"");
        stream.put(b'x');
        stream.put(b'\n');
        stream.endl();
        stream.flush();
        let mut long = vec![b'y'; BUFSIZ + 10];
        long[100] = b'\n';
        long[BUFSIZ] = b'\n';
        stream.write(&long);
        stream.write(b"z\n");
        stream.close();
        assert!(!stream.fail());
    }};
}

/// What the output functions of `write_lines` give the stream.
fn written() -> Vec<u8> {
    let mut long = vec![b'y'; BUFSIZ + 10];
    long[100] = b'\n';
    long[BUFSIZ] = b'\n';
    [b"#\nTITLE a\rb\n".as_slice(), b"x\n\n", &long, b"z\n"].concat()
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1310
/// A stream opened in text mode writes to its file each `\n` as the platform's text mode does:
/// `\r\n` on Windows, `\n` elsewhere (a `\r` alone stays as it is); whatever platform the test
/// runs on.
#[test]
fn a_text_stream_s_file_ends_its_lines_as_the_platform_s_text_mode() {
    let tmp = TempDir::unique("ofstream-text");
    for line_ends in [LineEnds::Windows, LineEnds::Unix, LineEnds::Darwin] {
        let path = tmp.join(format!("{line_ends:?}.txt"));
        let mut stream = TextOfStream::create_text(&path, line_ends);
        write_lines!(stream);
        let expected = match line_ends {
            LineEnds::Windows => written()
                .iter()
                .flat_map(|&byte| match byte {
                    b'\n' => b"\r\n".to_vec(),
                    _ => vec![byte],
                })
                .collect(),
            LineEnds::Unix | LineEnds::Darwin => written(),
        };
        assert_eq!(std::fs::read(&path).unwrap(), expected, "{line_ends:?}");
    }
}

thread_local! {
    /// The calls of the last file that `Calls::open` made: the segments of each.
    static OPENED: RefCell<Rc<RefCell<Vec<Vec<Vec<u8>>>>>> = RefCell::default();
}

/// A file that records the segments of each call on it.
struct Calls(Rc<RefCell<Vec<Vec<Vec<u8>>>>>);

impl RawFile for Calls {
    fn open(_path: &Path) -> io::Result<Self> {
        let calls = Rc::default();
        OPENED.with(|opened| *opened.borrow_mut() = Rc::clone(&calls));
        Ok(Calls(calls))
    }
    fn write(&mut self, segments: &[&[u8]]) -> io::Result<usize> {
        let call = segments.iter().map(|segment| segment.to_vec()).collect();
        self.0.borrow_mut().push(call);
        Ok(segments.iter().map(|segment| segment.len()).sum())
    }
    fn seek(&mut self, _pos: u64) -> io::Result<()> {
        Ok(())
    }
    fn close(self) -> io::Result<()> {
        Ok(())
    }
}

/// The calls on the file of the last stream opened.
fn opened_calls() -> Vec<Vec<Vec<u8>>> {
    OPENED.with(|opened| opened.borrow().borrow().clone())
}

/// Off Windows a stream in text mode gives its file buffer the bytes of each output function as
/// they are: the file gets the calls of a binary stream (the module's rules, macOS's buffer
/// too). On Windows the bytes of the calls are those of the file.
#[test]
fn off_windows_a_text_stream_makes_the_calls_of_a_binary_stream() {
    let path = Path::new("calls");
    let mut binary = Stream::<Calls>::create(path);
    write_lines!(binary);
    let binary_calls = opened_calls();
    assert!(binary_calls.len() > 1, "{}", binary_calls.len());
    for line_ends in [LineEnds::Unix, LineEnds::Darwin] {
        let mut text = BasicStream::<TextBuf<FileBuf<Calls>>>::create_text(path, line_ends);
        write_lines!(text);
        assert_eq!(opened_calls(), binary_calls, "{line_ends:?}");
    }
    let mut text = BasicStream::<TextBuf<FileBuf<Calls>>>::create_text(path, LineEnds::Windows);
    write_lines!(text);
    let file: Vec<u8> = opened_calls().concat().concat();
    assert_eq!(file, LineEnds::Windows.text_file_bytes(&written()).as_ref());
}
