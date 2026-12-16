use super::*;
use crate::report::ostream::StreamEnd;

/// The bytes that the stream of `bytes` reads on `platform`, fed in pieces of `piece` bytes.
fn text_mode(bytes: &[u8], platform: LineEnds, piece: usize) -> Vec<u8> {
    let mut text = TextMode::new(platform);
    let mut out = Vec::new();
    for chunk in bytes.chunks(piece.max(1)) {
        text.push(chunk, &mut out);
    }
    text.finish(&mut out);
    out
}

/// The lines that `NcbiGetlineEOL` reads from `bytes` on `platform`, after the text mode.
fn lines(bytes: &str, platform: LineEnds) -> Vec<String> {
    let read = text_mode(bytes.as_bytes(), platform, bytes.len());
    // The text mode reads the same bytes whatever pieces the file is read in.
    for piece in 1..4 {
        assert_eq!(text_mode(bytes.as_bytes(), platform, piece), read);
    }
    input_lines(&read, platform)
        .into_iter()
        .map(|line| String::from_utf8(line.to_vec()).unwrap())
        .collect()
}

#[test]
fn batch_lines_end_as_on_each_platform_of_ncbi() {
    use LineEnds::{Darwin, Unix, Windows};
    // The inputs of probe O of line BDC (BDC5) and the lines NCBI 2.17.0 read from them.
    let cases: &[(&str, [&[&str]; 3])] = &[
        ("a\nb\n", [&["a", "b"], &["a", "b"], &["a", "b"]]),
        ("a\r\nb\r\n", [&["a\r", "b\r"], &["a", "b"], &["a", "b"]]),
        ("a\rb\r", [&["a\rb\r"], &["a\rb"], &["a", "b"]]),
        (
            "a\r\r\nb\r\n",
            [&["a\r\r", "b\r"], &["a", "b"], &["a", "b"]],
        ),
        ("a\n\rb\n", [&["a", "\rb"], &["a", "\rb"], &["a", "b"]]),
        ("a\r\nb\r", [&["a\r", "b\r"], &["a", "b"], &["a", "b"]]),
        (
            "\r\n \r\nb\n",
            [&["\r", " \r", "b"], &[" ", "b"], &[" ", "b"]],
        ),
        ("a\n\x1ab\n", [&["a", "\x1ab"], &["a"], &["a", "\x1ab"]]),
        (
            "a\r\x1a\nb\n",
            [&["a\r\x1a", "b"], &["a"], &["a", "\x1a", "b"]],
        ),
        ("a\r\rb\r\n", [&["a\r\rb\r"], &["a\r\rb"], &["a", "b"]]),
        (
            "a\r\n\rb\r\n",
            [&["a\r", "\rb\r"], &["a", "\rb"], &["a", "b"]],
        ),
        ("", [&[], &[], &[]]),
    ];
    for &(bytes, [unix, windows, darwin]) in cases {
        assert_eq!(lines(bytes, Unix), unix, "{bytes:?} on Linux");
        assert_eq!(lines(bytes, Windows), windows, "{bytes:?} on Windows");
        assert_eq!(lines(bytes, Darwin), darwin, "{bytes:?} on macOS");
    }
}

// `-` is the caller's standard input (the process's on the command line, a reader of the
// library API's caller), read in the text mode as a file is.
#[test]
fn the_standard_input_is_the_reader_given() {
    let mut stdin: &[u8] = b"a\nb\n";
    let mut cin = Cin::new(&mut stdin);
    let mut bytes = Vec::new();
    open_input_file("in", std::ffi::OsStr::new("-"), &mut cin)
        .unwrap()
        .read_to_end(&mut bytes)
        .unwrap();
    assert_eq!(bytes, b"a\nb\n");
    assert_eq!(
        read_input_file(
            "entry_batch",
            std::ffi::OsStr::new("-"),
            &mut Cin::new(&mut &b"x\n"[..])
        )
        .unwrap(),
        b"x\n"
    );
}

/// A terminal: a first batch, its end (Ctrl-D), then a second batch.
struct Terminal(Vec<&'static [u8]>);

impl Read for Terminal {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        if self.0.is_empty() {
            return Ok(0);
        }
        let piece = self.0.remove(0);
        buf[..piece.len()].copy_from_slice(piece);
        Ok(piece.len())
    }
}

/// A source that hands out `piece` bytes at a time.
struct Pieces<'a>(&'a [u8], usize);

impl Read for Pieces<'_> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let count = self.1.min(buf.len()).min(self.0.len());
        buf[..count].copy_from_slice(&self.0[..count]);
        self.0 = &self.0[count..];
        Ok(count)
    }
}

// A file stream in text mode writes each `\n` as `\r\n` on Windows only, and its own platform's
// reader in text mode reads the file back as the text written (the alias file that
// `-remove_redundant_dbs` reads, `seqdb::find`).
#[test]
fn a_text_file_holds_the_line_ends_of_its_platform_s_text_mode() {
    use LineEnds::{Darwin, Unix, Windows};
    let text = b"#\nTITLE a\rb\r\nDBLIST \"x\" \n";
    assert_eq!(
        &*Windows.text_file_bytes(text),
        b"#\r\nTITLE a\rb\r\r\nDBLIST \"x\" \r\n"
    );
    assert_eq!(&*Windows.text_file_bytes(b"a\nb\r\n"), b"a\r\nb\r\r\n");
    assert_eq!(&*Windows.text_file_bytes(b"no line end"), b"no line end");
    assert_eq!(&*Windows.text_file_bytes(b""), b"");
    for platform in [Unix, Darwin] {
        assert_eq!(&*platform.text_file_bytes(text), text, "{platform:?}");
    }
    for platform in [Unix, Windows, Darwin] {
        let file = platform.text_file_bytes(text);
        assert_eq!(text_mode(&file, platform, file.len()), text, "{platform:?}");
    }
    let expected: &[u8] = if cfg!(windows) { b"a\r\n" } else { b"a\n" };
    assert_eq!(&*LineEnds::HOST.text_file_bytes(b"a\n"), expected);
}

// The stream reads what the text mode makes of the file on each platform, whatever pieces
// the source and the reader take (the read loop of Windows runs on every host here).
#[test]
fn a_text_reader_reads_the_text_mode_of_its_platform() {
    use LineEnds::{Darwin, Unix, Windows};
    let inputs: &[&[u8]] = &[b"a\r\nb\r\n", b"a\r\rb\r", b"a\n\x1ab\n", b"x\r", b""];
    for &bytes in inputs {
        for platform in [Unix, Windows, Darwin] {
            let expected = text_mode(bytes, platform, bytes.len());
            for piece in 1..4 {
                for chunk in [1, 2, 8192] {
                    let mut reader = TextReader::new(Pieces(bytes, piece), platform);
                    let mut read = Vec::new();
                    let mut buf = vec![0u8; chunk];
                    loop {
                        let count = reader.read(&mut buf).unwrap();
                        if count == 0 {
                            break;
                        }
                        read.extend_from_slice(&buf[..count]);
                    }
                    assert_eq!(read, expected, "{bytes:?} {platform:?} {piece} {chunk}");
                    // Ended: nothing more, and an empty buffer does not end it early.
                    assert_eq!(reader.read(&mut buf).unwrap(), 0);
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:184
// A program's own `CNcbiIfstream` read to its end (`.aux`, an alias file of
// `-remove_redundant_dbs`, blastdbcheck's alias files): the text mode of each platform is the
// stream's (`TextMode`), and the file's whole text is what the stream reads of it on the host. A
// missing file does not open (an error); a directory opens off Windows, and its first read fails:
// no text (on Windows it does not open).
#[test]
fn a_text_file_read_whole_is_what_its_stream_reads() {
    use LineEnds::{Darwin, Unix, Windows};
    let inputs: &[&[u8]] = &[
        b"a\r\nb\r\n",
        b"a\r\rb\r",
        b"a\n\x1ab\n",
        b"x\r",
        b"\r\x1a\r",
        b"",
    ];
    for &bytes in inputs {
        for platform in [Unix, Windows, Darwin] {
            assert_eq!(
                platform.text_mode_read(bytes.to_vec()),
                text_mode(bytes, platform, 1),
                "{bytes:?} {platform:?}"
            );
        }
    }
    let tmp = crate::utils::test_dir::TempDir::unique("read-text-file");
    let path = tmp.join("a.pal");
    let bytes = b"DBLIST a\r\nb\x1ac\n";
    std::fs::write(&path, bytes).unwrap();
    let expected: &[u8] = if cfg!(windows) { b"DBLIST a\nb" } else { bytes };
    assert_eq!(read_text_file(&path).unwrap(), expected);
    let directory = read_text_file(&*tmp);
    if cfg!(windows) {
        assert!(directory.is_err(), "{directory:?}");
    } else {
        assert_eq!(directory.unwrap(), b"");
    }
    assert!(read_text_file(tmp.join("none")).is_err());
}

// `cin` is one stream: once it has ended, a second argument `-` reads nothing (NCBI 2.17.0
// blastdbcmd `-taxidlist - -ipg_batch -`, review of line RG item K1b, F5).
#[test]
fn the_standard_input_reads_nothing_after_its_end() {
    let mut terminal = Terminal(vec![b"1\n", b"", b"2\n"]);
    let mut cin = Cin::new(&mut terminal);
    assert_eq!(
        read_input_file("taxidlist", std::ffi::OsStr::new("-"), &mut cin).unwrap(),
        b"1\n"
    );
    assert_eq!(
        read_input_file("ipg_batch", std::ffi::OsStr::new("-"), &mut cin).unwrap(),
        b""
    );
}

/// A writer that takes `room` bytes, then fails.
struct Room(usize, Vec<u8>);

impl Write for Room {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        if buf.len() > self.0 {
            return Err(std::io::Error::other("no space left"));
        }
        self.0 -= buf.len();
        self.1.extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// The caller's writer `out` as NCBI's stream (`OutputFile::Caller`).
fn caller(out: &mut dyn Write) -> OutputFile<'_> {
    OutputFile::Caller(Box::new(CallerOutput {
        out,
        bad: false,
        closed: false,
        cut_aware: false,
        throws: false,
        sigpipe: true,
        notes: OpenFiles::disk().end_notes(),
    }))
}

/// Counts flush calls on a library caller's writer to verify `CallerOutput::write_all` does not
/// flush after every insertion (review S3).
struct CountFlushes<'a> {
    bytes: Vec<u8>,
    flushes: &'a std::cell::Cell<usize>,
}

impl Write for CountFlushes<'_> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.bytes.extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.flushes.set(self.flushes.get() + 1);
        Ok(())
    }
}

#[test]
fn caller_output_flushes_at_ncbi_flush_not_every_insertion() {
    let flushes = std::cell::Cell::new(0);
    let mut sink = CountFlushes {
        bytes: Vec::new(),
        flushes: &flushes,
    };
    let mut out = caller(&mut sink);
    out.write_all(b"first").unwrap();
    out.write_all(b"second").unwrap();
    assert_eq!(flushes.get(), 0);
    out.ncbi_flush().unwrap();
    assert_eq!(flushes.get(), 1);
    drop(out);
    assert_eq!(sink.bytes, b"firstsecond");
}

// NCBI's `ostream` after a failed write: `badbit`, and later writes, even ones that would
// fit, do nothing; nothing reports it.
#[test]
fn an_ostream_drops_every_write_after_the_first_that_fails() {
    let mut room = Room(4, Vec::new());
    let mut out = caller(&mut room);
    out.write_all(b"abc").unwrap();
    assert!(!out.bad().unwrap());
    out.write_all(b"de").unwrap();
    assert!(out.bad().unwrap());
    out.write_all(b"f").unwrap();
    out.flush().unwrap();
    assert!(out.bad().unwrap() && !out.closed());
    drop(out);
    assert_eq!(room.1, b"abc");
}

/// A pipe whose reader has closed.
struct ClosedPipe;

impl Write for ClosedPipe {
    fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
        Err(std::io::Error::from(std::io::ErrorKind::BrokenPipe))
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

// A closed pipe ends NCBI's process by SIGPIPE outside Windows: every write after it is an
// error, which ends the program. On Windows it is a failed write like the others.
#[test]
fn a_closed_pipe_ends_the_writes_where_sigpipe_ends_ncbi() {
    let mut pipe = ClosedPipe;
    let mut out = caller(&mut pipe);
    let first = out.write_all(b"a");
    let later = out.write_all(b"b");
    if cfg!(windows) {
        assert!(first.is_ok() && later.is_ok() && !out.closed());
        assert!(out.bad().unwrap());
    } else {
        assert!(out.closed() && ends_like_sigpipe(&first.unwrap_err()));
        assert!(ends_like_sigpipe(&later.unwrap_err()));
    }
}

// The tool's stream of a file (`ReportStream::tool_file`): NCBI's buffer holds what it takes
// (`NcbiStdio::File`), the run's end writes it (`OpenFiles::finish_streams`); a closed pipe met
// there ends the run (exit status 0), any other failed write leaves the stream bad, and the run's
// end reports it (`StreamEnd::Failed`: exit status 6, line RG's RGCUT-1).
#[test]
fn a_tool_stream_writes_at_its_end_and_reports_a_closed_pipe() {
    let files = OpenFiles::disk();
    let pipe = ReportStream::tool_file(Box::new(ClosedPipe), crate::cli::NcbiStdio::File, "");
    files.keep_stream(pipe.share());
    let mut out = OutputFile::Stream(pipe);
    out.write_all(b"held").unwrap();
    assert!(!out.closed());
    assert_eq!(
        files.finish_streams(),
        if cfg!(windows) {
            StreamEnd::Failed
        } else {
            StreamEnd::Closed
        }
    );
    assert_eq!(out.closed(), cfg!(not(windows)));

    let files = OpenFiles::disk();
    let full = ReportStream::tool_file(
        Box::new(Room(4, Vec::new())),
        crate::cli::NcbiStdio::File,
        "",
    );
    files.keep_stream(full.share());
    let mut out = OutputFile::Stream(full);
    out.write_all(b"abc").unwrap();
    out.write_all(b"de").unwrap();
    assert_eq!(files.finish_streams(), StreamEnd::Failed);
    assert!(out.bad().unwrap() && !out.closed());
    out.write_all(b"f").unwrap();

    let files = OpenFiles::disk();
    let room = ReportStream::tool_file(
        Box::new(Room(4, Vec::new())),
        crate::cli::NcbiStdio::File,
        "",
    );
    files.keep_stream(room.share());
    OutputFile::Stream(room).write_all(b"abcd").unwrap();
    assert_eq!(files.finish_streams(), StreamEnd::Written);
}

// The caller's writer of a library run's standard output (`CallerOutput`): a failed write that is
// no closed pipe is noted in the run's files, whose end reports it (`StreamEnd::Failed`); a closed
// pipe is noted as the run's closed pipe (`StreamEnd::Closed`, which ends the run as a failed
// write: exception 10, Owner 2026-12-04 Q-RGT-PIPE=A), whatever the caller's later flush gives.
#[test]
fn a_caller_s_failed_write_is_noted_in_the_run_s_files() {
    let files = OpenFiles::disk();
    let mut full = Room(2, Vec::new());
    let mut out = standard_output_file(&mut full, &files);
    out.write_all(b"abc").unwrap();
    out.write_all(b"d").unwrap();
    assert!(out.bad().unwrap());
    drop(out);
    assert_eq!(files.finish_streams(), StreamEnd::Failed);

    let files = OpenFiles::disk();
    let mut pipe = ClosedPipe;
    let mut out = standard_output_file(&mut pipe, &files);
    let closed = out.write_all(b"abc");
    drop(out);
    if cfg!(windows) {
        assert!(closed.is_ok());
        assert_eq!(files.finish_streams(), StreamEnd::Failed);
    } else {
        assert!(closed.is_err());
        assert_eq!(files.finish_streams(), StreamEnd::Closed);
    }
}

#[test]
fn a_stream_that_does_not_open_is_ncbi_s_exception() {
    let mut empty = std::io::empty();
    let mut cin = Cin::new(&mut empty);
    let error = open_input_file("in", std::ffi::OsStr::new(""), &mut cin)
        .err()
        .unwrap();
    assert_eq!(
        error,
        ArgException::new(
            "eNoFile",
            "Argument \"in\". File is not accessible".to_string()
        )
    );
    let missing = "no/such/dir/x.fa";
    assert_eq!(
        open_input_file("in", std::ffi::OsStr::new(missing), &mut cin)
            .err()
            .unwrap()
            .message_text(),
        "Argument \"in\". File is not accessible:  `no/such/dir/x.fa'"
    );
    let mut stdout = Vec::new();
    assert!(matches!(
        open_output_file(
            "out",
            std::ffi::OsStr::new("-"),
            &mut stdout,
            &OpenFiles::disk()
        ),
        Ok(OutputFile::Caller(_))
    ));
    assert_eq!(
        open_output_file(
            "out",
            std::ffi::OsStr::new("/no/such/dir/x.out"),
            &mut stdout,
            &OpenFiles::disk()
        )
        .err()
        .unwrap()
        .message_text(),
        "Argument \"out\". File is not accessible:  `/no/such/dir/x.out'"
    );
}
