use super::*;

/// A writer whose first write is refused.
struct Fails;

impl Write for Fails {
    fn write(&mut self, _: &[u8]) -> io::Result<usize> {
        Err(io::Error::other("full"))
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

// The search of all queries leaves out what the blocks wrote, wherever that ends in its own
// writes, and passes the rest on.
#[test]
fn the_bytes_of_the_blocks_are_left_out_once() {
    let whole = b"query 1\nquery 2\nquery 3\n";
    for before in [0, 3, 8, 11, 24] {
        let written = XRunWritten::default();
        let mut out = Vec::new();
        XCounted {
            inner: &mut out,
            written: &written.report,
        }
        .write_all(&whole[..before])
        .unwrap();
        assert!(!written.failed());
        let mut again = XWrittenAgain::new(&mut out, &written.report, None);
        for line in whole.chunks(8) {
            again.write_all(line).unwrap();
            again.flush().unwrap();
        }
        assert_eq!(again.leaving.left(), 0, "{before} bytes before");
        assert_eq!(out, whole, "{before} bytes before");
    }
}

#[test]
fn a_failed_write_of_the_blocks_is_noted() {
    let written = XRunWritten::default();
    let failed = XCounted {
        inner: &mut Fails,
        written: &written.diagnostics,
    }
    .write_all(b"x");
    assert!(failed.is_err() && written.failed());
}

// A release build's comparison (`drop_kept`): where the search of all queries writes another byte
// than the blocks did, the output takes nothing from there on.
#[test]
fn other_bytes_than_the_blocks_wrote_end_the_output() {
    let blocks = b"query 1\nquery 2\n";
    let again = b"query 1\nquery 3\nquery 4\n";
    for size in [1, 5, 16, 24] {
        let written = XWritten::default();
        let mut out = Vec::new();
        XCounted {
            inner: &mut out,
            written: &written,
        }
        .write_all(blocks)
        .unwrap();
        let mut writer = XWrittenAgain::new(&mut out, &written, None);
        writer.leaving.drop_kept();
        let failed = again.chunks(size).map(|part| writer.write_all(part));
        let failed: Vec<bool> = failed.map(|result| result.is_err()).collect();
        let first = (blocks.len() - 1) / size;
        for (at, failed) in failed.into_iter().enumerate() {
            assert_eq!(failed, at >= first, "write {at} of {size} bytes");
        }
        writer.flush().unwrap();
        assert!(writer.leaving.differs());
        assert_eq!(out, blocks, "writes of {size} bytes");
    }
}
