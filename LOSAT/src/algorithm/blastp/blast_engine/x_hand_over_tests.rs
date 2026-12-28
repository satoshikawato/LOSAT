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
        assert_eq!(again.left, 0, "{before} bytes before");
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
