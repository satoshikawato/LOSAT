use super::*;

/// A writer whose writes are refused.
struct Fails;

impl Write for Fails {
    fn write(&mut self, _: &[u8]) -> io::Result<usize> {
        Err(io::Error::other("full"))
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// The journals of a run that may be handed over, whose posts are the caller's.
fn journals() -> XRunWritten {
    XRunWritten {
        report: XWritten::kept(true),
        diagnostics: XWritten::kept(true),
        ..Default::default()
    }
}

fn counted<'a>(inner: &'a mut (dyn Write + Send), written: &'a XWritten) -> XCounted<'a> {
    let archive = None;
    XCounted {
        inner,
        written,
        archive,
    }
}

// The search of all queries makes the blocks' writes again without the caller's writer, wherever
// they end in its own writes, and passes the rest on.
#[test]
fn the_writes_of_the_blocks_reach_a_callers_writer_once() {
    let whole = b"query 1\nquery 2\nquery 3\n";
    for before in [0, 3, 8, 11, 24] {
        let written = journals();
        let mut out = Vec::new();
        let mut writer = counted(&mut out, &written.report);
        writer.write_all(&whole[..before]).unwrap();
        written.report.journal().as_mut().unwrap().restart();
        for line in whole.chunks(8) {
            writer.write_all(line).unwrap();
            writer.flush().unwrap();
        }
        let left = written.report.journal().as_ref().unwrap().left();
        assert_eq!(left.unwrap(), 0, "{before} bytes before");
        assert_eq!(out, whole, "{before} bytes before");
    }
}

// The end that a caller's writer made is no refusal; a refusal after a failure that the run went
// on after is one. Made again, the failure has the writer's text.
#[test]
fn a_failed_write_of_a_callers_writer_is_made_again() {
    let written = journals();
    let error = counted(&mut Fails, &written.diagnostics).write_all(b"x");
    let error = anyhow::Error::from(error.unwrap_err());
    assert!(written.ended_by(&error));
    assert!(!written.ended_by(&anyhow::anyhow!("a refusal")));
    written.diagnostics.journal().as_mut().unwrap().restart();
    let mut out = Vec::new();
    let mut writer = counted(&mut out, &written.diagnostics);
    assert_eq!(writer.write_all(b"x").unwrap_err().to_string(), "full");
    writer.write_all(b"y").unwrap();
    assert_eq!(out, b"y");
}
