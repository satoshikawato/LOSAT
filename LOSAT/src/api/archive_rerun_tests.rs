use super::*;

// The counting writer passes every byte on and counts them, also across partial writes.
#[test]
fn the_counting_writer_counts_what_it_passes_on() {
    let mut counting = CountingWriter::new(Vec::new());
    counting.write_all(b"abc").unwrap();
    counting.write_all(b"").unwrap();
    counting.write_all(b"defg").unwrap();
    counting.flush().unwrap();
    assert_eq!(counting.written(), 7);
    assert_eq!(counting.into_inner(), b"abcdefg");
}

// The skipping writer drops the first bytes however the writes cut them, and reports each write
// as taken in full.
#[test]
fn the_skipping_writer_drops_the_first_bytes_of_any_cut() {
    for skip in [0usize, 1, 3, 4, 7, 9] {
        let whole = b"abcdefg";
        for cut in 0..=whole.len() {
            let mut kept = Vec::new();
            let mut skipping = SkippingWriter::new(&mut kept, skip as u64);
            skipping.write_all(&whole[..cut]).unwrap();
            skipping.write_all(&whole[cut..]).unwrap();
            assert_eq!(
                kept,
                whole[skip.min(whole.len())..],
                "skip {skip}, cut at {cut}"
            );
        }
    }
    let mut skipping = SkippingWriter::new(Vec::new(), 2);
    assert_eq!(skipping.write(b"abc").unwrap(), 3);
    assert_eq!(skipping.write(b"de").unwrap(), 2);
}

/// A writer that fails with `Interrupted` at its first write and takes every write after it.
#[derive(Default)]
struct InterruptedOnce {
    taken: Vec<u8>,
    interrupted: bool,
}

impl Write for InterruptedOnce {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if !self.interrupted {
            self.interrupted = true;
            return Err(io::ErrorKind::Interrupted.into());
        }
        self.taken.extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

// A write whose skip ends inside it and whose rest the inner writer refuses once (`Interrupted`):
// `write_all` writes it again, and the skipped bytes stay dropped.
#[test]
fn the_skipping_writer_keeps_its_skip_over_an_interrupted_write() {
    let mut skipping = SkippingWriter::new(InterruptedOnce::default(), 3);
    skipping.write_all(b"abcdefg").unwrap();
    skipping.write_all(b"hi").unwrap();
    assert!(skipping.inner.interrupted);
    assert_eq!(skipping.inner.taken, b"defghi");
}

// The classification: no refusal is a whole archive, the driver's stop is a divergence at the
// bytes written, any other error is the archive's own failure with its text.
#[test]
fn the_end_of_a_joined_archive_is_classified() {
    assert!(matches!(archive_end(None, 12), ArchiveEnd::Whole));
    assert!(matches!(
        archive_end(Some(ArchiveDiverged.into()), 12),
        ArchiveEnd::Diverged { written: 12 }
    ));
    match archive_end(Some(anyhow::anyhow!("Empty reference")), 12) {
        ArchiveEnd::Failed(error) => assert_eq!(error.to_string(), "Empty reference"),
        other => panic!("{other:?}"),
    }
    // A stop that gained context is still a stop.
    let stopped = anyhow::Error::from(ArchiveDiverged).context("in the round driver");
    assert!(matches!(
        archive_end(Some(stopped), 3),
        ArchiveEnd::Diverged { written: 3 }
    ));
}
