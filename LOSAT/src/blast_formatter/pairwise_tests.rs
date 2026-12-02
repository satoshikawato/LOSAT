use super::*;

// A stored gap residue is a `-` at a column where the row has letters; a gap column's `-` is
// not one.
#[test]
fn stored_gap_columns_are_letters_shown_as_gaps() {
    let ds = PairDenseg {
        starts: vec![0, 0, -1, 3, 3, 5],
        lens: vec![3, 2, 2],
        strands: [Strand::Unknown, Strand::Unknown],
        widths: [1, 1],
        first_minus: false,
        wrapped: [false; 2],
        translated: false,
    };
    // Query row: letters, then a gap of 2, then letters; its `-` at column 1 is a residue.
    assert_eq!(stored_gap_columns(&ds, b"A-C--DE", 0), vec![1]);
    // Subject row: letters everywhere; its `-` at columns 3 and 6 are residues.
    assert_eq!(stored_gap_columns(&ds, b"ACD-EF-", 1), vec![3, 6]);
    assert!(stored_gap_columns(&ds, b"ACDEFGH", 1).is_empty());
}

// The subject letters that the rows read: from the first to the last letter of row 1.
#[test]
fn subject_range_spans_row_one() {
    let ds = PairDenseg {
        starts: vec![10, 20, 13, -1, 15, 23],
        lens: vec![3, 2, 4],
        strands: [Strand::Plus, Strand::Plus],
        widths: [1, 1],
        first_minus: false,
        wrapped: [false; 2],
        translated: false,
    };
    assert_eq!(subject_range(&ds), Some((20, 26)));
}

/// A sink whose writes fail from the `fail_at`th on, recording the regions (`Site`) and flushes
/// that `StreamOut` declares before the failure.
struct FailingSink {
    writes: usize,
    fail_at: usize,
    events: Vec<&'static str>,
}

impl ReportSink for FailingSink {
    fn write(&mut self, _bytes: &[u8]) -> Result<()> {
        self.writes += 1;
        self.events.push("write");
        if self.writes >= self.fail_at {
            return Err(anyhow::anyhow!("write failed"));
        }
        Ok(())
    }

    fn lookup(&mut self, _pending: &mut Vec<u8>) -> Result<()> {
        Ok(())
    }

    fn flush(&mut self) -> Result<()> {
        self.writes += 1;
        self.events.push("flush");
        if self.writes >= self.fail_at {
            return Err(anyhow::anyhow!("flush failed"));
        }
        Ok(())
    }

    fn site(&mut self, site: Site) -> Result<()> {
        self.events.push(match site {
            Site::Alignments => "site:alignments",
            Site::Report => "site:report",
            _ => "site:other",
        });
        Ok(())
    }

    fn post(&mut self, _lines: &[u8]) {}

    fn badbit(&mut self) -> Result<()> {
        self.events.push("badbit");
        Err(anyhow::anyhow!("badbit"))
    }

    fn sam_records(&mut self, _document: crate::report::sam::SamDocument) {
        unreachable!("a pairwise report has no SAM records")
    }
}

#[test]
fn stream_out_forwards_regions_flushes_and_badbit_to_the_sink() {
    use crate::report::ostream::DisplaySeqalign;
    // Entering and leaving `DisplaySeqalign` declares `Site::Alignments` around the alignment
    // writes and flush, then returns to `Site::Report`; a failure stops in that region.
    let mut sink = FailingSink {
        writes: 0,
        fail_at: 3,
        events: Vec::new(),
    };
    {
        let cell = SinkCell {
            sink: RefCell::new(&mut sink),
            failed: RefCell::new(None),
        };
        let mut out = StreamOut(&cell);
        let mut display = DisplaySeqalign::default();
        out.write_all(b"heading\n").unwrap();
        display.enter(&mut out).unwrap();
        let written = out
            .write_all(b"alignment\n")
            .and_then(|()| display.leave(&mut out));
        assert!(written.is_err());
        assert!(cell.failed.borrow().is_some());
    }
    assert_eq!(
        sink.events,
        vec!["write", "site:alignments", "write", "flush"]
    );

    // A full pass leaves the alignments region and forwards `badbit`.
    let mut sink = FailingSink {
        writes: 0,
        fail_at: usize::MAX,
        events: Vec::new(),
    };
    {
        let cell = SinkCell {
            sink: RefCell::new(&mut sink),
            failed: RefCell::new(None),
        };
        let mut out = StreamOut(&cell);
        let mut display = DisplaySeqalign::default();
        display.enter(&mut out).unwrap();
        out.write_all(b"alignment\n").unwrap();
        display.leave(&mut out).unwrap();
        assert!(out.badbit().is_err());
        assert!(cell.failed.borrow().is_some());
    }
    assert_eq!(
        sink.events,
        vec!["site:alignments", "write", "flush", "site:report", "badbit"]
    );
}
