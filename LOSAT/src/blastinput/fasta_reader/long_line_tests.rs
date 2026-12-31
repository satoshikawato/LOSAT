//! `ToTheEnd` against `Doubled`: a line that is read in its record's block and becomes letters there
//! gives the records, the messages and the errors that a line in a buffer of its own gives.

use super::*;

/// A slice as LOSAT Web's host gives it: an input whose reader grows to the input's end.
struct Hosted<'a>(&'a [u8]);

impl Read for Hosted<'_> {
    fn read(&mut self, into: &mut [u8]) -> std::io::Result<usize> {
        self.0.read(into)
    }
}

impl BytesReader for Hosted<'_> {
    type Growth = ToTheEnd;

    fn left(&self) -> usize {
        self.0.len()
    }
}

/// What a reading gives: per record its id, its query line and its letters, or the error; the messages
/// go behind the record that they were written for. The reading goes on after an error.
fn readings<R: Read, G: Growth>(source: &mut FastaInputSource<R, G>) -> Vec<Vec<u8>> {
    let mut given = Vec::new();
    while !source.end() && given.len() < 200 {
        let mut messages = Vec::new();
        let read = source.next_sequence(&mut |message: &[u8]| {
            messages.extend_from_slice(message);
            Ok(())
        });
        match read {
            Ok(record) => {
                given.push(record.local_id.clone().into_bytes());
                given.push(record.query_line().into_owned());
                given.push(record.sequence);
            }
            Err(error) => given.push(format!("{error:?}").into_bytes()),
        }
        given.push(messages);
    }
    given
}

/// Bytes that make a line's cases: runs of both cases, spaces, hyphens, digits and other bytes that are
/// no residues, and a comment.
struct Bytes(u32);

impl Bytes {
    fn below(&mut self, limit: u32) -> u32 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 17;
        self.0 ^= self.0 << 5;
        self.0 % limit
    }

    /// `length` bytes of one line. `clean` lines have letters only.
    fn line(&mut self, length: usize, clean: bool) -> Vec<u8> {
        let mut line = Vec::with_capacity(length);
        while line.len() < length {
            let run = (1 + self.below(90_000) as usize).min(length - line.len());
            let lower = self.below(2) == 0;
            for _ in 0..run {
                let letter = b"ACGTNU"[self.below(6) as usize];
                line.push(if lower {
                    letter.to_ascii_lowercase()
                } else {
                    letter
                });
            }
            if !clean {
                line.extend_from_slice(
                    [&b"  "[..], b"-", b"17", b"!\xff", b"\t"][self.below(5) as usize],
                );
            }
        }
        line.truncate(length);
        line
    }
}

/// Both readings of `text` are the same. Returns how many lines were long ones.
fn same(text: &[u8], case: &str) -> usize {
    let mut long_lines = 0;
    for (protein, data_loaders, deflines) in [
        (false, true, false),
        (false, false, true),
        (true, true, false),
    ] {
        let config =
            ReaderConfig::subject("BLASTN", protein, data_loaders).with_parse_deflines(deflines);
        let doubled = readings(&mut FastaInputSource::from_bytes(text, config));
        let mut hosted = FastaInputSource::from_reader(Hosted(text), config);
        let to_the_end = readings(&mut hosted);
        long_lines += hosted.reader.lines.long_lines();
        assert!(doubled.iter().any(|given| !given.is_empty()), "{case}");
        // The letters are too many for a message of `assert_eq`.
        let differs = doubled.iter().zip(&to_the_end).position(|(a, b)| a != b);
        assert_eq!(
            (doubled.len(), None),
            (to_the_end.len(), differs),
            "{case}: protein {protein}, deflines {deflines}"
        );
    }
    long_lines
}

#[test]
fn a_long_line_in_its_records_block_reads_as_in_its_own_buffer() {
    // A line is long once it outgrows a buffer of `SEQ_DATA_KEPT` or more, which doubling makes nearly
    // twice as long. Behind a line of that length which stays in the buffer it takes one twice as long.
    let long = 2 * reader::SEQ_DATA_KEPT;
    let mut bytes = Bytes(7);
    let clean = bytes.line(long + 112_345, true);
    let mixed = bytes.line(long + 77_777, false);
    let twice = [&clean[..], &mixed].concat();
    let short = bytes.line(70, true);
    let half = bytes.line(reader::SEQ_DATA_KEPT - 100, false);
    let comment = [&mixed[..long + 70_000], b";", &clean[..100_000]].concat();
    let spaces = [vec![b' '; 100], clean.clone(), vec![b'\t'; 100]].concat();
    let blank = vec![b' '; long + 9_000];
    let blank_first = [&blank[..], &clean[..]].concat();
    let note = [b"#", &clean[..]].concat();
    let bad = vec![b'7'; long + 9_000];
    let gap_line = [b">?100", &vec![b' '; long + 9_000][..]].concat();
    let gap_behind_spaces = [b"  >?", &clean[..]].concat();
    let long_defline = [b">long ", &clean[..]].concat();
    let cases: [(&str, Vec<&[u8]>); 15] = [
        ("one line", vec![b">a", &clean, b">b", &short]),
        ("mixed", vec![b">a", &mixed, b">b c", &mixed, &mixed]),
        ("no defline", vec![&clean, &mixed, b">b", &clean]),
        ("comment", vec![b">a", &comment, &clean, b">b", &comment]),
        ("short first", vec![b">a", &short, &clean, &short, &mixed]),
        ("half lines", vec![b">a", &half, &half, &half, b">b", &half]),
        ("spaces", vec![b">a", &short, &spaces, b">b", &spaces]),
        ("blank", vec![b">a", &blank, &clean, b">b", &blank_first]),
        ("note", vec![&note, b">a", &short, &note, &clean, &note]),
        ("bad", vec![b">a", &bad, b">b", &clean, b">c", &clean, &bad]),
        (
            "gaps",
            vec![b">a", b">?100", &clean, b">?7", &mixed, b">?9", b">?0"],
        ),
        (
            "long gap line",
            vec![
                b">a",
                &short,
                &gap_line,
                &clean,
                &gap_behind_spaces,
                &twice,
                b">b",
                &short,
            ],
        ),
        (
            "gaps longer than the rest",
            vec![b">a", &clean, b">?9000000", &mixed, b">?20", b">b", &clean],
        ),
        ("long defline", vec![&long_defline, &twice, b">b", &clean]),
        (
            "empty lines",
            vec![b"", b">a", b"", &clean, b"", b">b", b">c"],
        ),
    ];
    for (case, lines) in &cases {
        for end in ["\n", "\r\n", "\r"] {
            let mut text = lines.join(end.as_bytes());
            let long_lines = same(&text, &format!("{case}, {end:?}"));
            assert_eq!(long_lines > 0, *case != "half lines", "{case}, {end:?}");
            text.extend_from_slice(end.as_bytes());
            same(&text, &format!("{case}, {end:?} at the end"));
        }
        // The other end of line inside a long line.
        let mixed_ends = [
            &lines.join(&b"\n"[..])[..],
            b"\r",
            &lines.join(&b"\r\n"[..]),
        ]
        .concat();
        same(&mixed_ends, &format!("{case}, mixed ends"));
    }
}

/// A long line that an end of line of the other kind cuts where it is still blank is a blank line, though
/// letters behind that end have made it a long one.
#[test]
fn a_long_line_cut_where_it_is_blank_is_a_blank_line() {
    let letters = Bytes(5).line(3 * reader::SEQ_DATA_KEPT, true);
    let lf_cr = [b">a\n\r", &letters[..], b"\n\r>b\n\rACGT\n\r"].concat();
    let spaces = [b">a\nACGT\n  \r", &letters[..], b"\n>b\nACGT\n"].concat();
    for (text, case) in [(lf_cr, "LF CR"), (spaces, "spaces, CR")] {
        assert!(same(&text, case) > 0, "{case}");
    }
}

/// The run of a gap line can leave a rest that is too short for the next record, whose letters then go on
/// in a longer block, on one line or on many.
#[test]
fn letters_that_outgrow_the_rest_go_on_in_a_longer_block() {
    let line = Bytes(11).line(2 * reader::SEQ_DATA_KEPT + 112_345, true);
    let wrapped = line.chunks(80).collect::<Vec<_>>().join(&b"\n"[..]);
    for (letters, case) in [(&line, "one line"), (&wrapped, "lines of 80")] {
        let text = [b">a\n", &line[..], b"\n>?50000\n>b\n", letters, b"\n"].concat();
        same(&text, case);
        let config = ReaderConfig::subject("BLASTN", false, true);
        let mut hosted = FastaInputSource::from_reader(Hosted(&text), config);
        readings(&mut hosted);
        assert!(hosted.reader.lines.outgrown() > 0, "{case}");
    }
}

/// The block of a long line starts with the letters before it and holds all that the input has. At the
/// record's end the reader has its own buffers back, and the rest of the block, which is long enough for
/// the next long record; after a short record it is cut to what the input still has.
#[test]
fn a_long_line_ends_in_its_records_block() {
    const LONG: usize = 3 * reader::SEQ_DATA_KEPT;
    const SHORT: usize = 700_000;
    let first = Bytes(3).line(LONG, true);
    let short = [&first[..SHORT], b"\n"].concat();
    let text = [&first[..], b"\n", &first, b"\n", &short.repeat(3)].concat();
    let mut lines = LineReader::new(FastaStream::from_reader(Hosted(&text)));
    let mut letters = b"ACGT".to_vec();
    // `stream::to_the_end`: 32 bytes for each MiB.
    let to_the_end = |bytes: usize| bytes + bytes / 32_768;
    let mut left = text.len();
    for before in [4, 0] {
        let (own, rest) = (letters.capacity(), lines.rest());
        lines.next_line(ToTheEnd::lend(&mut letters));
        assert_eq!((lines.long_line(), lines.rest()), (Some(before), 0));
        let line = lines.take_line();
        assert!(line[..before] == b"ACGT"[..before] && line[before..] == first);
        assert!(letters.is_empty() && letters.capacity() == own);
        let block = if before == 4 {
            to_the_end(left + 4)
        } else {
            rest
        };
        assert_eq!(line.capacity(), block);
        lines.put_long_line(line, before + LONG, &mut letters);
        assert!(letters[before..] == first && lines.long_line().is_none());
        let own_letters = lines.end_block(&mut letters).expect("a block");
        assert_eq!(letters.capacity(), before + LONG);
        letters = own_letters;
        assert_eq!(letters.capacity(), own);
        left -= LONG + 1;
        assert_eq!(lines.rest(), to_the_end(left));
    }
    // The first short record leaves less than a MiB too much in the rest.
    for cut in [false, true, true] {
        let rest = lines.rest();
        lines.next_line(ToTheEnd::lend(&mut letters));
        assert!(lines.end_block(&mut letters).is_none());
        left -= SHORT + 1;
        let kept = if cut && left > 0 {
            to_the_end(left)
        } else {
            rest
        };
        assert_eq!(lines.rest(), kept);
    }
}

/// A long line that gets no block, blank or with `>` behind its spaces, is looked at once for each
/// buffer that it outgrows, also where the ends of lines are mixed and it is read byte by byte.
#[test]
fn a_long_blank_line_is_looked_at_once_a_buffer() {
    let blank = vec![b' '; 5 * reader::SEQ_DATA_KEPT];
    for first in ["ACGT\n", ">a\nACGT\rACGT\nACGTACGT\n"] {
        for end in ["\n", ">\n"] {
            let text = [first.as_bytes(), &blank, end.as_bytes(), b"ACGT\n"].concat();
            let mut lines = LineReader::new(FastaStream::from_reader(Hosted(&text)));
            let mut letters = Vec::new();
            while !lines.at_eof() {
                lines.next_line(ToTheEnd::lend(&mut letters));
                assert!(lines.long_line().is_none());
            }
            let looked_at = lines.looked_at();
            assert!(looked_at <= 2 * blank.len(), "{looked_at} for {first:?}");
        }
    }
}
