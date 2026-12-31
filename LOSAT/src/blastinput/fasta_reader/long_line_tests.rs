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
    // twice as long.
    let long = 2 * reader::SEQ_DATA_KEPT;
    let mut bytes = Bytes(7);
    let clean = bytes.line(long + 112_345, true);
    let mixed = bytes.line(long + 77_777, false);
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
    let cases: [(&str, Vec<&[u8]>); 14] = [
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
            vec![b">a", b">?100", &clean, b">?7", &mixed, b">?9"],
        ),
        (
            "long gap line",
            vec![
                b">a",
                &short,
                &gap_line,
                &clean,
                &gap_behind_spaces,
                b">b",
                &short,
            ],
        ),
        ("long defline", vec![&long_defline, &clean, b">b", &clean]),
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

/// The block of a long line starts with the letters before it and is a 1,024th longer than both; the
/// buffers of a line and of letters stay for the lines that follow.
#[test]
fn a_long_line_ends_in_its_records_block() {
    let text = Bytes(3).line(3 * reader::SEQ_DATA_KEPT, true);
    let mut lines = LineReader::new(FastaStream::from_reader(Hosted(&text)));
    let mut letters = b"ACGT".to_vec();
    lines.next_line(ToTheEnd::lend(&mut letters));
    assert!(lines.long_line().long && lines.long_line().letters == 4);
    let line = lines.take_line();
    assert_eq!(line[..4], *b"ACGT");
    let room = text.len() + 4;
    assert!(line[4..] == text && line.capacity() == room + room / 1024);
    assert!(letters.is_empty() && letters.capacity() == reader::SEQ_DATA_KEPT);
    lines.long_line_mut().letters += 10;
    lines.put_long_line(line, &mut letters);
    assert!(letters[4..] == text[..10] && !lines.long_line().long);
    assert!(lines.has_block());
    assert_eq!(lines.leave_block().capacity(), reader::SEQ_DATA_KEPT);
    let line = lines.take_line();
    assert!((reader::SEQ_DATA_KEPT..4 * reader::SEQ_DATA_KEPT).contains(&line.capacity()));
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
                assert!(!lines.long_line().long);
            }
            let looked_at = lines.looked_at();
            assert!(looked_at <= 2 * blank.len(), "{looked_at} for {first:?}");
        }
    }
}
