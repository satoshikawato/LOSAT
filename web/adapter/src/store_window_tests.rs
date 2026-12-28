//! `register` and `register_inputs` of inputs that the host gives a window at a time are those of
//! the same bytes in memory, for windows that end at any place.

use std::cell::Cell;

use super::*;
use crate::columns::captured;
use crate::input::{double, HostInput, HOST_READ_FAILED};

/// Windows shorter than a line, those around the reader's buffer of 8,191 bytes, and the module's.
const WINDOWS: [usize; 9] = [1, 2, 3, 7, 4096, 8190, 8191, 8192, 1 << 20];

fn on_host(inputs: &[&[u8]], window: usize, answers: Option<usize>) {
    double::set(double::Host {
        inputs: inputs.iter().map(|input| input.to_vec()).collect(),
        window,
        answers,
        reads: Vec::new(),
    });
}

/// The reads that the host was asked for, once each is checked to lie in its input and to be no
/// longer than a window.
fn reads() -> usize {
    let host = double::set(double::Host::default());
    for &(number, offset, len) in &host.reads {
        assert!(len > 0 && len <= host.window);
        assert!(offset + len <= host.inputs[number as usize].len());
    }
    host.reads.len()
}

/// The inputs: line ends of every style and their mixtures, blank and empty inputs, no line end at
/// the end, deflines that `>` and the title do not give, refusals, the reader's errors, and lines
/// whose ends fall around the reader's buffer.
fn texts() -> Vec<Vec<u8>> {
    let mut texts: Vec<Vec<u8>> = [
        &b""[..],
        b" \n\t\r\n",
        b"\n",
        b">",
        b">\n",
        b">a",
        b"#c\n;d\n",
        b">a one\nACGT\n>b\nGG\n",
        b">a one\r\nACGT\r\n>b\r\nGG",
        b">a one\rACGT\r>b\rGG\r",
        b">a one\nAC\rGT\n>b\r\nGG\rTT\n>c\n\rAA\n",
        b">a\rAC\n>b\nGG\r\n>c x\r\nTT\n",
        b"> a one\nACGT\n>b two \nGG\n>c\tthree\nAA\n>\x01d\nCC\n>?_e f\nTT\n>g\x01h i \nAC\n>j\n",
        b">a \n>b\n> \n>\t\n>c\x0b\nACGT\n",
        b">s\nACGT\n>?10\nACGT\n>?unk100\nAC\n>?_t\nGG\n",
        b"ACGT\n>x \nAC\n",
        b"2HHB\nMKTAYIAKQR\n",
        b"\n2HHB\n>a \nACGT\n",
        b">a one\nACGT\n>b\t\nGG\n>c\nACGT%%%%\n>d\nAA\n",
        b">gi|5|ref|NM_1.1| some title \nACGT\n>lcl|x y\nGG\n>gb|AB000001.1| t\tu\nAC\n",
        b">x:2-3 t \nACGT\n>x:1-2 u\nGGTT\n",
        b">a one\nACGT\n>a two\nGG\n",
        b">caf\xc3\xa9 \xff\nACGT\n",
    ]
    .iter()
    .map(|text| text.to_vec())
    .collect();
    for eol in [&b"\n"[..], b"\r\n", b"\r"] {
        for past in 0..4 {
            // The first record's data ends `past` bytes around the end of the reader's buffer.
            let mut text = b">long one \n".to_vec();
            text.resize(8189 + past, b'A');
            text.extend_from_slice(eol);
            text.extend_from_slice(b">b two\t");
            text.extend_from_slice(eol);
            text.extend_from_slice(b"CC\rGG\nTT");
            texts.push(text);
        }
    }
    // A defline over several windows, and enough lines for several buffers.
    let mut text = b">d ".to_vec();
    text.resize(20000, b'x');
    text.extend_from_slice(b" \n");
    for line in 0..300 {
        text.extend_from_slice(format!(">r{line} t\nACGTNACGTTGCA\r\nACGT\n").as_bytes());
    }
    texts.push(text);
    texts
}

/// What a registration keeps under its handle.
type Kept = (u32, Vec<FastaRecord>, String, KeptDeflines);

fn kept(handle: u32) -> Option<Kept> {
    let entry = store().lock().unwrap().entries.remove(&handle)?;
    Some((
        entry.role,
        entry.records,
        format!("{:?}", entry.end),
        entry.deflines,
    ))
}

/// An answer without its handles, which count up.
fn unnumbered(answer: &str) -> String {
    let mut parts = answer.split("\"handle\":");
    let mut out = parts.next().unwrap_or_default().to_string();
    for part in parts {
        out.push_str(part.trim_start_matches(|c: char| c.is_ascii_digit()));
    }
    out
}

/// The deflines as `register` found them before the scan kept their lines: from the whole text and
/// the records' places in it.
fn deflines_of_the_text(
    bytes: &[u8],
    config: ReaderConfig,
    scanned: &[scan::ScanRecord],
    records: &[FastaRecord],
) -> KeptDeflines {
    let made = |line: &[u8], title: &[u8]| line.first() == Some(&b'>') && &line[1..] == title;
    let mut deflines = Vec::new();
    for (index, (scan, record)) in scanned.iter().zip(records).enumerate() {
        let range = scan.header_offset as usize..scan.sequence_offset as usize;
        let line = &bytes[range.clone()];
        let line = line.strip_suffix(b"\n").unwrap_or(line);
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if line.is_empty() || made(line, &record.title) {
            continue;
        }
        let mut alone = FastaInputSource::from_bytes(&bytes[range], config.with_defline(true));
        let read = alone.next_sequence(&mut |_| Ok(())).ok();
        let Some(kept) = read.filter(|kept| kept.title == record.title) else {
            return read_all_deflines(Input::from(bytes), config, records.len()).unwrap();
        };
        if let Some(defline) = kept
            .archive_defline()
            .filter(|defline| !made(defline, &record.title))
        {
            deflines.push((index, defline.into()));
        }
    }
    deflines
}

#[test]
fn an_input_of_the_host_registers_as_its_bytes() {
    let mut registered = 0;
    for text in texts() {
        for (program, role) in [("blastn", 0), ("blastn", 1), ("blastp", 0), ("blastp", 1)] {
            for (loaders, ids) in [(true, false), (false, false), (true, true)] {
                let what = format!("{program} {role} {loaders} {ids} {}", text.escape_ascii());
                let what = &what[..what.len().min(200)];
                let of_bytes = captured::register(program, role, loaders, ids, &text);
                let held = of_bytes.as_ref().ok().and_then(|(handle, _)| kept(*handle));
                if let Some((_, records, _, deflines)) = &held {
                    registered += 1;
                    let config = reader_config(Program::parse(program).unwrap(), role, loaders)
                        .with_parse_deflines(ids);
                    let scanned = scan::scan_ncbi(&text, config).unwrap();
                    let config = config.with_archive_unknown();
                    let before = deflines_of_the_text(&text, config, &scanned.records, records);
                    assert_eq!(*deflines, before, "{what}: deflines");
                }
                for window in WINDOWS {
                    on_host(&[&text], window, None);
                    captured::take();
                    let of_host = super::register(
                        program,
                        role,
                        loaders,
                        ids,
                        &HostInput::new(0, text.len(), &Cell::new(false)),
                    );
                    let columns = captured::take();
                    let asked = reads();
                    assert_eq!(asked == 0, text.is_empty(), "{what} {window}");
                    match (&of_bytes, of_host) {
                        (Ok((_, bytes_answer)), Ok((handle, answer))) => {
                            let answer = columns.register_json(&answer);
                            assert_eq!(
                                unnumbered(&answer),
                                unnumbered(bytes_answer),
                                "{what} {window}"
                            );
                            assert_eq!(kept(handle), held, "{what} {window}");
                        }
                        (Err(error), Err(host_error)) => {
                            assert_eq!(&host_error, error, "{what} {window}")
                        }
                        (bytes, host) => panic!("{what} {window}: {bytes:?} and {host:?}"),
                    }
                }
            }
        }
    }
    assert!(registered > 200, "{registered}");
}

#[test]
fn inputs_of_the_host_read_together_are_their_bytes() {
    let texts = texts();
    let subject = b">s1 t \nACGTACGT\n>s2\nGG\n".to_vec();
    let words = ["blastn", "-query", "q", "-subject", "s", "-parse_deflines"];
    let mut registered = 0;
    let pairs = texts
        .iter()
        .flat_map(|text| [(text, &subject), (&subject, text), (text, text)]);
    for (query, subject) in pairs {
        let what = format!("{:?} {:?}", query.escape_ascii().to_string(), subject.len());
        let what = &what[..what.len().min(200)];
        let of_bytes = captured::register_inputs(&words, query, subject);
        let held = of_bytes
            .as_ref()
            .ok()
            .map(|(query, subject, _)| (kept(*query), kept(*subject)));
        registered += usize::from(held.is_some());
        for window in WINDOWS {
            on_host(&[query, subject], window, None);
            captured::take();
            let failed = Cell::new(false);
            let of_host = super::register_inputs(
                &words,
                &HostInput::new(0, query.len(), &failed),
                &HostInput::new(1, subject.len(), &failed),
            );
            let columns = captured::take();
            reads();
            match (&of_bytes, of_host) {
                (Ok((_, _, bytes_answer)), Ok((query, subject, answer))) => {
                    let answer = columns.inputs_json(&answer);
                    assert_eq!(
                        unnumbered(&answer),
                        unnumbered(bytes_answer),
                        "{what} {window}"
                    );
                    assert_eq!(Some((kept(query), kept(subject))), held, "{what} {window}");
                }
                (Err(error), Err(host_error)) => assert_eq!(&host_error, error, "{what} {window}"),
                (bytes, host) => panic!("{what} {window}: {bytes:?} and {host:?}"),
            }
        }
    }
    assert!(registered > 20, "{registered}");
}

// A read that the host fails, in any pass, is the host's failure, never a verdict or records of the
// bytes before it; the host is not asked again.
#[test]
fn a_read_that_the_host_fails_is_no_answer_about_the_input() {
    let words = ["blastn", "-query", "q", "-subject", "s", "-parse_deflines"];
    let good = &b">a one \nACGT\n>b\tx\nGG\n"[..];
    let bad = &b">a one\nACGT\n>b\nACGT%%%%\n"[..];
    let id = &b"2HHB\n>a\nACGT\n"[..];
    for (text, role) in [(good, 0), (good, 1), (bad, 0), (bad, 1), (id, 0)] {
        let register = || {
            let failed = Cell::new(false);
            let input = HostInput::new(0, text.len(), &failed);
            super::register("blastn", role, true, false, &input).map(|_| ())
        };
        on_host(&[text], 5, None);
        let whole = register();
        let asked = reads();
        // Several windows and passes, but for the Seq-id that the scan refuses in the first window.
        match text == id {
            true => assert_eq!(asked, 1),
            false => assert!(asked > 2 * text.len() / 5, "{role} {asked}"),
        }
        for answers in 0..asked {
            on_host(&[text], 5, Some(answers));
            captured::take();
            assert_eq!(
                register(),
                Err(HOST_READ_FAILED.to_string()),
                "{role} {answers}"
            );
            assert!(captured::take().fields().is_empty(), "nothing is sent");
            assert_eq!(reads(), answers + 1);
        }
        on_host(&[text], 5, None);
        assert_eq!(register(), whole, "the next call");
    }
    for (query, subject) in [
        (good, good),
        (bad, good),
        (good, bad),
        (id, good),
        (good, id),
    ] {
        let register = || {
            let failed = Cell::new(false);
            let query = HostInput::new(0, query.len(), &failed);
            let subject = HostInput::new(1, subject.len(), &failed);
            super::register_inputs(&words, &query, &subject).map(|_| ())
        };
        on_host(&[query, subject], 5, None);
        let whole = register();
        for answers in 0..reads() {
            on_host(&[query, subject], 5, Some(answers));
            assert_eq!(register(), Err(HOST_READ_FAILED.to_string()), "{answers}");
            assert_eq!(reads(), answers + 1);
        }
        on_host(&[query, subject], 5, None);
        assert_eq!(register(), whole, "the next call");
    }
}
