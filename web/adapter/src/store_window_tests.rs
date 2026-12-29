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
        // NCBI's line reader joins the third record's line to the second's, whose title ends at the
        // tab.
        b"\n>a\rACGTACGTACGT\r>x\ty\n>w \r\nGGCCATTACG\n",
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
type Kept = (u32, Vec<FastaRecord>, String, DeflineLines);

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

/// The deflines of the first `count` records that `>` and the title do not give, from the reader's
/// own reading of the whole text with its deflines kept, as the command line reads a file for the
/// archive.
fn read_all_deflines(bytes: &[u8], config: ReaderConfig, count: usize) -> DeflineLines {
    let mut source = FastaInputSource::from_bytes(bytes, config.with_defline(true));
    let mut deflines = Vec::new();
    for index in 0..count {
        let record = source.next_sequence(&mut |_| Ok(())).unwrap();
        if let Some(defline) = record.archive_defline() {
            if defline != [b">", &record.title[..]].concat() {
                deflines.push((index, defline.into()));
            }
        }
    }
    deflines
}

#[test]
fn an_input_of_the_host_registers_as_its_bytes() {
    let (mut registered, mut kept_deflines) = (0, 0);
    for text in texts() {
        for (program, role) in [("blastn", 0), ("blastn", 1), ("blastp", 0), ("blastp", 1)] {
            for (loaders, ids) in [(true, false), (false, false), (true, true)] {
                let what = format!("{program} {role} {loaders} {ids} {}", text.escape_ascii());
                let what = &what[..what.len().min(200)];
                let of_bytes = captured::register(program, role, loaders, ids, &text);
                let held = of_bytes.as_ref().ok().and_then(|(handle, _)| kept(*handle));
                if let Some((_, records, _, deflines)) = &held {
                    registered += 1;
                    let config = reader_config(Program::parse(program).unwrap(), role, loaders);
                    // No run takes a handle read with `-parse_deflines`: it keeps none.
                    let read = match ids {
                        true => Vec::new(),
                        false => read_all_deflines(&text, config, records.len()),
                    };
                    kept_deflines += read.len();
                    assert_eq!(*deflines, read, "{what}: deflines");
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
    assert!(kept_deflines > 100, "{kept_deflines}");
}

// NCBI BLAST+ 2.17.0's archive of this file shows the second record's defline as below: its line
// reader joins two lines, and the title ends at the tab.
#[test]
fn the_archive_gets_the_defline_that_the_reader_read() {
    let text = b"\n>a\rACGTACGTACGT\r>x\ty\n>w \r\nGGCCATTACG\n";
    for role in [ROLE_QUERY, ROLE_SUBJECT] {
        let (handle, _) = super::register("blastn", role, true, false, text).unwrap();
        let (_, records, _, deflines) = kept(handle).unwrap();
        assert_eq!(records[1].title, b"x");
        assert_eq!(deflines, [(1, b">x\ty>w "[..].into())]);
    }
    captured::take();
}

// The archive's deflines are the lines that the scan kept, not copies of them.
#[test]
fn a_kept_defline_is_held_once() {
    let text = b">a \nAC\n>b\nAC\n>?_c\td\nAC\n>\x01\nAC\n>e \nAC\n";
    let config = reader_config(Program::Blastn, ROLE_SUBJECT, true);
    let kept = |config| {
        let sink = WithDeflines::of(&config);
        let read = scan::read_scanned(Input::from(text), config, sink, |_| ());
        read.unwrap().unwrap().0
    };
    let of_ids = kept(config.with_parse_deflines(true));
    assert_eq!((of_ids.records.len(), of_ids.lines.len()), (5, 0));
    let lines = kept(config).lines;
    let places = |lines: &DeflineLines| -> Vec<_> {
        let place = |(index, line): &(usize, Box<[u8]>)| (*index, line.as_ptr());
        lines.iter().map(place).collect()
    };
    let scanned = places(&lines);
    assert_eq!(scanned.len(), 4);
    let mut source = FastaInputSource::from_bytes(text, config);
    let records = read_all(&mut source, &mut |_| Ok(())).unwrap();
    // The third line is `>` and its title after all, and the records end before the last one.
    let deflines = archive_deflines(lines, &records[..4]);
    assert_eq!(places(&deflines), scanned[..2]);
    assert_eq!(*deflines[1].1, b">c\td"[..]);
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
    // A window of 5 holds the whole first line that is a Seq-id; one of 3 ends in it.
    let calls = [(good, 0), (good, 1), (bad, 0), (bad, 1), (id, 0)];
    for ((text, role), window) in calls.into_iter().flat_map(|call| [(call, 5), (call, 3)]) {
        let register = || {
            let failed = Cell::new(false);
            let input = HostInput::new(0, text.len(), &failed);
            super::register("blastn", role, true, false, &input).map(|_| ())
        };
        on_host(&[text], window, None);
        let whole = register();
        let asked = reads();
        // Every window once; but whether a query is blank is asked first, for which windows this
        // short are read again, unless the scan refuses the query there (the Seq-id).
        let readings = if role == ROLE_QUERY && text != id {
            2
        } else {
            1
        };
        assert_eq!(asked, readings * text.len().div_ceil(window), "{role}");
        for answers in 0..asked {
            on_host(&[text], window, Some(answers));
            captured::take();
            assert_eq!(
                register(),
                Err(HOST_READ_FAILED.to_string()),
                "{role} {answers}"
            );
            assert!(captured::take().fields().is_empty(), "nothing is sent");
            assert_eq!(reads(), answers + 1);
        }
        on_host(&[text], window, None);
        assert_eq!(register(), whole, "the next call");
    }
    let calls = [
        (good, good),
        (bad, good),
        (good, bad),
        (id, good),
        (good, id),
    ];
    for ((query, subject), window) in calls.into_iter().flat_map(|call| [(call, 5), (call, 3)]) {
        let register = || {
            let failed = Cell::new(false);
            let query = HostInput::new(0, query.len(), &failed);
            let subject = HostInput::new(1, subject.len(), &failed);
            super::register_inputs(&words, &query, &subject).map(|_| ())
        };
        on_host(&[query, subject], window, None);
        let whole = register();
        for answers in 0..reads() {
            on_host(&[query, subject], window, Some(answers));
            assert_eq!(register(), Err(HOST_READ_FAILED.to_string()), "{answers}");
            assert_eq!(reads(), answers + 1);
        }
        on_host(&[query, subject], window, None);
        assert_eq!(register(), whole, "the next call");
    }
}

// The host gives each window once: the scan takes the bytes that the reader reads.
#[test]
fn an_input_of_the_host_is_read_once() {
    const WINDOW: usize = 4096;
    let mut text = Vec::new();
    for record in 0..3000 {
        text.extend_from_slice(format!(">r{record} t\nACGTNACGTTGCA\nACGT\n").as_bytes());
    }
    let windows = text.len().div_ceil(WINDOW);
    for role in [ROLE_QUERY, ROLE_SUBJECT] {
        for ids in [false, true] {
            on_host(&[&text], WINDOW, None);
            let failed = Cell::new(false);
            let input = HostInput::new(0, text.len(), &failed);
            let (handle, _) = super::register("blastn", role, true, ids, &input).unwrap();
            assert_eq!(kept(handle).unwrap().1.len(), 3000);
            assert_eq!(reads(), windows, "{role} {ids}");
        }
    }
    let words = ["blastn", "-query", "q", "-subject", "s", "-parse_deflines"];
    for words in [&words[..], &words[..5]] {
        on_host(&[&text, &text], WINDOW, None);
        let failed = Cell::new(false);
        let query = HostInput::new(0, text.len(), &failed);
        let subject = HostInput::new(1, text.len(), &failed);
        let (query, subject, _) = super::register_inputs(words, &query, &subject).unwrap();
        assert_eq!(kept(query).unwrap().1.len(), 3000);
        assert_eq!(kept(subject).unwrap().1.len(), 3000);
        assert_eq!(reads(), 2 * windows, "{words:?}");
    }
    captured::take();
}

// A record that the scan refuses after other records: an error of the records before it comes
// first, and the subject's before the query's.
#[test]
fn a_record_refused_after_others_gives_the_first_error() {
    let long = b">z\n>?2147483647\nAC\n";
    let twice = b">a\nAC\n>a\nAC\n";
    let one = b">b\nAC\n".to_vec();
    let (twice_long, long_twice) = ([&twice[..], long].concat(), [&long[..], twice].concat());
    let one_long = [&one[..], long].concat();
    let refused = |role| format!("a {role} record longer than 2147483647 letters is not supported");
    let words = ["blastn", "-query", "q", "-subject", "s", "-parse_deflines"];
    for (query, subject, error) in [
        (
            &one,
            &twice_long,
            "two subject records have the Seq-id lcl|a".to_string(),
        ),
        (&one, &long_twice, refused("subject")),
        (&one_long, &one, refused("query")),
        (&twice_long, &one, refused("query")),
        (
            &twice_long,
            &twice.to_vec(),
            "two subject records have the Seq-id lcl|a".to_string(),
        ),
    ] {
        let said = super::register_inputs(&words, query, subject).unwrap_err();
        assert!(said.contains(&error), "{error}: {said}");
    }
    captured::take();
}
