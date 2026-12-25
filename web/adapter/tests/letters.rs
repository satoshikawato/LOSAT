//! The exports of ABI v2 that give the letters of records (`losat_web2_letters_begin`, `_chunk`,
//! `_end`; docs/web/abi_v2.md §4, §5): the frames of stream 14, for one record and for several of
//! one reading, a gap line longer than one frame, the end of the reading at the last wanted
//! record's end, and the errors. `scan_ncbi_properties.rs` checks the letters against the engine's
//! reader on generated inputs.

use std::sync::Mutex;

use losat_web_adapter::emit::{CHUNK, EMITTED, STREAM_LETTERS};
use losat_web_adapter::{
    losat_web2_last_error_len, losat_web2_last_error_ptr, losat_web2_letters_begin,
    losat_web2_letters_chunk, losat_web2_letters_end,
};

/// The module has one last error: the tests take turns to call the exports and read it.
static CALLS: Mutex<()> = Mutex::new(());

fn turn() -> std::sync::MutexGuard<'static, ()> {
    CALLS
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner())
}

fn last_error() -> String {
    let (ptr, len) = (losat_web2_last_error_ptr(), losat_web2_last_error_len());
    // SAFETY: the last error stays in place until the next export call.
    String::from_utf8(unsafe { std::slice::from_raw_parts(ptr, len) }.to_vec()).unwrap()
}

fn taken() -> Vec<(u32, Vec<u8>)> {
    EMITTED.with(|emitted| std::mem::take(&mut *emitted.borrow_mut()))
}

/// `letters_begin` of `program`'s input of `role` with the data loaders on.
fn begin(program: &str, role: u32, parse_deflines: u32, records: &[u32]) -> i32 {
    let numbers: Vec<u8> = records
        .iter()
        .flat_map(|record| record.to_le_bytes())
        .collect();
    begin_bytes(program, role, parse_deflines, &numbers)
}

fn begin_bytes(program: &str, role: u32, parse_deflines: u32, records: &[u8]) -> i32 {
    // SAFETY: the program and the records are live buffers of their lengths.
    unsafe {
        losat_web2_letters_begin(
            program.as_ptr(),
            program.len(),
            role,
            1,
            parse_deflines,
            0,
            records.as_ptr(),
            records.len(),
        )
    }
}

fn chunk(handle: i32, bytes: &[u8]) -> i32 {
    // SAFETY: the bytes are a live buffer of their length.
    unsafe { losat_web2_letters_chunk(handle as u32, bytes.as_ptr(), bytes.len()) }
}

/// The letters that the exports gave since the last call, by record, in the order they came.
fn by_record() -> Vec<(u32, Vec<u8>)> {
    let mut records: Vec<(u32, Vec<u8>)> = Vec::new();
    for (stream, frame) in taken() {
        assert_eq!(stream, STREAM_LETTERS);
        assert!(frame.len() > 4 && frame.len() <= CHUNK);
        let (number, letters) = frame.split_at(4);
        let number = u32::from_le_bytes(number.try_into().unwrap());
        match records.last_mut() {
            Some((record, before)) if *record == number => before.extend_from_slice(letters),
            _ => records.push((number, letters.to_vec())),
        }
    }
    records
}

/// Ends the reading: the letters of the records that have any.
fn end_all(handle: i32) -> Result<Vec<(u32, Vec<u8>)>, String> {
    if losat_web2_letters_end(handle as u32) != 0 {
        return Err(last_error());
    }
    Ok(by_record())
}

/// Ends the reading of one record: its letters.
fn end(handle: i32) -> Result<Vec<u8>, String> {
    let mut records = end_all(handle)?;
    assert!(records.len() <= 1);
    Ok(records.pop().map_or_else(Vec::new, |(_, letters)| letters))
}

#[test]
fn a_record_gives_the_letters_that_the_reader_stores() {
    let _turn = turn();
    taken();
    let input = b">a\nACGT\n>b two\nac-gu nn\n>?3\nGG;x\n>c\nTT\n";
    let handle = begin("blastn", 0, 0, &[1]);
    assert!(handle >= 1, "{}", last_error());
    // The record has ended once the defline of the next one is read: more bytes change nothing.
    let given: Vec<i32> = input
        .iter()
        .map(|byte| chunk(handle, std::slice::from_ref(byte)))
        .collect();
    let next = input.windows(2).position(|pair| pair == b">c").unwrap();
    let want: Vec<i32> = (0..input.len()).map(|at| i32::from(at > next)).collect();
    assert_eq!(given, want);
    assert_eq!(end_all(handle).unwrap(), [(1, b"ACGTNNNNNGG".to_vec())]);
    assert_eq!(losat_web2_letters_end(handle as u32), -1);
    assert_eq!(last_error(), format!("unknown letter reading {handle}"));

    // The input's last record ends with the input; protein input stores `X` for a gap line.
    let handle = begin("blastx", 1, 0, &[0]);
    assert_eq!(chunk(handle, b">p\nmkuv*\n>?2\n"), 0);
    assert_eq!(end(handle).unwrap(), b"MKUV*XX");
    // A record without letters.
    let handle = begin("blastp", 0, 0, &[0]);
    assert_eq!(chunk(handle, b">p\n"), 0);
    assert_eq!(end(handle).unwrap(), b"");
}

// With `-parse_deflines` a Seq-id that names the other molecule makes the reader read the record in
// that molecule's alphabet (line RG-XT item X7-5).
#[test]
fn a_record_named_the_other_molecule_is_read_in_its_alphabet() {
    let _turn = turn();
    taken();
    let read = |program: &str, parse_deflines: u32, bytes: &[u8]| {
        let handle = begin(program, 1, parse_deflines, &[0]);
        assert_eq!(chunk(handle, bytes), 0);
        end(handle).unwrap()
    };
    let protein = b">sp|P99995.1|NAME_W\nACGEFLPQ\n";
    assert_eq!(read("blastn", 1, protein), b"ACGNNNNN");
    assert_eq!(read("blastn", 0, protein), b"ACG");
    let trace = b">gnl|TI|12345 trace\nMKVLEFAAGIVA\n";
    assert_eq!(read("blastp", 1, trace), b"MKVAAGVA");
    assert_eq!(read("blastp", 0, trace), b"MKVLEFAAGIVA");
}

// One reading gives the letters of every record asked for, each with its number, and ends with the
// last of them. The inputs are those that a host gives whole: an old Mac's file (CR) joined with a
// file of LF, and lines that end in CR CR LF.
#[test]
fn a_reading_gives_the_letters_of_several_records() {
    let _turn = turn();
    taken();
    // NCBI's line reader takes the line end that it met first, and the other one after it.
    let mac = b">a\rAC\rGT\r>b\rGG\r>c x\n>?4\nTT\n>d\n>e\nCC\nA\n>f\nG\n";
    let old = b">a\r\r\nAC\r\r\nGT\r\r\n>b\r\r\nGG\r\r\n>c x\r\r\n>?4\r\r\nTT\r\r\n>d\r\r\n>e\r\r\nCC\r\r\nA\r\r\n>f\r\r\nG\r\r\n";
    for input in [&mac[..], &old[..]] {
        let one = |record: u32| {
            let handle = begin("blastn", 1, 0, &[record]);
            input.chunks(7).for_each(|piece| {
                assert!(chunk(handle, piece) >= 0, "{}", last_error());
            });
            end(handle).unwrap()
        };
        let alone: Vec<Vec<u8>> = (0..6).map(one).collect();
        assert_eq!(alone, [&b"ACGT"[..], b"GG", b"NNNNTT", b"", b"CCA", b"G"]);
        for wanted in [&[0, 1, 2, 3, 4, 5][..], &[1, 2, 4], &[0, 5], &[3], &[2, 3]] {
            // A record without letters has no frame.
            let want: Vec<(u32, Vec<u8>)> = wanted
                .iter()
                .map(|&record| (record, alone[record as usize].clone()))
                .filter(|(_, letters)| !letters.is_empty())
                .collect();
            for piece in [1, 7, input.len()] {
                let handle = begin("blastn", 1, 0, wanted);
                let given: Vec<i32> = input.chunks(piece).map(|b| chunk(handle, b)).collect();
                // The last record ends with the input, every other one at the next defline.
                assert_eq!(given.contains(&1), !wanted.contains(&5), "{wanted:?}");
                assert_eq!(end_all(handle).unwrap(), want, "{wanted:?} by {piece}");
            }
        }
    }
    // The letters of a record are there at its end, before the reading's; the reader's error at a
    // wanted record comes after the letters of the one before it, and an error past them never.
    let handle = begin("blastn", 0, 0, &[0, 1]);
    assert_eq!(chunk(handle, b">a\nAC\n>b\nG"), 0);
    assert_eq!(by_record(), [(0, b"AC".to_vec())]);
    assert_eq!(chunk(handle, b"G\n>c\n@@@@@@@@\n"), 1);
    assert_eq!(end_all(handle).unwrap(), [(1, b"GG".to_vec())]);
    let handle = begin("blastn", 0, 0, &[0, 2]);
    assert_eq!(chunk(handle, b">a\nAC\n>b\nGG\n>c\n@@@@@@@@\n"), -1);
    assert!(last_error().contains("Near line 6"), "{}", last_error());
    assert_eq!(by_record(), [(0, b"AC".to_vec())]);
    // The input ends before a wanted record.
    let handle = begin("blastn", 0, 0, &[1, 4]);
    assert_eq!(chunk(handle, b">a\nAC\n>b\nGG\n>c\nT\n"), 0);
    assert_eq!(
        end_all(handle).unwrap_err(),
        "record 4 is not in the input, which has 3 records"
    );
    taken();
    // The list of the records: rising 32-bit numbers. An empty one needs nothing of the input.
    for (records, message) in [
        (
            &[2, 1][..],
            "the records to read are not in rising order: 1 comes after 2",
        ),
        (
            &[0, 3, 3],
            "the records to read are not in rising order: 3 comes after 3",
        ),
    ] {
        assert_eq!(begin("blastn", 0, 0, records), -1);
        assert_eq!(last_error(), message);
    }
    assert_eq!(begin_bytes("blastn", 0, 0, &[0, 0, 0, 0, 1]), -1);
    assert_eq!(last_error(), "the records to read are not 32-bit numbers");
    let handle = begin("blastn", 0, 0, &[]);
    assert_eq!(chunk(handle, b">a\nAC\n"), 1);
    assert_eq!(end_all(handle).unwrap(), []);
    // The largest number.
    let handle = begin("blastn", 0, 0, &[0, u32::MAX]);
    assert_eq!(chunk(handle, b">a\nAC\n"), 0);
    assert_eq!(
        end_all(handle).unwrap_err(),
        "record 4294967295 is not in the input, which has 1 records"
    );
    taken();
}

// A gap line of more letters than one frame of the stream goes out in full frames.
#[test]
fn a_long_gap_line_goes_out_in_chunks() {
    let _turn = turn();
    taken();
    let gap = 2 * CHUNK + 5;
    let handle = begin("tblastn", 1, 0, &[0]);
    assert_eq!(
        chunk(handle, format!(">g\nACG\n>?{gap}\nT\n").as_bytes()),
        0
    );
    let sizes: Vec<usize> =
        EMITTED.with(|emitted| emitted.borrow().iter().map(|(_, c)| c.len()).collect());
    assert_eq!(sizes, [CHUNK, CHUNK]);
    let letters = end(handle).unwrap();
    assert_eq!(letters.len(), gap + 4);
    assert!(letters.starts_with(b"ACGN") && letters.ends_with(b"NT"));
}

#[test]
fn a_reading_fails_in_the_readers_words() {
    let _turn = turn();
    taken();
    let refused = |bytes: &[u8]| {
        let handle = begin("blastn", 0, 0, &[0]);
        assert_eq!(chunk(handle, bytes), -1);
        let message = last_error();
        // The handle is dropped with the error.
        assert_eq!(losat_web2_letters_end(handle as u32), -1);
        assert_eq!(last_error(), format!("unknown letter reading {handle}"));
        message
    };
    assert_eq!(
        refused(b">a\n@@@@@@@@\nACGT\n"),
        "FASTA input: Near line 2, there's a line that doesn't look like plausible data, but it's not marked as defline or comment."
    );
    taken();
    // A record after the wanted one is not read.
    let handle = begin("blastn", 0, 0, &[0]);
    assert_eq!(chunk(handle, b">a\nAC\n>b\n@@@@@@@@\n"), 1);
    assert_eq!(end(handle).unwrap(), b"AC");
    // The error of the input's last line comes with the end of the input.
    let handle = begin("blastn", 0, 0, &[0]);
    assert_eq!(chunk(handle, b">a\n@@@@@@@@"), 0);
    assert!(end(handle).unwrap_err().contains("plausible data"));
    // The input has no such record.
    let handle = begin("blastn", 0, 0, &[2]);
    assert_eq!(chunk(handle, b">a\nAC\n>b\nGG\n"), 0);
    assert_eq!(
        end(handle).unwrap_err(),
        "record 2 is not in the input, which has 2 records"
    );
    // The arguments of `scan_begin`.
    for (program, role, message) in [("blastq", 0, "blastq"), ("blastn", 2, "2")] {
        assert_eq!(begin(program, role, 0, &[0]), -1);
        assert!(last_error().contains(message), "{}", last_error());
    }
    assert_eq!(chunk(9_999_999, b"A"), -1);
    assert_eq!(last_error(), "unknown letter reading 9999999");
}
