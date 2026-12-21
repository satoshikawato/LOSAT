//! The exports of ABI v2 that give the letters of one record (`losat_web2_letters_begin`,
//! `_chunk`, `_end`; docs/web/abi_v2.md §4, §5, §9): the letters of stream 14 and the *letters*
//! response, a gap line longer than one chunk of the stream, the end of the reading at the record's
//! end, and the errors. `scan_ncbi_properties.rs` checks the letters against the engine's reader on
//! generated inputs.

use std::sync::Mutex;

use losat_web_adapter::emit::{CHUNK, EMITTED, STREAM_LETTERS, STREAM_RESPONSE};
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
fn begin(program: &str, role: u32, parse_deflines: u32, record: u32) -> i32 {
    // SAFETY: the program is a live buffer of its length.
    unsafe {
        losat_web2_letters_begin(
            program.as_ptr(),
            program.len(),
            role,
            1,
            parse_deflines,
            record,
        )
    }
}

fn chunk(handle: i32, bytes: &[u8]) -> i32 {
    // SAFETY: the bytes are a live buffer of their length.
    unsafe { losat_web2_letters_chunk(handle as u32, bytes.as_ptr(), bytes.len()) }
}

/// The letters that the exports give, with their number from the response.
fn end(handle: i32) -> Result<Vec<u8>, String> {
    if losat_web2_letters_end(handle as u32) != 0 {
        return Err(last_error());
    }
    let mut emitted = taken();
    let (stream, response) = emitted.pop().unwrap();
    assert_eq!(stream, STREAM_RESPONSE);
    let mut letters = Vec::new();
    for (stream, chunk) in emitted {
        assert_eq!(stream, STREAM_LETTERS);
        assert!(!chunk.is_empty() && chunk.len() <= CHUNK);
        letters.extend_from_slice(&chunk);
    }
    assert_eq!(
        String::from_utf8(response).unwrap(),
        format!("{{\"length\":{}}}", letters.len())
    );
    Ok(letters)
}

#[test]
fn a_record_gives_the_letters_that_the_reader_stores() {
    let _turn = turn();
    taken();
    let input = b">a\nACGT\n>b two\nac-gu nn\n>?3\nGG;x\n>c\nTT\n";
    let handle = begin("blastn", 0, 0, 1);
    assert!(handle >= 1, "{}", last_error());
    // The record has ended once the defline of the next one is read: more bytes change nothing.
    let given: Vec<i32> = input
        .iter()
        .map(|byte| chunk(handle, std::slice::from_ref(byte)))
        .collect();
    let next = input.windows(2).position(|pair| pair == b">c").unwrap();
    let want: Vec<i32> = (0..input.len()).map(|at| i32::from(at > next)).collect();
    assert_eq!(given, want);
    assert_eq!(end(handle).unwrap(), b"ACGTNNNNNGG");
    assert_eq!(losat_web2_letters_end(handle as u32), -1);
    assert_eq!(last_error(), format!("unknown letter reading {handle}"));

    // The input's last record ends with the input; protein input stores `X` for a gap line.
    let handle = begin("blastx", 1, 0, 0);
    assert_eq!(chunk(handle, b">p\nmkuv*\n>?2\n"), 0);
    assert_eq!(end(handle).unwrap(), b"MKUV*XX");
    // A record without letters.
    let handle = begin("blastp", 0, 0, 0);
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
        let handle = begin(program, 1, parse_deflines, 0);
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

// A gap line of more letters than one chunk of the stream goes out in whole chunks.
#[test]
fn a_long_gap_line_goes_out_in_chunks() {
    let _turn = turn();
    taken();
    let gap = 2 * CHUNK + 5;
    let handle = begin("tblastn", 1, 0, 0);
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
        let handle = begin("blastn", 0, 0, 0);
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
    let handle = begin("blastn", 0, 0, 0);
    assert_eq!(chunk(handle, b">a\nAC\n>b\n@@@@@@@@\n"), 1);
    assert_eq!(end(handle).unwrap(), b"AC");
    // The error of the input's last line comes with the end of the input.
    let handle = begin("blastn", 0, 0, 0);
    assert_eq!(chunk(handle, b">a\n@@@@@@@@"), 0);
    assert!(end(handle).unwrap_err().contains("plausible data"));
    // The input has no such record.
    let handle = begin("blastn", 0, 0, 2);
    assert_eq!(chunk(handle, b">a\nAC\n>b\nGG\n"), 0);
    assert_eq!(
        end(handle).unwrap_err(),
        "record 2 is not in the input, which has 2 records"
    );
    // The arguments of `scan_begin`.
    for (program, role, message) in [("blastq", 0, "blastq"), ("blastn", 2, "2")] {
        assert_eq!(begin(program, role, 0, 0), -1);
        assert!(last_error().contains(message), "{}", last_error());
    }
    assert_eq!(chunk(9_999_999, b"A"), -1);
    assert_eq!(last_error(), "unknown letter reading 9999999");
}
