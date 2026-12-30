use super::*;
use crate::report::archive::RunDiagnostics;

fn scratch(name: &str) -> crate::utils::test_dir::TempDir {
    crate::utils::test_dir::TempDir::unique(&format!("pssm-save-{name}"))
}

/// The ASCII file of `path` as the file buffer of NCBI's Linux build writes it (libstdc++'s: its
/// writes follow the insertions, `InsertedText::writes`), whatever the host.
fn linux_file(path: &std::path::Path) -> AsciiFile {
    AsciiFile::with_stdio(Some(std::fs::File::create(path).unwrap()), NcbiStdio::File)
}

/// The ASCII file of `path` as the file buffer of NCBI's macOS build writes it (libc++'s over a
/// 4,096-byte `FILE`: `NcbiStdio::write_ends`), whatever the host.
fn mac_file(path: &std::path::Path) -> AsciiFile {
    AsciiFile::with_stdio(
        Some(std::fs::File::create(path).unwrap()),
        NcbiStdio::MacFile {
            block: 4096,
            lines: false,
        },
    )
}

fn len(path: &std::path::Path) -> u64 {
    std::fs::metadata(path).map_or(0, |meta| meta.len())
}

#[test]
fn padded_char_fills_by_sputc_before_the_character() {
    let mut text = InsertedText::default();
    text.str("ab");
    text.padded_char(3, b'X');
    assert_eq!(text.bytes, b"ab  X");
    let parts: Vec<(&[u8], bool)> = text.insertions().collect();
    assert_eq!(
        parts,
        vec![
            (&b"ab"[..], false),
            (&b" "[..], true),
            (&b" "[..], true),
            (&b"X"[..], false)
        ]
    );
}

#[test]
fn ascii_pssm_header_is_inserted_as_ncbi_inserts_it() {
    // blastfmtutil.cpp:191-193: three `<<` of the long header; :244: a character in a field.
    let scores = vec![[0i32; crate::utils::matrix::BLASTAA_SIZE]];
    let text = crate::algorithm::psiblast::pssm::write_ascii_pssm(&scores, &[1], None, &[]);
    let parts: Vec<(&[u8], bool)> = text.insertions().collect();
    assert_eq!(
        parts[0],
        (
            &b"\nLast position-specific scoring matrix computed\n"[..],
            false
        )
    );
    assert_eq!(parts[1], (&b"         "[..], false));
    // The scores are 0: no digit, width 2, so one fill byte by `sputc` before each letter.
    assert_eq!(parts[2], (&b" "[..], true));
    assert!(!parts[3].1);
    assert_eq!(parts[3].0.len(), 1);
    assert_eq!(parts[4], (&b" "[..], true));
    let joined: Vec<u8> = parts.iter().flat_map(|(bytes, _)| bytes.to_vec()).collect();
    assert_eq!(joined, text.bytes);
}

#[test]
fn ascii_pssm_characters_with_no_width_are_puts() {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:249,260-261
    // Inserting a character with no width (the long header's letters and each row's residue) is a
    // single-byte `put` (sputc).
    let scores = vec![[0i32; crate::utils::matrix::BLASTAA_SIZE]];
    let freqs = vec![[0.0f64; crate::utils::matrix::BLASTAA_SIZE]];
    let long = crate::algorithm::psiblast::pssm::AsciiPssmDiagnostics {
        weighted_residue_freqs: &freqs,
        information_content: &[0.0],
        num_matching_seqs: &[1],
        gapless_column_weights: &[0.0],
    };
    let text = crate::algorithm::psiblast::pssm::write_ascii_pssm(&scores, &[1], Some(long), &[]);
    let parts: Vec<(&[u8], bool)> = text.insertions().collect();
    let threes: Vec<usize> = (0..parts.len())
        .filter(|&at| parts[at] == (&b"   "[..], false))
        .collect();
    assert_eq!(threes.len(), 20);
    for at in threes {
        assert!(parts[at + 1].1, "the header's letter after {at} is a put");
        assert_eq!(parts[at + 1].0.len(), 1);
    }
    let row = parts
        .iter()
        .position(|part| *part == (&b"    1"[..], false))
        .unwrap();
    assert_eq!(parts[row + 1], (&b" "[..], false));
    assert_eq!(parts[row + 2], (&b"A"[..], true));
    assert_eq!(parts[row + 3], (&b"  "[..], false));
}

/// The bytes the stream of `text` has written so far: the end of its buffer's last write.
fn written(text: &InsertedText) -> usize {
    text.writes.last().copied().unwrap_or(0)
}

#[test]
fn ascii_file_holds_a_put_that_fills_its_buffer() {
    // 8190 held: a `put` fills the buffer (8191, nothing written) and the next insertion finds no
    // room, so the buffer and it are written at once (8193); a `sputn` of the same byte writes
    // there (8191), and the next two bytes stay held.
    let dir = scratch("put");
    let held = |put: bool| {
        let path = dir.join(if put { "put.txt" } else { "sputn.txt" });
        let mut text = InsertedText::default();
        for _ in 0..90 {
            text.sputn(&[b'c'; 91]);
        }
        if put {
            text.put(b'V');
        } else {
            text.sputn(b"V");
        }
        let after_letter = written(&text);
        text.sputn(b"  ");
        let mut file = linux_file(&path);
        assert_eq!(len(&path), 0);
        file.insert(&text);
        assert_eq!(len(&path), written(&text) as u64);
        drop(file);
        assert_eq!(len(&path), 8193);
        (after_letter, written(&text))
    };
    assert_eq!(held(true), (0, 8193));
    assert_eq!(held(false), (8191, 8191));
}

#[test]
fn ascii_file_of_macos_writes_by_its_count_of_bytes_not_by_the_insertions() {
    // macOS's file buffer (`MacFile`) writes its first byte alone, then 4,096 bytes an `fwrite`
    // into its `FILE`, which flushes at each 4,096th byte: the same 8,193 bytes the two insertions
    // above make (a `put`, or a `sputn`, of the letter) are written 4,096 and 8,192 bytes
    // in, whatever way the letter was inserted; the last byte stays held until the deletion.
    let dir = scratch("mac_put");
    for put in [true, false] {
        let path = dir.join(if put { "put.txt" } else { "sputn.txt" });
        let mut text = InsertedText::default();
        for _ in 0..90 {
            text.sputn(&[b'c'; 91]);
        }
        if put {
            text.put(b'V');
        } else {
            text.sputn(b"V");
        }
        text.sputn(b"  ");
        let mut file = mac_file(&path);
        assert_eq!(len(&path), 0);
        file.insert(&text);
        assert_eq!(len(&path), 8192);
        drop(file);
        assert_eq!(len(&path), 8193);
    }
}

#[test]
fn ascii_file_writes_its_buffer_where_an_insertion_overflows_it() {
    let dir = scratch("overflow");
    let path = dir.join("a.txt");
    // 101 insertions of 81 bytes: 8181 bytes held (a `sputn` is held while it ends below 8191).
    let mut text = InsertedText::default();
    for _ in 0..101 {
        text.sputn(&[b'a'; 81]);
    }
    assert_eq!(written(&text), 0);
    // The next one ends past 8191: the buffer and it are written at once.
    text.sputn(&[b'b'; 81]);
    assert_eq!(written(&text), 8262);
    // Then 8190 held by `sputn` and the 8191st by the fill's `sputc` (the buffer is full, nothing
    // written); the character's `sputn` finds no room: the buffer and it are written at once.
    for _ in 0..90 {
        text.sputn(&[b'c'; 91]);
    }
    text.padded_char(2, b'd');
    assert_eq!(written(&text), 8262 + 8192);
    // Small insertions into the empty buffer are held,
    text.padded_char(2, b'e');
    assert_eq!(text.writes, [8262, 8262 + 8192]);
    // and the stream writes where its buffer does,
    let mut file = linux_file(&path);
    assert_eq!(len(&path), 0);
    file.insert(&text);
    assert_eq!(len(&path), 8262 + 8192);
    // and its deletion writes what the buffer holds.
    drop(file);
    assert_eq!(len(&path), 8262 + 8192 + 2);
    let bytes = std::fs::read(&path).unwrap();
    assert_eq!(&bytes[8262 + 8190..], b" d e");
    // macOS's stream writes the same 16,456 bytes at its own counts (the first byte, then
    // 4,096 an `fwrite`: 16,384 written at the 16,385th byte, the 72 after it held).
    let mac_path = dir.join("mac.txt");
    let mut file = mac_file(&mac_path);
    file.insert(&text);
    assert_eq!(len(&mac_path), 16384);
    drop(file);
    assert_eq!(std::fs::read(&mac_path).unwrap(), bytes);
}

#[test]
fn a_forked_copy_of_an_ascii_file_writes_nothing() {
    let dir = scratch("fork");
    let copy_at = |path: &std::path::Path| {
        let mut copy = linux_file(path);
        copy.insert(&InsertedText::whole(vec![b'a'; 100]));
        assert_eq!((len(path), copy.held.len()), (0, 100));
        // As in a process forked from the one that opened the file.
        copy.process = copy.process.wrapping_add(1);
        copy
    };
    let path = dir.join("p.txt");
    drop(copy_at(&path));
    assert_eq!(len(&path), 0);
    // The run's end in the forked process, and its next save (into a file of its own here).
    let stream = AsciiStream::default();
    stream.lock().ascii = Some(copy_at(&path));
    stream.end().unwrap();
    assert_eq!(len(&path), 0);
    stream.lock().ascii = Some(copy_at(&path));
    let next = PssmFile {
        path: dir.join("next.txt"),
        replaced: false,
    };
    save_ascii(&stream, &next, &InsertedText::whole(vec![b'b'; 100])).unwrap();
    assert_eq!(len(&path), 0);
    stream.end().unwrap();
    assert_eq!(len(&next.path), 100);
}

#[test]
fn ascii_file_that_did_not_open_takes_nothing() {
    let mut file = AsciiFile::new(None);
    file.insert(&InsertedText::whole(vec![b'a'; 9000]));
    assert!(file.held.is_empty());
}

#[test]
fn ascii_save_deletes_the_last_stream_after_the_next_file_opens() {
    // `GetStream`: the next file is opened (version 0: an existing regular file of the name
    // removed first) before the last save's stream is deleted, whose buffer writes then.
    let dir = scratch("order");
    let first = PssmFile {
        path: dir.join("p.1"),
        replaced: false,
    };
    let second = PssmFile {
        path: dir.join("p.2"),
        replaced: false,
    };
    let stream = AsciiStream::default();
    save_ascii(&stream, &first, &InsertedText::whole(b"first".to_vec())).unwrap();
    assert_eq!(len(&first.path), 0);
    save_ascii(&stream, &second, &InsertedText::whole(b"second".to_vec())).unwrap();
    assert_eq!(std::fs::read(&first.path).unwrap(), b"first");
    assert_eq!(len(&second.path), 0);
    drop(stream);
    assert_eq!(std::fs::read(&second.path).unwrap(), b"second");
}

#[test]
fn ascii_saves_of_one_name_overlay_or_replace_the_file_as_ncbi() {
    let dir = scratch("overlay");
    // A numbered name (or a device): truncated in place, the same file; the last save's bytes
    // land at offset 0 after the truncation, the next save's over them at the stream's end.
    let numbered = PssmFile {
        path: dir.join("n"),
        replaced: false,
    };
    let stream = AsciiStream::default();
    save_ascii(
        &stream,
        &numbered,
        &InsertedText::whole(b"AAAAAAAAAA".to_vec()),
    )
    .unwrap();
    save_ascii(&stream, &numbered, &InsertedText::whole(b"BBBB".to_vec())).unwrap();
    assert_eq!(std::fs::read(&numbered.path).unwrap(), b"AAAAAAAAAA");
    drop(stream);
    assert_eq!(std::fs::read(&numbered.path).unwrap(), b"BBBBAAAAAA");
    // Version 0: the regular file is removed and made again; the last stream writes to the
    // removed file.
    let replaced = PssmFile {
        path: dir.join("r"),
        replaced: true,
    };
    let stream = AsciiStream::default();
    save_ascii(
        &stream,
        &replaced,
        &InsertedText::whole(b"AAAAAAAAAA".to_vec()),
    )
    .unwrap();
    save_ascii(&stream, &replaced, &InsertedText::whole(b"BBBB".to_vec())).unwrap();
    drop(stream);
    assert_eq!(std::fs::read(&replaced.path).unwrap(), b"BBBB");
}

/// The text of `error`, a write failure: NCBI's posts, then `BLAST failed to write output`, exit
/// status 6 (`NativeError::write_failure_after`; Owner decision RGCUT-1, 2026-12-04, Q-RGCUT=A,
/// and 「失敗時は exit 6 に直す」, 2026-12-05, Q-WQA3=A).
fn write_failure_text(error: anyhow::Error) -> String {
    let native = error
        .downcast_ref::<crate::cli::NativeError>()
        .unwrap_or_else(|| panic!("{error}"));
    assert_eq!(native.exit, 6, "{error}");
    String::from_utf8_lossy(&native.text()).into_owned()
}

/// NCBI's post of the object stream's first write of its buffer, of `bytes` bytes of text written
/// at once, into a file that did not open, in LOSAT's words (`Output stream` for NCBI's
/// `CObjectOStream`, `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12: the text that leaves
/// LOSAT, `NativeError::text`), then the write failure.
fn first_write_fault(bytes: usize) -> String {
    format!(
        "Error: (802.5) [psiblast] Output stream: error at byte {bytes}: stack is empty: write fault\nBLAST failed to write output\n"
    )
}

// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:373-402 (cited at
// `report::ostream::write_object_file`)
/// An ASN.1 file that does not open ends a library call's run as the command line's: NCBI's post
/// of the object stream's first write, then the write failure; nothing is made.
#[test]
fn asn_save_outside_the_command_line_ends_an_unopenable_file_with_the_write_failure() {
    let dir = scratch("asn");
    let file = PssmFile {
        path: dir.join("no-such-dir").join("p.asn"),
        replaced: true,
    };
    let error = save_asn(
        &AsciiStream::default(),
        &file,
        AsnText::of(b"PssmWithParameters ::= {}\n", None),
        "psiblast",
        &mut RunDiagnostics::new(&mut Vec::new(), None),
    )
    .unwrap_err();
    assert_eq!(write_failure_text(error), first_write_fault(26));
    assert!(!dir.join("no-such-dir").exists());
    let written = PssmFile {
        path: dir.join("p.asn"),
        replaced: true,
    };
    save_asn(
        &AsciiStream::default(),
        &written,
        AsnText::of(b"text\n", None),
        "psiblast",
        &mut RunDiagnostics::new(&mut Vec::new(), None),
    )
    .unwrap();
    assert_eq!(std::fs::read(&written.path).unwrap(), b"text\n");
}

// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:338-354, :527-531 (cited at
// `report::ostream::write_object_file`)
/// An ASN.1 file whose object stream fails only at its `Close` (`/dev/full`, a text that the
/// stream's buffer holds whole) gets NCBI's chain of posts on the run's diagnostics in a library
/// call as on the command line, and the run goes on to end with the write failure after its
/// reports (`AsciiStream::failure`). Where NCBI's stream throws at the text's end (an element
/// stated as `NULL`), its throw swallows that failure: nothing is posted, and the throw ends the
/// run.
#[cfg(target_os = "linux")]
#[test]
fn asn_save_whose_close_fails_posts_ncbis_chain_and_the_run_goes_on() {
    let full = PssmFile {
        path: std::path::PathBuf::from("/dev/full"),
        replaced: true,
    };
    let saves = AsciiStream::default();
    let mut diagnostics = Vec::new();
    save_asn(
        &saves,
        &full,
        AsnText::of(b"pssm\n", None),
        "psiblast",
        &mut RunDiagnostics::new(&mut diagnostics, None),
    )
    .unwrap();
    let chain = crate::report::ostream::close_failure_posts("psiblast", 5).concat();
    assert_eq!(diagnostics, chain);
    assert_eq!(
        write_failure_text(saves.failure().unwrap_err()),
        "BLAST failed to write output\n"
    );
    let saves = AsciiStream::default();
    let mut diagnostics = Vec::new();
    let thrown = AsnText {
        end: crate::report::ostream::DocumentEnd::Thrown,
        ..AsnText::of(b"pssm\n", None)
    };
    save_asn(
        &saves,
        &full,
        thrown,
        "psiblast",
        &mut RunDiagnostics::new(&mut diagnostics, None),
    )
    .unwrap();
    assert!(diagnostics.is_empty());
    saves.failure().unwrap();
}

// A name that ends in a directory by its
// form (`sub/`, `sub/.`, `nodir/..`) is opened as NCBI opens it, which fails (the system's reason
// is no word of NCBI's), as the standard library's `Path` (that reads `sub/` as `sub`) does not
// foresee; nothing is made, and the run ends with NCBI's post and the write failure.
#[cfg(target_os = "linux")]
#[test]
fn a_name_that_ends_in_a_directory_ends_the_run_at_its_open() {
    let dir = scratch("dirname");
    std::fs::write(dir.join("in.fa"), b">q\nM\n").unwrap();
    for name in [
        "nosuch/", "nosuch//", "in.fa/", "nodir/.", "nodir/..", "nodir/x/", "in.fa/..", ".", "..",
    ] {
        let file = PssmFile {
            path: dir.join(name),
            replaced: true,
        };
        let error = save_asn(
            &AsciiStream::default(),
            &file,
            AsnText::of(b"pssm\n", None),
            "psiblast",
            &mut RunDiagnostics::new(&mut Vec::new(), None),
        )
        .unwrap_err();
        assert_eq!(write_failure_text(error), first_write_fault(5), "{name}");
        let mut names: Vec<_> = std::fs::read_dir(&*dir)
            .unwrap()
            .map(|entry| entry.unwrap().file_name())
            .collect();
        names.sort();
        assert_eq!(names, ["in.fa"], "{name}");
    }
}
