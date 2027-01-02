use super::*;
use crate::report::serial::encoder::BufferPiece;

/// A device that takes nothing (`/dev/full`), counting the bytes offered to it.
struct Full(std::sync::Arc<std::sync::atomic::AtomicUsize>);

impl std::io::Write for Full {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.0
            .fetch_add(buf.len(), std::sync::atomic::Ordering::Relaxed);
        Err(std::io::Error::other("full"))
    }

    /// One gathered write (`writev`) offers all its bytes.
    fn write_vectored(&mut self, bufs: &[std::io::IoSlice<'_>]) -> std::io::Result<usize> {
        let n = bufs.iter().map(|buf| buf.len()).sum();
        self.0.fetch_add(n, std::sync::atomic::Ordering::Relaxed);
        Err(std::io::Error::other("full"))
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

#[test]
fn the_organism_reports_file_buffer_writes_at_its_8191st_byte() {
    // probe `T/t2/fix1` `f1.d5.*` and `stdout_probe.sh`: NCBI exits 0 for a report that its
    // buffer holds to the end, 6 where the buffer writes.
    use std::io::Write;
    let offered = std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(0));
    let mut buffer = ReportStream::file(
        Box::new(Full(offered.clone())),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Report,
    );
    buffer.write_all(&[b'x'; 8190]).unwrap();
    buffer.flush().unwrap();
    assert_eq!(offered.load(std::sync::atomic::Ordering::Relaxed), 0);
    // The 8191st byte makes NCBI's write, there: all 8,191 bytes at once, which the device
    // refuses.
    let failed = buffer.write_all(b"x").unwrap_err();
    assert!(is_report_write_failure(&failed));
    assert_eq!(offered.load(std::sync::atomic::Ordering::Relaxed), 8191);
    assert_eq!(lock(&buffer.0).ncbi_written(), 0);
    // What a buffer holds at the end is written, a failure unreported.
    let quiet = std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(0));
    let mut buffer = ReportStream::file(
        Box::new(Full(quiet.clone())),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Report,
    );
    buffer.write_all(b"held").unwrap();
    drop(buffer);
    assert_eq!(quiet.load(std::sync::atomic::Ordering::Relaxed), 4);
}

/// A device that takes everything, keeping the size of each write.
struct Writes(std::sync::Arc<std::sync::Mutex<Vec<usize>>>);

impl std::io::Write for Writes {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        lock(&self.0).push(buf.len());
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

#[test]
fn the_organism_reports_standard_output_writes_where_ncbis_writes() {
    // `std::cout` on a file of `st_blksize` 4096 (observed, glibc 2.35 and 2.39,
    // `tests/fixtures/stdio_buffer/cout_file.tsv`): the writes end at multiples of the block
    // and the rest stays held; the first insertion has no buffer yet; a flush empties the
    // buffer.
    use std::io::Write;
    let run = |pieces: &[usize]| {
        let writes = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
        let mut after = Vec::new();
        let mut buffer = ReportStream::new(
            Box::new(Writes(writes.clone())),
            Some(NcbiBuffer::new(NcbiStdio::Cout {
                block: 4096,
                lines: false,
            })),
            false,
            "blastn",
            Site::Report,
        );
        for &piece in pieces {
            match piece {
                0 => lock(&buffer.0).flush().unwrap(),
                n => buffer.write_all(&vec![b'x'; n]).unwrap(),
            }
            after.push(lock(&buffer.0).ncbi_written() as usize);
        }
        drop(buffer);
        let total = lock(&writes).iter().sum::<usize>();
        (after, total)
    };
    // `4000 200 4000`: 4,096 written at the second, 8,192 at the third, 8 held to the end.
    assert_eq!(run(&[4000, 200, 4000]), (vec![0, 4096, 8192], 8200));
    assert_eq!(run(&[4096, 10]), (vec![4096, 4096], 4106));
    assert_eq!(run(&[4095, 1, 10]), (vec![0, 0, 4096], 4106));
    assert_eq!(run(&[8192, 1]), (vec![8192, 8192], 8193));
    assert_eq!(run(&[100, 4096]), (vec![0, 4096], 4196));
    // `100 f 4096 1` (0: the flush of a write to `cerr`, which is tied to `cout`).
    assert_eq!(run(&[100, 0, 4096, 1]), (vec![0, 100, 100, 4196], 4197));
    assert_eq!(run(&[8000, 300]), (vec![4096, 8192], 8300));
}

/// The bytes that `buffer` has written to its device after each step of `steps`
/// (`Ok(bytes)`: one insertion; `Err(())`: a flush, as before a write to `cerr`), and in all.
fn written_after(stream: NcbiStdio, steps: &[Result<Vec<u8>, ()>]) -> (Vec<usize>, usize, usize) {
    use std::io::Write;
    let writes = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
    let mut after = Vec::new();
    let mut buffer = ReportStream::new(
        Box::new(Writes(writes.clone())),
        Some(NcbiBuffer::new(stream)),
        false,
        "blastn",
        Site::Report,
    );
    for step in steps {
        match step {
            Ok(bytes) => buffer.write_all(bytes).unwrap(),
            Err(()) => lock(&buffer.0).flush().unwrap(),
        }
        after.push(lock(&buffer.0).ncbi_written() as usize);
    }
    drop(buffer);
    let writes = lock(&writes);
    (after, writes.iter().sum(), writes.len())
}

#[test]
fn a_terminals_standard_output_writes_at_its_newlines_as_ncbis_does() {
    // `std::cout` on a pty of `st_blksize` 1024 (observed, glibc 2.35 and 2.39,
    // `tests/fixtures/stdio_buffer/cout_tty.tsv`): `N` is an insertion of N bytes, `N:K` with
    // a newline at K, `f` a flush.
    let tty = NcbiStdio::Cout {
        block: 1024,
        lines: true,
    };
    let run = |steps: &str| {
        let steps = steps
            .split(' ')
            .map(|step| match step {
                "f" => Err(()),
                _ => {
                    let mut parts = step.split(':').map(|n| n.parse::<usize>().unwrap());
                    let mut bytes = vec![b'x'; parts.next().unwrap()];
                    parts.for_each(|at| bytes[at] = b'\n');
                    Ok(bytes)
                }
            })
            .collect::<Vec<_>>();
        written_after(tty, &steps).0
    };
    assert_eq!(run("100"), [0]);
    assert_eq!(run("100 50:49"), [0, 150]);
    assert_eq!(run("100 50:10"), [0, 111]);
    assert_eq!(run("3000"), [2048]);
    assert_eq!(run("3000:2500"), [2501]);
    assert_eq!(run("1000 30"), [0, 1024]);
    assert_eq!(run("1000 24 1"), [0, 0, 1024]);
    assert_eq!(run("1000 30:5"), [0, 1024]);
    assert_eq!(run("1000 30:27"), [0, 1028]);
    assert_eq!(run("500 2000:100"), [0, 2048]);
    assert_eq!(run("500 2000:100:1900"), [0, 2401]);
    assert_eq!(run("f 100 f 50"), [0, 0, 100, 100]);
}

#[test]
fn a_streamed_insertion_is_written_as_the_whole_insertion() {
    // `insert_streamed` writes pieces; every model of NCBI's buffers must write what it writes
    // for the whole insertion as one write, before it and after it. A row of 70,000 bytes
    // ends 99 bytes after a newline: no piece may end there (a terminal would keep only 99).
    let row = [&[b'r'; 69_900][..], b"\n", &[b'r'; 99]].concat();
    let segments: &[(&[u8], u64)] = &[
        (b"\n  Organism Report\nrow\n", 200_000),
        (&row, 3_000),
        (b"|x\ny", 5_000),
        (b"z", 70_000),
        (b"tail\nend", 0),
    ];
    let mut whole = Vec::new();
    for (bytes, spaces) in segments {
        whole.extend_from_slice(bytes);
        whole.resize(whole.len() + *spaces as usize, b' ');
    }
    let streamed = |out: &mut dyn std::io::Write| {
        insert_streamed(out, whole.len() as u64, |insertion| {
            for (bytes, spaces) in segments {
                insertion.bytes(bytes)?;
                insertion.spaces(*spaces)?;
            }
            Ok(())
        })
        .unwrap()
    };
    let mut flat = Vec::new();
    streamed(&mut flat);
    assert_eq!(flat, whole);
    for stream in [
        NcbiStdio::File,
        NcbiStdio::Cout {
            block: 4096,
            lines: false,
        },
        NcbiStdio::Cout {
            block: 1024,
            lines: true,
        },
        NcbiStdio::Cout {
            block: 100,
            lines: false,
        },
    ] {
        for before in [0, 1, 1000, 4095, 4096, 8000] {
            for after in [&b"ab"[..], b"ab\ncd", &[b'y'; 9000]] {
                let lead = vec![b'w'; before];
                // The whole as one insertion, between the same insertions.
                let one = written_after(
                    stream,
                    &[Ok(lead.clone()), Ok(whole.clone()), Ok(after.to_vec())],
                );
                // The whole streamed.
                let writes = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
                let mut buffer = ReportStream::new(
                    Box::new(Writes(writes.clone())),
                    Some(NcbiBuffer::new(stream)),
                    false,
                    "blastn",
                    Site::Report,
                );
                let mut pieces = Vec::new();
                std::io::Write::write_all(&mut buffer, &lead).unwrap();
                pieces.push(lock(&buffer.0).ncbi_written() as usize);
                streamed(&mut buffer);
                pieces.push(lock(&buffer.0).ncbi_written() as usize);
                std::io::Write::write_all(&mut buffer, after).unwrap();
                pieces.push(lock(&buffer.0).ncbi_written() as usize);
                drop(buffer);
                let total = lock(&writes).iter().sum::<usize>();
                assert_eq!((pieces, total), (one.0, one.1), "{stream:?} {before}");
            }
        }
    }
    // In pieces: the run of 200,000 spaces ends three, the rest is the last.
    let pieces = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
    streamed(&mut Writes(pieces.clone()));
    assert_eq!(*lock(&pieces), [65_559, 65_536, 65_536, 151_405]);
}

/// A device that takes `0` more bytes and then fails (a file at its size limit,
/// `prlimit --fsize`: the write that reaches the limit is cut there, the next fails).
struct FailAt(usize);

impl std::io::Write for FailAt {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        if self.0 == 0 {
            return Err(std::io::Error::other("File too large"));
        }
        let n = buf.len().min(self.0);
        self.0 -= n;
        Ok(n)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

fn native(result: anyhow::Result<()>) -> (i32, String) {
    let error = result.expect_err("the run fails");
    let native = error
        .downcast_ref::<crate::cli::NativeError>()
        .expect("NCBI's end");
    (
        native.exit,
        String::from_utf8(native.message.clone()).unwrap(),
    )
}

#[test]
fn a_tabular_report_that_fails_at_byte_n_terminates_as_ncbis() {
    use std::io::Write;
    // Held to the end: the flush of the last `CBlastTabularInfo` fails while it throws.
    let mut stream = ReportStream::file(
        Box::new(FailAt(10)),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Tabular,
    );
    stream.write_all(&[b'x'; 100]).unwrap();
    assert_eq!(
        native(stream.finish(Ok(()))),
        (-6, TERMINATE_TEXT.to_string())
    );
    // Where NCBI's buffer writes: the insertion fails, and every later one.
    let mut stream = ReportStream::file(
        Box::new(FailAt(10)),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Tabular,
    );
    stream.write_all(&[b'x'; 8000]).unwrap();
    let failed = stream.write_all(&[b'x'; 500]).unwrap_err();
    assert!(is_report_write_failure(&failed));
    assert!(stream.write_all(b"x").is_err());
    assert_eq!(native(stream.finish(Err(failed.into()))).0, -6);
}

#[test]
fn the_alignments_post_802_4_in_a_file_and_on_standard_output_at_their_flush() {
    use std::io::Write;
    let post = "Error: (802.4) [blastp] [Cannot close serializing output stream] \
                    Exception: basic_ios::clear: iostream error\nBLAST failed to write output\n";
    let mut stream = ReportStream::file(
        Box::new(FailAt(5)),
        crate::cli::NcbiStdio::File,
        "blastp",
        Site::Report,
    );
    let mut ostream = NcbiOstream::report(stream_of(&mut stream));
    ostream.write_all(b"prolog\n").unwrap();
    let mut display = DisplaySeqalign::default();
    display.enter(&mut ostream).unwrap();
    ostream.write_all(b"> subject\n").unwrap();
    // `out2`'s flush is NCBI's write, which fails there.
    assert!(display.leave(&mut ostream).is_err());
    drop(ostream);
    assert_eq!(native(stream.finish(Ok(()))), (6, post.to_string()));
    // Standard output: a failed insertion leaves the buffer empty (no post); the flush
    // at the end of the alignments posts, and the post's tie terminates.
    let mut stream = ReportStream::new(
        Box::new(FailAt(5)),
        Some(NcbiBuffer::new(NcbiStdio::Cout {
            block: 4096,
            lines: false,
        })),
        true,
        "blastp",
        Site::Alignments,
    );
    assert!(stream.write_all(&[b'x'; 5000]).is_err());
    let message = "BLAST failed to write output\n".to_string();
    assert_eq!(native(stream.finish(Ok(()))), (6, message));
    let mut stream = ReportStream::new(
        Box::new(FailAt(5)),
        Some(NcbiBuffer::new(NcbiStdio::Cout {
            block: 4096,
            lines: false,
        })),
        true,
        "blastp",
        Site::Alignments,
    );
    stream.write_all(b"> subject\n").unwrap();
    assert!(lock(&stream.0).flush().is_err());
    assert_eq!(native(stream.finish(Ok(()))).0, -6);
    // After a failed `cerr` the post flushes no tie (`Core::tied_posts`): it is dropped, and the
    // run ends at `CATCH_ALL` as on a file (NCBI BLAST+ 2.17.0 blastn outfmt 0 and 3, standard
    // error on `/dev/full`: exit status 6; line RG item T8b review S1), whose texts the bad `cerr`
    // drops too (`cerr_post`).
    let mut stream = ReportStream::new(
        Box::new(FailAt(5)),
        Some(NcbiBuffer::new(NcbiStdio::Cout {
            block: 4096,
            lines: false,
        })),
        true,
        "blastp",
        Site::Alignments,
    );
    lock(&stream.0).diagnostics = Some((Box::new(FailAt(0)), Cerr::new()));
    lock(&stream.0).post("Warning: [blastp] w\n").unwrap();
    assert!(lock(&stream.0).cerr().failed());
    stream.write_all(b"> subject\n").unwrap();
    assert!(lock(&stream.0).flush().is_err());
    assert_eq!(native(stream.finish(Ok(()))), (6, post.to_string()));
}

/// A second stream on the device of `stream` (the test's `NcbiOstream::report` owns it).
fn stream_of(stream: &mut ReportStream) -> ReportStream {
    ReportStream(stream.0.clone())
}

#[test]
fn a_failure_after_the_formatter_or_of_sam_ends_the_run_with_exit_status_6() {
    use std::io::Write;
    let failed = (6, "BLAST failed to write output\n".to_string());
    // Held to the end, written after `~CBlastFormat`: NCBI does not report it (exit status 0),
    // `finish` neither; the run's `end` does (Owner decision RGCUT-1, 2026-12-04, Q-RGCUT=A).
    let mut stream = ReportStream::file(
        Box::new(FailAt(0)),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Report,
    );
    stream.write_all(b"held").unwrap();
    assert!(stream.finish(Ok(())).is_ok());
    assert!(stream.failed());
    assert_eq!(native(stream.end(Ok(()))), failed);
    // SAM writes after `~CBlastFormat` (`Site::Silent`).
    let mut stream = ReportStream::file(
        Box::new(FailAt(0)),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Silent,
    );
    stream.write_all(&[b'x'; 9000]).unwrap();
    stream.write_all(b"more").unwrap();
    assert!(stream.finish(Ok(())).is_ok());
    assert_eq!(native(stream.end(Ok(()))), failed);
    // A run that ended without a post (`NativeError::silent_end`) and failed a write ends so too.
    let mut stream = ReportStream::file(
        Box::new(FailAt(0)),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Report,
    );
    stream.write_all(b"held").unwrap();
    let silent = stream.finish(Err(crate::cli::NativeError::silent_end().into()));
    assert_eq!(native(stream.end(silent)), failed);
    // A failed run ends with its error, the bytes held left for the drop.
    let mut stream = ReportStream::file(
        Box::new(FailAt(0)),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Report,
    );
    stream.write_all(b"held").unwrap();
    let ended = stream.end(Err(anyhow::anyhow!("the run's error")));
    assert_eq!(ended.unwrap_err().to_string(), "the run's error");
    // A stream whose writes all succeed writes what it holds and ends with `result`.
    let written = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
    let mut stream = ReportStream::file(
        Box::new(Writes2(written.clone())),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Silent,
    );
    stream.write_all(b"held").unwrap();
    assert!(stream.finish(Ok(())).is_ok());
    assert!(stream.end(Ok(())).is_ok());
    assert_eq!(*lock(&written), b"held");
    let mut stream = ReportStream::file(
        Box::new(Writes2(written.clone())),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Silent,
    );
    let silent = stream.end(Err(crate::cli::NativeError::silent_end().into()));
    assert!(crate::cli::is_silent_end(&silent.unwrap_err()));
}

/// The posts of `stream` go to a buffer, which is returned.
fn posts_of(stream: &ReportStream) -> std::sync::Arc<std::sync::Mutex<Vec<u8>>> {
    let posts = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
    lock(&stream.0).diagnostics = Some((Box::new(Writes2(posts.clone())), Cerr::new()));
    posts
}

/// A device that keeps what it is given.
struct Writes2(std::sync::Arc<std::sync::Mutex<Vec<u8>>>);

impl std::io::Write for Writes2 {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        lock(&self.0).extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

#[test]
fn an_xml_iteration_that_fails_is_posted_once_and_the_run_goes_on_to_the_epilog() {
    use std::io::Write;
    // probe `T/t6/survey` blastn.f5.qm full2: one post per query from the failing one, then
    // the epilog's insertion throws: "BLAST failed to write output", exit 6.
    let mut stream = ReportStream::file(
        Box::new(FailAt(0)),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Report,
    );
    let posts = posts_of(&stream);
    let mut ostream = NcbiOstream::report(stream_of(&mut stream));
    let mut cuts = Cuts::default();
    cuts.push(0, Cut::Site(Site::Report));
    cuts.push(100, Cut::Site(Site::XmlIteration));
    cuts.push(8200, Cut::Insertion);
    cuts.push(8300, Cut::Site(Site::Report));
    let report = vec![b'x'; 8300];
    let failed = cuts
        .cursor()
        .write(&mut ostream, &report, 0, report.len())
        .unwrap_err();
    assert!(is_caught_report_write_failure(&failed));
    // The next query's `Iteration` fails at its first insertion.
    let mut next = Cuts::default();
    next.push(0, Cut::Site(Site::XmlIteration));
    next.push(10, Cut::Insertion);
    let failed = next
        .cursor()
        .write(&mut ostream, &report[..20], 0, 20)
        .unwrap_err();
    assert!(is_caught_report_write_failure(&failed));
    let post = "Error: [blastn] Cannot write a query to the XML report\n";
    assert_eq!(
        String::from_utf8(lock(&posts).clone()).unwrap(),
        post.repeat(2)
    );
    // The epilog, outside the `try`.
    ostream.site(Site::Report).unwrap();
    let failed = ostream.write_all(b"</BlastOutput>").unwrap_err();
    assert!(is_report_write_failure(&failed) && !is_caught_report_write_failure(&failed));
    drop(ostream);
    assert_eq!(
        native(stream.finish(Err(failed.into()))),
        (6, "BLAST failed to write output\n".to_string())
    );
    // On standard output the post's tie throws: `std::terminate`, no post.
    let mut stream = ReportStream::new(
        Box::new(FailAt(0)),
        Some(NcbiBuffer::new(NcbiStdio::Cout {
            block: 4096,
            lines: false,
        })),
        true,
        "blastn",
        Site::XmlIteration,
    );
    let posts = posts_of(&stream);
    let failed = stream.write_all(&[b'x'; 5000]).unwrap_err();
    assert!(!is_caught_report_write_failure(&failed));
    assert!(lock(&posts).is_empty());
    assert_eq!(native(stream.finish(Err(failed.into()))).0, -6);
}

#[test]
fn a_report_held_to_its_epilogs_flush_fails_there() {
    // A small BLAST XML report that NCBI's file buffer holds: `endl` at the epilog flushes it
    // while the formatter lives (exit 6); without that flush the bytes would reach the device
    // after `~CBlastFormat`, unreported.
    let mut stream = ReportStream::file(
        Box::new(FailAt(0)),
        crate::cli::NcbiStdio::File,
        "blastp",
        Site::Report,
    );
    let mut ostream = NcbiOstream::report(stream_of(&mut stream));
    let mut cuts = Cuts::default();
    cuts.push(0, Cut::Site(Site::Report));
    cuts.push(5, Cut::Insertion);
    cuts.push(6, Cut::Flush);
    // The epilog's flush is NCBI's write, made at the stream's end at the latest.
    let written = cuts.cursor().write(&mut ostream, b"<x/>\n\n", 0, 6);
    drop(ostream);
    assert_eq!(native(stream.finish(written.map_err(Into::into))).0, 6);
}

/// One Seq-annot of `len` bytes in NCBI's pieces of the sizes `pieces` (none left in the object
/// stream's buffer after a piece), written as `serial_object_of` writes it.
fn serial_object(
    ostream: &mut NcbiOstream<'_>,
    len: usize,
    pieces: &[usize],
) -> std::io::Result<()> {
    let pieces: Vec<BufferPiece> = pieces
        .iter()
        .map(|&size| BufferPiece::new(size, 0))
        .collect();
    serial_object_of(ostream, &vec![b'x'; len], &pieces)
}

/// One Seq-annot `object` written as `seqalign::write_query_to` writes it: whole, `Close`'s
/// flush, and NCBI's pieces of it (`pieces`) where a write fails.
fn serial_object_of(
    ostream: &mut NcbiOstream<'_>,
    object: &[u8],
    pieces: &[BufferPiece],
) -> std::io::Result<()> {
    use std::io::Write;
    ostream.site(Site::Serial)?;
    match ostream
        .write_all(object)
        .and_then(|()| ostream.ncbi_flush())
    {
        Err(error) if is_undecided_report_write_failure(&error) => {
            ostream.resolve_object(&mut HeldPieces { pieces, object })?
        }
        written => written?,
    }
    ostream.site(Site::Report)
}

#[test]
fn a_serial_object_that_fails_inside_ends_the_run_and_one_that_fails_at_close_goes_on() {
    let post = "Error: (802.4) [blastn] [Cannot close serializing output stream] Exception: \
                    basic_ios::clear: iostream error\n";
    // The post as written: NCBI's text in LOSAT's words (`crate::wording::losat_text`); the
    // run's error keeps NCBI's text, which `cli::NativeError::text` maps.
    let written = crate::wording::losat_text(post);
    let failed = "BLAST failed to write output\n";
    let pieces = [4096, 4096, 1808];
    // The file buffer holds the first piece and writes 8,192 bytes at the second: past 8,000
    // bytes that write fails inside the object (802.4 at `Close`, then `CATCH_ALL`).
    let mut stream = ReportStream::file(
        Box::new(FailAt(8000)),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Report,
    );
    let posts = posts_of(&stream);
    let mut ostream = NcbiOstream::report(stream_of(&mut stream));
    let error = serial_object(&mut ostream, 10_000, &pieces).unwrap_err();
    drop(ostream);
    assert!(lock(&posts).is_empty());
    assert_eq!(
        native(stream.finish(Err(error.into()))),
        (6, format!("{post}{failed}"))
    );
    // Up to 9,000 bytes that write succeeds and only `Close`'s flush fails: posted, the run
    // goes on, and the next object's first insertion throws.
    let mut stream = ReportStream::file(
        Box::new(FailAt(9000)),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Report,
    );
    let posts = posts_of(&stream);
    let mut ostream = NcbiOstream::report(stream_of(&mut stream));
    serial_object(&mut ostream, 10_000, &pieces).unwrap();
    assert_eq!(String::from_utf8(lock(&posts).clone()).unwrap(), written);
    let error = serial_object(&mut ostream, 50, &[50]).unwrap_err();
    drop(ostream);
    assert_eq!(
        native(stream.finish(Err(error.into()))),
        (6, format!("{post}{failed}"))
    );
    // A report that the file's buffer holds to `Close`: its flush fails, the run ends well
    // (NCBI 2.17.0, `blastp.f9.q1`: exit 0 after one 802.4).
    let mut stream = ReportStream::file(
        Box::new(FailAt(0)),
        crate::cli::NcbiStdio::File,
        "blastp",
        Site::Report,
    );
    let posts = posts_of(&stream);
    let mut ostream = NcbiOstream::report(stream_of(&mut stream));
    serial_object(&mut ostream, 3000, &[3000]).unwrap();
    drop(ostream);
    assert!(stream.finish(Ok(())).is_ok());
    assert_eq!(lock(&posts).len(), written.len());
    // On standard output the post's tie throws.
    let mut stream = ReportStream::new(
        Box::new(FailAt(0)),
        Some(NcbiBuffer::new(NcbiStdio::Cout {
            block: 4096,
            lines: false,
        })),
        true,
        "blastn",
        Site::Report,
    );
    let mut ostream = NcbiOstream::report(stream_of(&mut stream));
    let error = serial_object(&mut ostream, 3000, &[3000]).unwrap_err();
    drop(ostream);
    assert_eq!(native(stream.finish(Err(error.into()))).0, -6);
}

#[test]
fn a_serial_object_on_standard_output_after_a_failed_standard_error_ends_as_on_a_file() {
    // A bad `cerr`'s sentry fails before its tie (`Core::tied_posts`): NCBI BLAST+ 2.17.0 blastn
    // with a warning and both streams on `/dev/full` exits with status 0 for outfmt 8, 9, 11
    // and 12 and 6 for outfmt 15 and 16 (line RG item T8b, `T/t8b/tools/search_cerr.py`),
    // where the tie of a good `cerr` throws (`std::terminate`).
    let standard_output = || {
        let stream = ReportStream::new(
            Box::new(FailAt(0)),
            Some(NcbiBuffer::new(NcbiStdio::Cout {
                block: 4096,
                lines: false,
            })),
            true,
            "blastn",
            Site::Report,
        );
        lock(&stream.0).diagnostics = Some((Box::new(FailAt(0)), Cerr::new()));
        lock(&stream.0).post("Warning: [blastn] w\n").unwrap();
        assert!(lock(&stream.0).cerr().failed());
        stream
    };
    let mut stream = standard_output();
    let mut ostream = NcbiOstream::report(stream_of(&mut stream));
    serial_object(&mut ostream, 3000, &[3000]).unwrap();
    drop(ostream);
    assert!(stream.finish(Ok(())).is_ok());
    // The XML2 report: `Close`'s failure is caught, and the end of the document throws.
    let mut stream = standard_output();
    let mut ostream = NcbiOstream::report(stream_of(&mut stream));
    let report = b"<BlastOutput2>\n</BlastOutput2>\n";
    let mut cuts = Cuts::default();
    cuts.push(0, Cut::Site(Site::Xml2Report { json: false }));
    cuts.push(report.len(), Cut::Flush);
    cuts.push(report.len(), Cut::Site(Site::Report));
    cuts.cursor()
        .write(&mut ostream, report, 0, report.len())
        .unwrap();
    use std::io::Write;
    let error = ostream
        .write_all(b"</BlastXML2>\n")
        .and_then(|()| ostream.ncbi_flush())
        .unwrap_err();
    drop(ostream);
    assert_eq!(native(stream.finish(Err(error.into()))).0, 6);
}

#[test]
fn an_error_archive_into_the_failed_stream_is_a_write_fault() {
    use std::io::Write;
    // `PrintErrorArchive` after `CATCH_ALL` (probe `T/t6/survey` blastn.f11.q1 full2: 802.5
    // at byte 356, the error archive's length).
    let mut stream = ReportStream::file(
        Box::new(FailAt(0)),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Report,
    );
    let posts = posts_of(&stream);
    let failed = stream.write_all(&[b'x'; 9000]).unwrap_err();
    assert_eq!(native(stream.finish(Err(failed.into()))).0, 6);
    stream.site(Site::Serial).unwrap();
    // The error archive's two pieces: 276 bytes and the 80 it leaves in the buffer (ASN.1
    // text), then the rest.
    let archive = [b'a'; 357];
    let pieces = [BufferPiece::new(276, 80), BufferPiece::new(81, 0)];
    let error = stream.write_all(&archive).unwrap_err();
    assert!(is_undecided_report_write_failure(&error));
    // `Close` writes the first piece and what it left again, and that write fails too.
    stream
        .resolve_object(&mut HeldPieces {
            pieces: &pieces,
            object: &archive,
        })
        .unwrap();
    stream.site(Site::Report).unwrap();
    // NCBI's text in LOSAT's words (`crate::wording::losat_text`).
    assert_eq!(
        String::from_utf8(lock(&posts).clone()).unwrap(),
        crate::wording::losat_text(
            "Error: (802.5) [blastn] CObjectOStream: error at byte 356: stack is empty: write \
             fault\n"
        )
    );
}

#[test]
fn an_xml2_report_that_fails_is_caught_after_its_close() {
    // probe blastn.f16: 802.4 at `Close`, then the catch's post; the run goes on.
    let mut stream = ReportStream::file(
        Box::new(FailAt(100)),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Report,
    );
    let posts = posts_of(&stream);
    let mut ostream = NcbiOstream::report(stream_of(&mut stream));
    let report = [
        &b"<BlastOutput2>\n"[..],
        &b"  <x>12345</x>\n".repeat(700),
        b"</BlastOutput2>\n",
    ]
    .concat();
    let mut cuts = Cuts::default();
    cuts.push(0, Cut::Site(Site::Xml2Report { json: false }));
    cuts.push(report.len(), Cut::Flush);
    cuts.push(report.len(), Cut::Site(Site::Report));
    let error = cuts
        .cursor()
        .write(&mut ostream, &report, 0, report.len())
        .unwrap_err();
    assert!(is_caught_report_write_failure(&error));
    // NCBI's text in LOSAT's words (`crate::wording::losat_text`).
    assert_eq!(
        String::from_utf8(lock(&posts).clone()).unwrap(),
        crate::wording::losat_text(
            "Error: (802.4) [blastn] [Cannot close serializing output stream] Exception: \
             basic_ios::clear: iostream error\nError: [blastn] XML format failed\n"
        )
    );
}

#[test]
fn a_held_xml2_report_caught_at_its_close_ends_the_run_at_what_follows_it() {
    // review D4 (outfmt 16 with `-subject`): the report that `PrintEpilog` writes is caught
    // (802.4, `XML format failed`), and the end of the document after it throws.
    let mut stream = ReportStream::file(
        Box::new(FailAt(100)),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Report,
    );
    let posts = posts_of(&stream);
    let mut ostream = NcbiOstream::report(stream_of(&mut stream));
    let report = [&b"  <x>12345</x>\n".repeat(700)[..], b"</BlastXML2>\n"].concat();
    let tail = report.len() - b"</BlastXML2>\n".len();
    let mut cuts = Cuts::default();
    cuts.push(0, Cut::Site(Site::Xml2Report { json: false }));
    cuts.push(tail, Cut::Flush);
    cuts.push(tail, Cut::Site(Site::Report));
    let error = cuts
        .cursor()
        .write(&mut ostream, &report, 0, report.len())
        .unwrap_err();
    assert!(is_report_write_failure(&error) && !is_caught_report_write_failure(&error));
    drop(ostream);
    assert_eq!(
        native(stream.finish(Err(error.into()))),
        (6, "BLAST failed to write output\n".to_string())
    );
    // NCBI's text in LOSAT's words (`crate::wording::losat_text`).
    assert_eq!(
        String::from_utf8(lock(&posts).clone()).unwrap(),
        crate::wording::losat_text(
            "Error: (802.4) [blastn] [Cannot close serializing output stream] Exception: \
             basic_ios::clear: iostream error\nError: [blastn] XML format failed\n"
        )
    );
}

#[test]
fn a_tabular_report_flushed_at_each_query_fails_before_the_next_querys_post() {
    // review D2: `~CBlastTabularInfo` flushes after each query; on `-out /dev/full` the first
    // query's flush terminates, before the second query's warning.
    use std::io::Write;
    let mut stream = ReportStream::file(
        Box::new(FailAt(0)),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Tabular,
    );
    let posts = posts_of(&stream);
    let mut ostream = NcbiOstream::report(stream_of(&mut stream));
    ostream.write_all(b"w1\tsubject\t100.000\n").unwrap();
    // The flush is NCBI's write, which fails there: the next query's warning is not posted.
    let error = ostream.ncbi_flush().unwrap_err();
    assert!(is_report_write_failure(&error));
    drop(ostream);
    assert!(lock(&posts).is_empty());
    assert_eq!(native(stream.finish(Err(error.into()))).0, -6);
}

/// A device that takes `limit` bytes and fails after them, keeping what it took.
struct Limited {
    took: std::sync::Arc<std::sync::Mutex<Vec<u8>>>,
    limit: usize,
}

impl std::io::Write for Limited {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        let mut took = lock(&self.took);
        let room = self.limit - took.len();
        if room == 0 {
            return Err(std::io::Error::other("File too large"));
        }
        let n = buf.len().min(room);
        took.extend_from_slice(&buf[..n]);
        Ok(n)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// The write calls a `Recorder` saw: the bytes offered by each and how many it took (`None`:
/// none, the call failed).
type Calls = std::sync::Arc<std::sync::Mutex<Vec<(Vec<u8>, Option<usize>)>>>;

/// A device that records each write call (a gathered write, `writev`, is one call) and answers it
/// from its script: `Some(n)` takes up to `n` bytes, `None` takes none and fails as a non-blocking
/// pipe or socket without room fails (`EAGAIN`); past the script it takes everything.
struct Recorder {
    calls: Calls,
    script: std::collections::VecDeque<Option<usize>>,
}

impl Recorder {
    fn new(script: &[Option<usize>]) -> (Recorder, Calls) {
        let calls = Calls::default();
        let recorder = Recorder {
            calls: calls.clone(),
            script: script.iter().copied().collect(),
        };
        (recorder, calls)
    }
}

impl std::io::Write for Recorder {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.write_vectored(&[std::io::IoSlice::new(buf)])
    }

    fn write_vectored(&mut self, bufs: &[std::io::IoSlice<'_>]) -> std::io::Result<usize> {
        let bytes: Vec<u8> = bufs.iter().flat_map(|buf| buf.iter().copied()).collect();
        let taken = self
            .script
            .pop_front()
            .unwrap_or(Some(usize::MAX))
            .map(|n| n.min(bytes.len()));
        lock(&self.calls).push((bytes, taken));
        taken.ok_or_else(|| std::io::ErrorKind::WouldBlock.into())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// The sizes of the write calls of `calls`.
fn sizes(calls: &Calls) -> Vec<usize> {
    lock(calls).iter().map(|(bytes, _)| bytes.len()).collect()
}

/// The tables of `tests/fixtures/stdio_buffer/` that give the sizes of the write calls (`strace`
/// of a program that makes the same operations on `std::cout` on a pipe and on a file and on
/// `std::ofstream`, glibc 2.35, g++ 11.4.0, the libstdc++ that NCBI BLAST+ 2.17.0 loads; each
/// table's header), with the stream they observe. The terminal's table has no sizes.
const WRITE_TABLES: [(&str, NcbiStdio); 3] = [
    (
        include_str!("../../tests/fixtures/stdio_buffer/cout_pipe.tsv"),
        NcbiStdio::Cout {
            block: 4096,
            lines: false,
        },
    ),
    (
        include_str!("../../tests/fixtures/stdio_buffer/cout_file.tsv"),
        NcbiStdio::Cout {
            block: 4096,
            lines: false,
        },
    ),
    (
        include_str!("../../tests/fixtures/stdio_buffer/ofstream_file.tsv"),
        NcbiStdio::File,
    ),
];

/// The rows of `table` that give the sizes of the write calls (a third column): their operations
/// and those sizes, the last of them the exit's.
fn rows_with_writes(table: &str) -> Vec<(&str, Vec<usize>)> {
    table
        .lines()
        .filter(|line| !line.starts_with('#'))
        .filter_map(|line| {
            let mut fields = line.split('\t');
            let ops = fields.next()?;
            fields.next()?;
            let sizes = fields.next()?;
            let sizes = sizes
                .split(',')
                .filter(|size| !size.is_empty())
                .map(|size| size.parse().unwrap())
                .collect();
            Some((ops, sizes))
        })
        .collect()
}

/// The operations `ops` of a row of `tests/fixtures/stdio_buffer/` made on `report`:
/// `W<n>[:<k>..]` an insertion of `n` bytes with newlines at the offsets `k`, `C` and `L` a put
/// of `x` and of a newline, `F` a flush, `N` `endl`, `E` a write to `cerr` (whose tie flushes
/// standard output; the `-out` file is not tied). It stops at the first operation that fails.
fn replay_ops(report: &ReportStream, ops: &str) -> std::io::Result<()> {
    let mut core = lock(&report.0);
    for op in ops.split(' ') {
        let mut parts = op[1..].split(':');
        match op.as_bytes()[0] {
            b'W' => {
                let n: usize = parts.next().unwrap().parse().unwrap();
                let mut bytes = vec![b'x'; n];
                for at in parts {
                    let at: usize = at.parse().unwrap();
                    if at < n {
                        bytes[at] = b'\n';
                    }
                }
                core.insert(&bytes)?;
            }
            b'C' => core.put(b"x")?,
            b'L' => core.put(b"\n")?,
            b'N' => {
                core.put(b"\n")?;
                core.flush()?;
            }
            b'F' => core.flush()?,
            b'E' => {
                if core.standard_output {
                    core.tie()?;
                }
            }
            _ => panic!("operation {op}"),
        }
    }
    Ok(())
}

/// A report stream of `stream` (standard output unless the `-out` file) over `device`.
fn report_over(device: Recorder, stream: NcbiStdio) -> ReportStream {
    ReportStream::new(
        Box::new(device),
        Some(NcbiBuffer::new(stream)),
        !stream.is_file(),
        "blastn",
        Site::Report,
    )
}

#[test]
fn each_write_of_ncbis_stream_is_one_write_of_the_device_in_its_order() {
    // Every row: the device sees the write calls that the observed program made, of the same
    // sizes and in the same order, so that a device whose answer depends on how the bytes are
    // split (a non-blocking pipe's pages and atomic writes, a socket) answers as it answered
    // NCBI's stream; the bytes held at the end are written at the exit, as glibc's and the C++
    // file buffer's are.
    for (table, stream) in WRITE_TABLES {
        let rows = rows_with_writes(table);
        assert!(rows.len() > 1000, "{stream:?}");
        for (ops, observed) in rows {
            let (device, calls) = Recorder::new(&[]);
            let report = report_over(device, stream);
            replay_ops(&report, ops).unwrap();
            drop(report);
            assert_eq!(sizes(&calls), observed, "{stream:?}: {ops}");
        }
    }
}

#[test]
fn a_write_that_fails_is_the_last_write_of_the_report() {
    // Every 5th row; the device refuses the write call `k` (a non-blocking pipe or socket
    // without room: `EAGAIN`) and would take the later ones, or takes 100 bytes of it and
    // refuses the rest. The calls up to it are NCBI's, and none follows: the stream is bad, C's
    // `stdout` dropped what its buffer held and the formatter's insertion threw (the `-out`
    // file's buffer keeps its bytes for the close at the exit, which LOSAT does not make: the
    // file's failures persist).
    for (table, stream) in WRITE_TABLES {
        for (ops, observed) in rows_with_writes(table).into_iter().step_by(5) {
            for k in 0..observed.len() {
                for partial in [None, Some(100)] {
                    let mut script = vec![Some(usize::MAX); k];
                    let mut expected = observed[..=k].to_vec();
                    if let Some(taken) = partial.filter(|&taken| taken < observed[k]) {
                        script.push(Some(taken));
                        expected.push(observed[k] - taken);
                    }
                    script.push(None);
                    let (device, calls) = Recorder::new(&script);
                    let report = report_over(device, stream);
                    let _ = replay_ops(&report, ops);
                    drop(report);
                    assert_eq!(sizes(&calls), expected, "{stream:?}: {ops} fails at {k}");
                }
            }
        }
    }
}

#[test]
fn an_object_on_standard_output_is_written_a_block_at_a_time_as_ncbis_pieces_are() {
    use std::io::Write;
    // NCBI BLAST+ 2.17.0 writes an object of its object streams on standard output in writes of
    // one block (blastn outfmt 8 and 11, `T/t8e/out/ncbi/bnbig.8` and `bnbig.11`: 1,532 and 1,705
    // writes of 4,096 bytes): its buffer's pieces are never longer, so C's buffer writes each of
    // its blocks when it fills. LOSAT inserts the object whole; the device sees NCBI's writes, also
    // where the object is the first insertion (C's buffer not made yet).
    let (object, pieces) = asn_object(20_000);
    for prolog in [0, 100] {
        let mut writes = Vec::new();
        for whole in [true, false] {
            let (mut stream, calls, _) = standard_output_over(&[]);
            let mut ostream = NcbiOstream::report(stream_of(&mut stream));
            ostream.write_all(&vec![b'p'; prolog]).unwrap();
            ostream.site(Site::Serial).unwrap();
            if whole {
                ostream.write_all(&object).unwrap();
            } else {
                // NCBI's insertions: the pieces.
                let mut at = 0;
                for piece in &pieces {
                    ostream.write_all(&object[at..at + piece.size]).unwrap();
                    at += piece.size;
                }
            }
            ostream.ncbi_flush().unwrap();
            ostream.site(Site::Report).unwrap();
            drop(ostream);
            stream.finish(Ok(())).unwrap();
            writes.push(sizes(&calls));
        }
        let rest = (prolog + 20_000) % 4096;
        let mut expected = vec![4096; (prolog + 20_000) / 4096];
        expected.push(rest);
        assert_eq!(writes, [expected.clone(), expected], "prolog {prolog}");
    }
    // Outside an object a longer insertion is NCBI's too: C's buffer is filled and written, then
    // the insertion's whole blocks in one write.
    let (mut stream, calls, _) = standard_output_over(&[]);
    stream.write_all(&[b'p'; 100]).unwrap();
    stream.write_all(&[b'x'; 20_000]).unwrap();
    stream.finish(Ok(())).unwrap();
    assert_eq!(sizes(&calls), [4096, 12_288, 3716]);
}

/// An object of `len` bytes whose bytes differ (so that a write's bytes show where they come
/// from), and NCBI's pieces of it for an object stream of ASN.1 text (writes of 4,016 bytes that
/// leave 80 in the buffer, `COStreamBuffer::FlushBuffer`'s `back_limit`).
fn asn_object(len: usize) -> (Vec<u8>, Vec<BufferPiece>) {
    let object = (0..len).map(|i| b'a' + (i % 26) as u8).collect();
    let mut pieces = Vec::new();
    let mut left = len;
    while left > 4096 {
        pieces.push(BufferPiece::new(4016, 80));
        left -= 4016;
    }
    pieces.push(BufferPiece::new(left, 0));
    (object, pieces)
}

/// A report stream on standard output (a pipe: `cout` of 4,096 bytes, tied to a good `cerr`
/// whose posts are kept) over a `Recorder` that answers with `script`.
fn standard_output_over(
    script: &[Option<usize>],
) -> (
    ReportStream,
    Calls,
    std::sync::Arc<std::sync::Mutex<Vec<u8>>>,
) {
    let (device, calls) = Recorder::new(script);
    let stream = ReportStream::new(
        Box::new(device),
        Some(NcbiBuffer::new(NcbiStdio::Cout {
            block: 4096,
            lines: false,
        })),
        true,
        "blastp",
        Site::Report,
    );
    let posts = posts_of(&stream);
    (stream, calls, posts)
}

/// Runs `serial_object_of` on `stream` (expecting it to fail) and finishes the stream.
fn finish_serial_failure(
    stream: &mut ReportStream,
    object: &[u8],
    pieces: &[BufferPiece],
) -> (i32, String) {
    let mut ostream = NcbiOstream::report(stream_of(stream));
    let error = serial_object_of(&mut ostream, object, pieces).unwrap_err();
    drop(ostream);
    native(stream.finish(Err(error.into())))
}

#[test]
fn a_serial_objects_close_writes_its_failed_piece_again_and_that_write_decides_the_end() {
    // NCBI BLAST+ 2.17.0 blastp outfmt 11 on a non-blocking pipe (line RG item T8e's survey,
    // `T/t8e/out/ncbi/bpbig.11`): a write of the object fails (`EAGAIN`), and `Close` clears the
    // stream's state and writes the object stream's buffer again, the failed piece and what it
    // left (strbuffer.cpp:853-854, :894). Its pieces write at the second (4,016 bytes held,
    // then 80 more fill the buffer): it is written again whole, 4,096 bytes, at `Close`'s flush.
    let (object, pieces) = asn_object(10_000);
    let rewrite = &object[4016..8112];
    // The write again lands: `Close` posts nothing, and the object's exception ends the run at
    // `CATCH_ALL`.
    let (mut stream, calls, posts) = standard_output_over(&[None]);
    assert_eq!(
        finish_serial_failure(&mut stream, &object, &pieces),
        (6, "BLAST failed to write output\n".to_string())
    );
    assert!(lock(&posts).is_empty());
    let made = lock(&calls).clone();
    assert_eq!(made.len(), 2);
    assert_eq!((made[0].1, made[1].1), (None, Some(4096)));
    assert_eq!(made[1].0, rewrite);
    // It fails too: `Close` posts 802.4, and the post's tie throws (`std::terminate`).
    let (mut stream, calls, posts) = standard_output_over(&[None, None]);
    assert_eq!(finish_serial_failure(&mut stream, &object, &pieces).0, -6);
    assert!(lock(&posts).is_empty());
    assert_eq!(lock(&calls)[1].0, rewrite);
    // On the `-out` file the write again (the bytes the file's buffer kept and the piece) fails
    // as the file's write did: 802.4, then `CATCH_ALL`.
    let (device, calls) = Recorder::new(&[None, None]);
    let mut stream = ReportStream::file(
        Box::new(device),
        crate::cli::NcbiStdio::File,
        "blastp",
        Site::Report,
    );
    let posts = posts_of(&stream);
    let post = cannot_close_post("blastp");
    let got_file = finish_serial_failure(&mut stream, &object, &pieces);
    assert_eq!(
        got_file,
        (6, format!("{post}BLAST failed to write output\n"))
    );
    assert!(lock(&posts).is_empty());
    assert_eq!(lock(&calls).len(), 2);
}

#[test]
fn an_xml2_reports_close_writes_again_and_its_catch_posts_after_it() {
    // NCBI BLAST+ 2.17.0 blastp outfmt 15 on a non-blocking pipe (`T/t8e/out/ncbi/bpbig.15`):
    // the write again lands (84 bytes after the failed 4,096), and the catch's post still
    // terminates, its tie throwing on the bad `cout`.
    let (object, pieces) = asn_object(5000);
    for script in [&[None][..], &[None, None]] {
        let (mut stream, calls, posts) = standard_output_over(script);
        let mut out = NcbiOstream::report(stream_of(&mut stream));
        out.site(Site::Xml2Report { json: true }).unwrap();
        let error = std::io::Write::write_all(&mut out, &object).unwrap_err();
        assert!(is_undecided_report_write_failure(&error), "xml2 write");
        let error = out
            .resolve_object(&mut HeldPieces {
                pieces: &pieces,
                object: &object,
            })
            .unwrap_err();
        drop(out);
        assert_eq!(native(stream.finish(Err(error.into()))).0, -6);
        assert!(lock(&posts).is_empty());
        // The pieces write at the second (4,016 bytes held, 80 fill the buffer): it is
        // written again with nothing left, 984 bytes, at `Close`'s flush.
        assert_eq!(sizes(&calls), [4096, 984]);
        assert_eq!(lock(&calls)[1].0, &object[4016..]);
    }
    // Where `cerr` takes no post's tie (`-logfile`, or a failed `cerr`), the write again
    // decides the 802.4 before the catch's post.
    for (script, close) in [(&[None][..], ""), (&[None, None], "802.4")] {
        let (mut stream, _, posts) = standard_output_over(script);
        lock(&stream.0).untied_posts = true;
        let mut untied = NcbiOstream::report(stream_of(&mut stream));
        untied.site(Site::Xml2Report { json: true }).unwrap();
        let _ = std::io::Write::write_all(&mut untied, &object);
        let error = untied
            .resolve_object(&mut HeldPieces {
                pieces: &pieces,
                object: &object,
            })
            .unwrap_err();
        assert!(is_caught_report_write_failure(&error));
        let post_text = String::from_utf8(lock(&posts).clone()).unwrap();
        assert_eq!(
            post_text.contains("(802.4)"),
            !close.is_empty(),
            "{post_text}"
        );
        assert!(
            post_text.ends_with("Error: [blastp] JSON format failed\n"),
            "{post_text}"
        );
    }
}

#[test]
fn an_error_archive_written_again_at_its_close_lands_or_posts_its_write_fault() {
    // `PrintErrorArchive` after `CATCH_ALL` on the bad standard output: the archive's first write
    // fails at the stream's sentry, and `Close` writes the first piece and what it left again.
    // Where that write lands, nothing is posted; where it fails, the write fault 802.5 at the
    // bytes the buffer had put.
    let archive = [b'a'; 357];
    let pieces = [BufferPiece::new(276, 80), BufferPiece::new(81, 0)];
    for (script, fault) in [(&[None][..], false), (&[None, None], true)] {
        let (mut err_stream, calls, posts) = standard_output_over(script);
        let failed = std::io::Write::write_all(&mut err_stream, &[b'x'; 5000]).unwrap_err();
        assert_eq!(native(err_stream.finish(Err(failed.into()))).0, 6);
        err_stream.site(Site::Serial).unwrap();
        let error = std::io::Write::write_all(&mut err_stream, &archive).unwrap_err();
        assert!(is_undecided_report_write_failure(&error));
        err_stream
            .resolve_object(&mut HeldPieces {
                pieces: &pieces,
                object: &archive,
            })
            .unwrap();
        err_stream.site(Site::Report).unwrap();
        let posts = String::from_utf8(lock(&posts).clone()).unwrap();
        // NCBI's text in LOSAT's words (`crate::wording::losat_text`).
        let post = crate::wording::losat_text(
            "Error: (802.5) [blastp] CObjectOStream: error at byte 356: stack is empty: \
             write fault\n",
        );
        assert_eq!(posts, if fault { &*post } else { "" });
        let made = lock(&calls).clone();
        assert_eq!(made.len(), 2);
        assert_eq!(made[1].0, &archive[..356]);
    }
}

#[test]
fn a_post_while_standard_output_failed_terminates() {
    use std::io::Write;
    let mut stream = ReportStream::new(
        Box::new(FailAt(0)),
        Some(NcbiBuffer::new(NcbiStdio::Cout {
            block: 4096,
            lines: false,
        })),
        true,
        "blastn",
        Site::Report,
    );
    stream.write_all(b"held").unwrap();
    // `cerr`'s tie writes what `cout` holds and fails inside the post's destructor.
    assert!(lock(&stream.0).tie().is_err());
    assert_eq!(native(stream.finish(Ok(()))).0, -6);
}

#[test]
fn a_failed_standard_error_is_bad_and_the_run_goes_on_without_its_tie() {
    // review 2 D2: a post that standard error does not take makes `cerr` bad; the run goes on,
    // a later post writes nothing and makes none of standard output's writes before it.
    use std::io::Write;
    let took = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
    let mut stream = ReportStream::new(
        Box::new(Limited {
            took: took.clone(),
            limit: usize::MAX,
        }),
        Some(NcbiBuffer::new(NcbiStdio::Cout {
            block: 4096,
            lines: false,
        })),
        true,
        "blastn",
        Site::Report,
    );
    lock(&stream.0).diagnostics = Some((Box::new(FailAt(0)), Cerr::new()));
    stream.write_all(b"first").unwrap();
    // The first post's tie writes what standard output holds; standard error fails.
    lock(&stream.0).post("Warning: [blastn] w1\n").unwrap();
    assert_eq!(lock(&took).as_slice(), b"first");
    stream.write_all(b"second").unwrap();
    lock(&stream.0).post("Warning: [blastn] w2\n").unwrap();
    assert_eq!(lock(&took).as_slice(), b"first");
    assert!(stream.finish(Ok(())).is_ok());
    assert_eq!(lock(&took).as_slice(), b"firstsecond");
}

#[test]
fn a_refused_strategy_file_comes_after_ncbis_writes() {
    // merge 4's edge (fix 3): `-out /dev/full -export_search_strategy /dev/full` outfmt 0. NCBI's
    // prolog flush fails before its first request: `BLAST failed to write output`, exit 6.
    use std::io::Write;
    let mut stream = ReportStream::file(
        Box::new(FailAt(0)),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Report,
    );
    let mut ostream = NcbiOstream::report(stream_of(&mut stream));
    ostream.write_all(b"BLASTN (LOSAT 0.2.0)\n\n").unwrap();
    // The prolog's flush is NCBI's write, which fails there, before the request.
    let failed = ostream.ncbi_flush().unwrap_err();
    assert!(is_report_write_failure(&failed));
    drop(ostream);
    let refusal = anyhow::anyhow!("refused");
    assert_eq!(
        native(stream.finish(Err(refusal))),
        (6, "BLAST failed to write output\n".to_string())
    );
    // A device that takes them: NCBI's writes so far are made, and the refusal follows them.
    let took = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
    let mut stream = ReportStream::file(
        Box::new(Limited {
            took: took.clone(),
            limit: usize::MAX,
        }),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Report,
    );
    let mut ostream = NcbiOstream::report(stream_of(&mut stream));
    ostream.write_all(b"BLASTN (LOSAT 0.2.0)\n\n").unwrap();
    ostream.ncbi_flush().unwrap();
    ostream.write_all(b"Reference: ...").unwrap();
    assert_eq!(lock(&took).as_slice(), b"BLASTN (LOSAT 0.2.0)\n\n");
    drop(ostream);
    let refusal = stream.finish(Err(anyhow::anyhow!("refused"))).unwrap_err();
    assert_eq!(refusal.to_string(), "refused");
    assert_eq!(
        lock(&took).as_slice(),
        b"BLASTN (LOSAT 0.2.0)\n\nReference: ..."
    );
}

#[test]
fn strategy_stream_models_close_failure_and_subsequent_write_fault() {
    use crate::report::archive::{ArchiveEncoding, ArchiveHandle, ArchiveRequest, OptionsHandle};

    // Batch 1 (< 8,191 B) on a full device: `Close` flush fails, sets `bad`, posts the 4-line
    // chain (4 ERROR messages in outfmt 11), and returns `Ok(())`.
    let mut stream =
        StrategyStream::new(Box::new(FailAt(0)), crate::cli::NcbiStdio::File, "blastp");
    let handle = ArchiveHandle::new(
        ArchiveEncoding::Text,
        ArchiveRequest {
            program: "blastp",
            application: "blastp",
            service: "plain",
            algorithm: Vec::new(),
            database: None,
            subjects: None,
            step_number: None,
        },
        OptionsHandle::default(),
    );
    let doc1 = vec![b'a'; 906];
    let pieces1 = [BufferPiece::new(905, 0), BufferPiece::new(1, 0)];
    let mut diag = Vec::new();
    stream
        .write_object(&doc1, &pieces1, &[], &mut diag, Some(&handle))
        .unwrap();
    let diag_text = String::from_utf8(diag.clone()).unwrap();
    let lines: Vec<&str> = diag_text.lines().collect();
    assert_eq!(lines.len(), 4, "{diag_text}");
    assert!(lines[0].contains("error at byte 906: stack is empty: cannot close output stream"));
    // NCBI's `COStreamBuffer::Flush: failed` in LOSAT's words.
    assert!(lines[1].contains("Output buffer: flush failed"));
    assert!(lines[2].contains("byte 906: cannot close output stream"));
    assert!(lines[3].contains("Cannot close serializing output stream"));
    assert!(!diag_text.contains("CIOException"));
    assert!(!diag_text.contains("CSerialException"));
    assert_eq!(handle.take_messages().len(), 4);

    // Batch 2 on the already-bad stream: fails immediately on piece 0 with a single 802.5
    // `write fault` at `size + leave = 975` (before the 1-byte separator) and `StrategyWriteFault`.
    let doc2 = vec![b'b'; 976];
    let pieces2 = [BufferPiece::new(975, 0), BufferPiece::new(1, 0)];
    diag.clear();
    let err = stream
        .write_object(&doc2, &pieces2, &[], &mut diag, Some(&handle))
        .unwrap_err();
    assert!(is_strategy_write_fault(&err));
    // NCBI's text in LOSAT's words (`crate::wording::losat_text`).
    assert_eq!(
        String::from_utf8(diag).unwrap(),
        crate::wording::losat_text(
            "Error: (802.5) [blastp] CObjectOStream: error at byte 975: stack is empty: write fault\n"
        )
    );
    let msgs = handle.take_messages();
    assert_eq!(msgs.len(), 1);
    assert_eq!(msgs[0].0, crate::report::diag_log::ERROR);
    assert!(String::from_utf8_lossy(&msgs[0].1)
        .contains("error at byte 975: stack is empty: write fault"));
}

#[test]
fn strategy_stream_partial_request_ends_by_its_document_end() {
    // NCBI BLAST+ 2.17.0 (`tblastn` and `psiblast -in_pssm` of a PSSM whose delayed member's number
    // passes Int4, `-export_search_strategy /dev/full`): the delay buffer's throw unwinds, and
    // `Close`'s flush of the 420 bytes written posts NCBI's chain at byte 420; the run goes on to
    // the exception.
    let doc = vec![b'a'; 420];
    let mut stream =
        StrategyStream::new(Box::new(FailAt(0)), crate::cli::NcbiStdio::File, "tblastn");
    let mut diag = Vec::new();
    stream
        .write_partial(&doc, &[], &[], DocumentEnd::Unwound, &mut diag, None)
        .unwrap();
    let mut chain = Vec::new();
    for line in close_failure_posts("tblastn", 420) {
        post_strategy_error(&mut chain, None, &line).unwrap();
    }
    assert_eq!(
        String::from_utf8(diag.clone()).unwrap(),
        String::from_utf8(chain).unwrap()
    );
    assert!(stream.failed());
    // On the stream that is bad now, `Close`'s write of the bytes fails at once: its write fault
    // (`InGoodState`), posted, no `StrategyWriteFault`.
    diag.clear();
    stream
        .write_partial(&doc, &[], &[], DocumentEnd::Unwound, &mut diag, None)
        .unwrap();
    assert_eq!(
        String::from_utf8(diag.clone()).unwrap(),
        crate::wording::losat_text(
            "Error: (802.5) [tblastn] CObjectOStream: error at byte 420: stack is empty: write fault\n"
        )
    );
    // `Close`'s write of more bytes than the file's buffer holds reaches the device: its write
    // fault at the request's length.
    let long = vec![b'b'; 9000];
    let mut stream =
        StrategyStream::new(Box::new(FailAt(0)), crate::cli::NcbiStdio::File, "tblastn");
    diag.clear();
    stream
        .write_partial(&long, &[], &[], DocumentEnd::Unwound, &mut diag, None)
        .unwrap();
    assert_eq!(
        String::from_utf8(diag.clone()).unwrap(),
        crate::wording::losat_text(
            "Error: (802.5) [tblastn] CObjectOStream: error at byte 9000: stack is empty: write fault\n"
        )
    );
    assert!(stream.failed());
    // The stream's own throw (`DocumentEnd::Thrown`): the flush's failure is swallowed.
    let mut stream =
        StrategyStream::new(Box::new(FailAt(0)), crate::cli::NcbiStdio::File, "tblastn");
    diag.clear();
    stream
        .write_partial(&doc, &[], &[], DocumentEnd::Thrown, &mut diag, None)
        .unwrap();
    assert!(diag.is_empty(), "{}", String::from_utf8_lossy(&diag));
    assert!(stream.failed());
}

fn full_asn_piece() -> BufferPiece {
    BufferPiece::new(4016, 80)
}

#[test]
fn strategy_stream_large_request_faults_at_piece_plus_back_limit() {
    // 3 pieces of 4,016 B (leave = 80) + tail: pieces 0+1 = 8,032 B (< 8,191 B) stay buffered;
    // piece 2 pushes past 8,191 B and triggers the device write, failing at 8,032 + 4,016 + 80 = 12,128.
    let took = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
    let mut stream = StrategyStream::new(
        Box::new(Limited {
            took: took.clone(),
            limit: 10_000,
        }),
        crate::cli::NcbiStdio::File,
        "tblastn",
    );
    let doc = vec![b'x'; 13_000];
    let pieces = [
        full_asn_piece(),
        full_asn_piece(),
        full_asn_piece(),
        BufferPiece::new(951, 0),
        BufferPiece::new(1, 0),
    ];
    let mut diag = Vec::new();
    let err = stream
        .write_object(&doc, &pieces, &[], &mut diag, None)
        .unwrap_err();
    assert!(is_strategy_write_fault(&err));
    assert_eq!(lock(&took).len(), 10_000);
    // NCBI's text in LOSAT's words (`crate::wording::losat_text`).
    assert_eq!(
        String::from_utf8(diag).unwrap(),
        crate::wording::losat_text(
            "Error: (802.5) [tblastn] CObjectOStream: error at byte 12128: stack is empty: write fault\n"
        )
    );
}

#[test]
fn strategy_stream_byte_block_fault_posts_line_and_live_stack_trace() {
    // When `FlushBuffer` with `false` fails inside a constructed `CObjectOStream::ByteBlock`
    // (`ncbi2na`), `~ByteBlock()` unwinds into `Unended` while `CObjectOStreamAsn` is still alive,
    // posting `line N: <stack>: write fault` instead of `byte P: stack is empty: write fault`.
    let mut stream =
        StrategyStream::new(Box::new(FailAt(0)), crate::cli::NcbiStdio::File, "blastn");
    let mut doc = b"line1\nline2\n".repeat(350);
    doc.resize(13_000, b'A');
    let trace =
        "Blast4-request.body.queue-search.queries.bioseq-set.seq-set.E.seq.inst.seq-data.ncbi2na";
    let expected_line = 1 + doc[..12128].iter().filter(|&&b| b == b'\n').count();
    let pieces = [
        full_asn_piece(),
        full_asn_piece(),
        BufferPiece {
            size: 4016,
            leave: 80,
            byte_block_trace: Some(trace.to_string()),
            raw_eols: 0,
        },
        BufferPiece::new(951, 0),
        BufferPiece::new(1, 0),
    ];
    let mut out_diag = Vec::new();
    let err = stream
        .write_object(&doc, &pieces, &[], &mut out_diag, None)
        .unwrap_err();
    assert!(is_strategy_write_fault(&err));
    // NCBI's text in LOSAT's words (`crate::wording::losat_text`).
    assert_eq!(
        String::from_utf8(out_diag).unwrap(),
        crate::wording::losat_text(&format!(
            "Error: (802.5) [blastn] CObjectOStream: error at line {expected_line}: {trace}: write fault\n"
        ))
    );
}

/// A PSSM file's and a side file's write fault inside a byte block takes the search strategy's
/// form (`write_fault_post`, one form for all): NCBI's line and the stack's trace, then LOSAT's
/// write failure (exit status 6). A file that did not open fails at the object stream's first
/// write (`write_object_file`); one that opened fails where its buffer first writes to the
/// device (`object_file_failure`, as a side file's `SideFileWriter::part`). Nothing goes to the
/// run's diagnostics: the post leaves with the write failure.
#[test]
fn an_object_files_write_fault_inside_a_byte_block_posts_its_line_and_trace() {
    use DocumentEnd::{Thrown, Unwound, Whole};
    let mut doc = b"line1\nline2\n".repeat(350);
    doc.resize(13_000, b'A');
    let trace = "PssmWithParameters.pssm.query.seq.inst.seq-data.ncbistdaa";
    let traced = |size, leave| BufferPiece {
        size,
        leave,
        byte_block_trace: Some(trace.to_string()),
        raw_eols: 0,
    };
    // NCBI's post at the line of the document's byte `position`, in LOSAT's words.
    let want = |position: usize| {
        let line = 1 + doc[..position].iter().filter(|&&b| b == b'\n').count();
        let post = crate::wording::losat_text(&format!(
            "Error: (802.5) [psiblast] CObjectOStream: error at line {line}: {trace}: write fault\n"
        ))
        .into_owned();
        (6, format!("{post}BLAST failed to write output\n"))
    };
    let text = |result: anyhow::Result<()>| {
        let error = result.expect_err("the run fails");
        let native = error
            .downcast_ref::<crate::cli::NativeError>()
            .expect("LOSAT's write failure");
        (
            native.exit,
            String::from_utf8(native.text().into_owned()).unwrap(),
        )
    };
    // A file that did not open: the first write, 4,016 bytes and the 80 it leaves (byte 4,096).
    let first = || vec![traced(4016, 80), BufferPiece::new(8904, 0)];
    // A device that takes nothing: the file's buffer holds the first two pieces (8,032 bytes) and
    // writes at the third, inside the byte block (byte 12,128).
    let third = || {
        vec![
            full_asn_piece(),
            full_asn_piece(),
            traced(4016, 80),
            BufferPiece::new(951, 0),
            BufferPiece::new(1, 0),
        ]
    };
    let mut diagnostics = Vec::new();
    {
        let mut posts = crate::report::archive::RunDiagnostics::new(&mut diagnostics, None);
        let unopened = write_object_file(
            Err::<std::io::Sink, _>(std::io::Error::other("no such directory")),
            crate::cli::NcbiStdio::File,
            &doc,
            first,
            "psiblast",
            Whole,
            &mut posts,
        );
        assert_eq!(text(unopened.map(|_| ())), want(4096));
        let opened = write_object_file(
            Ok(FailAt(0)),
            crate::cli::NcbiStdio::File,
            &doc,
            third,
            "psiblast",
            Whole,
            &mut posts,
        );
        assert_eq!(text(opened.map(|_| ())), want(12_128));
        // A write before NCBI's throw, or before an exception from outside the stream, fails as
        // without it.
        for end in [Thrown, Unwound] {
            let thrown = write_object_file(
                Ok(FailAt(0)),
                crate::cli::NcbiStdio::File,
                &doc,
                third,
                "psiblast",
                end,
                &mut posts,
            );
            assert_eq!(text(thrown.map(|_| ())), want(12_128), "{end:?}");
        }
    }
    assert!(diagnostics.is_empty());
    let side = SideFileWriter::new(
        FailAt(0),
        crate::cli::NcbiStdio::File,
        true,
        Some("psiblast"),
    )
    .whole(&doc, third);
    assert_eq!(text(side), want(12_128));
}

// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:338-354, :527-531
// NCBI reference (598d8ae6): c++/include/serial/impl/objstack.hpp:201-214
/// An object file whose object stream fails only at its `Close`'s flush (a document that its
/// buffer holds whole) gets NCBI's chain of four posts on the run's diagnostics and the run goes
/// on (`Ok(false)`), whatever runs it. Where NCBI's stream throws at the document's end (an element
/// stated as `NULL`), the throw's flush is inside a handler that catches every exception and
/// `Close` does not throw again: a failed open or device that no write of the buffer before the
/// throw met is swallowed (`Ok(true)`), nothing posted. Where an exception from outside the stream
/// leaves it (a delay buffer's read that failed), its `Close` flushes the bytes it holds at the
/// document's length: the chain (a device that fails), or the write fault (a file that did not
/// open), goes to the run's diagnostics (`Ok(false)`; NCBI BLAST+ 2.17.0, probes D.full and D.nodir
/// of line WQA D48 review r2: `error at byte 282`, the document's length).
#[test]
fn an_object_files_close_only_failure_posts_ncbis_chain_and_a_throw_swallows_it() {
    use DocumentEnd::{Thrown, Unwound, Whole};
    let doc = b"PssmWithParameters ::= {}\n";
    let whole = || vec![BufferPiece::new(doc.len(), 0)];
    let unopened = || Err::<std::io::Sink, _>(std::io::Error::other("no such directory"));
    let mut diagnostics = Vec::new();
    {
        let mut posts = crate::report::archive::RunDiagnostics::new(&mut diagnostics, None);
        let closed = write_object_file(
            Ok(FailAt(0)),
            crate::cli::NcbiStdio::File,
            doc,
            whole,
            "psiblast",
            Whole,
            &mut posts,
        );
        assert!(!closed.unwrap());
    }
    assert_eq!(
        diagnostics,
        close_failure_posts("psiblast", doc.len()).concat()
    );
    let mut diagnostics = Vec::new();
    {
        let mut posts = crate::report::archive::RunDiagnostics::new(&mut diagnostics, None);
        let thrown = write_object_file(
            Ok(FailAt(0)),
            crate::cli::NcbiStdio::File,
            doc,
            whole,
            "psiblast",
            Thrown,
            &mut posts,
        );
        assert!(thrown.unwrap());
        // NCBI's stream threw before its first write of its buffer.
        let unopened = write_object_file(
            unopened(),
            crate::cli::NcbiStdio::File,
            doc,
            Vec::new,
            "psiblast",
            Thrown,
            &mut posts,
        );
        assert!(unopened.unwrap());
    }
    assert!(diagnostics.is_empty());
    // The exception left the stream before its first write of its buffer: `Close` writes the
    // document whole.
    let mut diagnostics = Vec::new();
    {
        let mut posts = crate::report::archive::RunDiagnostics::new(&mut diagnostics, None);
        let closed = write_object_file(
            Ok(FailAt(0)),
            crate::cli::NcbiStdio::File,
            doc,
            Vec::new,
            "psiblast",
            Unwound,
            &mut posts,
        );
        assert!(!closed.unwrap());
    }
    assert_eq!(
        diagnostics,
        close_failure_posts("psiblast", doc.len()).concat()
    );
    let mut diagnostics = Vec::new();
    {
        let mut posts = crate::report::archive::RunDiagnostics::new(&mut diagnostics, None);
        let closed = write_object_file(
            unopened(),
            crate::cli::NcbiStdio::File,
            doc,
            Vec::new,
            "psiblast",
            Unwound,
            &mut posts,
        );
        assert!(!closed.unwrap());
    }
    assert_eq!(
        String::from_utf8(diagnostics).unwrap(),
        crate::wording::losat_text(&format!(
            "Error: (802.5) [psiblast] CObjectOStream: error at byte {}: stack is empty: write fault\n",
            doc.len()
        ))
    );
}

#[test]
fn strategy_stream_interleaves_803_7_posts_around_8191_byte_flush() {
    // Both device writes and diagnostics land in one shared buffer (modelling `2>&1` on one pipe).
    #[derive(Clone)]
    struct SharedBuf(std::sync::Arc<std::sync::Mutex<Vec<u8>>>);
    impl std::io::Write for SharedBuf {
        fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
            lock(&self.0).extend_from_slice(buf);
            Ok(buf.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }

    let merged = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
    let mut stream = StrategyStream::new(
        Box::new(SharedBuf(merged.clone())),
        crate::cli::NcbiStdio::File,
        "blastp",
    );
    let mut diag = SharedBuf(merged.clone());
    let mut doc = vec![b'A'; 4016];
    doc.extend(std::iter::repeat_n(b'B', 4016));
    doc.extend(std::iter::repeat_n(b'C', 4016));
    doc.extend(b"TAIL\n");
    let pieces = [
        full_asn_piece(),
        full_asn_piece(),
        full_asn_piece(),
        BufferPiece::new(4, 0),
        BufferPiece::new(1, 0),
    ];
    let posts = vec![
        (4016u64, b"[POST1]\n".to_vec()),
        (12048u64, b"[POST2]\n".to_vec()),
    ];
    stream
        .write_object(&doc, &pieces, &posts, &mut diag, None)
        .unwrap();
    let out = lock(&merged).clone();
    // POST1 occurs at written=4016 while the 8,191 B file buffer still holds piece 0, so it lands
    // BEFORE pieces 0+1+2 (12,048 B); POST2 occurs at written=12048 AFTER pieces 0+1+2 flushed
    // and BEFORE `Close` flushes `TAIL\n`.
    let mut expected = Vec::new();
    expected.extend_from_slice(b"[POST1]\n");
    expected.extend_from_slice(&doc[..12048]);
    expected.extend_from_slice(b"[POST2]\n");
    expected.extend_from_slice(&doc[12048..]);
    assert_eq!(out, expected);
}

#[test]
fn a_thrown_request_on_the_reports_standard_output_posts_between_its_writes() {
    // `-export_search_strategy -` with the report on standard output (`CoutStrategy`'s report
    // stream, #1897 review r3 L3): a request that NCBI's object stream ended by its throw or by an
    // unwinding is NCBI's writes of its buffer before the end, each one insertion, then the end's
    // flush of the bytes after them (`ThrowError1`'s, `Close`'s), one insertion more; a `803.7`
    // post made after the first write follows that write's bytes (`cerr`'s tie writes what `cout`
    // holds first) and comes before the rest, as on `cout` apart from the report
    // (`StrategyStream::write_partial`). Standard output and standard error are one pipe (`2>&1`).
    #[derive(Clone, Default)]
    struct Merged(std::sync::Arc<std::sync::Mutex<Vec<u8>>>);
    impl std::io::Write for Merged {
        fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
            lock(&self.0).extend_from_slice(buf);
            Ok(buf.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    /// `cerr`, tied to the report's `cout` (`Core::tie`).
    struct TiedCerr {
        report: std::sync::Arc<std::sync::Mutex<Core>>,
        merged: Merged,
    }
    impl std::io::Write for TiedCerr {
        fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
            lock(&self.report).tie()?;
            std::io::Write::write(&mut self.merged, buf)
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }

    let mut doc = vec![b'A'; 4000];
    doc.extend(std::iter::repeat_n(b'B', 1500));
    let pieces = [BufferPiece::new(4000, 0)];
    let posts = vec![(4000u64, b"[POST]\n".to_vec())];
    let mut expected = doc[..4000].to_vec();
    expected.extend_from_slice(b"[POST]\n");
    expected.extend_from_slice(&doc[4000..]);
    for end in [DocumentEnd::Thrown, DocumentEnd::Unwound] {
        let merged = Merged::default();
        let report = ReportStream::new(
            Box::new(merged.clone()),
            Some(NcbiBuffer::new(NcbiStdio::Cout {
                block: 4096,
                lines: false,
            })),
            true,
            "psiblast",
            Site::Report,
        );
        let mut strategy = CoutStrategy::new("psiblast");
        strategy.attach(&RequestPoint(std::sync::Arc::downgrade(&report.0)));
        let mut cerr = TiedCerr {
            report: report.0.clone(),
            merged: merged.clone(),
        };
        strategy
            .write_partial(&doc, &pieces, &posts, end, &mut cerr, None)
            .unwrap();
        drop(cerr);
        drop(report);
        // Before: the request was one insertion of all its bytes, and the post came after them.
        assert!(*lock(&merged.0) == expected, "{end:?}");
    }
}

/// A device that records each write call: whether it is a gathered write (`writev`), and its
/// size.
#[derive(Clone, Default)]
struct Kinds(std::sync::Arc<std::sync::Mutex<Vec<(bool, usize)>>>);

impl std::io::Write for Kinds {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        lock(&self.0).push((false, buf.len()));
        Ok(buf.len())
    }

    fn write_vectored(&mut self, bufs: &[std::io::IoSlice<'_>]) -> std::io::Result<usize> {
        let n = bufs.iter().map(|buf| buf.len()).sum();
        lock(&self.0).push((true, n));
        Ok(n)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// A report stream of `stream` (standard output unless the `-out` file) over a `Kinds`.
fn report_over_kinds(stream: NcbiStdio) -> (ReportStream, Kinds) {
    let kinds = Kinds::default();
    let report = ReportStream::new(
        Box::new(kinds.clone()),
        Some(NcbiBuffer::new(stream)),
        !stream.is_file(),
        "blastn",
        Site::Report,
    );
    (report, kinds)
}

const STANDARD_OUTPUT: NcbiStdio = NcbiStdio::Cout {
    block: 4096,
    lines: false,
};

#[test]
fn a_full_buffers_write_is_one_write_and_an_insertion_past_the_file_buffer_one_writev() {
    let filled = format!("{}W190 C C", "W1000 ".repeat(8));
    let cases: [(&str, NcbiStdio, &[(bool, usize)]); 5] = [
        // glibc copies the insertion's first bytes into the buffer it completes and writes the
        // buffer (`_IO_new_file_xsputn`; the tables' rows `C W4096`: 4096,1, `W8192 W8192`:
        // 8192,4096,4096).
        ("C W4096", STANDARD_OUTPUT, &[(false, 4096), (false, 1)]),
        (
            "W8192 W8192",
            STANDARD_OUTPUT,
            &[(false, 8192), (false, 4096), (false, 4096)],
        ),
        // The file buffer writes an insertion that reaches its end with what it holds, in one
        // gathered write, also where it holds nothing (`xsputn`, `xsputn_2`; rows `C W8191`:
        // 8192, `W8192`: 8192).
        ("C W8191", NcbiStdio::File, &[(true, 8192)]),
        ("W8192", NcbiStdio::File, &[(true, 8192)]),
        // A put at its full buffer goes into it and the buffer is written (`overflow`).
        (&filled, NcbiStdio::File, &[(false, 8192)]),
    ];
    for (ops, stream, expected) in cases {
        let (report, kinds) = report_over_kinds(stream);
        replay_ops(&report, ops).unwrap();
        drop(report);
        assert_eq!(*lock(&kinds.0), expected, "{stream:?}: {ops}");
    }
}

/// A report written to LOSAT's buffer before the stream (`ReportChunks`) in writes of any sizes
/// makes the same write calls of the device: the buffer's insertions depend on the report's
/// bytes and NCBI's flushes alone.
#[test]
fn lossats_buffer_before_the_stream_makes_the_same_writes_in_any_split() {
    let report: Vec<u8> = (0..40_000u32)
        .map(|i| {
            if i % 61 == 60 {
                b'\n'
            } else {
                b'a' + (i % 26) as u8
            }
        })
        .collect();
    // NCBI flushes after the report's first 30,000 bytes.
    let flush_at = 30_000;
    let splits: [&[usize]; 6] = [
        &[usize::MAX],
        &[1],
        &[7, 100, 3_000],
        &[8_191, 8_192, 8_193],
        &[20_000],
        &[4_096],
    ];
    for stream in [STANDARD_OUTPUT, NcbiStdio::File] {
        let mut seen = Vec::new();
        for split in splits {
            let (mut report_stream, kinds) = report_over_kinds(stream);
            {
                let mut chunks = ReportChunks::new(&mut report_stream);
                let mut at = 0;
                for &size in split.iter().cycle() {
                    if at == report.len() {
                        break;
                    }
                    let limit = if at < flush_at {
                        flush_at
                    } else {
                        report.len()
                    };
                    let end = limit.min(at.saturating_add(size));
                    std::io::Write::write_all(&mut chunks, &report[at..end]).unwrap();
                    if end == flush_at {
                        chunks.ncbi_flush().unwrap();
                    }
                    at = end;
                }
            }
            drop(report_stream);
            let calls = lock(&kinds.0).clone();
            assert_eq!(
                calls.iter().map(|&(_, size)| size).sum::<usize>(),
                report.len(),
                "{stream:?}"
            );
            if stream == STANDARD_OUTPUT {
                assert!(calls.iter().all(|&(gathered, _)| !gathered), "{calls:?}");
            }
            seen.push(calls);
        }
        assert!(
            seen.windows(2).all(|pair| pair[0] == pair[1]),
            "{stream:?}: {seen:?}"
        );
    }
}

/// A side file's document (`write_side_file`) is written as the `-out` file's stream writes the
/// same insertions, its object stream's pieces, and `Close`: a piece that the file buffer cannot
/// keep (with what it holds, 8,191 bytes or more) is written with what the buffer holds in one
/// gathered write (NCBI 2.17.0 `blastn -outfmt 13`'s first
/// side file of the T8e review probe: a `writev` of 8,192 bytes, then a `write` of 7,315).
#[test]
fn a_side_files_pieces_are_written_as_the_out_files_stream_writes_them() {
    // A newline every 70 bytes (what a terminal's buffer writes through).
    let document: Vec<u8> = (0..15_507u32)
        .map(|i| match i % 70 {
            69 => b'\n',
            at => b'a' + (at % 26) as u8,
        })
        .collect();
    let cases: [&[usize]; 4] = [
        &[4_096, 4_096, 4_096, 3_219],
        &[10, 700, 4_000, 4_096, 6_701],
        &[15_507],
        &[],
    ];
    // macOS's file buffer (`NcbiStdio::MacFile`) writes a side file's pieces as its report stream
    // does too (`NcbiBuffer::written`), on a terminal through each `fwrite`'s last newline.
    let streams = [
        NcbiStdio::File,
        NcbiStdio::MacFile {
            block: 4096,
            lines: false,
        },
        NcbiStdio::MacFile {
            block: 16384,
            lines: false,
        },
        NcbiStdio::MacFile {
            block: 16384,
            lines: true,
        },
    ];
    for (stream, sizes) in streams
        .into_iter()
        .flat_map(|stream| cases.map(|sizes| (stream, sizes)))
    {
        let pieces: Vec<BufferPiece> = sizes.iter().map(|&n| BufferPiece::new(n, 0)).collect();
        let side = Kinds::default();
        SideFileWriter::new(side.clone(), stream, true, Some("BLASTN"))
            .whole(&document, || pieces)
            .unwrap();
        let landed: usize = lock(&side.0).iter().map(|&(_, n)| n).sum();
        assert_eq!(landed, document.len(), "{stream:?} {sizes:?}");
        let (mut report, kinds) = report_over_kinds(stream);
        let mut at = 0;
        for &n in sizes {
            std::io::Write::write_all(&mut report, &document[at..at + n]).unwrap();
            at += n;
        }
        std::io::Write::write_all(&mut report, &document[at..]).unwrap();
        drop(report);
        assert_eq!(*lock(&side.0), *lock(&kinds.0), "{stream:?} {sizes:?}");
    }
}

/// A device that keeps the bytes it takes, and counts those it takes from the memory `from` (one
/// insertion's own bytes: written from where they are, not from a copy).
struct Places {
    taken: std::sync::Arc<std::sync::Mutex<(Vec<u8>, usize)>>,
    from: std::ops::Range<usize>,
}

impl Places {
    fn take(&self, buf: &[u8]) {
        let start = buf.as_ptr() as usize;
        let mut taken = lock(&self.taken);
        taken.0.extend_from_slice(buf);
        if self.from.contains(&start) && start + buf.len() <= self.from.end {
            taken.1 += buf.len();
        }
    }
}

impl std::io::Write for Places {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.take(buf);
        Ok(buf.len())
    }

    fn write_vectored(&mut self, bufs: &[std::io::IoSlice<'_>]) -> std::io::Result<usize> {
        bufs.iter().for_each(|buf| self.take(buf));
        Ok(bufs.iter().map(|buf| buf.len()).sum())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

#[test]
fn a_long_insertion_is_written_from_where_it_is() {
    // A string of the input of a megabyte or more (rpsbproc's title of a query) after an insertion
    // that NCBI's buffer holds: what NCBI's buffer writes of it goes to the device from the
    // insertion's own bytes, and the stream keeps only what NCBI's buffer holds after it (fewer
    // than `NCBI_BUFSIZ` bytes), in a tool's stream and in a report's, so the string is not held
    // twice (line RG-KB 9a-2).
    let long: Vec<u8> = (0..1 << 20).map(|i| b'a' + (i % 26) as u8).collect();
    let from = long.as_ptr() as usize..long.as_ptr() as usize + long.len();
    let lead = b"QUERY\tQuery_1\tPeptide\t1000\t";
    for stream in [
        NcbiStdio::File,
        NcbiStdio::Cout {
            block: 4096,
            lines: false,
        },
    ] {
        for tool in [false, true] {
            let taken = std::sync::Arc::new(std::sync::Mutex::new((Vec::new(), 0)));
            let places = Places {
                taken: taken.clone(),
                from: from.clone(),
            };
            let mut report = ReportStream::new(
                Box::new(places),
                Some(NcbiBuffer::new(stream)),
                false,
                "rpsbproc",
                Site::Report,
            );
            if tool {
                report.set_tool();
            }
            std::io::Write::write_all(&mut report, lead).unwrap();
            std::io::Write::write_all(&mut report, &long).unwrap();
            let held = lock(&report.0).held.capacity();
            std::io::Write::write_all(&mut report, b"\n").unwrap();
            drop(report);
            let (bytes, in_place) = &*lock(&taken);
            assert!(
                *bytes == [&lead[..], &long, b"\n"].concat(),
                "{stream:?} {tool}"
            );
            assert!(
                *in_place + NCBI_BUFSIZ > long.len(),
                "{stream:?} {tool}: {in_place}"
            );
            assert!(held <= 2 * NCBI_BUFSIZ, "{stream:?} {tool}: {held}");
        }
    }
}

// A buffer of `CutBuffer::of_writes` keeps its writes' ends apart in one byte or more each; its
// cuts are those of a list that cuts at each write's end, before the cuts made after it there.
#[test]
fn the_ends_of_a_buffer_of_writes_are_each_writes_end_among_its_other_cuts() {
    use std::io::Write;
    let mut buffer = CutBuffer::of_writes(16, 4);
    let mut want = Cuts::default();
    let mut at = 0;
    fn write(buffer: &mut CutBuffer, want: &mut Cuts, at: &mut usize, bytes: &[u8]) {
        buffer.write_all(bytes).unwrap();
        *at += bytes.len();
        if !bytes.is_empty() {
            want.push(*at, Cut::Insertion);
        }
    }
    buffer.site(Site::Tabular).unwrap();
    want.push(0, Cut::Site(Site::Tabular));
    // Ends 127 and 128 bytes apart (one LEB128 byte and two), 16,384 (three), none, one.
    for len in [3, 127, 128, 0, 16_384, 1, 1] {
        write(&mut buffer, &mut want, &mut at, &vec![b'a'; len]);
    }
    buffer.ncbi_flush().unwrap();
    want.push(at, Cut::Flush);
    buffer.put(b'\t');
    at += 1;
    want.push(at, Cut::Put);
    buffer.insertion(b"xyz");
    at += 3;
    want.push(at, Cut::Insertion);
    write(&mut buffer, &mut want, &mut at, b"12");
    buffer.site(Site::Report).unwrap();
    want.push(at, Cut::Site(Site::Report));
    buffer.endl();
    at += 1;
    want.push(at, Cut::Put);
    want.push(at, Cut::Flush);
    // `write!` writes its pieces one by one.
    let tab = '\t';
    write!(buffer, "{tab}{}", 42).unwrap();
    want.push(at + 1, Cut::Insertion);
    want.push(at + 3, Cut::Insertion);
    let (bytes, cuts) = buffer.into_parts();
    assert_eq!(bytes.len(), at + 3);
    assert_eq!(cuts, want);
    // A buffer of no write keeps its cuts.
    let mut buffer = CutBuffer::of_writes(0, 0);
    buffer.ncbi_flush().unwrap();
    assert_eq!(buffer.into_parts().1, {
        let mut cuts = Cuts::default();
        cuts.push(0, Cut::Flush);
        cuts
    });
}

/// Each write that a `ReportWrite` is given, in order (the default insertions: one `write_all`
/// each).
#[derive(Default)]
struct Insertions(Vec<Vec<u8>>);

impl std::io::Write for Insertions {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.0.push(buf.to_vec());
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

impl ReportWrite for Insertions {}

// The bytes of a buffer of `CutBuffer::of_writes` between its marks (`CutBuffer::mark`), written
// from each mark to the next (`CutBuffer::write_between`), are the insertions that `write_to`
// makes of the whole buffer: each write one insertion, whatever the marks between them (at the
// start, two at one place, after a write of no byte, after writes whose ends take one LEB128
// byte, two and three), and nothing between equal marks.
#[test]
fn the_writes_between_a_buffers_marks_are_its_insertions() {
    use std::io::Write;
    let lengths = [3usize, 127, 128, 0, 16_384, 1, 1, 200, 5, 300];
    let writes = |at: usize, len: usize| vec![b'a' + at as u8; len];
    let mut buffer = CutBuffer::of_writes(16, 4);
    let mut marks = vec![buffer.mark()];
    assert_eq!(marks[0], WriteMark::default());
    for (at, &len) in lengths.iter().enumerate() {
        buffer.write_all(&writes(at, len)).unwrap();
        if at % 3 != 1 {
            marks.push(buffer.mark());
        }
        if at == 5 {
            marks.push(buffer.mark());
        }
    }
    marks.push(buffer.mark());
    let mut between = Insertions::default();
    for pair in marks.windows(2) {
        buffer
            .write_between(&mut between, pair[0], pair[1])
            .unwrap();
    }
    let mut whole = Insertions::default();
    buffer.write_to(&mut whole).unwrap();
    let expected: Vec<Vec<u8>> = lengths
        .iter()
        .enumerate()
        .filter(|&(_, &len)| len > 0)
        .map(|(at, &len)| writes(at, len))
        .collect();
    assert_eq!(whole.0, expected);
    assert_eq!(between.0, expected);
}

/// The command line's process writes a side file's document in NCBI's pieces
/// (`SideFileWriter`) with the search's stream (`ReportStream::of_cli`) and without it
/// (blast_formatter's `formatter_output`: NCBI 2.17.0 `blast_formatter -outfmt 13 -out` writes
/// each side file in 89 writes, as the search does); a library call writes it in one write.
#[test]
fn a_command_lines_side_file_is_written_in_pieces_with_or_without_the_searchs_stream() {
    let document: Vec<u8> = (0..15_507u32).map(|i| b'a' + (i % 26) as u8).collect();
    let pieces = || -> Vec<BufferPiece> {
        [4_096, 4_096, 4_096, 3_219]
            .iter()
            .map(|&n| BufferPiece::new(n, 0))
            .collect()
    };
    let expected = Kinds::default();
    let (mut report, kinds) = report_over_kinds(NcbiStdio::File);
    let mut at = 0;
    for piece in pieces() {
        std::io::Write::write_all(&mut report, &document[at..at + piece.size]).unwrap();
        at += piece.size;
    }
    drop(report);
    *lock(&expected.0) = lock(&kinds.0).clone();
    assert!(lock(&expected.0).len() > 1);
    for program in [Some("BLASTN"), None] {
        let side = Kinds::default();
        SideFileWriter::new(side.clone(), crate::cli::NcbiStdio::File, true, program)
            .whole(&document, pieces)
            .unwrap();
        assert_eq!(*lock(&side.0), *lock(&expected.0), "{program:?}");
    }
    let side = Kinds::default();
    SideFileWriter::new(side.clone(), crate::cli::NcbiStdio::File, false, None)
        .whole(&document, pieces)
        .unwrap();
    assert_eq!(*lock(&side.0), [(false, document.len())]);
}

/// M-F3b S4: a side file written in parts (`SideFileWriter::part`: a report of outfmt 13 or 14
/// written while it is made, in parts that end after NCBI's buffer writes) makes the device writes
/// of the file written in one part, and a device that fails at a piece's write ends it as the one
/// part does (that piece's 802.5 post with "BLAST failed to write output", exit status 6, the
/// posts made before that piece: `posted_before_failure`), whichever part the failing piece is in;
/// where only `Close`'s write fails, `finish` returns `Close`'s chain for the report's posts
/// before it, the same for every split.
#[test]
fn a_side_file_written_in_parts_makes_the_writes_and_the_end_of_one_part() {
    let sizes = [100usize, 4_096, 4_096, 9_000, 4_096, 4_096, 4_516];
    let document: Vec<u8> = (0..sizes.iter().sum::<usize>())
        .map(|i| b'a' + (i % 26) as u8)
        .collect();
    let pieces: Vec<BufferPiece> = sizes.iter().map(|&n| BufferPiece::new(n, 7)).collect();
    let splits: [&[usize]; 4] = [
        &[0, 7],
        &[0, 2, 4, 5, 7],
        &[0, 1, 2, 3, 4, 5, 6, 7],
        &[0, 0, 3, 7],
    ];
    // The end of the file (`finish`, or the failed part's error) and, after a failed part, the
    // document's bytes whose posts NCBI made (the part's start and `posted_before_failure`).
    type End = (anyhow::Result<Option<Vec<u8>>>, Option<usize>);
    let write = |device: &mut dyn std::io::Write, split: &[usize]| -> End {
        let mut writer =
            SideFileWriter::new(device, crate::cli::NcbiStdio::File, true, Some("BLASTN"));
        let mut at = 0;
        for ends in split.windows(2) {
            let part = &pieces[ends[0]..ends[1]];
            let n: usize = part.iter().map(|piece| piece.size).sum();
            if let Err(error) = writer.part(&document[at..at + n], part) {
                let posted = writer.posted_before_failure().map(|posted| at + posted);
                return (Err(error), posted);
            }
            at += n;
        }
        (writer.finish(), None)
    };
    let one = Kinds::default();
    assert!(matches!(
        write(&mut one.clone(), splits[0]),
        (Ok(None), None)
    ));
    assert_eq!(lock(&one.0).len(), 4, "{:?}", lock(&one.0));
    for split in splits {
        let side = Kinds::default();
        assert!(matches!(write(&mut side.clone(), split), (Ok(None), None)));
        assert_eq!(*lock(&side.0), *lock(&one.0), "{split:?}");
    }
    // The device's writes: 8,292 bytes at the third piece (ends 8,292), 9,000 at the fourth
    // (17,292), 8,192 at the sixth (25,484), 4,516 at `Close` (30,000); a limit inside each of the
    // first three fails that piece, whose start ends the posts made (100 + 4,096 + 4,096 = 8,292
    // before the fourth piece, 21,388 before the sixth).
    let ended = |limit: usize, split: &[usize]| {
        let took = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
        let mut device = Limited {
            took: took.clone(),
            limit,
        };
        let (end, posted) = write(&mut device, split);
        let took = lock(&took).len();
        (end, posted, took)
    };
    for (limit, posted) in [
        (0, 4_196),
        (50, 4_196),
        (8_292, 8_292),
        (17_000, 8_292),
        (20_000, 21_388),
    ] {
        let end = |split: &[usize]| {
            let (end, posted, took) = ended(limit, split);
            let error = end.unwrap_err();
            let native = error
                .downcast_ref::<crate::cli::NativeError>()
                .expect("NCBI's end");
            (native.exit, native.message.clone(), posted, took)
        };
        let whole = end(splits[0]);
        assert_eq!((whole.0, whole.2), (6, Some(posted)), "{limit}");
        for split in splits {
            assert_eq!(end(split), whole, "{limit} {split:?}");
        }
    }
    // Only `Close`'s write fails: every piece landed, and `finish` hands back the chain of posts
    // at the stream's end.
    for split in splits {
        let (end, posted, took) = ended(26_000, split);
        let chain: Vec<u8> = close_failure_posts("BLASTN", 30_000).concat();
        assert_eq!(
            (end.unwrap(), posted, took),
            (Some(chain), None, 26_000),
            "{split:?}"
        );
    }
    // That `Close` ends the run's report stream as a failed write (`note_side_failure`): the run
    // goes on after NCBI's chain and ends with exit status 6.
    let mut report = ReportStream::file(
        Box::new(Writes2(Default::default())),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Report,
    );
    let device = Limited {
        took: Default::default(),
        limit: 26_000,
    };
    let mut writer = SideFileWriter::new(device, crate::cli::NcbiStdio::File, true, Some("BLASTN"))
        .noting(&report);
    writer.part(&document, &pieces).expect("every piece lands");
    assert!(writer.finish().expect("Close's chain").is_some());
    assert_eq!(
        native(report.end(Ok(()))),
        (6, "BLAST failed to write output\n".to_string())
    );
}

/// A side file of the search whose write fails (`SideFileWriter`) ends the run with "BLAST
/// failed to write output" once, exit status 6: the write fault's error holds NCBI's post and the
/// text, and the run's report stream ends a run that ends with it with that error alone; a run
/// that dropped the error and ends well or silently
/// ends with the text (`note_side_failure`, `Core::end`); a side file written whole leaves the
/// run's end as it was.
#[test]
fn a_side_files_write_fault_ends_the_run_with_one_text_where_its_error_is_dropped_too() {
    let text = "BLAST failed to write output\n";
    let document: Vec<u8> = (0..15_507u32).map(|i| b'a' + (i % 26) as u8).collect();
    let pieces = || -> Vec<BufferPiece> {
        [4_096, 4_096, 4_096, 3_219]
            .iter()
            .map(|&n| BufferPiece::new(n, 0))
            .collect()
    };
    let stream = || {
        ReportStream::file(
            Box::new(Writes2(Default::default())),
            crate::cli::NcbiStdio::File,
            "blastn",
            Site::Report,
        )
    };
    let fails = |report: &ReportStream| {
        let failed =
            SideFileWriter::new(FailAt(0), crate::cli::NcbiStdio::File, true, Some("BLASTN"))
                .noting(report)
                .whole(&document, pieces);
        failed.expect_err("the side file fails")
    };
    let mut report = stream();
    let fault = fails(&report);
    let (exit, message) = native(report.end(Err(fault)));
    assert_eq!(exit, 6);
    assert!(message.starts_with("Error: (802.5) "), "{message}");
    assert!(message.contains("error at byte 8192: "), "{message}");
    assert!(message.ends_with(text), "{message}");
    assert_eq!(message.matches(text).count(), 1, "{message}");
    let ends: [anyhow::Result<()>; 2] = [Ok(()), Err(crate::cli::NativeError::silent_end().into())];
    for result in ends {
        let mut report = stream();
        drop(fails(&report));
        assert_eq!(native(report.end(result)), (6, text.to_string()));
    }
    let mut report = stream();
    let written = SideFileWriter::new(
        std::io::sink(),
        crate::cli::NcbiStdio::File,
        true,
        Some("BLASTN"),
    )
    .noting(&report)
    .whole(&document, pieces);
    assert!(written.is_ok());
    assert!(report.end(Ok(())).is_ok());
}

/// `Core::insert_write_ends` (direct LEB128 walk) and `Core::insert_cut_run` (with `room` skip)
/// make the exact same device writes as calling `write_all` / `put` one by one on `ReportStream`,
/// across every `NcbiStdio` mode, multi-byte LEB128 deltas, boundary crossings, `Cut::Put`, and
/// mid-run device failure.
#[test]
fn insert_write_ends_and_room_skip_match_serial_writes_across_stdio_modes() {
    use std::io::Write;
    let modes = [
        NcbiStdio::File,
        NcbiStdio::Cout {
            block: 4096,
            lines: false,
        },
        NcbiStdio::Cout {
            block: 1024,
            lines: true,
        },
        NcbiStdio::Cout {
            block: 16,
            lines: false,
        },
        NcbiStdio::Cout {
            block: 16,
            lines: true,
        },
        NcbiStdio::MacFile {
            block: 4096,
            lines: false,
        },
        NcbiStdio::MacFile {
            block: 16384,
            lines: false,
        },
        NcbiStdio::MacFile {
            block: 4096,
            lines: true,
        },
        NcbiStdio::MacFile {
            block: 16384,
            lines: true,
        },
        NcbiStdio::MacCout {
            block: 16384,
            lines: false,
        },
        NcbiStdio::MacCout {
            block: 16384,
            lines: true,
        },
    ];
    // Mix of tiny tabular-like fields, newlines, LEB128 boundaries (127, 128, 16_384), and
    // lengths that hit File (8191) and Cout (4096 / 1024 / 16) boundaries cleanly.
    let mut chunks: Vec<Vec<u8>> = Vec::new();
    for (idx, &len) in [
        3usize, 1, 7, 1, 12, 1, 127, 128, 0, 4095, 1, 1, 4096, 8190, 1, 1, 8191, 8192, 16_384, 5,
    ]
    .iter()
    .enumerate()
    {
        let mut v = vec![b'a' + (idx % 26) as u8; len];
        if idx % 3 == 0 && !v.is_empty() {
            *v.last_mut().unwrap() = b'\n';
        }
        chunks.push(v);
    }
    // Many short writes (~200 writes of 1..15 B) so the room-skip loop spans multiple blocks.
    for i in 0..250usize {
        let len = (i % 15) + 1;
        let mut v = vec![b'0' + (i % 10) as u8; len];
        if i % 11 == 0 {
            v[len / 2] = b'\n';
        }
        chunks.push(v);
    }
    let scripts: [&[Option<usize>]; 2] = [&[], &[Some(usize::MAX), None]];
    // A flush first (`flushed`) puts macOS's file buffer where its `FILE`'s blocks end before an
    // insertion's bytes (`NcbiBuffer::written`).
    let flushed_over = |device, stream, flushed: bool| {
        let mut report = report_over(device, stream);
        if flushed {
            let _ = report
                .write_all(&[b'f'; 70])
                .and_then(|()| lock(&report.0).flush());
        }
        report
    };
    for (stream, flushed) in modes
        .into_iter()
        .flat_map(|stream| [(stream, false), (stream, true)])
    {
        for script in scripts {
            // 1. Reference: serial write_all directly to ReportStream.
            let (dev_ref, calls_ref) = Recorder::new(script);
            let mut r_ref = flushed_over(dev_ref, stream, flushed);
            let res_ref = chunks.iter().try_for_each(|c| r_ref.write_all(c));
            let res_ref_ok = res_ref.is_ok();
            drop(r_ref);

            // 2. Direct LEB128 walk: CutBuffer::of_writes -> write_to (insert_write_ends).
            let (dev_we, calls_we) = Recorder::new(script);
            let mut r_we = flushed_over(dev_we, stream, flushed);
            let mut buf_we = CutBuffer::of_writes(64, 16);
            for c in &chunks {
                buf_we.write_all(c).unwrap();
            }
            let res_we_ok = buf_we.write_to(&mut r_we).is_ok();
            drop(r_we);

            // 3. Expanded cuts: into_parts -> CutCursor::write (insert_cut_run with room skip).
            let (dev_cr, calls_cr) = Recorder::new(script);
            let mut r_cr = flushed_over(dev_cr, stream, flushed);
            let mut buf_cr = CutBuffer::of_writes(64, 16);
            for c in &chunks {
                buf_cr.write_all(c).unwrap();
            }
            let (bytes, cuts) = buf_cr.into_parts();
            let res_cr_ok = cuts
                .cursor()
                .write(&mut r_cr, &bytes, 0, bytes.len())
                .is_ok();
            drop(r_cr);

            assert_eq!(
                res_we_ok, res_ref_ok,
                "{stream:?} {flushed} script={script:?} write_ends ok"
            );
            assert_eq!(
                res_cr_ok, res_ref_ok,
                "{stream:?} {flushed} script={script:?} cut_run ok"
            );
            assert_eq!(
                *lock(&calls_we),
                *lock(&calls_ref),
                "{stream:?} {flushed} script={script:?} write_ends calls"
            );
            assert_eq!(
                *lock(&calls_cr),
                *lock(&calls_ref),
                "{stream:?} {flushed} script={script:?} cut_run calls"
            );
        }
    }
    // Also verify `Cut::Put` at exact File (8190/8191) and Cout (4095/4096) boundaries in
    // `insert_cut_run`.
    for stream in [
        NcbiStdio::File,
        NcbiStdio::Cout {
            block: 4096,
            lines: false,
        },
    ] {
        let fill = if stream == NcbiStdio::File {
            8190
        } else {
            4095
        };
        let (dev_put_ref, calls_put_ref) = Recorder::new(&[]);
        let r_put_ref = report_over(dev_put_ref, stream);
        {
            let mut core = lock(&r_put_ref.0);
            core.insert(&vec![b'x'; fill]).unwrap();
            for _ in 0..2 {
                core.put(b"\n").unwrap();
            }
            core.insert(b"tail").unwrap();
        }
        drop(r_put_ref);

        let (dev_put, calls_put) = Recorder::new(&[]);
        let mut r_put = report_over(dev_put, stream);
        let mut buf = CutBuffer::default();
        buf.insertion(&vec![b'x'; fill]);
        for _ in 0..2 {
            buf.put(b'\n');
        }
        buf.insertion(b"tail");
        buf.write_to(&mut r_put).unwrap();
        drop(r_put);

        assert_eq!(
            *lock(&calls_put),
            *lock(&calls_put_ref),
            "{stream:?} put boundary"
        );
    }
}

/// A device that keeps what it takes: `room` bytes, then every write fails (a file at its size
/// limit, as `FailAt`).
struct KeptUntil {
    kept: std::sync::Arc<std::sync::Mutex<Vec<u8>>>,
    room: usize,
}

impl std::io::Write for KeptUntil {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        if self.room == 0 {
            return Err(std::io::Error::other("File too large"));
        }
        let n = buf.len().min(self.room);
        self.room -= n;
        lock(&self.kept).extend_from_slice(&buf[..n]);
        Ok(n)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// A query's BLAST XML report written in parts, one after each `Hit`
/// (`blast_xml::writer::HitSink::drain`, `query_warnings::write_posts_part`), makes the device
/// writes, the posts and the end of its one write (`write_posts_to`): with no failure, and where
/// the device fails inside a `Hit` (a failure that NCBI's formatter catches in
/// `Site::XmlIteration`: the rest of the `Iteration` is skipped across the parts after it, and
/// no later post of the report is made), on a file and on standard output (whose post's tie
/// fails).
#[test]
fn a_report_written_in_parts_is_written_as_its_one_write() {
    use crate::report::blast_xml::writer::DocumentPost;
    use crate::report::blast_xml::DocumentPosts;
    use crate::report::query_warnings::{write_posts_part, write_posts_to, HitPosts, PartCarry};
    // The document's header (`Site::Report`), the `Iteration`'s head and `<Iteration_hits>`,
    // 12 `Hit`s, `</Iteration_hits>` and the `Iteration`'s tail.
    let (header, head, hit, hits, tail) = (300, 140, 1_500, 12, 80);
    let mut report = Vec::new();
    let mut cuts = vec![(0, Cut::Site(Site::Report))];
    report.extend(std::iter::repeat_n(b'h', header));
    cuts.push((report.len(), Cut::Site(Site::XmlIteration)));
    report.extend(std::iter::repeat_n(b'i', head));
    cuts.push((report.len(), Cut::Insertion));
    let mut ends = Vec::new();
    for n in 0..hits {
        report.extend(std::iter::repeat_n(b'a' + n as u8, hit));
        cuts.push((report.len(), Cut::Insertion));
        ends.push(report.len());
    }
    report.extend(std::iter::repeat_n(b't', tail));
    cuts.push((report.len() - tail + 17, Cut::Insertion));
    cuts.push((report.len(), Cut::Site(Site::Report)));
    // A load's text at the start of `Hit`s 2, 6 and 11 (`HitPosts::document`).
    let posts: Vec<DocumentPost> = [1, 5, 10]
        .iter()
        .map(|&n| DocumentPost {
            at: ends[n - 1],
            text: format!("load {n}\n").into_bytes(),
            cerr: false,
        })
        .collect();
    // The posts and cuts of `report[from..to]`, at its offsets: the cuts after `from` (those at 0
    // too in the first part), the posts from `from` on (those at `to` too in the last).
    let part_posts = |from: usize, to: usize, last: bool| {
        let mut part = Cuts::default();
        for &(at, cut) in &cuts {
            if (at > from || from == 0) && at <= to {
                part.push(at - from, cut);
            }
        }
        let mut hits = HitPosts::default();
        hits.document(DocumentPosts {
            posts: posts
                .iter()
                .filter(|post| post.at >= from && (post.at < to || last))
                .map(|post| DocumentPost {
                    at: post.at - from,
                    text: post.text.clone(),
                    cerr: post.cerr,
                })
                .collect(),
            cuts: part,
            ..DocumentPosts::default()
        });
        hits
    };
    let file = |room: usize, stdout: bool| {
        let kept = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
        let device = Box::new(KeptUntil {
            kept: kept.clone(),
            room,
        });
        let stream = if stdout {
            ReportStream::new(
                device,
                Some(NcbiBuffer::new(NcbiStdio::Cout {
                    block: 4096,
                    lines: false,
                })),
                true,
                "blastn",
                Site::Report,
            )
        } else {
            ReportStream::file(device, crate::cli::NcbiStdio::File, "blastn", Site::Report)
        };
        let posts = posts_of(&stream);
        (stream, kept, posts)
    };
    let mut caught = 0;
    for stdout in [false, true] {
        for room in [usize::MAX, 0, 100, 4096, 8191, 12_000] {
            let ended = |stream: &mut ReportStream,
                         kept: &std::sync::Arc<std::sync::Mutex<Vec<u8>>>,
                         posts: &std::sync::Arc<std::sync::Mutex<Vec<u8>>>,
                         diagnostics: Vec<u8>,
                         written: anyhow::Result<()>| {
                let written = written.map_err(|error| error.to_string());
                let end = stream
                    .finish(written.clone().map_err(anyhow::Error::msg))
                    .map_err(|error| error.to_string());
                (
                    lock(kept).clone(),
                    lock(posts).clone(),
                    diagnostics,
                    written,
                    end,
                )
            };
            let (mut stream, kept, stream_posts) = file(room, stdout);
            let mut diagnostics = Vec::new();
            let whole = part_posts(0, report.len(), true);
            let written = write_posts_to(&report, &whole, 0, &mut stream, &mut diagnostics, None);
            let one = ended(&mut stream, &kept, &stream_posts, diagnostics, written);

            let (mut stream, kept, stream_posts) = file(room, stdout);
            let mut diagnostics = Vec::new();
            let mut carry = PartCarry::default();
            let mut from = 0;
            let mut written = Ok(());
            for to in ends.iter().copied().chain([report.len()]) {
                let last = to == report.len();
                let part = part_posts(from, to, last);
                written = write_posts_part(
                    &report[from..to],
                    &part,
                    0,
                    &mut stream,
                    &mut diagnostics,
                    None,
                    &mut carry,
                    last,
                );
                if written.is_err() {
                    break;
                }
                from = to;
            }
            let parts = ended(&mut stream, &kept, &stream_posts, diagnostics, written);
            assert_eq!(parts, one, "room {room}, standard output {stdout}");
            if room != usize::MAX && !one.1.is_empty() {
                caught += 1;
            }
        }
    }
    // The failures inside the `Hit`s were caught (posted) on the file.
    assert!(caught >= 4, "{caught}");
}

/// `report`, a report of outfmt 16 made of NCBI's buffer writes `pieces`, written to a file of
/// `room` bytes in the parts that end after the pieces `ends` (as `blast_xml2::writer::ReportParts`
/// hands them on, each with its pieces, `Cuts::object_pieces`), then the formatter's end: what the
/// file kept, the posts, and the run's end.
fn xml2_report_in_parts(
    report: &[u8],
    pieces: &[BufferPiece],
    ends: &[usize],
    room: usize,
) -> (Vec<u8>, String, (i32, String)) {
    let site = Site::Xml2Report { json: false };
    let kept = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
    let mut stream = ReportStream::file(
        Box::new(KeptUntil {
            kept: kept.clone(),
            room,
        }),
        crate::cli::NcbiStdio::File,
        "blastn",
        Site::Report,
    );
    let posts = posts_of(&stream);
    let mut ostream = NcbiOstream::report(stream_of(&mut stream));
    let (mut carry, mut first, mut from) = (CursorCarry::default(), 0, 0);
    let mut result = Ok(());
    for &end in ends.iter().chain([&pieces.len()]) {
        let last = end == pieces.len();
        let part = pieces[first..end].to_vec();
        let size: usize = part.iter().map(|piece| piece.size).sum();
        let bytes = &report[from..from + size];
        let mut cuts = Cuts::default();
        if first == 0 {
            cuts.push(0, Cut::Site(site));
        }
        let mut at = 0;
        for piece in &part {
            at += piece.size;
            if !last || at < size {
                cuts.push(at, Cut::Insertion);
            }
        }
        // The bytes NCBI's buffer kept after the part's writes (`BufferPiece::leave`).
        let kept = part.last().map_or(0, |piece| piece.leave);
        let after = if last {
            &[][..]
        } else {
            &report[from + size..(from + size + kept).min(report.len())]
        };
        cuts.object_pieces(0, part, after);
        if last {
            cuts.push(size, Cut::Flush);
            cuts.push(size, Cut::Site(Site::Report));
        }
        let mut cursor = cuts.cursor_after(carry);
        result = if last {
            cursor.write(&mut ostream, bytes, 0, size)
        } else {
            cursor.write_part_end(&mut ostream, bytes, 0)
        };
        if result.is_err() {
            break;
        }
        carry = cursor.carry();
        (first, from) = (end, from + size);
    }
    let result = match result {
        Err(error) if !is_caught_report_write_failure(&error) => Err(error.into()),
        _ => Ok(()),
    };
    drop(ostream);
    // A file with room for the whole report ends the run as a success.
    let ended = match stream.finish(result) {
        Ok(()) => (0, String::new()),
        result => native(result),
    };
    let kept = lock(&kept).clone();
    let posts = String::from_utf8(lock(&posts).clone()).unwrap();
    (kept, posts, ended)
}

#[test]
fn an_xml2_report_in_parts_fails_at_the_device_where_the_report_written_whole_does() {
    // M-F3b S3: a report of 16 handed on in parts, each ending after a write of NCBI's buffer
    // (which keeps its last byte, `BufferPiece::leave`, for the next write), on a file that fills
    // inside a later part, at a part's end, or at the report's `Close`: the file keeps the same
    // bytes, the same posts, the same end as the report written in one part.
    let report = [
        &b"<BlastOutput2>\n"[..],
        &b"  <x>12345</x>\n".repeat(1500),
        b"</BlastOutput2>\n",
    ]
    .concat();
    let pieces = report_pieces(Site::Xml2Report { json: false }, &report);
    assert!(pieces.len() > 4, "{} pieces", pieces.len());
    // Every other write of the buffer ends a part; each leaves a byte in it.
    assert!(pieces[..pieces.len() - 1]
        .iter()
        .all(|piece| piece.leave == 1));
    let ends: Vec<usize> = (2..pieces.len()).step_by(2).collect();
    assert!(ends.len() > 1, "{ends:?}");
    // The byte where each part ends.
    let part_ends: Vec<usize> = std::iter::once(0)
        .chain(
            ends.iter()
                .map(|&end| pieces[..end].iter().map(|piece| piece.size).sum()),
        )
        .collect();
    let rooms = [
        100,
        part_ends[1] - 1,
        part_ends[1],
        part_ends[1] + 1,
        part_ends[2] + 700,
        report.len() - 1,
        report.len(),
    ];
    for room in rooms {
        let whole = xml2_report_in_parts(&report, &pieces, &[], room);
        let parts = xml2_report_in_parts(&report, &pieces, &ends, room);
        assert_eq!(parts.1, whole.1, "room {room}");
        assert_eq!(parts.2, whole.2, "room {room}");
        assert!(
            parts.0 == whole.0,
            "room {room}: {} vs {} bytes",
            parts.0.len(),
            whole.0.len()
        );
    }
}

// NCBI reference (598d8ae6): c++/include/util/strbuffer.inl:315-319
// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:1164-1182
// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:668-673
/// A write fault inside a byte block is posted at NCBI's line, which leaves out the ends of line
/// before the block that its line count does not count (those of a delay buffer's or a string's
/// bytes, `BufferPiece::raw_eols`).
#[test]
fn a_write_faults_line_leaves_out_the_ends_of_line_that_the_line_count_does_not_count() {
    // 12 ends of line before the buffer's end, byte 72.
    let doc = b"line1\nline2\n".repeat(10);
    let trace = "PssmWithParameters.pssm.query.seq.inst.seq-data.ncbistdaa";
    for raw_eols in [0, 1, 3] {
        let piece = BufferPiece {
            size: 60,
            leave: 12,
            byte_block_trace: Some(trace.to_string()),
            raw_eols,
        };
        let post = String::from_utf8(write_fault_post("psiblast", &doc, 60, &piece)).unwrap();
        let line = 13 - raw_eols;
        assert!(
            post.contains(&format!(" error at line {line}: {trace}: write fault\n")),
            "{raw_eols}: {post}"
        );
    }
}

/// macOS's file buffer (`NcbiStdio::MacFile`) in a report stream: after a flush, its `FILE` of a
/// block above 4,096 bytes writes blocks that end before an insertion's bytes
/// (`NcbiBuffer::written`), and on a terminal (`lines`) writes through the last newline of each
/// `fwrite`, a prefix of the bytes held where it is in the put area. After each insertion, `put`
/// or flush the device has every byte inserted but those that the buffer holds, each write of
/// NCBI's one write of the device.
#[test]
fn macos_file_buffer_in_a_report_stream_writes_what_its_buffer_wrote() {
    use std::io::Write;
    const PUT: usize = usize::MAX;
    const FLUSH: usize = 0;
    let ops = [
        70, FLUSH, 1, 37, 4095, 4096, PUT, 4097, 5000, 1, 16384, 20000, 3, PUT, 70, 70, FLUSH,
        12289, 1, 1, 4094, PUT, 65536, 40000,
    ];
    let mut prefixes = 0;
    let blocks = [
        (4096, false),
        (16384, false),
        (65536, false),
        (4096, true),
        (16384, true),
    ];
    for (block, lines) in blocks {
        let stream = NcbiStdio::MacFile { block, lines };
        let (device, calls) = Recorder::new(&[]);
        let mut report = report_over(device, stream);
        let mut buffer = NcbiBuffer::new(stream);
        let mut inserted: Vec<u8> = Vec::new();
        let mut writes = 0;
        for round in 0..3 {
            for (i, &op) in ops.iter().enumerate() {
                let before = buffer.held();
                if op == FLUSH {
                    lock(&report.0).flush().unwrap();
                    writes += usize::from(before > 0);
                    buffer.flush();
                } else {
                    let bytes: Vec<u8> = if op == PUT {
                        b"\n".to_vec()
                    } else {
                        // A newline every 71 bytes (what a terminal's buffer writes through).
                        (0..op)
                            .map(|k| match (i + k) % 71 {
                                70 => b'\n',
                                at => b'a' + (at % 26) as u8,
                            })
                            .collect()
                    };
                    inserted.extend_from_slice(&bytes);
                    if op == PUT {
                        lock(&report.0).put(&bytes).unwrap();
                        buffer.sputc(&inserted);
                    } else {
                        report.write_all(&bytes).unwrap();
                        buffer.sputn(bytes.len(), &inserted);
                    }
                    if let Some(written) = buffer.written(before, bytes.len()) {
                        writes += 1;
                        prefixes += usize::from(written.held < before);
                    }
                }
                let device: Vec<u8> = lock(&calls)
                    .iter()
                    .flat_map(|(bytes, _)| bytes.iter().copied())
                    .collect();
                let landed = inserted.len() - buffer.held();
                let at = format!("{stream:?} round {round} op {i} (held {before} before)");
                assert_eq!(device.len(), landed, "{at}: bytes written");
                assert!(
                    device == inserted[..landed],
                    "{at}: the bytes inserted first"
                );
                assert_eq!(lock(&calls).len(), writes, "{at}: writes");
            }
        }
    }
    assert!(prefixes > 0);
}

/// A search strategy's documents into macOS's file buffer (`NcbiStdio::MacFile`), each closed by
/// a flush (`StrategyStream::write_object`), are written as a report stream writes the same
/// insertions and flushes: after the first flush, a block of the bytes held ends before a piece
/// (`NcbiBuffer::written`).
#[test]
fn a_strategys_pieces_into_macos_file_buffer_are_written_as_the_report_stream_writes_them() {
    use std::io::Write;
    let document: Vec<u8> = (0..50_000u32).map(|i| b'a' + (i % 26) as u8).collect();
    // The object stream's writes of its buffer, the last its `Close`'s: the whole document.
    let mut lengths = vec![70usize, 4096, 4096, 4096, 4096, 4096, 4096, 3000, 9000];
    lengths.push(document.len() - lengths.iter().sum::<usize>());
    let pieces: Vec<BufferPiece> = lengths.iter().map(|&n| BufferPiece::new(n, 0)).collect();
    for block in [4096, 16384] {
        let stream = NcbiStdio::MacFile {
            block,
            lines: false,
        };
        let (device, calls) = Recorder::new(&[]);
        let mut strategy = StrategyStream::new(Box::new(device), stream, "blastn");
        let (device, report_calls) = Recorder::new(&[]);
        let mut report = report_over(device, stream);
        let mut diagnostics = Vec::new();
        for _ in 0..3 {
            strategy
                .write_object(&document, &pieces, &[], &mut diagnostics, None)
                .unwrap();
            let mut at = 0;
            for &n in &lengths {
                report.write_all(&document[at..at + n]).unwrap();
                at += n;
            }
            lock(&report.0).flush().unwrap();
        }
        assert!(diagnostics.is_empty());
        assert_eq!(sizes(&calls), sizes(&report_calls), "{stream:?}");
        assert!(*lock(&calls) == *lock(&report_calls), "{stream:?}");
    }
}

// BLASTP's hand-over (`algorithm::blastp` `x_hand_over`): a report written again from a mark goes
// to the device from where the stream wrote before, wherever that is (inside an insertion too), also
// with flushes between; the device gets the whole report once. What the stream held at the restart
// is written, and a report that ends before what the device took says so.
#[test]
fn a_report_written_again_leaves_out_the_bytes_written_before() {
    use std::io::Write;
    let pieces: Vec<Vec<u8>> = [1usize, 700, 0, 4095, 1, 5000, 3, 9000, 20]
        .iter()
        .enumerate()
        .map(|(piece, &len)| {
            (0..len)
                .map(|at| b'a' + ((at * 7 + piece) % 26) as u8)
                .collect()
        })
        .collect();
    let whole = pieces.concat();
    for before in [0, 1, 2, 701, 4796, 4797, 6000, 9797, 9800, 18_000, 18_820] {
        let taken = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
        let mut stream = ReportStream::new(
            Box::new(Writes2(taken.clone())),
            Some(NcbiBuffer::new(NcbiStdio::Cout {
                block: 4096,
                lines: false,
            })),
            true,
            "blastp",
            Site::XmlIteration,
        );
        stream.write_all(b"prolog\n").unwrap();
        let handle = stream.handle();
        let mark = handle.written_mark();
        for part in whole[..before].chunks(1300) {
            stream.write_all(part).unwrap();
        }
        handle.flush().unwrap();
        handle.restart(mark);
        for (at, piece) in pieces.iter().enumerate() {
            stream.write_all(piece).unwrap();
            if at % 2 == 0 {
                handle.flush().unwrap();
            }
        }
        assert_eq!(handle.end_mark().unwrap(), 0, "{before} bytes before");
        stream.write_all(b"end").unwrap();
        // A report that ends before what was written.
        let mark = handle.written_mark();
        stream.write_all(b"twelve bytes").unwrap();
        handle.flush().unwrap();
        stream.write_all(b" held").unwrap();
        handle.restart(mark);
        stream.write_all(b"twelve").unwrap();
        assert_eq!(handle.end_mark().unwrap(), 11);
        assert!(!stream.failed());
        assert!(stream.end(Ok(())).is_ok());
        assert!(
            *lock(&taken) == [b"prolog\n", &whole[..], b"endtwelve bytes held"].concat(),
            "{before} bytes before"
        );
    }
}

// Where the report written again has another byte than the one before among those that the device
// took, the write that ends them (or the report's end, where the stream still holds them) fails and
// so does every later insertion, and the device is given nothing after those bytes.
#[test]
fn a_report_written_again_with_another_byte_writes_nothing_after_it() {
    use std::io::Write;
    let whole: Vec<u8> = (0..20_000).map(|at| b'a' + (at % 26) as u8).collect();
    for before in [1, 701, 4096, 9797, 18_000] {
        for other in [0, before / 2, before - 1] {
            let taken = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
            let mut stream = ReportStream::new(
                Box::new(Writes2(taken.clone())),
                Some(NcbiBuffer::new(NcbiStdio::Cout {
                    block: 4096,
                    lines: false,
                })),
                true,
                "blastp",
                Site::Report,
            );
            stream.write_all(b"prolog\n").unwrap();
            let handle = stream.handle();
            let mark = handle.written_mark();
            for part in whole[..before].chunks(1300) {
                stream.write_all(part).unwrap();
            }
            handle.flush().unwrap();
            handle.restart(mark);
            let mut again = whole.clone();
            again[other] ^= 1;
            let results = again.chunks(700).map(|part| stream.write_all(part));
            // The stream writes whole blocks: the last ones of 18,000 bytes are held to the end.
            assert_eq!(results.last().unwrap().is_err(), before < 18_000);
            let error = handle.end_mark().unwrap_err();
            assert_eq!(error.to_string(), crate::report::left_out::DIFFERS);
            assert!(stream.write_all(b"more").is_err());
            let ended = stream.finish(Err(error.into()));
            assert!(ended.is_err());
            drop((stream, handle));
            assert!(
                *lock(&taken) == [b"prolog\n", &whole[..before]].concat(),
                "{before} bytes before, other at {other}"
            );
        }
    }
}

// The write of what the stream holds at the restart fails: the report made again ends its write at
// the same byte with the same error, though the device would take more by then.
#[test]
fn a_failed_write_of_the_held_bytes_at_a_restart_is_made_again() {
    use std::io::{Error, Result, Write};
    /// Takes three bytes, then fails once.
    struct Full(std::sync::Arc<std::sync::Mutex<Vec<u8>>>, bool);
    impl Write for Full {
        fn write(&mut self, buf: &[u8]) -> Result<usize> {
            let mut taken = lock(&self.0);
            let room = if self.1 { buf.len() } else { 3 - taken.len() };
            if room == 0 && !buf.is_empty() {
                self.1 = true;
                return Err(Error::from_raw_os_error(28));
            }
            let len = room.min(buf.len());
            taken.extend_from_slice(&buf[..len]);
            Ok(len)
        }
        fn flush(&mut self) -> Result<()> {
            Ok(())
        }
    }
    let taken = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
    let stdio = NcbiStdio::Cout {
        block: 4096,
        lines: false,
    };
    let mut stream = ReportStream::new(
        Box::new(Full(taken.clone(), false)),
        Some(NcbiBuffer::new(stdio)),
        true,
        "blastp",
        Site::Report,
    );
    let handle = stream.handle();
    let mark = handle.written_mark();
    stream.write_all(b"held").unwrap();
    handle.restart(mark);
    assert_eq!(*lock(&taken), b"hel");
    assert!(!stream.failed());
    stream.write_all(b"held and more").unwrap();
    let _ = handle.flush();
    assert!(stream.failed());
    let _ = handle.end_mark();
    drop((stream, handle));
    assert_eq!(*lock(&taken), b"hel");
}

/// The start of blastx's document (`NcbiOstream::begin`) waits before an output without a stream of
/// NCBI's: LOSAT's flush before a post writes it, but not to a file, where the run's end writes it
/// (`release`) or loses it (`lose_start`).
#[test]
fn a_start_waits_for_the_flush_before_a_post_or_in_a_file_for_the_end() {
    for (file, lost, at_flush, at_end) in [
        (false, true, "start", "start"),
        (true, false, "", "start"),
        (true, true, "", ""),
    ] {
        let taken = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
        let mut device = Writes2(taken.clone());
        let mut sink = crate::api::local_blast::OutputSink::Writer(&mut device);
        let mut ostream = NcbiOstream::sink(&mut sink).unwrap();
        ostream.file = file;
        ostream.begin(b"start".to_vec()).unwrap();
        ostream.flush().unwrap();
        assert_eq!(*lock(&taken), at_flush.as_bytes(), "file {file}");
        assert_eq!(ostream.holds_start(), file);
        match lost {
            true => ostream.lose_start(),
            false => ostream.release().unwrap(),
        }
        ostream.flush().unwrap();
        assert_eq!(*lock(&taken), at_end.as_bytes(), "file {file}, lost {lost}");
    }
}
