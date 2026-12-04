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
    let mut buffer = ReportStream::file(Box::new(Full(offered.clone())), "blastn", Site::Report);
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
    let mut buffer = ReportStream::file(Box::new(Full(quiet.clone())), "blastn", Site::Report);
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
    let mut stream = ReportStream::file(Box::new(FailAt(10)), "blastn", Site::Tabular);
    stream.write_all(&[b'x'; 100]).unwrap();
    assert_eq!(
        native(stream.finish(Ok(()))),
        (-6, TERMINATE_TEXT.to_string())
    );
    // Where NCBI's buffer writes: the insertion fails, and every later one.
    let mut stream = ReportStream::file(Box::new(FailAt(10)), "blastn", Site::Tabular);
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
    let mut stream = ReportStream::file(Box::new(FailAt(5)), "blastp", Site::Report);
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
fn a_failure_after_the_formatter_or_of_sam_is_not_reported() {
    use std::io::Write;
    // Held to the end, written after `~CBlastFormat`: unreported.
    let mut stream = ReportStream::file(Box::new(FailAt(0)), "blastn", Site::Report);
    stream.write_all(b"held").unwrap();
    assert!(stream.finish(Ok(())).is_ok());
    assert!(stream.failed());
    // SAM writes after `~CBlastFormat`.
    let mut stream = ReportStream::file(Box::new(FailAt(0)), "blastn", Site::Silent);
    stream.write_all(&[b'x'; 9000]).unwrap();
    stream.write_all(b"more").unwrap();
    assert!(stream.finish(Ok(())).is_ok());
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
    let mut stream = ReportStream::file(Box::new(FailAt(0)), "blastn", Site::Report);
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
    let mut stream = ReportStream::file(Box::new(FailAt(0)), "blastp", Site::Report);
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
            ostream.resolve_object(pieces, object)?
        }
        written => written?,
    }
    ostream.site(Site::Report)
}

#[test]
fn a_serial_object_that_fails_inside_ends_the_run_and_one_that_fails_at_close_goes_on() {
    let post = "Error: (802.4) [blastn] [Cannot close serializing output stream] Exception: \
                    basic_ios::clear: iostream error\n";
    let failed = "BLAST failed to write output\n";
    let pieces = [4096, 4096, 1808];
    // The file buffer holds the first piece and writes 8,192 bytes at the second: past 8,000
    // bytes that write fails inside the object (802.4 at `Close`, then `CATCH_ALL`).
    let mut stream = ReportStream::file(Box::new(FailAt(8000)), "blastn", Site::Report);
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
    let mut stream = ReportStream::file(Box::new(FailAt(9000)), "blastn", Site::Report);
    let posts = posts_of(&stream);
    let mut ostream = NcbiOstream::report(stream_of(&mut stream));
    serial_object(&mut ostream, 10_000, &pieces).unwrap();
    assert_eq!(String::from_utf8(lock(&posts).clone()).unwrap(), post);
    let error = serial_object(&mut ostream, 50, &[50]).unwrap_err();
    drop(ostream);
    assert_eq!(
        native(stream.finish(Err(error.into()))),
        (6, format!("{post}{failed}"))
    );
    // A report that the file's buffer holds to `Close`: its flush fails, the run ends well
    // (NCBI 2.17.0, `blastp.f9.q1`: exit 0 after one 802.4).
    let mut stream = ReportStream::file(Box::new(FailAt(0)), "blastp", Site::Report);
    let posts = posts_of(&stream);
    let mut ostream = NcbiOstream::report(stream_of(&mut stream));
    serial_object(&mut ostream, 3000, &[3000]).unwrap();
    drop(ostream);
    assert!(stream.finish(Ok(())).is_ok());
    assert_eq!(lock(&posts).len(), post.len());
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
    let mut stream = ReportStream::file(Box::new(FailAt(0)), "blastn", Site::Report);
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
    stream.resolve_object(&pieces, &archive).unwrap();
    stream.site(Site::Report).unwrap();
    assert_eq!(
        String::from_utf8(lock(&posts).clone()).unwrap(),
        "Error: (802.5) [blastn] CObjectOStream: error at byte 356: stack is empty: write \
             fault\n"
    );
}

#[test]
fn an_xml2_report_that_fails_is_caught_after_its_close() {
    // probe blastn.f16: 802.4 at `Close`, then the catch's post; the run goes on.
    let mut stream = ReportStream::file(Box::new(FailAt(100)), "blastn", Site::Report);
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
    assert_eq!(
        String::from_utf8(lock(&posts).clone()).unwrap(),
        "Error: (802.4) [blastn] [Cannot close serializing output stream] Exception: \
             basic_ios::clear: iostream error\nError: [blastn] XML format failed\n"
    );
}

#[test]
fn a_held_xml2_report_caught_at_its_close_ends_the_run_at_what_follows_it() {
    // review D4 (outfmt 16 with `-subject`): the report that `PrintEpilog` writes is caught
    // (802.4, `XML format failed`), and the end of the document after it throws.
    let mut stream = ReportStream::file(Box::new(FailAt(100)), "blastn", Site::Report);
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
    assert_eq!(
        String::from_utf8(lock(&posts).clone()).unwrap(),
        "Error: (802.4) [blastn] [Cannot close serializing output stream] Exception: \
             basic_ios::clear: iostream error\nError: [blastn] XML format failed\n"
    );
}

#[test]
fn a_tabular_report_flushed_at_each_query_fails_before_the_next_querys_post() {
    // review D2: `~CBlastTabularInfo` flushes after each query; on `-out /dev/full` the first
    // query's flush terminates, before the second query's warning.
    use std::io::Write;
    let mut stream = ReportStream::file(Box::new(FailAt(0)), "blastn", Site::Tabular);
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
        stream != NcbiStdio::File,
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
    let mut stream = ReportStream::file(Box::new(device), "blastp", Site::Report);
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
        let error = out.resolve_object(&pieces, &object).unwrap_err();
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
        let error = untied.resolve_object(&pieces, &object).unwrap_err();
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
        err_stream.resolve_object(&pieces, &archive).unwrap();
        err_stream.site(Site::Report).unwrap();
        let posts = String::from_utf8(lock(&posts).clone()).unwrap();
        let post = "Error: (802.5) [blastp] CObjectOStream: error at byte 356: stack is empty: \
                    write fault\n";
        assert_eq!(posts, if fault { post } else { "" });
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
    let mut stream = ReportStream::file(Box::new(FailAt(0)), "blastn", Site::Report);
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
    let mut stream = StrategyStream::new(Box::new(FailAt(0)), "blastp");
    let handle = ArchiveHandle::new(
        ArchiveEncoding::Text,
        ArchiveRequest {
            program: "blastp",
            application: "blastp",
            service: "plain",
            algorithm: Vec::new(),
            database: None,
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
    assert!(lines[1].contains("COStreamBuffer::Flush: failed"));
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
    assert_eq!(
        String::from_utf8(diag).unwrap(),
        "Error: (802.5) [blastp] CObjectOStream: error at byte 975: stack is empty: write fault\n"
    );
    let msgs = handle.take_messages();
    assert_eq!(msgs.len(), 1);
    assert_eq!(msgs[0].0, crate::report::diag_log::ERROR);
    assert!(String::from_utf8_lossy(&msgs[0].1)
        .contains("error at byte 975: stack is empty: write fault"));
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
    assert_eq!(
        String::from_utf8(diag).unwrap(),
        "Error: (802.5) [tblastn] CObjectOStream: error at byte 12128: stack is empty: write fault\n"
    );
}

#[test]
fn strategy_stream_byte_block_fault_posts_line_and_live_stack_trace() {
    // When `FlushBuffer` with `false` fails inside a constructed `CObjectOStream::ByteBlock`
    // (`ncbi2na`), `~ByteBlock()` unwinds into `Unended` while `CObjectOStreamAsn` is still alive,
    // posting `line N: <stack>: write fault` instead of `byte P: stack is empty: write fault`.
    let mut stream = StrategyStream::new(Box::new(FailAt(0)), "blastn");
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
        },
        BufferPiece::new(951, 0),
        BufferPiece::new(1, 0),
    ];
    let mut out_diag = Vec::new();
    let err = stream
        .write_object(&doc, &pieces, &[], &mut out_diag, None)
        .unwrap_err();
    assert!(is_strategy_write_fault(&err));
    assert_eq!(
        String::from_utf8(out_diag).unwrap(),
        format!(
            "Error: (802.5) [blastn] CObjectOStream: error at line {expected_line}: {trace}: write fault\n"
        )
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
    let mut stream = StrategyStream::new(Box::new(SharedBuf(merged.clone())), "blastp");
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
        stream != NcbiStdio::File,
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

/// The insertions of a writer through LOSAT's hold before the stream (`Insertions`): the bytes
/// written in any number of writes up to `end_insertion` (or `insertion`, `put`, a flush) reach
/// the stream as one insertion, so the device's writes are those of the writer's insertions
/// alone, as if each were inserted into the stream itself.
#[test]
fn lossats_hold_before_the_stream_inserts_the_writers_insertions() {
    let report: Vec<u8> = (0..40_000u32)
        .map(|i| {
            if i % 61 == 60 {
                b'\n'
            } else {
                b'a' + (i % 26) as u8
            }
        })
        .collect();
    // The writer's insertions: short ones, and some of more than a buffer.
    let mut ends = Vec::new();
    let mut at = 0;
    for size in [1usize, 61, 7, 9_000, 300, 4_096, 2, 8_191, 13]
        .iter()
        .cycle()
    {
        at = (at + size).min(report.len());
        ends.push(at);
        if at == report.len() {
            break;
        }
    }
    // NCBI flushes after the insertion that ends past 30,000 bytes first.
    let flush_after = ends.iter().position(|&end| end >= 30_000).unwrap();
    let splits: [&[usize]; 4] = [
        &[usize::MAX],
        &[1],
        &[7, 100, 3_000],
        &[8_191, 8_192, 8_193],
    ];
    for stream in [STANDARD_OUTPUT, NcbiStdio::File] {
        let (mut direct, kinds) = report_over_kinds(stream);
        let mut start = 0;
        for (index, &end) in ends.iter().enumerate() {
            direct.insertion(&report[start..end]).unwrap();
            if index == flush_after {
                direct.ncbi_flush().unwrap();
            }
            start = end;
        }
        drop(direct);
        let expected = lock(&kinds.0).clone();
        assert!(expected.len() > 2, "{stream:?}: {expected:?}");
        for split in splits {
            let (mut report_stream, kinds) = report_over_kinds(stream);
            {
                let mut hold = Insertions::new(&mut report_stream);
                let mut start = 0;
                for (part_index, &end) in ends.iter().enumerate() {
                    let mut at = start;
                    for &size in split.iter().cycle() {
                        if at == end {
                            break;
                        }
                        let next = end.min(at.saturating_add(size));
                        std::io::Write::write_all(&mut hold, &report[at..next]).unwrap();
                        at = next;
                    }
                    if part_index == flush_after {
                        hold.ncbi_flush().unwrap();
                    } else {
                        hold.end_insertion().unwrap();
                    }
                    start = end;
                }
            }
            drop(report_stream);
            assert_eq!(*lock(&kinds.0), expected, "{stream:?}: {split:?}");
        }
    }
}

/// A side file's document (`write_side_file`) is written as the `-out` file's stream writes the
/// same insertions, its object stream's pieces, and `Close`: a piece that the file buffer cannot
/// keep (with what it holds, 8,191 bytes or more) is written with what the buffer holds in one
/// gathered write (NCBI 2.17.0 `blastn -outfmt 13`'s first
/// side file of the T8e review probe: a `writev` of 8,192 bytes, then a `write` of 7,315).
#[test]
fn a_side_files_pieces_are_written_as_the_out_files_stream_writes_them() {
    let document: Vec<u8> = (0..15_507u32).map(|i| b'a' + (i % 26) as u8).collect();
    let cases: [&[usize]; 4] = [
        &[4_096, 4_096, 4_096, 3_219],
        &[10, 700, 4_000, 4_096, 6_701],
        &[15_507],
        &[],
    ];
    for sizes in cases {
        let pieces: Vec<BufferPiece> = sizes.iter().map(|&n| BufferPiece::new(n, 0)).collect();
        let side = Kinds::default();
        let mut landed = 0;
        write_file_pieces(&mut side.clone(), &mut landed, &document, &pieces).unwrap();
        assert_eq!(landed, document.len() as u64, "{sizes:?}");
        let (mut report, kinds) = report_over_kinds(NcbiStdio::File);
        let mut at = 0;
        for &n in sizes {
            std::io::Write::write_all(&mut report, &document[at..at + n]).unwrap();
            at += n;
        }
        std::io::Write::write_all(&mut report, &document[at..]).unwrap();
        drop(report);
        assert_eq!(*lock(&side.0), *lock(&kinds.0), "{sizes:?}");
    }
}

/// Records each write call with its `writev` flag and exact payload bytes.
#[derive(Clone, Default)]
struct Calls2(std::sync::Arc<std::sync::Mutex<Vec<(bool, Vec<u8>)>>>);

impl std::io::Write for Calls2 {
    fn write(&mut self, data: &[u8]) -> std::io::Result<usize> {
        lock(&self.0).push((false, data.to_vec()));
        Ok(data.len())
    }

    fn write_vectored(&mut self, slices: &[std::io::IoSlice<'_>]) -> std::io::Result<usize> {
        let bytes: Vec<u8> = slices.iter().flat_map(|buf| buf.iter().copied()).collect();
        let n = bytes.len();
        lock(&self.0).push((true, bytes));
        Ok(n)
    }

    fn flush(&mut self) -> std::result::Result<(), std::io::Error> {
        let _ = self;
        Ok(())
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

/// One operation of a formatter on NCBI's stream: an insertion of `report[start..end]` (empty
/// ones too), a `put` of the byte at `start`, or a flush.
#[derive(Clone, Copy, Debug)]
enum StreamOp {
    Insertion(usize, usize),
    Put(usize),
    Flush,
}

/// The device's writes of `ops` on `report` made on a report stream of `stream`: each operation
/// inserted directly, or (`cut`) formatted into a `CutBuffer` and written with its cuts.
fn writes_of(
    stream: NcbiStdio,
    report: &[u8],
    ops: &[StreamOp],
    cut: bool,
) -> Vec<(bool, Vec<u8>)> {
    let calls = Calls2::default();
    let mut out = ReportStream::new(
        Box::new(calls.clone()),
        Some(NcbiBuffer::new(stream)),
        stream != NcbiStdio::File,
        "blastn",
        Site::Report,
    );
    let mut buffer = CutBuffer::default();
    {
        let writer: &mut dyn ReportWrite = if cut { &mut buffer } else { &mut out };
        for &op in ops {
            match op {
                StreamOp::Insertion(start, end) => writer.insertion(&report[start..end]),
                StreamOp::Put(at) => writer.put(report[at]),
                StreamOp::Flush => writer.ncbi_flush(),
            }
            .unwrap();
        }
    }
    if cut {
        buffer.write_to(&mut out).unwrap();
    }
    drop(out);
    let writes = lock(&calls.0).clone();
    writes
}

/// A part formatted into a `CutBuffer` is written as its insertions, puts and flushes made on
/// the stream one by one: the same write calls, of the same bytes, on every stream (the `-out`
/// file, standard output on a pipe, a terminal, a device of a few bytes), with runs of
/// insertions that NCBI's buffer takes whole (`Core::insert_cut_run`'s room) and runs that
/// cross its end, empty insertions at a full file buffer, and puts that fill it.
#[test]
fn a_cut_buffers_runs_are_written_as_their_insertions_one_by_one() {
    let report: Vec<u8> = (0..120_000u32)
        .map(|i| {
            if i % 61 == 60 {
                b'\n'
            } else {
                b'a' + (i % 26) as u8
            }
        })
        .collect();
    let sizes = [
        1usize, 2, 7, 13, 60, 61, 300, 4_095, 4_096, 4_097, 8_189, 8_190, 8_191, 8_192, 9_000,
    ];
    let mut cases: Vec<Vec<StreamOp>> = Vec::new();
    // The file buffer filled to 8,190 and 8,191 bytes by a put, then an empty insertion
    // (`insert_empty`), a put at the full buffer, and insertions after it.
    for fill in [8_189usize, 8_190, 8_191] {
        cases.push(vec![
            StreamOp::Insertion(0, fill),
            StreamOp::Put(fill),
            StreamOp::Insertion(fill + 1, fill + 1),
            StreamOp::Put(fill + 1),
            StreamOp::Insertion(fill + 2, fill + 2),
            StreamOp::Insertion(fill + 2, fill + 9),
        ]);
    }
    // Pseudo-random operations: mostly short insertions and puts (runs that the buffer takes
    // whole), some long ones, empty ones, and flushes.
    for seed in 1..=12u64 {
        let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let mut ops = Vec::new();
        let mut at = 0;
        while at < report.len() {
            let pick = next() % 100;
            let op = if pick < 45 {
                StreamOp::Insertion(at, (at + (next() % 12) as usize).min(report.len()))
            } else if pick < 75 {
                StreamOp::Put(at)
            } else if pick < 85 {
                StreamOp::Insertion(at, at)
            } else if pick < 98 {
                let size = sizes[(next() % sizes.len() as u64) as usize];
                StreamOp::Insertion(at, (at + size).min(report.len()))
            } else {
                StreamOp::Flush
            };
            at = match op {
                StreamOp::Insertion(_, end) => end,
                StreamOp::Put(at) => at + 1,
                StreamOp::Flush => at,
            };
            ops.push(op);
        }
        cases.push(ops);
    }
    let streams = [
        NcbiStdio::File,
        STANDARD_OUTPUT,
        NcbiStdio::Cout {
            block: 4096,
            lines: true,
        },
        NcbiStdio::Cout {
            block: 100,
            lines: false,
        },
        NcbiStdio::Cout {
            block: 100,
            lines: true,
        },
    ];
    for stream in streams {
        for (case, ops) in cases.iter().enumerate() {
            let direct = writes_of(stream, &report, ops, false);
            assert!(!direct.is_empty(), "{stream:?}: case {case}");
            let cut = writes_of(stream, &report, ops, true);
            assert!(direct == cut, "{stream:?}: case {case}");
        }
    }
}

/// The ends of `Cuts` (a stream of their distances, `push_end`) read back as pushed: distances
/// of one byte (up to 63) and of more (64 and up, to the largest), `put`s, and regions and
/// flushes between them, also at one offset with ends.
#[test]
fn cuts_read_back_as_pushed() {
    let big = usize::MAX >> 2;
    let mut pushed = Vec::new();
    let mut at = 0;
    let distances = [
        0usize, 1, 2, 63, 64, 65, 127, 128, 129, 8_191, 8_192, 8_193, 1_048_576, 0,
    ];
    for (k, distance) in distances.into_iter().chain([big, 3]).enumerate() {
        at += distance;
        pushed.push((at, if k % 3 == 1 { Cut::Put } else { Cut::Insertion }));
        if k % 4 == 2 {
            pushed.push((at, Cut::Flush));
        }
        if k % 5 == 3 {
            pushed.push((at + 1, Cut::Site(Site::Alignments)));
            at += 1;
        }
    }
    let mut cuts = Cuts::default();
    for &(at, cut) in &pushed {
        cuts.push(at, cut);
    }
    assert_eq!(cuts.cuts(), pushed);
    assert_eq!(cuts.last_at(), at);
    // A byte a distance up to 63, two up to 8,191, three up to 2^20 - 1, then 7 bits a byte.
    #[cfg(target_pointer_width = "64")]
    assert_eq!(cuts.ends.len(), 4 + 2 * 6 + 3 * 2 + 4 + 1 + 9 + 1);
    cuts.clear();
    assert_eq!((cuts.cuts(), cuts.last_at()), (Vec::new(), 0));
}

/// `CutRun::take_ends_before` takes the ends before a limit, of one byte and of more, as `next`
/// reads them, and leaves the run at the first end it does not take.
#[test]
fn cut_run_takes_the_ends_before_a_limit() {
    let mut cuts = Cuts::default();
    let mut ends = Vec::new();
    let mut at = 0;
    // Runs of 0 to 17 one-byte ends (a step takes up to eight before a longer end), each followed
    // by a longer end (of two bytes or three), then a run of nine; `put`s among them.
    let mut distances = vec![3usize, 0, 63, 64, 1, 8_192, 2, 2];
    for ones in 0..18 {
        distances.extend((0..ones).map(|i| (i * 29 + ones) % 64));
        let longer = if ones % 3 == 0 { 8_192 } else { 64 + ones * 36 };
        distances.push(longer + ones);
    }
    distances.extend(1..=9);
    for (i, distance) in distances.into_iter().enumerate() {
        at += distance;
        cuts.push(at, if i % 3 == 1 { Cut::Put } else { Cut::Insertion });
        ends.push(at);
    }
    for limit in 0..=at + 1 {
        let mut run = CutRun {
            ends: &cuts.ends,
            at: 0,
        };
        let before = ends.iter().filter(|&&end| end < limit).count();
        let taken = run.take_ends_before(limit);
        assert_eq!(taken, before.checked_sub(1).map(|last| ends[last]));
        assert_eq!(run.map(|(end, _)| end).collect::<Vec<_>>(), ends[before..]);
    }
}

/// `Cuts::extend` keeps the regions and flushes of the cuts it appends, at their new indexes,
/// and the distance of their first end from the last cut before: the cuts are those pushed one
/// by one.
#[test]
fn extended_cuts_are_the_cuts_pushed_one_by_one() {
    let first = [
        (0, Cut::Insertion),
        (3, Cut::Site(Site::Report)),
        (5, Cut::Put),
        (5, Cut::Flush),
    ];
    let second = [
        (7, Cut::Flush),
        (9, Cut::Insertion),
        (9, Cut::Site(Site::Report)),
        (12, Cut::Put),
        (12, Cut::Flush),
    ];
    // Appended cuts that start with ends (their first distance is from the last cut before),
    // far and near.
    let third = [
        (200, Cut::Insertion),
        (201, Cut::Put),
        (201, Cut::Site(Site::Alignments)),
        (230, Cut::Insertion),
    ];
    let fourth = [(230, Cut::Insertion), (231, Cut::Put)];
    let pushed = |cuts: &[(usize, Cut)]| {
        let mut out = Cuts::default();
        for &(at, cut) in cuts {
            out.push(at, cut);
        }
        out
    };
    let mut whole = first.to_vec();
    whole.extend(second);
    let mut extended = pushed(&first);
    extended.extend(pushed(&second));
    assert_eq!(extended, pushed(&whole));
    let mut longer = extended.clone();
    let mut longer_whole = whole.clone();
    for part in [&third[..], &fourth] {
        longer.extend(pushed(part));
        longer_whole.extend_from_slice(part);
        assert_eq!(longer, pushed(&longer_whole));
        assert_eq!(longer.cuts(), longer_whole);
    }
    longer.extend(Cuts::default());
    assert_eq!(pushed(&longer_whole), longer);
    let mut from_empty = Cuts::default();
    from_empty.extend(pushed(&second));
    assert_eq!(from_empty, pushed(&second));
    // The runs that a cursor writes end at the same cuts.
    let report = [b'x'; 12];
    let (calls_a, calls_b) = (Calls2::default(), Calls2::default());
    for (cuts, calls) in [(&extended, &calls_a), (&pushed(&whole), &calls_b)] {
        let mut out = ReportStream::new(
            Box::new(calls.clone()),
            Some(NcbiBuffer::new(NcbiStdio::File)),
            false,
            "blastn",
            Site::Report,
        );
        cuts.cursor()
            .write(&mut out, &report, 0, report.len())
            .unwrap();
        drop(out);
    }
    assert!(!lock(&calls_a.0).is_empty());
    assert!(*lock(&calls_a.0) == *lock(&calls_b.0));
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

/// The command line's process writes a side file's document in NCBI's pieces
/// (`write_side_document`) with the search's stream (`ReportStream::of_cli`) and without it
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
    write_file_pieces(&mut expected.clone(), &mut 0, &document, &pieces()).unwrap();
    assert!(lock(&expected.0).len() > 1);
    for program in [Some("BLASTN"), None] {
        let side = Kinds::default();
        write_side_document(&mut side.clone(), &document, pieces, true, program).unwrap();
        assert_eq!(*lock(&side.0), *lock(&expected.0), "{program:?}");
    }
    let side = Kinds::default();
    write_side_document(&mut side.clone(), &document, pieces, false, None).unwrap();
    assert_eq!(*lock(&side.0), [(false, document.len())]);
}

/// `Core::insert_cut_run` (with `CutRun::take_ends_before` room skipping) makes the exact same
/// device writes as calling `insertion` / `put` one by one on `ReportStream`, across every
/// `NcbiStdio` mode, multi-byte deltas, boundary crossings, `Cut::Put`, and mid-run device
/// failure.
#[test]
fn insert_cut_run_and_room_skip_match_serial_writes_across_stdio_modes() {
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
    ];
    // Mix of tiny tabular-like fields, newlines, multi-byte delta boundaries (63, 64, 127, 128,
    // 16_384), and lengths that hit File (8191) and Cout (4096 / 1024 / 16) boundaries cleanly.
    let mut chunks: Vec<Vec<u8>> = Vec::new();
    for (idx, &len) in [
        3usize, 1, 7, 1, 12, 1, 63, 64, 127, 128, 0, 4095, 1, 1, 4096, 8190, 1, 1, 8191, 8192,
        16_384, 5,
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
    // Many short writes (~250 writes of 1..15 B) so the room-skip loop spans multiple blocks.
    for i in 0..250usize {
        let len = (i % 15) + 1;
        let mut v = vec![b'0' + (i % 10) as u8; len];
        if i % 11 == 0 {
            v[len / 2] = b'\n';
        }
        chunks.push(v);
    }
    let scripts: [&[Option<usize>]; 2] = [&[], &[Some(usize::MAX), None]];
    for stream in modes {
        for script in scripts {
            // 1. Reference: serial insertion directly to ReportStream.
            let (dev_ref, calls_ref) = Recorder::new(script);
            let mut r_ref = report_over(dev_ref, stream);
            let res_ref_ok = chunks.iter().try_for_each(|c| r_ref.insertion(c)).is_ok();
            drop(r_ref);

            // 2. CutBuffer -> write_to (insert_cut_run with take_ends_before room skip).
            let (dev_cr, calls_cr) = Recorder::new(script);
            let mut r_cr = report_over(dev_cr, stream);
            let mut buf_cr = CutBuffer::default();
            for c in &chunks {
                buf_cr.insertion(c);
            }
            let res_cr_ok = buf_cr.write_to(&mut r_cr).is_ok();
            drop(r_cr);

            assert_eq!(
                res_cr_ok, res_ref_ok,
                "{stream:?} script={script:?} cut_run ok"
            );
            assert_eq!(
                *lock(&calls_cr),
                *lock(&calls_ref),
                "{stream:?} script={script:?} cut_run calls"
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

/// `NcbiOstream::try_with_inserter` and `StreamInserter::insert_built` match individual
/// `ReportWrite::insertion` calls across `File`, `Cout`, and terminal modes, including exact
/// boundary crossings and empty insertions.
#[test]
fn ncbi_ostream_inserter_and_insert_built_match_serial_writes() {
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
    ];
    let chunks: Vec<Vec<u8>> = [
        10usize, 0, 120, 4000, 96, 1, 0, 4094, 1, 0, 8190, 1, 0, 50, 200,
    ]
    .iter()
    .enumerate()
    .map(|(i, &n)| {
        let mut v = vec![b'A' + (i % 26) as u8; n];
        if i % 3 == 0 && !v.is_empty() {
            *v.last_mut().unwrap() = b'\n';
        }
        v
    })
    .collect();
    for stream in modes {
        let (dev_ref, calls_ref) = Recorder::new(&[]);
        let mut ref_stream = report_over(dev_ref, stream);
        for c in &chunks {
            ref_stream.insertion(c).unwrap();
        }
        drop(ref_stream);

        let (dev_opt, calls_opt) = Recorder::new(&[]);
        let mut os = NcbiOstream::report(report_over(dev_opt, stream));
        let mut scratch = Vec::new();
        let write_built = |ins: &mut StreamInserter<'_>, scratch: &mut Vec<u8>, c: &[u8]| {
            ins.insert_built(Some(c.len() + 4), scratch, |out| {
                out.extend_from_slice(c);
                Ok(())
            })
        };
        with_stream_inserter(&mut os, &mut |ins| {
            for (i, c) in chunks.iter().enumerate() {
                if i % 2 == 0 {
                    write_built(ins, &mut scratch, c)?;
                } else {
                    ins.insert(c)?;
                }
            }
            Ok(())
        })
        .unwrap();
        drop(os);
        assert_eq!(*lock(&calls_opt), *lock(&calls_ref), "{stream:?}");

        let (dev_cb, calls_cb) = Recorder::new(&[]);
        let mut r_cb = report_over(dev_cb, stream);
        let mut cb = CutBuffer::default();
        with_stream_inserter(&mut cb, &mut |ins| {
            for c in &chunks {
                write_built(ins, &mut scratch, c)?;
            }
            Ok(())
        })
        .unwrap();
        cb.write_to(&mut r_cb).unwrap();
        drop(r_cb);
        assert_eq!(*lock(&calls_cb), *lock(&calls_ref), "{stream:?} cutbuffer");
    }
}

/// `StreamInserter::insert_built` at the edge of the room: a block of `n` bytes (its bound
/// exactly `n`, or none) after a fill that makes it end before, exactly at and past the room
/// (8,191 bytes in a file, the block of 4,096 on standard output) makes the same device writes
/// as one `ReportWrite::insertion` of it.
#[test]
fn insert_built_at_the_room_edge_matches_one_insertion() {
    for stream in [
        NcbiStdio::File,
        NcbiStdio::Cout {
            block: 4096,
            lines: false,
        },
    ] {
        for n in [0usize, 1, 100] {
            let block = vec![b'b'; n];
            for bound in [Some(n), None] {
                let fills = (8188 - n..=8193 - n).chain(4093 - n..=4099 - n);
                for fill in fills.chain([0, 1]) {
                    let (dev_ref, calls_ref) = Recorder::new(&[]);
                    let mut ref_stream = report_over(dev_ref, stream);
                    ref_stream.insertion(&vec![b'f'; fill]).unwrap();
                    ref_stream.insertion(&block).unwrap();
                    ref_stream.insertion(b"t").unwrap();
                    drop(ref_stream);

                    let (dev_opt, calls_opt) = Recorder::new(&[]);
                    let mut os = NcbiOstream::report(report_over(dev_opt, stream));
                    os.insertion(&vec![b'f'; fill]).unwrap();
                    let mut scratch = Vec::new();
                    with_stream_inserter(&mut os, &mut |ins| {
                        ins.insert_built(bound, &mut scratch, |out| {
                            out.extend_from_slice(&block);
                            Ok(())
                        })
                    })
                    .unwrap();
                    os.insertion(b"t").unwrap();
                    drop(os);
                    assert_eq!(
                        *lock(&calls_opt),
                        *lock(&calls_ref),
                        "{stream:?} n {n} bound {bound:?} fill {fill}"
                    );
                }
            }
        }
    }
}
