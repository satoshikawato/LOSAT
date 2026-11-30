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
    // The 8191st byte makes NCBI's write, which LOSAT makes before anything else is written
    // (`Core::sync`): all 8,191 bytes at once.
    buffer.write_all(b"x").unwrap();
    assert_eq!(lock(&buffer.0).ncbi_written(), 8191);
    assert!(lock(&buffer.0).sync().is_err());
    assert_eq!(offered.load(std::sync::atomic::Ordering::Relaxed), 8191);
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
    // `out2`'s flush is NCBI's write; LOSAT makes it before anything else is written.
    let left = display
        .leave(&mut ostream)
        .and_then(|()| lock(&stream.0).sync());
    assert!(left.is_err());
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
    lock(&stream.0).flush().unwrap();
    assert!(lock(&stream.0).sync().is_err());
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
    lock(&stream.0).flush().unwrap();
    assert!(lock(&stream.0).sync().is_err());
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
    let post = "Error: [blastn] Failed s_BlastXMLAddIteration Q(0/1\n";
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

/// One Seq-annot written as `seqalign::write_query_to` writes it: whole, `Close`'s flush, and
/// NCBI's pieces where the whole insertion fails.
fn serial_object(
    ostream: &mut NcbiOstream<'_>,
    len: usize,
    pieces: &[usize],
) -> std::io::Result<()> {
    use std::io::Write;
    ostream.site(Site::Serial { whole: true })?;
    match ostream
        .write_all(&vec![b'x'; len])
        .and_then(|()| ostream.ncbi_flush())
    {
        Err(error) if is_undecided_report_write_failure(&error) => {
            ostream.resolve_object(pieces)?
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
    stream.site(Site::Serial { whole: true }).unwrap();
    let error = stream.write_all(&[b'a'; 356]).unwrap_err();
    assert!(is_undecided_report_write_failure(&error));
    stream.write_fault(356).unwrap();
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
    ostream.ncbi_flush().unwrap();
    // The warning of the next query: NCBI's writes before it are made first, and fail.
    let error = lock(&stream.0)
        .post("Warning: [blastn] wN: ...\n")
        .unwrap_err();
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

/// What a run of `steps` on a stream of `stream` (`standard_output`) over a device of `limit`
/// bytes shows: the bytes the device took, the posts, and the run's end; the formatter stops at
/// an error, and after a caught one goes on in the report's region. `immediate`: every write
/// of NCBI's made where NCBI makes it.
fn shown(
    steps: &[Step],
    stream: NcbiStdio,
    standard_output: bool,
    limit: usize,
    immediate: bool,
) -> (Vec<u8>, String, Result<(), (i32, String)>) {
    use std::io::Write;
    let took = std::sync::Arc::new(std::sync::Mutex::new(Vec::new()));
    let mut report = ReportStream::new(
        Box::new(Limited {
            took: took.clone(),
            limit,
        }),
        Some(NcbiBuffer::new(stream)),
        standard_output,
        "blastn",
        Site::Report,
    );
    lock(&report.0).immediate = immediate;
    let posts = posts_of(&report);
    let mut ostream = NcbiOstream::report(stream_of(&mut report));
    let mut result = Ok(());
    let mut skipping = false;
    for step in steps {
        let done = match step {
            Step::Insert(_) if skipping => Ok(()),
            Step::Insert(bytes) => ostream.write_all(bytes),
            Step::Run(..) if skipping => Ok(()),
            Step::Run(bytes, ends) => {
                let mut cuts = Cuts::default();
                for &end in ends {
                    cuts.push(end, Cut::Insertion);
                }
                cuts.cursor().write(&mut ostream, bytes, 0, bytes.len())
            }
            Step::Flush if skipping => Ok(()),
            Step::Flush => ostream.ncbi_flush(),
            Step::Sync => lock(&report.0).sync(),
            Step::Site(site) => {
                skipping = false;
                match ostream.site(*site) {
                    // The region before ended caught; the new one has started.
                    Err(error) if is_caught_report_write_failure(&error) => Ok(()),
                    other => other,
                }
            }
            // A post in a region whose failure was caught belongs to what NCBI no longer
            // makes (the reads of the `Iteration`'s later `Hit`s).
            Step::Post(_) if skipping => Ok(()),
            Step::Post(text) => lock(&report.0).post(text),
        };
        match done {
            Err(error) if is_caught_report_write_failure(&error) => {
                skipping = true;
                ostream.site(Site::Report).unwrap();
            }
            Err(error) => {
                result = Err(error);
                break;
            }
            Ok(()) => {}
        }
    }
    drop(ostream);
    let end = report.finish(result.map_err(Into::into)).map_err(|error| {
        let native = error
            .downcast_ref::<crate::cli::NativeError>()
            .expect("NCBI's end");
        (
            native.exit,
            String::from_utf8(native.message.clone()).unwrap(),
        )
    });
    drop(report);
    let took = lock(&took).clone();
    let posts = String::from_utf8(lock(&posts).clone()).unwrap();
    (took, posts, end)
}

#[derive(Clone, Debug)]
enum Step {
    Insert(Vec<u8>),
    /// Insertions of the bytes up to each end (`Cuts`), in one call.
    Run(Vec<u8>, Vec<usize>),
    Flush,
    Sync,
    Site(Site),
    Post(String),
}

#[test]
fn ncbis_writes_made_later_together_end_a_run_as_where_ncbi_makes_them() {
    // A small deterministic generator (xorshift) of runs of insertions, flushes, regions and
    // posts; every limit of the device from 0 to past the report.
    let mut seed = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = |n: u64| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed % n
    };
    let sites = [
        Site::Report,
        Site::Alignments,
        Site::Tabular,
        Site::XmlIteration,
    ];
    for case in 0..120 {
        let mut steps = Vec::new();
        let mut total = 0usize;
        for _ in 0..(5 + next(40)) {
            let step = match next(12) {
                0..=4 => {
                    let large = next(4) == 0;
                    let n = 1 + next(if large { 9000 } else { 300 }) as usize;
                    let mut bytes = vec![b'x'; n];
                    if next(2) == 0 {
                        bytes[next(n as u64) as usize] = b'\n';
                    }
                    Step::Insert(bytes)
                }
                5 | 6 => {
                    let n = 1 + next(20_000) as usize;
                    let mut ends: Vec<usize> =
                        (0..next(30)).map(|_| next(n as u64) as usize).collect();
                    ends.sort_unstable();
                    Step::Run(vec![b'r'; n], ends)
                }
                7 => Step::Flush,
                8 => Step::Sync,
                9 | 10 => Step::Site(sites[next(4) as usize]),
                _ => Step::Post(format!("Warning: post {case}\n")),
            };
            if let Step::Insert(bytes) | Step::Run(bytes, _) = &step {
                total += bytes.len();
            }
            steps.push(step);
        }
        for (stream, standard_output) in [
            (NcbiStdio::File, false),
            (
                NcbiStdio::Cout {
                    block: 4096,
                    lines: false,
                },
                true,
            ),
        ] {
            let limits = (0..=total + 1).step_by(1 + total / 97);
            for limit in limits.chain([0, 1, 8190, 8191, 8192, 4096]) {
                let deferred = shown(&steps, stream, standard_output, limit, false);
                let reference = shown(&steps, stream, standard_output, limit, true);
                let brief = |shown: &(Vec<u8>, String, Result<(), (i32, String)>)| {
                    (shown.0.len(), shown.1.clone(), shown.2.clone())
                };
                let steps: Vec<String> = steps
                    .iter()
                    .map(|step| match step {
                        Step::Insert(bytes) => format!("I{}", bytes.len()),
                        Step::Run(bytes, ends) => format!("R{}{ends:?}", bytes.len()),
                        other => format!("{other:?}"),
                    })
                    .collect();
                assert!(
                    deferred == reference,
                    "case {case} {stream:?} limit {limit}: {:?} vs reference {:?}: {steps:?}",
                    brief(&deferred),
                    brief(&reference)
                );
            }
        }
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
fn the_request_point_of_a_refused_strategy_file_makes_ncbis_writes_first() {
    // merge 4's edge (fix 3): `-out /dev/full -export_search_strategy /dev/full` outfmt 0. NCBI's
    // prolog flush fails before its first request: `BLAST failed to write output`, exit 6.
    use std::io::Write;
    let mut stream = ReportStream::file(Box::new(FailAt(0)), "blastn", Site::Report);
    let point = RequestPoint(std::sync::Arc::downgrade(&stream.0));
    let mut ostream = NcbiOstream::report(stream_of(&mut stream));
    ostream.write_all(b"BLASTN (LOSAT 0.2.0)\n\n").unwrap();
    ostream.ncbi_flush().unwrap();
    let failed = point.make_writes().unwrap_err();
    assert!(is_report_write_failure(&failed));
    drop(ostream);
    assert_eq!(
        native(stream.finish(Err(failed.into()))),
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
    let point = RequestPoint(std::sync::Arc::downgrade(&stream.0));
    let mut ostream = NcbiOstream::report(stream_of(&mut stream));
    ostream.write_all(b"BLASTN (LOSAT 0.2.0)\n\n").unwrap();
    ostream.ncbi_flush().unwrap();
    ostream.write_all(b"Reference: ...").unwrap();
    assert!(lock(&took).is_empty());
    point.make_writes().unwrap();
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

/// A device that takes at most `take` bytes a write, keeping them and the pieces of each write
/// (where they are and their lengths).
struct Pieces {
    take: usize,
    bytes: Vec<u8>,
    writes: Vec<Vec<(*const u8, usize)>>,
}

impl std::io::Write for Pieces {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.write_vectored(&[std::io::IoSlice::new(buf)])
    }

    fn write_vectored(&mut self, bufs: &[std::io::IoSlice<'_>]) -> std::io::Result<usize> {
        self.writes
            .push(bufs.iter().map(|buf| (buf.as_ptr(), buf.len())).collect());
        let mut taken = 0;
        for buf in bufs {
            let part = buf.len().min(self.take - taken);
            self.bytes.extend_from_slice(&buf[..part]);
            taken += part;
        }
        Ok(taken)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

#[test]
fn the_pieces_of_a_line_are_one_write_from_where_they_are() {
    // rpsbproc's `End processing Query` line (three pieces, the title a long one) goes to the
    // device as one write of the pieces where they are; a write that takes part of them goes on
    // from the first byte it left (line RG-KB 9a-2).
    let title = vec![b'x'; 1 << 16];
    let pieces: [&[u8]; 3] = [b"End processing Query ", &title, b"\n"];
    let at = |piece: &[u8]| (piece.as_ptr(), piece.len());
    let mut device = Pieces {
        take: usize::MAX,
        bytes: Vec::new(),
        writes: Vec::new(),
    };
    let mut landed = 0;
    write_pieces(&mut device, &mut landed, pieces).unwrap();
    assert_eq!(device.writes, [pieces.map(at).to_vec()]);
    assert_eq!(device.bytes, pieces.concat());
    assert_eq!(landed, device.bytes.len() as u64);
    let mut device = Pieces {
        take: 30,
        bytes: Vec::new(),
        writes: Vec::new(),
    };
    let mut landed = 0;
    write_pieces(&mut device, &mut landed, pieces).unwrap();
    assert_eq!(device.bytes, pieces.concat());
    assert_eq!(landed, device.bytes.len() as u64);
    assert_eq!(device.writes[1], [at(&title[9..]), at(pieces[2])]);
}
