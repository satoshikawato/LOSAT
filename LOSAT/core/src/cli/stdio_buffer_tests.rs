//! The tables of `tests/fixtures/stdio_buffer/` replayed through `NcbiBuffer`: each row is a
//! list of operations on a stream and the number of bytes that had reached the file or device
//! after each of them (`strace` of the program that made them; the header of each table says
//! which program, binary and host).

use super::{
    blksize_of, block_for, stdio_buffer_size, stdout_blksize, NcbiBuffer, NcbiStdio, Runtime,
    Written, MAC_BUFSIZ, NCBI_BUFSIZ,
};

/// The operations of a row: `W<n>[:<k>...]` an insertion of `n` bytes (newlines at the offsets
/// `k`), `C` the insertion of a character, `L` of a newline character, `F` a flush, `E` a write
/// to `cerr` (which flushes `cout`, to which it is tied; the `-out` file's stream is not), `N`
/// `endl`.
fn replay(stream: NcbiStdio, ops: &str) -> Vec<u64> {
    let mut buffer = NcbiBuffer::new(stream);
    let mut pending: Vec<u8> = Vec::new();
    let mut written = 0u64;
    let mut after = Vec::new();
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
                pending.extend_from_slice(&bytes);
                buffer.sputn(n, &pending);
            }
            c @ (b'C' | b'L') => {
                pending.push(if c == b'C' { b'x' } else { b'\n' });
                buffer.sputc(&pending);
            }
            b'N' => {
                pending.push(b'\n');
                buffer.sputc(&pending);
                buffer.flush();
            }
            b'F' => buffer.flush(),
            b'E' => {
                if matches!(stream, NcbiStdio::Cout { .. }) {
                    buffer.flush();
                }
            }
            _ => panic!("operation {op}"),
        }
        let kept = buffer.held();
        assert!(
            kept <= pending.len(),
            "{ops}: held {kept} of {}",
            pending.len()
        );
        let out = pending.len() - kept;
        written += out as u64;
        pending.drain(..out);
        after.push(written);
    }
    after
}

fn check(table: &str, stream: NcbiStdio) -> usize {
    let mut rows = 0;
    for line in table.lines().filter(|line| !line.starts_with('#')) {
        let mut fields = line.split('\t');
        let ops = fields.next().unwrap();
        let observed: Vec<u64> = fields
            .next()
            .unwrap()
            .split(',')
            .map(|n| n.parse().unwrap())
            .collect();
        assert_eq!(replay(stream, ops), observed, "{stream:?}: {ops}");
        rows += 1;
    }
    rows
}

#[test]
fn a_pipe_or_file_as_standard_output_writes_in_blocks_of_4096() {
    // `cout` (C's `stdout`) on a pipe and on a file, `st_blksize` 4096.
    let rows = check(
        include_str!("../../../tests/fixtures/stdio_buffer/cout_pipe.tsv"),
        NcbiStdio::Cout {
            block: 4096,
            lines: false,
        },
    );
    assert!(rows > 1000);
}

#[test]
fn a_file_as_standard_output_writes_in_blocks_of_4096() {
    let rows = check(
        include_str!("../../../tests/fixtures/stdio_buffer/cout_file.tsv"),
        NcbiStdio::Cout {
            block: 4096,
            lines: false,
        },
    );
    assert!(rows > 1000);
}

#[test]
fn a_terminal_as_standard_output_writes_in_blocks_of_1024_and_at_newlines() {
    // `cout` on a pty, `st_blksize` 1024, line-buffered.
    let rows = check(
        include_str!("../../../tests/fixtures/stdio_buffer/cout_tty.tsv"),
        NcbiStdio::Cout {
            block: 1024,
            lines: true,
        },
    );
    assert!(rows > 1000);
}

#[test]
fn the_out_file_writes_when_it_reaches_8191_bytes() {
    // `std::ofstream` on a file.
    let rows = check(
        include_str!("../../../tests/fixtures/stdio_buffer/ofstream_file.tsv"),
        NcbiStdio::File,
    );
    assert!(rows > 1000);
}

#[test]
fn a_new_buffer_has_written_nothing_and_a_flush_empties_it() {
    for stream in [
        NcbiStdio::File,
        NcbiStdio::Cout {
            block: 4096,
            lines: false,
        },
    ] {
        let mut buffer = NcbiBuffer::new(stream);
        assert_eq!((buffer.held(), buffer.stream()), (0, stream));
        buffer.sputn(10, &[b'a'; 10]);
        assert_eq!(buffer.held(), 10);
        buffer.flush();
        assert_eq!(buffer.held(), 0);
    }
}

#[test]
fn a_char_on_standard_output_is_held_in_a_buffer_that_it_makes() {
    // A first `put` makes the buffer and holds the char; a buffer of 4096 holds 4096 chars and
    // writes them with the next one.
    let mut buffer = NcbiBuffer::new(NcbiStdio::Cout {
        block: 4096,
        lines: false,
    });
    let mut stream = Vec::new();
    for count in 1..=4096usize {
        stream.push(b'x');
        buffer.sputc(&stream);
        assert_eq!(buffer.held(), count);
    }
    stream.push(b'x');
    buffer.sputc(&stream);
    assert_eq!(buffer.held(), 1);
}

#[test]
fn the_size_of_standard_outputs_buffer_is_the_hosts_rule_of_its_block_size() {
    let size = stdio_buffer_size();
    match Runtime::HOST {
        // Linux (and the targets that keep its rules): a terminal's, a pipe's and a file's are
        // what `st_blksize` says (1024, 4096), never above `BUFSIZ`.
        Runtime::Linux => assert!(size > 0 && size <= NCBI_BUFSIZ, "{size}"),
        // macOS: the block size itself (a pipe's is 16,384), `BUFSIZ` (1,024) without one.
        Runtime::Mac => assert_eq!(
            size,
            match stdout_blksize() {
                Some(blksize) if blksize > 0 => blksize as usize,
                _ => MAC_BUFSIZ,
            }
        ),
    }
    assert_eq!(
        NcbiStdio::cout().cout_block().map(|(block, _)| block),
        Some(size)
    );
    assert_eq!(
        NcbiStdio::cout(),
        Runtime::HOST.cout_of(size, NcbiStdio::cout().cout_block().unwrap().1)
    );
}

#[test]
fn ncbis_tabular_row_is_written_to_the_out_file_where_blastn_writes_it() {
    // blastn's row `qseqid \t sseqid \n` with ids of L bytes: four insertions; the write calls
    // of NCBI BLAST+ 2.17.0 (official and conda builds) are the steps of the bytes written
    // after each insertion, and the held rest at the close.
    let table = include_str!("../../../tests/fixtures/stdio_buffer/ncbi_blastn_out.tsv");
    let mut rows = 0;
    for line in table.lines().filter(|line| !line.starts_with('#')) {
        let (len, writes) = line.split_once('\t').unwrap();
        let len: usize = len.parse().unwrap();
        let mut buffer = NcbiBuffer::new(NcbiStdio::File);
        let mut pending = 0usize;
        let mut sizes = Vec::new();
        for n in [len, 1, len, 1] {
            pending += n;
            buffer.sputn(n, &vec![b'x'; pending]);
            let out = pending - buffer.held();
            if out > 0 {
                sizes.push(out);
                pending -= out;
            }
        }
        if pending > 0 {
            sizes.push(pending);
        }
        let sizes: Vec<String> = sizes.iter().map(usize::to_string).collect();
        assert_eq!(sizes.join(","), writes, "L = {len}");
        rows += 1;
    }
    assert_eq!(rows, 12);
}

/// The standard output writes (descriptor 1) of a row of `ncbi_rpsbproc_writes.tsv`.
fn rpsbproc_stdout_writes(case: &str, destination: &str) -> Vec<usize> {
    let table = include_str!("../../../tests/fixtures/stdio_buffer/ncbi_rpsbproc_writes.tsv");
    let row = table
        .lines()
        .filter(|line| !line.starts_with('#'))
        .find(|line| line.starts_with(&format!("{case}\t{destination}\t")))
        .unwrap();
    row.split('\t')
        .nth(3)
        .unwrap()
        .split(' ')
        .filter_map(|write| write.strip_prefix("1:"))
        .map(|size| size.parse().unwrap())
        .collect()
}

#[test]
fn rpsbprocs_report_with_a_cut_line_is_written_to_a_pipe_or_file_where_ncbi_writes_it() {
    // `-logfile /dev/stdout` on a database name of 9,000 bytes (`longdb`): NCBI's stdout writes
    // 1127 bytes (the report so far, written by the `cerr` line that follows), then 4096 (a block
    // of the SESSION line's long string), then the rest (930) at exit; the two diagnostics of the
    // exception go to the other descriptor of the same pipe between them. `oracle` holds the
    // bytes of the pipe: the report with those 296 bytes at offset 1127 + 4096. The insertions
    // are the report's fields and delimiters (a field, a tab, ..., a line end), which the table
    // does not record: this replays the sizes of the writes, not NCBI's insertions.
    let oracle: &[u8] =
        include_bytes!("../../../tests/fixtures/rpsbproc/oracle/linux_cout_longdb.out");
    let report = [&oracle[..1127 + 4096], &oracle[1127 + 4096 + 296..]].concat();
    for destination in ["pipe", "file"] {
        let observed = rpsbproc_stdout_writes("longdb", destination);
        assert_eq!(observed, [1127, 4096, 930], "{destination}");
        let mut buffer = NcbiBuffer::new(NcbiStdio::Cout {
            block: 4096,
            lines: false,
        });
        let mut pending: Vec<u8> = Vec::new();
        let mut writes = Vec::new();
        let insert = |buffer: &mut NcbiBuffer,
                      pending: &mut Vec<u8>,
                      writes: &mut Vec<usize>,
                      bytes: &[u8]| {
            pending.extend_from_slice(bytes);
            buffer.sputn(bytes.len(), pending);
            let out = pending.len() - buffer.held();
            if out > 0 {
                writes.push(out);
                pending.drain(..out);
            }
        };
        // The head, then the `cerr` line's flush.
        insert(&mut buffer, &mut pending, &mut writes, &report[..1127]);
        buffer.flush();
        writes.push(pending.len());
        pending.clear();
        // The rest, one insertion per field (the string of `D`s is one insertion).
        for piece in report[1127..].split_inclusive(|byte| *byte == b'\t' || *byte == b'\n') {
            insert(&mut buffer, &mut pending, &mut writes, piece);
        }
        buffer.flush();
        writes.push(pending.len());
        assert_eq!(writes, observed, "{destination}");
    }
}

#[test]
fn rpsbprocs_terminal_writes_are_the_lines_and_blocks_of_a_line_buffered_stream() {
    // The same run on a pty (block 1024, line-buffered): the table's writes cannot be replayed
    // through the entry points, because NCBI's insertions are not recorded (a line of several
    // fields is written, on a terminal, at its line end or where 1024 bytes are held, and the
    // observed sizes 1024, 18, 9, 71, 5 split the head at the points of its insertions). What
    // is checked here: the writes add up to the pipe's, the head's five writes, and that no
    // write is longer than the block of the pipe.
    let tty = rpsbproc_stdout_writes("longdb", "pty");
    let pipe = rpsbproc_stdout_writes("longdb", "pipe");
    assert_eq!(tty.iter().sum::<usize>(), pipe.iter().sum::<usize>());
    assert_eq!(tty[..5], [1024, 18, 9, 71, 5]);
    assert!(tty.iter().all(|&size| size <= 4096));
}

fn check_blksize_table(table: &str, lines: bool) -> usize {
    let mut rows = 0;
    for line in table.lines().filter(|line| !line.starts_with('#')) {
        let mut fields = line.split('\t');
        let blksize: usize = fields.next().unwrap().parse().unwrap();
        let ops = fields.next().unwrap();
        let observed: Vec<u64> = fields
            .next()
            .unwrap()
            .split(',')
            .map(|n| n.parse().unwrap())
            .collect();
        let stream = NcbiStdio::Cout {
            block: block_for(blksize as u64),
            lines,
        };
        assert_eq!(
            replay(stream, ops),
            observed,
            "{stream:?} (st_blksize {blksize}): {ops}"
        );
        rows += 1;
    }
    rows
}

#[test]
fn a_standard_output_of_any_block_size_writes_as_observed() {
    // st_blksize 2 ... 4,194,304 (`blktrace` changes the kernel's answer): the buffer is the
    // block size capped at `NCBI_BUFSIZ` (8192), and a block below 128 writes whole insertions.
    let pipe = check_blksize_table(
        include_str!("../../../tests/fixtures/stdio_buffer/cout_blksize_pipe.tsv"),
        false,
    );
    let file = check_blksize_table(
        include_str!("../../../tests/fixtures/stdio_buffer/cout_blksize_file.tsv"),
        false,
    );
    let tty = check_blksize_table(
        include_str!("../../../tests/fixtures/stdio_buffer/cout_blksize_tty.tsv"),
        true,
    );
    let sweep_pipe = check_blksize_table(
        include_str!("../../../tests/fixtures/stdio_buffer/cout_blksize_sweep_pipe.tsv"),
        false,
    );
    let sweep_tty = check_blksize_table(
        include_str!("../../../tests/fixtures/stdio_buffer/cout_blksize_sweep_tty.tsv"),
        true,
    );
    assert_eq!((pipe, file, tty), (1928, 1928, 1928));
    assert!(
        sweep_pipe > 4000 && sweep_tty > 4000,
        "{sweep_pipe} {sweep_tty}"
    );
}

/// The bytes written to the destination after each insertion of `ops` (`n`: a string of n
/// bytes, `None`: one char, `Some(0)`: a flush), as the sums of the prefixes of the write
/// calls that NCBI made are checked against.
fn written_after_insertions(stream: NcbiStdio, insertions: &[Option<usize>]) -> Vec<u64> {
    let mut buffer = NcbiBuffer::new(stream);
    let mut pending: Vec<u8> = Vec::new();
    let mut written = 0u64;
    let mut after = Vec::new();
    for insertion in insertions {
        match insertion {
            Some(0) => buffer.flush(),
            Some(n) => {
                pending.extend(std::iter::repeat_n(b'x', *n));
                buffer.sputn(*n, &pending);
            }
            None => {
                pending.push(b'x');
                buffer.sputc(&pending);
            }
        }
        let out = pending.len() - buffer.held();
        written += out as u64;
        pending.drain(..out);
        after.push(written);
    }
    after
}

#[test]
fn ncbis_blastn_and_rpsbproc_write_as_the_buffer_of_each_block_size_does() {
    // Every row of `ncbi_blksize.tsv`: the ends of NCBI's insertions are boundaries of its
    // write calls (the model's bytes written after each insertion are sums of a prefix of the
    // calls), and the calls add up to the whole output. blastn's row is four insertions
    // (`id`, a tab, `id`, a line end; the tab and the line end are strings of one byte);
    // rpsbproc's report, from the 1127 bytes before the first
    // `cerr` line, is fields and delimiters (`put`) as its formatter inserts them.
    let oracle: &[u8] =
        include_bytes!("../../../tests/fixtures/rpsbproc/oracle/linux_cout_longdb.out");
    let report = [&oracle[..1127 + 4096], &oracle[1127 + 4096 + 296..]].concat();
    let table = include_str!("../../../tests/fixtures/stdio_buffer/ncbi_blksize.tsv");
    let mut counts = [0usize; 3];
    for line in table.lines().filter(|line| !line.starts_with('#')) {
        let f: Vec<&str> = line.split('\t').collect();
        let (case, blksize, len, destination, calls) = (f[0], f[1], f[2], f[3], f[4]);
        let blksize: usize = blksize.parse().unwrap();
        let wanted_fd = if case == "blastn_out" {
            None
        } else {
            Some("1")
        };
        let mut prefixes = std::collections::BTreeSet::new();
        let mut sum = 0u64;
        for call in calls.split(' ') {
            let (fd, size) = call.split_once(':').unwrap();
            if wanted_fd.is_none_or(|wanted| wanted == fd) {
                sum += size.parse::<u64>().unwrap();
                prefixes.insert(sum);
            }
        }
        let (insertions, total) = match case {
            "rpsbproc_longdb" => {
                if destination == "pty" {
                    continue;
                }
                let mut insertions = vec![Some(1127), Some(0)];
                for piece in report[1127..].split_inclusive(|b| *b == b'\t' || *b == b'\n') {
                    insertions.push(Some(piece.len() - 1));
                    insertions.push(None);
                    if piece.ends_with(b"\n") {
                        insertions.push(Some(0));
                    }
                }
                (insertions, report.len() as u64)
            }
            _ => {
                let len: usize = len.parse().unwrap();
                (
                    vec![Some(len), Some(1), Some(len), Some(1)],
                    2 * len as u64 + 2,
                )
            }
        };
        let stream = match (case, destination) {
            ("blastn_out", _) => NcbiStdio::File,
            (_, "pty") => NcbiStdio::Cout {
                block: block_for(blksize as u64),
                lines: true,
            },
            _ => NcbiStdio::Cout {
                block: block_for(blksize as u64),
                lines: false,
            },
        };
        // blastn's tab and line end are single chars, and on a terminal the last one has a
        // newline (a `put` of a newline); the row's last insertion is that char.
        let after = if case == "blastn_stdout" && destination == "pty" {
            let mut buffer = NcbiBuffer::new(stream);
            let mut pending: Vec<u8> = Vec::new();
            let mut written = 0u64;
            let mut after = Vec::new();
            let len: usize = len.parse().unwrap();
            for (n, newline) in [(len, false), (1, false), (len, false), (1, true)] {
                let byte = if newline { b'\n' } else { b'\t' };
                pending.extend(std::iter::repeat_n(if n == 1 { byte } else { b'x' }, n));
                buffer.sputn(n, &pending);
                let out = pending.len() - buffer.held();
                written += out as u64;
                pending.drain(..out);
                after.push(written);
            }
            after
        } else {
            written_after_insertions(stream, &insertions)
        };
        assert_eq!(sum, total, "{line}");
        for bytes in after.into_iter().filter(|&bytes| bytes > 0) {
            assert!(
                prefixes.contains(&bytes),
                "{case} {destination} {blksize} {len}: {bytes} of {calls}"
            );
        }
        counts[match case {
            "blastn_stdout" => 0,
            "blastn_out" => 1,
            _ => 2,
        }] += 1;
    }
    assert_eq!(counts, [267, 89, 36]);
}

#[test]
fn the_block_of_a_block_size_is_the_size_below_bufsiz_else_bufsiz() {
    // Observed: 1 ... 8191 are their own block, 8192 and above (to 4,194,304) are 8192; 0 is not
    // observed and gets 8192 (`block_for`).
    for blksize in [1u64, 2, 127, 128, 511, 1024, 4096, 8191] {
        assert_eq!(block_for(blksize), blksize as usize);
    }
    for blksize in [0u64, 8192, 8193, 16384, 4_194_304, u64::MAX] {
        assert_eq!(block_for(blksize), NCBI_BUFSIZ);
    }
}

#[test]
fn macos_gives_a_c_stream_its_block_size_uncapped_and_linux_keeps_its_rule() {
    // macOS (observed: a pipe 16,384, a file 4,096, `/dev/null` 65,536 on arm64 and 131,072 on
    // x64; `BUFSIZ` is 1,024): no cap; no block size, or none reported, gets `BUFSIZ`.
    for blksize in [1u64, 1024, 4096, 8192, 16384, 65536, 131_072] {
        assert_eq!(Runtime::Mac.stdio_block(Some(blksize)), blksize as usize);
    }
    assert_eq!(Runtime::Mac.stdio_block(Some(0)), MAC_BUFSIZ);
    assert_eq!(Runtime::Mac.stdio_block(None), MAC_BUFSIZ);
    // Linux: `block_for`, and `BUFSIZ` where `fstat` fails.
    for blksize in [0u64, 1, 1024, 4096, 8191, 8192, 16384, 65536] {
        assert_eq!(
            Runtime::Linux.stdio_block(Some(blksize)),
            block_for(blksize)
        );
    }
    assert_eq!(Runtime::Linux.stdio_block(None), NCBI_BUFSIZ);
    // The streams: Linux's are the variants of the Linux tables on every block size.
    assert_eq!(
        Runtime::Linux.cout_of(4096, true),
        NcbiStdio::Cout {
            block: 4096,
            lines: true
        }
    );
    assert_eq!(Runtime::Linux.file_of(Some(16384), false), NcbiStdio::File);
    assert_eq!(Runtime::Linux.file_of(None, false), NcbiStdio::File);
    assert_eq!(
        Runtime::Mac.cout_of(16384, false),
        NcbiStdio::MacCout {
            block: 16384,
            lines: false
        }
    );
    assert_eq!(
        Runtime::Mac.file_of(Some(16384), false),
        NcbiStdio::MacFile {
            block: 16384,
            lines: false
        }
    );
    assert_eq!(
        Runtime::Mac.file_of(None, false),
        NcbiStdio::MacFile {
            block: MAC_BUFSIZ,
            lines: false
        }
    );
}

/// The insertions after which the bytes written grew, and how many had been written then, for
/// `count` insertions of a line of `len` bytes into a buffer of `stream`.
fn growths(stream: NcbiStdio, len: usize, count: usize) -> Vec<(usize, u64)> {
    let mut line = vec![b'a'; len - 1];
    line.push(b'\n');
    let mut buffer = NcbiBuffer::new(stream);
    let mut inserted = 0u64;
    let mut written = 0u64;
    let mut grew = Vec::new();
    for insertion in 1..=count {
        buffer.sputn(len, &line);
        inserted += len as u64;
        let now = inserted - buffer.held() as u64;
        if now != written {
            grew.push((insertion, now));
            written = now;
        }
    }
    grew
}

#[test]
fn macos_cout_and_ofstream_write_where_apples_libraries_wrote() {
    // `macos_flushes.tsv`: `std::cout` (Apple's C `stdout`, `MacCout`) and a `std::ofstream`
    // (libc++'s file buffer over a C `FILE`, `MacFile`) on a regular file of 4,096-byte blocks.
    let table = include_str!("../../../tests/fixtures/stdio_buffer/macos_flushes.tsv");
    let mut rows = 0;
    for line in table.lines().filter(|line| !line.starts_with('#')) {
        let f: Vec<&str> = line.split('\t').collect();
        let stream = match f[0] {
            "cout" => Runtime::Mac.cout_of(Runtime::Mac.stdio_block(Some(4096)), false),
            "ofstream" => Runtime::Mac.file_of(Some(4096), false),
            other => panic!("stream {other}"),
        };
        let len: usize = f[1].parse().unwrap();
        let want: Vec<(usize, u64)> = f[2]
            .split(' ')
            .map(|pair| {
                let (insertion, size) = pair.split_once(':').unwrap();
                (insertion.parse().unwrap(), size.parse().unwrap())
            })
            .collect();
        let count = want.last().unwrap().0;
        assert_eq!(growths(stream, len, count), want, "{line}");
        rows += 1;
    }
    assert_eq!(rows, 6);
}

#[test]
fn ncbis_makeprofiledb_keeps_a_blocks_lines_on_a_closed_pipe() {
    // NCBI makeprofiledb 2.17.0's exclusion lines (70 bytes, no flush) on a closed pipe: the
    // official builds keep 58 lines in `cout` and 117 in an `ofstream` of `/dev/stdout` on
    // Linux (a pipe's block is 4,096; the file buffer holds 8,190 bytes), 234 in both on macOS
    // (a pipe's block is 16,384; line RL4, run 48470506653), and write at the next line, where
    // the closed pipe ends the run (`tests/makeprofiledb_closed_pipe.rs`).
    for (stream, kept) in [
        (
            Runtime::Linux.cout_of(Runtime::Linux.stdio_block(Some(4096)), false),
            58,
        ),
        (Runtime::Linux.file_of(Some(4096), false), 117),
        (
            Runtime::Mac.cout_of(Runtime::Mac.stdio_block(Some(16384)), false),
            234,
        ),
        (Runtime::Mac.file_of(Some(16384), false), 234),
    ] {
        assert_eq!(
            growths(stream, 70, kept + 1).first().map(|&(at, _)| at),
            Some(kept + 1),
            "{stream:?}"
        );
    }
}

/// Buffers of every macOS stream in several states: fresh, after insertions of each size, after
/// a flush and insertions again.
fn macos_states() -> Vec<NcbiBuffer> {
    let mut states = Vec::new();
    for block in [MAC_BUFSIZ, 4096, 8192, 16384, 65536] {
        for stream in [
            Runtime::Mac.cout_of(block, false),
            Runtime::Mac.file_of(Some(block as u64), false),
        ] {
            for (first, flush, then) in [
                (0, false, 0),
                (1, false, 0),
                (70, false, 0),
                (4095, false, 0),
                (5000, false, 3),
                (70, true, 0),
                (70, true, 4096),
                (70, true, 12289),
                (70, true, 20000),
            ] {
                let mut buffer = NcbiBuffer::new(stream);
                let mut done = 0;
                while done < first * 3 {
                    buffer.sputn(first, b"x");
                    done += first;
                }
                if flush {
                    buffer.flush();
                }
                let mut done = 0;
                while done < then {
                    let n = 37.min(then - done);
                    buffer.sputn(n, b"x");
                    done += n;
                }
                states.push(buffer);
            }
        }
    }
    states
}

#[test]
fn macos_room_is_the_first_insertion_that_writes() {
    // `room`: an insertion of fewer bytes is held whole; one of `room` bytes writes (the report
    // stream skips the model below it, `report::ostream`).
    for buffer in macos_states() {
        let room = buffer.room();
        assert!(room > 0, "{buffer:?}");
        let mut below = buffer;
        below.sputn(room - 1, b"x");
        assert_eq!(below.held(), buffer.held() + room - 1, "{buffer:?}");
        let mut at = buffer;
        at.sputn(room, b"x");
        assert!(at.held() < buffer.held() + room, "{buffer:?} room {room}");
    }
}

#[test]
fn macos_bytes_held_by_the_stream_are_the_insertions_that_wrote_nothing() {
    // `set_held` with more bytes than the buffer holds takes them as insertions that write nothing
    // (fewer than `room`), however the stream cut them; the file buffer's two buffers then hold
    // what the insertions left.
    for buffer in macos_states() {
        let room = buffer.room();
        for cut in [1, 2, 70, 4095, 4096] {
            if cut >= room {
                continue;
            }
            let mut inserted = buffer;
            let mut left = room - 1;
            while left > 0 {
                let n = cut.min(left);
                inserted.sputn(n, b"x");
                left -= n;
            }
            let mut set = buffer;
            set.set_held(buffer.held() + room - 1);
            assert_eq!(set, inserted, "{buffer:?} cut {cut}");
        }
    }
}

#[test]
fn macos_file_buffer_after_a_flush_writes_a_full_file_block_and_keeps_its_last_put_area() {
    // After a flush (`sync`), libc++'s file buffer passes its put area and the next byte to the
    // `FILE` in 4,096-byte `fwrite`s; a `FILE` of 16,384 bytes is full after four, and the fifth
    // writes the full block and keeps itself (`mac_fwrite`). The write is all but the last 4,096
    // bytes held: fewer than the insertion that made it.
    let mut buffer = NcbiBuffer::new(Runtime::Mac.file_of(Some(16384), false));
    buffer.sputn(70, b"x");
    buffer.flush();
    let mut inserted = 0usize;
    loop {
        let before = buffer.held();
        buffer.sputn(1, b"x");
        inserted += 1;
        if buffer.held() != before + 1 {
            assert_eq!((inserted, before + 1 - buffer.held()), (20480, 16384));
            assert_eq!(buffer.held(), 4096);
            break;
        }
    }
    // Before a flush the first byte went alone, so the `FILE`'s blocks end one byte later, at an
    // insertion: each write is the `FILE`'s block and the bytes held stay fewer than an insertion.
    let mut buffer = NcbiBuffer::new(Runtime::Mac.file_of(Some(16384), false));
    let grew = growths(buffer.stream(), 1, 40000);
    assert_eq!(grew[..2], [(16385, 16384), (32769, 32768)]);
    buffer.sputn(16385, b"x");
    assert_eq!(buffer.held(), 1);
}

/// Buffers of every Linux stream in several states: fresh, and after insertions of each size.
fn linux_states() -> Vec<NcbiBuffer> {
    let mut states = Vec::new();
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
            block: 16,
            lines: false,
        },
    ] {
        for first in [0, 1, 70, 4095, 8190] {
            let mut buffer = NcbiBuffer::new(stream);
            if first > 0 {
                buffer.sputn(first, &vec![b'x'; first]);
            }
            states.push(buffer);
        }
    }
    states
}

#[test]
fn written_is_the_bytes_held_and_the_insertions_first_that_left_the_buffer() {
    // `written`: `None` where the insertion wrote nothing; else the bytes that left, the first of
    // those held and of the insertion. Linux's buffers and macOS's standard output write all that
    // they held and the insertion's first (`n - held` of it, the rule before `written`); macOS's
    // file buffer after a flush may write only the first of the bytes held.
    let mut prefixes = 0;
    for (linux, buffer) in linux_states()
        .into_iter()
        .map(|buffer| (true, buffer))
        .chain(macos_states().into_iter().map(|buffer| (false, buffer)))
    {
        for n in [1, 2, 37, 70, 4095, 4096, 4097, 8191, 16384, 20000] {
            let before = buffer.held();
            let mut after = buffer;
            after.sputn(n, &vec![b'x'; before + n]);
            let held = after.held();
            let Some(written) = after.written(before, n) else {
                assert_eq!(held, before + n, "{buffer:?} {n}");
                continue;
            };
            assert!(held < before + n, "{buffer:?} {n}");
            assert_eq!(
                written.held + written.inserted + held,
                before + n,
                "{buffer:?} {n}"
            );
            if held <= n {
                assert_eq!(
                    written,
                    Written {
                        held: before,
                        inserted: n - held
                    },
                    "{buffer:?} {n}"
                );
            } else {
                assert!(
                    !linux,
                    "{buffer:?} {n}: Linux's buffers hold at most the insertion"
                );
                assert!(after.stream().is_file(), "{buffer:?} {n}");
                assert_eq!(written.inserted, 0, "{buffer:?} {n}");
                prefixes += 1;
            }
        }
    }
    assert!(prefixes > 0);
    // The write that `macos_file_buffer_after_a_flush_...` meets: 20,479 bytes held, a byte
    // inserted, the `FILE`'s block of 16,384 written and 4,096 kept.
    let mut buffer = NcbiBuffer::new(Runtime::Mac.file_of(Some(16384), false));
    buffer.sputn(70, b"x");
    buffer.flush();
    buffer.sputn(20479, b"x");
    assert_eq!(buffer.held(), 20479);
    buffer.sputn(1, b"x");
    assert_eq!(
        buffer.written(20479, 1),
        Some(Written {
            held: 16384,
            inserted: 0
        })
    );
}

#[test]
fn write_ends_are_the_writes_of_the_file_buffer_byte_by_byte() {
    // `write_ends`: macOS's file buffer writes where its count of bytes says (and on a terminal
    // where its `fwrite`s hold newlines), however they were inserted: the ends of its writes for
    // `len` bytes are those of `len` insertions of a byte.
    let text: Vec<u8> = (0..140_000u32)
        .map(|i| if i % 5003 == 70 { b'\n' } else { b'x' })
        .collect();
    for block in [MAC_BUFSIZ, 4096, 16384, 65536] {
        for lines in [false, true] {
            let stream = Runtime::Mac.file_of(Some(block as u64), lines);
            for len in [0, 1, 2, 4096, 4097, 8193, 16384, 16385, 40000, 140_000] {
                let mut buffer = NcbiBuffer::new(stream);
                let mut ends = Vec::new();
                for at in 1..=len {
                    let before = buffer.held();
                    buffer.sputn(1, &text[..at]);
                    if buffer.written(before, 1).is_some() {
                        ends.push(at - buffer.held());
                    }
                }
                assert_eq!(
                    stream.write_ends(&text[..len]),
                    Some(ends),
                    "{stream:?} {len}"
                );
            }
        }
    }
    assert_eq!(NcbiStdio::File.write_ends(&text), None);
}

/// Insertions of `texts` into a new buffer of `stream`, each given with every byte inserted
/// before it: after each, what the buffer wrote (`written`) and what it holds.
fn rows_of(stream: NcbiStdio, texts: &[&[u8]]) -> Vec<(Option<Written>, usize)> {
    let mut buffer = NcbiBuffer::new(stream);
    let mut inserted = Vec::new();
    texts
        .iter()
        .map(|text| {
            let before = buffer.held();
            inserted.extend_from_slice(text);
            buffer.sputn(text.len(), &inserted);
            (buffer.written(before, text.len()), buffer.held())
        })
        .collect()
}

#[test]
fn macos_terminal_streams_write_through_each_newline_as_bsd_sfvwrite_does() {
    // Rows derived by hand from FreeBSD's `__sfvwrite` (lib/libc/stdio/fvwrite.c, carried by
    // Apple's Libc): a line-buffered `FILE` (a terminal's: `__smakebuf` sets `__SLBF` where
    // `isatty`) writes the bytes held and those through each newline of an `fwrite`, and treats
    // the bytes after its last newline as a fully buffered `FILE` treats them from empty.
    let x = |n: usize| vec![b'x'; n];
    let written = |held, inserted| Some(Written { held, inserted });
    // Apple's `stdout` on a terminal of 1,024-byte blocks (`MacCout`): one `fwrite` an insertion.
    let cout = Runtime::Mac.cout_of(1024, true);
    // 1,014 bytes held, then "xx\n" and 20 bytes: the held bytes and "xx\n" are written, the
    // 20 held (glibc's rule, `Cout`, writes the block and holds 13).
    let tail = [&b"xx\n"[..], &x(20)].concat();
    assert_eq!(
        rows_of(cout, &[&x(1014), &tail]),
        [(None, 1014), (written(1014, 3), 20)]
    );
    assert_eq!(
        rows_of(Runtime::Linux.cout_of(1024, true), &[&x(1014), &tail])[1].1,
        13
    );
    // No newline: fill and flush as fully buffered (1,024 written, 26 held).
    assert_eq!(
        rows_of(cout, &[&x(1000), &x(50)]),
        [(None, 1000), (written(1000, 24), 26)]
    );
    // A line longer than the block: written through its newline, the 499 bytes after it held.
    let long = [x(2500), b"\n".to_vec(), x(499)].concat();
    assert_eq!(rows_of(cout, &[&long]), [(written(0, 2501), 499)]);
    // After the newline, 2,100 bytes from empty: 2,048 written directly, 52 held.
    let after = [b"\n".to_vec(), x(2100)].concat();
    assert_eq!(
        rows_of(cout, &[&x(5), &after]),
        [(None, 5), (written(5, 2049), 52)]
    );
    assert_eq!(
        rows_of(cout, &[b"\n", b"abc\n", b"ab"]),
        [(written(0, 1), 0), (written(0, 4), 0), (None, 2)]
    );

    // libc++'s file buffer over a `FILE` on a terminal of 16,384-byte blocks (`MacFile`): an
    // `fwrite` of its first byte alone, then of a full put area (4,095 bytes) and the byte after.
    let file = Runtime::Mac.file_of(Some(16384), true);
    assert_eq!(rows_of(file, &[b"a"]), [(None, 1)]);
    assert_eq!(rows_of(file, &[b"\n"]), [(written(0, 1), 0)]);
    // A newline at the put area's 100th byte: the `fwrite` that overflows the put area writes
    // the `FILE`'s byte and the put area's first 100, a prefix of the bytes held; the `FILE`
    // holds the other 3,996.
    let put = [x(99), b"\n".to_vec(), x(3994)].concat();
    assert_eq!(
        rows_of(file, &[b"a", &put, b"zz"]),
        [(None, 1), (None, 4095), (written(101, 0), 3996)]
    );
    // A newline among the bytes of the insertion that overflows the put area: written through it,
    // its 46 bytes after it held by the `FILE` and the next 103 by the put area. Not a terminal:
    // nothing is written (the `FILE` holds 4,097 bytes of 16,384).
    let over = [x(50), b"\n".to_vec(), x(149)].concat();
    assert_eq!(
        rows_of(file, &[b"a", &x(3999), &over]),
        [(None, 1), (None, 4000), (written(4000, 51), 149)]
    );
    assert_eq!(
        rows_of(
            Runtime::Mac.file_of(Some(16384), false),
            &[b"a", &x(3999), &over]
        )[2],
        (None, 4200)
    );
    // A terminal's `FILE` has at most 4,096 bytes (`__smakebuf`: `TTYBUFSIZE`, whatever the
    // `st_blksize` of 131,072), not a file's block: so 4,096 bytes after the last newline are
    // written whole, and 100 stay held; a `FILE` that is no terminal has its 131,072.
    assert_eq!(
        Runtime::Mac.file_of(Some(131_072), true),
        NcbiStdio::MacFile {
            block: 4096,
            lines: true
        }
    );
    assert_eq!(
        Runtime::Mac.cout_of(Runtime::Mac.stdio_block(Some(131_072)), true),
        NcbiStdio::MacCout {
            block: 4096,
            lines: true
        }
    );
    assert_eq!(
        Runtime::Mac.file_of(Some(131_072), false),
        NcbiStdio::MacFile {
            block: 131_072,
            lines: false
        }
    );
    let cout = Runtime::Mac.cout_of(Runtime::Mac.stdio_block(Some(131_072)), true);
    let row = [b"ab\n".to_vec(), x(4196)].concat();
    assert_eq!(rows_of(cout, &[&row]), [(written(0, 4099), 100)]);
    let block = Runtime::Mac.cout_of(131_072, false);
    assert_eq!(rows_of(block, &[&row]), [(None, 4199)]);
    // A terminal's buffer reads every insertion (`room`), as Linux's terminal `cout` does.
    let mut buffer = NcbiBuffer::new(file);
    for text in [&b"a"[..], &x(70), &x(5000)] {
        assert_eq!(buffer.room(), 0, "{buffer:?}");
        buffer.sputn(text.len(), text);
    }
    assert_eq!(buffer.room(), 0, "{buffer:?}");
}

#[test]
fn a_receivers_file_has_linuxs_buffer_on_every_host_and_a_file_its_hosts() {
    // A library run's or LOSAT Web's file that is no file of the process: Linux's file buffer
    // on every host, as `caller` is standard output's; a file that did not open has no block
    // size and no terminal; a regular file is no terminal.
    assert_eq!(NcbiStdio::receiver(), NcbiStdio::File);
    assert_eq!(NcbiStdio::unopened(), Runtime::HOST.file_of(None, false));
    let dir = crate::utils::test_dir::TempDir::unique("of-file");
    let file = std::fs::File::create(dir.join("out")).unwrap();
    assert_eq!(
        NcbiStdio::of_file(&file),
        Runtime::HOST.file_of(blksize_of(&file), false)
    );
}
