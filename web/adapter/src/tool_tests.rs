use super::*;

#[path = "tool_blastdbcmd_tests.rs"]
mod blastdbcmd;

/// The emitted calls, in order, taken.
fn emitted() -> Vec<(u32, Vec<u8>)> {
    crate::emit::EMITTED.with(|emitted| std::mem::take(&mut *emitted.borrow_mut()))
}

/// The bytes of `stream` in `calls`, joined.
fn joined(calls: &[(u32, Vec<u8>)], stream: u32) -> Vec<u8> {
    calls
        .iter()
        .filter(|(known, _)| *known == stream)
        .flat_map(|(_, bytes)| bytes.iter().copied())
        .collect()
}

/// A frame of stream 12: the file's number, the kind, the payload.
fn frames(calls: &[(u32, Vec<u8>)]) -> Vec<(u32, u32, &[u8])> {
    calls
        .iter()
        .filter(|(stream, _)| *stream == STREAM_TOOL_FILES)
        .map(|(_, frame)| {
            assert!(frame.len() >= 8 && frame.len() <= CHUNK, "one frame a call");
            let number = u32::from_le_bytes(frame[..4].try_into().unwrap());
            let kind = u32::from_le_bytes(frame[4..8].try_into().unwrap());
            (number, kind, &frame[8..])
        })
        .collect()
}

/// The files of the frames, in the order of their beginnings: the name and the bytes, each frame
/// of bytes written at its offset and each truncation applied, as a host applies them; every file
/// begins once, then has bytes and truncations, then ends once, the ends last, in order.
fn files(frames: &[(u32, u32, &[u8])]) -> Vec<(Vec<u8>, Vec<u8>)> {
    let mut files: Vec<(Vec<u8>, Vec<u8>, bool)> = Vec::new();
    let number64 = |bytes: &[u8]| u64::from_le_bytes(bytes[..8].try_into().unwrap()) as usize;
    for &(number, kind, payload) in frames {
        let number = number as usize;
        assert!(
            kind == FRAME_BEGIN || !files[number].2,
            "a frame after the end"
        );
        match kind {
            FRAME_BEGIN => {
                assert_eq!(number, files.len(), "numbered in order");
                assert!(files.iter().all(|file| !file.2), "a file after an end");
                files.push((payload.to_vec(), Vec::new(), false));
            }
            FRAME_BYTES => {
                let (offset, bytes) = (number64(payload), &payload[8..]);
                assert!(!bytes.is_empty(), "a frame of no bytes");
                let file = &mut files[number].1;
                if file.len() < offset + bytes.len() {
                    file.resize(offset + bytes.len(), 0);
                }
                file[offset..offset + bytes.len()].copy_from_slice(bytes);
            }
            FRAME_TRUNCATE => {
                assert_eq!(payload.len(), 8);
                files[number].1.resize(number64(payload), 0);
            }
            FRAME_END => {
                assert!(payload.is_empty(), "an end has no payload");
                assert!(files[..number].iter().all(|file| file.2), "ends in order");
                files[number].2 = true;
            }
            other => panic!("kind {other}"),
        }
    }
    assert!(files.iter().all(|(_, _, ended)| *ended), "every file ends");
    files
        .into_iter()
        .map(|(name, bytes, _)| (name, bytes))
        .collect()
}

/// A fixture of LOSAT's windowmasker tests, by its absolute path (the adapter's tests run in
/// web/adapter).
fn fixture(path: &str) -> String {
    format!("{}/../../LOSAT/tests/{path}", env!("CARGO_MANIFEST_DIR"))
}

/// A folder of the test's own, made empty.
fn folder(name: &str) -> std::path::PathBuf {
    let folder = std::env::temp_dir().join(format!("ww3a-adapter-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&folder);
    std::fs::create_dir_all(&folder).unwrap();
    folder
}

/// The library's run of `words` (after the name) on the disk, whose `-out` and `-logfile` are the
/// files of their names in `folder`: the standard output and error, and the bytes of each file of
/// `names` in `folder` after the run.
fn in_folder(
    words: &[&str],
    folder: &std::path::Path,
    names: &[&str],
) -> (Vec<u8>, Vec<u8>, Vec<Vec<u8>>) {
    let paths: Vec<String> = words
        .iter()
        .map(|word| folder.join(word).to_str().unwrap().to_string())
        .collect();
    let mut replaced = Vec::new();
    for (at, &word) in words.iter().enumerate() {
        let named = at > 0 && matches!(words[at - 1], "-out" | "-logfile");
        replaced.push(if named { paths[at].as_str() } else { word });
    }
    let (mut stdout, mut stderr) = (Vec::new(), Vec::new());
    let _ = losat::api::run_windowmasker(&replaced, &mut io::empty(), &mut stdout, &mut stderr);
    let files = names
        .iter()
        .map(|name| std::fs::read(folder.join(name)).unwrap())
        .collect();
    (stdout, stderr, files)
}

/// The library's run of `words` (after the name) on the disk, whose `-out` and `-logfile` are the
/// files `out` and `log` of `folder`: the standard output and error, and the two files.
fn on_disk(words: &[&str], folder: &std::path::Path) -> (Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>) {
    let out = folder.join("out");
    let log = folder.join("log");
    let (out_name, log_name) = (out.to_str().unwrap(), log.to_str().unwrap());
    let mut replaced = Vec::new();
    let mut previous = "";
    for &word in words {
        replaced.push(match previous {
            "-out" => out_name,
            "-logfile" => log_name,
            _ => word,
        });
        previous = word;
    }
    let (mut stdout, mut stderr) = (Vec::new(), Vec::new());
    let _ = losat::api::run_windowmasker(&replaced, &mut io::empty(), &mut stdout, &mut stderr);
    (
        stdout,
        stderr,
        std::fs::read(&out).unwrap(),
        std::fs::read(&log).unwrap(),
    )
}

/// A tool run of `-mk_counts` with `-out FILE` and `-logfile FILE` gives the files on stream 12 as
/// the library writes them on the disk, under the names of the argv (the file of `-logfile`, which
/// the run opens first, is file 0), no standard output, and the exit status 0 on stream 2 last;
/// nothing on the disk.
#[test]
fn a_tool_run_gives_the_command_line_s_files() {
    emitted();
    let fasta = fixture("winmask/fasta/dm2L_3k.fa");
    let words = [
        "windowmasker",
        "-mk_counts",
        "-in",
        &fasta,
        "-unit",
        "5",
        "-sformat",
        "obinary",
        "-out",
        "ww3a-tool.counts",
        "-logfile",
        "ww3a-tool.log",
    ];
    run(&words).unwrap();
    let calls = emitted();
    assert_eq!(
        calls.last().unwrap(),
        &(STREAM_RESPONSE, b"{\"status\":0}".to_vec())
    );
    assert!(joined(&calls, STREAM_PRINTED).is_empty());
    assert!(calls
        .iter()
        .all(|(stream, _)| *stream != crate::emit::STREAM_RUN_FILES));
    let files = files(&frames(&calls));
    let names: Vec<&[u8]> = files.iter().map(|(name, _)| name.as_slice()).collect();
    assert_eq!(names, [b"ww3a-tool.log".as_slice(), b"ww3a-tool.counts"]);
    assert!(
        !std::path::Path::new("ww3a-tool.counts").exists(),
        "no file on the disk"
    );
    let folder = folder("counts");
    let (stdout, stderr, out, log) = on_disk(&words[1..], &folder);
    assert!(stdout.is_empty());
    assert_eq!(joined(&calls, STREAM_DIAGNOSTICS), stderr);
    assert_eq!(files[1].1, out, "the counts");
    assert_eq!(files[0].1, log, "the file of -logfile");
    std::fs::remove_dir_all(&folder).unwrap();
}

/// A file of a tool run goes out as it is written, in frames of at most a chunk (D-WW3-6): the
/// masked FASTA of a sequence of 1.2 Mbp comes in two frames of bytes or more, and the files end
/// when the run ends, in the order of their numbers (the file of `-logfile` first); its bytes are
/// the library's on the disk.
#[test]
fn a_tool_run_streams_its_files_while_it_runs() {
    emitted();
    let folder = folder("stream");
    // A sequence of 1.2 Mbp of the four bases (a linear congruential generator).
    let mut state: u32 = 1;
    let mut fasta = b">big\n".to_vec();
    for line in 0..20_000 {
        for _ in 0..60 {
            state = state
                .wrapping_mul(1_103_515_245)
                .wrapping_add(12_345 + line % 7);
            fasta.push(b"ACGT"[(state >> 16) as usize % 4]);
        }
        fasta.push(b'\n');
    }
    let input = folder.join("big.fa");
    std::fs::write(&input, &fasta).unwrap();
    let counts = fixture("winmask/counts/mg1655_u9.obinary");
    let input = input.to_str().unwrap().to_string();
    let words = [
        "windowmasker",
        "-ustat",
        &counts,
        "-in",
        &input,
        "-outfmt",
        "fasta",
        "-out",
        "ww3a-big.masked",
        "-logfile",
        "ww3a-big.log",
    ];
    run(&words).unwrap();
    let calls = emitted();
    assert_eq!(
        calls.last().unwrap(),
        &(STREAM_RESPONSE, b"{\"status\":0}".to_vec())
    );
    let frames = frames(&calls);
    // The files end when the run ends, in the order of their numbers (the log's file first); the
    // output's last bytes, which it writes as it closes, may come after the log's end.
    let ends: Vec<u32> = frames
        .iter()
        .filter(|frame| frame.1 == FRAME_END)
        .map(|frame| frame.0)
        .collect();
    assert_eq!(ends, [0, 1], "the files end with the run");
    assert_eq!(
        frames.last().map(|frame| (frame.0, frame.1)),
        Some((1, FRAME_END))
    );
    let bytes = frames
        .iter()
        .filter(|&&(number, kind, _)| number == 1 && kind == FRAME_BYTES)
        .count();
    assert!(bytes >= 2, "{bytes} frames of bytes");
    let files = files(&frames);
    assert_eq!(files[1].0, b"ww3a-big.masked");
    let (_, _, out, log) = on_disk(&words[1..], &folder);
    assert!(out.len() > CHUNK);
    assert_eq!(files[1].1, out, "the masked FASTA");
    assert_eq!(files[0].1, log);
    std::fs::remove_dir_all(&folder).unwrap();
}

/// A file's frames go out as the run writes it (review of WW3a, L9): a frame of bytes as soon as
/// one fills, before the file ends, each with its offset; writes that follow each other are
/// joined, a write elsewhere or a truncation sends what waits first, and the end sends the rest.
#[test]
fn a_file_s_frames_go_out_before_it_ends() {
    emitted();
    let files = ToolFiles::default();
    let mut file = files.open(b"x").unwrap();
    let data = vec![7u8; FRAME_PAYLOAD + 10];
    file.write_at(0, &data[..FRAME_PAYLOAD - 5]).unwrap();
    assert_eq!(frames(&emitted()).len(), 1, "the beginning alone");
    file.write_at((FRAME_PAYLOAD - 5) as u64, &data[FRAME_PAYLOAD - 5..])
        .unwrap();
    let calls = emitted();
    let sent = frames(&calls);
    assert_eq!(sent.len(), 1, "one full frame, before the end");
    assert_eq!((sent[0].0, sent[0].1), (0, FRAME_BYTES));
    assert_eq!(&sent[0].2[..8], &0u64.to_le_bytes());
    assert_eq!(sent[0].2.len(), 8 + FRAME_PAYLOAD);
    file.write_at(3, b"abc").unwrap();
    file.set_len(2).unwrap();
    drop(file);
    let calls = emitted();
    let sent = frames(&calls);
    let kinds: Vec<u32> = sent.iter().map(|frame| frame.1).collect();
    assert_eq!(
        kinds,
        [FRAME_BYTES, FRAME_BYTES, FRAME_TRUNCATE, FRAME_END],
        "the rest at its offset, then 3 at 3, the truncation, the end"
    );
    assert_eq!(
        sent[0].2,
        [&(FRAME_PAYLOAD as u64).to_le_bytes()[..], &[7u8; 10]].concat()
    );
    assert_eq!(sent[1].2, [&3u64.to_le_bytes()[..], b"abc"].concat());
    assert_eq!(sent[2].2, 2u64.to_le_bytes());
}

/// A run that opens one file twice (`-out x -logfile x`, `-out ./x -logfile x`) gives one file with
/// the bytes of the command line's, on stream 12 (review of WW3a, M2, D-WW3-9): the log's messages
/// go to the end of the file, the output's opening empties it and writes from its start; the
/// frames come as the run writes (`-convert` logs a message before it opens its output, which
/// truncates it; `-mk_counts` opens its output first), and the output's bytes are written over a
/// message that the log added at the end before them.
#[test]
fn a_file_opened_twice_is_one_file() {
    emitted();
    let counts = fixture("windowmasker/counts/u4.obinary");
    let fasta = fixture("winmask/fasta/dm2L_3k.fa");
    for (case, words, first) in [
        (
            "convert",
            vec![
                "-convert", "-in", &counts, "-sformat", "oascii", "-out", "x", "-logfile", "x",
            ],
            [FRAME_BEGIN, FRAME_BYTES, FRAME_TRUNCATE],
        ),
        (
            "mk_counts",
            vec![
                "-mk_counts",
                "-in",
                &fasta,
                "-unit",
                "5",
                "-sformat",
                "ascii",
                "-out",
                "./x",
                "-logfile",
                "x",
            ],
            [FRAME_BEGIN, FRAME_TRUNCATE, FRAME_BYTES],
        ),
    ] {
        let mut argv = vec!["windowmasker"];
        argv.extend(&words);
        run(&argv).unwrap();
        let calls = emitted();
        let frames = frames(&calls);
        let kinds: Vec<u32> = frames.iter().take(3).map(|frame| frame.1).collect();
        assert_eq!(kinds, first, "{case}");
        // A frame of bytes before the file's end: the output's write over the log's message.
        let mut length = 0;
        let mut before_end = false;
        for &(_, kind, payload) in &frames {
            let at = || u64::from_le_bytes(payload[..8].try_into().unwrap());
            if kind == FRAME_BYTES {
                before_end |= at() < length;
                length = length.max(at() + (payload.len() - 8) as u64);
            } else if kind == FRAME_TRUNCATE {
                length = at();
            }
        }
        assert!(before_end, "{case}: a write before the end");
        let files = files(&frames);
        let folder = folder(case);
        let (stdout, stderr, on_disk) = in_folder(&words, &folder, &["x"]);
        assert_eq!(files.len(), 1, "{case}: one file");
        assert_eq!(files[0].0, b"x");
        assert_eq!(files[0].1, on_disk[0], "{case}: the command line's bytes");
        assert_eq!(joined(&calls, STREAM_PRINTED), stdout);
        assert_eq!(joined(&calls, STREAM_DIAGNOSTICS), stderr);
        std::fs::remove_dir_all(&folder).unwrap();
    }
}

/// A tool run's standard error goes out as it is written (review of WW3a, L6): a message at a
/// time, not when the run ends.
#[test]
fn a_tool_run_s_standard_error_goes_out_as_it_is_written() {
    emitted();
    let fasta = fixture("winmask/fasta/dm2L_3k.fa");
    run(&["windowmasker", "-mk_counts", "-in", &fasta, "-unit", "5"]).unwrap();
    let calls = emitted();
    let messages: Vec<&[u8]> = calls
        .iter()
        .filter(|(stream, _)| *stream == STREAM_DIAGNOSTICS)
        .map(|(_, bytes)| bytes.as_slice())
        .collect();
    assert_eq!(messages, [b"pass 1\n".as_slice(), b"pass 2\n"]);
}

/// A tool run's standard output is stream 11 (`-out -`, the help, NCBI's XML of `-xmlhelp`, the
/// version), its exit status that of the command line, also for a run that fails (stream 3 then
/// has the error), and a folder that the run's directory does not have opens no counts file.
#[test]
fn a_tool_run_prints_and_fails_as_the_command_line() {
    emitted();
    let fasta = fixture("winmask/fasta/dm2L_3k.fa");
    run(&["windowmasker", "-mk_counts", "-in", &fasta, "-unit", "5"]).unwrap();
    let calls = emitted();
    let (mut stdout, mut stderr) = (Vec::new(), Vec::new());
    losat::api::run_windowmasker(
        &["-mk_counts", "-in", &fasta, "-unit", "5"],
        &mut io::empty(),
        &mut stdout,
        &mut stderr,
    )
    .unwrap();
    assert_eq!(joined(&calls, STREAM_PRINTED), stdout);
    assert_eq!(joined(&calls, STREAM_DIAGNOSTICS), stderr);
    assert!(frames(&calls).is_empty());
    run(&[
        "windowmasker",
        "-mk_counts",
        "-in",
        &fasta,
        "-out",
        "ww3a-no-such-folder/c.counts",
    ])
    .unwrap();
    let calls = emitted();
    assert!(frames(&calls).is_empty(), "no file");
    run(&["windowmasker", "-in", &fasta]).unwrap();
    let calls = emitted();
    assert_eq!(
        calls.last().unwrap(),
        &(STREAM_RESPONSE, b"{\"status\":3}".to_vec())
    );
    assert!(String::from_utf8_lossy(&joined(&calls, STREAM_DIAGNOSTICS))
        .contains("one of '-mk_counts', '-convert' or '-ustat <stat_file>' must be specified"));
    run(&["windowmasker", "-help"]).unwrap();
    assert!(joined(&emitted(), STREAM_PRINTED).starts_with(b"USAGE\n  windowmasker"));
    run(&["windowmasker", "-xmlhelp"]).unwrap();
    let calls = emitted();
    assert!(joined(&calls, STREAM_PRINTED).starts_with(b"<?xml"));
    assert_eq!(
        calls.last().unwrap(),
        &(STREAM_RESPONSE, b"{\"status\":0}".to_vec())
    );
    run(&["windowmasker", "-version"]).unwrap();
    let (mut stdout, mut stderr) = (Vec::new(), Vec::new());
    losat::api::run_windowmasker(&["-version"], &mut io::empty(), &mut stdout, &mut stderr)
        .unwrap();
    assert!(!stdout.is_empty());
    assert_eq!(joined(&emitted(), STREAM_PRINTED), stdout);
}

/// The validation of a tool's argv (D-WW3-7, D-WW3-10): the command line's checks up to where the
/// tool reads an input past its start pass a good argv (also one of a missing input, which the run
/// reads after `-out`, and one whose error comes after a file: the masking's `-ids` with
/// `-exclude_ids`, after `-in` and `-out`; `-infmt seqids` after the id list), and refuse the others
/// with the command line's error: its standard error, without the last line end; nothing emitted.
#[test]
fn a_tool_s_argv_is_checked_as_the_command_line_checks_it() {
    emitted();
    assert_eq!(
        validate(&["windowmasker", "-mk_counts", "-in", "missing.fa"]),
        Ok(())
    );
    let fasta = fixture("winmask/fasta/dm2L_3k.fa");
    for passed in [
        &[
            "-ustat",
            "c",
            "-in",
            fasta.as_str(),
            "-ids",
            "a",
            "-exclude_ids",
            "b",
        ][..],
        &["-mk_counts", "-infmt", "seqids", "-ids", "missing.txt"],
        &["-convert", "-in", "missing.counts"],
    ] {
        let words = [&["windowmasker"][..], passed].concat();
        assert_eq!(validate(&words), Ok(()), "{passed:?}");
    }
    for refused in [
        &["-mk_counts", "-ids", "a", "-exclude_ids", "b"][..],
        &["-mk_counts", "-infmt", "seqids"],
        &["-convert", "-in", "-"],
        &["-convert", "-out", "-"],
    ] {
        let words = [&["windowmasker"][..], refused].concat();
        let error = validate(&words).unwrap_err();
        let (mut stdout, mut stderr) = (Vec::new(), Vec::new());
        let failed =
            losat::api::run_windowmasker(refused, &mut io::empty(), &mut stdout, &mut stderr);
        assert!(failed.is_err(), "{refused:?}");
        assert_eq!(format!("{error}\n").as_bytes(), stderr, "{refused:?}");
    }
    assert_eq!(validate(&["windowmasker", "-help"]), Ok(()));
    let error = validate(&["windowmasker", "-in", "x.fa"]).unwrap_err();
    assert!(error.contains("must be specified"), "{error}");
    let error = validate(&["windowmasker", "-mk_counts", "-nosuchoption"]).unwrap_err();
    assert!(error.starts_with("USAGE\n"), "{error}");
    assert!(!error.ends_with('\n'));
    let words = ["-mk_counts", "-nosuchoption"];
    let (mut stdout, mut stderr) = (Vec::new(), Vec::new());
    let _ = losat::api::run_windowmasker(&words, &mut io::empty(), &mut stdout, &mut stderr);
    assert_eq!(format!("{error}\n").as_bytes(), stderr);
    assert!(emitted().is_empty());
}

/// The names that are not a tool of LOSAT Web: the searches and the tools that it does not run yet
/// (`not available in the browser`), and an unknown name; nothing is emitted.
#[test]
fn a_tool_run_runs_the_tools_of_losat_web_alone() {
    emitted();
    let refused = |name: &str| Err(format!("{name} is not available in the browser (ABI v2)"));
    assert_eq!(
        run(&["makeprofiledb", "-in", "x"]),
        refused("makeprofiledb")
    );
    assert_eq!(run(&["blastn"]), refused("blastn"));
    assert_eq!(validate(&["blastn"]), refused("blastn"));
    assert_eq!(
        run(&["nosuch"]),
        Err("unknown program 'nosuch'".to_string())
    );
    assert_eq!(run(&[]), Err("unknown program ''".to_string()));
    for &program in PROGRAMS.iter().filter(|program| !TOOLS.contains(program)) {
        assert_eq!(run(&[program]), refused(program));
    }
    assert!(emitted().is_empty());
}

/// The library's run of the masking tool `tool` (`dustmasker`, `segmasker`, `convert2blastmask`)
/// with `words` (after the name): its standard output and error.
fn masking_library(tool: &str, words: &[&str]) -> (Vec<u8>, Vec<u8>) {
    let (mut stdout, mut stderr) = (Vec::new(), Vec::new());
    let run = match tool {
        "dustmasker" => losat::api::run_dustmasker,
        "segmasker" => losat::api::run_segmasker,
        "convert2blastmask" => losat::api::run_convert2blastmask,
        other => panic!("not a masking tool: {other}"),
    };
    let _ = run(words, &mut io::empty(), &mut stdout, &mut stderr);
    (stdout, stderr)
}

/// A run of each masking tool (line NP WW4c, 2026-11-28) in a maskinfo format, the files that
/// makeblastdb's `-mask_data` reads: with `-out FILE -logfile FILE` its files go to stream 12 (the
/// file of `-logfile` first), byte for byte as the library writes them on the disk, and nothing to
/// the standard output; with `-out -` the standard output is the library's; the exit status 0 on
/// stream 2 last, and nothing on the disk.
#[test]
fn the_masking_tools_write_the_command_line_s_files() {
    emitted();
    let cases: [(&str, String, &[&str]); 3] = [
        (
            "dustmasker",
            fixture("dustmasker/in/basic.fa"),
            &["-outfmt", "maskinfo_asn1_bin"],
        ),
        (
            "segmasker",
            fixture("segmasker/in/lcr.fa"),
            &["-outfmt", "maskinfo_asn1_text"],
        ),
        (
            "convert2blastmask",
            fixture("convert2blastmask/in/lc.fa"),
            &[
                "-masking_algorithm",
                "repeat",
                "-masking_options",
                "repeatmasker, default",
                "-outfmt",
                "maskinfo_xml",
            ],
        ),
    ];
    for (tool, input, options) in cases {
        let words = [
            &[tool, "-in", input.as_str()][..],
            options,
            &["-out", "ww4c-mask.out", "-logfile", "ww4c-mask.log"],
        ]
        .concat();
        run(&words).unwrap();
        let calls = emitted();
        assert_eq!(
            calls.last().unwrap(),
            &(STREAM_RESPONSE, b"{\"status\":0}".to_vec()),
            "{tool}"
        );
        assert!(joined(&calls, STREAM_PRINTED).is_empty(), "{tool}");
        let files = files(&frames(&calls));
        let names: Vec<&[u8]> = files.iter().map(|(name, _)| name.as_slice()).collect();
        assert_eq!(
            names,
            [b"ww4c-mask.log".as_slice(), b"ww4c-mask.out"],
            "{tool}"
        );
        assert!(
            !std::path::Path::new("ww4c-mask.out").exists(),
            "{tool}: no file on the disk"
        );
        let folder = folder(&format!("ww4c-{tool}"));
        let out = folder.join("out");
        let log = folder.join("log");
        let on_disk: Vec<&str> = words[1..]
            .iter()
            .map(|&word| match word {
                "ww4c-mask.out" => out.to_str().unwrap(),
                "ww4c-mask.log" => log.to_str().unwrap(),
                other => other,
            })
            .collect();
        let (stdout, stderr) = masking_library(tool, &on_disk);
        assert!(stdout.is_empty(), "{tool}");
        assert_eq!(joined(&calls, STREAM_DIAGNOSTICS), stderr, "{tool}");
        let written = std::fs::read(&out).unwrap();
        assert!(!written.is_empty(), "{tool}: the masks");
        assert_eq!(files[1].1, written, "{tool}: -out");
        assert_eq!(files[0].1, std::fs::read(&log).unwrap(), "{tool}: -logfile");
        std::fs::remove_dir_all(&folder).unwrap();
        // The standard output: the library's.
        let words = [&[tool, "-in", input.as_str()][..], options, &["-out", "-"]].concat();
        run(&words).unwrap();
        let calls = emitted();
        let (stdout, stderr) = masking_library(tool, &words[1..]);
        assert_eq!(joined(&calls, STREAM_PRINTED), stdout, "{tool}: -out -");
        assert_eq!(written, stdout, "{tool}: the same bytes as -out FILE");
        assert_eq!(joined(&calls, STREAM_DIAGNOSTICS), stderr, "{tool}");
        assert!(frames(&calls).is_empty(), "{tool}: no file");
    }
}

/// The masking tools print and fail as the command line (line NP WW4c): `-help`, `-xmlhelp`
/// (NCBI's XML of the tool), `-version`, and the errors of the run (a missing input, an
/// unknown `-outfmt`) with the library's standard error and exit status; an `-out` that is a file of
/// the run's directory is LOSAT's refusal, exit status 1, no output and no file.
#[test]
fn the_masking_tools_print_and_fail_as_the_command_line() {
    emitted();
    for tool in ["dustmasker", "segmasker", "convert2blastmask"] {
        run(&[tool, "-help"]).unwrap();
        let calls = emitted();
        assert!(
            joined(&calls, STREAM_PRINTED).starts_with(format!("USAGE\n  {tool}").as_bytes()),
            "{tool}"
        );
        run(&[tool, "-xmlhelp"]).unwrap();
        let calls = emitted();
        let xml = joined(&calls, STREAM_PRINTED);
        assert!(xml.starts_with(b"<?xml"), "{tool}");
        let named = format!("<name>{tool}</name>");
        assert!(
            String::from_utf8_lossy(&xml).contains(&named),
            "{tool}: its XML"
        );
        run(&[tool, "-version"]).unwrap();
        let (stdout, _) = masking_library(tool, &["-version"]);
        assert!(!stdout.is_empty());
        assert_eq!(joined(&emitted(), STREAM_PRINTED), stdout, "{tool}");
        let c2b: &[&str] = if tool == "convert2blastmask" {
            &["-masking_algorithm", "dust", "-masking_options", "o"]
        } else {
            &[]
        };
        for failing in [
            &["-in", "ww4c-missing.fa"][..],
            &["-in", "Cargo.toml", "-outfmt", "nosuch"],
        ] {
            let words = [failing, c2b].concat();
            run(&[&[tool][..], &words].concat()).unwrap();
            let calls = emitted();
            let (mut stdout, mut stderr) = (Vec::new(), Vec::new());
            let library = match tool {
                "dustmasker" => losat::api::run_dustmasker,
                "segmasker" => losat::api::run_segmasker,
                _ => losat::api::run_convert2blastmask,
            };
            assert!(
                library(&words, &mut io::empty(), &mut stdout, &mut stderr).is_err(),
                "{tool} {failing:?}"
            );
            assert_eq!(joined(&calls, STREAM_PRINTED), stdout, "{tool} {failing:?}");
            assert_eq!(
                joined(&calls, STREAM_DIAGNOSTICS),
                stderr,
                "{tool} {failing:?}"
            );
            assert_ne!(
                calls.last().unwrap(),
                &(STREAM_RESPONSE, b"{\"status\":0}".to_vec()),
                "{tool} {failing:?}"
            );
        }
        let input = fixture(match tool {
            "dustmasker" => "dustmasker/in/basic.fa",
            "segmasker" => "segmasker/in/basic.fa",
            _ => "convert2blastmask/in/lc.fa",
        });
        run(&[
            &[tool, "-in", input.as_str(), "-out", "Cargo.toml"][..],
            c2b,
        ]
        .concat())
        .unwrap();
        let calls = emitted();
        assert_eq!(
            calls.last().unwrap(),
            &(STREAM_RESPONSE, b"{\"status\":1}".to_vec()),
            "{tool}"
        );
        let refusal = String::from_utf8_lossy(&joined(&calls, STREAM_DIAGNOSTICS)).into_owned();
        assert!(
            refusal.starts_with("Error: an output file 'Cargo.toml'")
                && refusal.ends_with(&format!(
                    " is not supported by LOSAT's {}\n",
                    tool.to_uppercase()
                )),
            "{tool}: {refusal}"
        );
        assert!(joined(&calls, STREAM_PRINTED).is_empty(), "{tool}");
        assert!(frames(&calls).is_empty(), "{tool}: no file");
    }
}

/// The validation of the masking tools' argv (line NP WW4c): the command line's checks up to the
/// tool's opening of `-out` pass a good argv and a help or version word, refuse NCBI's errors of the
/// arguments with the command line's standard error (an unknown option; convert2blastmask's
/// mandatory `-masking_algorithm`), and refuse an `-out` that is a file of the run's directory or
/// the standard error and a `-logfile` that is the tool's input, as the run does once it reaches
/// `-out` (an input it opens: review of WW4c, F1); nothing emitted. A missing input is the
/// check's too, as the run meets it before it reads (line NP WW4f:
/// `the_check_ends_as_the_run_s_first_steps_end`).
#[test]
fn the_masking_tools_argv_is_checked_as_the_command_line_checks_it() {
    emitted();
    let c2b = ["-masking_algorithm", "dust", "-masking_options", "o"];
    for (tool, extra) in [
        ("dustmasker", &[][..]),
        ("segmasker", &[]),
        ("convert2blastmask", &c2b[..]),
    ] {
        let input = fixture(match tool {
            "dustmasker" => "dustmasker/in/basic.fa",
            "segmasker" => "segmasker/in/basic.fa",
            _ => "convert2blastmask/in/lc.fa",
        });
        let input = input.as_str();
        for passed in [
            &["-in", input][..],
            &[
                "-in",
                input,
                "-outfmt",
                "maskinfo_asn1_bin",
                "-out",
                "ww4f-x.asnb",
            ],
            &["-in", input, "-logfile", "ww4f-run.log"],
        ] {
            let words = [&[tool][..], passed, extra].concat();
            assert_eq!(validate(&words), Ok(()), "{tool} {passed:?}");
        }
        assert!(
            validate(&[&[tool, "-in", "ww4c-missing.fa"][..], extra].concat()).is_err(),
            "{tool}: a missing input"
        );
        for word in ["-h", "-help", "-xmlhelp", "-version"] {
            assert_eq!(validate(&[tool, word]), Ok(()), "{tool} {word}");
        }
        let unknown = [&["-in", "x.fa", "-nosuchoption"][..], extra].concat();
        let error = validate(&[&[tool][..], &unknown].concat()).unwrap_err();
        let (_, stderr) = masking_library(tool, &unknown);
        assert_eq!(format!("{error}\n").as_bytes(), stderr, "{tool}");
        assert!(error.starts_with("USAGE\n"), "{tool}: {error}");
        let error = validate(&[&[tool, "-in", input, "-out", "Cargo.toml"][..], extra].concat())
            .unwrap_err();
        assert!(
            error.starts_with("Error: an output file 'Cargo.toml'")
                && error.ends_with(&format!(
                    " is not supported by LOSAT's {}",
                    tool.to_uppercase()
                )),
            "{tool}: {error}"
        );
        let error = validate(&[&[tool, "-in", "m.fa", "-logfile", "m.fa"][..], extra].concat())
            .unwrap_err();
        assert!(error.contains("a -logfile file 'm.fa'"), "{tool}: {error}");
        // The standard error as -out: the run's refusal, at the check too.
        let error = validate(&[&[tool, "-in", input, "-out", "/dev/stderr"][..], extra].concat())
            .unwrap_err();
        assert!(
            error.starts_with("Error: an output file '/dev/stderr' that is the standard error"),
            "{tool}: {error}"
        );
        // dustmasker opens -out before -in: an -out that names its missing -in is refused, as
        // the command line would make -in empty; segmasker and convert2blastmask read -in first,
        // and end there with NCBI's error of the missing input, in the check too.
        let same = validate(&[&[tool, "-in", "m.fa", "-out", "m.fa"][..], extra].concat());
        let refused_out = same
            .as_ref()
            .is_err_and(|error| error.contains("an output file 'm.fa'"));
        let input_error = same
            .as_ref()
            .is_err_and(|error| error.contains("Argument \"in\". File is not accessible:  `m.fa'"));
        assert_eq!(
            (refused_out, input_error),
            (tool == "dustmasker", tool != "dustmasker"),
            "{tool}: {same:?}"
        );
    }
    let missing = ["-in", "x.fa", "-masking_options", "o"];
    let error = validate(&[&["convert2blastmask"][..], &missing].concat()).unwrap_err();
    let (_, stderr) = masking_library("convert2blastmask", &missing);
    assert_eq!(format!("{error}\n").as_bytes(), stderr);
    assert!(error.contains("masking_algorithm"), "{error}");
    assert!(emitted().is_empty());
}

/// Line WQA D35: reading a database (`-infmt blastdb`) looks the taxonomy files up along the search
/// path, the run's directory first, so a `-logfile taxdb.bti` would be read as the taxonomy
/// database: refused, as on the command line, and as dustmasker's `-out`, which it opens before the
/// database; segmasker reads the database before `-out`, and `taxonomy4blast.sqlite3`, which only a
/// taxonomy filter looks up, is no file of these runs.
#[test]
fn a_masking_tool_s_database_refuses_the_taxonomy_files_that_it_looks_for() {
    emitted();
    let nucl = fixture("db_search/taxfilter/tfn");
    let prot = fixture("db_search/taxfilter/tfp");
    for (tool, db) in [("dustmasker", nucl.as_str()), ("segmasker", prot.as_str())] {
        let base = [tool, "-infmt", "blastdb", "-in", db];
        let error = validate(&[&base[..], &["-logfile", "taxdb.bti"]].concat()).unwrap_err();
        assert!(
            error.contains("a -logfile file 'taxdb.bti'"),
            "{tool}: {error}"
        );
        let out = validate(&[&base[..], &["-out", "taxdb.bti"]].concat());
        if tool == "dustmasker" {
            assert!(
                out.as_ref()
                    .is_err_and(|error| error.contains("an output file 'taxdb.bti'")),
                "{tool}: {out:?}"
            );
        } else {
            assert_eq!(out, Ok(()), "{tool}");
        }
        let sqlite = ["-logfile", "taxonomy4blast.sqlite3"];
        assert_eq!(validate(&[&base[..], &sqlite].concat()), Ok(()), "{tool}");
    }
    assert!(emitted().is_empty());
}

/// Review of WW4c, F1, and line NP WW4f: a run that opens its input before `-out` (segmasker,
/// convert2blastmask, windowmasker's masking, blast_formatter's `-archive`) ends with NCBI's error of
/// an input that it cannot open, before it reaches `-out`. The check takes the run's steps in its
/// order, through the run's own functions, up to where it reads a file's contents: it ends with the
/// run's error of the input that the masking tools open (LOSAT Web's check has their input in the
/// run's directory), and leaves blast_formatter's archive, whose contents it does not read, to the
/// run (D-WW3-10); neither refuses the `-out` that the run does not reach. dustmasker opens `-out`
/// first and refuses it there, in the check too. Where the run reaches `-out` (an input that
/// opens), the check refuses what the run refuses.
#[test]
fn the_check_refuses_out_only_where_the_run_reaches_it() {
    emitted();
    let counts = fixture("winmask/counts/dm2L_u9.binary");
    let fasta = fixture("winmask/fasta/dm2L_3k.fa");
    let c2b = ["-masking_algorithm", "dust", "-masking_options", "o"];
    for out in ["/dev/stderr", "Cargo.toml"] {
        for (label, words, status) in [
            (
                "segmasker",
                vec!["segmasker", "-in", "f1-missing.fa", "-out", out],
                1,
            ),
            (
                "convert2blastmask",
                [
                    &["convert2blastmask", "-in", "f1-missing.fa", "-out", out][..],
                    &c2b,
                ]
                .concat(),
                1,
            ),
            (
                "windowmasker",
                vec![
                    "windowmasker",
                    "-ustat",
                    &counts,
                    "-in",
                    "f1-missing.fa",
                    "-out",
                    out,
                ],
                3,
            ),
            (
                "blast_formatter",
                vec![
                    "blast_formatter",
                    "-archive",
                    "f1-missing.asn",
                    "-outfmt",
                    "8",
                    "-out",
                    out,
                ],
                1,
            ),
        ] {
            let checked = validate(&words);
            run(&words).unwrap();
            let calls = emitted();
            assert_eq!(
                calls.last().unwrap(),
                &(
                    STREAM_RESPONSE,
                    format!("{{\"status\":{status}}}").into_bytes()
                ),
                "{label} {out}: status"
            );
            let diag = String::from_utf8_lossy(&joined(&calls, STREAM_DIAGNOSTICS)).into_owned();
            assert!(
                diag.contains("f1-missing") && !diag.contains("an output file"),
                "{label} {out}: {diag}"
            );
            if label == "blast_formatter" {
                assert_eq!(checked, Ok(()), "{label} {out}: validate");
            } else {
                let error = diag.strip_suffix('\n').unwrap_or(&diag).to_string();
                assert_eq!(checked, Err(error), "{label} {out}");
            }
            assert!(frames(&calls).is_empty(), "{label} {out}: no file");
        }
        // dustmasker opens `-out` before `-in`: its refusal, in the check and the run.
        let words = ["dustmasker", "-in", "f1-missing.fa", "-out", out];
        let error = validate(&words).unwrap_err();
        run(&words).unwrap();
        let calls = emitted();
        assert_eq!(
            joined(&calls, STREAM_DIAGNOSTICS),
            format!("{error}\n").as_bytes(),
            "dustmasker {out}"
        );
        // The masking with an input that opens reaches `-out`: the check refuses as the run.
        let words = [
            "windowmasker",
            "-ustat",
            &counts,
            "-in",
            &fasta,
            "-out",
            out,
        ];
        let error = validate(&words).unwrap_err();
        assert!(
            error.contains("an output file"),
            "windowmasker {out}: {error}"
        );
        run(&words).unwrap();
        let calls = emitted();
        assert_eq!(
            joined(&calls, STREAM_DIAGNOSTICS),
            format!("{error}\n").as_bytes(),
            "windowmasker {out}"
        );
        assert!(frames(&calls).is_empty(), "windowmasker {out}: no file");
    }
}

/// Line NP WW4f (2026-11-28): the check ends as the run's steps before it reads a file past its
/// start end, with the run's standard error (without its last line end) for the run's failure. An
/// `-out` that does not open (in a folder that the run's directory does not have, also before `..`;
/// through a file; a name ending in `/`; a folder; `.`) is NCBI's `File is not accessible` in the
/// four tools that open it there (dustmasker first; segmasker, convert2blastmask and windowmasker's
/// masking after their input); an input that they cannot open or read (missing, a name ending in
/// `/`, a folder, the empty name) is NCBI's error of it (dustmasker's after `-out` and its writer);
/// dustmasker's `-hard_masking` with `-outfmt interval` is its writer's exception. Where the run
/// passes those steps the check passes: `-mk_counts`, whose counts to an `-out` that does not open
/// are lost without an error, as NCBI's `ofstream` loses them. Before WW4f the check passed every
/// one of these argvs.
#[test]
fn the_check_ends_as_the_run_s_first_steps_end() {
    emitted();
    let counts = fixture("winmask/counts/dm2L_u9.binary");
    let c2b = ["-masking_algorithm", "dust", "-masking_options", "o"];
    let wm = ["-ustat", counts.as_str()];
    let check_err = |diag: &str| Err(diag.strip_suffix('\n').unwrap_or(diag).to_string());
    let tools = [
        ("dustmasker", fixture("dustmasker/in/basic.fa"), &[][..]),
        ("segmasker", fixture("segmasker/in/basic.fa"), &[][..]),
        (
            "convert2blastmask",
            fixture("convert2blastmask/in/lc.fa"),
            &c2b[..],
        ),
        ("windowmasker", fixture("winmask/fasta/dm2L_3k.fa"), &wm[..]),
    ];
    // The run of `words`: its exit status and standard error; the check's result.
    let ends = |words: &[&str]| {
        let checked = validate(words);
        run(words).unwrap();
        let calls = emitted();
        let (code, response) = calls.last().unwrap();
        assert_eq!(*code, STREAM_RESPONSE, "{words:?}");
        let status = String::from_utf8_lossy(response).into_owned();
        let diag = String::from_utf8_lossy(&joined(&calls, STREAM_DIAGNOSTICS)).into_owned();
        (checked, status, diag, !frames(&calls).is_empty())
    };
    let assert_check_matches_run = |words: &[&str], label: &str| -> (String, String) {
        let (checked, status, diag, _) = ends(words);
        assert_eq!(checked, check_err(&diag), "{label}");
        (status, diag)
    };
    for (tool, input, extra) in &tools {
        for out in [
            "ww4f-nosub/m.out",
            "ww4f-nosub/../m.out",
            "Cargo.toml/../m.out",
            "Cargo.toml/m.out",
            "ww4f-m.out/",
            "src",
            "src/",
            ".",
        ] {
            let words = [&[*tool, "-in", input.as_str(), "-out", out][..], extra].concat();
            let (checked, status, diag, files) = ends(&words);
            assert_eq!(
                (status.as_str(), files),
                ("{\"status\":1}", false),
                "{tool} -out {out}"
            );
            assert!(
                diag.contains(&format!(
                    "Argument \"out\". File is not accessible:  `{out}'"
                )),
                "{tool} -out {out}: {diag}"
            );
            assert_eq!(checked, check_err(&diag), "{tool} -out {out}");
        }
        let slashed = format!("{input}/");
        for name in ["ww4f-missing.fa", slashed.as_str(), "src", ""] {
            let words = [&[*tool, "-in", name, "-out", "ww4f-m.out"][..], extra].concat();
            let (status, _) = assert_check_matches_run(&words, &format!("{tool} -in {name:?}"));
            assert_ne!(status, "{\"status\":0}", "{tool} -in {name:?}");
        }
    }
    let dust = &tools[0].1;
    let words = [
        "dustmasker",
        "-in",
        dust,
        "-outfmt",
        "interval",
        "-hard_masking",
        "-out",
        "ww4f-m.out",
    ];
    let (status, diag) = assert_check_matches_run(&words, "dustmasker hard_masking");
    assert_eq!(status, "{\"status\":3}", "{diag}");
    assert!(
        diag.contains("Hard masking can only be applied for fasta output"),
        "{diag}"
    );
    let fasta = &tools[3].1;
    let words = [
        "windowmasker",
        "-mk_counts",
        "-in",
        fasta,
        "-unit",
        "5",
        "-out",
        "ww4f-nosub/c.counts",
    ];
    let (checked, status, _, files) = ends(&words);
    assert_eq!(
        (checked, status.as_str(), files),
        (Ok(()), "{\"status\":0}", false)
    );
    // Review R0 of WW4f, N1 (R2: NCBI 2.17.0's rows `ww4f_noin_*_full` of
    // LOSAT/tests/dustmasker/cases.tsv): where `-in` fails, dustmasker's run writes the object of a
    // `maskinfo_*` writer to `-out` as the input's exception leaves `Run`; with `-out /dev/full` its
    // serial stream posts the failed flush of that object, then the input's error is reported. The
    // check, which writes nothing to `-out`, ends with that error.
    for outfmt in ["maskinfo_asn1_text", "maskinfo_asn1_bin", "maskinfo_xml"] {
        let words = [
            "dustmasker",
            "-in",
            "in/does_not_exist.fa",
            "-outfmt",
            outfmt,
            "-out",
            "/dev/full",
        ];
        let (checked, status, diag, _) = ends(&words);
        let ncbi = std::fs::read(fixture(&format!(
            "dustmasker/ncbi/ww4f_noin_{outfmt}_full.err"
        )))
        .unwrap();
        let ncbi = String::from_utf8(losat::web_adapter::losat_bytes(&ncbi).into_owned()).unwrap();
        assert_eq!(
            (status.as_str(), diag.as_str()),
            ("{\"status\":1}", ncbi.as_str()),
            "{outfmt}"
        );
        let posts: String = ncbi.split_inclusive('\n').take(4).collect();
        assert!(
            posts.contains("cannot close output stream") && !posts.contains("in/does_not_exist.fa"),
            "{outfmt}: {posts}"
        );
        assert_eq!(checked, check_err(&ncbi[posts.len()..]), "{outfmt}");
    }
}

/// Review R0 of WW4f, F1: an empty FASTA input passes each masking tool's check, and its run reads
/// it as the command line does (exit status 0).
#[test]
fn an_empty_input_passes_the_check_and_the_run() {
    emitted();
    let folder = folder("empty-input");
    let empty = folder.join("input.fa");
    std::fs::write(&empty, b"").unwrap();
    let empty = empty.to_str().unwrap();
    let ustat = fixture("winmask/counts/dm2L_u9.binary");
    for words in [
        &["dustmasker", "-in", empty][..],
        &[
            "dustmasker",
            "-in",
            empty,
            "-outfmt",
            "maskinfo_asn1_bin",
            "-out",
            "ww4f-m.out",
        ],
        &["segmasker", "-in", empty],
        &[
            "convert2blastmask",
            "-in",
            empty,
            "-masking_algorithm",
            "dust",
            "-masking_options",
            "o",
        ],
        &["windowmasker", "-ustat", ustat.as_str(), "-in", empty],
    ] {
        assert_eq!(validate(words), Ok(()), "{words:?}");
        run(words).unwrap();
        let calls = emitted();
        assert_eq!(
            calls.last().unwrap(),
            &(STREAM_RESPONSE, b"{\"status\":0}".to_vec()),
            "{words:?}: {}",
            String::from_utf8_lossy(&joined(&calls, STREAM_DIAGNOSTICS))
        );
    }
    std::fs::remove_dir_all(&folder).unwrap();
}

/// Review R1 of WW4f, F1: the check of a form that has no input yet. LOSAT Web's form names no `-in`
/// then (web/app `checkArgvWithoutInput`: the run's `-in` is the default `-`, the empty standard
/// input of the check), without the `-infmt` of a database, which would open `-` as one; counts not
/// chosen are the name `''` (`-ustat` of masking, read after `-out`; `-in` of `-convert`). Those
/// argvs pass the check, `-out` named as a file the run could make too; the `-infmt blastdb` that
/// the form drops is refused.
#[test]
fn the_empty_form_s_check_argvs_pass() {
    emitted();
    for words in [
        &["dustmasker"][..],
        &["dustmasker", "-out", "input.fa"],
        &["segmasker", "-out", "input.fa"],
        &[
            "convert2blastmask",
            "-masking_algorithm",
            "dust",
            "-masking_options",
            "o",
        ],
        &["windowmasker", "-ustat", "", "-out", "counts.ascii"],
        &["windowmasker", "-convert", "-in", "", "-out", "x"],
        &["windowmasker", "-mk_counts", "-out", "input.fa"],
    ] {
        assert_eq!(validate(words), Ok(()), "{words:?}");
    }
    assert!(validate(&["dustmasker", "-infmt", "blastdb"]).is_err());
}

/// Review of WW4c, F5: the output file names of `tests/standard_output_names.tsv`, which the app's
/// `isStandardOutputName` reads too, are the run's standard output (the data on stream 11, no file)
/// exactly where the list says `stdout`; else a file, lost bytes or the run's error.
#[test]
fn the_standard_output_names_are_the_engines() {
    emitted();
    let input = fixture("dustmasker/in/basic.fa");
    let list = std::fs::read_to_string(format!(
        "{}/tests/standard_output_names.tsv",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap();
    let mut rows = 0;
    for line in list.lines().filter(|line| !line.starts_with('#')) {
        let (name, kind) = line.split_once('\t').unwrap();
        run(&[
            "dustmasker",
            "-in",
            &input,
            "-outfmt",
            "maskinfo_asn1_bin",
            "-out",
            name,
        ])
        .unwrap();
        let calls = emitted();
        let to_stdout = calls.last().unwrap() == &(STREAM_RESPONSE, b"{\"status\":0}".to_vec())
            && !joined(&calls, STREAM_PRINTED).is_empty()
            && frames(&calls).is_empty();
        assert_eq!(to_stdout, kind == "stdout", "{name}");
        rows += 1;
    }
    assert_eq!(rows, 35);
}

/// Tool runs and tool validation read `-logfile` against the run's real files (line WQA D19):
/// missing/existing folders keep diagnostics on stream 3 with no log file; existing files are
/// refused (exit status 1 in `run`, `Err` in `validate`); `/dev/stdout` writes diagnostics into
/// stream 11 in chronological order; and stream 12 carries normalized host file names for both
/// `-logfile` and `-out`.
#[test]
fn a_tool_run_reads_logfile_against_the_runs_files() {
    emitted();
    let fasta = fixture("winmask/fasta/dm2L_3k.fa");
    // Case 0 & 1: missing folder and existing folder (`src`) keep diagnostics on stream 3.
    for log in ["d19-no-such-folder/run.log", "src", "src/"] {
        run(&[
            "windowmasker",
            "-mk_counts",
            "-in",
            &fasta,
            "-unit",
            "5",
            "-out",
            "d19-tool.counts",
            "-logfile",
            log,
        ])
        .unwrap();
        let calls = emitted();
        assert_eq!(
            calls.last().unwrap(),
            &(STREAM_RESPONSE, b"{\"status\":0}".to_vec()),
            "{log}"
        );
        assert_eq!(
            joined(&calls, STREAM_DIAGNOSTICS),
            b"pass 1\npass 2\n",
            "{log}"
        );
        assert_eq!(
            files(&frames(&calls))
                .iter()
                .map(|(n, _)| n.as_slice())
                .collect::<Vec<_>>(),
            vec![b"d19-tool.counts".as_slice()],
            "{log}"
        );
    }
    // Case 2: existing file of the run's directory (`Cargo.toml` in `web/adapter`) is refused by
    // both `run` (status 1, stream 3) and `validate`.
    let expected_refusal = "Error: a -logfile file 'Cargo.toml' that is a file of the run's \
         directory (LOSAT Web reads the run's files and writes none of them) is not supported by \
         LOSAT's WINDOWMASKER";
    assert_eq!(
        validate(&[
            "windowmasker",
            "-mk_counts",
            "-in",
            &fasta,
            "-logfile",
            "Cargo.toml"
        ]),
        Err(expected_refusal.to_string())
    );
    run(&[
        "windowmasker",
        "-mk_counts",
        "-in",
        &fasta,
        "-logfile",
        "Cargo.toml",
    ])
    .unwrap();
    let calls = emitted();
    assert_eq!(
        calls.last().unwrap(),
        &(STREAM_RESPONSE, b"{\"status\":1}".to_vec())
    );
    assert_eq!(
        joined(&calls, STREAM_DIAGNOSTICS),
        format!("{expected_refusal}\n").as_bytes()
    );
    assert!(joined(&calls, STREAM_PRINTED).is_empty());
    assert!(frames(&calls).is_empty());
    // Case 3: `-logfile /dev/stdout` writes diagnostic messages into stream 11 before counts.
    run(&["windowmasker", "-mk_counts", "-in", &fasta, "-unit", "5"]).unwrap();
    let plain_calls = emitted();
    let plain_out = joined(&plain_calls, STREAM_PRINTED);
    assert_eq!(
        joined(&plain_calls, STREAM_DIAGNOSTICS),
        b"pass 1\npass 2\n"
    );
    for extra in [&[][..], &["-out", "/dev/stdout"][..]] {
        let mut words = vec!["windowmasker", "-mk_counts", "-in", &fasta, "-unit", "5"];
        words.extend_from_slice(extra);
        words.extend(["-logfile", "/dev/stdout"]);
        run(&words).unwrap();
        let calls = emitted();
        assert_eq!(
            calls.last().unwrap(),
            &(STREAM_RESPONSE, b"{\"status\":0}".to_vec())
        );
        assert!(joined(&calls, STREAM_DIAGNOSTICS).is_empty(), "{extra:?}");
        assert!(frames(&calls).is_empty(), "{extra:?}");
        let mut want = b"pass 1\npass 2\n".to_vec();
        want.extend_from_slice(&plain_out);
        assert_eq!(joined(&calls, STREAM_PRINTED), want, "{extra:?}");
    }
    // Case 3b: binary `-out - -logfile /dev/stdout` (`d19.t3_stdout_binary`): NCBI's `cout`
    // buffer holds the 4-byte binary stream prefix while `-logfile /dev/stdout` writes `pass 1`
    // and `pass 2`, so the log lines precede the binary prefix just as on the CLI.
    run(&[
        "windowmasker",
        "-mk_counts",
        "-in",
        &fasta,
        "-unit",
        "5",
        "-sformat",
        "binary",
        "-out",
        "-",
    ])
    .unwrap();
    let plain_bin = joined(&emitted(), STREAM_PRINTED);
    assert!(plain_bin.starts_with(&[0, 0, 0, 0]));
    run(&[
        "windowmasker",
        "-mk_counts",
        "-in",
        &fasta,
        "-unit",
        "5",
        "-sformat",
        "binary",
        "-out",
        "-",
        "-logfile",
        "/dev/stdout",
    ])
    .unwrap();
    let bin_calls = emitted();
    assert_eq!(
        bin_calls.last().unwrap(),
        &(STREAM_RESPONSE, b"{\"status\":0}".to_vec())
    );
    assert!(joined(&bin_calls, STREAM_DIAGNOSTICS).is_empty());
    let mut want_bin = b"pass 1\npass 2\n".to_vec();
    want_bin.extend_from_slice(&plain_bin);
    assert_eq!(joined(&bin_calls, STREAM_PRINTED), want_bin);
    // On a missing-input error with `-sformat binary -out - -logfile /dev/stdout`, the buffered
    // 4-byte prefix flushes at exit after the error posts, matching CLI/NCBI.
    run(&[
        "windowmasker",
        "-mk_counts",
        "-in",
        "no-such-input-d19-bin.fa",
        "-unit",
        "5",
        "-sformat",
        "binary",
        "-out",
        "-",
        "-logfile",
        "/dev/stdout",
    ])
    .unwrap();
    let err_bin_calls = emitted();
    let err_bin_out = joined(&err_bin_calls, STREAM_PRINTED);
    assert!(err_bin_out.starts_with(b"pass 1\nError:"));
    assert!(err_bin_out.ends_with(&[0, 0, 0, 0]));
    // Case 4: normalized file names on stream 12 (` run.log` -> `run.log`, `./x.counts` -> `x.counts`,
    // `d19-slash/` -> `d19-slash`).
    let file_names = |calls: &[(u32, Vec<u8>)]| {
        files(&frames(calls))
            .into_iter()
            .map(|(n, _)| n)
            .collect::<Vec<_>>()
    };
    run(&[
        "windowmasker",
        "-mk_counts",
        "-in",
        &fasta,
        "-unit",
        "5",
        "-out",
        "./x.counts",
        "-logfile",
        " run.log",
    ])
    .unwrap();
    let calls = emitted();
    assert!(joined(&calls, STREAM_DIAGNOSTICS).is_empty(), "run.log");
    let got = files(&frames(&calls));
    assert_eq!(
        file_names(&calls),
        vec![b"run.log".to_vec(), b"x.counts".to_vec()]
    );
    assert_eq!(got[0].1, b"pass 1\npass 2\n");
    run(&[
        "windowmasker",
        "-mk_counts",
        "-in",
        &fasta,
        "-unit",
        "5",
        "-out",
        "./x.counts",
        "-logfile",
        "d19-slash/",
    ])
    .unwrap();
    let calls = emitted();
    assert_eq!(
        file_names(&calls),
        vec![b"d19-slash".to_vec(), b"x.counts".to_vec()]
    );

    // Round R2 finding 2: `-logfile` or `-out` naming a missing input the CLI reads back is
    // refused by both `validate` and `run` (status 1, same sentence, no file).
    let log_refusal = |name: &str| {
        format!(
            "Error: a -logfile file '{name}' that is a file of the run's directory (LOSAT Web \
             reads the run's files and writes none of them) is not supported by LOSAT's \
             WINDOWMASKER"
        )
    };
    let out_refusal = |name: &str| {
        format!(
            "Error: an output file '{name}' that is a file of the run's directory (the command \
             line empties it; LOSAT Web reads the run's files and writes none of them) is not \
             supported by LOSAT's WINDOWMASKER"
        )
    };
    for (label, words, want) in [
        (
            "mk_counts -in missing -logfile same",
            vec![
                "windowmasker",
                "-mk_counts",
                "-in",
                "d19-r2-missing.fa",
                "-logfile",
                "d19-r2-missing.fa",
                "-out",
                "d19-r2.counts",
            ],
            log_refusal("d19-r2-missing.fa"),
        ),
        (
            "ustat missing -logfile same",
            vec![
                "windowmasker",
                "-ustat",
                "d19-r2-missing.counts",
                "-in",
                &fasta,
                "-logfile",
                "d19-r2-missing.counts",
                "-out",
                "d19-r2.mask",
            ],
            log_refusal("d19-r2-missing.counts"),
        ),
        (
            "mk_counts -in missing -out same",
            vec![
                "windowmasker",
                "-mk_counts",
                "-in",
                "d19-r2-missing-x.fa",
                "-out",
                "d19-r2-missing-x.fa",
            ],
            out_refusal("d19-r2-missing-x.fa"),
        ),
        (
            "ustat missing -out same",
            vec![
                "windowmasker",
                "-ustat",
                "d19-r2-missing.counts",
                "-in",
                &fasta,
                "-out",
                "d19-r2-missing.counts",
            ],
            out_refusal("d19-r2-missing.counts"),
        ),
    ] {
        assert_eq!(validate(&words), Err(want.clone()), "{label}: validate");
        run(&words).unwrap();
        let calls = emitted();
        assert_eq!(
            calls.last().unwrap(),
            &(STREAM_RESPONSE, b"{\"status\":1}".to_vec()),
            "{label}: status"
        );
        assert_eq!(
            joined(&calls, STREAM_DIAGNOSTICS),
            format!("{want}\n").as_bytes(),
            "{label}: diag"
        );
        assert!(joined(&calls, STREAM_PRINTED).is_empty(), "{label}: stdout");
        assert!(frames(&calls).is_empty(), "{label}: no files");
    }
    // Controls: `-mk_counts -in x.fa` (missing, no write name) stays status 3 with `Read error`,
    // and a missing input's parent folder must NOT become present (`-in sub/x.fa -logfile
    // sub/run.log` without `sub` keeps diagnostics on stream 3 with no file).
    for (label, words) in [
        (
            "missing input control",
            &["windowmasker", "-mk_counts", "-in", "d19-r2-missing-x.fa"][..],
        ),
        (
            "missing input parent folder",
            &[
                "windowmasker",
                "-mk_counts",
                "-in",
                "d19-r2-nosub/x.fa",
                "-logfile",
                "d19-r2-nosub/run.log",
            ][..],
        ),
    ] {
        assert_eq!(validate(words), Ok(()), "{label}: validate");
        run(words).unwrap();
        let calls = emitted();
        assert_eq!(
            calls.last().unwrap(),
            &(STREAM_RESPONSE, b"{\"status\":3}".to_vec()),
            "{label}: status"
        );
        assert!(
            String::from_utf8_lossy(&joined(&calls, STREAM_DIAGNOSTICS)).contains("Read error"),
            "{label}: Read error"
        );
        assert!(frames(&calls).is_empty(), "{label}: no stream 12 files");
    }

    // D19b (item 1): `-fa_list true` listed file named by `-logfile` or `-out` is refused by
    // both `validate` and `run` (status 1, same sentence, no file), while control without
    // `-logfile`/`-out` collision stays status 3 (`Read error`) and a listed file in a missing
    // subfolder does not make that subfolder present.
    let list_dir = std::env::temp_dir().join(format!("losat-d19b-falist-{}", std::process::id()));
    std::fs::create_dir_all(&list_dir).unwrap();
    let list_path = list_dir.join("list.txt");
    let list_missing_sub = list_dir.join("list_sub.txt");
    std::fs::write(&list_path, b"d19b-listed-missing.fa\n").unwrap();
    std::fs::write(&list_missing_sub, b"d19b-nosub/m.fa\n").unwrap();
    let list_str = list_path.to_str().unwrap().to_string();
    let list_sub_str = list_missing_sub.to_str().unwrap().to_string();
    for (label, words, want) in [
        (
            "fa_list listed missing -logfile same",
            vec![
                "windowmasker",
                "-mk_counts",
                "-fa_list",
                "true",
                "-in",
                &list_str,
                "-out",
                "d19b.counts",
                "-logfile",
                "d19b-listed-missing.fa",
            ],
            log_refusal("d19b-listed-missing.fa"),
        ),
        (
            "fa_list listed missing -out same",
            vec![
                "windowmasker",
                "-mk_counts",
                "-fa_list",
                "true",
                "-in",
                &list_str,
                "-out",
                "d19b-listed-missing.fa",
            ],
            out_refusal("d19b-listed-missing.fa"),
        ),
        // D19b (item 3): `-infmt blastdb` missing database's `.nin`/`.nal` named by `-logfile` or
        // `-mk_counts -out` is refused by both `validate` and `run`.
        (
            "mk_counts blastdb missing -logfile .nin",
            vec![
                "windowmasker",
                "-mk_counts",
                "-infmt",
                "blastdb",
                "-in",
                "d19b-missing-db",
                "-logfile",
                "d19b-missing-db.nin",
            ],
            log_refusal("d19b-missing-db.nin"),
        ),
        (
            "mk_counts blastdb missing -logfile .nal",
            vec![
                "windowmasker",
                "-mk_counts",
                "-infmt",
                "blastdb",
                "-in",
                "d19b-missing-db",
                "-logfile",
                "d19b-missing-db.nal",
            ],
            log_refusal("d19b-missing-db.nal"),
        ),
        (
            "mk_counts blastdb missing -out .nal",
            vec![
                "windowmasker",
                "-mk_counts",
                "-infmt",
                "blastdb",
                "-in",
                "d19b-missing-db",
                "-out",
                "d19b-missing-db.nal",
            ],
            out_refusal("d19b-missing-db.nal"),
        ),
        (
            "mk_counts blastdb missing -out .nin",
            vec![
                "windowmasker",
                "-mk_counts",
                "-infmt",
                "blastdb",
                "-in",
                "d19b-missing-db",
                "-out",
                "d19b-missing-db.nin",
            ],
            out_refusal("d19b-missing-db.nin"),
        ),
        (
            "ustat blastdb missing -logfile .nal",
            vec![
                "windowmasker",
                "-ustat",
                "d19b-u.counts",
                "-infmt",
                "blastdb",
                "-in",
                "d19b-missing-db",
                "-logfile",
                "d19b-missing-db.nal",
            ],
            log_refusal("d19b-missing-db.nal"),
        ),
    ] {
        assert_eq!(validate(&words), Err(want.clone()), "{label}: validate");
        run(&words).unwrap();
        let calls = emitted();
        assert_eq!(
            calls.last().unwrap(),
            &(STREAM_RESPONSE, b"{\"status\":1}".to_vec()),
            "{label}: status"
        );
        assert_eq!(
            joined(&calls, STREAM_DIAGNOSTICS),
            format!("{want}\n").as_bytes(),
            "{label}: diag"
        );
        assert!(joined(&calls, STREAM_PRINTED).is_empty(), "{label}: stdout");
        assert!(frames(&calls).is_empty(), "{label}: no files");
    }
    // Control for item 1: `-fa_list true` with no `-logfile` stays status 3 (`Read error`).
    let status_3 = (STREAM_RESPONSE, b"{\"status\":3}".to_vec());
    let falist_ctrl = [
        "windowmasker",
        "-mk_counts",
        "-fa_list",
        "true",
        "-in",
        &list_str,
        "-out",
        "d19b.counts",
    ];
    assert_eq!(validate(&falist_ctrl), Ok(()), "fa_list ctrl: validate");
    run(&falist_ctrl).unwrap();
    let calls = emitted();
    assert_eq!(calls.last().unwrap(), &status_3, "fa_list ctrl: status");
    assert!(
        String::from_utf8_lossy(&joined(&calls, STREAM_DIAGNOSTICS)).contains("Read error"),
        "fa_list ctrl: Read error"
    );
    // Listed file in a missing subfolder must NOT make that subfolder present.
    let falist_nosub = [
        "windowmasker",
        "-mk_counts",
        "-fa_list",
        "true",
        "-in",
        &list_sub_str,
        "-logfile",
        "d19b-nosub/run.log",
    ];
    assert_eq!(validate(&falist_nosub), Ok(()), "fa_list nosub: validate");
    run(&falist_nosub).unwrap();
    let calls = emitted();
    assert_eq!(calls.last().unwrap(), &status_3, "fa_list nosub: status");
    assert!(frames(&calls).is_empty(), "fa_list nosub: no log file");
    let _ = std::fs::remove_dir_all(&list_dir);
}

/// The files of `folder` (its regular files, by their names), taken out of it.
fn taken(folder: &std::path::Path) -> std::collections::BTreeMap<String, Vec<u8>> {
    let mut files = std::collections::BTreeMap::new();
    for entry in std::fs::read_dir(folder).unwrap() {
        let path = entry.unwrap().path();
        if path.is_file() {
            let name = path.file_name().unwrap().to_str().unwrap().to_string();
            files.insert(name, std::fs::read(&path).unwrap());
            std::fs::remove_file(&path).unwrap();
        }
    }
    files
}

/// The report of a makeblastdb run without what changes from one run to the next: the digits of
/// its time ("Building a new DB, current time: 12/01/2026 03:19:35", whose second or minute two
/// runs can straddle) and the time it took ("added N sequences in T seconds.").
fn report_masked(report: &[u8]) -> String {
    const TIME: &str = "Building a new DB, current time: ";
    let text = String::from_utf8_lossy(report);
    let mut masked = String::new();
    for line in text.split_inclusive('\n') {
        if let Some(time) = line.strip_prefix(TIME) {
            masked.push_str(TIME);
            masked.extend(
                time.chars()
                    .map(|c| if c.is_ascii_digit() { '#' } else { c }),
            );
        } else if let (Some(at), Some(to)) = (line.find(" sequences in "), line.rfind(" seconds."))
        {
            masked.push_str(&line[..at + " sequences in ".len()]);
            masked.push('#');
            masked.push_str(&line[to..]);
        } else {
            masked.push_str(line);
        }
    }
    masked
}

/// Two reports a second apart (PR #1824's red Web run, 2026-12-01: 03:19:35 and 03:19:36), here
/// across a minute, compare equal masked, and a different word on the time's line still shows.
#[test]
fn a_masked_report_hides_the_build_s_time_and_nothing_else() {
    let at = |time: &str| format!("Building a new DB, current time: {time}\nNew DB name: db\n");
    let first = report_masked(at("12/01/2026 03:19:59").as_bytes());
    assert_eq!(first, report_masked(at("12/01/2026 03:20:00").as_bytes()));
    assert_eq!(
        first,
        "Building a new DB, current time: ##/##/#### ##:##:##\nNew DB name: db\n"
    );
    assert_ne!(
        first,
        report_masked(at("12/01/2026 03:19:59 PM").as_bytes())
    );
}

/// The minute of makeblastdb's report (`Building a new DB, current time: 11/27/2026 13:55:02`),
/// which its dates (the index's, the metadata's) are in.
fn report_minute(report: &[u8]) -> Vec<u8> {
    let text = String::from_utf8_lossy(report);
    text.lines()
        .find_map(|line| line.strip_prefix("Building a new DB, current time: "))
        .map(|time| time.as_bytes()[..time.len().saturating_sub(3)].to_vec())
        .unwrap_or_default()
}

/// A makeblastdb tool run (D-WW4b-1) builds the database as the library's run of the same words on
/// the disk does: the same files and bytes, the same standard output (stream 11) and standard error
/// (stream 3), the exit status 0 on stream 2 last; protein of version 5 with `-parse_seqids` and
/// `-hash_index`, nucleotide of version 4, several volumes (`-max_file_sz`, an alias file), and a
/// folder that the run makes (`-out sub/db`). Each in a folder of the run's working directory
/// (the tests' working directory, web/adapter), where the run writes the files, without a frame
/// of stream 12, and in a folder outside it (the system's temporary folder), whose files come on
/// stream 12 under their names (`/tmp/.../db.pin`), none on the disk there (line NP WW4i,
/// 2026-11-28; abi_v2.md §4). The two runs are made in one minute (the dates of the files; again
/// where the minute changed between them).
#[test]
fn a_makeblastdb_run_builds_the_command_line_s_database() {
    emitted();
    let outside = folder("makeblastdb");
    let inside =
        std::path::PathBuf::from(format!("ww4i-adapter-makeblastdb-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&inside);
    std::fs::create_dir_all(&inside).unwrap();
    for case in [
        &[
            "-in",
            "prot.faa",
            "-dbtype",
            "prot",
            "-parse_seqids",
            "-hash_index",
        ][..],
        &[
            "-in",
            "nucl.fna",
            "-dbtype",
            "nucl",
            "-blastdb_version",
            "4",
        ],
        &[
            "-in",
            "nucl.fna",
            "-dbtype",
            "nucl",
            "-max_file_sz",
            "1000",
            "-parse_seqids",
        ],
        &["-in", "prot.faa", "-dbtype", "prot", "-out", "sub/db"],
    ] {
        for folder in [&inside, &outside] {
            let in_run = folder == &inside;
            let words: Vec<String> = case
                .iter()
                .enumerate()
                .map(
                    |(at, word)| match at.checked_sub(1).map(|before| case[before]) {
                        Some("-in") => fixture(&format!("seqdb/{word}")),
                        Some("-out") => folder.join(word).to_str().unwrap().to_string(),
                        _ => (*word).to_string(),
                    },
                )
                .chain(
                    (!case.contains(&"-out"))
                        .then(|| {
                            [
                                "-out".to_string(),
                                folder.join("db").to_str().unwrap().to_string(),
                            ]
                        })
                        .into_iter()
                        .flatten(),
                )
                .collect();
            let words: Vec<&str> = words.iter().map(String::as_str).collect();
            let place = if case.contains(&"-out") {
                folder.join("sub")
            } else {
                folder.clone()
            };
            let mut attempts = 0;
            loop {
                attempts += 1;
                let (mut stdout, mut stderr) = (Vec::new(), Vec::new());
                losat::api::run_makeblastdb(&words, &mut io::empty(), &mut stdout, &mut stderr)
                    .unwrap();
                let library = taken(&place);
                // The tool's run makes the folder that the library's made.
                if place != *folder {
                    std::fs::remove_dir(&place).unwrap();
                }
                run(&[&["makeblastdb"][..], &words].concat()).unwrap();
                let calls = emitted();
                let printed = joined(&calls, STREAM_PRINTED);
                let handed = files(&frames(&calls));
                let tool = if in_run {
                    assert!(handed.is_empty(), "{case:?}: no frame of stream 12");
                    taken(&place)
                } else {
                    assert!(
                        !place.exists() || taken(&place).is_empty(),
                        "{case:?}: no file there"
                    );
                    let prefix = format!("{}/", place.to_str().unwrap());
                    handed
                        .into_iter()
                        .map(|(name, bytes)| {
                            let name = String::from_utf8(name).unwrap();
                            let name = name
                                .strip_prefix(&prefix)
                                .unwrap_or_else(|| panic!("{case:?}: {name} is not in {prefix}"));
                            (name.to_string(), bytes)
                        })
                        .collect()
                };
                if report_minute(&printed) != report_minute(&stdout) && attempts < 2 {
                    continue;
                }
                assert_eq!(
                    calls.last().unwrap(),
                    &(STREAM_RESPONSE, b"{\"status\":0}".to_vec()),
                    "{case:?} {folder:?}"
                );
                assert!(!library.is_empty(), "{case:?}");
                assert_eq!(
                    library.keys().collect::<Vec<_>>(),
                    tool.keys().collect::<Vec<_>>(),
                    "{case:?} {folder:?}"
                );
                for (name, bytes) in &library {
                    assert!(
                        tool[name] == *bytes,
                        "{case:?} {folder:?}: the bytes of {name}"
                    );
                }
                assert_eq!(
                    report_masked(&printed),
                    report_masked(&stdout),
                    "{case:?} {folder:?}: stream 11"
                );
                assert_eq!(
                    joined(&calls, STREAM_DIAGNOSTICS),
                    stderr,
                    "{case:?} {folder:?}: stream 3"
                );
                break;
            }
        }
    }
    std::fs::remove_dir_all(&inside).unwrap();
    std::fs::remove_dir_all(&outside).unwrap();
}

/// A makeblastdb tool run prints and fails as the command line: the help and NCBI's XML of
/// `-xmlhelp` on stream 11 with the exit status 0, the version, an argument error of NCBI's reader
/// (no `-dbtype`: its usage and error on stream 3, the exit status 1), an input that is missing
/// and mask data that is not mask data (an options error, 1; observed with the command line,
/// 2026-11-27), as the library's run of the same words writes them (but the digits of the
/// build's time, `report_masked`).
#[test]
fn a_makeblastdb_run_prints_and_fails_as_the_command_line() {
    emitted();
    let folder = folder("makeblastdb-fail");
    let out = folder.join("db");
    let out = out.to_str().unwrap();
    let prot = fixture("seqdb/prot.faa");
    let missing = folder.join("missing.faa");
    let missing = missing.to_str().unwrap();
    let garbage = folder.join("garbage.asnb");
    std::fs::write(&garbage, b"not mask data\n").unwrap();
    let garbage = garbage.to_str().unwrap();
    for (words, status) in [
        (&["-h"][..], 0),
        (&["-help"], 0),
        (&["-version"], 0),
        (&["-in", &prot, "-out", out], 1),
        (&["-in", missing, "-dbtype", "prot", "-out", out], 1),
        (
            &[
                "-in",
                &prot,
                "-dbtype",
                "prot",
                "-out",
                out,
                "-mask_data",
                garbage,
            ],
            1,
        ),
    ] {
        run(&[&["makeblastdb"][..], words].concat()).unwrap();
        let calls = emitted();
        let (mut stdout, mut stderr) = (Vec::new(), Vec::new());
        let result = losat::api::run_makeblastdb(words, &mut io::empty(), &mut stdout, &mut stderr);
        assert_eq!(result.is_ok(), status == 0, "{words:?}: {result:?}");
        assert_eq!(
            calls.last().unwrap(),
            &(
                STREAM_RESPONSE,
                format!("{{\"status\":{status}}}").into_bytes()
            ),
            "{words:?}: {}",
            String::from_utf8_lossy(&stderr)
        );
        // The -mask_data case prints the build's time before it fails; the two runs can be a
        // second apart.
        assert_eq!(
            report_masked(&joined(&calls, STREAM_PRINTED)),
            report_masked(&stdout),
            "{words:?}"
        );
        assert_eq!(
            report_masked(&joined(&calls, STREAM_DIAGNOSTICS)),
            report_masked(&stderr),
            "{words:?}"
        );
        let _ = taken(&folder);
        std::fs::write(folder.join("garbage.asnb"), b"not mask data\n").unwrap();
    }
    run(&["makeblastdb", "-xmlhelp"]).unwrap();
    let calls = emitted();
    let xml = joined(&calls, STREAM_PRINTED);
    assert!(
        xml.starts_with(b"<?xml"),
        "{}",
        String::from_utf8_lossy(&xml)
    );
    assert!(String::from_utf8_lossy(&xml).contains("makeblastdb"));
    assert_eq!(
        calls.last().unwrap(),
        &(STREAM_RESPONSE, b"{\"status\":0}".to_vec())
    );
    // The library refuses -xmlhelp, whose XML only the command line and LOSAT Web write.
    let (mut stdout, mut stderr) = (Vec::new(), Vec::new());
    assert!(
        losat::api::run_makeblastdb(&["-xmlhelp"], &mut io::empty(), &mut stdout, &mut stderr)
            .is_err()
    );
    std::fs::remove_dir_all(&folder).unwrap();
}

/// The check of a makeblastdb argv (D-WW4b-3): what the library's run checks before the build
/// passes (a missing input, which the build reads, too), the others are refused with the
/// library's standard error, without the last line end; nothing is emitted and no file is made,
/// the file of `-logfile` included, whose text follows the standard error in the message.
#[test]
fn a_makeblastdb_argv_is_checked_as_the_command_line_checks_it() {
    emitted();
    let folder = folder("makeblastdb-check");
    let out = folder.join("db");
    let out = out.to_str().unwrap();
    let log = folder.join("run.log");
    let log = log.to_str().unwrap();
    let prot = fixture("seqdb/prot.faa");
    for passed in [
        &["-in", &prot, "-dbtype", "prot", "-out", out][..],
        &["-in", "missing.faa", "-dbtype", "prot", "-out", out],
        &[
            "-in", &prot, "-dbtype", "prot", "-out", out, "-logfile", log,
        ],
        &["-h"],
        &["-xmlhelp"],
        &["-version"],
    ] {
        let words = [&["makeblastdb"][..], passed].concat();
        assert_eq!(validate(&words), Ok(()), "{passed:?}");
    }
    for refused in [
        &["-in", &prot, "-out", out][..],
        &["-in", &prot, "-dbtype", "prot", "-nosuchoption"],
        &["-in", &prot, "-dbtype", "nope"],
        &["-in", &prot, "-out", out, "-logfile", log],
    ] {
        let words = [&["makeblastdb"][..], refused].concat();
        let error = validate(&words).unwrap_err();
        assert!(!error.ends_with('\n'), "{refused:?}");
        assert!(taken(&folder).is_empty(), "{refused:?}: no file");
        let (mut stdout, mut stderr) = (Vec::new(), Vec::new());
        let failed =
            losat::api::run_makeblastdb(refused, &mut io::empty(), &mut stdout, &mut stderr);
        assert!(failed.is_err(), "{refused:?}");
        let mut written = stderr.clone();
        if refused.contains(&"-logfile") {
            written.extend_from_slice(&std::fs::read(log).unwrap());
        }
        assert_eq!(format!("{error}\n").as_bytes(), written, "{refused:?}");
        let _ = taken(&folder);
    }
    assert!(emitted().is_empty());
    std::fs::remove_dir_all(&folder).unwrap();
}

/// A case of `assert_makeblastdb_check_refusal`.
struct MakeblastdbRefusal<'a> {
    words: &'a [&'a str],
    /// The run's folder, which neither the check nor the run fills.
    folder: &'a std::path::Path,
    /// The file of the diagnostics that the run may make in the working directory.
    made: &'a std::path::Path,
    /// The run's response, else any but `{"status":0}`.
    exact_status: Option<&'a [u8]>,
    /// Whether the run makes `made`, else either.
    expect_log_file: Option<bool>,
    /// A part of the check's refusal.
    expected_text: &'a str,
    label: &'a str,
}

/// Shared assertion for `makeblastdb` check-vs-run refusal parity (WW4f): `validate` refuses with
/// `expected_text` without making any file, `run` exits non-zero (matching `exact_status` when
/// given) with no output files and writes the same diagnostics (plus `made` if opened).
fn assert_makeblastdb_check_refusal(case: MakeblastdbRefusal<'_>) {
    let MakeblastdbRefusal {
        words,
        folder,
        made,
        exact_status,
        expect_log_file,
        expected_text,
        label,
    } = case;
    let _ = std::fs::remove_file(made);
    let error = validate(words).unwrap_err();
    assert!(error.contains(expected_text), "{label}: {error}");
    assert!(
        taken(folder).is_empty() && !made.exists(),
        "{label}: no file at the check"
    );
    run(words).unwrap();
    let calls = emitted();
    if let Some(status) = exact_status {
        assert_eq!(
            calls.last().unwrap(),
            &(STREAM_RESPONSE, status.to_vec()),
            "{label}"
        );
    } else {
        assert_ne!(
            calls.last().unwrap(),
            &(STREAM_RESPONSE, b"{\"status\":0}".to_vec()),
            "{label}"
        );
    }
    assert!(frames(&calls).is_empty(), "{label}: no file of the run's");
    let mut written = joined(&calls, STREAM_DIAGNOSTICS);
    let diagnostics = std::fs::read(made).ok();
    let _ = std::fs::remove_file(made);
    if let Some(expected_file) = expect_log_file {
        assert_eq!(
            diagnostics.is_some(),
            expected_file,
            "{label}: the file of the diagnostics"
        );
    }
    written.extend(diagnostics.unwrap_or_default());
    assert_eq!(format!("{error}\n").into_bytes(), written, "{label}");
    assert!(taken(folder).is_empty(), "{label}: no file at the run");
}

/// Line NP WW4f (2026-11-28): the check of makeblastdb takes the build's steps up to the log's
/// opening of `-logfile`, which it resolves as the run's opening does without opening it: a log
/// that does not open (in a folder that the run's directory does not have, also before `..`;
/// through a file; ending in `/`; a folder; `.`) is NCBI's `File is not accessible`, after the
/// checks of the database's name (a name with a space comes first), with what the run writes for
/// it: its standard error, then the file of the diagnostics, which only a name ending in `/` makes
/// (NCBI's diagnostics open it without the `/`, in the run's directory: the native rows
/// `makeblastdb.logfile.c_trailing_slash`), and which the check keeps in memory. Before WW4f the
/// check passed them all and the run failed.
#[test]
fn a_makeblastdb_check_ends_where_the_run_opens_its_log() {
    emitted();
    // The file of the diagnostics of `-logfile ww4f-mk.log/`: the adapter's makeblastdb writes the
    // files of its working directory (this test's) through the file system.
    let made = std::path::Path::new("ww4f-mk.log");
    let folder = folder("makeblastdb-ww4f");
    let db = folder.join("db");
    let db = db.to_str().unwrap();
    let prot = fixture("seqdb/prot.faa");
    for (log, out) in [
        ("ww4f-nosub/mk.log", db),
        ("ww4f-nosub/../mk.log", db),
        ("Cargo.toml/../mk.log", db),
        ("Cargo.toml/mk.log", db),
        ("ww4f-mk.log/", db),
        ("src", db),
        (".", db),
        ("ww4f-nosub/mk.log", "my db"),
    ] {
        let words = [
            "makeblastdb",
            "-in",
            &prot,
            "-dbtype",
            "prot",
            "-out",
            out,
            "-logfile",
            log,
        ];
        let first = if out == "my db" {
            "Please provide a database name using -out".to_string()
        } else {
            format!("Argument \"logfile\". File is not accessible:  `{log}'")
        };
        assert_makeblastdb_check_refusal(MakeblastdbRefusal {
            words: &words,
            folder: &folder,
            made,
            exact_status: Some(b"{\"status\":1}"),
            expect_log_file: Some(log.ends_with('/')),
            expected_text: &first,
            label: &format!("{log} {out}"),
        });
    }
    std::fs::remove_dir_all(&folder).unwrap();
}

/// Review R0 of WW4f, N5: the check of makeblastdb takes the build's checks of the database's name
/// and title (`database_names`) with the run's error, before the log's opening (also of a log that
/// does not open): an input database without `-title` that is missing (the build reads its title
/// first), one input database named as the database, `-randomize` without `-input_type blastdb`,
/// and the title `-`. Neither the check nor the run makes a file.
#[test]
fn a_makeblastdb_check_takes_the_build_s_name_checks() {
    emitted();
    let made = std::path::Path::new("ww4f-names.log");
    let dir = folder("makeblastdb-names");
    let db = dir.join("db");
    let db = db.to_str().unwrap();
    let prot = fixture("seqdb/prot.faa");
    let blastdb = ["-input_type", "blastdb", "-dbtype", "prot"];
    let cases: [(Vec<&str>, &str); 4] = [
        (
            [&["-in", "ww4f-missing-db", "-out", db][..], &blastdb].concat(),
            "No alias or index file found for protein database [ww4f-missing-db]",
        ),
        (
            [&["-in", "ww4f-db", "-out", "ww4f-db"][..], &blastdb].concat(),
            "Cannot create a BLAST database from an existing one without changing the output name",
        ),
        (
            vec!["-in", &prot, "-dbtype", "prot", "-randomize", "-out", db],
            "Option randomize is only applicable to blastdb input type",
        ),
        (
            vec!["-in", &prot, "-dbtype", "prot", "-title", "-", "-out", db],
            "Please provide a title using -title",
        ),
    ];
    for (argv, first) in &cases {
        for log in [
            &[][..],
            &["-logfile", "ww4f-nosub/mk.log"],
            &["-logfile", "ww4f-names.log"],
        ] {
            let words = [&["makeblastdb"][..], argv, log].concat();
            assert_makeblastdb_check_refusal(MakeblastdbRefusal {
                words: &words,
                folder: &dir,
                made,
                exact_status: None,
                expect_log_file: None,
                expected_text: first,
                label: &format!("{words:?}"),
            });
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The `-logfile` of a makeblastdb tool run follows the device model of docs/web/abi_v2.md §4
/// (line NP WW4b1 R2, finding 1, 2026-11-28), as the command line writes the log of the library's
/// run on the disk (`mk.log`): `/dev/stdout` puts it on stream 11 and `/dev/stderr` on stream 3,
/// each line as it is written; the null device loses it; `/dev/full` fails its writes as the
/// system's (the library's run of `-logfile /dev/full`), and the run ends with exit status 6; a
/// file outside the working directory is a file of stream 12 under its name, with the log's
/// bytes, and nothing is written there.
#[test]
fn a_makeblastdb_log_goes_where_the_command_line_writes_it() {
    emitted();
    let folder = folder("makeblastdb-log");
    // The database in a folder of the run's working directory (web/adapter), whose files the run
    // writes there (a database outside it comes on stream 12, too: line NP WW4i).
    let inside = format!("ww4i-adapter-makeblastdb-log-{}", std::process::id());
    let _ = std::fs::remove_dir_all(&inside);
    std::fs::create_dir_all(&inside).unwrap();
    let out = format!("{inside}/db");
    let out = out.as_str();
    let file = folder.join("mk.log");
    let prot = fixture("seqdb/prot.faa");
    let words = |log: &str| -> Vec<String> {
        [
            "-in", &prot, "-dbtype", "prot", "-out", out, "-logfile", log,
        ]
        .iter()
        .map(|word| word.to_string())
        .collect()
    };
    // Each run makes its database in an empty folder: no run deletes the one before (`Deleted
    // existing ... BLAST database` in its log).
    let emptied = || drop(taken(std::path::Path::new(&inside)));
    let library = |log: &str| {
        emptied();
        let words = words(log);
        let words: Vec<&str> = words.iter().map(String::as_str).collect();
        let (mut stdout, mut stderr) = (Vec::new(), Vec::new());
        let result =
            losat::api::run_makeblastdb(&words, &mut io::empty(), &mut stdout, &mut stderr);
        (result.is_ok(), stdout, stderr)
    };
    let tool = |log: &str| {
        emptied();
        let words = words(log);
        let words: Vec<&str> = words.iter().map(String::as_str).collect();
        run(&[&["makeblastdb"][..], &words].concat()).unwrap();
        emitted()
    };
    let (ok, stdout, stderr) = library(file.to_str().unwrap());
    assert!(ok);
    let log = taken(&folder).remove("mk.log").unwrap();
    assert!(String::from_utf8_lossy(&log).contains("Adding sequences from FASTA"));
    let status = |calls: &[(u32, Vec<u8>)]| calls.last().unwrap().clone();
    let succeeded = (STREAM_RESPONSE, b"{\"status\":0}".to_vec());
    let outside = format!("/tmp/ww4b1-r2-adapter-{}.log", std::process::id());
    for (name, printed, diagnostics) in [
        (
            "/dev/stdout",
            report_masked(&[&stdout[..], &log].concat()),
            report_masked(&stderr),
        ),
        (
            "/dev/stderr",
            report_masked(&stdout),
            report_masked(&[&stderr[..], &log].concat()),
        ),
        ("/dev/null", report_masked(&stdout), report_masked(&stderr)),
        (&outside, report_masked(&stdout), report_masked(&stderr)),
    ] {
        let calls = tool(name);
        assert_eq!(status(&calls), succeeded, "{name}");
        assert_eq!(
            report_masked(&joined(&calls, STREAM_PRINTED)),
            printed,
            "{name}: stream 11"
        );
        assert_eq!(
            report_masked(&joined(&calls, STREAM_DIAGNOSTICS)),
            diagnostics,
            "{name}: stream 3"
        );
        let files = files(&frames(&calls));
        if name == outside {
            assert_eq!(files.len(), 1, "{name}");
            assert_eq!(files[0].0, name.as_bytes());
            assert_eq!(
                report_masked(&files[0].1),
                report_masked(&log),
                "{name}: stream 12"
            );
            assert!(
                !std::path::Path::new(name).exists(),
                "{name}: not on the disk"
            );
        } else {
            assert!(files.is_empty(), "{name}: no frame of stream 12");
        }
        assert!(!taken(&folder).contains_key("mk.log"));
    }
    // The failed write of the log ends the run with exit status 6, as the command line's run ends.
    let (ok, stdout, stderr) = library("/dev/full");
    assert!(!ok, "/dev/full: the library's run fails");
    let calls = tool("/dev/full");
    assert_eq!(
        status(&calls),
        (STREAM_RESPONSE, b"{\"status\":6}".to_vec()),
        "/dev/full"
    );
    assert_eq!(
        joined(&calls, STREAM_PRINTED),
        stdout,
        "/dev/full: stream 11"
    );
    assert_eq!(
        joined(&calls, STREAM_DIAGNOSTICS),
        stderr,
        "/dev/full: stream 3"
    );
    assert!(frames(&calls).is_empty());
    std::fs::remove_dir_all(&folder).unwrap();
    std::fs::remove_dir_all(&inside).unwrap();
}

/// A check of makeblastdb's words whose `-logfile` does not open (a name in a folder that the
/// working directory does not have, a folder: `src` of the adapter's directory, the tests'
/// working directory) refuses them with what the library's run writes, where the messages stay on
/// the standard error (line NP WW4b1 R2, finding 2, 2026-11-28; the check chose a file in memory
/// before, whose text differed), and makes nothing.
#[test]
fn a_makeblastdb_check_leaves_an_unopened_log_s_messages_on_the_standard_error() {
    emitted();
    let prot = fixture("seqdb/prot.faa");
    for log in ["ww4b1-r2-nodir/mk.log", "src", "src/"] {
        let refused = ["-in", &prot, "-logfile", log];
        let error = validate(&[&["makeblastdb"][..], &refused].concat()).unwrap_err();
        let (mut stdout, mut stderr) = (Vec::new(), Vec::new());
        let failed =
            losat::api::run_makeblastdb(&refused, &mut io::empty(), &mut stdout, &mut stderr);
        assert!(failed.is_err(), "{log}");
        assert!(stdout.is_empty(), "{log}");
        assert_eq!(format!("{error}\n").as_bytes(), stderr, "{log}");
    }
    assert!(!std::path::Path::new("ww4b1-r2-nodir").exists());
    assert!(std::path::Path::new("src").is_dir());
    assert!(emitted().is_empty());
}

/// A makeblastdb tool run whose database the model puts outside the run's working directory, in a
/// folder where the model's user makes files (line NP WW4i, 2026-11-28; before, `-out ../db` and
/// `-out /tmp/x/db` were written on the host's disk as typed, where LOSAT Web's host refuses them,
/// "You do not have write permissions on '..'" and "Failed to create directory 'x'", while the
/// command line writes the database): above it (`../`), through a folder of the run's
/// (`src/../../`, `src` of the tests' working directory, web/adapter), and in a folder of the
/// system's temporary folder that the command line makes (`<tmp>/nosub/`), of one and of several
/// volumes, with a log beside it. The check passes the words; the database's files and the log
/// come on stream 12 under the names that the command line's files have (`../db.pin`), with the
/// bytes of the library's database of the same name on the disk, and nothing is written there;
/// the standard output (with the database's name in the run, `New DB name:`) and error and the
/// exit status 0 are the library's. The two runs are made in one minute (again where the minute
/// changed between them).
#[test]
fn a_makeblastdb_database_outside_the_run_s_directory_comes_on_stream_12() {
    emitted();
    let folder = folder("makeblastdb-outside");
    let library_folder = folder.to_str().unwrap().to_string();
    let pid = std::process::id();
    let above = std::env::current_dir().unwrap();
    let above = above.parent().unwrap().to_str().unwrap().to_string();
    let nosub = format!("{library_folder}/nosub");
    let prot = fixture("seqdb/prot.faa");
    let nucl = fixture("seqdb/nucl.fna");
    // The folder as the tool's words name it, as stream 12 names its files and as the report shows
    // it; the input and the other words; whether a log goes beside the database.
    let nosub_folder = format!("{nosub}/");
    type Case<'a> = (&'a str, &'a str, &'a str, &'a str, &'a [&'a str], bool);
    let cases: [Case<'_>; 4] = [
        ("../", "../", &above, &prot, &["-dbtype", "prot"], false),
        (
            "src/../../",
            "../",
            &above,
            &nucl,
            &["-dbtype", "nucl", "-blastdb_version", "4"],
            false,
        ),
        (
            "../",
            "../",
            &above,
            &nucl,
            &["-dbtype", "nucl", "-max_file_sz", "1000", "-parse_seqids"],
            true,
        ),
        (
            &nosub_folder,
            &nosub_folder,
            &nosub,
            &prot,
            &["-dbtype", "prot", "-parse_seqids", "-hash_index"],
            true,
        ),
    ];
    for (n, (typed, named, shown, input, extra, log)) in cases.into_iter().enumerate() {
        let base = format!("ww4i-adapter-{n}-{pid}");
        let words = |at: &str| -> Vec<String> {
            let mut words = vec!["-in".to_string(), input.to_string()];
            words.extend(extra.iter().map(|word| word.to_string()));
            words.extend(["-out".to_string(), format!("{at}{base}")]);
            if log {
                words.extend(["-logfile".to_string(), format!("{at}{base}.log")]);
            }
            words
        };
        let (library_words, tool_words) = (words(&format!("{library_folder}/")), words(typed));
        let library_words: Vec<&str> = library_words.iter().map(String::as_str).collect();
        let tool_words: Vec<&str> = [
            &["makeblastdb"][..],
            &tool_words.iter().map(String::as_str).collect::<Vec<_>>(),
        ]
        .concat();
        let label = format!("{:?}", &tool_words[1..]);
        assert_eq!(validate(&tool_words), Ok(()), "{label}: validate");
        let shown_name = |bytes: &[u8]| {
            String::from_utf8_lossy(bytes)
                .replace(&format!("{library_folder}/"), &format!("{shown}/"))
                .into_bytes()
        };
        let mut attempts = 0;
        loop {
            attempts += 1;
            let (mut stdout, mut stderr) = (Vec::new(), Vec::new());
            losat::api::run_makeblastdb(&library_words, &mut io::empty(), &mut stdout, &mut stderr)
                .unwrap();
            let library = taken(&folder);
            run(&tool_words).unwrap();
            let calls = emitted();
            let printed = joined(&calls, STREAM_PRINTED);
            if report_minute(&printed) != report_minute(&stdout) && attempts < 2 {
                continue;
            }
            assert_eq!(
                calls.last().unwrap(),
                &(STREAM_RESPONSE, b"{\"status\":0}".to_vec()),
                "{label}: {}",
                String::from_utf8_lossy(&joined(&calls, STREAM_DIAGNOSTICS))
            );
            let tool: std::collections::BTreeMap<String, Vec<u8>> = files(&frames(&calls))
                .into_iter()
                .map(|(name, bytes)| {
                    let name = String::from_utf8(name).unwrap();
                    let file = name
                        .strip_prefix(named)
                        .unwrap_or_else(|| panic!("{label}: {name} is not in {named}"));
                    assert!(
                        !std::path::Path::new(&name).exists(),
                        "{label}: {name} is not on the disk"
                    );
                    (file.to_string(), bytes)
                })
                .collect();
            assert!(library.len() >= 4, "{label}: {:?}", library.keys());
            assert_eq!(
                library.keys().collect::<Vec<_>>(),
                tool.keys().collect::<Vec<_>>(),
                "{label}: the files of stream 12"
            );
            for (name, bytes) in &library {
                if name.ends_with(".log") {
                    assert_eq!(
                        report_masked(&tool[name]),
                        report_masked(&shown_name(bytes)),
                        "{label}: the log"
                    );
                } else {
                    assert!(tool[name] == *bytes, "{label}: the bytes of {name}");
                }
            }
            assert_eq!(
                report_masked(&printed),
                report_masked(&shown_name(&stdout)),
                "{label}: stream 11"
            );
            assert_eq!(
                joined(&calls, STREAM_DIAGNOSTICS),
                stderr,
                "{label}: stream 3"
            );
            assert!(
                !std::path::Path::new(&nosub).exists(),
                "{label}: no folder made"
            );
            break;
        }
    }
    std::fs::remove_dir_all(&folder).unwrap();
}

/// A relocated makeblastdb whose 252-byte name exceeds Linux `NAME_MAX` when its extension is
/// added fails as the command line: v4 reports NCBI's `m_OutputDbName` rather than the host's
/// `/outside` folder, and v5 reports LMDB's `File name too long` (PR #1737 R2).
#[test]
fn a_relocated_makeblastdb_long_name_names_output_dbname_not_host_outside() {
    emitted();
    let nucl = fixture("seqdb/nucl.fna");
    let cwd = std::env::current_dir().unwrap();
    let above = cwd.parent().unwrap().to_str().unwrap().to_string();
    let long = "A".repeat(252);
    let out = format!("../{long}");

    run(&[
        "makeblastdb",
        "-in",
        &nucl,
        "-dbtype",
        "nucl",
        "-blastdb_version",
        "4",
        "-out",
        &out,
    ])
    .unwrap();
    let calls = emitted();
    assert_eq!(
        calls.last().unwrap(),
        &(STREAM_RESPONSE, b"{\"status\":2}".to_vec())
    );
    let stderr_v4 = String::from_utf8_lossy(&joined(&calls, STREAM_DIAGNOSTICS)).into_owned();
    assert!(
        stderr_v4.contains(&format!(
            "No alias or index file found for nucleotide database [{above}/{long}]"
        )),
        "v4 stderr should name output_dbname, got: {stderr_v4}"
    );
    assert!(
        !stderr_v4.contains("losat-web-outside") && !stderr_v4.contains("/outside/"),
        "v4 stderr leaked host outside path: {stderr_v4}"
    );
    assert!(files(&frames(&calls)).is_empty());

    run(&[
        "makeblastdb",
        "-in",
        &nucl,
        "-dbtype",
        "nucl",
        "-blastdb_version",
        "5",
        "-out",
        &out,
    ])
    .unwrap();
    let calls = emitted();
    // Multi-sequence input opens LMDB when publishing the first sequence (exit 2, database error).
    assert_eq!(
        calls.last().unwrap(),
        &(STREAM_RESPONSE, b"{\"status\":2}".to_vec())
    );
    assert_eq!(
        String::from_utf8_lossy(&joined(&calls, STREAM_DIAGNOSTICS)),
        "LOSAT database error: LMDB runtime error: mdb_env_open: File name too long\n"
    );
    assert!(files(&frames(&calls)).is_empty());
}

/// A relocated makeblastdb whose NCBI absolute path + extension reaches Linux `PATH_MAX` (4096)
/// fails as the command line even though the host's `/outside/N/` folder is short (PR #1737 R3 ①').
#[test]
fn a_relocated_makeblastdb_path_max_fails_as_cli() {
    emitted();
    let nucl = fixture("seqdb/nucl.fna");
    let cwd = std::env::current_dir().unwrap();
    let above = cwd.parent().unwrap().to_str().unwrap().to_string();
    let dirs = format!(
        "{}{}/",
        format!("{}/", "A".repeat(250)).repeat(15),
        "C".repeat(200)
    );
    let name_len = 4093 - above.len() - 1 - dirs.len();
    let rel_x = format!("{dirs}{}", "n".repeat(name_len));
    let out = format!("../{rel_x}");
    assert_eq!(above.len() + 1 + rel_x.len(), 4093);

    run(&[
        "makeblastdb",
        "-in",
        &nucl,
        "-dbtype",
        "nucl",
        "-blastdb_version",
        "4",
        "-out",
        &out,
    ])
    .unwrap();
    let calls = emitted();
    assert_eq!(
        calls.last().unwrap(),
        &(STREAM_RESPONSE, b"{\"status\":2}".to_vec())
    );
    let stderr_v4 = String::from_utf8_lossy(&joined(&calls, STREAM_DIAGNOSTICS)).into_owned();
    assert!(
        stderr_v4.contains(&format!(
            "No alias or index file found for nucleotide database [{above}/{rel_x}]"
        )),
        "v4 stderr should name output_dbname, got: {stderr_v4}"
    );
    assert!(
        !stderr_v4.contains("losat-web-outside") && !stderr_v4.contains("/outside/"),
        "v4 stderr leaked host outside path: {stderr_v4}"
    );
    assert!(files(&frames(&calls)).is_empty());

    run(&[
        "makeblastdb",
        "-in",
        &nucl,
        "-dbtype",
        "nucl",
        "-blastdb_version",
        "5",
        "-out",
        &out,
    ])
    .unwrap();
    let calls = emitted();
    assert_eq!(
        calls.last().unwrap(),
        &(STREAM_RESPONSE, b"{\"status\":2}".to_vec())
    );
    assert_eq!(
        String::from_utf8_lossy(&joined(&calls, STREAM_DIAGNOSTICS)),
        "LOSAT database error: LMDB runtime error: mdb_env_open: File name too long\n"
    );
    assert!(files(&frames(&calls)).is_empty());
}

/// A relocated multi-volume makeblastdb whose 249-byte name lets `<name>.nal` (253 bytes) be
/// created while `<name>.00.nin` (256 bytes) exceeds `NAME_MAX` reports NCBI's `m_OutputDbName` in
/// the missing-volume alias diagnostic rather than the host's outside folder (PR #1737 R3 ②').
#[test]
fn a_relocated_multivolume_long_name_alias_error_names_output_dbname() {
    emitted();
    let ns = format!(
        "{}/../../LOSAT/tests/dropin_corpus/ns.fna",
        std::env::current_dir().unwrap().display()
    );
    let cwd = std::env::current_dir().unwrap();
    let above = cwd.parent().unwrap().to_str().unwrap().to_string();
    let long = "A".repeat(249);
    let out = format!("../{long}");

    run(&[
        "makeblastdb",
        "-in",
        &ns,
        "-dbtype",
        "nucl",
        "-parse_seqids",
        "-blastdb_version",
        "4",
        "-max_file_sz",
        "4000",
        "-out",
        &out,
    ])
    .unwrap();
    let calls = emitted();
    assert_eq!(
        calls.last().unwrap(),
        &(STREAM_RESPONSE, b"{\"status\":2}".to_vec())
    );
    let stderr_v4 = String::from_utf8_lossy(&joined(&calls, STREAM_DIAGNOSTICS)).into_owned();
    assert_eq!(
        stderr_v4,
        format!(
            "LOSAT database error: Could not find volume or alias file ({long}.00) referenced in alias file ({above}/{long}).\n"
        )
    );
    let emitted_files = files(&frames(&calls));
    assert_eq!(emitted_files.len(), 1);
    assert_eq!(emitted_files[0].0, format!("../{long}.nal").into_bytes());

    run(&[
        "makeblastdb",
        "-in",
        &ns,
        "-dbtype",
        "nucl",
        "-parse_seqids",
        "-blastdb_version",
        "5",
        "-max_file_sz",
        "4000",
        "-out",
        &out,
    ])
    .unwrap();
    let calls = emitted();
    assert_eq!(
        calls.last().unwrap(),
        &(STREAM_RESPONSE, b"{\"status\":2}".to_vec())
    );
    assert_eq!(
        String::from_utf8_lossy(&joined(&calls, STREAM_DIAGNOSTICS)),
        "LOSAT database error: LMDB runtime error: mdb_env_open: File name too long\n"
    );
    assert!(files(&frames(&calls)).is_empty());
}

/// A makeblastdb tool run whose database's folder the system does not reach or the user cannot
/// write fails as the command line (line NP WW4i, 2026-11-28; the model's Linux, abi_v2.md §4): a
/// name through a folder that the run's directory does not have (`nodir/../db`) or through a
/// file (`Cargo.toml/../db`, in the tests' working directory) with "You do not have write
/// permissions on '..'", as the library's run of the same words on the disk; a folder of root's
/// that the system has (`/proc`) with that message for it; one that it does not have and the
/// user cannot make (`/work`, `/etc/<x>`) with "Failed to create directory"; the exit status 255.
/// The check passes the words (the command line's run fails after it starts), and no file is
/// made.
#[test]
fn a_makeblastdb_database_where_the_user_cannot_write_fails_as_the_command_line() {
    emitted();
    let prot = fixture("seqdb/prot.faa");
    let pid = std::process::id();
    let nodir = format!("ww4i-nodir-{pid}/../ww4i-db-{pid}");
    let through_file = format!("Cargo.toml/../ww4i-db-{pid}");
    let etc = format!("/etc/ww4i-{pid}/db");
    let etc_message = format!("Failed to create directory 'ww4i-{pid}'");
    let cases: [(&str, &str); 5] = [
        (&nodir, "You do not have write permissions on '..'"),
        (&through_file, "You do not have write permissions on '..'"),
        ("/proc/db", "You do not have write permissions on 'proc'"),
        ("/work/db", "Failed to create directory 'work'"),
        (&etc, &etc_message),
    ];
    for (out, message) in cases {
        let words = ["-in", &prot, "-dbtype", "prot", "-out", out];
        let tool_words = [&["makeblastdb"][..], &words].concat();
        assert_eq!(validate(&tool_words), Ok(()), "{out}: validate");
        run(&tool_words).unwrap();
        let calls = emitted();
        assert_eq!(
            calls.last().unwrap(),
            &(STREAM_RESPONSE, b"{\"status\":255}".to_vec()),
            "{out}"
        );
        assert_eq!(
            String::from_utf8_lossy(&joined(&calls, STREAM_DIAGNOSTICS)),
            format!("Error: {message}\n\n"),
            "{out}: stream 3"
        );
        assert!(
            joined(&calls, STREAM_PRINTED).is_empty(),
            "{out}: stream 11"
        );
        assert!(frames(&calls).is_empty(), "{out}: no frame of stream 12");
        if !out.starts_with('/') {
            let (mut stdout, mut stderr) = (Vec::new(), Vec::new());
            let result =
                losat::api::run_makeblastdb(&words, &mut io::empty(), &mut stdout, &mut stderr);
            assert!(result.is_err(), "{out}: the library's run");
            assert!(stdout.is_empty(), "{out}: the library's standard output");
            assert_eq!(
                String::from_utf8_lossy(&stderr),
                format!("Error: {message}\n\n"),
                "{out}: the library's standard error"
            );
        }
    }
    assert!(!std::path::Path::new(&format!("ww4i-nodir-{pid}")).exists());
    assert!(!std::path::Path::new(&format!("../ww4i-db-{pid}.pin")).exists());
    assert!(!std::path::Path::new(&format!("ww4i-db-{pid}.pin")).exists());
}

#[test]
fn blast_formatter_matches_library_for_subject_and_db_archives() {
    fn run_bf_oracle(words: &[&str]) -> (i32, Vec<u8>, Vec<u8>) {
        let mut out = Vec::new();
        let mut err = Vec::new();
        let status = losat::web_adapter::run_blast_formatter(
            words,
            &RunFiles::Disk,
            &mut io::empty(),
            &mut out,
            &mut err,
        );
        (status, out, err)
    }

    let dir = folder("bf_basic");
    let bf_dir = format!(
        "{}/../../LOSAT/tests/blast_formatter",
        env!("CARGO_MANIFEST_DIR")
    );
    let bn = format!("{bf_dir}/in/bn.asn");
    let batch = format!("{bf_dir}/in/batch.asn");
    // An archive of queries given as locations (NCBI BLAST+ reads them from its servers): the
    // structured formats (5, 13 to 16) refuse it.
    let located = format!("{bf_dir}/in/pdq_acc.asn");

    for (label, words) in [
        (
            "subject outfmt 8 stdout",
            vec!["-archive", &bn, "-outfmt", "8"],
        ),
        (
            "subject outfmt 9 stdout",
            vec!["-archive", &bn, "-outfmt", "9"],
        ),
        (
            "subject outfmt 12 stdout",
            vec!["-archive", &bn, "-outfmt", "12"],
        ),
        (
            "subject outfmt 6 stdout",
            vec!["-archive", &bn, "-outfmt", "6"],
        ),
        (
            "batch outfmt 8 stdout",
            vec!["-archive", &batch, "-outfmt", "8"],
        ),
        (
            "max_target_seqs",
            vec!["-archive", &bn, "-outfmt", "8", "-max_target_seqs", "1"],
        ),
        ("help", vec!["-h"]),
        ("xmlhelp", vec!["-xmlhelp"]),
        ("version", vec!["-version"]),
        ("rid refusal", vec!["-rid", "ABCDEFGH01R"]),
        (
            "structured outfmt 5 of queries given as locations",
            vec!["-archive", &located, "-outfmt", "5"],
        ),
        (
            "missing archive",
            vec!["-archive", "/no/such/archive.asn", "-outfmt", "8"],
        ),
    ] {
        let (expected_status, expected_out, expected_err) = run_bf_oracle(&words);
        let full: Vec<&str> = std::iter::once("blast_formatter")
            .chain(words.iter().copied())
            .collect();
        run(&full).unwrap();
        let calls = emitted();
        assert_eq!(
            calls.last().unwrap(),
            &(
                STREAM_RESPONSE,
                format!("{{\"status\":{expected_status}}}").into_bytes()
            ),
            "{label}: status"
        );
        assert_eq!(
            joined(&calls, STREAM_PRINTED),
            expected_out,
            "{label}: stdout"
        );
        assert_eq!(
            joined(&calls, STREAM_DIAGNOSTICS),
            expected_err,
            "{label}: stderr"
        );
        assert!(frames(&calls).is_empty(), "{label}: no files");
    }

    fn assert_status_zero(calls: &[(u32, Vec<u8>)]) {
        assert_eq!(
            calls.last().unwrap(),
            &(STREAM_RESPONSE, b"{\"status\":0}".to_vec())
        );
    }

    // Output file (-out) and -logfile (including shared -out/-logfile).
    for outfmt in ["8", "9", "12"] {
        let out_path = dir.join(format!("out_{outfmt}.dat"));
        let log_path = dir.join(format!("log_{outfmt}.txt"));
        let (expected_status, expected_out, expected_err) = run_bf_oracle(&[
            "-archive",
            &bn,
            "-outfmt",
            outfmt,
            "-out",
            out_path.to_str().unwrap(),
            "-logfile",
            log_path.to_str().unwrap(),
        ]);
        assert_eq!(expected_status, 0);
        let expected_file = std::fs::read(&out_path).unwrap();
        let expected_log = std::fs::read(&log_path).unwrap();

        run(&[
            "blast_formatter",
            "-archive",
            &bn,
            "-outfmt",
            outfmt,
            "-out",
            "report.dat",
            "-logfile",
            "run.log",
        ])
        .unwrap();
        let calls = emitted();
        assert_status_zero(&calls);
        assert_eq!(joined(&calls, STREAM_PRINTED), expected_out);
        assert_eq!(joined(&calls, STREAM_DIAGNOSTICS), expected_err);
        let got_files = files(&frames(&calls));
        assert_eq!(
            got_files,
            vec![
                (b"run.log".to_vec(), expected_log),
                (b"report.dat".to_vec(), expected_file),
            ]
        );
    }

    // Shared -out and -logfile: one file stream, matching disk.
    let shared_path = dir.join("shared.out");
    let (shared_status, _, _) = run_bf_oracle(&[
        "-archive",
        &bn,
        "-outfmt",
        "8",
        "-out",
        shared_path.to_str().unwrap(),
        "-logfile",
        shared_path.to_str().unwrap(),
    ]);
    assert_eq!(shared_status, 0);
    let expected_shared = std::fs::read(&shared_path).unwrap();
    run(&[
        "blast_formatter",
        "-archive",
        &bn,
        "-outfmt",
        "8",
        "-out",
        "shared.out",
        "-logfile",
        "shared.out",
    ])
    .unwrap();
    let calls = emitted();
    assert_status_zero(&calls);
    assert_eq!(
        files(&frames(&calls)),
        vec![(b"shared.out".to_vec(), expected_shared)]
    );

    let _ = std::fs::remove_dir_all(&dir);
}

/// The bytes that the calling thread has read (`rchar` of `/proc/thread-self/io`).
#[cfg(target_os = "linux")]
fn thread_read_bytes() -> u64 {
    std::fs::read_to_string("/proc/thread-self/io")
        .expect("/proc/thread-self/io")
        .lines()
        .find_map(|line| line.strip_prefix("rchar:"))
        .and_then(|value| value.trim().parse().ok())
        .expect("rchar of /proc/thread-self/io")
}

/// Line WQA ARCH3: without a `-logfile` that names a file, LOSAT Web's check of blast_formatter's
/// words reads no byte of its archive and its run reads the archive once, as NCBI 2.17.0's run
/// does (dev read it in the check, and twice in the run: `blast_formatter::read_files` before the
/// run's own read). The bytes counted are those beyond what the check and the run of the same
/// words read with a missing `-archive`, so the registry files that each application start reads
/// from the host (`.ncbirc`, `blast_formatter.ini`) count on neither side.
#[cfg(target_os = "linux")]
#[test]
fn blast_formatter_reads_its_archive_once() {
    let bn = fixture("blast_formatter/in/bn.asn");
    let size = std::fs::metadata(&bn).unwrap().len() as i64;
    let missing = format!("{bn}.missing");
    assert!(!std::path::Path::new(&missing).exists(), "{missing}");
    // The bytes that the check and the run of the words with `-archive archive` read, and the
    // run's last call.
    let reads = |archive: &str| {
        let words = ["blast_formatter", "-archive", archive, "-outfmt", "6"];
        let before = thread_read_bytes();
        validate(&words).unwrap();
        let checked = thread_read_bytes();
        run(&words).unwrap();
        let ran = thread_read_bytes();
        let last = emitted().pop();
        (checked - before, ran - checked, last)
    };
    // A first check and run, not counted: what the process reads once (on any thread) is read by
    // then.
    reads(&bn);
    let (base_checked, base_ran, _) = reads(&missing);
    let (checked, ran, last) = reads(&bn);
    assert_eq!(last, Some((STREAM_RESPONSE, b"{\"status\":0}".to_vec())));
    let checked = checked as i64 - base_checked as i64;
    let ran = ran as i64 - base_ran as i64;
    assert!(checked < size, "check: {checked} bytes of {size}");
    assert!(
        (size..2 * size).contains(&ran),
        "run: {ran} bytes of {size}"
    );
}

#[test]
fn blast_formatter_validate_and_self_ref_refusals() {
    assert_eq!(
        validate(&["blast_formatter", "-archive", "missing.asn", "-outfmt", "8"]),
        Ok(())
    );
    assert_eq!(validate(&["blast_formatter", "-xmlhelp"]), Ok(()));
    assert_eq!(validate(&["blast_formatter", "-version"]), Ok(()));

    // No -archive and no -rid -> NCBI argument error; -rid -> LOSAT refusal.
    assert!(validate(&["blast_formatter"])
        .unwrap_err()
        .contains("Argument \"rid\". The argument has no value"));
    assert!(validate(&["blast_formatter", "-rid", ""])
        .unwrap_err()
        .contains("Empty RID string specified"));
    assert!(validate(&["blast_formatter", "-rid", "ABCDEFGH01R"])
        .unwrap_err()
        .contains("not supported by LOSAT's BLAST_FORMATTER"));
    assert!(
        validate(&["blast_formatter", "-archive", "a.asn", "-rid", "X"])
            .unwrap_err()
            .contains("Incompatible with argument")
    );
    assert!(
        validate(&["blast_formatter", "-archive", "a.asn", "-nosuchopt"])
            .unwrap_err()
            .contains("Unknown argument")
    );

    // -logfile naming a missing -archive is refused before opening -logfile.
    let log_err = validate(&[
        "blast_formatter",
        "-archive",
        "missing_bf.asn",
        "-logfile",
        "missing_bf.asn",
    ])
    .unwrap_err();
    assert!(
        log_err.contains("a -logfile file 'missing_bf.asn'") && log_err.contains("BLAST_FORMATTER"),
        "{log_err}"
    );
    run(&[
        "blast_formatter",
        "-archive",
        "missing_bf.asn",
        "-logfile",
        "missing_bf.asn",
    ])
    .unwrap();
    let calls = emitted();
    assert_eq!(
        calls.last().unwrap(),
        &(STREAM_RESPONSE, b"{\"status\":1}".to_vec())
    );
    let err_out = joined(&calls, STREAM_DIAGNOSTICS);
    assert_eq!(err_out, format!("{log_err}\n").as_bytes());
    assert!(frames(&calls).is_empty());
}

/// The library's run of blast_formatter with `words` on the disk (`RunFiles::Disk`, the command
/// line's files): the exit status, the standard output and the standard error.
fn blast_formatter_on_disk(words: &[&str]) -> (i32, Vec<u8>, Vec<u8>) {
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let status = losat::web_adapter::run_blast_formatter(
        words,
        &RunFiles::Disk,
        &mut io::empty(),
        &mut out,
        &mut err,
    );
    (status, out, err)
}

/// The tool run of `blast_formatter` and `words`: the emitted calls, with the status, the standard
/// output and the standard error equal to the library's run on the disk of `disk` (`words` with
/// the names of `-out` and `-logfile` in the oracle's folder).
fn blast_formatter_as_on_disk(words: &[&str], disk: &[&str], label: &str) -> Vec<(u32, Vec<u8>)> {
    let (status, out, err) = blast_formatter_on_disk(disk);
    let tool: Vec<&str> = std::iter::once("blast_formatter")
        .chain(words.iter().copied())
        .collect();
    run(&tool).unwrap();
    let calls = emitted();
    assert_eq!(
        calls.last().unwrap(),
        &(
            STREAM_RESPONSE,
            format!("{{\"status\":{status}}}").into_bytes()
        ),
        "{label}: status"
    );
    assert_eq!(joined(&calls, STREAM_PRINTED), out, "{label}: stdout");
    assert_eq!(
        String::from_utf8_lossy(&joined(&calls, STREAM_DIAGNOSTICS)),
        String::from_utf8_lossy(&err),
        "{label}: stderr"
    );
    calls
}

/// Asserts that the ZIP entries `got` are `want`: the names, then each file's bytes, a difference
/// shown as the entry's first differing line (the files are text).
fn assert_entries(got: &[crate::zip::ZipEntry], want: &[crate::zip::ZipEntry], label: &str) {
    let names = |entries: &[crate::zip::ZipEntry]| -> Vec<String> {
        entries
            .iter()
            .map(|(name, _)| String::from_utf8_lossy(name).into_owned())
            .collect()
    };
    assert_eq!(names(got), names(want), "{label}: entries");
    for ((name, bytes), (_, wanted)) in got.iter().zip(want) {
        if bytes != wanted {
            let (text, wanted) = (
                String::from_utf8_lossy(bytes),
                String::from_utf8_lossy(wanted),
            );
            let line = text
                .lines()
                .zip(wanted.lines())
                .position(|(a, b)| a != b)
                .unwrap_or(text.lines().count().min(wanted.lines().count()));
            panic!(
                "{label}: {} differs at line {}: {:?} vs {:?}",
                String::from_utf8_lossy(name),
                line + 1,
                text.lines().nth(line),
                wanted.lines().nth(line)
            );
        }
    }
}

/// A blast_formatter tool run of outfmt 13 or 14 to `-out FILE` gives ONE file on stream 12,
/// `FILE.zip`, whose entries are the command line's files of the run (the side files, then the
/// `-out` file under `FILE.json` or `FILE.xml`), named as the search's own 13 or 14 ZIP of the
/// same argv (D-W1a-4, line WUX's W5-b, 2026-12-15): of a blastn pair archive (row sa.x16.blastn.minus.13's
/// search, through the registered search path, as the host runs it); with `-logfile` the log stays
/// a file of its own, before the ZIP; `-out x -logfile x` is one file, the ZIP; `-logfile
/// results.zip` keeps its name and the ZIP takes `results.zip.zip` (D-W1a-4b); `-out ./results`
/// is the file `results`, whose entries carry no folder (D-50-1); an archive that the formatter refuses gives no ZIP; `-out /dev/stdout`
/// and `/dev/null` fail at the first side file as on the command line.
#[test]
fn blast_formatter_13_and_14_to_out_give_one_zip_of_the_command_line_s_files() {
    let dir = folder("bf_xinclude");
    let (query, subject) = (
        "tests/fasta/outfmt0/x16n_q.fna",
        "tests/fasta/outfmt0/x16n_s.fna",
    );
    let (query_bytes, subject_bytes) = (
        std::fs::read(fixture("fasta/outfmt0/x16n_q.fna")).unwrap(),
        std::fs::read(fixture("fasta/outfmt0/x16n_s.fna")).unwrap(),
    );
    let search = |extra: &[&str]| {
        let mut words = vec!["blastn", "-query", query, "-subject", subject];
        words.extend_from_slice(extra);
        crate::run::tests::registered_streams(&words, &query_bytes, &subject_bytes)
    };
    let archive = dir.join("pair.asn");
    std::fs::write(&archive, &search(&[])[&crate::emit::STREAM_ARCHIVE]).unwrap();
    let archive = archive.to_str().unwrap();
    let at = |name: &str| dir.join(name).to_str().unwrap().to_string();
    let disk_file = |name: &str| std::fs::read(dir.join(name)).unwrap();
    // The command line's files of `-out <dir>/<out>`: the side files `<out>_<n>.<ext>`, then the
    // `-out` file under `<out>.<ext>`, the entries that the ZIP holds.
    let disk_files = |out: &str, extension: &str| {
        let mut files = Vec::new();
        for n in 1.. {
            let name = format!("{out}_{n}.{extension}");
            let Ok(bytes) = std::fs::read(dir.join(&name)) else {
                break;
            };
            files.push((name.into_bytes(), bytes));
        }
        assert!(!files.is_empty(), "{out}: side files");
        files.push((format!("{out}.{extension}").into_bytes(), disk_file(out)));
        files
    };
    let _ = emitted();

    for (outfmt, extension) in [("13", "json"), ("14", "xml")] {
        let own = crate::zip::read(&search(&["-outfmt", outfmt])[&crate::emit::STREAM_CUSTOM]);
        let label = format!("-outfmt {outfmt} -out results");
        let calls = blast_formatter_as_on_disk(
            &["-archive", archive, "-outfmt", outfmt, "-out", "results"],
            &[
                "-archive",
                archive,
                "-outfmt",
                outfmt,
                "-out",
                &at("results"),
            ],
            &label,
        );
        let got = files(&frames(&calls));
        assert_eq!(got.len(), 1, "{label}: one file");
        assert_eq!(got[0].0, b"results.zip", "{label}: name");
        let zip = got[0].1.clone();
        let entries = crate::zip::read(&zip);
        // The names of the search's own ZIP; its bytes are the search's, which differ from the
        // formatter's of the archive in query 2's statistics on the command line too (`hsp_len`
        // 10 and 12, `eff_space` 75600 and 440388; probed 2026-12-15, wux43/w1a4b/cli): the
        // ZIP holds the command line's files of this run, below.
        let names = |entries: &[crate::zip::ZipEntry]| -> Vec<Vec<u8>> {
            entries.iter().map(|(name, _)| name.clone()).collect()
        };
        assert_eq!(
            names(&entries),
            names(&own),
            "{label}: the search's own names"
        );
        assert_entries(
            &entries,
            &disk_files("results", extension),
            &format!("{label}: the command line's files"),
        );

        // `-logfile`: the log, file 0, then the same ZIP.
        let label = format!("-outfmt {outfmt} -out results -logfile run.log");
        let calls = blast_formatter_as_on_disk(
            &[
                "-archive", archive, "-outfmt", outfmt, "-out", "results", "-logfile", "run.log",
            ],
            &[
                "-archive",
                archive,
                "-outfmt",
                outfmt,
                "-out",
                &at("results"),
                "-logfile",
                &at("run.log"),
            ],
            &label,
        );
        assert_eq!(
            files(&frames(&calls)),
            vec![
                (b"run.log".to_vec(), disk_file("run.log")),
                (b"results.zip".to_vec(), zip.clone())
            ],
            "{label}"
        );

        // D-W1a-4b: a `-logfile` of the ZIP's name keeps it; the ZIP takes `results.zip.zip`.
        let label = format!("-outfmt {outfmt} -out results -logfile results.zip");
        let calls = blast_formatter_as_on_disk(
            &[
                "-archive",
                archive,
                "-outfmt",
                outfmt,
                "-out",
                "results",
                "-logfile",
                "results.zip",
            ],
            &[
                "-archive",
                archive,
                "-outfmt",
                outfmt,
                "-out",
                &at("results"),
                "-logfile",
                &at("results.zip"),
            ],
            &label,
        );
        assert_eq!(
            files(&frames(&calls)),
            vec![
                (b"results.zip".to_vec(), disk_file("results.zip")),
                (b"results.zip.zip".to_vec(), zip.clone())
            ],
            "{label}"
        );

        // `-out x -logfile x`: one file of the command line, the ZIP's `-out` file.
        let label = format!("-outfmt {outfmt} -out x -logfile x");
        let calls = blast_formatter_as_on_disk(
            &[
                "-archive", archive, "-outfmt", outfmt, "-out", "x", "-logfile", "x",
            ],
            &[
                "-archive",
                archive,
                "-outfmt",
                outfmt,
                "-out",
                &at("x"),
                "-logfile",
                &at("x"),
            ],
            &label,
        );
        let got = files(&frames(&calls));
        assert_eq!(got.len(), 1, "{label}: one file");
        assert_eq!(got[0].0, b"x.zip", "{label}: name");
        assert_entries(
            &crate::zip::read(&got[0].1),
            &disk_files("x", extension),
            &label,
        );

        // `-out ./results` is the file `results` of the command line (its host name): the ZIP
        // `results.zip`, whose entries are the names of the run's files without the folder of
        // `-out` (`run::entry_name`, D-50-1): those of `-out results`.
        let label = format!("-outfmt {outfmt} -out ./results");
        let calls = blast_formatter_as_on_disk(
            &["-archive", archive, "-outfmt", outfmt, "-out", "./results"],
            &[
                "-archive",
                archive,
                "-outfmt",
                outfmt,
                "-out",
                &at("results"),
            ],
            &label,
        );
        let got = files(&frames(&calls));
        assert_eq!(got.len(), 1, "{label}: one file");
        assert_eq!(got[0].0, b"results.zip", "{label}: name");
        assert_entries(&crate::zip::read(&got[0].1), &entries, &label);

        // An `-out` whose side files do not open fails at the first, as the command line
        // (`Cannot open output file`, exit status 1; `/dev/stdout_1.xml` is in a directory of
        // root's): no file. The oracle's run of `/dev/stdout` would empty the test's own standard
        // output, so `/dev/stdout` is checked against the oracle's `/dev/null`, whose side files
        // fail in the same way (the command line's run of `/dev/stdout` gives that too, probed
        // 2026-12-15 in wux43/w1a4b/cli).
        let (status, out, err) =
            blast_formatter_on_disk(&["-archive", archive, "-outfmt", outfmt, "-out", "/dev/null"]);
        assert_eq!(status, 1, "the command line fails at its side file");
        assert!(out.is_empty());
        assert_eq!(
            err,
            b"Command line argument error: Cannot open output file\n"
        );
        for out in ["/dev/stdout", "/dev/null"] {
            let label = format!("-outfmt {outfmt} -out {out}");
            let calls = blast_formatter_as_on_disk(
                &["-archive", archive, "-outfmt", outfmt, "-out", out],
                &["-archive", archive, "-outfmt", outfmt, "-out", "/dev/null"],
                &label,
            );
            assert!(frames(&calls).is_empty(), "{label}: no file");
        }

        // An archive that the formatter refuses (its queries given as locations): no ZIP; the
        // log stays.
        let located = fixture("blast_formatter/in/pdq_acc.asn");
        let label = format!("-outfmt {outfmt}, a refused archive");
        let calls = blast_formatter_as_on_disk(
            &["-archive", &located, "-outfmt", outfmt, "-out", "results"],
            &[
                "-archive",
                &located,
                "-outfmt",
                outfmt,
                "-out",
                &at("results"),
            ],
            &label,
        );
        assert!(frames(&calls).is_empty(), "{label}: no file");
        let calls = blast_formatter_as_on_disk(
            &[
                "-archive", &located, "-outfmt", outfmt, "-out", "results", "-logfile", "run.log",
            ],
            &[
                "-archive",
                &located,
                "-outfmt",
                outfmt,
                "-out",
                &at("results"),
                "-logfile",
                &at("run.log"),
            ],
            &label,
        );
        assert_eq!(
            files(&frames(&calls)),
            vec![(b"run.log".to_vec(), disk_file("run.log"))],
            "{label}: the log alone"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}
