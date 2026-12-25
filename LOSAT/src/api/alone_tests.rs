use super::*;

// The counting writer passes every byte on and counts them, also across partial writes.
#[test]
fn the_counting_writer_counts_what_it_passes_on() {
    let mut counting = CountingWriter::new(Vec::new());
    counting.write_all(b"abc").unwrap();
    counting.write_all(b"").unwrap();
    counting.write_all(b"defg").unwrap();
    counting.flush().unwrap();
    assert_eq!(counting.written(), 7);
    assert_eq!(counting.into_inner(), b"abcdefg");
}

// The skipping writer drops the first bytes however the writes cut them, and reports each write
// as taken in full.
#[test]
fn the_skipping_writer_drops_the_first_bytes_of_any_cut() {
    for skip in [0usize, 1, 3, 4, 7, 9] {
        let whole = b"abcdefg";
        for cut in 0..=whole.len() {
            let mut kept = Vec::new();
            let mut skipping = SkippingWriter::new(&mut kept, skip as u64);
            skipping.write_all(&whole[..cut]).unwrap();
            skipping.write_all(&whole[cut..]).unwrap();
            assert_eq!(
                kept,
                whole[skip.min(whole.len())..],
                "skip {skip}, cut at {cut}"
            );
        }
    }
    let mut skipping = SkippingWriter::new(Vec::new(), 2);
    assert_eq!(skipping.write(b"abc").unwrap(), 3);
    assert_eq!(skipping.write(b"de").unwrap(), 2);
}

/// A writer that fails with `Interrupted` at its first write and takes every write after it.
#[derive(Default)]
struct InterruptedOnce {
    taken: Vec<u8>,
    interrupted: bool,
}

impl Write for InterruptedOnce {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if !self.interrupted {
            self.interrupted = true;
            return Err(io::ErrorKind::Interrupted.into());
        }
        self.taken.extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

// A write whose skip ends inside it and whose rest the inner writer refuses once (`Interrupted`):
// `write_all` writes it again, and the skipped bytes stay dropped.
#[test]
fn the_skipping_writer_keeps_its_skip_over_an_interrupted_write() {
    let mut skipping = SkippingWriter::new(InterruptedOnce::default(), 3);
    skipping.write_all(b"abcdefg").unwrap();
    skipping.write_all(b"hi").unwrap();
    assert!(skipping.inner.interrupted);
    assert_eq!(skipping.inner.taken, b"defghi");
}

// The classification: no refusal is a whole archive, the driver's stop is a divergence at the
// bytes written, any other error is the archive's own failure with its text.
#[test]
fn the_end_of_a_joined_archive_is_classified() {
    assert!(matches!(archive_end(None, 12), ArchiveEnd::Whole));
    assert!(matches!(
        archive_end(Some(ArchiveDiverged.into()), 12),
        ArchiveEnd::Diverged { written: 12 }
    ));
    match archive_end(Some(anyhow::anyhow!("Empty reference")), 12) {
        ArchiveEnd::Failed(error) => assert_eq!(error.to_string(), "Empty reference"),
        other => panic!("{other:?}"),
    }
    // A stop that gained context is still a stop.
    let stopped = anyhow::Error::from(ArchiveDiverged).context("in the round driver");
    assert!(matches!(
        archive_end(Some(stopped), 3),
        ArchiveEnd::Diverged { written: 3 }
    ));
}

/// The parsed arguments of a psiblast command line of `extra` after a query and a database.
fn psiblast(extra: &[&str]) -> crate::algorithm::psiblast::PsiblastArgs {
    let mut argv = vec!["losat", "psiblast", "-query", "q.faa", "-db", "d"];
    argv.extend_from_slice(extra);
    match crate::dispatch::try_parse_from(argv).expect("argv").command {
        Commands::Psiblast(args) => args,
        other => panic!("{other:?}"),
    }
}

/// The PSSM options of psiblast's arguments in blastp's form.
fn pssm_options(
    args: &crate::algorithm::psiblast::PsiblastArgs,
) -> crate::algorithm::psiblast::pssm::PsiblastPssmOptions {
    args.clone()
        .into_blastp_args()
        .expect("blastp's arguments")
        .psiblast_pssm
        .expect("psiblast's PSSM options")
}

/// Takes the next file of the `-out_pssm` stream of `options`, which moves on its numbers.
fn take_next_file(options: &crate::algorithm::psiblast::pssm::PsiblastPssmOptions) {
    let plan = crate::algorithm::psiblast::rounds::PsiRoundPlan::of(options, None).expect("rounds");
    let [Some(mut asn), _] = plan.request.streams() else {
        panic!("the -out_pssm stream")
    };
    asn.next_file();
}

// The rerun's command keeps every option of the call's (psiblast's, and blastp's arguments of a
// psiblast search), writes each PSSM file to the null device whatever its name, and numbers its
// files in streams of its own: neither command moves on the other's numbers.
#[test]
fn the_rerun_command_keeps_the_options_and_no_pssm_file() {
    use crate::algorithm::psiblast::pssm::PssmVersions;
    use crate::report::run_files::{PssmTarget, RunFileOption, RunFiles};
    let call = psiblast(&[
        "-num_iterations",
        "2",
        "-out_pssm",
        "p.asn",
        "-out_ascii_pssm",
        "p.txt",
        "-save_each_pssm",
        "-save_pssm_after_last_round",
        "-outfmt",
        "11",
    ]);
    let discards = |run_files: &RunFiles| {
        // Names of the run's directory, of folders outside it and of devices alike.
        [
            "p.asn",
            "out/q.pssm",
            "/data/x",
            "/dev/full",
            "/dev/stdout",
            "/tmp/p.txt",
        ]
        .iter()
        .all(|name| {
            [RunFileOption::OutPssm, RunFileOption::OutAsciiPssm]
                .into_iter()
                .all(|option| {
                    run_files.pssm_target(option.flag(), std::ffi::OsStr::new(name))
                        == PssmTarget::Discard
                })
        })
    };
    // psiblast's command (the library's).
    let Commands::Psiblast(mut rerun) = rerun_command(Commands::Psiblast(call.clone())) else {
        panic!("psiblast's command")
    };
    assert!(matches!(call.pssm_run_files, RunFiles::Disk));
    assert!(discards(&pssm_options(&rerun).run_files));
    take_next_file(&pssm_options(&call));
    assert!(call.pssm_versions != PssmVersions::default());
    assert!(rerun.pssm_versions == PssmVersions::default());
    take_next_file(&pssm_options(&rerun));
    take_next_file(&pssm_options(&rerun));
    assert!(rerun.pssm_versions != call.pssm_versions);
    // Every other field is the call's (the numbers too, once they are equal again).
    take_next_file(&pssm_options(&call));
    rerun.pssm_run_files = RunFiles::Disk;
    assert_eq!(format!("{rerun:?}"), format!("{call:?}"));
    // blastp's arguments of a psiblast search (LOSAT Web's command).
    let call = psiblast(&[
        "-num_iterations",
        "2",
        "-out_pssm",
        "p.asn",
        "-save_each_pssm",
    ]);
    let blastp = call.into_blastp_args().expect("blastp's arguments");
    let Commands::Blastp(rerun) = rerun_command(Commands::Blastp(blastp.clone())) else {
        panic!("blastp's command")
    };
    let (pssm, rerun_pssm) = (
        blastp
            .psiblast_pssm
            .as_ref()
            .expect("the call's PSSM options"),
        rerun
            .psiblast_pssm
            .as_ref()
            .expect("the rerun's PSSM options"),
    );
    assert!(discards(&rerun_pssm.run_files));
    take_next_file(pssm);
    assert!(rerun_pssm.versions == PssmVersions::default());
    assert!(pssm.versions != rerun_pssm.versions);
    assert_eq!(rerun_pssm.out_pssm, pssm.out_pssm);
    assert_eq!(rerun_pssm.rounds, pssm.rounds);
    // Any other command is the call's.
    let blastp =
        match crate::dispatch::try_parse_from(["losat", "blastp", "-query", "q", "-db", "d"])
            .expect("argv")
            .command
        {
            Commands::Blastp(args) => args,
            other => panic!("{other:?}"),
        };
    let Commands::Blastp(rerun) = rerun_command(Commands::Blastp(blastp.clone())) else {
        panic!("blastp's command")
    };
    assert_eq!(format!("{rerun:?}"), format!("{blastp:?}"));
}

/// A receiver of side files that keeps the names of the files it takes.
#[derive(Default)]
struct Received(std::sync::Mutex<Vec<Vec<u8>>>);

impl crate::report::run_files::FileReceiver for Received {
    fn receive(&self, name: &[u8], _bytes: &[u8]) -> io::Result<()> {
        self.0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .push(name.to_vec());
        Ok(())
    }
}

// The sink of a format's run alone for its error (`ReportOutputs::alone_stop_errors`) is of the
// kind of the format's (review RV-PORTS0 M6 of line RG-XT X7-2h): a receiver of the side files of
// outfmt 13 and 14 (`OutputSink::Files`) gives one of the same `-out`, whose side files reach no
// one (the format's own receiver takes those of the call); a writer gives a writer.
#[test]
fn the_sink_of_a_run_alone_keeps_the_kind_of_the_formats() {
    use crate::report::blast_xml2::{SideFileSink, SideFiles, Xml2Kind};
    let received = std::sync::Arc::new(Received::default());
    let mut master = Vec::new();
    let files = OutputSink::Files(&mut master, SideFileSink::new("results", received.clone()));
    let mut scratch = Vec::new();
    let alone = alone_sink(&files, &mut scratch);
    let side = alone.side_files().expect("a receiver of side files");
    assert_eq!(side.out(), std::path::Path::new("results"));
    let mut alone_files = side.side_files(Xml2Kind::Files14);
    alone_files.write_file(1, b"<a/>").unwrap();
    assert_eq!(alone_files.listed(1), b"results_1.xml");
    assert!(
        received.0.lock().unwrap().is_empty(),
        "the run alone's side file"
    );
    let mut own = files.side_files().unwrap().side_files(Xml2Kind::Files14);
    own.write_file(1, b"<a/>").unwrap();
    assert_eq!(*received.0.lock().unwrap(), [b"results_1.xml".to_vec()]);
    let mut writer = Vec::new();
    let mut scratch = Vec::new();
    let alone = alone_sink(&OutputSink::Writer(&mut writer), &mut scratch);
    assert!(matches!(alone, OutputSink::Writer(_)));
}
