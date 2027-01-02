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

/// A writer that takes at most three bytes a write, answers its first write with `Interrupted`, and
/// takes no more than `room` bytes: it then fails, or, where `stops`, takes nothing.
struct ShortWrites {
    taken: Vec<u8>,
    room: usize,
    interrupted: bool,
    stops: bool,
}

impl Write for ShortWrites {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if !std::mem::replace(&mut self.interrupted, true) {
            return Err(io::ErrorKind::Interrupted.into());
        }
        let accepted = buf.len().min(3).min(self.room - self.taken.len());
        if accepted == 0 && !self.stops {
            return Err(io::Error::other("full"));
        }
        self.taken.extend_from_slice(&buf[..accepted]);
        Ok(accepted)
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

// `write_all` of the counting writer is the trait's: it writes on after a write that takes a part
// and after `Interrupted`, and its count at a failure is that of the bytes taken, which a format's
// run alone leaves out.
#[test]
fn the_counting_writer_counts_the_bytes_taken_of_a_write_cut_short() {
    for (room, stops) in [(100, false), (8, false), (8, true)] {
        let mut counting = CountingWriter::new(ShortWrites {
            taken: Vec::new(),
            room,
            interrupted: false,
            stops,
        });
        counting.write_all(b"abcde").unwrap();
        let last = counting.write_all(b"fghijk");
        let taken = room.min(11);
        match (room, stops) {
            (100, _) => last.unwrap(),
            (_, true) => assert_eq!(last.unwrap_err().kind(), io::ErrorKind::WriteZero),
            _ => assert_eq!(last.unwrap_err().to_string(), "full"),
        }
        assert_eq!(counting.written(), taken as u64, "room {room}");
        assert_eq!(counting.into_inner().taken, b"abcdefghijk"[..taken]);
    }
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
    match crate::cli::try_parse_from(argv).expect("argv").command {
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
    let blastp = match crate::cli::try_parse_from(["losat", "blastp", "-query", "q", "-db", "d"])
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

// The run alone of each format that a call's shared search cannot serve
// (`ReportOutputs::search_formats_alone`, line RG-XT X7-2h unit U1b), on a scripted search: each
// format writes `<outfmt>:` then `0123`, `4567` in two parts with a check between them (and, where
// `events`, its rows' events, HSP 0 and 1, around them); the shared search posts `Warning: first`
// and `Warning: last`, a run alone `Warning: first` and `Warning: alone <place>`.

/// What a scripted call of `search_formats_alone` gave (`scripted`): the call's result, each
/// format's bytes and refusal, the call's diagnostics, the searches made (`None`: the shared
/// search; `Some(place)`: the run alone of the format at `place`) and the observer's events.
struct Scripted {
    result: Result<(), String>,
    sinks: Vec<Vec<u8>>,
    refused: Vec<Option<String>>,
    posts: Vec<u8>,
    runs: Vec<Option<usize>>,
    events: Vec<(usize, HspIndex, bool)>,
    /// Whether each format holds a `FailsCallAt` after the call (`scripted_by`).
    placed: Vec<bool>,
}

/// How the shared search of `scripted` meets each format: by place, `Diverge` (an error of the
/// call's model at its check), `Own` (an error of its own writer, `AloneExact`), `Drop` (its
/// events given, its bytes not written yet), `Run` (the run's own error before
/// any format, given to no check), or `Late` (the run's own error after every format and its last
/// post: a later batch's crash after the reports of the batches before).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Meets {
    Diverge,
    Own,
    Drop,
    Run,
    Late,
}

/// The events of a scripted call: each HSP's start and end with its format's place.
#[derive(Default)]
struct Events(Vec<(usize, HspIndex, bool)>);

impl FormatObserver for Events {
    fn hsp_begin(&mut self, format: usize, hsp: HspIndex) {
        self.0.push((format, hsp, true));
    }

    fn hsp_end(&mut self, format: usize, hsp: HspIndex) {
        self.0.push((format, hsp, false));
    }
}

/// The bytes that the run of the format `outfmt` alone writes in the scripted search.
fn alone_bytes(outfmt: &[u8]) -> Vec<u8> {
    [outfmt, b":01234567"].concat()
}

/// A call of `formats` (`-outfmt` value, whether it fails alone) whose shared search meets the
/// formats as `meets` says (by place), and whose runs alone of the places `alone_fails` fail with
/// `format <place> alone` at their check; `events`: with an observer.
fn scripted(
    formats: &[(&str, bool)],
    meets: &[(usize, Meets)],
    alone_fails: &[usize],
    events: bool,
) -> Scripted {
    let refusal = |_: usize, fails_alone: bool| match fails_alone {
        true => FormatRefusal::FailsAlone,
        false => FormatRefusal::FailsCall,
    };
    scripted_by(formats, &refusal, meets, alone_fails, events).0
}

/// [`scripted`] whose format at each place takes the refusal `refusal(place, fails_alone)`, with
/// the call's result as it ends.
fn scripted_by(
    formats: &[(&str, bool)],
    refusal: &dyn Fn(usize, bool) -> FormatRefusal,
    meets: &[(usize, Meets)],
    alone_fails: &[usize],
    events: bool,
) -> (Scripted, anyhow::Result<()>) {
    scripted_search(formats, refusal, meets, alone_fails, (events, false))
}

/// [`scripted_by`], as a later search of its call where `later` (`ReportOutputs::later_search`).
fn scripted_search(
    formats: &[(&str, bool)],
    refusal: &dyn Fn(usize, bool) -> FormatRefusal,
    meets: &[(usize, Meets)],
    alone_fails: &[usize],
    (events, later): (bool, bool),
) -> (Scripted, anyhow::Result<()>) {
    let mut html_posts: Vec<u8> = Vec::new();
    let mut sinks = vec![Vec::new(); formats.len()];
    let mut posts = Vec::new();
    let mut observed = Events::default();
    let mut runs = Vec::new();
    let meets_at = |place: usize| {
        meets
            .iter()
            .find(|(at, _)| *at == place)
            .map(|&(_, meets)| meets)
    };
    let (result, refused, placed) = {
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: later.then_some(&mut html_posts as &mut (dyn Write + Send)),
            formats: formats
                .iter()
                .zip(sinks.iter_mut())
                .enumerate()
                .map(|(place, (&(outfmt, fails_alone), sink))| FormatOutput {
                    outfmt: outfmt.as_bytes(),
                    sink: OutputSink::Writer(sink),
                    refusal: refusal(place, fails_alone),
                })
                .collect(),
            diagnostics: &mut posts,
            later_warnings: None,
            hits: None,
            observer: events.then_some(&mut observed as &mut (dyn FormatObserver + Send)),
        };
        let result = outputs.search_formats_alone(&mut |place, outputs| {
            runs.push(place);
            outputs.diagnostics.write_all(b"Warning: first\n")?;
            if place.is_none() && meets.contains(&(0, Meets::Run)) {
                anyhow::bail!("the run's own error");
            }
            for at in 0..outputs.formats.len() {
                let meets = match place {
                    None => meets_at(at),
                    Some(_) => None,
                };
                let failing = place.is_some_and(|place| alone_fails.contains(&place));
                let ReportOutputs {
                    formats, observer, ..
                } = &mut *outputs;
                let format = &mut formats[at];
                if format.refusal.refused() {
                    continue;
                }
                let whole = alone_bytes(format.outfmt);
                let (head, tail) = whole.split_at(whole.len() - 4);
                let OutputSink::Writer(writer) = &mut format.sink else {
                    panic!("the scripted call's writers")
                };
                if let Some(observer) = observer.as_deref_mut() {
                    observer.hsp_begin(at, 0);
                }
                if meets != Some(Meets::Drop) {
                    writer.write_all(head)?;
                }
                if let Some(observer) = observer.as_deref_mut() {
                    observer.hsp_end(at, 0);
                }
                let checked = match (meets, failing) {
                    (Some(Meets::Diverge | Meets::Drop), _) => {
                        Err(anyhow::anyhow!("the call's model of format {at}"))
                    }
                    (Some(Meets::Own), _) => Err(crate::api::local_blast::AloneExact::error(
                        crate::cli::NativeError {
                            exit: 255,
                            message: format!("Error: format {at}'s own\n").into_bytes(),
                        },
                    )),
                    (_, true) => Err(anyhow::anyhow!("format {} alone", place.unwrap_or(at))),
                    _ => Ok(()),
                };
                if !format.refusal.check(checked)? {
                    continue;
                }
                if let Some(observer) = observer.as_deref_mut() {
                    observer.hsp_begin(at, 1);
                }
                writer.write_all(tail)?;
                if let Some(observer) = observer.as_deref_mut() {
                    observer.hsp_end(at, 1);
                }
            }
            match place {
                None => outputs.diagnostics.write_all(b"Warning: last\n")?,
                Some(place) => writeln!(outputs.diagnostics, "Warning: alone {place}")?,
            }
            if place.is_none() && meets.contains(&(0, Meets::Late)) {
                anyhow::bail!("the run's own error at its end");
            }
            Ok(())
        });
        let placed: Vec<bool> = (outputs.formats.iter())
            .map(|format| matches!(format.refusal, FormatRefusal::FailsCallAt(_)))
            .collect();
        let refused: Vec<Option<String>> = outputs
            .formats
            .iter_mut()
            .map(|format| format.refusal.take_refused().map(|error| error.to_string()))
            .collect();
        (result, refused, placed)
    };
    let scripted = Scripted {
        result: match &result {
            Ok(()) => Ok(()),
            Err(error) => Err(error.to_string()),
        },
        sinks,
        refused,
        posts,
        runs,
        events: observed.0,
        placed,
    };
    (scripted, result)
}

// A call that the shared search serves whole is that search: no run alone, every format whole.
#[test]
fn a_call_served_whole_is_its_shared_search() {
    let call = scripted(&[("6", false), ("7", true)], &[], &[], false);
    assert_eq!(call.result, Ok(()));
    assert_eq!(call.runs, [None]);
    assert_eq!(call.sinks, [alone_bytes(b"6"), alone_bytes(b"7")]);
    assert_eq!(call.refused, [None, None]);
    assert_eq!(call.posts, b"Warning: first\nWarning: last\n");
}

// A format whose check meets an error of the call's model diverges: it writes no more in the shared
// search, which goes on for the others, and its run alone writes the rest of its bytes after those
// the shared search wrote, as its command line alone writes them (LOSAT Web's FailsAlone format and
// the library's FailsCall format alike). The call's diagnostics are its first format's posts: the
// shared search's where that format did not diverge, else its run alone's, without the shared
// search's posts that its run alone does not make (`Warning: last`).
#[test]
fn a_diverged_format_is_written_by_its_run_alone() {
    for fails_alone in [true, false] {
        let call = scripted(
            &[("6", false), ("7", fails_alone)],
            &[(1, Meets::Diverge)],
            &[],
            false,
        );
        assert_eq!(call.result, Ok(()), "{fails_alone}");
        assert_eq!(call.runs, [None, Some(1)], "{fails_alone}");
        assert_eq!(
            call.sinks,
            [alone_bytes(b"6"), alone_bytes(b"7")],
            "{fails_alone}"
        );
        assert_eq!(call.refused, [None, None], "{fails_alone}");
        // The later format's posts are its run alone's, which the call (without receivers) does
        // not take: the call's are the shared search's.
        assert_eq!(
            call.posts, b"Warning: first\nWarning: last\n",
            "{fails_alone}"
        );
    }
    let first = scripted(
        &[("6", false), ("7", false)],
        &[(0, Meets::Diverge)],
        &[],
        false,
    );
    assert_eq!(first.result, Ok(()));
    assert_eq!(first.runs, [None, Some(0)]);
    assert_eq!(first.sinks, [alone_bytes(b"6"), alone_bytes(b"7")]);
    assert_eq!(first.posts, b"Warning: first\nWarning: alone 0\n");
}

// A diverged format whose run alone fails: under FailsAlone it holds that run's error and the call
// goes on; under FailsCall the call fails with it, the first format of the call in place order
// whose run alone fails giving the call's error, and the call's diagnostics are the first format's
// run alone's.
#[test]
fn a_diverged_format_whose_run_alone_fails_fails_as_alone() {
    let alone = scripted(
        &[("6", false), ("7", true)],
        &[(1, Meets::Diverge)],
        &[1],
        false,
    );
    assert_eq!(alone.result, Ok(()));
    assert_eq!(alone.refused, [None, Some("format 1 alone".to_owned())]);
    assert_eq!(alone.sinks[0], alone_bytes(b"6"));
    let call = scripted(
        &[("6", false), ("7", false), ("0", false)],
        &[(0, Meets::Diverge), (2, Meets::Diverge)],
        &[0, 2],
        false,
    );
    assert_eq!(call.result, Err("format 0 alone".to_owned()));
    assert_eq!(call.runs, [None, Some(0)]);
    assert_eq!(call.posts, b"Warning: first\n");
    let later = scripted(
        &[("6", false), ("7", false), ("0", false)],
        &[(1, Meets::Diverge), (2, Meets::Diverge)],
        &[2],
        false,
    );
    assert_eq!(later.result, Err("format 2 alone".to_owned()));
    assert_eq!(later.runs, [None, Some(1), Some(2)]);
    assert_eq!(later.sinks[1], alone_bytes(b"7"));
}

// An error of the run itself, which no format's check gave back, diverges every format: each
// format's run alone decides it (PLAN_X72H rule 2: K10's archive bail, K12's parse error, TX17's
// options error), and a format that fails the call fails it with its run alone's error.
#[test]
fn an_error_of_the_run_diverges_every_format() {
    let call = scripted(
        &[("6", false), ("7", true)],
        &[(0, Meets::Run)],
        &[1],
        false,
    );
    assert_eq!(call.result, Ok(()));
    assert_eq!(call.runs, [None, Some(0), Some(1)]);
    assert_eq!(call.sinks[0], alone_bytes(b"6"));
    assert_eq!(call.refused, [None, Some("format 1 alone".to_owned())]);
    let fails = scripted(
        &[("6", false), ("7", true)],
        &[(0, Meets::Run)],
        &[0],
        false,
    );
    assert_eq!(fails.result, Err("format 0 alone".to_owned()));
    assert_eq!(fails.runs, [None, Some(0)]);
}

// A diverged archive (outfmt 11) whose end the shared search does not write (its error archive,
// `FormatRefusal::ends_alone`) takes its run alone also where the call fails before it: the call
// fails with its first format's run alone's error, and the archive holds its run alone's bytes,
// also where that run fails, whether it fails the call or alone (the library's joined archive of
// rounds), which then holds that run's error (`ReportOutputs::end_rest_alone`; until unit U1b's
// U1BF the archive held what the shared search wrote of it, without the error archive that its
// command line writes: #2222's `utf8_post_later_then_search_fails`). The other formats after the
// failing one, which write no end of their own, keep what the shared search wrote of them.
#[test]
fn a_diverged_archive_ends_in_its_run_alone_where_the_call_fails_before_it() {
    let call = scripted(
        &[("6", false), ("7", false), ("11", false), ("0", false)],
        &[(0, Meets::Run)],
        &[0],
        false,
    );
    assert_eq!(call.result, Err("format 0 alone".to_owned()));
    assert_eq!(call.runs, [None, Some(0), Some(2)]);
    assert_eq!(call.sinks[2], alone_bytes(b"11"));
    assert!(call.sinks[1].is_empty() && call.sinks[3].is_empty());
    assert_eq!(call.posts, b"Warning: first\n");
    // The archive's run alone fails too: its bytes are that run's, the call's error the first
    // format's.
    let both = scripted(
        &[("6", false), ("11", false)],
        &[(0, Meets::Run)],
        &[0, 1],
        false,
    );
    assert_eq!(both.result, Err("format 0 alone".to_owned()));
    assert_eq!(both.runs, [None, Some(0), Some(1)]);
    assert_eq!(both.sinks[1], b"11:0123");
    // A later format's run alone that fails the call, after the archive's whole run alone.
    let later = scripted(
        &[("6", false), ("11", false), ("7", false), ("11", false)],
        &[(0, Meets::Run)],
        &[2],
        false,
    );
    assert_eq!(later.result, Err("format 2 alone".to_owned()));
    assert_eq!(later.runs, [None, Some(0), Some(1), Some(2), Some(3)]);
    assert_eq!(later.sinks[1], alone_bytes(b"11"));
    assert_eq!(later.sinks[3], alone_bytes(b"11"));
    // An archive that fails alone takes its run alone too, before a later format that fails the
    // call; its run's error is its refusal, the call's error the first format's.
    let fails_alone = scripted(
        &[("6", false), ("11", true), ("7", true)],
        &[(0, Meets::Run)],
        &[0],
        false,
    );
    assert_eq!(fails_alone.result, Err("format 0 alone".to_owned()));
    assert_eq!(fails_alone.runs, [None, Some(0), Some(1)]);
    assert_eq!(fails_alone.sinks[1], alone_bytes(b"11"));
    assert!(fails_alone.sinks[2].is_empty());
    assert_eq!(fails_alone.refused, [None, None, None]);
    let refused = scripted(
        &[("6", false), ("11", true)],
        &[(0, Meets::Run)],
        &[0, 1],
        false,
    );
    assert_eq!(refused.result, Err("format 0 alone".to_owned()));
    assert_eq!(refused.runs, [None, Some(0), Some(1)]);
    assert_eq!(refused.sinks[1], b"11:0123");
    assert_eq!(refused.refused, [None, Some("format 1 alone".to_owned())]);
}

// A caller's stop in a run alone that a failed call still owes (`ReportOutputs::end_rest_alone`)
// ends the call as a stop, not with the error before it, and no run is made after it; also where
// the format of that run fails alone. (`FormatRefusal::check` looks once for each error: the first
// format's is look 1, the archive's look 2.)
#[test]
fn a_stop_in_the_archives_run_alone_of_a_failed_call_ends_the_call() {
    use crate::utils::stop::{enter, StopSignal, Stopped};
    let refusal = |_: usize, fails_alone: bool| match fails_alone {
        true => FormatRefusal::FailsAlone,
        false => FormatRefusal::FailsCall,
    };
    for fails_alone in [false, true] {
        for (look, stops) in [(0, false), (2, true)] {
            let _signal = enter(Some(StopSignal::at_look(look)));
            let (call, result) = scripted_by(
                &[("6", false), ("11", fails_alone), ("11", false)],
                &refusal,
                &[(0, Meets::Run)],
                &[0, 1],
                false,
            );
            let error = result.expect_err("a failed call");
            assert_eq!(error.is::<Stopped>(), stops, "{error}");
            let runs: &[Option<usize>] = match stops {
                true => &[None, Some(0), Some(1)],
                false => &[None, Some(0), Some(1), Some(2)],
            };
            assert_eq!(call.runs, runs);
            assert!(!stops || call.refused == [None, None, None]);
        }
    }
}

// A search of a library call of several searches (`api::run`'s searches of its groups, whose
// formats fail the call at their places in it, `FormatRefusal::FailsCallAt` of `SpanCalls`, since
// #2221) diverges as a call of one search: a format whose check meets an error of the call's model
// is its run alone (before, such a search kept the model's error, a text of no format's run
// alone). The error with which a format fails the call there, its run alone's or its own writer's
// (`AloneExact`, not searched again), is noted at its place in the call, by which the call orders
// the errors of its searches (`SpanCalls::after_step`), and each format gets its `FailsCallAt`
// back. Here the search holds the call's formats at places 0 and 2, and a later search the format
// at place 1, which may come before the error at place 2: the call holds that error and goes on
// (keyed by the step's first place instead, 0, it would end the call at once).
#[test]
fn a_search_of_a_call_of_several_searches_diverges_and_keys_its_error_by_place() {
    let calls = SpanCalls::of_steps(vec![Some((0, 0)), Some((2, 0)), Some((0, 1))])
        .expect("the steps take the formats in another order");
    let places = [0, 2];
    let at_places = |at: usize, fails_alone: bool| {
        let refusal = match fails_alone {
            true => FormatRefusal::FailsAlone,
            false => FormatRefusal::FailsCall,
        };
        SpanCalls::refusal(Some(&calls), places[at], refusal)
    };
    let formats = [("6", false), ("7", false)];
    let served = scripted_by(&formats, &at_places, &[], &[], false).0;
    assert_eq!(served.result, Ok(()));
    assert_eq!(served.runs, [None]);
    assert_eq!(served.placed, [true, true]);
    let diverged = scripted_by(&formats, &at_places, &[(1, Meets::Diverge)], &[], false).0;
    assert_eq!(diverged.result, Ok(()));
    assert_eq!(diverged.runs, [None, Some(1)]);
    assert_eq!(diverged.sinks, [alone_bytes(b"6"), alone_bytes(b"7")]);
    assert_eq!(diverged.placed, [true, true]);
    for (meets, runs, own) in [
        (Meets::Diverge, &[None, Some(1)][..], false),
        (Meets::Own, &[None][..], true),
    ] {
        let (call, result) = scripted_by(&formats, &at_places, &[(1, meets)], &[1], false);
        assert_eq!(call.runs, runs, "{own}");
        assert_eq!(call.placed, [true, true], "{own}");
        let error = result.as_ref().map_err(ToString::to_string).unwrap_err();
        match own {
            true => assert!(error.contains("format 1's own"), "{error}"),
            false => assert_eq!(error, "format 1 alone"),
        }
        let mut held = None;
        assert!(
            SpanCalls::after_step(Some(&calls), 0, &mut held, result).is_ok(),
            "{own}: the call holds the error at place 2 for the later search"
        );
        assert_eq!(held.as_ref().map(|(key, _)| *key), Some(2), "{own}");
        let ended = SpanCalls::after_step(Some(&calls), 2, &mut held, Ok(()));
        assert_eq!(
            ended.map_err(|ended| ended.to_string()),
            Err(error),
            "{own}"
        );
    }
}

// One search that takes the call's formats in another order than the call's (under the count
// options the formats above 4 before 0 to 4, `api::run::search_groups`): here the call `[0, 6]`,
// whose search writes outfmt 6, then 0. Its formats carry their places in the call
// (`SpanCalls::of_steps`), and their runs alone are made, and the call fails, in that order: with
// the alone error of the call's first format that fails alone, also where the own error of a format
// that the call has after it (`Meets::Own`) ended the shared search before it came to that format.
// The call's diagnostics stay the posts of the search's first format, whose run alone is made for
// them also where the call has failed before it. Until then (line PSIR's search-order-error-pick,
// 2026-12-26) the search's order decided.
#[test]
fn a_search_in_another_order_than_the_calls_fails_with_the_calls_first_failing_format() {
    let steps = |steps: [(usize, usize); 2]| SpanCalls::of_steps(steps.map(Some).to_vec());
    assert!(steps([(0, 0), (0, 1)]).is_none(), "one search in order");
    assert!(steps([(0, 0), (2, 0)]).is_none(), "two searches in order");
    assert!(SpanCalls::of_steps(vec![None, Some((0, 1)), Some((2, 0))]).is_none());
    let calls = steps([(0, 1), (0, 0)]).expect("one search in another order");
    let places = [1, 0];
    let at_places =
        |at: usize, _: bool| SpanCalls::refusal(Some(&calls), places[at], FormatRefusal::FailsCall);
    let first = &b"Warning: first\n"[..];
    let whole = &b"Warning: first\nWarning: alone 0\n"[..];
    let both = &[(0, Meets::Diverge), (1, Meets::Diverge)][..];
    // (what the shared search meets, the formats whose runs alone fail, the call's error, the
    // searches, the call's diagnostics), each place the search's.
    type Case<'c> = (
        &'c [(usize, Meets)],
        &'c [usize],
        &'c str,
        &'c [Option<usize>],
        &'c [u8],
    );
    let cases: [Case<'_>; 6] = [
        (
            both,
            &[0, 1],
            "format 1 alone",
            &[None, Some(1), Some(0)],
            first,
        ),
        (
            both,
            &[1],
            "format 1 alone",
            &[None, Some(1), Some(0)],
            whole,
        ),
        (
            both,
            &[0],
            "format 0 alone",
            &[None, Some(1), Some(0)],
            first,
        ),
        (
            &[(0, Meets::Own)],
            &[1],
            "format 1 alone",
            &[None, Some(1)],
            first,
        ),
        (
            &[(0, Meets::Own)],
            &[],
            "Error: format 0's own",
            &[None, Some(1)],
            first,
        ),
        (
            &[(0, Meets::Diverge), (1, Meets::Own)],
            &[0],
            "Error: format 1's own",
            &[None, Some(0)],
            first,
        ),
    ];
    for (meets, alone_fails, expected, runs, posts) in cases {
        let formats = [("6", false), ("0", false)];
        let (call, result) = scripted_by(&formats, &at_places, meets, alone_fails, false);
        let case = format!("{expected}, {alone_fails:?} fail alone, runs {runs:?}");
        let mut held = None;
        let ended = SpanCalls::after_step(Some(&calls), 0, &mut held, result);
        let error = ended
            .expect_err("the call ends at its one search")
            .to_string();
        assert!(error.contains(expected), "{case}: {error}");
        assert_eq!(call.runs, runs, "{case}");
        assert_eq!(call.posts, posts, "{case}");
        assert_eq!(call.placed, [true, true], "{case}: the refusals given back");
    }
}

// An archive that fails alone (the library's joined archive of rounds) and that the shared search
// was writing at another format's own error is not searched again, also where its place in the
// search is below that format's place in the call: here outfmt 6 at place 2 of the call, psiblast's
// `[0, 1, 6, 11]` with `-num_descriptions 3`.
#[test]
fn an_own_error_leaves_an_archive_that_fails_alone_as_written() {
    let calls = SpanCalls::of_steps(vec![Some((0, 1)), Some((0, 2)), Some((0, 0))])
        .expect("one search in another order");
    let joined = |_: usize, fails_alone: bool| match fails_alone {
        true => FormatRefusal::FailsAlone,
        false => SpanCalls::refusal(Some(&calls), 2, FormatRefusal::FailsCall),
    };
    let formats = [("6", false), ("11", true)];
    let (call, result) = scripted_by(&formats, &joined, &[(0, Meets::Own)], &[], false);
    assert!(result
        .unwrap_err()
        .to_string()
        .contains("Error: format 0's own"));
    assert_eq!(call.runs, [None], "the archive is not searched again");
}

// Where a format that the call has before the search's first one fails the call, the first format
// takes its run alone for the call's diagnostics in the call's first search only: a later search's
// posts are no one's. An archive takes its run alone for its end in both.
#[test]
fn a_later_search_of_a_failed_call_runs_no_format_for_its_posts() {
    let calls =
        SpanCalls::of_steps(vec![Some((0, 1)), Some((0, 0))]).expect("one search in another order");
    let ordered =
        |at: usize, _: bool| SpanCalls::refusal(Some(&calls), 1 - at, FormatRefusal::FailsCall);
    let both = &[(0, Meets::Diverge), (1, Meets::Diverge)][..];
    for (first, later, runs) in [
        ("6", false, &[None, Some(1), Some(0)][..]),
        ("6", true, &[None, Some(1)][..]),
        ("11", true, &[None, Some(1), Some(0)][..]),
    ] {
        let formats = [(first, false), ("0", false)];
        let (call, result) = scripted_search(&formats, &ordered, both, &[1], (false, later));
        let case = format!("outfmt {first} first, a later search: {later}");
        assert_eq!(result.unwrap_err().to_string(), "format 1 alone", "{case}");
        assert_eq!(call.runs, runs, "{case}");
    }
}

// A call whose shared search takes the formats of its two scope spans apart
// (`ReportOutputs::search_apart`: outfmt 5, and the others) and ends at a format's own error: the
// formats that the search takes after that one, and that the call has before it, take their runs
// alone, those of the later search among them, which the error kept from running (outfmt 5 in
// `[6, 5, 7]`, whose alone error is the call's, as dev gave it). No other format is searched
// again: not one that the call has after the error, and not one of the first search where the error
// is the later one's, as the first search wrote it whole.
#[test]
fn an_own_error_in_a_call_searched_apart_runs_the_formats_before_it_not_come_to() {
    // The formats in the search's order, their places in the call, the format whose own error ends
    // the search, that whose run alone fails, the call's error, the searches, the formats whole.
    type Case<'c> = (
        &'c [&'c str],
        &'c [usize],
        &'c str,
        &'c str,
        &'c str,
        &'c [Option<usize>],
        &'c [&'c str],
    );
    let cases: [Case<'_>; 5] = [
        (
            &["6", "5", "7"],
            &[0, 1, 2],
            "7",
            "5",
            "5 alone",
            &[None, Some(1)],
            &["6"],
        ),
        (
            &["6", "5", "7"],
            &[0, 1, 2],
            "7",
            "",
            "7's own",
            &[None, Some(1)],
            &["6", "5"],
        ),
        (
            &["5", "6", "11"],
            &[0, 1, 2],
            "5",
            "6",
            "5's own",
            &[None],
            &[],
        ),
        // Under the count options, the call `[0, 6, 5]`: the own error of outfmt 5, then of 6.
        (
            &["6", "5", "0"],
            &[1, 2, 0],
            "5",
            "",
            "5's own",
            &[None],
            &["6", "0"],
        ),
        (
            &["6", "5", "0"],
            &[1, 2, 0],
            "6",
            "",
            "6's own",
            &[None, Some(2)],
            &["0"],
        ),
    ];
    for (formats, places, own, alone_fails, expected, runs, whole) in cases {
        let mut steps = vec![None; places.len()];
        for (slot, &place) in places.iter().enumerate() {
            steps[place] = Some((0, slot));
        }
        let calls = SpanCalls::of_steps(steps);
        let mut sinks = vec![Vec::new(); formats.len()];
        let mut posts = Vec::new();
        let mut searched = Vec::new();
        let result = {
            let mut outputs = ReportOutputs {
                other_outfmts: &[],
                html_posts: None,
                formats: (formats.iter().zip(places).zip(sinks.iter_mut()))
                    .map(|((outfmt, &place), sink)| FormatOutput {
                        outfmt: outfmt.as_bytes(),
                        sink: OutputSink::Writer(sink),
                        refusal: SpanCalls::refusal(
                            calls.as_ref(),
                            place,
                            FormatRefusal::FailsCall,
                        ),
                    })
                    .collect(),
                diagnostics: &mut posts,
                later_warnings: None,
                hits: None,
                observer: None,
            };
            outputs.search_formats_alone(&mut |place, outputs| {
                searched.push(place);
                let search = |outputs: &mut ReportOutputs<'_>| -> anyhow::Result<()> {
                    for format in outputs.formats.iter_mut() {
                        let outfmt = std::str::from_utf8(format.outfmt)?;
                        let OutputSink::Writer(writer) = &mut format.sink else {
                            panic!("the call's writers")
                        };
                        let written = match place {
                            None if outfmt == own => {
                                Err(crate::api::local_blast::AloneExact::error(
                                    crate::cli::NativeError {
                                        exit: 255,
                                        message: format!("Error: {outfmt}'s own\n").into_bytes(),
                                    },
                                ))
                            }
                            Some(_) if outfmt == alone_fails => {
                                Err(anyhow::anyhow!("{outfmt} alone"))
                            }
                            _ => (writer.write_all(&alone_bytes(format.outfmt)))
                                .map_err(anyhow::Error::from),
                        };
                        format.refusal.check(written)?;
                    }
                    Ok(())
                };
                match place {
                    None => outputs.search_apart(&mut |_, view| search(view)),
                    Some(_) => search(outputs),
                }
            })
        };
        let case = format!("{formats:?} at {places:?}, {own}'s own, {alone_fails:?} fails alone");
        let error = result.expect_err("the call fails").to_string();
        assert!(error.contains(expected), "{case}: {error}");
        assert_eq!(searched, runs, "{case}");
        for (outfmt, sink) in formats.iter().zip(&sinks) {
            let bytes = match whole.contains(outfmt) {
                true => alone_bytes(outfmt.as_bytes()),
                false => Vec::new(),
            };
            assert_eq!(*sink, bytes, "{case}: outfmt {outfmt}");
        }
    }
}

// The call's diagnostics are its first format's posts whatever the call's end (PLAN_X72H U7b: the
// first format's diagnostics are its run alone's standard error): where a later format that fails
// the call fails it after the first format's run alone, the call fails with the later format's error
// and posts the first format's run alone's posts; where the run's own error comes after the shared
// search posted (`Late`: a later batch's crash after the reports of the batches before, TBLASTN's
// `tc_pst_n` of `diverge.rs`), the posts that the first format's run alone, stopped earlier, does not
// make are not the call's (until unit U1b's ws run 6 they were written through and stayed).
#[test]
fn the_calls_diagnostics_are_its_first_formats_posts_at_any_end() {
    let later = scripted(
        &[("6", false), ("7", false)],
        &[(0, Meets::Run)],
        &[1],
        false,
    );
    assert_eq!(later.result, Err("format 1 alone".to_owned()));
    assert_eq!(later.runs, [None, Some(0), Some(1)]);
    assert_eq!(later.sinks[0], alone_bytes(b"6"));
    assert_eq!(later.posts, b"Warning: first\nWarning: alone 0\n");
    let late = scripted(
        &[("6", true), ("7", false)],
        &[(0, Meets::Late)],
        &[0],
        false,
    );
    assert_eq!(late.result, Ok(()));
    assert_eq!(late.runs, [None, Some(1), Some(0)]);
    assert_eq!(late.sinks[1], alone_bytes(b"7"));
    assert_eq!(late.refused, [Some("format 0 alone".to_owned()), None]);
    assert_eq!(late.posts, b"Warning: first\n");
    // A first format that the late error did not reach alone (it writes alone) posts its run
    // alone's posts, not the shared search's last.
    let whole = scripted(
        &[("6", true), ("7", false)],
        &[(0, Meets::Late)],
        &[],
        false,
    );
    assert_eq!(whole.result, Ok(()));
    assert_eq!(whole.sinks, [alone_bytes(b"6"), alone_bytes(b"7")]);
    assert_eq!(whole.posts, b"Warning: first\nWarning: alone 0\n");
}

/// A writer whose bytes a test reads while the writer is lent out (`strategy_call`).
#[derive(Clone, Default)]
struct SharedBytes(Arc<std::sync::Mutex<Vec<u8>>>);

impl SharedBytes {
    fn bytes(&self) -> Vec<u8> {
        self.0.lock().unwrap().clone()
    }
}

impl Write for SharedBytes {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.0.lock().unwrap().extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// Diverges the first format of `outputs` (an error of the call's model at its check).
fn diverge_first(outputs: &mut ReportOutputs<'_>) -> anyhow::Result<()> {
    let model = anyhow::anyhow!("the call's model of format 0");
    assert!(!outputs.formats[0].refusal.check(Err(model))?);
    Ok(())
}

/// A call of outfmt 6 (failing the call) and 7 (failing alone) whose shared search posts
/// `Warning: start`, writes its strategy file (`strategy::CallStrategy::writing_file`, as the
/// run's export does each write of the file) and posts `Warning: end`; its first format diverges
/// before that write (`Some(true)`), after it (`Some(false)`) or not (`None`); a run alone posts
/// `alone`. The call's result, the call's diagnostics at the write and after the call.
fn strategy_call(
    first_diverges: Option<bool>,
    alone: &'static [u8],
) -> (Result<(), String>, Vec<u8>, Vec<u8>) {
    let diagnostics = SharedBytes::default();
    let mut caller = diagnostics.clone();
    let mut sinks = vec![Vec::new(); 2];
    let mut seen = Vec::new();
    let result = {
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: [("6", false), ("7", true)]
                .iter()
                .zip(sinks.iter_mut())
                .map(|(&(outfmt, fails_alone), sink)| FormatOutput {
                    outfmt: outfmt.as_bytes(),
                    sink: OutputSink::Writer(sink),
                    refusal: match fails_alone {
                        true => FormatRefusal::FailsAlone,
                        false => FormatRefusal::FailsCall,
                    },
                })
                .collect(),
            diagnostics: &mut caller,
            later_warnings: None,
            hits: None,
            observer: None,
        };
        outputs.search_formats_alone(&mut |place, outputs| {
            match place {
                Some(_) => outputs.diagnostics.write_all(alone)?,
                None => {
                    outputs.diagnostics.write_all(b"Warning: start\n")?;
                    if first_diverges == Some(true) {
                        diverge_first(outputs)?;
                    }
                    let (call, _) = outputs.call_strategy().expect("a shared search's file");
                    call.writing_file(&mut *outputs.diagnostics, |_| Ok(()))?;
                    seen = diagnostics.bytes();
                    if first_diverges == Some(false) {
                        diverge_first(outputs)?;
                    }
                    outputs.diagnostics.write_all(b"Warning: end\n")?;
                }
            }
            for format in outputs.formats.iter_mut() {
                if format.refusal.refused() {
                    continue;
                }
                let OutputSink::Writer(writer) = &mut format.sink else {
                    panic!("the call's writers")
                };
                writer.write_all(&alone_bytes(format.outfmt))?;
            }
            Ok(())
        })
    };
    assert_eq!(sinks, [alone_bytes(b"6"), alone_bytes(b"7")]);
    (
        result.map_err(|error| error.to_string()),
        seen,
        diagnostics.bytes(),
    )
}

// The posts that a call's shared search holds reach the call's diagnostics where the run writes
// its strategy file (`strategy::CallStrategy::writing_file`, the run's export's each write of the
// file), while the call's first format has not diverged: the posts before a batch's start,
// which its command line writes before the request, into a file that may be its `-logfile`'s too
// (LOSAT Web's TBLASTX with `-logfile` and `-export_search_strategy` of one file, whose request
// covers the log's warning as on the command line: the adapter's tests
// `strategy_target_sees_runs_files_for_logfile` and
// `a_strategy_file_that_another_run_file_names_is_the_command_lines_file`, which failed in ws run 7
// of unit U1b with the warning after the request). A first format that diverged gives the call's
// posts after those by its run alone, which begins with them; one that does not is LOSAT's internal
// error, not other posts.
#[test]
fn the_posts_before_a_write_of_the_strategy_file_reach_the_calls_diagnostics_first() {
    let whole = strategy_call(None, b"");
    assert_eq!(
        whole,
        (
            Ok(()),
            b"Warning: start\n".to_vec(),
            b"Warning: start\nWarning: end\n".to_vec()
        )
    );
    let alone: &[u8] = b"Warning: start\nWarning: alone\n";
    let before = strategy_call(Some(true), b"Warning: start\nWarning: alone\n");
    assert_eq!(before, (Ok(()), Vec::new(), alone.to_vec()));
    let after = strategy_call(Some(false), b"Warning: start\nWarning: alone\n");
    assert_eq!(
        after,
        (Ok(()), b"Warning: start\n".to_vec(), alone.to_vec())
    );
    let unlike = strategy_call(Some(false), b"Warning: alone\n");
    assert_eq!(
        unlike.0,
        Err(
            "LOSAT internal error: the posts that a call's shared search wrote before a write of \
             its strategy file are not those of its first format's run alone"
                .to_owned()
        )
    );
}

/// The file of `-logfile` and `-export_search_strategy` of one name (LOSAT Web's TBLASTX), as one
/// stream of what a run writes to it in its order (`strategy_file_of`): the posts that reach the
/// call's diagnostics and each request of the strategy file, written as the query id it holds.
struct FileLog(SharedBytes);

impl FileLog {
    /// The query id of the request `bytes` (its first `local str`).
    fn request_id(bytes: &[u8]) -> String {
        let text = String::from_utf8_lossy(bytes);
        let start = text
            .find("local str \"")
            .map_or(0, |at| at + "local str \"".len());
        text[start..]
            .split('"')
            .next()
            .unwrap_or_default()
            .to_owned()
    }
}

impl crate::report::archive::strategy::StrategySink for FileLog {
    fn write_request(
        &mut self,
        bytes: &[u8],
        _pieces: &[crate::report::serial::encoder::BufferPiece],
        posts: &[(u64, Vec<u8>)],
        diagnostics: &mut dyn Write,
        archive: Option<&crate::report::archive::ArchiveHandle>,
    ) -> io::Result<()> {
        crate::report::ostream::emit_strategy_posts(posts, None, diagnostics, archive)?;
        writeln!(self.0, "[request {}]", Self::request_id(bytes))
    }

    fn write_partial(
        &mut self,
        bytes: &[u8],
        pieces: &[crate::report::serial::encoder::BufferPiece],
        posts: &[(u64, Vec<u8>)],
        _end: crate::report::ostream::DocumentEnd,
        diagnostics: &mut dyn Write,
        archive: Option<&crate::report::archive::ArchiveHandle>,
    ) -> io::Result<()> {
        self.write_request(bytes, pieces, posts, diagnostics, archive)
    }
}

/// How the scripted searches of `strategy_batches` meet outfmt 6 in the second of their three
/// query batches.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Second {
    /// It writes.
    Writes,
    /// The call's model diverges it in the call's shared search; alone it writes.
    Model,
    /// Its own error, at which every run of it stops (its command line's run alone too).
    Stops,
    /// The shared search's own error, before the third batch's reading; alone it writes.
    Run,
}

/// A run of the scripted search of `strategy_file_of`, whose export of the strategy file is
/// `export`: three query batches of one query each (`b0`, `b1`, `b2`; `b0`'s title holds 0xE9,
/// which its request posts as NCBI's replaced byte when it is written), each made a request, read
/// (`Warning: batch <n>`), started (its request released, `StrategyExport::write_posts`) and
/// reported in each format (`<n>`), outfmt 6 in the second batch as `second` says; `shared`: the
/// call's shared search.
fn strategy_batches(
    outputs: &mut ReportOutputs<'_>,
    export: &crate::report::archive::strategy::StrategyExport,
    shared: bool,
    second: Second,
) -> anyhow::Result<()> {
    use crate::report::archive::writer::{RequestInputs, RequestQueries};
    for batch in 0..3usize {
        if shared && second == Second::Run && batch == 2 {
            anyhow::bail!("the run's own error");
        }
        let title: &[u8] = match batch {
            0 => b"q caf\xe9",
            _ => b"q",
        };
        let queries = [crate::report::archive::bioseq::BioseqInput {
            id: ["b0", "b1", "b2"][batch],
            ids: None,
            seq_loc: None,
            defline: std::borrow::Cow::Owned([&b">"[..], title].concat()),
            title,
            letters: crate::report::archive::bioseq::BioseqLetters::Ascii(b"MWCHWCMWCHWC"),
            protein: true,
            hist: false,
        }];
        let request = RequestInputs {
            queries: RequestQueries::Bioseqs(&queries),
            subjects: None,
            listed_subjects: crate::report::db_subject::ArchiveListing::own(),
            found_subjects: &[],
            required: None,
            lcase_masks: &[],
        };
        export.write_request(batch..batch + 1, &request)?;
        writeln!(outputs.diagnostics, "Warning: batch {batch}")?;
        export.write_posts(&mut *outputs.diagnostics, None)?;
        export.note_searched(batch..batch + 1, None)?;
        for format in outputs.formats.iter_mut() {
            if format.refusal.refused() {
                continue;
            }
            let six = format.outfmt == b"6";
            let checked = match (six, batch, second) {
                (true, 1, Second::Model) if shared => {
                    Err(anyhow::anyhow!("the call's model of outfmt 6"))
                }
                (true, 1, Second::Stops) => Err(anyhow::anyhow!("outfmt 6 stops at batch 1")),
                _ => Ok(()),
            };
            if format.refusal.check(checked)? {
                let OutputSink::Writer(writer) = &mut format.sink else {
                    panic!("the call's writers")
                };
                writeln!(writer, "{batch}")?;
            }
        }
    }
    Ok(())
}

/// A scripted call of `formats` (`-outfmt` value, whether it fails alone) with a strategy file
/// (`strategy_batches`, outfmt 6 in the second batch as `second` says): its result and what it
/// writes to the file of `-logfile` and `-export_search_strategy` of one name (`FileLog`), its
/// diagnostics and its strategy file's requests in their order. Each search is a run of records
/// (`ReportOutputs::run_records`), the call's with the call's export, a run alone with one of the
/// same request written nowhere (as `alone_command` makes it).
fn strategy_file_of(formats: &[(&str, bool)], second: Second) -> (Result<(), String>, String) {
    use crate::report::archive::read::import::StrategyArgs as _;
    use crate::report::archive::strategy::StrategyExport;
    let file = SharedBytes::default();
    let export = StrategyExport::new(
        Box::new(FileLog(file.clone())),
        &crate::report::archive::options::OptionInputs::new(
            crate::blastinput::app::Program::Blastp,
            "blastp",
        ),
        Some(b"d"),
        crate::report::archive::OptionsHandle::default(),
    );
    let mut diagnostics = file.clone();
    let mut sinks = vec![Vec::new(); formats.len()];
    let result = {
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: formats
                .iter()
                .zip(sinks.iter_mut())
                .map(|(&(outfmt, fails_alone), sink)| FormatOutput {
                    outfmt: outfmt.as_bytes(),
                    sink: OutputSink::Writer(sink),
                    refusal: match fails_alone {
                        true => FormatRefusal::FailsAlone,
                        false => FormatRefusal::FailsCall,
                    },
                })
                .collect(),
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
        };
        outputs.search_formats_alone(&mut |place, outputs| {
            let mut own = Some(export.clone());
            if place.is_some() {
                StrategyExport::later_search(&mut own);
            }
            let own = own.expect("the run's export");
            let shared = place.is_none() && outputs.formats.len() > 1;
            let args = crate::algorithm::blastp::BlastpArgs::defaults()?;
            outputs.run_records(args, Some(&own), None, false, |_, outputs| {
                strategy_batches(outputs, &own, shared, second)
            })
        })
    };
    (
        result.map_err(|error| error.to_string()),
        String::from_utf8_lossy(&file.bytes()).into_owned(),
    )
}

// The call's strategy file is what its first format's command line writes (unit U1b, ws run 8's
// round, HANDOVER U1BC8 Next 6): the call's shared search writes it until the first format ends in
// its run alone (an error diverged it, `Model` and `Stops`, or the shared search's own error does,
// `Run`), and that run alone writes the requests of its later batches at their starts, after its
// posts, which reach the call's diagnostics as it makes them; the posts of a request's replaced
// bytes reach them as the request is written. In the file of `-logfile` and
// `-export_search_strategy` of one name (LOSAT Web's TBLASTX), which shows each order, the call
// writes what outfmt 6's command line alone writes. Before: the shared search wrote every batch's
// request (one that the command line never reaches, `Stops`, and the run alone's posts after all
// of them, `Model`), a run alone wrote its requests nowhere (`Run`), and the shared search's posts
// of a request's replaced bytes came after the request (every case).
#[test]
fn the_calls_strategy_file_is_its_first_formats_command_lines() {
    let unlike: Vec<String> = [Second::Writes, Second::Model, Second::Stops, Second::Run]
        .into_iter()
        .filter_map(|second| {
            let alone = strategy_file_of(&[("6", false)], second);
            let call = strategy_file_of(&[("6", false), ("7", true)], second);
            (call != alone).then(|| format!("{second:?}: the call {call:?}, alone {alone:?}"))
        })
        .collect();
    assert!(unlike.is_empty(), "{}", unlike.join("\n"));
    // The command line's run of the script: the batches' requests, each after the batch's reading
    // and with its posts first; where outfmt 6 stops in the second batch, its error after the
    // second request.
    let (result, file) = strategy_file_of(&[("6", false)], Second::Writes);
    assert_eq!(result, Ok(()));
    let posted = file.find("803.7").expect("the post of the replaced byte");
    assert!(
        file.starts_with("Warning: batch 0\n")
            && posted < file.find("[request b0]").expect("the first request"),
        "{file}"
    );
    assert!(
        file.ends_with("Warning: batch 1\n[request b1]\nWarning: batch 2\n[request b2]\n"),
        "{file}"
    );
    let (result, file) = strategy_file_of(&[("6", false)], Second::Stops);
    assert_eq!(result, Err("outfmt 6 stops at batch 1".to_owned()));
    assert!(file.ends_with("Warning: batch 1\n[request b1]\n"), "{file}");
}

// An error of a format's own writer, with which its run alone ends alike (`AloneExact`: R0's XML
// header of a UTF-8 query title), fails the call or the format alone at once, without a run alone
// of it: the call of a FailsCall format so fails with that error (its mark taken off), the error of
// a FailsAlone format is its refusal. A FailsCall format before it that diverged still runs alone
// first, and its failing run alone's error comes first.
#[test]
fn an_error_of_a_formats_own_writer_is_not_searched_again() {
    let own = |result: &Result<(), String>, at: usize| {
        result
            .as_ref()
            .err()
            .is_some_and(|error| error.contains(&format!("format {at}'s own")))
    };
    let call = scripted(&[("5", false), ("6", true)], &[(0, Meets::Own)], &[], false);
    assert!(own(&call.result, 0), "{:?}", call.result);
    assert_eq!(call.runs, [None]);
    let alone = scripted(&[("6", false), ("5", true)], &[(1, Meets::Own)], &[], false);
    assert_eq!(alone.result, Ok(()));
    assert_eq!(alone.runs, [None]);
    assert_eq!(alone.refused[0], None);
    assert!(
        alone.refused[1]
            .as_deref()
            .is_some_and(|error| error.contains("format 1's own")),
        "{:?}",
        alone.refused
    );
    let before = scripted(
        &[("6", false), ("5", false)],
        &[(0, Meets::Diverge), (1, Meets::Own)],
        &[0],
        false,
    );
    assert_eq!(before.result, Err("format 0 alone".to_owned()));
    assert_eq!(before.runs, [None, Some(0)]);
    let passes = scripted(
        &[("6", false), ("5", false)],
        &[(0, Meets::Diverge), (1, Meets::Own)],
        &[],
        false,
    );
    assert!(own(&passes.result, 1), "{:?}", passes.result);
    assert_eq!(passes.runs, [None, Some(0)]);
    // The own error of outfmt 5 in the first query batch ends the search at once: outfmt 6, written
    // until then, whose run alone would fail (in a later batch only, as the search met no error of
    // it), is not searched for that, and the call's error is outfmt 5's (L2 of
    // docs/decisions/OWNER_DECISIONS.d/2285.md).
    let later_batch = scripted(
        &[("6", false), ("5", false)],
        &[(1, Meets::Own)],
        &[0],
        false,
    );
    assert!(own(&later_batch.result, 1), "{:?}", later_batch.result);
    assert_eq!(later_batch.runs, [None]);
    // The mark is the error's root cause under its `NativeError`, whose text and downcasts it
    // leaves; a format's check takes it off.
    let marked = crate::api::local_blast::AloneExact::error(crate::cli::NativeError {
        exit: 255,
        message: b"Error: own\n".to_vec(),
    });
    assert!(marked.to_string().contains("Error: own"));
    assert_eq!(
        marked
            .downcast_ref::<crate::cli::NativeError>()
            .map(|native| native.exit),
        Some(255)
    );
    let mut refusal = FormatRefusal::FailsCall;
    let given = refusal.check(Err(marked)).unwrap_err();
    assert_eq!(given.chain().count(), 1);
    assert!(given.downcast_ref::<crate::cli::NativeError>().is_some());
}

/// A writer that takes its first `left` bytes and fails from there (a full disk).
struct Full {
    taken: Vec<u8>,
    left: usize,
}

impl Write for Full {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if self.left == 0 {
            return Err(io::Error::other("full"));
        }
        let taken = buf.len().min(self.left);
        self.left -= taken;
        self.taken.extend_from_slice(&buf[..taken]);
        Ok(taken)
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

// A failed write of the caller's writer of a format is the format's own error, met at the same byte
// by its run alone, which writes into that writer after the bytes already written: it fails the
// call at the format's place (FailsCall), or the format alone (FailsAlone), at once, without a run
// alone, so that the refusals keep the order in which the shared search met them (the library's
// joined archives, `joined_ends`).
#[test]
fn a_failed_write_of_a_formats_writer_is_not_searched_again() {
    for fails_alone in [false, true] {
        let mut full = Full {
            taken: Vec::new(),
            left: 3,
        };
        let mut other = Vec::new();
        let mut posts = Vec::new();
        let mut runs = Vec::new();
        let (result, refused) = {
            let mut outputs = ReportOutputs {
                other_outfmts: &[],
                html_posts: None,
                formats: vec![
                    FormatOutput {
                        outfmt: b"6",
                        sink: OutputSink::Writer(&mut other),
                        refusal: FormatRefusal::FailsCall,
                    },
                    FormatOutput {
                        outfmt: b"7",
                        sink: OutputSink::Writer(&mut full),
                        refusal: match fails_alone {
                            true => FormatRefusal::FailsAlone,
                            false => FormatRefusal::FailsCall,
                        },
                    },
                ],
                diagnostics: &mut posts,
                later_warnings: None,
                hits: None,
                observer: None,
            };
            let result = outputs.search_formats_alone(&mut |place, outputs| {
                runs.push(place);
                for format in outputs.formats.iter_mut() {
                    if format.refusal.refused() {
                        continue;
                    }
                    let whole = alone_bytes(format.outfmt);
                    let OutputSink::Writer(writer) = &mut format.sink else {
                        panic!("the call's writers")
                    };
                    let written = writer.write_all(&whole).map_err(anyhow::Error::from);
                    format.refusal.check(written)?;
                }
                Ok(())
            });
            let refused: Vec<Option<String>> = outputs
                .formats
                .iter_mut()
                .map(|format| format.refusal.take_refused().map(|error| error.to_string()))
                .collect();
            (result.map_err(|error| error.to_string()), refused)
        };
        assert_eq!(runs, [None], "{fails_alone}: no run alone");
        match fails_alone {
            false => assert_eq!(result, Err("full".to_owned())),
            true => {
                assert_eq!(result, Ok(()));
                assert_eq!(refused, [None, Some("full".to_owned())]);
            }
        }
        assert_eq!(full.taken, b"7:0", "{fails_alone}");
        assert_eq!(other, alone_bytes(b"6"), "{fails_alone}");
    }
}

// The run alone of a diverged format gives the call's observer the events of its rows after those
// that the shared search gave of the format, by their count: also where the shared search gave
// the events of rows whose bytes it did not write, no event comes twice and none is lost.
#[test]
fn a_diverged_formats_events_come_once() {
    for meets in [Meets::Diverge, Meets::Drop] {
        let call = scripted(&[("6", false), ("0", true)], &[(1, meets)], &[], true);
        assert_eq!(call.result, Ok(()));
        assert_eq!(call.sinks, [alone_bytes(b"6"), alone_bytes(b"0")]);
        let mut of_later: Vec<(HspIndex, bool)> = call
            .events
            .iter()
            .filter(|(format, ..)| *format == 1)
            .map(|&(_, hsp, begin)| (hsp, begin))
            .collect();
        of_later.sort();
        assert_eq!(
            of_later,
            [(0, false), (0, true), (1, false), (1, true)],
            "each event of the diverged format once"
        );
    }
}

// The side files of outfmt 13 and 14 given to a receiver (`OutputSink::Files`, LOSAT Web's) of a
// diverged format: its run alone gives the receiver only those after the ones that the shared
// search gave, so each side file reaches it once.
#[test]
fn a_diverged_formats_side_files_reach_the_receiver_once() {
    use crate::report::blast_xml2::{SideFileSink, SideFiles, Xml2Kind};
    let received = std::sync::Arc::new(Received::default());
    let mut master = Vec::new();
    let mut other = Vec::new();
    let mut posts = Vec::new();
    let mut runs = Vec::new();
    let result = {
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: vec![
                FormatOutput {
                    outfmt: b"6",
                    sink: OutputSink::Writer(&mut other),
                    refusal: FormatRefusal::FailsCall,
                },
                FormatOutput {
                    outfmt: b"14",
                    sink: OutputSink::Files(
                        &mut master,
                        SideFileSink::new("results", received.clone()),
                    ),
                    refusal: FormatRefusal::FailsAlone,
                },
            ],
            diagnostics: &mut posts,
            later_warnings: None,
            hits: None,
            observer: None,
        };
        outputs.search_formats_alone(&mut |place, outputs| {
            runs.push(place);
            let at = outputs.formats.len() - 1;
            let format = &mut outputs.formats[at];
            let side = format.sink.side_files().expect("the receiver").clone();
            let mut files = side.side_files(Xml2Kind::Files14);
            files.write_file(1, b"<a/>")?;
            let checked = match place {
                None => Err(anyhow::anyhow!("the call's model of the second report")),
                Some(_) => Ok(()),
            };
            if format.refusal.check(checked)? {
                files.write_file(2, b"<b/>")?;
            }
            Ok(())
        })
    };
    assert!(result.is_ok(), "{result:?}");
    assert_eq!(runs, [None, Some(1)]);
    assert_eq!(
        *received.0.lock().unwrap(),
        [b"results_1.xml".to_vec(), b"results_2.xml".to_vec()]
    );
}

// The command of a format's run alone keeps every option and writes the search strategy nowhere;
// psiblast's PSSM files are its first format's: that run writes them again from their start,
// numbered anew, and any other run alone keeps none (PLAN_X72H rule 3; review RV_U1A finding 5).
#[test]
fn the_command_of_a_run_alone_writes_the_pssm_files_of_the_first_format_only() {
    use crate::algorithm::psiblast::pssm::PssmVersions;
    use crate::report::run_files::{PssmTarget, RunFileOption, RunFiles};
    let call = psiblast(&[
        "-num_iterations",
        "2",
        "-out_pssm",
        "p.asn",
        "-save_each_pssm",
    ]);
    take_next_file(&pssm_options(&call));
    let Commands::Psiblast(first) = alone_command(Commands::Psiblast(call.clone()), true) else {
        panic!("psiblast's command")
    };
    assert!(first.pssm_versions == PssmVersions::default());
    assert!(first.pssm_versions != call.pssm_versions);
    assert!(matches!(first.pssm_run_files, RunFiles::Disk));
    let Commands::Psiblast(later) = alone_command(Commands::Psiblast(call.clone()), false) else {
        panic!("psiblast's command")
    };
    assert!(later.pssm_versions == PssmVersions::default());
    assert!(
        later
            .pssm_run_files
            .pssm_target(RunFileOption::OutPssm.flag(), std::ffi::OsStr::new("p.asn"))
            == PssmTarget::Discard
    );
}

// deltablast's PSSM files too: a run alone of the first format numbers them anew, the archive's
// rerun keeps none and numbers them in streams of its own.
#[test]
fn the_commands_of_deltablast_write_no_pssm_file_twice() {
    use crate::algorithm::psiblast::pssm::PssmVersions;
    use crate::report::run_files::RunFiles;
    let mut argv = vec!["losat", "deltablast", "-query", "q.faa", "-db", "d"];
    argv.extend([
        "-num_iterations",
        "2",
        "-out_pssm",
        "p.asn",
        "-save_each_pssm",
    ]);
    let call = match crate::cli::try_parse_from(argv).expect("argv").command {
        Commands::Deltablast(args) => args,
        other => panic!("{other:?}"),
    };
    let options = |args: &crate::algorithm::deltablast::DeltablastArgs| {
        let args = args.clone().into_blastp_args().expect("the arguments");
        args.psiblast_pssm.expect("the PSSM options")
    };
    take_next_file(&options(&call));
    assert!(call.pssm_versions != PssmVersions::default());
    let of = |command| match command {
        Commands::Deltablast(args) => args,
        other => panic!("{other:?}"),
    };
    let first = of(alone_command(Commands::Deltablast(call.clone()), true));
    assert!(first.pssm_versions == PssmVersions::default());
    assert!(matches!(options(&first).run_files, RunFiles::Disk));
    let rerun = of(rerun_command(Commands::Deltablast(call.clone())));
    assert!(rerun.pssm_versions == PssmVersions::default());
    assert!(matches!(call.pssm_run_files, RunFiles::Disk));
    assert!(!matches!(options(&rerun).run_files, RunFiles::Disk));
}

/// An observer that keeps the queries whose statistics (`FormatObserver::query_stats`), whose
/// pattern positions (`FormatObserver::phi_pattern_positions`) and whose messages
/// (`FormatObserver::search_messages`, with their number) it is given, and whether a list
/// restricted the database of each `FormatObserver::database_subjects`.
#[derive(Default)]
struct Stats(Vec<usize>, Vec<usize>, Vec<(usize, usize)>, Vec<bool>);

impl FormatObserver for Stats {
    fn hsp_begin(&mut self, _format: usize, _hsp: HspIndex) {}

    fn hsp_end(&mut self, _format: usize, _hsp: HspIndex) {}

    fn query_stats(&mut self, q_idx: usize, _stats: XmlStats) {
        self.0.push(q_idx);
    }

    fn phi_pattern_positions(&mut self, query: usize, _positions: Vec<u64>) {
        self.1.push(query);
    }

    fn search_messages(
        &mut self,
        q_idx: usize,
        messages: Vec<crate::report::query_warnings::SearchMessage>,
    ) {
        self.2.push((q_idx, messages.len()));
    }

    fn database_subjects(&mut self, _subjects: Vec<ReportedSubject>, listed: bool) {
        self.3.push(listed);
    }
}

// The call's hit list and the search's own events (no format's, here the queries' statistics,
// messages and pattern positions) come once: from the shared search where it gave them, else from
// the runs alone after those that the call's searches gave, where the shared search ended at an
// error of its own (K10's archive bail, K12's prefetch limit, TX17's outfmt 17) before giving them
// all. Each search of the script gives two hit lists, each after its query's statistics; the
// shared search gives none (`before`) or the first only before its error, or both where a format
// diverges. The second query has a message in the scope of a run alone only (as outfmt 5's, where
// it repeats an earlier batch's id): an event for each query, also with an empty list, keeps the
// counts of the two searches alike, so that no event of the run alone passes after the shared
// search's.
#[test]
fn the_runs_alone_give_the_calls_hit_list_and_events_once() {
    for before in [Some(0), Some(1), None] {
        let mut sinks = vec![Vec::new(); 2];
        let mut posts = Vec::new();
        let mut stats = Stats::default();
        let mut lists = 0;
        let result = {
            let mut on_hits = |_list: std::sync::Arc<Vec<crate::report::PairwiseHit>>| lists += 1;
            let mut outputs = ReportOutputs {
                other_outfmts: &[],
                html_posts: None,
                formats: sinks
                    .iter_mut()
                    .zip([b"6" as &[u8], b"7"])
                    .map(|(sink, outfmt)| FormatOutput {
                        outfmt,
                        sink: OutputSink::Writer(sink),
                        refusal: FormatRefusal::FailsAlone,
                    })
                    .collect(),
                diagnostics: &mut posts,
                later_warnings: None,
                hits: Some(&mut on_hits),
                observer: Some(&mut stats),
            };
            outputs.search_formats_alone(&mut |place, outputs| {
                for query in 0..2 {
                    if place.is_none() && before == Some(query) {
                        anyhow::bail!("the run's own error");
                    }
                    if let Some(observer) = outputs.observer.as_deref_mut() {
                        observer.query_stats(query, XmlStats::NONE);
                        let messages = match place.is_some() && query == 1 {
                            true => crate::report::query_warnings::search_messages(&[
                                "a message of the run alone".to_string(),
                            ]),
                            false => Vec::new(),
                        };
                        observer.search_messages(query, messages);
                        observer.phi_pattern_positions(query, vec![1]);
                        observer.database_subjects(Vec::new(), query == 0);
                    }
                    if let Some(hits) = outputs.hits.as_deref_mut() {
                        hits(std::sync::Arc::new(Vec::new()));
                    }
                }
                let checked = match (place, before) {
                    (None, None) => Err(anyhow::anyhow!("the call's model of format 1")),
                    _ => Ok(()),
                };
                let last = outputs.formats.len() - 1;
                let format = &mut outputs.formats[last];
                format.refusal.check(checked)?;
                Ok(())
            })
        };
        assert!(result.is_ok(), "{before:?}: {result:?}");
        assert_eq!(lists, 2, "{before:?}: each hit list once");
        assert_eq!(stats.0, [0, 1], "{before:?}: each query's statistics once");
        assert_eq!(stats.1, [0, 1], "{before:?}: each query's positions once");
        // Those of the search that gave the query's event first.
        let of_second = usize::from(before.is_some());
        assert_eq!(
            stats.2,
            [(0, 0), (1, of_second)],
            "{before:?}: each query's messages once"
        );
        assert_eq!(
            stats.3,
            [true, false],
            "{before:?}: each database event as given"
        );
    }
}

/// An observer that files the start of each HSP's row under its format and the part of its round
/// (the search's `nth` round, from 0), as the library's records do (`api::run`'s `RangeRecorder`:
/// `FormatObserver::round_begin` begins the next part, `round_again` the part of a round again,
/// `round_result` the part that began with its values).
#[derive(Default)]
struct Rounds {
    parts: Vec<(usize, u32, usize)>,
    current: usize,
    rows: Vec<(usize, usize, HspIndex)>,
}

impl FormatObserver for Rounds {
    fn hsp_begin(&mut self, format: usize, hsp: HspIndex) {
        self.rows.push((self.current, format, hsp));
    }

    fn hsp_end(&mut self, _format: usize, _hsp: HspIndex) {}

    fn round_begin(&mut self, query: usize, round: u32, subject: usize) {
        self.current = self.parts.len();
        self.parts.push((query, round, subject));
    }

    fn round_again(&mut self, nth: usize) {
        self.current = nth;
    }

    fn round_result(&mut self, query: usize, round: u32, subject: usize) {
        let result = (query, round, subject);
        let part = self.parts.iter().position(|part| *part == result);
        self.current = part.expect("a result that began");
    }
}

// The run alone of a diverged format of a search of rounds (psiblast's) gives the events of its
// rows in the rounds that the call's searches gave (`FormatObserver::round_again`), each once and
// in its round: after the shared search, in whose first round the second format diverged, and
// after an error of the shared search before any round, where the first format's run alone gives
// the rounds (the later run alone's rows of round 1 went to round 2 before: the library's call of
// psiblast `-phi_pattern` [0, 6] with `-line_length`, "HSP 0 was reported twice in one format").
// deltablast's round 1 begins the results of a batch (by query and `-subject` record) before it
// reports the first (`FormatObserver::round_result`): the second format diverged in the second.
#[test]
fn the_runs_alone_give_their_rows_in_their_rounds() {
    let rounds: &[(usize, u32, usize)] = &[(0, 1, 0), (0, 2, 0)];
    let batch: &[(usize, u32, usize)] = &[(0, 1, 0), (0, 1, 1), (1, 1, 0), (1, 1, 1)];
    for (results, batched, run_error) in [
        (rounds, false, false),
        (rounds, false, true),
        (batch, true, false),
        (batch, true, true),
    ] {
        let mut sinks = vec![Vec::new(); 2];
        let mut posts = Vec::new();
        let mut rounds = Rounds::default();
        let result = {
            let mut outputs = ReportOutputs {
                other_outfmts: &[],
                html_posts: None,
                formats: sinks
                    .iter_mut()
                    .zip([(&b"6"[..], false), (&b"7"[..], true)])
                    .map(|(sink, (outfmt, fails_alone))| FormatOutput {
                        outfmt,
                        sink: OutputSink::Writer(sink),
                        refusal: match fails_alone {
                            true => FormatRefusal::FailsAlone,
                            false => FormatRefusal::FailsCall,
                        },
                    })
                    .collect(),
                diagnostics: &mut posts,
                later_warnings: None,
                hits: None,
                observer: Some(&mut rounds),
            };
            outputs.search_formats_alone(&mut |place, outputs| {
                if place.is_none() && run_error {
                    anyhow::bail!("the run's own error");
                }
                let ReportOutputs {
                    formats, observer, ..
                } = &mut *outputs;
                if let Some(observer) = observer.as_deref_mut().filter(|_| batched) {
                    for &(query, round, subject) in results {
                        observer.round_begin(query, round, subject);
                    }
                }
                for (nth, &(query, round, subject)) in results.iter().enumerate() {
                    if let Some(observer) = observer.as_deref_mut() {
                        match batched {
                            true => observer.round_result(query, round, subject),
                            false => observer.round_begin(query, round, subject),
                        }
                    }
                    for (at, format) in formats.iter_mut().enumerate() {
                        if format.refusal.refused() {
                            continue;
                        }
                        if let Some(observer) = observer.as_deref_mut() {
                            observer.hsp_begin(at, 0);
                            observer.hsp_end(at, 0);
                        }
                        let diverges = (None, 1, usize::from(batched));
                        let checked = match (place, at, nth) == diverges {
                            true => Err(anyhow::anyhow!("the call's model of format 1")),
                            false => Ok(()),
                        };
                        format.refusal.check(checked)?;
                    }
                }
                Ok(())
            })
        };
        let context = format!("{results:?} {run_error}");
        assert!(result.is_ok(), "{context}: {result:?}");
        assert_eq!(rounds.parts, results, "{context}: each round's part once");
        rounds.rows.sort_unstable();
        let rows: Vec<(usize, usize, HspIndex)> = (0..results.len())
            .flat_map(|part| [(part, 0, 0), (part, 1, 0)])
            .collect();
        assert_eq!(rounds.rows, rows, "{context}: each row once, in its round");
    }
}

/// The observer of formats searched apart (`PlacedObserver`) passes `FormatObserver::round_result`
/// on: a row goes to its own result, under its format's place in the call.
#[test]
fn a_search_apart_gives_its_rows_in_their_results() {
    let mut rounds = Rounds::default();
    let mut placed = PlacedObserver {
        observer: &mut rounds,
        places: &[1],
    };
    placed.round_begin(0, 1, 0);
    placed.round_begin(1, 1, 0);
    placed.round_result(0, 1, 0);
    placed.hsp_begin(0, 0);
    placed.hsp_end(0, 0);
    assert_eq!(rounds.rows, [(0, 1, 0)]);
}
