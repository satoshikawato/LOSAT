//! Experimental memory-budgeted BLASTP. Results from one group leave the
//! engine before the next one is submitted. The database must stay immutable.
//! NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:195-295
//! NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:134-171
//! The admission model is specific to LOSAT. No scoring or reporting option
//! changes when the group size or the two-hit implementation changes.
use super::{session::{counters, with_search_session, SearchSession}, Error, FastaRecord,
            Inputs, Outcome, Program, Search};
use crate::blastinput::fasta_reader::{FastaInputSource, ParseErrorCode, ReadError, ReaderConfig};
use std::io::{self, BufWriter, Write};

const M: usize = 1 << 20;

/// A soft process memory target, together with explicit work limits.
/// One oversize query runs on its own. No hit truncation or partial sequences.
#[derive(Debug, Clone, Copy)]
pub struct Budget {
    pub mib: usize,
    pub queries: usize,
    pub residues: usize,
}
impl Budget {
    pub fn new(mib: usize) -> Self {
        Self { mib, queries: 640, residues: 32_000 }
    }
}

/// Per-call scheduling telemetry. Open and pool counters are process-wide deltas.
#[derive(Debug, Default, Clone, Copy)]
pub struct Totals {
    pub queries: usize,
    pub letters: usize,
    pub groups: usize,
    pub max_queries: usize,
    pub max_residues: usize,
    pub oversize: usize,
    pub opens: u64,
    pub reuses: u64,
    pub pools: u64,
}

fn resident() -> usize {
    std::fs::read_to_string("/proc/self/status").ok().and_then(|s| {
        s.lines().find_map(|l| l.strip_prefix("VmRSS:"))?
            .split_whitespace().next()?.parse::<usize>().ok()
    }).unwrap_or(0).saturating_mul(1024)
}

fn invalid(s: &str) -> Error { Error::Argv(s.as_bytes().to_vec()) }

fn schedule<I, F>(
    search: &Search, db: &str, records: I, budget: Budget, mut process: F,
) -> Result<Totals, Error>
where
    I: IntoIterator<Item = Result<FastaRecord, Error>>,
    F: FnMut(&mut SearchSession<'_>, usize, &[FastaRecord]) -> Result<usize, Error>,
{
    if budget.mib == 0 || budget.queries == 0 || budget.residues == 0 {
        return Err(invalid("all group limits must be positive"));
    }
    if search.program() != Program::Blastp ||
        search.argv().chunks(2).any(|pair| pair.len() != 2 || pair[0] != "-num_threads") {
        return Err(invalid("combined search accepts standard BLASTP and -num_threads only"));
    }
    let cap = budget.mib.saturating_mul(M);
    // Reserve room for the image, the reader and the worker scratch space.
    let threads = search.argv().get(1).and_then(|s| s.parse::<usize>().ok()).unwrap_or(1);
    let reserve = (22 + 2 * threads.min(32)) * M;
    let room = cap.saturating_sub(reserve.max(resident().saturating_add(4*M))).max(M/2);
    let mut allowance = room;
    let mut extra = 0usize;
    let mut input = records.into_iter().peekable();
    let mut group = Vec::new();
    let mut stats = Totals::default();
    let before = counters();
    with_search_session(search, db, |session| {
        loop {
            let (mut aa, mut estimate) = (0usize, 0usize);
            while group.len() < budget.queries {
                let q = match input.peek() {
                    Some(Ok(x)) => x,
                    Some(Err(_)) => return Err(input.next().unwrap().unwrap_err()),
                    None => break,
                };
                let len = q.sequence.len();
                let bytes = len.saturating_mul(1024).saturating_add(24*1024)
                    .saturating_add(q.title.len()).saturating_add(extra);
                if !group.is_empty() && (len > budget.residues.saturating_sub(aa)
                    || bytes > allowance.saturating_sub(estimate)) { break; }
                aa += len;
                estimate = estimate.saturating_add(bytes);
                group.push(input.next().unwrap()?);
            }
            if group.is_empty() { break; }
            let n = group.len();
            let output = process(session, stats.queries, &group)?;
            stats.groups += 1;
            stats.queries += n;
            stats.letters += aa;
            stats.max_queries = stats.max_queries.max(n);
            stats.max_residues = stats.max_residues.max(aa);
            stats.oversize += usize::from(estimate > allowance || aa > budget.residues);
            // Account for the previous group's report + HSP storage without
            // retaining either. Reduce only on new pressure, not on a stable
            // allocator high water mark. The floor guarantees progress.
            extra = (output/n).max(extra/2);
            group.clear();
            let rss = resident();
            if rss > cap {
                allowance = room.saturating_sub((rss-cap).min(room/2));
            } else if rss < cap/4*3 {
                allowance = room.min(allowance.saturating_add(room/8));
            }
        }
        Ok(())
    })?;
    let after = counters();
    stats.opens = after[0].wrapping_sub(before[0]);
    stats.reuses = after[1].wrapping_sub(before[1]);
    stats.pools = after[2].wrapping_sub(before[2]);
    Ok(stats)
}

/// Consume ordered, complete BLASTP records. The callback gets the first
/// global query index (zero-based) and the group's ordinary outfmt 6 Outcome.
/// Its HSP indices and byte spans are local to this group. Drop it after use.
/// The iterator may be lazy. A failure stops subsequent groups immediately.
pub fn run_combined<I>(
    search: &Search, db: &str, records: I, budget: Budget,
    mut consume: impl FnMut(usize, Outcome) -> Result<(), Error>,
) -> Result<Totals, Error>
where I: IntoIterator<Item = Result<FastaRecord, Error>> {
    schedule(search, db, records, budget, |session, offset, group| {
        let result = session.run_request(group, &["6"])?;
        let bytes = result.reports[0].bytes.len().saturating_mul(2)
            .saturating_add(result.hsps.len().saturating_mul(1024));
        consume(offset, result)?;
        Ok(bytes)
    })
}

struct Meter<W>(W, usize);
impl<W: Write> Write for Meter<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let n = self.0.write(buf)?;
        self.1 += n;
        Ok(n)
    }
    fn flush(&mut self) -> io::Result<()> { self.0.flush() }
}

/// Writer path. This uses the same scheduler without materializing structured
/// HSP records when the consumer needs only ordinary tabular output.
pub fn write_combined<I>(
    search: &Search, db: &str, records: I, budget: Budget,
    output: &mut (dyn Write + Send), diagnostics: &mut (dyn Write + Send),
) -> Result<Totals, Error>
where I: IntoIterator<Item = Result<FastaRecord, Error>> {
    schedule(search, db, records, budget, |_, _, group| {
        let mut counted = Meter(&mut *output, 0);
        super::run(search, Inputs::database(group, db), &mut [("6", &mut counted)], diagnostics)?;
        Ok(counted.1.saturating_mul(2))
    })
}

/// Only the experimental binary uses this hook. Other options, existing
/// destinations, standard streams and unsupported modes use the ordinary CLI.
#[doc(hidden)]
pub fn try_cli() -> anyhow::Result<bool> {
    let Some(mib) = std::env::var("LOSAT_COMBO_MIB").ok()
        .and_then(|s| s.parse::<usize>().ok()).filter(|&x| x > 0) else { return Ok(false) };
    let Ok(args) = std::env::args_os().map(|s| s.into_string()).collect::<Result<Vec<_>,_>>()
        else { return Ok(false) };
    if args.len() != 12 || args[1] != "blastp" { return Ok(false); }
    let get = |k: &str| args[2..].chunks_exact(2).find(|p| p[0] == k).map(|p| p[1].as_str());
    let (Some(q),Some(db),Some(dst),Some(nt),Some("6")) =
        (get("-query"),get("-db"),get("-out"),get("-num_threads"),get("-outfmt"))
        else { return Ok(false) };
    let path = std::path::Path::new(dst);
    if q == "-" || dst == "-" || path.symlink_metadata().is_ok() || db.is_empty() {
        return Ok(false);
    }
    let search = super::validate(Program::Blastp, &["-num_threads", nt])?;
    let file = crate::blastinput::input_files::open_file_input(std::path::Path::new(q), "query")?;
    let mut src = FastaInputSource::from_file(file, ReaderConfig::query("blastp", true, true));
    if src.end() { return Ok(false); }
    let records = std::iter::from_fn(move || {
        if src.end() { return None; }
        match src.next_sequence(&mut |_| Ok(())) {
            Ok(q) => Some(Ok(q)),
            Err(ReadError::Parse {code: ParseErrorCode::Eof, ..}) => None,
            Err(e) => Some(Err(Error::Input(e.into_app_error().to_string().into_bytes()))),
        }
    });
    let mut w = BufWriter::new(std::fs::File::create_new(path)?);
    let stats = write_combined(&search, db, records, Budget::new(mib), &mut w, &mut io::stderr())?;
    w.flush()?;
    if std::env::var("LOSAT_BP_REPORT").as_deref() == Ok("1") {
        eprintln!("[COMBINED] cli {stats:?}");
    }
    Ok(true)
}
