//! What the search programs share in a search of an NCBI BLAST database (`-db NAME`, read
//! through `crate::seqdb`): the opening of the database by its name, the reader's errors
//! as the command line reports them, the `Database:` lines of the pairwise report, and the
//! rules for the stored titles of the reported sequences. BLASTP (stage DB-3), BLASTN
//! (stage DB-4) and TBLASTN (stage DB-5) use them with their own name in LOSAT's refusals;
//! TBLASTN and TBLASTX check a nucleotide database as a copy of it into packed subjects would
//! be read (`x_check_nucleotide_stores`; the copy, `read_nucleotide_stores`, is the reference of
//! the unit tests) and read each sequence where they search it (`x_read_nucleotide_store`,
//! `common::x_db_stream`).
//!
//! The reader (`crate::seqdb`) knows nothing of the command line; this module maps its
//! errors to NCBI's application errors (`crate::cli::NativeError`) and to LOSAT's
//! refusals.

use crate::wording::{DATABASE_ERROR, ENGINE_ERROR};
use anyhow::{bail, Result};
use std::sync::Arc;

use crate::blastinput::app::ErrorAfterBatchReports;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::cli::NativeError;
use crate::ncbi_exception::{NcbiException, ThrowSite};
use crate::report::defline::SubjectWord;
use crate::report::pairwise::{DatabaseInfo, PairwiseDatabase};
use crate::seqdb::{HeaderLoad, SearchPath, SeqDb, SeqDbError, SeqType};
use crate::sequence::packed_subject::PackedNucleotide;

// NCBI reference (598d8ae6): c++/src/corelib/ncbi_system.cpp:620-621
/// Parses Linux `/sys/devices/system/cpu/online` CPU lists (for example `0`, `0-31`, `0,2-5`).
#[cfg(any(target_os = "linux", test))]
fn parse_linux_cpu_list(text: &str) -> Option<usize> {
    let trimmed = text.trim();
    if trimmed.is_empty() {
        return None;
    }
    let mut total = 0usize;
    for part in trimmed.split(',') {
        let part = part.trim();
        let count = if let Some((lo, hi)) = part.split_once('-') {
            let lo = lo.trim().parse::<usize>().ok()?;
            let hi = hi.trim().parse::<usize>().ok()?;
            hi.checked_sub(lo)?.checked_add(1)?
        } else {
            let _ = part.parse::<usize>().ok()?;
            1usize
        };
        total = total.checked_add(count)?;
    }
    (total > 0).then_some(total)
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbi_system.cpp:616-630
/// Counts `cpu<N>` entries in Linux `/proc/stat`, matching glibc's `_SC_NPROCESSORS_ONLN`
/// fallback when `/sys/devices/system/cpu/online` is unavailable.
#[cfg(any(target_os = "linux", test))]
fn parse_linux_proc_stat_cpus(text: &str) -> Option<usize> {
    let count = text
        .lines()
        .filter(|line| {
            line.strip_prefix("cpu")
                .is_some_and(|rest| rest.as_bytes().first().is_some_and(u8::is_ascii_digit))
        })
        .count();
    (count > 0).then_some(count)
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbi_system.cpp:598-639
/// Online CPU count matching NCBI's `CSystemInfo::GetCpuCount` (process-cached as in NCBI).
///
/// On Linux, `std::thread::available_parallelism` caps by `sched_getaffinity` (`taskset`) and
/// cgroup quotas, whereas NCBI calls `sysconf` with `_SC_NPROCESSORS_ONLN`. Match glibc by reading
/// `/sys/devices/system/cpu/online`, falling back to `/proc/stat` and then `available_parallelism`.
#[cfg(not(target_arch = "wasm32"))]
fn ncbi_online_cpu_count() -> usize {
    static ONLINE_CPUS: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *ONLINE_CPUS.get_or_init(|| {
        #[cfg(target_os = "linux")]
        {
            if let Some(n) = std::fs::read_to_string("/sys/devices/system/cpu/online")
                .ok()
                .and_then(|s| parse_linux_cpu_list(&s))
            {
                return n;
            }
            if let Some(n) = std::fs::read_to_string("/proc/stat")
                .ok()
                .and_then(|s| parse_linux_proc_stat_cpus(&s))
            {
                return n;
            }
        }
        std::thread::available_parallelism().map_or(1, usize::from)
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3205-3222
// NCBI reference (598d8ae6): c++/src/corelib/ncbi_system.cpp:598-638
/// Requested `-num_threads` capped at the host's online CPU count, matching NCBI's
/// `CMTArgs::x_ExtractAlgorithmOptions` (`CSystemInfo::GetCpuCount`).
///
/// On `wasm32` (WASI Preview 1), `wasi-libc` hardcodes `sysconf` for `_SC_NPROCESSORS_ONLN` to 1
/// while `validate_threads` and the host cap already bound `num_threads`, so keep `num_threads`
/// uncapped there to match native CLI DB-split behavior.
pub(crate) fn ncbi_effective_threads(num_threads: usize) -> usize {
    #[cfg(target_arch = "wasm32")]
    {
        num_threads
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        num_threads.min(ncbi_online_cpu_count())
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:96-171
// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:99-174
// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:96-173
// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:153-154
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
/// Whether NCBI's application runs this search in multithreaded DB-split mode (positive
/// `m_NumThreads` on `CSeqDB`, so `CSeqDBImpl::x_FillSeqBuffer` stops scanning at the first OID
/// whose `GetSequence` length is negative).
///
/// With effective threads `<= 1` (after capping `-num_threads` at the host's CPU count) or
/// `-mt_mode 1` (split by queries), each search node runs with 1 thread on `CSeqDB`
/// (`m_NumThreads` stays zero). With `-mt_mode 0` (auto), NCBI splits by queries only when
/// `total_length < max_db_size` and the query file size exceeds `min_q_size`.
pub(crate) fn ncbi_mt_splits_db(
    num_threads: usize,
    mt_mode: Option<u8>,
    total_length: u64,
    query_file: Option<&std::path::Path>,
    max_db_size: u64,
    min_q_size: u64,
) -> bool {
    if ncbi_effective_threads(num_threads) <= 1 {
        return false;
    }
    match mt_mode {
        Some(1) => false,
        Some(2) => true,
        _ => {
            if total_length >= max_db_size {
                return true;
            }
            let query_size = query_file
                .filter(|path| path.as_os_str() != "-")
                .and_then(|path| std::fs::metadata(path).ok())
                .map(|meta| meta.len())
                .unwrap_or(0);
            query_size <= min_q_size
        }
    }
}

// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbatlas.hpp:509-535
/// Opens the database `name` (the `-db` value as NCBI keeps it, `seqdb::db_argument_name`)
/// of the sequence type `seqtype` for a search: the one function through which a search
/// program opens a database. The name is looked for as NCBI looks for it: in the current
/// directory, then in the directories of the `BLASTDB` variable, then in those of the
/// registry entry `[BLAST] BLASTDB` (`settings.blastdb`, read from
/// `NCBI_CONFIG__BLAST__BLASTDB`, the program's `.ini` file and `.ncbirc`).
pub(crate) fn open_search_database(
    name: &[u8],
    seqtype: SeqType,
    settings: &ApplicationSettings,
) -> Result<SeqDb, SeqDbError> {
    #[cfg(test)]
    SEARCH_OPENINGS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let path = SearchPath::from_environment(settings.blastdb.as_deref());
    // The errors of the alias files' counts depend on the list, and those of the headers come
    // after them (`restrict_database`).
    let mut db = SeqDb::open_search_in(name, seqtype, &path)?;
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdboidlist.cpp:80-82
    // A search builds the OID bitset on its first chunk request even when the signed OID count
    // is negative, where allocating the bitset either runs out of memory or crashes.
    if db.volume_signed_oids() < 0 {
        db.build_oid_list()?;
    }
    db.fail_search_reads_with_oid_list();
    Ok(db)
}

/// The openings of a search's database in this process (`open_search_database`), which a test of
/// a call's openings counts in a child process of its own (line RG-XT item X7-2h V1: a call opens
/// its database once).
#[cfg(test)]
pub(crate) static SEARCH_OPENINGS: std::sync::atomic::AtomicUsize =
    std::sync::atomic::AtomicUsize::new(0);

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:338-345 (cited at
// `blastn::blast_engine::QueryBatchSizes::of_database`)
/// The total length of the reports' database of the `-db` value `name` (`pairwise_database`:
/// `GetDbTotalLength` sums each name's database, opened again alone without a list,
/// `SeqDb::read_name_records`, with the names' masks where the search has a database mask,
/// `masks`), read on `db`, the search's database as `open_search_database` opened it, before its
/// list; 0 where a name does not open. The search reads its names again where NCBI makes its
/// formatter (`open_names_at_formatter`), which keeps these records (`SeqDb::read_name_records`);
/// the lines of this read are not written (the formatter's read writes them).
pub(crate) fn names_total_length(db: &SeqDb, name: &[u8], masks: bool) -> i64 {
    match db.read_name_records(name, masks) {
        Ok(()) => pairwise_database(db).total_letters,
        Err(_) => 0,
    }
}

/// The opening of a search's database made before its search (`open_for_total`), its error too,
/// which the search takes (`open_database_or`).
pub(crate) type OpenedDatabase = std::result::Result<SeqDb, SeqDbError>;

/// The opening of the database of `-db name` (of `seqtype`) before its search
/// (`open_search_database`), with the total length of its reports (`names_total_length`, 0 where
/// it does not open; `masks`: the search has a database mask), which the mixer of BLASTN's
/// application reads for its first query batch size (a BLASTN search, and a TBLASTX strategy that
/// BLASTN's application runs); the search takes the opening (`open_database_or`), so a call opens
/// its database once (line RG-XT item X7-2h V1).
pub(crate) fn open_for_total(
    name: &[u8],
    seqtype: SeqType,
    settings: &ApplicationSettings,
    masks: bool,
) -> (i64, OpenedDatabase) {
    let opened = open_search_database(name, seqtype, settings);
    let total = opened
        .as_ref()
        .map_or(0, |db| names_total_length(db, name, masks));
    (total, opened)
}

/// Opens the database of `-db name` (`open_search_database`) with the command line's
/// errors (`database_error`; LOSAT's refusals name `program`).
pub(crate) fn open_database(
    name: &[u8],
    seqtype: SeqType,
    settings: &ApplicationSettings,
    program: &str,
) -> Result<SeqDb> {
    open_search_database(name, seqtype, settings).map_err(|error| database_error(error, program))
}

/// `open_database` of a search that may have its opening made before (`opened`, `open_for_total`):
/// the search takes that opening in place of its own, its error too, which comes here, where the
/// search opens its database, as `open_database` gives it: one opening per search.
pub(crate) fn open_database_or(
    opened: Option<OpenedDatabase>,
    name: &[u8],
    seqtype: SeqType,
    settings: &ApplicationSettings,
    program: &str,
) -> Result<SeqDb> {
    match opened {
        Some(opened) => opened.map_err(|error| database_error(error, program)),
        None => open_database(name, seqtype, settings, program),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:109-139
// The list is resolved in the totals scan (`x_ScanTotals`, `CSeqDBGiListSet`: its errors and
// warnings), before the alias files' statistics keys are read.
/// Restricts the search's database `db` (opened as `name` by `open_database`) to the taxid or
/// seqid list of the command line (line DI-8, `DbFilterArgs::resolve`; none: the whole
/// database), as NCBI's `CSeqDB` opened with the list (`SeqDb::restrict`), then reads what its
/// alias files' counts and the reports need: NCBI's errors are `BLAST Database error: <text>`
/// with exit status 2 (`database_error`), and the warnings NCBI writes go to `diagnostics`
/// (`LOG_POST` at the warning level: the text alone; `ERR_POST`: `Warning: [<app>] <text>`,
/// the running application `app` in lower case as `SetDiagPostPrefix` names it (the program's
/// own, or that of a command line that runs another program's strategy); an `ERR_POST` of an
/// error before a throw: `Error: [<app>] <text>`), before an error too. The lines that NCBI's
/// reads of the alias files' id lists insert into `cerr` (`SeqDb::take_cerr`) go there too,
/// never among the archive's messages (`RunDiagnostics::cerr`).
///
/// The one owner of the order of a search database's errors, which is NCBI's (probes p4c_e*,
/// p4c_f2 of line RG D1a-2): the alias files' tree and ranges (`open_database`), the list, the
/// alias files' counts (`SeqDb::check_alias_values`), the id of a database mask (`mask`, BLASTN's
/// `-db_soft_mask` / `-db_hard_mask`: `DbMaskOption::validate_at_open`). It opens no name again:
/// a search opens each name again where NCBI makes its formatter, after `Query is Empty!`
/// ([`open_names_at_formatter`], line D35-E1 step 3b), and deltablast's domain search, which makes
/// none, right after this (`delta_hooks::open_side`). It reads no header: the first headers
/// (`check_seqids`) are read where NCBI makes its formatter, after the check of the XInclude
/// formats ([`FormatterReads`], line D35-E1).
/// A version 5 list that mixes
/// files with and without the accession table opens as in NCBI: the lookup of a parsed Seq-id
/// fails only where a report or the prefetch looks it up (`FoundInstead::Failed`).
/// Its last step, which every search program's preparation of its database reaches, is the room
/// for the files that the search opens whatever its hits while its threads run
/// (`SeqDb::reserve_on_demand_files`, with `mask` and the program's `profiles`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn restrict_database(
    db: &mut SeqDb,
    name: &[u8],
    list: Option<&crate::seqdb::DbList>,
    mask: Option<&crate::blastinput::db_mask::DbMaskOption>,
    profiles: crate::seqdb::SearchProfiles,
    diagnostics: &mut crate::report::archive::RunDiagnostics<'_>,
    program: &str,
    app: &str,
) -> Result<()> {
    if let Some(list) = list {
        apply_list(db, list, diagnostics, program, app)?;
    }
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:109-124
    // The build of the search's OID list in its constructor (a list, or alias files that scan
    // the totals) reads the alias files' id lists after the list's posts (`CSeqDBGiListSet`)
    // and before the walks of the counts: its `cerr` lines (`SeqDb::take_cerr`; probe O4 of
    // line RG-F3). Where the constructor does not build the list (alias files whose `NSEQ` and
    // `LENGTH` cover their lists, no list), the lines wait for the search's first request of
    // OIDs (`search_start_posts`).
    write_cerr_lines(diagnostics, db.take_cerr())?;
    // NCBI's `CSeqDB` of the search meets the errors of the alias files' counts after the
    // list (`SeqDb::check_alias_values`); its formatter then opens each name of the list again
    // without it, before the search (`open_names_at_formatter`), and meets the others there.
    db.check_alias_values()
        .map_err(|error| database_error(error, program))?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/uniform_search.cpp:290-298
    if let Some(mask) = mask {
        mask.validate_at_open(db, name, db.seqtype() == SeqType::Nucleotide, program)?;
    }
    // The last step of the preparation, after the list and the mask, whose column files the
    // search keeps open: the room for the files that the search opens at their first reads
    // whatever its hits (not the lookups of its reported subjects' Seq-ids and taxonomy names,
    // which open at their first use: `SeqDb::on_demand_files`), made before the threads start (a
    // search's own pool, and a library call's run pool, start them at the search's
    // `with_search_pool`, after this). Two preparations run while the pool of a search runs, the
    // CLI's too: deltablast's domain database, at its first round, whose files the room of `-db`
    // holds (`seqdb::DOMAIN_FILES`; its own room comes after LOSAT's refusal of several volumes,
    // `SearchProfiles::DomainDatabase`), and blastn's `-filtering_db` repeat search, whose
    // database opens and makes its room before the search's threads start, the larger of its room
    // and the room that the search's own database still needs (`RepeatFilter::open_before_threads`).
    if profiles != crate::seqdb::SearchProfiles::DomainDatabase {
        db.reserve_on_demand_files(mask.map(|mask| mask.algorithm.choice()), profiles);
    }
    Ok(())
}

/// The room that `restrict_database` makes for the files of the search, on Linux, each test in a
/// child process of its own.
#[cfg(all(test, target_os = "linux"))]
#[path = "database_search_files_tests.rs"]
mod search_files_tests;

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:140-153
// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:228-242
/// NCBI's formatter's opening (`CBlastFormat`, made by a search program after `Query is Empty!`,
/// BLASTN's megablast index and deltablast's `-show_domain_hits` database, before the check of
/// the XInclude formats) of the database `db` of the `-db` value `db_name`, searched by `program`
/// (whose name LOSAT's refusals and NCBI's database errors give) run by the application `app`
/// (the prefix of the warnings): the id of the database masking `option`
/// (`DbMaskOption::resolve_id`, `GetFilteringAlgorithm`; its warning of a name the database lacks
/// goes to `diagnostics`, as one message of the archive `archive`), then each name opened again
/// alone without the list (`SeqDb::read_name_records`, `GetBlastDbInfo`): its lines
/// (`write_cerr_lines`), then its error (`database_error`; after a list, the walks of the alias
/// files' counts that the list skipped fail here, probe P-D35E1-C9), then each name's details of
/// the mask's id (`DbMaskOption::resolved`), then the program options of the archive and of the
/// search strategy `strategy` (`note_archive_database_masking`). Where each search program reads
/// its names' records, with or without a masking (line D35-E1 step 3b): the formatter's opening;
/// an earlier read of the same value and masks (BLASTN's mixer, `names_total_length`) gives its
/// records, and deltablast's domain search and shown database read theirs where they open them. A
/// path that asks for them before they are read fails loudly (`SeqDb::name_records`). The result
/// is the search's masking (`None`: not masked).
#[allow(clippy::too_many_arguments)]
pub(crate) fn open_names_at_formatter(
    db: &SeqDb,
    db_name: &[u8],
    option: Option<&crate::blastinput::db_mask::DbMaskOption>,
    program: &str,
    app: &str,
    archive: Option<&crate::report::archive::ArchiveHandle>,
    strategy: Option<&crate::report::archive::strategy::StrategyExport>,
    diagnostics: &mut dyn std::io::Write,
) -> Result<Option<crate::blastinput::db_mask::ResolvedMask>> {
    let id = match option {
        Some(option) => {
            option.resolve_id(db, db_name, program, app, &mut |text| match archive {
                Some(handle) => handle.write_warning(diagnostics, text),
                None => diagnostics.write_all(text),
            })?
        }
        None => None,
    };
    let read = db.read_name_records(db_name, option.is_some());
    write_cerr_lines(
        &mut crate::report::archive::RunDiagnostics::new(diagnostics, archive),
        db.take_name_cerr(),
    )?;
    read.map_err(|error| database_error(error, program))?;
    let Some(option) = option else {
        return Ok(None);
    };
    let resolved = match id {
        Some((id, key)) => Some(option.resolved(db, id, key, program)?),
        None => None,
    };
    note_archive_database_masking(
        archive,
        strategy,
        resolved
            .as_ref()
            .map(crate::blastinput::db_mask::ResolvedMask::archive_params)
            .unwrap_or_default(),
        option.strategy_params(resolved.as_ref()),
    )?;
    Ok(resolved)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:255-258
/// The reads of a search's database that LOSAT makes where NCBI makes its formatter (after the
/// check of the XInclude formats, `UseXInclude`, and before the prolog), not at its opening
/// (`restrict_database`): the check of its Seq-ids (`check_seqids`) and the statistics
/// (`SeqDb::statistics`), whose total that is not positive reads the length of OID 0 (for a
/// nucleotide database, from its sequence file; NCBI reads it at the setup, after its formatter).
/// A search that ends before that point (an empty query, the error of an XInclude format written
/// to standard output) reads no header and no sequence file of its database, as NCBI (line
/// D35-E1). Each search program's database holds one and reads it once (`read`), right after
/// its XInclude check; whatever asks whether the database has parsed Seq-ids (`parsed_seqids`)
/// or for its statistics (`statistics`) comes later. Where the search opens its database, the
/// requests take the numbers that read no sequence (`SeqDb::request_numbers`).
pub(crate) struct FormatterReads {
    /// The variable that changes NCBI's choice of the Seq-ids of a database with parsed Seq-ids
    /// (`ApplicationSettings::seq_id_rank_variable`), taken with the settings at the opening.
    rank_variable: Option<&'static str>,
    /// The answers, once `read` has run. A `OnceLock`: the searches that read them hold the
    /// database shared (BLASTP's `make_formatter`, TBLASTN's PSSM search).
    answers: std::sync::OnceLock<FormatterAnswers>,
}

/// The answers of the reads at the formatter (`FormatterReads::read`), set together.
#[derive(Clone, Copy)]
struct FormatterAnswers {
    /// Whether the database has parsed Seq-ids.
    parsed_seqids: bool,
    /// The statistics (`SeqDb::statistics`).
    statistics: crate::seqdb::DbStatistics,
}

impl FormatterReads {
    /// The reads of a database opened with the settings `settings`, not made yet.
    pub(crate) fn of(settings: &ApplicationSettings) -> Self {
        Self {
            rank_variable: settings.seq_id_rank_variable,
            answers: std::sync::OnceLock::new(),
        }
    }

    /// Makes the reads on the database `db` of the search program `program` (whose name LOSAT's
    /// refusals give): once per search, right after its check of the XInclude formats; a later
    /// call returns at once. A database with parsed Seq-ids is read (line DBID), unless a
    /// variable changes NCBI's choice of its Seq-ids: then LOSAT's refusal. Then the statistics,
    /// with the error of their read of OID 0 (`database_error`).
    pub(crate) fn read(&self, db: &SeqDb, program: &str) -> Result<()> {
        if self.answers.get().is_none() {
            let parsed_seqids = check_seqids(db, self.rank_variable, program)?;
            let statistics = db
                .statistics()
                .map_err(|error| database_error(error, program))?;
            // A search that reads its database on several threads reads the same answers.
            let _ = self.answers.set(FormatterAnswers {
                parsed_seqids,
                statistics,
            });
        }
        Ok(())
    }

    /// Whether the database has parsed Seq-ids. LOSAT's internal error (a panic) where `read`
    /// has not run: the path that asks skipped the point where NCBI makes its formatter.
    pub(crate) fn parsed_seqids(&self) -> bool {
        let answers = self.answers.get().expect(
            "LOSAT internal error: a database's Seq-ids were asked for before the reads at its formatter (`FormatterReads::read`)",
        );
        answers.parsed_seqids
    }

    /// The statistics of the database (`SeqDb::statistics`). LOSAT's internal error (a panic)
    /// where `read` has not run, as `parsed_seqids`.
    pub(crate) fn statistics(&self) -> crate::seqdb::DbStatistics {
        let answers = self.answers.get().expect(
            "LOSAT internal error: a database's statistics were asked for before the reads at its formatter (`FormatterReads::read`)",
        );
        answers.statistics
    }

    /// The reads made, with the answers `parsed` and `statistics`: the tests' databases built by
    /// hand.
    #[cfg(test)]
    pub(crate) fn filled(parsed: bool, statistics: crate::seqdb::DbStatistics) -> Self {
        Self {
            rank_variable: None,
            answers: std::sync::OnceLock::from(FormatterAnswers {
                parsed_seqids: parsed,
                statistics,
            }),
        }
    }
}

/// Writes the lines `lines` that NCBI's reads of a database's alias files insert into `cerr`
/// (`SeqDb::take_cerr`, `SeqDb::take_name_cerr`), in their order: on the diagnostics stream,
/// never among the archive's messages (`RunDiagnostics::cerr`).
pub(crate) fn write_cerr_lines(
    diagnostics: &mut crate::report::archive::RunDiagnostics<'_>,
    lines: Vec<Vec<u8>>,
) -> std::io::Result<()> {
    lines.iter().try_for_each(|line| diagnostics.cerr(line))
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262
/// The posts of a search's first request of its database's OIDs (`GetNextOIDChunk`): where the
/// database's constructor did not build its OID list (alias files whose `NSEQ` and `LENGTH`
/// cover their id lists, no list), NCBI builds it there and writes the lines of the alias files'
/// id lists to its standard error stream (`SeqDb::take_search_cerr`; once: later requests write none). NCBI
/// makes the request in the search of the run's first searched batch, after the reader's
/// messages of the batch and its search strategy request, before the batch's search writes
/// anything (probe `bp.g4_sqffn.bad.6` of line RG-F3, item O-4): the one place each program
/// puts them is among the posts of that batch's start, after its request's
/// (`query_warnings::query_posts`, or the program's batch posts), never in the archive's
/// messages (`Posts::cerr`). Empty where the constructor wrote them (`restrict_database`).
pub(crate) fn search_start_posts(db: &SeqDb) -> crate::report::diag_log::Posts {
    crate::report::diag_log::Posts::cerr(db.take_search_cerr())
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:300-313
/// The posts of the OID list's build of a search that failed, before its error: the lines of the
/// alias files' id lists where NCBI's search built the list before the failure, at its first
/// request of OIDs or at a read of a header, and no batch before took them; none for a failure
/// of the set-up before (`SeqDb::take_failed_search_cerr`). The one writer of every program's
/// failure end, after the failed batch's messages and request posts; an RPS search's batch has
/// [`failed_rps_read_posts`].
#[cold]
#[inline(never)]
pub(crate) fn failed_search_posts(db: &SeqDb) -> crate::report::diag_log::Posts {
    crate::report::diag_log::Posts::cerr(db.take_failed_search_cerr())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:250-262
/// The posts of a failed batch of an RPS search, which opens the database again for each batch:
/// the lines of that opening's list where the batch failed at a read of a header
/// (`RpsBatchPosts::read`; `SeqDb::take_failed_header_read`), none for any other failure, also
/// after a batch whose reads built the list of the run's database (NCBI 2.17.0, `BATCH_SIZE=1`
/// rpsblast and rpstblastn with a hit, then an empty query: line DBID dlz-alias-sl, case B1 of
/// review 1).
#[cold]
#[inline(never)]
pub(crate) fn failed_rps_read_posts(db: &SeqDb) -> crate::report::diag_log::Posts {
    match db.take_failed_header_read() {
        true => rps_batch_posts(db, true, false).read,
        false => crate::report::diag_log::Posts::new(),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-208
/// The search start's posts (`search_start_posts`) of a query batch whose search NCBI makes or
/// not (`searched`): NCBI does not search a batch without a valid context (`CheckInternalData`:
/// invalid queries only), so its search makes no request of the OIDs. The lines then wait for
/// the first batch it searches, and none come where it searches none (probe12 of line RG-F3,
/// item O-4: X-only or N-only queries). The one rule of every program, which knows `searched`
/// after the batch's search: the program puts the posts where the search start's go.
pub(crate) fn batch_search_start(db: &SeqDb, searched: bool) -> crate::report::diag_log::Posts {
    match searched {
        true => search_start_posts(db),
        false => crate::report::diag_log::Posts::new(),
    }
}

/// [`batch_search_start`] of a call that knows its batches before it writes their posts
/// (`batches`: each batch's first query and whether NCBI searches it, in order): the first query
/// of the first batch NCBI searches with the posts; none where it searches none.
pub(crate) fn first_search_start(
    db: &SeqDb,
    batches: impl IntoIterator<Item = (usize, bool)>,
) -> Option<(usize, crate::report::diag_log::Posts)> {
    let (first, searched) = batches.into_iter().find(|&(_, searched)| searched)?;
    Some((first, batch_search_start(db, searched)))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:250-262
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:374-386
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:727-753
/// The posts of the alias files' id lists of one query batch of an RPS search (rpsblast,
/// rpstblastn), where NCBI writes them (probes O4-5 and O4-6 of line RG-F3), in place of
/// `search_start_posts` ([`rps_batch_posts`]); none for the other programs (`Default`).
#[derive(Default)]
pub(crate) struct RpsBatchPosts {
    /// The lines of the batch's RPS search's database (`CLocalRPSBlast::Run`,
    /// `s_RunLocalRpsSearch`: the database opened again, without a list, `SeqDb::reopen_cerr`)
    /// where its constructor builds the OID list: at the batch's search start, after the batch's
    /// reader messages and request posts.
    pub(crate) start: crate::report::diag_log::Posts,
    /// Its lines where its first use of the list builds it: where the batch has a hit (the
    /// search reads the subjects' Seq-ids), after the batch's search, before the reads of its
    /// titles.
    pub(crate) read: crate::report::diag_log::Posts,
    /// The lines of the run's database (`open_database`'s, the scope's), which the RPS search
    /// does not ask for OIDs: where its open did not build the list, at the first batch whose
    /// subjects the scope reads ([`rps_scope_reads`]), before the batch's prefetch's own posts
    /// (once, `SeqDb::take_search_cerr`).
    pub(crate) scope: crate::report::diag_log::Posts,
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262 (cited at
// `search_start_posts`)
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:727-753 (cited at
// `PrefetchFormat`)
/// Whether the scope of an RPS search (the run's database, rpsblast's and rpstblastn's, or the
/// domain database of deltablast's `-show_domain_hits`) reads a subject of a query batch with
/// `seq_aligns` Seq-aligns, where its first read builds the OID list that its open did not
/// ([`RpsBatchPosts::scope`], `DomainFormatter::scope_posts`): the batch has a hit and its
/// prefetch reads the subjects (`loads`, [`BatchLoads::Prefetched`]), or where the prefetch is
/// off, a row of the first format's reports reads one (`reads` of the rows,
/// [`BatchLoads::Read`]); none where no row reads (the Seq-annots and the archive,
/// [`PrefetchFormat::report_rows`]). The one rule of the RPS programs (probe O4-8 of line RG-F3,
/// `PRE_FETCH_SEQS_LIMIT=1`: rpsblast's outfmt 0, 5, 6 and 7 read, `6 qseqid qstart`, 8 and 11
/// not; rpstblastn's outfmt 0 reads, 8 and `6 qseqid qstart` not; deltablast's domain section
/// as rpsblast's).
pub(crate) fn rps_scope_reads(
    seq_aligns: usize,
    loads: BatchLoads,
    reads: impl FnOnce(crate::report::tabular::SubjectFetch) -> bool,
) -> bool {
    seq_aligns > 0
        && match loads {
            BatchLoads::Prefetched => true,
            BatchLoads::Read(crate::report::tabular::SubjectFetch::Never) => false,
            BatchLoads::Read(rows) => reads(rows),
        }
}

impl RpsBatchPosts {
    /// The posts of the batch's RPS search, `start` then `read`, for an engine that writes them
    /// in one place (blastp's: the batch's posts after its request), and `scope`.
    pub(crate) fn joined(
        self,
    ) -> (
        crate::report::diag_log::Posts,
        crate::report::diag_log::Posts,
    ) {
        let mut search = self.start;
        search.append(&self.read);
        (search, self.scope)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:250-262
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:374-386
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:727-753
/// The one owner of the RPS batch lines ([`RpsBatchPosts`]) of a batch whose results have a hit
/// where `hits` (a Seq-align) and whose subjects the scope reads where `scope_reads`
/// ([`rps_scope_reads`]: its prefetch, or the rows of its reports where the prefetch is off; an
/// archive reads none): NCBI's RPS search of each batch opens the database again; the run's
/// database builds its list, where it did not at its open, at the first read of a subject of a
/// batch with hits. `scope` is taken (later calls give none); a call with neither
/// (`false, false`) takes nothing, for `start` alone.
pub(crate) fn rps_batch_posts(db: &SeqDb, hits: bool, scope_reads: bool) -> RpsBatchPosts {
    let (start, read) = db.reopen_cerr().at_open_and_first_use(hits);
    let scope = if hits && scope_reads {
        db.take_search_cerr()
    } else {
        Vec::new()
    };
    RpsBatchPosts {
        start: crate::report::diag_log::Posts::cerr(start),
        read: crate::report::diag_log::Posts::cerr(read),
        scope: crate::report::diag_log::Posts::cerr(scope),
    }
}

/// `restrict_database` with a list.
fn apply_list(
    db: &mut SeqDb,
    list: &crate::seqdb::DbList,
    diagnostics: &mut crate::report::archive::RunDiagnostics<'_>,
    program: &str,
    app: &str,
) -> Result<()> {
    let mut warnings = Vec::new();
    let restricted = db.restrict(list, &mut warnings);
    let prefix = app.to_ascii_lowercase();
    for warning in warnings {
        // Each is a post of NCBI's diagnostics handler: one message of the archive, of the
        // post's severity (`ListWarning`: an `Error` at the default severity, the rest warnings).
        let severity = match warning {
            crate::seqdb::ListWarning::Error(_) => crate::report::diag_log::ERROR,
            _ => crate::report::diag_log::WARNING,
        };
        diagnostics.post(severity, &list_warning_line(warning, Some(&prefix)))?;
    }
    restricted.map_err(|error| database_error(error, program))
}

/// A warning of `SeqDb::restrict` as NCBI posts it, with its line feed: after the diagnostic
/// prefix `[prefix] ` of the application, or none where it sets none (blast_formatter's `Run`).
/// The lines keep the bytes of a seqid list's words (probe R3 of line LIB-B). Each is a post of
/// NCBI's main thread (`LOG_POST`, whose header is empty, or `ERR_POST`), in the state of its
/// diagnostic stream (`ncbi_exception::post_text`).
pub(crate) fn list_warning_line(
    warning: crate::seqdb::ListWarning,
    prefix: Option<&str>,
) -> Vec<u8> {
    use crate::ncbi_exception::post_text;
    let tag = prefix.map(|p| format!("[{p}] ")).unwrap_or_default();
    let mut line = match warning {
        crate::seqdb::ListWarning::Log(text) => post_text(b"", &text),
        crate::seqdb::ListWarning::Posted(text) => {
            post_text(format!("Warning: {tag}").as_bytes(), text.as_bytes())
        }
        crate::seqdb::ListWarning::Error(text) => {
            post_text(format!("Error: {tag}").as_bytes(), &text)
        }
        crate::seqdb::ListWarning::SeqId(warning) => {
            crate::writedb::fasta_source::defline_ids::seq_id_warning_line(prefix, warning)
        }
    };
    line.push(b'\n');
    line
}

/// Tells the BLAST archive of the run (`archive`, `None` without one) and its search strategy
/// export (`strategy`) what the database's list and statistics make of their requests: the run's
/// options handle, made once per run and shared by both
/// (`report::archive::OptionsHandle::set_database_filter`). `numbers` are the database's numbers
/// of the statistics that read no sequence (`SeqDb::request_numbers`: the note comes where the
/// search opens its database, before the formatter reads the length of OID 0),
/// `translated` whether its subjects are translated (TBLASTN, TBLASTX). The requests'
/// `EffectiveSearchSpace` is the search's own value where the statistics' length before the
/// fallback to OID 0 (`DbStatistics::gumbel_db_length`) is positive or `searchsp` (`-searchsp`
/// is given, or an RPS-BLAST search hands the space of its last search unit,
/// `rps_search::volumes::RpsUnits::request_space`), else
/// `BLAST_CalcEffLengths` with that length (`archive::RequestLength`: 0 for a list that kept no
/// sequence without `STATS_TOTLEN`; the context's query length for an alias file's `LENGTH` of
/// 2^63 or more). `dbsize` is whether `-dbsize` is given: the
/// `EffectiveSearchSpace` option then counts the length adjustment with no sequence, while the
/// searches read the length of OID 0 as one sequence (probes E14 and E17 of line DI-8): LOSAT
/// refuses it (the strategy's requests after the first carry that option too).
#[allow(clippy::too_many_arguments)]
pub(crate) fn note_archive_database_filter(
    archive: Option<&crate::report::archive::ArchiveHandle>,
    strategy: Option<&crate::report::archive::strategy::StrategyExport>,
    filter: &crate::blastinput::db_filter::DbFilterArgs,
    list_gis: &[i64],
    list_taxids: &[i32],
    numbers: crate::seqdb::RequestNumbers,
    translated: bool,
    searchsp: bool,
    dbsize: bool,
    program: &str,
) -> Result<()> {
    if archive.is_none() && strategy.is_none() {
        return Ok(());
    }
    let statistics_length = numbers.gumbel_db_length;
    if statistics_length <= 0 && dbsize {
        let option = if archive.is_some() {
            "-outfmt 11"
        } else {
            "-export_search_strategy"
        };
        anyhow::bail!(
            "-dbsize with {option} and a list that keeps no sequence of the database is not supported by LOSAT's {program}"
        );
    }
    let options = match (archive, strategy) {
        (Some(handle), strategy) => {
            anyhow::ensure!(
                strategy.is_none_or(|strategy| strategy.options().same(handle.options())),
                "LOSAT internal error: the archive and the search strategy of one run have two options handles"
            );
            handle.options()
        }
        (None, Some(strategy)) => strategy.options(),
        (None, None) => return Ok(()),
    };
    let request_length = if statistics_length > 0 || searchsp {
        crate::report::archive::RequestLength::Search
    } else {
        crate::report::archive::RequestLength::Lengths(crate::stats::setup::eff_lengths_database(
            statistics_length,
            numbers.request_count,
            0,
            false,
            translated,
        ))
    };
    options.set_database_filter(
        filter.archive_parameters(list_gis, list_taxids),
        request_length,
    )?;
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:499-516 (cited at
// `blastinput::db_mask::ResolvedMask::archive_params`)
/// The database masking's program options in the run's options handle, which the archive
/// (`archive`) and the search strategy (`strategy`) share (`note_archive_database_filter`): the
/// archive's (`ResolvedMask::archive_params`, none after the formatter's warning) and the
/// strategy's (`DbMaskOption::strategy_params`), set where the formatter resolves the masking.
pub(crate) fn note_archive_database_masking(
    archive: Option<&crate::report::archive::ArchiveHandle>,
    strategy: Option<&crate::report::archive::strategy::StrategyExport>,
    archive_params: Vec<crate::report::archive::options::Param>,
    strategy_params: Vec<crate::report::archive::options::Param>,
) -> Result<()> {
    let options = match (archive, strategy) {
        (Some(handle), _) => handle.options(),
        (None, Some(strategy)) => strategy.options(),
        (None, None) => return Ok(()),
    };
    options.set_database_masking(archive_params, strategy_params)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-203
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:153
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:123-129
/// The error of the first sequence file of `db` that the search's scan cannot open, in the order
/// NCBI's scan reads the volumes (`SeqDb::search_scan_open_error`: one thread opens the volumes
/// that hold an included OID; the multithreaded scan every volume of the iteration range up to
/// the first negative length), as NCBI's first read of a sequence there meets it. A PSSM search
/// (psiblast's and tblastn's `-in_pssm`, `CPsiBlast`) runs its preliminary stage without
/// `CLocalBlast`, whose catch makes such an error `Database memory map file error` for a FASTA
/// query (local_blast.cpp:229-252, cited at `seqdb::SeqDbError`): at one thread the reader's own
/// text reaches the application (`database_error`: `BLAST Database error: Error: File (<path>)
/// not found.`, exit status 2; NCBI 2.17.0, probe `y.g.ps.tk.nopsq.0` of line PS PS5c, and review
/// 4 of line RG F1b-2 for tblastn), with threads the thread's catch has replaced it
/// (`PsiSearchReadFailure::of`).
fn unopenable_sequence_file(db: &SeqDb) -> Option<SeqDbError> {
    db.search_scan_open_error()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_search_runner.hpp:138-151
// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:188-201
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-203
/// The error that NCBI's multithreaded preliminary search gives for `error`, met by a read in
/// one of its threads: the thread's catch keeps only the code of a `CSeqDBException` (too many
/// open files, else a memory map failure, `SeqDbError::ncbi_search_message`), and the search
/// throws a `CSeqDBException` of that code with the code's text (`BlastErrorCode2String`), which
/// the application reports with its own text before it (`database_error`: `BLAST Database error:
/// Database memory map file error - Database memory map file error`, exit status 2, for a missing
/// and for an unreadable sequence file alike; NCBI 2.17.0, probe 23 of line RG-D2, psiblast and
/// PSI-TBLASTN at 2 and 4 threads). An error that is not NCBI's exception (LOSAT's refusal where
/// NCBI crashes) stays.
fn thread_search_error(error: SeqDbError) -> SeqDbError {
    match error.ncbi_search_message() {
        Some(text) => SeqDbError::MemoryMap(text.as_bytes().to_vec()),
        None => error,
    }
}

/// The error of the first read of the sequences of `db` in the preliminary search of a query batch
/// with a valid context, through `CLocalBlast` (a FASTA query of blastp, blastx, blastn,
/// tblastn and tblastx), after the batch's set-up checks: a sequence file that cannot be opened
/// (`unopenable_sequence_file`, the open of a volume's sequence file that the search's first read
/// of the volume makes, `seqdb::Volume::open_sequence_file`), as the search's read reports it
/// (`search_read_error`: `PreliminaryReadError`, NCBI's `Database memory map file error`; LOSAT's
/// refusal of an error that is not NCBI's). The set-up of a query batch that LOSAT refuses asks it
/// where the search would read (`query_batch::refused_batch_error`; line WQA D10 round 6,
/// 2026-11-20, review 4 M2: `-db` of a database without its `.psq` or `.nsq` file, NCBI BLAST+
/// 2.17.0 exits 3 with that error, and at outfmt 11 writes its archive first).
pub(crate) fn sequence_file_read_error(db: &SeqDb, program: &str) -> Option<anyhow::Error> {
    unopenable_sequence_file(db).map(|error| search_read_error(error, program))
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:425
// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:241-251 (the catch that a PSSM
// search's preliminary stage has not)
/// What the first read of the database of a search without `CLocalBlast` meets (psiblast, whose
/// `CPsiBlast` searches FASTA queries too, deltablast, and PSI-TBLASTN), in NCBI's order: no OID
/// to read (`SeqDb::first_oid_read_fails`: the setup's `GetSeqLength` of OID 0, SeqDB's `OID not
/// found`), else a sequence file that the scan cannot open (`unopenable_sequence_file`). SeqDB's
/// exception reaches the application (`error`): at one thread its own, with threads the one that
/// the multithreaded search makes of it (`thread_search_error`), where `CLocalBlast` gives a FASTA
/// query of the other programs, and PHI-BLAST's first round, `Database memory map file error`
/// (`PreliminaryReadError`, `local_blast_error`).
#[derive(Debug)]
pub(crate) struct PsiSearchReadFailure {
    /// SeqDB's exception of the read: the `OID not found` of OID 0, or the open of the sequence
    /// file.
    error: SeqDbError,
    /// Whether the read is the setup's of OID 0 (`precedes_setup_checks`).
    setup: bool,
    /// Whether the search runs on threads (`SeqDb::mt_stop_at_negative`), whose catch replaces
    /// the exception (`thread_search_error`).
    threads: bool,
}

impl PsiSearchReadFailure {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_impl.cpp:132-137
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:142-154,304-309
    // `CPsiBlastImpl::Run` gives the preliminary search its number of threads, which runs the
    // multithreaded search (and sets the threads of `CSeqDB`, the scan's stop at a negative
    // length) at more than one: `SeqDb::mt_stop_at_negative`, which each program sets from it
    // (psiblast and deltablast, `blast_engine::open_search_database`).
    // The setup's read of OID 0 runs in the threads too: an empty database gives `Database memory
    // map file error - Database memory map file error` there (NCBI 2.17.0, rows
    // `{psi,phi,delta}_empty_whole_t2` of `nonasc_xprog/psi_rows.tsv`; PSI-TBLASTN's too).
    /// The failure of the first read of `db`, if any.
    pub(crate) fn of(db: &SeqDb) -> Option<Self> {
        let (error, setup) = if db.first_oid_read_fails() {
            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:53
            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:425
            // `GetSeqLength` of OID 0 throws the `CSeqDBException` `kOidNotFound`, NCBI's own
            // error (`SeqDb::locate_oid`'s is LOSAT's, whose callers refuse it).
            (SeqDbError::NotFound(b"OID not found".to_vec()), true)
        } else {
            (unopenable_sequence_file(db)?, false)
        };
        Some(Self {
            error,
            setup,
            threads: db.mt_stop_at_negative(),
        })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:930-961
    /// Whether NCBI meets this failure before the query batch's setup checks (`BLAST_GapAlignSetUp`:
    /// `BlastExtensionParametersNew`'s valid Karlin-Altschul block, which a PSSM query whose file's
    /// ungapped values are invalid fails, then the average subject length): the empty database in
    /// the setup's read of OID 0, before them; an unopenable sequence file in the search's first
    /// read, after them. The one order of psiblast (`psiblast_stop_at_invalid_query`) and PSI-TBLASTN
    /// (`tblastn_app`; review 4 R7-1 of line RG F1b-2).
    pub(crate) fn precedes_setup_checks(&self) -> bool {
        self.setup
    }

    /// NCBI's error (`BLAST Database error: ...`, exit status 2; `program` names LOSAT's program in
    /// a refusal of an error that is not NCBI's, `database_error`).
    pub(crate) fn error(self, program: &str) -> anyhow::Error {
        let error = match self.threads {
            true => thread_search_error(self.error),
            false => self.error,
        };
        database_error(error, program)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:251-255
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:229-252
    /// The error of this failure where the round runs through `CLocalBlast` (PHI-BLAST's first
    /// round): its catch makes every `CSeqDBException` of the preliminary stage (the empty
    /// database's read of OID 0, a sequence file that does not open, and the one that the
    /// multithreaded search throws for them) an engine error (`search_read_error`: `BLAST engine
    /// error: Database memory map file error`, exit status 3; NCBI 2.17.0, rows `phi_*` of
    /// `nonasc_xprog/psi_rows.tsv`, at 1, 2 and 4 threads), which stops the batch as NCBI's own
    /// error (`NativeError`).
    pub(crate) fn local_blast_error(self, program: &str) -> anyhow::Error {
        match search_read_error(self.error, program).downcast::<PreliminaryReadError>() {
            Ok(read) => crate::blastinput::app::engine_error(read.as_bytes()),
            Err(error) => error,
        }
    }
}

/// A reader error outside the preliminary search (when the database is opened, and when
/// the sequences and titles of the hit lists are read) as the command line reports it:
/// NCBI's own errors (`SeqDbError::ncbi_message`: a database that is not found, a file
/// that is no database file or cannot be opened) as `BLAST Database error: <text>` with
/// exit status 2; everything else is LOSAT's refusal, in LOSAT's wording (`program` is
/// the program that refuses).
pub(crate) fn database_error(error: SeqDbError, program: &str) -> anyhow::Error {
    database_error_of(&error, program)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:247-250
// `CATCH_ALL` writes an exception that is not a `CSeqDBException` with `what()`, which names the
// place of each throw: one thrown by the code NCBI's `datatool` generates (`ThrowSite::generated`)
// names a place LOSAT does not have, and LOSAT refuses it with its text, as segmasker does
// (`segmasker::work::database_failure`); the `CObject_id::GetId` of a `BL_ORD_ID` or `PIG` id with
// a string tag (under an id list, line RG D1c-1; a Seq-align id, line DBID pfoff-7) has the place
// that NCBI's report names (`seqdb::isam::OBJECT_ID_GET_ID`).
/// The exception of NCBI's that a search program reports as NCBI's does
/// (`SeqDbError::ncbi_exception` whose places LOSAT knows), the one test of [`database_error_of`]
/// and `header_read_error`.
fn reported_exception(error: &SeqDbError) -> Option<&crate::ncbi_exception::NcbiException> {
    error
        .ncbi_exception()
        .filter(|exception| exception.places_known())
}

/// [`database_error`] of an error that its owner keeps (`seqdb::NameMaskError::Table`).
pub(crate) fn database_error_of(error: &SeqDbError, program: &str) -> anyhow::Error {
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:247-250
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:242-247
    // A header record that ends before NCBI's read of it enters the set's elements throws the
    // `CEofException` that `HandleEOF` rethrows (`NCBI_RETHROW_SAME`, objistr.cpp:604): a
    // `CIOException` whose `GetErrCode()` is `eInvalid` (a derived class, ncbiexpt.hpp), which
    // this branch takes before the `CException` one and posts nothing: the run ends there with exit
    // status 0 (NCBI 2.17.0, probe RG-T5d fix 1 le3, le7, le8: after the outfmt 0 prolog and the
    // reports of the batches before).
    if error
        .ncbi_exception()
        .is_some_and(|exception| exception.is_class("CEofException"))
    {
        return NativeError::silent_end().into();
    }
    if let Some(exception) = reported_exception(error) {
        return NativeError::exception(exception).into();
    }
    if let Some(exception) = error.ncbi_exception() {
        return refusal(
            &format!(
                "the report of the exception '{}', which names the place in NCBI's source that \
                 throws it",
                crate::wording::quoted_ncbi_message(exception.get_msg())
            ),
            program,
        );
    }
    match error.ncbi_message() {
        Some(text) => NativeError {
            exit: 2,
            message: [DATABASE_ERROR.as_bytes(), b" ", &text, b"\n"].concat(),
        }
        .into(),
        None => anyhow::Error::msg(losat_reader_error(error, program)),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/uniform_search.cpp:98-131
/// `CSearchDatabase::SetNegativeGiList`'s exception when the database has a list already: a
/// search database takes one id list. `CATCH_ALL` reports it as an engine error, exit status 3.
/// The formatter's lists (`blast_formatter::archive`) and an imported strategy's lists over its
/// database (`report::archive::read::import`) set the positive list first, so the negative one
/// throws.
pub(crate) fn two_id_lists_error() -> anyhow::Error {
    let exception = NcbiException::new(SET_NEGATIVE_GI_LIST, ID_LISTS);
    NativeError::exception(&exception).into()
}

/// Where `CSearchDatabase::SetNegativeGiList` throws.
const SET_NEGATIVE_GI_LIST: ThrowSite = ThrowSite {
    file: "src/algo/blast/api/uniform_search.cpp",
    line: 127,
    kind: "CBlastException::eInvalidArgument",
    function: Some("ncbi::blast::CSearchDatabase::SetNegativeGiList"),
};

/// The message of `SET_NEGATIVE_GI_LIST`.
const ID_LISTS: &str = "Cannot have more than one type of id list filtering.";

/// LOSAT's refusal of a database that `program` does not search as NCBI does.
pub(crate) fn refusal(reason: &str, program: &str) -> anyhow::Error {
    anyhow::anyhow!("{reason}; this database is not supported by LOSAT's {program}")
}

/// The text of a reader error that is not NCBI's (`SeqDbError::ncbi_message` `None`), as LOSAT
/// reports it: a file whose bytes the system does not give is LOSAT's error as it is
/// (`SeqDbError::is_unreadable`: "cannot be read", where NCBI ends by SIGBUS; review M1 of line
/// WQA D18, 2026-11-21), and so is a LOSAT internal error ([`SeqDbError::Internal`]); any
/// other is LOSAT's refusal of the database in `program`'s name ([`refusal`]). The one place of that choice
/// for the search programs, blastdbcmd and the maskers' database reader; each ends with LOSAT's
/// exit status of its own errors.
pub(crate) fn losat_reader_error(error: &SeqDbError, program: &str) -> String {
    if error.is_unreadable() || matches!(error, SeqDbError::Internal(_)) {
        error.to_string()
    } else {
        refusal(&error.to_string(), program).to_string()
    }
}

/// What LOSAT refuses where the statistics read 0 sequences of a positive total length
/// (`check_setup_count`).
pub(crate) const STATISTICS_COUNT_ZERO: &str = "the statistics count 0 sequences of the database (an alias file's NSEQ 0, or its LENGTH or STATS_TOTLEN over volumes without sequences), by which NCBI BLAST+ divides its length";

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:969-980
// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-180
// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:322-327
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:853-877
/// Whether the setup of a search divides its total length `setup_total` by a count `setup_count`
/// of 0 (`SeqDb::statistics`, `DbStatistics::setup_total` and `setup_count`: an alias
/// file's `NSEQ 0` without `STATS_NSEQ`, its `LENGTH` or `STATS_TOTLEN` over volumes without
/// sequences, a list that kept no sequence under a `STATS_TOTLEN`; an RPS unit's numbers): without
/// the Gumbel block (`gumbel` false: BLASTN, TBLASTX, and the protein programs with `-searchsp`,
/// `OLD_FSC`, BLASTX also with `-ungapped`) `BLAST_GapAlignSetUp`'s shortest subject length is the
/// total over the count, and NCBI BLAST+ 2.17.0 crashes there (SIGFPE, DECISIONS 14 of line RG; an
/// alias file's `LENGTH` 100 alone over a volume of no OID, probe p4c_dn_nB of D1a-2). NCBI makes
/// that division only in the setup of a search with a valid context (`CLocalBlast::Run` stops a
/// query batch whose `CheckInternalData`, `BlastScoreBlkCheck`, finds none; PSI-BLAST's rounds:
/// `blastp::blast_engine::call_setup::setup_fails`), before it reads a sequence: a total that is
/// not positive counts 1, so the count is 0 only of a positive total. The one test of every program
/// (`check_setup_count`).
pub(crate) fn setup_count_refused(setup_total: i64, setup_count: i32, gumbel: bool) -> bool {
    !gumbel && setup_total > 0 && setup_count == 0
}

/// LOSAT's refusal of `setup_count_refused` for `program`, which each program makes where NCBI's
/// setup meets the division: in the setup of the first query batch (or query chunk, RPS unit or
/// PSI-BLAST round) with a valid context. BLASTN, TBLASTX, TBLASTN, RPSTBLASTN, BLASTP and
/// RPSBLAST write the reports of the batches before it (NCBI's output before its crash in the
/// tabular formats; in the others the crash cuts NCBI's buffered output short; BLASTP and RPSBLAST
/// since line RG item bp-SF1, `blastp::blast_engine::split_steps::batch_failure`), PSI-BLAST, which
/// searches one query per batch, at the round of its query. A run whose queries are all invalid is
/// reported as NCBI reports it (exit 0; D1a-5 of line RG, DECISIONS D1a4-12).
pub(crate) fn check_setup_count(
    setup_total: i64,
    setup_count: i32,
    gumbel: bool,
    program: &str,
) -> Result<()> {
    if setup_count_refused(setup_total, setup_count, gumbel) {
        return Err(refusal(STATISTICS_COUNT_ZERO, program));
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:240-256
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:225-227
/// A reader error while the preliminary search reads the sequences: NCBI's search stage
/// replaces a `CSeqDBException` (`SeqDbError::ncbi_search_message`) and wraps any other known
/// `std::exception` (`SeqDbError::ncbi_preliminary_message`), and the application
/// reports `BLAST engine error: <text>` with exit status 3. The error is kept apart from
/// the others (`PreliminaryReadError`), because NCBI has written the outfmt 0 prolog and
/// read the query batch before it.
pub(crate) fn search_read_error(error: SeqDbError, program: &str) -> anyhow::Error {
    search_read_error_of(&error, program)
}

/// [`search_read_error`] of an error that its owner keeps (`seqdb::MaskBlock`: the masks that the
/// preliminary search reads with each sequence, seqsrc_seqdb.cpp:318-321).
pub(crate) fn search_read_error_of(error: &SeqDbError, program: &str) -> anyhow::Error {
    match error.ncbi_preliminary_message() {
        Some(text) => PreliminaryReadError(text).into(),
        None => anyhow::Error::msg(losat_reader_error(error, program)),
    }
}

/// Bytes of the sequence file that one read of `read_nucleotide_stores` holds at most
/// (`SeqDb::next_block`; a longer sequence is a read of its own). No NCBI counterpart (NCBI
/// maps the volume files); the size does not change what is read.
const STORE_BLOCK_BYTES: u64 = 1 << 20;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1401-1405
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:771-775
/// Every sequence of the nucleotide database `db`, in ordinal order, as a packed subject
/// (`PackedNucleotide::from_stored`): the stored 2-bit data, which a translated search's
/// preliminary stage translates as NCBI does (makeblastdb's bases for the ambiguous ones),
/// and the stored ambiguity runs, from which the traceback and the reports read the real
/// codes. The file is read in blocks of at most `STORE_BLOCK_BYTES` as the search reads them
/// (`SeqDb::read_nucleotide_search_block`: up to NCBI's multithreaded scan's stop, a sequence of
/// negative length as one of no bases), each dropped once its sequences are packed, so the
/// database is held packed only. NCBI reads every sequence's 2-bit data in the first query
/// batch's preliminary search, so a block that cannot be read is that search's error
/// (`search_read_error`). Ambiguity data that cannot be read are not an error of the copy: the
/// sequence is stored without runs and the error is given by ordinal id with the stores, for the
/// fetch of its letters (`StoredRuns`, `AmbiguityFetch`). The searches read their sequences where
/// they search them (`common::x_db_stream`); this copy is the reference of the unit tests.
#[cfg(test)]
pub(crate) fn read_nucleotide_stores(
    db: &SeqDb,
    program: &str,
) -> Result<(Vec<PackedNucleotide>, Vec<(usize, Arc<SeqDbError>)>)> {
    let mut stores = Vec::with_capacity(db.num_seqs() as usize);
    let mut faults = Vec::new();
    let mut next_ordinal = 0u32;
    while let Some(range) = db.next_block(next_ordinal, STORE_BLOCK_BYTES) {
        let block = db
            .read_nucleotide_search_block(range)
            .map_err(|error| search_read_error(error, program))?;
        for i in 0..block.len() {
            let (length, stored) = stored_parts(&block, i, program)?;
            let runs = match stored.fault {
                None => stored.runs,
                Some(fault) => {
                    faults.push((stores.len(), fault.error));
                    Vec::new()
                }
            };
            stores.push(PackedNucleotide::from_stored(
                block.nucleotide_packed(i),
                length,
                &runs,
            ));
        }
        if block.stopped_at_negative() {
            break;
        }
        next_ordinal = range.end_ordinal();
    }
    Ok((stores, faults))
}

/// What `x_check_nucleotide_stores` keeps of the lengths: the number of sequences, the length of the
/// first, and the longest and the sum of all as the index gives them (at most 3 bases a sequence
/// more than the stored ones, `CheckedBlock`: they choose between paths of the same result and
/// share out the work), not a length per sequence (a `u32` each was 529 MB on core_nt, held through
/// the search).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct XChecked {
    pub(crate) count: usize,
    pub(crate) first: u64,
    pub(crate) longest: u64,
    pub(crate) total: u64,
}

impl XChecked {
    fn add(&mut self, block: crate::seqdb::CheckedBlock) {
        self.count += block.count;
        self.longest = self.longest.max(block.longest);
        self.total += block.total;
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:324-373,684-710
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1425-1432
/// The checks of `read_nucleotide_stores` without the copy (the `-db` searches of TBLASTN and
/// TBLASTX, which read their subjects where they search them, `x_read_nucleotide_store`), from the
/// index and the lengths of the sequence files (and, of the sequences, the last byte of the first
/// one and the blocks whose offsets are irregular, read as the search reads them). The database is
/// checked in the blocks and the order in which the copy reads it (`SeqDb::
/// check_nucleotide_search_block`, NCBI's scan: with [`SeqDb::mt_stop_at_negative`] it stops at the
/// first sequence of negative length, else that sequence is one of no bases, which the search skips
/// as NCBI's does), with the copy's errors (a length that does not fit a signed 32-bit integer is an
/// error of the read), so the search fails the query batch that the copy would fail, with the same
/// text. Of several defects the check names the first in the order of the scan; the copy took the
/// lengths of a block after the scan's checks of the excluded OIDs that follow it. The other
/// sequences' bytes are read only by the threads that search them: an error of the system in the
/// middle of a file, which this check does not see, is met there (`x_db_stream::XReadError`; a file
/// that cannot be read at all fails where it is opened), unless the check sees a defect further on,
/// in the same volume or a later one, which is then the run's error. The ambiguity data are not decoded either, as NCBI
/// reads them only where it fetches a sequence with hits (`AmbiguityFetch`). The lengths are summed
/// up (`XChecked`), not kept, and the count is that of the sequences before the scan's stop, the
/// subjects the search reads.
pub(crate) fn x_check_nucleotide_stores(db: &SeqDb, program: &str) -> Result<XChecked> {
    // A list that includes no OID leaves no block, but NCBI's multithreaded scan still reads the
    // raw OIDs of the iteration range (`SeqDb::mt_check_scan_without_blocks`).
    db.mt_check_scan_without_blocks()
        .map_err(|error| search_read_error(error, program))?;
    let mut checked = XChecked::default();
    let mut next_ordinal = 0u32;
    while let Some(range) = db.next_block(next_ordinal, STORE_BLOCK_BYTES) {
        let block = db
            .check_nucleotide_search_block(range)
            .map_err(|error| search_read_error(error, program))?;
        if checked.count == 0 && block.count > 0 {
            checked.first = x_nucleotide_length(db, next_ordinal, program)? as u64;
        }
        checked.add(block);
        if block.stopped {
            break;
        }
        next_ordinal = range.end_ordinal();
    }
    Ok(checked)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1805-1841
/// The length of nucleotide `ordinal` of `db`, read from the index and the last byte of its 2-bit
/// data as NCBI's `x_GetSequence` gives it (`SeqDb::nucleotide_letters_len`, NCBI's signed
/// length), without the sequence: the length of the sequence's store (`x_read_nucleotide_store`;
/// a negative length, and the null pointer that a sequence file of no bytes maps at offset 0, is
/// a store of no bases), with the error of its read (`search_read_error`).
pub(crate) fn x_nucleotide_length(db: &SeqDb, ordinal: u32, program: &str) -> Result<usize> {
    db.nucleotide_letters_len(ordinal)
        .map(|length| length.max(0) as usize)
        .map_err(|error| search_read_error(error, program))
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1817-1841
/// Sequence `ordinal` of `db` as `read_nucleotide_stores` packs
/// it (`PackedNucleotide::from_stored` of the stored 2-bit data, length and ambiguity runs), read
/// with one read of the sequence file, and the error of its ambiguity runs (`StoredRuns`), for
/// which the store holds none (every entry the data hold where only NCBI's reads past them fail,
/// `AmbiguityFault::reach`): the search reads its 2-bit data, and its fetch of the sequence's
/// letters meets the error (`AmbiguityFetch`, `AmbiguityFault::meets`). The other errors are those of
/// `read_nucleotide_stores` for the same sequence: the search's read of one sequence
/// (`SeqDb::read_nucleotide_search_sequence`, a negative length a store of no bases). With
/// `mapped`, the bytes are read into a buffer that glibc maps from 1 MiB on, taken from
/// `utils::x_mapped::X_BYTES` when it holds one (`SeqDb::x_read_nucleotide_search_sequence_mapped`),
/// and the store is that buffer cut to the 2-bit data (`PackedNucleotide::x_from_stored_buffer`): a
/// long sequence read for a while and dropped gives its pages back (a store is not given to the
/// pool, which forgets the buffer). Without it they are read into the heap of the thread, where a
/// dropped store's pages serve the next read. With the store, the runs as stored when their
/// offsets decrease (`seqdb::na8_runs_descend`, only a damaged database: the slices of NCBI's
/// partial fetch and of its data loader can have other letters than the store,
/// `PackedNucleotide::x_slices`, `PackedNucleotide::loader`) or when NCBI's rebuild of the whole
/// sequence reads past their data (a fault with an `AmbiguityReach`: its slices that end before
/// the reach read them), `None` otherwise.
pub(crate) fn x_read_nucleotide_store(
    db: &SeqDb,
    ordinal: u32,
    program: &str,
    mapped: bool,
) -> Result<(
    PackedNucleotide,
    Option<AmbiguityFault>,
    Option<Vec<crate::seqdb::AmbiguityRun>>,
)> {
    let block = if mapped {
        db.x_read_nucleotide_search_sequence_mapped(ordinal)
    } else {
        db.read_nucleotide_search_sequence(ordinal)
    }
    .map_err(|error| search_read_error(error, program))?;
    let (length, StoredRuns { runs, fault }) = stored_parts(&block, 0, program)?;
    let packed = block.x_into_nucleotide_packed();
    if crate::utils::x_mapped::x_is_mapped(packed.capacity()) {
        crate::utils::x_mapped::X_BYTES.x_disown(&packed);
    }
    let store_runs: &[crate::seqdb::AmbiguityRun] = match &fault {
        Some(fault) if fault.reach.is_none() => &[],
        _ => &runs,
    };
    let store = PackedNucleotide::x_from_stored_buffer(packed, length, store_runs);
    let sliced = match &fault {
        None => crate::seqdb::na8_runs_descend(&runs),
        Some(fault) => fault.reach.is_some(),
    };
    let descending = sliced.then_some(runs);
    Ok((store, fault, descending))
}

/// The length and the ambiguity runs (as stored, with the error of their read) of sequence `i`
/// of `block`, with the errors of the sequence's store (`x_read_nucleotide_store`), without the
/// store.
pub(crate) fn x_nucleotide_parts_in(
    block: &crate::seqdb::SequenceBlock,
    i: usize,
    program: &str,
) -> Result<(usize, StoredRuns)> {
    stored_parts(block, i, program)
}

/// The ambiguity runs of a stored nucleotide as NCBI's searches rebuild its letters
/// (`RebuildDna::Na8`), with the error of their read (`stored_parts`).
pub(crate) struct StoredRuns {
    /// The runs: none where the data cannot be read, every entry they hold where NCBI's rebuild
    /// of the whole sequence reads past them (`AmbiguityFault::reach`).
    pub(crate) runs: Vec<crate::seqdb::AmbiguityRun>,
    /// The error of the read of the whole sequence's runs, `None` where they are read.
    pub(crate) fault: Option<AmbiguityFault>,
}

/// The ambiguity data of a stored nucleotide that NCBI's rebuild of the whole sequence cannot
/// read (`StoredRuns`): the error, and where the rebuild reads past the data, which region ends
/// do (`reach`; `None` for the other errors, which every read of the data meets).
#[derive(Clone, Debug)]
pub(crate) struct AmbiguityFault {
    pub(crate) error: Arc<SeqDbError>,
    pub(crate) reach: Option<crate::seqdb::AmbiguityReach>,
}

impl AmbiguityFault {
    /// Whether NCBI's read of the bases before `end` (a region's end; the sequence's length for
    /// its whole rebuild) meets the error: every read where the data cannot be read, one that
    /// reads past them (`AmbiguityReach::reads_past`) where the rebuild of the whole sequence does.
    pub(crate) fn meets(&self, end: usize) -> bool {
        self.reach.is_none_or(|reach| reach.reads_past(end))
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:677-687
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1128-1131
// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:297-309
// NCBI reference (598d8ae6): c++/src/objmgr/seq_vector_ci.cpp:206-215
/// The bases of a reported database nucleotide that NCBI's data loader reads for the reports of
/// its alignments (`add`), the one model of those reads for BLASTN, TBLASTN and TBLASTX, of the
/// subject itself and of a holder (`check_holder_read`). A batch's prefetch reads the subject
/// range of each Seq-align, flipped where the Seq-align's query row is on the minus strand and its
/// subject row on the plus strand: bases `[L - e - 1, L - s + 1]` of the `L` bases of the
/// sequence the Seq-id names for the plus range `[s, e]`, and no others. A report that reads the
/// aligned strings (`FoundWriters::reads_aligned_rows`) reads the plus range and, for a subject
/// row on the minus strand, the mirrored bases `[L - e - 1, L - s)` too. Only the end of the
/// reads decides whether they read past ambiguity data shorter than their count
/// (`AmbiguityReach::reads_past`), so the parts keep the plus ranges' greatest end and the lowest
/// start of the flipped and the mirrored ones; `L` is the length of the sequence read (`to`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct LoadedParts {
    /// One past the last base of the plus ranges read (0: none).
    end: usize,
    /// The lowest start `s` of the ranges that a prefetch reads flipped.
    flipped: Option<usize>,
    /// The lowest start `s` of the ranges whose mirrored bases a report's strings read.
    mirrored: Option<usize>,
}

impl LoadedParts {
    /// Adds the reads of an alignment on the plus bases `[from, end)` of the subject: `prefetch`,
    /// where a batch prefetches it, whether the prefetch flips its range (query row minus,
    /// subject row plus); `strings`, where a report reads its aligned strings, whether their
    /// subject row is on the minus strand.
    pub(crate) fn add(
        &mut self,
        (from, end): (usize, usize),
        prefetch: Option<bool>,
        strings: Option<bool>,
    ) {
        if prefetch == Some(false) || strings.is_some() {
            self.end = self.end.max(end);
        }
        let lowest = |at: &mut Option<usize>| *at = Some(at.map_or(from, |at| at.min(from)));
        if prefetch == Some(true) {
            lowest(&mut self.flipped);
        }
        if strings == Some(true) {
            lowest(&mut self.mirrored);
        }
    }

    /// Adds the reads of `other`, for the same sequence.
    pub(crate) fn merge(&mut self, other: LoadedParts) {
        self.end = self.end.max(other.end);
        let lowest = |at: Option<usize>, other: Option<usize>| match (at, other) {
            (Some(at), Some(other)) => Some(at.min(other)),
            (at, other) => at.or(other),
        };
        self.flipped = lowest(self.flipped, other.flipped);
        self.mirrored = lowest(self.mirrored, other.mirrored);
    }

    /// One past the last base that the reads reach in the sequence of `length` bases that they
    /// read (0: none): a flipped range ends at `L - s + 2`, a mirrored one at `L - s`.
    pub(crate) fn to(&self, length: usize) -> usize {
        let flipped = self
            .flipped
            .map_or(0, |from| (length + 2).saturating_sub(from));
        let mirrored = self.mirrored.map_or(0, |from| length.saturating_sub(from));
        self.end.max(flipped).max(mirrored).min(length)
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:716-772
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:119-150
/// The reports' read of the letters of database nucleotide `holder`: the sequence whose letters
/// they show for a subject of another OID (`report::shown_bioseq::Written::ordinal`; each
/// program checks the reads of a subject's own letters with its traceback's model of them). NCBI's
/// data loader reads the holder's `parts` (`LoadedParts::to` of the holder's length) on its slices
/// up to the one that holds the last base read, and a read past ambiguity data shorter than their
/// count (`SeqDb::loader_read_check`) is the error of the read, for BLASTN, TBLASTN and TBLASTX
/// alike. Ambiguity data that no read can read are the error of the reports' read of the letters,
/// as before.
pub(crate) fn check_holder_read(
    db: &SeqDb,
    holder: u32,
    parts: &LoadedParts,
) -> Result<(), SeqDbError> {
    match db.nucleotide_ambiguity(holder, crate::seqdb::RebuildDna::Na8) {
        Ok(ambiguity) => match parts.to(ambiguity.length()) {
            0 => Ok(()),
            to => db.loader_read_check(holder, to, &ambiguity),
        },
        Err(_) => Ok(()),
    }
}

/// The length and the ambiguity runs of sequence `i` of `block`, with the errors of
/// `read_nucleotide_stores` (which reads every sequence through it) for the length. NCBI's
/// preliminary search reads the 2-bit data only; it reads the ambiguity data where it fetches a
/// sequence with hits (`AmbiguityFetch`), so the error of the runs is kept for that fetch.
fn stored_parts(
    block: &crate::seqdb::SequenceBlock,
    i: usize,
    program: &str,
) -> Result<(usize, StoredRuns)> {
    let length = block
        .nucleotide_len(i)
        .map_err(|error| search_read_error(error, program))?;
    let stored = match block.ambiguity_runs_reach(i, length) {
        Ok((runs, None)) => StoredRuns { runs, fault: None },
        Ok((runs, Some(reach))) => StoredRuns {
            runs,
            fault: Some(AmbiguityFault {
                error: Arc::new(block.overrun_error(i)),
                reach: Some(reach),
            }),
        },
        Err(error) => StoredRuns {
            runs: Vec::new(),
            fault: Some(AmbiguityFault {
                error: Arc::new(error),
                reach: None,
            }),
        },
    };
    Ok((length, stored))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_seqsrc.c:467-519
// (blast_seqsrc.h:203-204: BLAST_SEQSRC_MINGAP 1024, BLAST_SEQSRC_OVERHANG 1024.) The ranges
// come from every HSP that the batch keeps of the sequence (`BLAST_SetupPartialFetching`,
// blast_traceback.c:1320-1370); the merged ranges do not depend on the order of equal starts.
/// NCBI's partial-fetch ranges of a sequence of `length` bases
/// whose HSPs cover `spans` (`[from, to)`): each widened by 1024 bases on both sides within the
/// sequence, sorted by start, and merged into the range before unless it starts more than 1024
/// bases after that one's end. Sorted and disjoint. The traceback of a sequence whose runs'
/// offsets decrease reads them (BLASTN's `traceback_listed`, and EXPERIMENT LOSAT_X_BNTBRANGE;
/// TBLASTN's stages after the preliminary one, on `translated_partial_span`s).
pub(crate) fn x_partial_ranges(
    spans: impl IntoIterator<Item = (usize, usize)>,
    length: usize,
) -> Vec<(usize, usize)> {
    x_partial_ranges_padded(spans, length, x_tb_range_pad())
}

/// EXPERIMENT (`LOSAT_X_BNTBRANGEPAD=<bases>`, a test knob): NCBI's 1024 of `x_partial_ranges`
/// (both the widening and the gap), 16 to 1,048,576; a small one makes the traceback meet
/// fences, so that the tests reach the whole sequence's second traceback. Not below 16: the
/// start of a gapped alignment is found by reading up to 12 bases on each side of the seed
/// (`blast_get_start_for_gapped_alignment_nucl`), outside the kernels' fence tests.
fn x_tb_range_pad() -> usize {
    static PAD: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *PAD.get_or_init(|| {
        std::env::var("LOSAT_X_BNTBRANGEPAD")
            .ok()
            .and_then(|v| v.trim().parse::<usize>().ok())
            .filter(|pad| (16..=1 << 20).contains(pad))
            .unwrap_or(1024)
    })
}

pub(crate) fn x_partial_ranges_padded(
    spans: impl IntoIterator<Item = (usize, usize)>,
    length: usize,
    pad: usize,
) -> Vec<(usize, usize)> {
    #[allow(non_snake_case)]
    let (OVERHANG, MINGAP) = (pad, pad);
    let mut ranges: Vec<(usize, usize)> = spans
        .into_iter()
        .map(|(from, to)| {
            (
                from.saturating_sub(OVERHANG).min(length),
                to.saturating_add(OVERHANG).min(length),
            )
        })
        .collect();
    ranges.sort_unstable_by_key(|range| range.0);
    let mut merged: Vec<(usize, usize)> = Vec::with_capacity(ranges.len());
    for (from, to) in ranges {
        match merged.last_mut() {
            Some(last) if from <= last.1.saturating_add(MINGAP) => last.1 = last.1.max(to),
            _ => merged.push((from, to)),
        }
    }
    merged
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1346-1363
// The span may pass an end of the sequence; `BlastSeqSrcSetRangesArgAddRange` clips the widened
// range to it (blast_seqsrc.c:466-480), so clipping the span first gives the same range.
/// The span of the bases `[from, to)` that NCBI's partial fetch takes for a translated HSP
/// (`BLAST_SetupPartialFetching`) of subject offsets `offset .. end` (residues in its frame) on
/// a sequence of `length` bases: `(offset - 2) * 3 .. (end + 2) * 3`, turned over the sequence
/// (`length - end' .. length - begin'`) for a frame below 0, clipped to `[0, length]`
/// (`x_partial_ranges` reads it).
pub(crate) fn translated_partial_span(
    offset: i32,
    end: i32,
    frame: i32,
    length: usize,
) -> (usize, usize) {
    let len = length as i64;
    let mut begin = (i64::from(offset) - 2) * 3;
    let mut end = (i64::from(end) + 2) * 3;
    if frame < 0 {
        (begin, end) = (len - end, len - begin);
    }
    (begin.clamp(0, len) as usize, end.clamp(0, len) as usize)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1404-1405
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2642-2660
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:819-828
/// Where a nucleotide search fetches a subject's letters, the only reads of its ambiguity data
/// (the preliminary stage reads the 2-bit data): the error of data that cannot be read
/// (`ambiguity_fetch_error`) is the stage's.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum AmbiguityFetch {
    /// The ungapped re-evaluation of a subject with HSPs, in the preliminary stage (TBLASTX, and
    /// TBLASTN with `-ungapped`): the preliminary search's error (`search_read_error_of`).
    Preliminary,
    /// The traceback's and the composition-based redo's fetch, by NCBI's `mt_threads` threads
    /// (`traceback_read_error`).
    Traceback { mt_threads: usize },
}

/// The error of `fetch`'s read of the ambiguity data of database sequence `oid` that cannot be
/// read (`error`, kept from `StoredRuns`): NCBI's own where its reader gives one (an ambiguity
/// offset past the next sequence's start, `could not get ambiguity data`), else LOSAT's refusal
/// (`ambiguity_refusal`: NCBI's rebuild reads past its data).
pub(crate) fn ambiguity_fetch_error(
    error: &SeqDbError,
    oid: crate::seqdb::Oid,
    fetch: AmbiguityFetch,
    program: &str,
) -> anyhow::Error {
    if !error.is_ambiguity_data_error() {
        return ambiguity_refusal(error, oid, program);
    }
    match fetch {
        AmbiguityFetch::Preliminary => search_read_error_of(error, program),
        AmbiguityFetch::Traceback { mt_threads } => {
            traceback_read_error(error, oid, mt_threads, program)
        }
    }
}

/// LOSAT's refusal of the ambiguity data of database sequence `oid` that its rebuild cannot read
/// (`error`).
pub(crate) fn ambiguity_refusal(
    error: &SeqDbError,
    oid: crate::seqdb::Oid,
    program: &str,
) -> anyhow::Error {
    refusal(
        &format!("the ambiguity data of database sequence {oid} cannot be read ({error})"),
        program,
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2358-2363
// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:283-293
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3429-3431
/// A read error of the traceback's fetch of a subject (BLASTN's, TBLASTN's; the redo's): at 2+
/// threads, `amb > next` (`AMBIGUITY_DATA_ERROR`) is thrown inside NCBI's traceback threads, where
/// NCBI BLAST+ aborts (`SIGABRT`) or crashes, or gives its error, from one run to the next; LOSAT
/// refuses it. At 1 thread, NCBI reports the `BLAST Database error` with exit status 2.
pub(crate) fn traceback_read_error(
    error: &SeqDbError,
    oid: crate::seqdb::Oid,
    mt_threads: usize,
    program: &str,
) -> anyhow::Error {
    if mt_threads > 1 && error.is_ambiguity_data_error() {
        return refusal(
            &format!(
                "database sequence {oid} has an out-of-order ambiguity offset (amb > next), on \
                 which NCBI BLAST+ aborts with multiple threads"
            ),
            program,
        );
    }
    database_error_of(error, program)
}

/// NCBI's error of a database file that cannot be read during the preliminary search
/// (`search_read_error`), with the bytes after `BLAST engine error: `.
#[derive(Debug)]
pub(crate) struct PreliminaryReadError(pub(crate) std::borrow::Cow<'static, [u8]>);

impl PreliminaryReadError {
    /// A static ASCII text of `CLocalBlast`'s preliminary search error.
    pub(crate) const fn from_static(text: &'static str) -> Self {
        Self(std::borrow::Cow::Borrowed(text.as_bytes()))
    }

    /// The bytes after `BLAST engine error: `.
    pub(crate) fn as_bytes(&self) -> &[u8] {
        self.0.as_ref()
    }
}

impl std::fmt::Display for PreliminaryReadError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{ENGINE_ERROR} {}", String::from_utf8_lossy(&self.0))
    }
}

impl std::error::Error for PreliminaryReadError {}

/// The error of a batch whose search meets a read of the database that failed (the check's error,
/// or a read of `x_db_stream.rs`): NCBI's engine error of a reader error of NCBI's own
/// (`PreliminaryReadError`, `BLAST engine error: <text>`), any other error as it is (LOSAT's
/// refusal of the database, SeqDB's own error of `-in_pssm`). Both end the run where NCBI's read
/// error of the batch does, after the reports of the batches before and the batch's reader
/// messages (line RG series D, D-SO-5: TBLASTX; TBLASTN since item tbn-unr-fold). The one place
/// of that choice for the search programs.
pub(crate) fn batch_read_error(error: anyhow::Error) -> anyhow::Error {
    match error.downcast::<PreliminaryReadError>() {
        Ok(read_error) => crate::blastinput::app::engine_error(read_error.as_bytes()),
        Err(error) => error,
    }
}

// NCBI reference (598d8ae6): c++/src/serial/objistrasnb.cpp:304-309
/// NCBI's first read, in a run of reported sequences' headers (`HeaderReader`), of a record that
/// holds a UTF8String where a VisibleString is expected: the query whose hit list reached it
/// (numbered as `ErrorAfterBatchReports::query`) and the member NCBI's warning names
/// (`seqid::ber::utf8_string_path`). NCBI reads the headers of a batch's final hit lists when
/// its traceback's results become Seq-aligns (`read_titles` of each program), so it posts the
/// warning there, once per process: after the batch's reader messages and the posts of its
/// search strategy request, before anything the batch writes after its search (`post`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Utf8Read {
    pub(crate) query: usize,
    pub(crate) path: String,
}

/// The places of a batch's reads of header records in NCBI's order (`HeaderReader::first_utf8`):
/// the fetches with `check_oid_exclusion` of its traceback or redo (`FetchExcluded`), then its
/// Seq-aligns of the final hit lists (`SeqAligned` under a seqid list, which reads them all),
/// the reads of the reported sequences (`read_header`, which the Seq-aligns of the other
/// databases read). The reads of NCBI's scope that come after them (the data loader's, where it
/// resolves a Seq-align id: a lookup's version check, the sequence the lookup gives first) are
/// the loads' (`ParsedSubject::scope_utf8`, posted where the model of the loads makes the load,
/// `load_read_texts`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum Utf8Phase {
    Fetch,
    Aligned,
    Reported,
}

impl Utf8Phase {
    /// The place in `Utf8Reads`' order of a read of this phase for the query `query` of the
    /// batch that starts at `batch` (of equal places, the first noted is the first): a batch's
    /// reads come before the next batch's.
    fn order(self, batch: usize, query: usize) -> u128 {
        (batch as u128) << 96 | (self as u128) << 88 | ((query as u128) & ((1 << 56) - 1)) << 32
    }

    /// The query of the place `order`.
    fn query(order: u128) -> usize {
        ((order >> 32) & ((1 << 56) - 1)) as usize
    }
}

/// The reads of a search call's batches that come before those of their reported sequences in
/// NCBI's order and that took a UTF8String for a VisibleString (`HeaderReader::note_earlier`),
/// each with a query of its batch: the first of its fetches with `check_oid_exclusion`
/// (`FetchExcluded`: those of the traceback, `FetchedUtf8::traceback_first`, or of the redo,
/// `redo_fetches`) and of its Seq-aligns under a seqid list (`SeqAligned`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct EarlierUtf8 {
    pub(crate) fetched: Option<(usize, crate::seqdb::SeqLocation)>,
    pub(crate) aligned: Option<(usize, crate::seqdb::SeqLocation)>,
}

impl Utf8Read {
    /// The read `note` of a `HeaderReader` (its query from the place, `Utf8Phase::order`), with
    /// the member of NCBI's warning; `None` where the record holds no such string before a
    /// failure.
    #[cold]
    #[inline(never)]
    fn of_note(db: &SeqDb, note: crate::seqdb::Utf8Note) -> Option<Self> {
        Some(Utf8Read {
            query: Utf8Phase::query(note.order),
            path: db.utf8_string_path_at(note.at)?,
        })
    }

    /// NCBI's warning of this read, with the post prefix `program` (the lower-case program
    /// name, `[blastp]`; `None`: none), where the run of `db` has not posted it (`SeqDb::take_utf8_post`):
    /// the posts that a program writes there (`Posts::write` makes it a message of a BLAST
    /// archive), `None` once posted. It comes once per process, so the run alone of a later format
    /// that posted it at a load before (`SeqDb::utf8_answers`) does not post it here
    /// (`Posts::once`).
    pub(crate) fn post(
        &self,
        db: &SeqDb,
        program: Option<&str>,
    ) -> Option<crate::report::diag_log::Posts> {
        db.take_utf8_post().then(|| {
            crate::report::diag_log::Posts::once(
                crate::seqid::ber::utf8_string_warning(program, &self.path),
                db.utf8_answers(),
            )
        })
    }

    /// Before the model of the loads of the batch of the queries `batch` (a program that models
    /// every batch before it writes a report: BLASTP's and TBLASTN's call): where the read `read`
    /// (the call's first, `HeaderReader::first_utf8`) is of that batch or one before, its batch
    /// posts NCBI's warning before its loads, so no load of the model posts it from here on
    /// (`SeqDb::end_scope_utf8_loads`).
    pub(crate) fn reach(read: Option<&Utf8Read>, batch: &std::ops::Range<usize>, db: &SeqDb) {
        if read.is_some_and(|read| read.query < batch.end) {
            db.end_scope_utf8_loads();
        }
    }

    /// `post` of this read; else, where a load of the model of the loads posted the warning
    /// before and the call's BLAST archive does not save that load's posts
    /// (`SeqDb::take_archive_utf8_post`: a report's load, or a prefetch's unless
    /// `archive_prefetches`: a run of the archive alone prefetches too,
    /// `PrefetchFormat::reads_at`), the warning of this read for that archive alone
    /// (`Posts::archive_alone`, which shows nothing on the diagnostics: `Posts::has_text` tells
    /// the post of `post`), once; with the later formats' answers that posted it at a load of
    /// their own, as `post`'s. The one producer of both.
    pub(crate) fn run_post(
        &self,
        db: &SeqDb,
        program: Option<&str>,
        archive_prefetches: bool,
    ) -> Option<crate::report::diag_log::Posts> {
        self.post(db, program).or_else(|| {
            db.take_archive_utf8_post(archive_prefetches).then(|| {
                crate::report::diag_log::Posts::archive_alone(
                    crate::seqid::ber::utf8_string_warning(program, &self.path),
                    db.utf8_answers(),
                )
            })
        })
    }

    /// `run_post` of the read `read`, where there is one, in a program whose BLAST archive is
    /// written without the prefetch (every application's but psiblast's and multi-round
    /// deltablast's, which call the prefetch before they write the archive, `PrefetchFormat`).
    pub(crate) fn post_of(
        read: Option<&Utf8Read>,
        db: &SeqDb,
        program: Option<&str>,
    ) -> Option<crate::report::diag_log::Posts> {
        read?.run_post(db, program, false)
    }

    /// The first read of a batch's read of its reported sequences' titles where NCBI makes its
    /// Seq-aligns (a program's `read_titles`, `read`) that met a UTF8String: `utf8` of what it
    /// read, or the one that a failed read made before it failed (`ErrorAfterBatchReports::utf8`). NCBI's
    /// warning of it comes after the batch's reader messages and request posts, before its
    /// prefetch and before its error.
    pub(crate) fn of_read<'r, T>(
        read: &'r Result<T>,
        utf8: impl FnOnce(&'r T) -> Option<&'r Utf8Read>,
    ) -> Option<&'r Utf8Read> {
        match read {
            Ok(read) => utf8(read),
            Err(error) => error
                .downcast_ref::<ErrorAfterBatchReports>()
                .and_then(|failure| failure.utf8.as_ref()),
        }
    }

    /// `run_post` of the read `read` (of `archive_prefetches`), where its query is one of
    /// `queries` (the failed batch that reaches it).
    pub(crate) fn post_in(
        read: Option<&Utf8Read>,
        queries: std::ops::Range<usize>,
        db: &SeqDb,
        program: &str,
        archive_prefetches: bool,
    ) -> Option<crate::report::diag_log::Posts> {
        read.filter(|read| queries.contains(&read.query))
            .and_then(|read| read.run_post(db, Some(program), archive_prefetches))
    }
}

impl EarlierUtf8 {
    /// The earlier reads of the batch whose first query is `query`: the note of its first fetch
    /// with `check_oid_exclusion` that met a UTF8String (`fetched`) and that of its Seq-aligns
    /// under a seqid list (`aligned`, a program's `drop_unaligned`).
    pub(crate) fn of_batch(
        query: usize,
        fetched: Option<crate::seqdb::SeqLocation>,
        aligned: Option<crate::seqdb::SeqLocation>,
    ) -> Self {
        Self {
            fetched: fetched.map(|at| (query, at)),
            aligned: aligned.map(|at| (query, at)),
        }
    }
}

/// The first read of a search call's batches, among their own reads (their fetches, Seq-aligns
/// and the reads of their reported sequences, `HeaderReader::first_utf8`), of a header with a
/// UTF8String where a VisibleString is expected, with the first query of its batch, for a program
/// that models every batch before it writes a report (BLASTP's and TBLASTN's call): NCBI's
/// warning comes in that query, after the batch's reader messages and request posts (`post`,
/// `query_warnings::query_posts`), or before the error of the batch where it fails after the read
/// (`failed_post`), where no load of the model of the loads of a batch before posted it
/// (`load_read_texts`; no load of the read's batch or a later one does, `reach`).
#[derive(Debug, Default)]
pub(crate) struct CallUtf8(std::sync::OnceLock<(usize, Utf8Read)>);

impl CallUtf8 {
    /// Notes `read` of the batch whose first query is `batch`, where no read of the call came
    /// before.
    pub(crate) fn note(&self, batch: usize, read: Option<&Utf8Read>) {
        if let Some(read) = read {
            let _ = self.0.set((batch, read.clone()));
        }
    }

    /// The read, where there is one.
    pub(crate) fn read(&self) -> Option<&Utf8Read> {
        self.0.get().map(|(_, read)| read)
    }

    /// Whether the read is of the batch whose first query is `batch`, which posts its warning.
    pub(crate) fn of_batch(&self, batch: usize) -> bool {
        self.0.get().is_some_and(|(first, _)| *first == batch)
    }

    /// [`Utf8Read::reach`] of the read, before the model of the loads of the batch of the
    /// queries `batch`.
    pub(crate) fn reach(&self, batch: &std::ops::Range<usize>, db: &SeqDb) {
        Utf8Read::reach(self.read(), batch, db);
    }

    /// NCBI's warning of the read in the first query of its batch, where that batch is reported
    /// (its first query below `reported`) and the run has not posted it (`Utf8Read::post`), with
    /// the post prefix `program`; else that warning for the call's BLAST archive alone, where a
    /// load of the model of the loads posted it before (`Utf8Read::run_post`, of
    /// `archive_prefetches`).
    pub(crate) fn post(
        &self,
        db: Option<&SeqDb>,
        program: Option<&str>,
        reported: usize,
        archive_prefetches: bool,
    ) -> Option<(usize, crate::report::diag_log::Posts)> {
        let (query, read) = self.0.get().filter(|(query, _)| *query < reported)?;
        Some((*query, read.run_post(db?, program, archive_prefetches)?))
    }

    /// NCBI's warning of the read where the failed batch whose first query is `batch` made it
    /// before its failure, as `post` gives it (`Utf8Read::run_post`, of `archive_prefetches`):
    /// written after the batch's reader messages and request posts.
    pub(crate) fn failed_post(
        &self,
        db: Option<&SeqDb>,
        program: Option<&str>,
        batch: usize,
        archive_prefetches: bool,
    ) -> Option<crate::report::diag_log::Posts> {
        let (_, read) = self.0.get().filter(|(query, _)| *query == batch)?;
        read.run_post(db?, program, archive_prefetches)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1568-1582
/// NCBI's posts of the titles that a failed batch's Seq-aligns read before the error
/// (`ErrorAfterBatchReports::title_reads`), which posted NCBI's warning of a UTF8String header or
/// not (`utf8_posted`), with the post prefix of `program`, as [`batch_title_posts`] makes a
/// batch's: the failed read posts what it read of its titles before it failed
/// (`seqid::ber::title_replaced_chars`). No prefetch or formatter of the batch reads anything
/// after them, so they are NCBI's in every format. LOSAT's refusal where a posting read's volume
/// filters the header records it reads ([`check_reported_title`]: NCBI's fetches read them too),
/// and `batch_title_posts`' with that warning. The caller writes them after the warning, before
/// the error (and in the run's BLAST archive, `Posts::write`).
#[cold]
#[inline(never)]
pub(crate) fn failed_batch_title_posts(
    title_reads: &[u32],
    db: &SeqDb,
    utf8_posted: bool,
    program: &str,
) -> Result<crate::report::diag_log::Posts> {
    if title_reads.is_empty() {
        return Ok(crate::report::diag_log::Posts::default());
    }
    let prefix = program.to_ascii_lowercase();
    let posts_at = |at: crate::seqdb::SeqLocation| !db.title_posts_at(at, &prefix).is_empty();
    // A run whose reader met no such title before (none of its records in the cache posts)
    // models the cache from these reads on, from an empty one.
    if !db.replaced_titles()
        && title_reads
            .iter()
            .any(|&ordinal| db.location_of(ordinal).is_some_and(posts_at))
    {
        db.note_replaced_title();
    }
    if db.replaced_titles() {
        for &ordinal in title_reads {
            if db
                .location_of(ordinal)
                .is_some_and(|at| db.filters_header_sets(at) && posts_at(at))
            {
                check_reported_title(db, ordinal, true, TitleReads::SeqAligns, program)?;
            }
        }
    }
    let no_loads: (_, _, ParsedOf<'_, '_>) = (TitleReads::SeqAligns, &[][..], ParsedOf::NONE);
    let reads = title_reads.iter().copied();
    batch_title_posts(db, reads, utf8_posted, None, no_loads, program)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:385-391
/// What the `Database:` lines of the pairwise report show of the database `db`: for each
/// name of its `-db` list (`SeqDb::name_records`), that database's title (its name for an
/// empty title), date and real totals, also with `-dbsize` or a list.
pub(crate) fn pairwise_database(db: &SeqDb) -> PairwiseDatabase {
    pairwise_database_masked(db, None)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:393-406
/// [`pairwise_database`] of a search masked with an algorithm whose details in each name's
/// database are `shown` (`SeqDb::name_mask_details`, one per name record; `None` without database
/// masking: `dbfilt_algorithm` is -1): the `Masked using:` lines of each name.
pub(crate) fn pairwise_database_masked(
    db: &SeqDb,
    shown: Option<&[crate::seqdb::MaskAlgorithm]>,
) -> PairwiseDatabase {
    let records = db.name_records();
    if let Some(shown) = shown {
        // One algorithm per name (`name_mask_details` reads them from these records): a list of
        // another length would drop or shift the names' `Masked using:` lines.
        assert_eq!(
            shown.len(),
            records.len(),
            "one masking algorithm per name of the -db list"
        );
    }
    let mut database = PairwiseDatabase::new(
        records
            .iter()
            .enumerate()
            .map(|(index, record)| {
                let algorithm = shown.map(|shown| &shown[index]);
                DatabaseInfo {
                    definition: if record.title.is_empty() {
                        record.name.clone()
                    } else {
                        record.title.clone()
                    },
                    date: record.date.clone(),
                    num_sequences: record.num_seqs,
                    // `SDbInfo::total_length` is an `Int8`: a `LENGTH` of 2^63 or more is
                    // negative.
                    total_letters: record.total_length as i64,
                    filt_algorithm_name: algorithm
                        .map(|algorithm| algorithm.program_name.clone())
                        .unwrap_or_default(),
                    filt_algorithm_options: algorithm
                        .map(|algorithm| algorithm.options.clone())
                        .unwrap_or_default(),
                }
            })
            .collect(),
    );
    database.reopen_cerr = records
        .iter()
        .flat_map(|record| record.open_cerr.iter().cloned())
        .collect();
    database
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:513-522
// NCBI reference (598d8ae6): c++/src/algo/blast/format/data4xmlformat.cpp:116-119 (`m_NumSequences`
// is an `int`, `m_NumBases` an `Int8`) and c++/src/algo/blast/format/data4xml2format.cpp:166-169
// (`m_NumSequences` and `m_NumBases` are both `Int8`)
// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:1002-1010
// The sums are signed overflow where they pass their type (NCBI 2.17.0 prints them wrapped,
// probes p5_pr_sum2 and p5b_sum_int of line RG D1a-3): LOSAT refuses these (DECISIONS D1a3-2 of
// line RG: Q2 = A, rule 3). The serial XML writer's `-n` of INT64_MIN is signed overflow too (it
// writes `-0`, probes p5_neg_2p63 and p5b_neg_fmt): LOSAT writes the digits of a summed length of
// exactly -2^63 (`big_int`; PD-LOSAT-NCBI-DEFECTS approved exception 17 (Int8 -2^63 written as
// digits), the Owner's Q1 = A of 2026-11-17, DECISIONS OQ-1117 of line RG).
/// What LOSAT refuses of the database counts that the report of `outfmt` (NCBI's format number)
/// would print where NCBI's arithmetic overflows (`num_sequences` is the `PairwiseDatabase` sum
/// over the names of the `-db` list, `total_letters_overflow` whether its lengths' sum passes
/// `Int8`): a sum of the total lengths past `Int8` (the pairwise prolog of
/// outfmt 0 to 4, BLAST XML 5, the XML2 and JSON documents 13 to 16) and a sum of the numbers of
/// sequences past NCBI's `int` (BLAST XML).
pub(crate) fn report_sum_refusal(
    num_sequences: i64,
    total_letters_overflow: bool,
    outfmt: i32,
) -> Option<&'static str> {
    if matches!(outfmt, 0..=5 | 13..=16) && total_letters_overflow {
        return Some(
            "the total lengths of the databases of the -db list (their alias files' LENGTH) sum to more than NCBI BLAST+'s 64-bit report count holds",
        );
    }
    if outfmt == 5 && i32::try_from(num_sequences).is_err() {
        return Some(
            "the numbers of sequences of the databases of the -db list (their alias files' NSEQ) sum to more than BLAST XML's 32-bit count holds",
        );
    }
    None
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:708-747
// NCBI sums the counts of the pairwise prolog (outfmt 0 to 4) before it searches, those of the
// XML and JSON documents when it formats a query's report: a search that fails before (an engine
// error of the setup, "The average subject length is too short", probe p5_pr_sum2#6 of line RG
// D1a-3) never reaches the documents' sums. The documents' refusals are LOSAT's report writers'
// (`StructuredXml::start` of `report::blast_xml::writer` and `report::blast_xml2::writer`), made
// before the first byte of the document (the XML2 and JSON documents' start included, which NCBI
// writes before the search: BLASTX holds it, `blastx::blast_xml::HeldOutput`).
/// LOSAT's refusal of the database counts of the report of `outfmt` that NCBI's sums overflow
/// (`report_sum_refusal`): its own type, so that a run that holds its document drops it
/// (`blastx::blast_xml::drops_held_document`) and the refusal follows no byte.
#[derive(Debug)]
pub(crate) struct ReportSumRefusal(String);

impl std::fmt::Display for ReportSumRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for ReportSumRefusal {}

/// LOSAT's refusal (`ReportSumRefusal`) of the database counts that the report of `outfmt` would
/// print where NCBI's sums overflow (`report_sum_refusal`), for `program` (its name in the
/// message): `num_sequences` and `total_letters_overflow` are the `PairwiseDatabase` sums of the
/// `-db` list.
pub(crate) fn check_sums_of(
    num_sequences: i64,
    total_letters_overflow: bool,
    outfmt: i32,
    program: &str,
) -> Result<()> {
    match report_sum_refusal(num_sequences, total_letters_overflow, outfmt) {
        Some(reason) => Err(ReportSumRefusal(refusal(reason, program).to_string()).into()),
        None => Ok(()),
    }
}

/// LOSAT's refusals of the counts of the pairwise prolog of `outfmt` (`report_sum_refusal` for
/// outfmt 0 to 4, which NCBI writes before the search) for the `-db` list's databases `database`.
pub(crate) fn check_report_sums(
    database: &PairwiseDatabase,
    outfmt: i32,
    program: &str,
) -> Result<()> {
    if !prints_report_sums(outfmt) {
        return Ok(());
    }
    check_sums_of(
        database.num_sequences,
        database.total_letters_overflow,
        outfmt,
        program,
    )
}

/// Whether the report format `outfmt` prints the database's sums (`check_report_sums`).
fn prints_report_sums(outfmt: i32) -> bool {
    (0..=4).contains(&outfmt)
}

/// [`check_report_sums`] for each report format of `formats` (its `-outfmt` value and its
/// refusal), with the database's report made by `shown` once, only where a format prints its
/// sums: each format's refusal goes to that format's `FormatRefusal::check`, which fails the call
/// (the command line's format) or that format alone, as a program's other checks of a format
/// before its rows.
pub(crate) fn check_formats_report_sums<'r, O: AsRef<[u8]>>(
    shown: impl FnOnce() -> PairwiseDatabase,
    formats: impl IntoIterator<Item = (O, &'r mut crate::api::local_blast::FormatRefusal)>,
    program: &str,
) -> Result<()> {
    let mut shown = Some(shown);
    let mut made = None;
    for (outfmt, refusal) in formats {
        let number = crate::blastinput::app::parse_formatting_string(outfmt)?.number;
        if !prints_report_sums(number) || refusal.refused() {
            continue;
        }
        let database = made.get_or_insert_with(|| (shown.take().expect("made once"))());
        refusal.check(check_report_sums(database, number, program))?;
    }
    Ok(())
}

/// The stored title of a database sequence, as the reports read it (`stored_title`).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct StoredTitle {
    /// The title of the sequence's definition line, with a byte outside ' ' ..= '~' read
    /// as '#'.
    pub(crate) title: Vec<u8>,
    /// Whether the stored title held a byte outside ' ' ..= '~' (`check_reported_title`).
    pub(crate) replaced_bytes: bool,
    /// The name of the organism of the source of the sequence's Bioseq, from which NCBI makes an
    /// empty title (`HeaderReader::stored_source`; `report::defline::BioseqFacts::of_source`).
    pub(crate) source: crate::report::defline::SourceTaxname,
    /// The `taxid` of the definition line (0 for none), read with the title: the Bioseq's source
    /// where it is positive (`HeaderReader::stored_source`).
    pub(crate) taxid: i32,
}

impl StoredTitle {
    /// LOSAT's refusal of the sequence (`oid` gives its OID, which the refusal names; `program`
    /// names the program) whose title NCBI makes from a source that LOSAT refuses
    /// (`SourceTaxname::Refused`), for a report that shows that title where it cannot refuse it
    /// itself: outfmt 0 (the tabular subject ids refuse it in `tabular_subject_id`, outfmt 18 in
    /// `report::tax_report`).
    pub(crate) fn check_shown_source(
        &self,
        oid: impl Fn() -> crate::seqdb::Oid,
        program: &str,
    ) -> Result<()> {
        source_name(&self.source, oid, program).map(drop)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-203 (cited at
    // `db_subject::RunLoads`)
    /// LOSAT's refusals of the reported database sequence `ordinal` of `db` with this stored
    /// title, in reports that show `shown`, as NCBI's run reads it (`read`, [`RankReads`], asked
    /// only where a refusal may come): its title where it holds a byte outside ' ' ..= '~'
    /// ([`check_reported_title`], with the reads of [`RankReads::shown`]), and outfmt 0's title
    /// made from its source ([`StoredTitle::check_shown_source`]) only where a report that the run
    /// makes shows it: NCBI's application ends at a report's load that throws, and no report shows
    /// a subject that only its batch's Seq-aligns read (line RG-XT unit U10, U10G's KNOWN 1, and
    /// item X7-2h-U12, its twins). The one check of the stored titles of TBLASTN's, TBLASTX's,
    /// BLASTN's and (where the loads are the reports') BLASTX's reported subjects (`program` names
    /// the program).
    pub(crate) fn check_reported(
        &self,
        db: &SeqDb,
        ordinal: u32,
        (shown, read): (ParsedShown, impl FnOnce() -> RankReads),
        program: &str,
    ) -> Result<()> {
        if !(self.replaced_bytes || shown.pairwise) {
            return Ok(());
        }
        let Some(read) = read().shown(shown) else {
            return Ok(());
        };
        check_reported_title(db, ordinal, self.replaced_bytes, read.titles, program)?;
        if read.pairwise {
            self.check_shown_source(|| db.oid(ordinal), program)?;
        }
        Ok(())
    }
}

/// The name of the source `source` of a database sequence without parsed Seq-ids (`oid` gives its
/// OID, which a refusal names), from which NCBI makes its empty title; `Err` with LOSAT's refusal
/// of a source that it refuses (`SourceTaxname::Refused`; `program` names the program), the
/// refusal of the sequence's load for `SourceTaxname::NullMapped` ([`null_mapped_refusal`]).
pub(crate) fn source_name(
    source: &crate::report::defline::SourceTaxname,
    oid: impl Fn() -> crate::seqdb::Oid,
    program: &str,
) -> Result<Option<std::sync::Arc<[u8]>>> {
    source.name().map_err(|reason| match source.null_mapped() {
        Some(lookup) => null_mapped_refusal(lookup, program),
        None => anyhow::anyhow!(
            "database sequence {} has {reason}; this is not supported by LOSAT's {program}",
            oid()
        ),
    })
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1146-1169
/// LOSAT's refusal of the title that NCBI makes from the source of a database sequence, with or
/// without parsed Seq-ids, whose taxid's lookup `lookup` reads a record of an empty `taxdb.btd`
/// (`SourceTaxname::NullMapped`; `program` names the program). NCBI's load of the sequence looks
/// up the names of every taxid of its definition lines before any title is made, and crashes
/// there: so the refusal is the load's ([`taxdb_error`] of the lookup's
/// `SeqDbError::TaxdbNullMap`), in its words in every program and format, a [`TaxonomyRefusal`]
/// of a step where NCBI crashes, which fails the query batch that shows the title
/// ([`batch_loads_error`]; line DBID rf-1 review 1 M1). Made by [`source_name`] (stored titles),
/// [`check_shown_parsed_subject`] (parsed Seq-ids, line DBID rf-2) and TBLASTN's
/// `database::title_stop`.
pub(crate) fn null_mapped_refusal(
    lookup: &crate::report::defline::NullMappedLookup,
    program: &str,
) -> anyhow::Error {
    let error = SeqDbError::TaxdbNullMap {
        path: lookup.path.to_path_buf(),
        message: lookup.message.to_string(),
    };
    taxdb_error(error, program)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2302-2310
// NCBI reference for the titles:
// c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:970-1017 (`s_GetBioseqTitle`: the
// title of the first definition line, the others appended as ` >id title`).
/// Reads the definition line of a database sequence (`oid` gives its OID, which a refusal names)
/// for a report, where the hit list of query `query` reaches it; `deflines` are its definition
/// lines as read
/// (`SeqDb::deflines`, or `SeqDb::visit_deflines` with the same results). A reader error of
/// NCBI's own is an `ErrorAfterBatchReports` that names the query (NCBI fails that query's batch);
/// LOSAT's refusals (`program` names the program) are errors of their own.
pub(crate) fn stored_title(
    deflines: std::result::Result<Vec<crate::seqdb::OrdinalDefline>, crate::seqdb::SeqDbError>,
    oid: impl Fn() -> crate::seqdb::Oid,
    query: usize,
    program: &str,
) -> Result<StoredTitle> {
    let mut deflines =
        deflines.map_err(|error| header_read_error(error, query, program, (None, None)))?;
    // makeblastdb without -parse_seqids writes one definition line per sequence; NCBI
    // shows the others of a sequence as ` >id title` after the first.
    if deflines.len() != 1 {
        bail!(
            "database sequence {} has {} definition lines; a sequence with more or fewer than one is not supported by LOSAT's {program}",
            oid(),
            deflines.len()
        );
    }
    let defline = deflines.remove(0);
    Ok(StoredTitle {
        title: defline.title,
        replaced_bytes: defline.replaced_title_bytes > 0,
        source: Default::default(),
        taxid: defline.taxid,
    })
}

/// Keeps the source `source` of the reported sequence of rank `rank` (of `ranks`) in `sources`,
/// the side data of the reports by rank (`StoredTitle::source`), which stays empty, and is not
/// allocated, until a sequence has a source that names its organism or that LOSAT refuses.
/// Inlined: the reports of every search ask it for each reported sequence, almost all unnamed.
#[inline]
pub(crate) fn keep_source(
    sources: &mut Vec<crate::report::defline::SourceTaxname>,
    rank: usize,
    ranks: usize,
    source: crate::report::defline::SourceTaxname,
) {
    if matches!(source, crate::report::defline::SourceTaxname::Unnamed) {
        return;
    }
    if sources.is_empty() {
        sources.resize(ranks, Default::default());
    }
    sources[rank] = source;
}

/// A reader error of the header of a reported sequence where the hit list of query `query`
/// reaches it: NCBI's own (a database error, `SeqDbError::ncbi_message`, or another exception
/// of NCBI's that LOSAT reports as NCBI's, `reported_exception`: the `CSerialException` of its
/// read of the record, or the conversion of a `ti` tag under an id list, line RG D1c-1) is a
/// `ErrorAfterBatchReports` that names the query, so the batch fails after the outfmt 0 prolog as NCBI's
/// does; LOSAT's other refusals are errors of their own.
/// `read`: the sequence whose read failed where NCBI makes the batch's Seq-aligns
/// (`ErrorAfterBatchReports::title_reads`).
fn header_read_error(
    error: SeqDbError,
    query: usize,
    program: &str,
    (utf8, read): (Option<&Utf8Read>, Option<u32>),
) -> anyhow::Error {
    if error.ncbi_message().is_some() || reported_exception(&error).is_some() {
        anyhow::Error::new(ErrorAfterBatchReports {
            query: Some(query),
            error: database_error(error, program),
            utf8: utf8.cloned(),
            title_reads: read.into_iter().collect(),
            prefetch_posts: Default::default(),
            made_first_walk: None,
        })
    } else {
        database_error(error, program)
    }
}

/// The header of a reported database sequence (`read_header`).
#[derive(Debug, Clone)]
pub(crate) enum ReportedHeader {
    /// A sequence of a database without parsed Seq-ids: its one title (`stored_title`).
    Stored(StoredTitle),
    /// A sequence with parsed Seq-ids (`report::db_subject`).
    Parsed(std::sync::Arc<crate::report::db_subject::ParsedSubject>),
}

#[cfg(all(test, unix))]
impl ReportedHeader {
    /// The stored title of a sequence without parsed Seq-ids.
    pub(crate) fn stored(&self) -> &StoredTitle {
        match self {
            ReportedHeader::Stored(stored) => stored,
            ReportedHeader::Parsed(_) => panic!("a sequence with parsed Seq-ids"),
        }
    }
}

/// Whether the sequences of a database search keep a definition line with a Seq-id
/// (`SeqDb::line_read`): the one check of NCBI's two places that drop a sequence without one,
/// the fetches with `check_oid_exclusion` (`FetchExcluded`) and the Seq-aligns (`SeqAligned`),
/// with whether NCBI's read of the record there takes a UTF8String for a VisibleString (its
/// warning, `seqdb::Utf8Reads`). Each sequence's header is read once and its answer kept in the
/// cache (one small entry per sequence asked about): under a list (`SeqDb::drops_lineless_hits`)
/// the read decodes the header; without one it walks the record to its first Seq-id
/// (`seqdb::header::holds_a_seqid`). The answer of a sequence cannot change during a search (the
/// database's files and rules are fixed), so a kept answer is the one a new read gives (line
/// PAUD SIS-1: a batch's Seq-aligns ask about the same subjects again and again). A header that
/// cannot be read as NCBI's header read adjusts it is not kept in the cache: each place decides
/// what its error does, and the next ask reads it again.
///
/// The same cache keeps the answers of the other reads of a header by OID (`LineCheck::reading`:
/// `A`, the answer; `read`, the read): the Seq-aligns of an RPS search read the header of each
/// listed profile by OID, included or not, and ask the same profiles for each query
/// (`rps_search::volumes::report_ordinal_ids`: `SeqDb::keeps_line_of_oid`,
/// `SeqDb::erases_a_line_of_oid`), so a check of the call reads each profile once (line PAUD
/// PRE-RPSLINE). Those reads post nothing (their errors are LOSAT's refusals or NCBI's
/// exceptions, which are not kept), so an answer kept is the one a new read gives there too.
pub(crate) struct LineCheck<'a, A> {
    db: &'a SeqDb,
    read: fn(&SeqDb, u32) -> Result<A, SeqDbError>,
    kept: std::sync::Mutex<std::collections::HashMap<u32, A>>,
}

/// What a `LineCheck` read of a header found: whether the sequence keeps a line, and whether
/// the record holds a UTF8String where a VisibleString is expected.
#[derive(Clone, Copy, Debug)]
struct LineRead {
    kept: bool,
    utf8: bool,
}

impl<'a> LineCheck<'a, LineRead> {
    fn new(db: &'a SeqDb) -> Self {
        LineCheck::reading(db, |db, ordinal| {
            let (kept, utf8) = db.line_read(ordinal)?;
            Ok(LineRead { kept, utf8 })
        })
    }
}

impl<'a, A: Copy> LineCheck<'a, A> {
    /// The check of `db` whose answer for a sequence is `read`'s of it (by ordinal id or by OID,
    /// as `read` takes it).
    pub(crate) fn reading(db: &'a SeqDb, read: fn(&SeqDb, u32) -> Result<A, SeqDbError>) -> Self {
        LineCheck {
            db,
            read,
            kept: std::sync::Mutex::new(std::collections::HashMap::new()),
        }
    }

    /// What the read of `id`'s header finds (read at its first check; the lock is not held
    /// while the header is read), or the reader's error (not kept: the next check reads again).
    pub(crate) fn read(&self, id: u32) -> Result<A, SeqDbError> {
        let cached = self
            .kept
            .lock()
            .expect("the line cache is not poisoned")
            .get(&id)
            .copied();
        if let Some(answer) = cached {
            return Ok(answer);
        }
        let answer = (self.read)(self.db, id)?;
        self.kept
            .lock()
            .expect("the line cache is not poisoned")
            .insert(id, answer);
        Ok(answer)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2303-2316
    /// Reads the headers of `ids` (the sequences that the caller's checks of a batch will ask
    /// about, as `read` takes them) once each, in ascending order, which is the order of the
    /// database's files, and keeps their answers for those checks. In the order of the hit lists
    /// (or of a stream sorted otherwise), each read of a header file that is not in the page
    /// cache is a small read from storage of its own (the kernel reads ahead only where reads
    /// come in file order) and one thread waits for each in turn; NCBI reads the headers in the
    /// hit lists' order too, from its memory map of the file, whose faults read whole windows
    /// around each record. The reads post nothing and a kept answer is the one a new read gives;
    /// an error is not kept, so the caller's check reads that header again at its own place and
    /// decides there. What the checks keep, exclude and note is therefore the same as without
    /// these reads (`SeqAligned::read_in_file_order`, `FetchExcluded::read_in_file_order`).
    pub(crate) fn read_in_file_order(&self, ids: impl IntoIterator<Item = u32>) {
        for id in ascending_distinct(ids) {
            // An error is read again (and decided) by the caller's check.
            let _ = self.read(id);
        }
    }
}

/// The ids of `ids` once each, in ascending order. A batch's hit lists name a subject once for
/// each query that found it (the preliminary lists of a fetch check up to 1,050 per query in
/// blastp), so the ids are gathered in a set, which holds each subject once: what this holds
/// grows with the batch's distinct subjects, not with its items, and only those are sorted.
fn ascending_distinct(ids: impl IntoIterator<Item = u32>) -> Vec<u32> {
    let mut ascending: Vec<u32> = distinct_ids(ids).into_iter().collect();
    ascending.sort_unstable();
    ascending
}

/// The set of `ids`, inserted one at a time, so that its table grows with the distinct ids
/// only: `collect` (`extend` on an empty set) would first make room for the iterator's length
/// hint, which counts every item where the length is known. `for_each` lets the callers'
/// flattened hit lists walk each list in a loop of its own, as `collect` does; a `for` loop asks
/// the flattening for every item in turn.
fn distinct_ids(ids: impl IntoIterator<Item = u32>) -> rustc_hash::FxHashSet<u32> {
    let mut distinct = rustc_hash::FxHashSet::default();
    ids.into_iter().for_each(|id| {
        distinct.insert(id);
    });
    distinct
}

/// A subject of the items of `FetchExcluded::retain` whose header holds a UTF8String where a
/// VisibleString is expected: NCBI's fetch of it reads the header (`GetSeqIDs`) and posts its
/// warning, where the fetch is made (the ordinary traceback fetches every subject,
/// `FetchedUtf8::traceback_first`; the composition-based redo only those its early termination
/// test leaves, `redo_fetches`). Its item's index before the retain, whether the fetch keeps it,
/// the number of items kept before it (its index after the retain where it is kept) and its
/// ordinal.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct FetchedUtf8 {
    pub(crate) index: usize,
    pub(crate) kept: bool,
    pub(crate) before: usize,
    pub(crate) ordinal: u32,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/redo_alignment.c:1560-1580
// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/compo_heap.c:354-359
// A match inserts into its own query's heap only. A heap is filled to its cutoff once the
// records within the cutoff that the redo inserted reach `heapThreshold`: an insert pops a record
// only where the heap holds one beyond the cutoff (its worst), so every record within the cutoff
// that the redo inserted stays to the end, and the heap at a match's turn is filled where enough
// of them came before the match (the redo's order: query by query for a protein query,
// blast_hspstream.c:289-319; by subject for blastx, whose stream does not sort by score,
// blast_hspstream.c:676-686).
/// One heap of a batch's composition-based redo at a match's turn (`redo_fetches`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct RedoHeap {
    pub(crate) ecutoff: f64,
    pub(crate) heap_threshold: usize,
    /// The records within `ecutoff` that the redo had inserted before the match: those of the
    /// heap as the redo left it whose matches come before the match's.
    pub(crate) inserted_before: usize,
    /// No NCBI counterpart: `false` for a heap of a redo that ends no match early (BLASTP's
    /// unified P-values, `blastp::hsp::BlastCompoHeap::without_early_end`), which the test then
    /// reads as not filled to its cutoff.
    pub(crate) ends_early: bool,
}

/// Whether NCBI's composition-based redo fetches (and reads the header of) a match whose
/// preliminary best E-value is `evalue`, `heaps` those of its batch at its turn (the ones
/// `BlastCompo_EarlyTermination` reads): not where the early termination test ends it. A match
/// without HSPs is not fetched (blast_kappa.c:3513-3523); the caller leaves it out.
pub(crate) fn redo_fetches(evalue: f64, heaps: &[RedoHeap]) -> bool {
    // `EVALUE_STRETCH` (redo_alignment.c:64).
    const EVALUE_STRETCH: f64 = 5.0;
    !heaps.iter().all(|heap| {
        heap.ends_early
            && heap.inserted_before >= heap.heap_threshold
            && crate::common::evalue_not_at_most(evalue, EVALUE_STRETCH * heap.ecutoff)
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3525-3575 (cited at
// `blastp::blast_engine::database::exclude_fetched`)
/// The first of `fetched` (`FetchMarks::of_noting` of a redo's stream `stream`, in its order,
/// with the query of each list, its best E-value and whether it has HSPs) that NCBI's redo
/// (composition-based or Smith-Waterman, one loop over the stream) fetches, of the lists up to
/// the stream's place `until` (the match whose redo failed the batch, or every list): the
/// subjects whose turn its early termination test leaves (`redo_fetches`, with the heaps that
/// `heaps_at` makes from the lists of `stream` before the turn), kept or excluded. The one walk
/// of TBLASTN's redo (`stage_d_pipeline::note_redo_fetched`) and BLASTX's Smith-Waterman redo
/// (`kappa_batch::sw_fetched`).
pub(crate) fn first_redo_fetch<K: Copy + Eq + std::hash::Hash>(
    fetched: &[(FetchedUtf8, (usize, f64, bool))],
    stream: &[K],
    until: usize,
    heaps_at: impl Fn(&std::collections::HashSet<K>) -> Vec<RedoHeap>,
) -> Option<u32> {
    let mut before = std::collections::HashSet::new();
    let mut at = 0;
    for (read, (_, evalue, has_hsps)) in fetched {
        if read.index > until {
            break;
        }
        while at < read.index {
            before.insert(stream[at]);
            at += 1;
        }
        if *has_hsps && redo_fetches(*evalue, &heaps_at(&before)) {
            return Some(read.ordinal);
        }
    }
    None
}

impl FetchedUtf8 {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream_mt_utils.c:145-170
    // and blast_hspstream.c:196-203 (`s_SortHSPListByOid`: decreasing OID, read from the end)
    // The ordinary traceback (blast_traceback.c:1505-1577) fetches the subjects of the batch's
    // preliminary hit lists one OID at a time, in increasing OID.
    /// The first of `fetched` in the ordinary traceback's order (the least ordinal), of every
    /// fetch with `check_oid_exclusion` that reads all of its subjects (also the ungapped
    /// re-evaluation of a nucleotide subject, in the order of the subject loop).
    pub(crate) fn traceback_first(fetched: &[FetchedUtf8]) -> Option<u32> {
        fetched.iter().map(|read| read.ordinal).min()
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
/// How far NCBI's scan of a database read, as the drivers of a preliminary stage return it (of one
/// block, or of all): NCBI's multithreaded scan ends at a sequence of negative length (a damaged
/// index), and by the time LOSAT's threads reach it they can have searched later blocks. Nothing
/// of those may reach the run: the drivers drop their hits and what they `counted`, and what the
/// search of a sequence noted elsewhere (its error, its warning) counts only where `stopped_at` is
/// `None` or past the sequence's ordinal id (the `end` of each note's reader).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct ScanEnd {
    /// Where a negative length stopped the scan: the ordinal id after the last sequence that the
    /// scan read. `None`: the scan read every block.
    pub(crate) stopped_at: Option<u32>,
    /// What the search counted of the sequences of the blocks up to there (BLASTN: the initial
    /// hits; PHI-BLAST: the pattern hits).
    pub(crate) counted: u64,
}

impl ScanEnd {
    /// The end of the scan of the block `range`, of which `read` sequences were read, where
    /// `stopped` says whether it stopped there.
    pub(crate) fn of_block(
        range: crate::seqdb::BlockRange,
        read: usize,
        stopped: bool,
        counted: u64,
    ) -> Self {
        Self {
            stopped_at: stopped.then(|| {
                range.first_ordinal
                    + u32::try_from(read).expect("the sequences of a block have ordinal ids")
            }),
            counted,
        }
    }

    /// Goes on with the blocks after these, whose scan ended at `next`; whether the scan stopped
    /// there.
    pub(crate) fn extend(&mut self, next: ScanEnd) -> bool {
        self.stopped_at = next.stopped_at;
        self.counted += next.counted;
        self.stopped_at.is_some()
    }
}

/// NCBI's fetches with `check_oid_exclusion` of a database search (line DBID item lineless2):
/// under a negative seqid list (`SeqDb::excludes_lineless_at_fetch`), a sequence that
/// the list keeps without any of its definition lines is excluded where the gapped traceback,
/// the composition-based redo or the ungapped re-evaluation of a nucleotide subject fetches it
/// (seqsrc_seqdb.cpp:302-313). It was searched and counts in the statistics; a gapped search's
/// preliminary hit lists hold it (it took its place there), and its hits leave the search
/// before the final hit lists are made, so they take no place in them. A program removes
/// such subjects from the preliminary hit lists right before its traceback (`retain`), after
/// their cut and trim (`ADAPTIVE_CBS`); for the composition-based redo the places of their
/// lists in its stream count (`marks`, `FetchMarks`), since they change NCBI's status of the
/// batch; an ungapped search of a nucleotide database drops a subject's HSPs before they
/// reach the preliminary hit lists. Shared by the threads of a search (`Sync`); each subject's
/// header is read once.
///
/// NCBI's fetch reads the header of every subject it fetches (`GetSeqIDs`), so a header that
/// cannot be read ends NCBI's search there (exit 255 in the traceback, `BLAST engine error`
/// in the ungapped re-evaluation) even where the subject would not be reported; LOSAT refuses
/// such a search there (`refusal`). The composition-based redo (and the Smith-Waterman redo)
/// fetches only the matches that its early termination test leaves (blast_kappa.c:3525-3540):
/// a stream's list whose header cannot be read stays in it (`marks_noting`,
/// `FetchedReads::unreadable`), and the redo's program refuses the search only where NCBI's redo
/// fetches it (`refusal_at`, found as the reads of a UTF8String header are: `first_redo_fetch`).
pub(crate) struct FetchExcluded<'a> {
    check: LineCheck<'a, LineRead>,
    /// The first of the reads of `excludes` that took a UTF8String for a VisibleString, in the
    /// ordinary traceback's order (`FetchedUtf8::traceback_first`).
    utf8: crate::seqdb::Utf8Reads,
}

impl<'a> FetchExcluded<'a> {
    /// The check of `db`'s fetches; `None` where they exclude nothing (no negative seqid
    /// list).
    pub(crate) fn of(db: &'a SeqDb) -> Option<Self> {
        db.excludes_lineless_at_fetch().then(|| FetchExcluded {
            check: LineCheck::new(db),
            utf8: Default::default(),
        })
    }

    /// The database whose fetches this checks.
    pub(crate) fn db(&self) -> &'a SeqDb {
        self.check.db
    }

    /// Reads the headers of `ordinals` (the subjects of the items that a batch's checks of its
    /// lists will be given, `retain`, `retain_noting` or `marks_noting`, where those read them in
    /// another order: the hit lists', the redo's or decreasing ordinal) in the order of the
    /// database's files and keeps their answers for those checks
    /// (`LineCheck::read_in_file_order`): an error is not kept, so a check reads that header
    /// again at its item, and what the checks exclude and return (the UTF8String reads and the
    /// headers that cannot be read, in the items' order; the first of the latter where it is
    /// the error) is the same as without these reads.
    pub(crate) fn read_in_file_order(&self, ordinals: impl IntoIterator<Item = u32>) {
        self.check.read_in_file_order(ordinals);
    }

    /// Whether the fetch of `ordinal` excludes it; the reader's error where its header cannot
    /// be read (`refusal`). A header that holds a UTF8String where a VisibleString is expected
    /// is noted, in increasing ordinal (`take_utf8`): of a fetch that reads every subject with
    /// hits, as the ungapped re-evaluation of a nucleotide subject does.
    pub(crate) fn excludes(&self, ordinal: u32) -> Result<bool, SeqDbError> {
        self.excludes_noting(ordinal, &self.utf8)
    }

    /// `excludes`, with the read of a UTF8String header noted in `reads` (in increasing ordinal):
    /// a check that the batches of a search share and that are searched side by side, each with
    /// its own note (TBLASTN's `stage_d_pipeline::BatchFetches::excludes`).
    pub(crate) fn excludes_noting(
        &self,
        ordinal: u32,
        reads: &crate::seqdb::Utf8Reads,
    ) -> Result<bool, SeqDbError> {
        let read = self
            .check
            .read(ordinal)
            .map_err(|error| read_error(self.check.db, ordinal, error))?;
        if read.utf8 {
            reads.note_ordinal(self.check.db, u128::from(ordinal), ordinal);
        }
        Ok(!read.kept)
    }

    /// Notes in `reads` NCBI's fetch of the sequence `ordinal`, whose header holds a UTF8String
    /// where a VisibleString is expected (the batch's first such fetch: `FetchedUtf8`).
    pub(crate) fn note_fetched(&self, reads: &crate::seqdb::Utf8Reads, ordinal: u32) {
        reads.note_ordinal(self.check.db, 0, ordinal);
    }

    /// The first of the reads of `excludes` since the last call that took a UTF8String for a
    /// VisibleString (a batch takes its own after its search). With `end`, only a read of a
    /// sequence before that ordinal id counts (`ScanEnd::stopped_at`; the note kept is the one of
    /// the smallest ordinal id).
    pub(crate) fn take_utf8(&self, end: Option<u32>) -> Option<crate::seqdb::SeqLocation> {
        self.utf8
            .take()
            .filter(|note| end.is_none_or(|end| note.order < u128::from(end)))
            .map(|note| note.at)
    }

    /// `items` (preliminary hit lists, or HSP lists) without those on a subject the fetch
    /// excludes, in their order; `ordinal` names an item's subject (`None`: kept). The first
    /// header that cannot be read, in the order of `items`, is the error (with its ordinal),
    /// and `items` is left as it was. The items whose header holds a UTF8String where a
    /// VisibleString is expected are returned (`FetchedUtf8`: those that NCBI's fetches of the
    /// item read post its warning).
    pub(crate) fn retain<T>(
        &self,
        items: &mut Vec<T>,
        ordinal: impl Fn(&T) -> Option<u32>,
    ) -> Result<Vec<FetchedUtf8>, (u32, SeqDbError)> {
        // The traceback fetches every subject: the first header that cannot be read ends it.
        let (marks, reads) = self.read_marks(items, ordinal, |_| (), false)?;
        marks.retain(items);
        Ok(reads.utf8.into_iter().map(|(read, ())| read).collect())
    }

    /// `retain` of the lists of a composition-based redo's stream (which its fetches read in
    /// the stream's order), each `FetchedUtf8` with `noted(item)` of its item (what its redo's
    /// order and early termination test read of it, `redo_fetches`): a list whose header cannot
    /// be read stays (`FetchedReads::unreadable`), and its program refuses the search where the
    /// redo fetches it (`refusal_at`).
    pub(crate) fn retain_noting<T, N>(
        &self,
        items: &mut Vec<T>,
        ordinal: impl Fn(&T) -> Option<u32>,
        noted: impl Fn(&T) -> N,
    ) -> FetchedReads<N> {
        let (marks, reads) = self.marks_noting(items, ordinal, noted);
        marks.retain(items);
        reads
    }

    /// Which of `items` (the preliminary hit lists of a redo's stream, in the stream's order)
    /// are on a subject the fetch excludes (`FetchMarks`); `ordinal` names an item's subject
    /// (`None`: fetched). The items whose header holds a UTF8String where a VisibleString is
    /// expected and those whose header cannot be read come with them (`FetchedReads`, each with
    /// `noted(item)`), as `retain_noting` returns them: the one read of the items' headers for
    /// all. A list whose header cannot be read is neither kept nor excluded by NCBI's fetch,
    /// which ends the search where its redo reaches it; it stays in the stream (marked as kept),
    /// so that the redo tests its early termination as NCBI's does.
    pub(crate) fn marks_noting<T, N>(
        &self,
        items: &[T],
        ordinal: impl Fn(&T) -> Option<u32>,
        noted: impl Fn(&T) -> N,
    ) -> (FetchMarks, FetchedReads<N>) {
        match self.read_marks(items, ordinal, noted, true) {
            Ok(marks) => marks,
            Err(_) => unreachable!("a deferred read error is noted, not returned"),
        }
    }

    /// `marks_noting`; with `defer` false, the first header that cannot be read, in the order
    /// of `items`, is the error (with its ordinal) instead (a fetch of every item: `retain`).
    fn read_marks<T, N>(
        &self,
        items: &[T],
        ordinal: impl Fn(&T) -> Option<u32>,
        noted: impl Fn(&T) -> N,
        defer: bool,
    ) -> Result<(FetchMarks, FetchedReads<N>), (u32, SeqDbError)> {
        let mut excluded = Vec::with_capacity(items.len());
        let mut reads = FetchedReads {
            utf8: Vec::new(),
            unreadable: Vec::new(),
        };
        let mut kept = 0;
        for (index, item) in items.iter().enumerate() {
            let keeps = match ordinal(item) {
                Some(ordinal) => match self.check.read(ordinal) {
                    Ok(read) => {
                        if read.utf8 {
                            reads.utf8.push((
                                FetchedUtf8 {
                                    index,
                                    kept: read.kept,
                                    before: kept,
                                    ordinal,
                                },
                                noted(item),
                            ));
                        }
                        read.kept
                    }
                    Err(error) if !defer => {
                        return Err((ordinal, read_error(self.check.db, ordinal, error)));
                    }
                    Err(_) => {
                        reads.unreadable.push((
                            FetchedUtf8 {
                                index,
                                kept: true,
                                before: kept,
                                ordinal,
                            },
                            noted(item),
                        ));
                        true
                    }
                },
                None => true,
            };
            kept += usize::from(keeps);
            excluded.push(!keeps);
        }
        Ok((FetchMarks(excluded), reads))
    }

    /// The error of a search of `db` whose redo fetches the sequence `ordinal`, whose header
    /// cannot be read (`FetchedReads::unreadable`): `refusal` of the error of a new read of it
    /// (NCBI's error where the header file does not open, else LOSAT's refusal in `program`'s
    /// name).
    #[cold]
    #[inline(never)]
    pub(crate) fn refusal_at(db: &SeqDb, ordinal: u32, program: &str) -> anyhow::Error {
        match db.line_read(ordinal) {
            Err(error) => Self::refusal((ordinal, read_error(db, ordinal, error)), program),
            // Not met in any run found: the reader keeps no state of a read that failed, and a
            // header file that did not open (missing, or past the limit of open files) does not
            // open at the second read, as what runs between the two (the reports of the batches
            // before) keeps the header files it opens and closes its LMDB files again. Where it
            // does open, LOSAT refuses the search.
            Ok(_) => FetchRefusal(
                refusal(
                    &format!(
                        "under the negative seqid list NCBI reads the definition lines of each \
                         sequence that its search aligns again, and those of sequence {ordinal} \
                         cannot be read"
                    ),
                    program,
                )
                .to_string(),
            )
            .into(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-203
    /// The error of a search whose traceback or redo fetches `ordinal` and cannot read its header
    /// (`error`), where NCBI's search fails: NCBI's own error where the header file does not open
    /// (missing, without permission, past the limit of open files), which no catch of the
    /// traceback stage takes (`database_error`, exit status 2); else LOSAT's refusal, in
    /// `program`'s name (`FetchRefusal`), where a header file whose bytes the system does not
    /// give keeps its own words (`losat_reader_error`). A fetch of the preliminary stage has
    /// `preliminary_refusal`.
    pub(crate) fn refusal((ordinal, error): (u32, SeqDbError), program: &str) -> anyhow::Error {
        if error.ncbi_message().is_some() {
            return database_error(error, program);
        }
        if error.is_unreadable() {
            return FetchRefusal(losat_reader_error(&error, program)).into();
        }
        // A header that LOSAT refuses where it is read (`seqdb::Volume::filtered_mask`) keeps
        // that refusal's words.
        if matches!(error, SeqDbError::Unsupported { .. }) {
            return FetchRefusal(database_error(error, program).to_string()).into();
        }
        FetchRefusal(
            refusal(
                &format!(
                    "under the negative seqid list NCBI reads the definition lines of each \
                     sequence that its search aligns again, and those of sequence {ordinal} \
                     cannot be read ({error})"
                ),
                program,
            )
            .to_string(),
        )
        .into()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:240-251
    /// `refusal` of a fetch that the preliminary stage makes, the ungapped re-evaluation's of a
    /// subject with HSPs (`-ungapped` of blastn and tblastn, tblastx): NCBI's own error is the
    /// engine error that `CLocalBlast` makes of each `CSeqDBException` there
    /// (`search_read_error`, exit status 3).
    pub(crate) fn preliminary_refusal(failed: (u32, SeqDbError), program: &str) -> anyhow::Error {
        if failed.1.ncbi_message().is_some() {
            return batch_read_error(search_read_error(failed.1, program));
        }
        Self::refusal(failed, program)
    }
}

/// Which lists of a composition-based redo's stream, by their place in it, are on a subject
/// that NCBI's fetch excludes (`FetchExcluded::marks_noting`; none without a negative seqid
/// list, `FetchMarks::default`). NCBI's redo loop tests such a list's early termination first,
/// like any other's; where the test does not stop the list, the fetch excludes the subject and
/// NCBI sets the status of the thread back to 0 and goes on with the next list, with no redo and
/// no heap insert, so a failed Smith-Waterman redo before it no longer fails the batch; where
/// the test stops the list, nothing changes (core's `SwBatchStatus::reaches_redo`, the order of
/// the two steps for every program's redo loop). One owner of the question "is this list's
/// subject excluded at the fetch", with two readers: TBLASTN's `stage_d_pipeline` keeps the marked
/// lists in its stream and asks `SwBatchStatus::reaches_redo` at each (the X-drop redo has no
/// status, so a marked list is a list skipped there); BLASTP's `exclude_fetched` removes them and
/// keeps their places (`blastp::blast_engine::database::FetchExcludedMatch`), which both of its
/// redo loops read through the same rule with one function
/// (`blastp::blast_engine::redo_run::query_fetch_excluded_reached`): the one-thread loop after
/// each query's loop, and the replay of the parallel redo's windows when it passes the query
/// (`blastp::x_redo_par`, `XSwBatch`). The other programs remove such lists with
/// `FetchExcluded::retain`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3525-3540
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3560-3575
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:306-314
#[derive(Debug, Default)]
pub(crate) struct FetchMarks(Vec<bool>);

impl FetchMarks {
    /// The marks of `items` under `excluded` (`FetchExcluded::marks_noting`), with the items
    /// whose header holds a UTF8String where a VisibleString is expected; none without it.
    pub(crate) fn of_noting<T, N>(
        excluded: Option<&FetchExcluded<'_>>,
        items: &[T],
        ordinal: impl Fn(&T) -> Option<u32>,
        noted: impl Fn(&T) -> N,
    ) -> (Self, FetchedReads<N>) {
        match excluded {
            Some(excluded) => excluded.marks_noting(items, ordinal, noted),
            None => (Self::default(), FetchedReads::default()),
        }
    }

    /// `items` (those the marks were made of) without the excluded ones, in their order.
    fn retain<T>(&self, items: &mut Vec<T>) {
        let mut index = 0;
        items.retain(|_| {
            index += 1;
            !self.excluded(index - 1)
        });
    }

    /// Whether the fetch excludes the subject of the stream's item `index`.
    #[inline(always)]
    pub(crate) fn excluded(&self, index: usize) -> bool {
        self.0.get(index).copied().unwrap_or(false)
    }
}

/// What the one read of the headers of a stream's lists (`FetchExcluded::marks_noting`) found
/// beyond the marks, each subject with its item's note (`FetchedUtf8`, and what its caller's
/// redo reads of the item).
#[derive(Debug)]
pub(crate) struct FetchedReads<N> {
    /// The subjects whose header holds a UTF8String where a VisibleString is expected: the first
    /// that NCBI's fetches read posts its warning.
    pub(crate) utf8: Vec<(FetchedUtf8, N)>,
    /// The subjects whose header cannot be read as NCBI's read adjusts it (a string `BL_ORD_ID`
    /// tag in a volume after the first, a record NCBI's read fails on) or that LOSAT refuses
    /// where it reads it (`seqdb::Volume::filtered_mask`, whose warning or error NCBI gives at
    /// that read): their lists stay in the stream, and where NCBI's redo fetches one (found as the first fetched UTF8String read is,
    /// `first_redo_fetch`) its search ends; LOSAT refuses it there
    /// (`FetchExcluded::refusal_at`). Their `kept` is true.
    pub(crate) unreadable: Vec<(FetchedUtf8, N)>,
}

impl<N> Default for FetchedReads<N> {
    fn default() -> Self {
        FetchedReads {
            utf8: Vec::new(),
            unreadable: Vec::new(),
        }
    }
}

/// The error of the read of `ordinal`'s header of `db` for `FetchExcluded::refusal`: a record
/// that NCBI's read fails on (`SeqDbError::Ncbi`, the text of NCBI's exception, which names no
/// file) is named by its header file, as the reader's other errors are.
#[cold]
#[inline(never)]
fn read_error(db: &SeqDb, ordinal: u32, error: SeqDbError) -> SeqDbError {
    if !matches!(error, SeqDbError::Ncbi(_)) {
        return error;
    }
    match db.header_file(ordinal) {
        Some(path) => SeqDbError::Format {
            path,
            message: error.to_string(),
        },
        None => error,
    }
}

/// LOSAT's refusal of `FetchExcluded::refusal`, a type of its own so that a program that
/// reports the other errors of its search as NCBI's engine errors passes it on as it is.
#[derive(Debug)]
pub(crate) struct FetchRefusal(String);

impl std::fmt::Display for FetchRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for FetchRefusal {}

/// NCBI's Seq-aligns of the final hit lists of a database search (line DBID item lineless):
/// a hit on a sequence that the database's list keeps without any of its definition
/// lines, or whose lines hold no Seq-id (an edited header, without a list too; line RG
/// D1c-1c-b), gets none (`SeqDb::line_read`, blast_seqalign.cpp:1582-1586), so it leaves every
/// report, the prefetch, the taxonomy lookups and psiblast's PSSM, while it was searched, took
/// its place in the hit list before the cut to `-max_target_seqs` and counts in the
/// statistics. Each program drops such hit lists right after that cut, before the reads of
/// the reported sequences; a check reads each sequence's header once (one check per query
/// batch or search call; the reads of the reports decode the kept ones again). Under a
/// negative seqid list the search's fetches have excluded them before
/// (`FetchExcluded`), except a protein subject of an ungapped search, which no fetch checks.
pub(crate) struct SeqAligned<'a> {
    check: LineCheck<'a, LineRead>,
    /// The first read that took a UTF8String for a VisibleString, before any read that failed
    /// (`first_utf8`).
    utf8: Option<crate::seqdb::SeqLocation>,
    /// Whether a read failed: NCBI's Seq-aligns stop there, so no later read posts.
    failed: bool,
}

impl<'a> SeqAligned<'a> {
    /// The check of `db`'s hits; `None` where no hit is dropped here: the search's fetches have
    /// excluded the sequences without a line before (`fetched`, the caller's: the search fetches
    /// its subjects with `check_oid_exclusion`, a gapped search or an ungapped one of a nucleotide
    /// database; and the database's list is negative, `SeqDb::excludes_lineless_at_fetch`, which
    /// erases every line without a Seq-id).
    pub(crate) fn of(db: &'a SeqDb, fetched: bool) -> Option<Self> {
        (!(fetched && db.excludes_lineless_at_fetch())).then(|| SeqAligned {
            check: LineCheck::new(db),
            utf8: None,
            failed: false,
        })
    }

    /// Reads the headers of the subjects of `lists` (the items the batch's `retain`s will be
    /// given; `ordinal` names an item's subject as there, or nothing for one named before) in the
    /// order of the database's files and keeps their answers for `retain`
    /// (`LineCheck::read_in_file_order`): an error is not kept, so `retain` reads that header
    /// again at its place in NCBI's order, and what it keeps and notes (`first_utf8`, the stop
    /// after a failed read) is the same as without these reads.
    pub(crate) fn read_in_file_order<'t, T: 't>(
        &self,
        lists: impl IntoIterator<Item = &'t [T]>,
        ordinal: impl FnMut(&T) -> Option<u32>,
    ) {
        self.check
            .read_in_file_order(lists.into_iter().flatten().filter_map(ordinal));
    }

    /// `items` (hit lists, or the HSPs of a batch) without those on a subject that gets no
    /// Seq-align, in their order; `ordinal` names an item's subject (`None`: no database
    /// ordinal, kept). The calls of a batch give its items in NCBI's order of the Seq-aligns
    /// (query by query, each in hit-list order), so that the first read that took a
    /// UTF8String for a VisibleString is NCBI's (`first_utf8`). The batch's subjects are read
    /// first in the order of the database's files (`read_in_file_order`).
    pub(crate) fn retain<T>(&mut self, items: &mut Vec<T>, ordinal: impl Fn(&T) -> Option<u32>) {
        // A header that cannot be read counts as kept: the reads of the reports then give its
        // error, as before (NCBI's `GetSeqIDs` fails at the same Seq-align).
        let (check, utf8, failed) = (&self.check, &mut self.utf8, &mut self.failed);
        items.retain(|item| {
            ordinal(item).is_none_or(|ordinal| match check.read(ordinal) {
                Ok(read) => {
                    if read.utf8 && utf8.is_none() && !*failed {
                        *utf8 = check.db.location_of(ordinal);
                    }
                    read.kept
                }
                Err(_) => {
                    *failed = true;
                    true
                }
            })
        });
    }

    /// The batch's first read of a header record (in NCBI's order of the Seq-aligns, before a
    /// read that fails) that took a UTF8String for a VisibleString: NCBI posts its warning
    /// there, before the reads of the reports (`HeaderReader::note_earlier`), also where the
    /// sequence gets no Seq-align.
    pub(crate) fn first_utf8(&self) -> Option<crate::seqdb::SeqLocation> {
        self.utf8
    }
}

/// The reader of the headers of a search's reported database sequences (`read_header`): the
/// database, with NCBI's lookup of the Seq-align ids of those with parsed Seq-ids
/// (`SeqDb::seqid_lookup`), made at the first of them and kept for the reader's other reads.
pub(crate) struct HeaderReader<'a> {
    db: &'a SeqDb,
    /// The first of the batch's reads, in NCBI's order, that met a UTF8String where a
    /// VisibleString is expected (`first_utf8`): the reader's own and those before it
    /// (`note_earlier`), in the order of `Utf8Phase`.
    utf8: crate::seqdb::Utf8Reads,
    /// The first queries of NCBI's query batches among the reader's queries, ascending
    /// (`batch_starts`; none: one batch), which order its reads before their phases.
    batches: std::cell::OnceCell<Vec<usize>>,
    lookup: std::cell::OnceCell<crate::seqdb::lookup::SeqidLookup<'a>>,
    /// The lookup in the LMDB files that have the accession table
    /// (`SeqidLookup::in_indexed_files`), made at the first lookup that fails on a file
    /// (`failed_holders`), or why it is not made.
    indexed_lookup:
        std::cell::OnceCell<std::result::Result<crate::seqdb::lookup::SeqidLookup<'a>, String>>,
    /// Whether calls of the run before this one loaded sequences that no record holds
    /// (`TaxdbRun::unrecorded_calls`), so that the other holders of each Seq-align id are listed
    /// from the database (`unrecorded_holders`).
    unrecorded: bool,
    /// The taxonomy database of the search path where `taxdb.bti` is found and it opens, asked at
    /// the first record whose title NCBI can make from its taxids (`source_taxname`): the
    /// database's files (`SeqDb::taxdb`), read without the texts of opening, which are the run's
    /// for its first lookup (`TaxdbRun`).
    taxdb: std::cell::OnceCell<Option<&'a crate::seqdb::taxdb::TaxDb>>,
    /// What `source_taxname` looked up, as NCBI's volume keeps it (`seqdb::taxdb::TaxCache`).
    source_names: crate::seqdb::taxdb::TaxCache,
    /// `LookupTexts::of`, asked at the first record found with other taxids or in another
    /// volume (`copy_of`).
    lookup_texts: std::cell::OnceCell<LookupTexts>,
}

/// How a sequence of a database differs from another as the reports show them
/// (`HeaderReader::copy_of`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum RecordCopy {
    /// NCBI's formatters show the one as the other.
    Same,
    /// The same but where a report writes the taxids or their names.
    OtherTaxids,
    /// The same definition lines but for their taxids, and letters, that a report can still
    /// show apart (`FoundInstead::CopyApart`).
    Apart(crate::report::db_subject::CopyApart),
    /// A report can show the one apart.
    Differs,
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:216-221
/// What the lookups of the taxonomy database of the search path of a database write
/// (`TaxdbRun`): the texts of opening it, once at the run's first lookup (the static
/// `CTaxDBFileInfo`), and the offset error of its last entry at each volume's lookup of that
/// taxid. Nothing without `taxdb.bti` on the path.
#[derive(Clone, Copy, Debug, Default)]
struct LookupTexts {
    /// The database writes texts of opening.
    open: bool,
    /// The taxid whose lookup writes the offset error (`TaxDb::offset_error_taxid`).
    offset_error_taxid: Option<i32>,
    /// The database does not open or read: taken to write a text at any lookup.
    unknown: bool,
}

impl LookupTexts {
    /// Whether a lookup of `taxid` takes the slot of the offset error's taxid in its volume's
    /// 256-slot cache (`taxid & 255`, `CSeqDBIntCache::Lookup`): that taxid itself, or another
    /// that clears it from there (review 2 of RG-D bp-taxgate, R2-H1).
    fn takes_error_slot(self, taxid: i32) -> bool {
        self.offset_error_taxid
            .is_some_and(|error| taxid > 0 && tax_cache_slot(taxid) == tax_cache_slot(error))
    }

    /// Whether some lookup writes a text.
    fn any(self) -> bool {
        self.open || self.unknown || self.offset_error_taxid.is_some()
    }

    /// The texts of the lookups of the taxonomy database of `db`.
    fn of(db: &SeqDb) -> Self {
        if !db.taxdb_found() {
            return Self::default();
        }
        let Some(taxdb) = db.taxdb() else {
            return Self::default();
        };
        let unknown = Self {
            unknown: true,
            ..Self::default()
        };
        // The database's files, read without the texts of opening, which stay for the run's first
        // lookup.
        let Ok(taxdb) = taxdb.database() else {
            return unknown;
        };
        let Ok(offset_error_taxid) = taxdb.offset_error_taxid() else {
            return unknown;
        };
        Self {
            open: !taxdb.open_messages().is_empty(),
            offset_error_taxid,
            unknown: false,
        }
    }

    /// Whether the texts depend on which of two copies NCBI fetches, the one with the taxids
    /// `taxids` looked up by its volume or the other with `other` by another volume (each
    /// `ParsedSubject::volume_taxids`): the offset error where either holds its taxid, the texts
    /// of opening where only one of them looks a taxid up (the run's first lookup can move).
    fn differ(self, taxids: &[i32], other: &[i32]) -> bool {
        (self.open && taxids.is_empty() != other.is_empty())
            || self.per_volume(taxids)
            || self.per_volume(other)
    }

    /// Whether a volume's lookups of the taxids `taxids` can write a text that another volume's
    /// lookups of them write again: the offset error.
    fn per_volume(self, taxids: &[i32]) -> bool {
        !taxids.is_empty()
            && (self.unknown
                || self
                    .offset_error_taxid
                    .is_some_and(|taxid| taxids.contains(&taxid)))
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1098-1185
// A load looks the positive taxids of its record's lines up in its volume's 256-slot cache
// (`taxid & 255`, a miss stored too, on the main thread), which asks the taxonomy database only
// where the slot does not hold the taxid: the offset error of `L` comes again only after a lookup
// of another taxid of its slot in that volume (line DBID item pcnc: RG-D's `-db "pa pb pcn"`,
// where batch 2's load of C finds 99990 kept since batch 1 and writes nothing). The lookups
// depend on the volume and the taxids of the load, not on which of its sequences it loads.
/// The lookups of the run that a batch's loads meet, as a check of a load that LOSAT does not make
/// asks them ([`check_prefetched_parsed`], `ShownHolders::shown`): whether NCBI's load of the
/// holder writes the texts that LOSAT's of the subject writes ([`PrefetchLookups::same_texts`]).
#[derive(Clone, Copy)]
pub(crate) struct PrefetchLookups<'r> {
    run: &'r TaxdbRun,
    /// The record of the run's lookups that the batch's loads meet: `None` where LOSAT does not
    /// know it.
    slots: Option<SlotsAt>,
}

/// Which of the run's records of its lookups a check asks ([`PrefetchLookups`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SlotsAt {
    /// The lookups that the run recorded so far, asked before the batch's prefetch (BLASTP's and
    /// BLASTX's checks of each batch; the check of a batch's prefetch loads among the posts of
    /// their titles, [`TitleLoads::ask`], of BLASTN, BLASTX, TBLASTN and TBLASTX, each asked
    /// after the loads of the batches before and before its own).
    Now,
    /// The lookups of a check made after the prefetches of a call's batches (BLASTN's, TBLASTN's
    /// and TBLASTX's; BLASTP's of its batches' prefetch loads among the posts of their titles),
    /// for a subject not named yet: those that the prefetch of the subject's batch met
    /// ([`PrefetchLookups::of_batch`]), unknown until the subject's batch is named.
    AfterPrefetch,
    /// The lookups that the run recorded before the prefetch of the query batch numbered `0` began
    /// ([`TaxdbRun::note_prefetch`]), asked after it: the checks of a subject whose load that
    /// prefetch gave.
    BeforePrefetchOf(usize),
}

impl<'r> PrefetchLookups<'r> {
    /// The lookups of `run` where LOSAT does not know which of them a batch's loads meet.
    pub(crate) fn unknown(run: &'r TaxdbRun) -> Self {
        Self { run, slots: None }
    }

    /// The lookups that `run` recorded so far, for a check made before the batch's prefetch.
    pub(crate) fn now(run: &'r TaxdbRun) -> Self {
        Self {
            run,
            slots: Some(SlotsAt::Now),
        }
    }

    /// The lookups that the checks of the reports of a call's batches of `run`, made after their
    /// prefetches, meet: for each subject, those before the prefetch of its batch
    /// ([`PrefetchLookups::of_batch`]).
    pub(crate) fn after_prefetch(run: &'r TaxdbRun) -> Self {
        Self {
            run,
            slots: Some(SlotsAt::AfterPrefetch),
        }
    }

    /// The lookups that the check of a subject meets whose load the prefetch of the query batch
    /// `batch` gave (`report::db_subject::HitLoads::prefetched_batches`, by its number in the
    /// run's record, as [`batch_prefetch`] notes it: `None` where LOSAT does not name one batch),
    /// for lookups made after the prefetches ([`PrefetchLookups::after_prefetch`]); any other
    /// lookups as they are.
    pub(crate) fn of_batch(self, batch: Option<usize>) -> Self {
        match self.slots {
            Some(SlotsAt::AfterPrefetch) => Self {
                slots: batch.map(SlotsAt::BeforePrefetchOf),
                ..self
            },
            _ => self,
        }
    }

    /// Runs `check` once for each answer of `answers` (what the batches' prefetches gave for one
    /// subject, by batch number: `report::db_subject::HitLoads::prefetched_batches`) that is
    /// another sequence (`HitLoad::Shown`), with that answer and the lookups before that batch's
    /// prefetch ([`PrefetchLookups::of_batch`]); where none is, once with no answer and the
    /// lookups of no named batch. Each batch's slots are checked with its own holder (RG-D
    /// pf-batch D2: a subject in the prefetches of several batches).
    pub(crate) fn each_shown(
        self,
        answers: &[crate::report::db_subject::PrefetchAnswer],
        mut check: impl FnMut(Option<crate::report::db_subject::HitLoad>, Self) -> Result<()>,
    ) -> Result<()> {
        let mut shown = answers
            .iter()
            .filter(|answer| matches!(answer.load(), crate::report::db_subject::HitLoad::Shown(_)))
            .peekable();
        if shown.peek().is_none() {
            return check(None, self.of_batch(None));
        }
        shown.try_for_each(|answer| check(Some(answer.load()), self.of_batch(answer.batch())))
    }

    /// Whether the texts of the taxonomy database of `db` (whose texts are `texts`) that LOSAT's
    /// prefetch load of the reported sequence `ordinal` with parsed Seq-ids `subject` writes can
    /// differ from those of NCBI's load of the other sequence `holder` in its place (by ordinal
    /// id, with its definition lines, whose positive taxids its volume looks up:
    /// [`defline_set_taxids`], the one producer of them for both callers; review 2 of line DBID
    /// item pcnc, N2): [`PrefetchLookups::differ`] over [`prefetch_load`]'s answer as it is (also
    /// a load of nothing: no taxid), and where LOSAT's prefetch refuses the subject,
    /// [`PrefetchLookups::apart`] of the subject's own taxids (review 2, N3: with the clause of
    /// the offset error's slot). `false` without `taxdb.bti` on the search path, where no lookup
    /// writes a text. The one question of the shared check ([`check_prefetched_parsed`]) and of
    /// the holder writer (`ShownHolders::shown`; line DBID item pcnc, review of session 5, F1 and
    /// F2).
    fn load_differs(
        self,
        db: &SeqDb,
        texts: LookupTexts,
        (ordinal, subject): (u32, &crate::report::db_subject::ParsedSubject),
        (holder, set): (u32, &crate::seqid::DeflineSet),
        program: &str,
    ) -> Result<bool> {
        if !db.taxdb_found() {
            return Ok(false);
        }
        let held = defline_set_taxids(set);
        Ok(match prefetch_load(db, ordinal, subject, program)? {
            Some((blob, own)) => self.differ(db, texts, [(blob, &own[..]), (holder, &held[..])]),
            // LOSAT's prefetch refuses the subject: the static answer.
            None => self.apart(db, texts, &subject.volume_taxids(), &held),
        })
    }

    /// Whether a load that looks up the positive taxids `own` and NCBI's load of another sequence
    /// that looks up `other` in its place (each in its volume) can write other texts of the
    /// taxonomy database of `db` (whose texts are `texts`) or leave the volumes' caches apart for
    /// the loads after them, before the run's lookups are asked ([`PrefetchLookups::same_texts`]):
    /// `LookupTexts::differ`; on a database with a taxonomy cache collision
    /// ([`TaxdbRun::cache_collision`]) a load that looks up a taxid of the offset error's slot (it
    /// clears the offset error's taxid from there, so a later lookup of that taxid in its volume
    /// writes the error again; review 2 of RG-D bp-taxgate, R2-H1); and the load of `own` or NCBI's
    /// load of the other sequence faults ([`TaxdbRun::load_faults`]; review 2 of line DBID
    /// item pcnc, N1; review 3, N-c: where only LOSAT's load faults, the refusal names the
    /// taxonomy database's texts and not the crash of [`TaxdbRun::volume_load`]; NCBI's load of
    /// the other sequence is then answered, and LOSAT does not reach its bytes).
    fn apart(self, db: &SeqDb, texts: LookupTexts, own: &[i32], other: &[i32]) -> bool {
        let slot = |taxids: &[i32]| taxids.iter().any(|&taxid| texts.takes_error_slot(taxid));
        texts.differ(own, other)
            || (self.run.cache_collision(db).is_some() && (slot(own) || slot(other)))
            || self.run.load_faults(db, Some(other))
            || self.run.load_faults(db, Some(own))
    }

    /// Whether the texts of the taxonomy database of `db` (whose texts are `texts`) that LOSAT's
    /// prefetch load of a subject `loads[0]` writes ([`prefetch_load`]) can differ from those of
    /// NCBI's load of the other sequence `loads[1]` in its place, or the two loads leave the
    /// volumes' caches apart for the loads after them (each a sequence by ordinal id with the
    /// positive taxids that its volume looks up): [`PrefetchLookups::apart`], unless the two loads
    /// write the same texts ([`PrefetchLookups::same_texts`]).
    fn differ(self, db: &SeqDb, texts: LookupTexts, loads: [(u32, &[i32]); 2]) -> bool {
        let [(_, own), (_, other)] = loads;
        self.apart(db, texts, own, other) && !self.same_texts(db, texts, loads)
    }

    /// Whether NCBI's load of the other sequence `loads[1]` writes the texts of the taxonomy
    /// database of `db` (whose texts are `texts`) that LOSAT's load of the subject `loads[0]`
    /// writes in its place, and leaves the volumes' caches as that load does (each a sequence by
    /// ordinal id with the positive taxids that its volume looks up,
    /// `ParsedSubject::volume_taxids`; LOSAT's is [`prefetch_load`]'s). Two loads that look up no
    /// taxid; else, where the taxonomy database opens, maps `taxdb.btd` (`TaxDb::maps_null`: a
    /// lookup that reads a record faults, as its taxid decides) and has no taxonomy cache collision
    /// ([`TaxdbRun::cache_collision`], where a lookup of another taxid of the offset error's slot
    /// clears it): two loads of one volume where both or neither look a taxid up and both or
    /// neither the offset error's (the cache's slot of that taxid then holds it after the first
    /// lookup, and nothing takes it from there), or two loads that write nothing
    /// ([`PrefetchLookups::write_nothing`]). `false` where LOSAT does not know.
    fn same_texts(self, db: &SeqDb, texts: LookupTexts, loads: [(u32, &[i32]); 2]) -> bool {
        if loads.iter().all(|(_, lookups)| lookups.is_empty()) {
            return true;
        }
        if texts.unknown
            || self.run.prefetch_texts(db).maps_null
            || self.run.cache_collision(db).is_some()
        {
            return false;
        }
        let [own, other] = loads.map(|(ordinal, taxids)| {
            let volume = db.volume_index(ordinal).ok();
            let last = texts
                .offset_error_taxid
                .is_some_and(|last| taxids.contains(&last));
            (volume, !taxids.is_empty(), last)
        });
        (own.0.is_some() && own == other) || self.write_nothing(db, texts, loads)
    }

    /// Whether the loads `loads` of a batch, of a taxonomy database of `db` that opens, maps
    /// `taxdb.btd` and has no taxonomy cache collision ([`PrefetchLookups::same_texts`]), whose
    /// texts are `texts`, write no text and leave its volumes' caches as they were: no text of
    /// opening, and each load of the offset error's taxid finds it in its volume's slot for
    /// certain (`SlotHolds::Last`, in the record that `slots` names; with no other taxid of that
    /// slot in the volume, nothing takes it from there). `false` where LOSAT does not know.
    fn write_nothing(self, db: &SeqDb, texts: LookupTexts, loads: [(u32, &[i32]); 2]) -> bool {
        let Some(slots) = self.slots else {
            return false;
        };
        if texts.open {
            return false;
        }
        let Some(last) = texts.offset_error_taxid else {
            return true;
        };
        loads.iter().all(|&(ordinal, lookups)| {
            !lookups.contains(&last)
                || db
                    .volume_index(ordinal)
                    .is_ok_and(|volume| self.run.slot_holds(volume, slots) == SlotHolds::Last)
        })
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:715-753
// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:279-288
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:262-266
// NCBI's prefetch of a query batch's reported subjects (`BlastFormatter_PreFetchSequenceData`)
// runs where `s_PreFetchSeqs` says so: never at `PRE_FETCH_SEQS_LIMIT` 0 or below one of the
// batch's Seq-aligns, always at `INT_MAX`, else for every format that `s_IsPrefetchFormat` takes:
// not the Seq-annots 8, 9 and 12, nor the archive 11. The applications but psiblast write the
// archive without calling the prefetch (blastp's, and so tblastn's, tblastx's, rpsblast's,
// blastn's and blastx's, cited at `blastinput::app::check_prefetch_environment`); psiblast's
// rounds call it before their test of the archive.
/// The first format of a run as NCBI's prefetch of each query batch asks it (`format_type`), with
/// whether the application calls the prefetch before it writes the archive (psiblast): the one
/// owner of whether a batch's prefetch runs ([`PrefetchFormat::batch_prefetches`]), which every
/// question of it takes ([`BatchPrefetch`], [`batch_loads`], [`prefetches_subjects`],
/// [`prefetch_off`], [`prefetch_may_be_off`]; review 5 of line DBID pfoff-4, M2: the batches'
/// answer from the limit and the count alone took psiblast's outfmt 8, 9 and 11 for prefetched).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct PrefetchFormat {
    /// `-outfmt`'s number, as the programs give it to the formatter (the query-anchored 1 to 4
    /// as 0, DECISIONS T3-4; the tables 10 and 20 as 6).
    outfmt: i32,
    /// Whether the application calls the prefetch before it writes the archive (psiblast).
    archive_after_prefetch: bool,
}

impl PrefetchFormat {
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:259-277
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:360-365,490-496,538-544
    /// The first format `outfmt` of a run (`archive_after_prefetch`: whether the application calls
    /// `BlastFormatter_PreFetchSequenceData` before `WriteArchive`, true for `psiblast` and for
    /// `deltablast` when `-num_iterations != 1`; `ResolvedBlastpArgs::archive_after_prefetch`).
    pub(crate) fn of(outfmt: i32, archive_after_prefetch: bool) -> Self {
        Self {
            outfmt,
            archive_after_prefetch,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313
    /// Whether the format's own run keeps the scope of the batches before at a batch's prefetch:
    /// outfmt 5's formatter alone does, whatever other formats the call writes. The one choice for
    /// the query records that the prefetch's scope holds ([`PrefetchQueries::new`]) and for the
    /// finds ([`PrefetchFormat::own_scope`]).
    pub(crate) fn keeps_scope(self) -> bool {
        self.outfmt == crate::blastinput::app::output_format::XML
    }

    /// The view `seen` of a database search's finds as the format's own run reads them at a batch's
    /// prefetch and at the reads of its reports one by one: outfmt 5's formatter keeps its scope,
    /// and so the queries of the batches before, for the run; every other format's holds one
    /// batch's ([`PrefetchFormat::keeps_scope`]). The one choice of that scope in BLASTN and
    /// TBLASTX: for the texts and the stop of the call's first format, and of a later one that
    /// prefetches where the first does not (`FormatBatches::later_prefetch`), of which TBLASTX asks
    /// the stop alone (`tblastx::database::refuse_later_stop`).
    pub(crate) fn own_scope(
        self,
        seen: crate::report::query_bioseq::FoundFrom<'_>,
    ) -> crate::report::query_bioseq::FoundFrom<'_> {
        seen.in_scope(crate::blastinput::query_batch::QueryScopeSpan::of(
            false,
            self.keeps_scope(),
        ))
    }

    /// The format's number (`PrefetchFormat::of`).
    pub(crate) fn outfmt(self) -> i32 {
        self.outfmt
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1066-1133
    /// Which rows of the format's reports read the subjects' Bioseqs, which NCBI's formatters
    /// fetch one by one where a batch's prefetch does not run, of `rows` (a field list's
    /// `TabularSpec::subject_fetch`, every row of the other formats): none of the Seq-annots (8, 9
    /// and 12) and the archive (11), whose writers put the Seq-aligns as they are into the
    /// Seq-annot (`x_WrapAlignmentInSeqAnnot`, after `PruneSeqalign`, which compares the
    /// Seq-align ids) or the archive (`BlastBuildArchive`) and load no subject (review 5 of line
    /// DBID pfoff-4, M1).
    pub(crate) fn report_rows(
        self,
        rows: crate::report::tabular::SubjectFetch,
    ) -> crate::report::tabular::SubjectFetch {
        if self.reports_load_no_subject() {
            crate::report::tabular::SubjectFetch::Never
        } else {
            rows
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:713-723
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:737-739
    /// Whether the format's reports load no subject: the Seq-annots (8, 9 and 12) and the archive
    /// (11), which `s_IsPrefetchFormat` leaves out and whose writers read no Bioseq of a subject
    /// (`report_rows`), so that blast_formatter builds no definition line class when it formats
    /// an object in them (its build point after the object). At `PRE_FETCH_SEQS_LIMIT=2147483647`
    /// NCBI's prefetch returns before `s_IsPrefetchFormat` and loads the subjects for 8, 9 and 12
    /// too, which builds the class; LOSAT's blast_formatter refuses that run (`Refusal::Prefetch`).
    pub(crate) fn reports_load_no_subject(self) -> bool {
        use crate::blastinput::app::output_format::{
            ARCHIVE_FORMAT, ASN_BINARY, ASN_TEXT, JSON_SEQALIGN,
        };
        matches!(
            self.outfmt,
            ASN_TEXT | ASN_BINARY | ARCHIVE_FORMAT | JSON_SEQALIGN
        )
    }

    /// Whether a batch's prefetch reads its Seq-aligns (their subject ids and ranges,
    /// `s_ExtractSeqidsAndRanges`) where the limit `limit` allows its count: the application
    /// calls it for the format, which `s_IsPrefetchFormat` takes or which the limit `INT_MAX`
    /// takes whatever it is. Of the archive (`ARCHIVE_FORMAT`), whether a run of the archive alone
    /// prefetches (psiblast's and multi-round deltablast's at `INT_MAX`), so that the posts of a
    /// batch's prefetch are its too (`query_warnings::query_posts`).
    pub(crate) fn reads_at(self, limit: Option<i32>) -> bool {
        use crate::blastinput::app::output_format::{
            ARCHIVE_FORMAT, ASN_BINARY, ASN_TEXT, JSON_SEQALIGN,
        };
        let called = self.outfmt != ARCHIVE_FORMAT || self.archive_after_prefetch;
        called
            && (limit == Some(i32::MAX)
                || !matches!(
                    self.outfmt,
                    ASN_TEXT | ASN_BINARY | ARCHIVE_FORMAT | JSON_SEQALIGN
                ))
    }

    /// Whether the prefetch of a batch of `seq_aligns` Seq-aligns runs at the limit `limit`
    /// (`s_PreFetchSeqs`): the one rule.
    pub(crate) fn runs_at(self, limit: Option<i32>, seq_aligns: usize) -> bool {
        self.reads_at(limit) && !prefetch_off_at(limit, seq_aligns)
    }

    /// Whether the prefetch of a query batch whose results hold `seq_aligns` Seq-aligns (one for
    /// each HSP of a gapped search, the count of outfmt 7's `# N hits found`, one for each subject
    /// of an ungapped one: [`subject_seq_aligns`]) runs: the one answer of every program.
    pub(crate) fn batch_prefetches(self, seq_aligns: usize) -> bool {
        self.runs_at(prefetch_seqs_limit(), seq_aligns)
    }

    /// Whether the prefetch of each query batch of a run of this format runs where that of a run
    /// of `other` runs, at the limit `limit`: the formats differ only in whether the application
    /// reads the Seq-aligns at all (`reads_at`); the count of a batch decides the same for both.
    pub(crate) fn batches_as(self, other: PrefetchFormat, limit: Option<i32>) -> bool {
        self.reads_at(limit) == other.reads_at(limit)
    }
}

/// What of a search but its format decides whether it looks the names of its subjects' taxids up:
/// the options of `psiblast` and `deltablast` ([`TaxNameReads::NONE`] for every other program). The
/// one rule ([`TaxNameReads::of_format`]), of the engines ([`TaxNameReads::of_formats`]) and of
/// `-logfile`'s refusal (`seqdb::DbUse`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct TaxNameReads {
    /// `PrefetchFormat::of`'s: `psiblast`. (`deltablast`'s application calls the prefetch before
    /// it writes the archive only with other rounds than one, which look the names up anyway.)
    pub(crate) archive_after_prefetch: bool,
    /// `-num_iterations` is 1, its default.
    pub(crate) one_round: bool,
    /// `-save_pssm_after_last_round`.
    pub(crate) save_last: bool,
    /// `-phi_pattern`.
    pub(crate) phi: bool,
}

impl TaxNameReads {
    pub(crate) const NONE: Self = Self {
        archive_after_prefetch: false,
        one_round: true,
        save_last: false,
        phi: false,
    };

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:246-321
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:380-398,518-524,569-575
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2024-2126
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:125-146
    /// Whether a search of the format `outfmt` looks the names of its subjects' taxids up at the
    /// `PRE_FETCH_SEQS_LIMIT` `limit`: NCBI's data loader looks them up where it loads a subject,
    /// which these do:
    /// - a report of any format but the Seq-annots (8, 9 and 12) and the archive (11), and the
    ///   batches' prefetch, which takes the Seq-annots at the limit `INT_MAX`
    ///   (`PrefetchFormat::reads_at`, true of every other format);
    /// - a PHI-BLAST round's outfmt 11, which `PrintPhiResult` writes as the pairwise report;
    /// - the PSSM that `psiblast` and `deltablast` make of the subjects for another round than one
    ///   or for `-save_pssm_after_last_round`. A PHI-BLAST run at 8, 9 or 12 ends at its first
    ///   round's report (`Program type 'phiblastp' not supported`), before a PSSM.
    pub(crate) fn of_format(self, outfmt: i32, limit: Option<i32>) -> bool {
        let phi_report =
            self.phi && outfmt == crate::blastinput::app::output_format::ARCHIVE_FORMAT;
        let pssm = !self.phi && (!self.one_round || self.save_last);
        phi_report
            || pssm
            || PrefetchFormat::of(outfmt, self.archive_after_prefetch).reads_at(limit)
    }

    /// Whether a search that writes the formats `outfmts` (their `-outfmt` values) looks its
    /// subjects' names up (`SeqDb::set_reads_tax_names`): any of them does. A call without formats
    /// (a library call's hit lists) and a format that does not parse, which the call refuses,
    /// leave the look-up on. `deltablast`'s domain search is such a call too, whose database takes
    /// the run's answer instead (`DeltaRun::open_side`).
    pub(crate) fn of_formats<'o>(self, outfmts: impl IntoIterator<Item = &'o [u8]>) -> bool {
        let limit = prefetch_seqs_limit();
        let mut outfmts = outfmts.into_iter().peekable();
        outfmts.peek().is_none()
            || outfmts.any(|outfmt| {
                crate::blastinput::app::parse_formatting_string(outfmt)
                    .map_or(true, |choice| self.of_format(choice.number, limit))
            })
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:727-753 (cited at
// `PrefetchFormat`)
/// Whether NCBI's formatters, or psiblast's PSSM, may read a batch's reported sequences one by
/// one, not all at once before its report: a batch's prefetch can be off for the first format
/// `format` ([`PrefetchFormat::batch_prefetches`]: `PRE_FETCH_SEQS_LIMIT` is an integer other than
/// `INT_MAX`, or the format is one that NCBI does not prefetch for; the readers of the headers do
/// not count the Seq-aligns, the reports of each batch do, [`BatchPrefetch`]). A value that is no
/// integer stops NCBI before its report; LOSAT refuses it in
/// `blastinput::app::check_prefetch_environment` (not for an archive that NCBI writes without the
/// prefetch).
///
/// `limit` is the run's limit ([`prefetch_seqs_limit`]), which the caller reads once for the run
/// (review 3 of line RG-KB item 9b-2, R3-L2: a read of the environment per batch costs every
/// run).
pub(crate) fn prefetch_may_be_off(format: PrefetchFormat, limit: Option<i32>) -> bool {
    !format.reads_at(limit) || limit.is_some_and(|limit| limit != i32::MAX)
}

/// Whether NCBI's prefetch is off for a query batch whose results hold `seq_aligns` Seq-aligns
/// in a run of the first format `format` ([`PrefetchFormat::batch_prefetches`]). Its formatters
/// then fetch the sequences that each query's report shows, after the query's own warnings, where
/// the report reads them (`TabularSpec::subject_fetch`).
pub(crate) fn prefetch_off(format: PrefetchFormat, seq_aligns: usize) -> bool {
    !format.batch_prefetches(seq_aligns)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:764-772 (cited at
// `prefetch_stop`)
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-904 (cited at
// `report::tabular::TabularSpec::subject_fetch`): where nothing was loaded before, a row reads
// the subject's Bioseq only for the fields that need it.
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:811-813
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1216-1217 (the pairwise
// report's alignments; its description lines likewise, 1550-1551)
/// What NCBI's BLAST database data loader loaded for a query batch (`RegisterIds`; the run's
/// record, `TaxdbRun::note_loaded`), as [`batch_loads`] tells it: the one answer to whether
/// the batch's prefetch ran.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum BatchLoads {
    /// The prefetch ran: every subject of the batch's Seq-aligns, those that `s_PreFetchSeqs`
    /// counts (psiblast's traceback hit lists, before the formatter's cut to `-max_target_seqs`).
    Prefetched,
    /// The prefetch did not run ([`prefetch_off`]: `PRE_FETCH_SEQS_LIMIT` turned it off, or the
    /// format is one that NCBI does not prefetch for): the subjects that the reports NCBI writes
    /// read, after the formatter's cut to the hitlist size (`PruneSeqalign`), by the first
    /// format's rows (`TabularSpec::subject_fetch`; `Every` for a format that reads the subjects
    /// and is not a field list, `Never` for the Seq-annots and the archive, which read nothing of
    /// them), and those that psiblast's PSSM reads; a report that NCBI's XML stream cut before
    /// its hits loads nothing ([`XmlCuts`], [`LoadedBefore::subjects`]).
    Read(crate::report::tabular::SubjectFetch),
}

impl BatchLoads {
    /// The rows that these loads read of the hit lists that a batch's reports show, in a program
    /// whose prefetched set is its reported set (BLASTN, TBLASTN, BLASTX, TBLASTX): every subject
    /// where the prefetch ran, else the first format's rows (`Read`). Not psiblast's, whose
    /// prefetch reads its traceback beyond the reports' cut and whose PSSM reads more
    /// (`blastp::blast_engine::report_prep`). The one owner of that rule (review 7 of line DBID
    /// loadord, L2).
    pub(crate) fn reported_rows(self) -> crate::report::tabular::SubjectFetch {
        match self {
            BatchLoads::Prefetched => crate::report::tabular::SubjectFetch::Every,
            BatchLoads::Read(rows) => rows,
        }
    }

    /// The queries of the batch of the queries `span` (by query of the call, as `cuts` counts
    /// them) that these loads are made for: the batch at once where the prefetch ran (it loads the
    /// subjects of the batch's Seq-aligns before the reports); where it is off, each query whose
    /// report NCBI writes, alone: not one whose outfmt 5 report NCBI's XML stream cut before its
    /// hits (`cuts`), which loads nothing. The one walk of a batch's reports for the run's record
    /// ([`LoadedBefore::subjects`], BLASTX's `ReportedSubjects::note_loaded`; review 7 of line DBID
    /// loadord, L2).
    pub(crate) fn report_spans<'c>(
        self,
        cuts: XmlCuts<'c>,
        span: std::ops::Range<usize>,
    ) -> impl Iterator<Item = std::ops::Range<usize>> + 'c {
        let (batch, each) = match self {
            BatchLoads::Prefetched => (Some(span), None),
            BatchLoads::Read(_) => (None, Some(span)),
        };
        batch.into_iter().chain(
            each.into_iter()
                .flatten()
                .filter(move |&query| !cuts.cut(query))
                .map(|query| query..query + 1),
        )
    }
}

/// What NCBI's BLAST database data loader loads for a query batch with `seq_aligns` Seq-aligns
/// in a run of the first format `format` ([`BatchLoads`]): `Prefetched` where its prefetch runs
/// ([`PrefetchFormat::batch_prefetches`]); where it does not ([`prefetch_off`]), what its reports
/// read, `rows` (the first format's), which each program applies to the hit lists that its
/// reports show (review 3 of line DBID loadord, H2; review 6, H1: psiblast's prefetched set holds
/// its traceback beyond the reports' cut; review 5 of line DBID pfoff-4, H2: psiblast's outfmt 8,
/// 9 and 11 prefetch nothing).
pub(crate) fn batch_loads(
    format: PrefetchFormat,
    seq_aligns: usize,
    rows: crate::report::tabular::SubjectFetch,
) -> BatchLoads {
    batch_loads_at(prefetch_seqs_limit(), format, seq_aligns, rows)
}

/// [`batch_loads`] with the limit `limit`: the run's [`prefetch_seqs_limit`], or a call's own
/// ([`BatchPrefetch::limit`], 0 for a deltablast domain section with rounds, which NCBI formats
/// with no prefetch), so that every reader of a call's prefetch takes the call's one limit.
pub(crate) fn batch_loads_at(
    limit: Option<i32>,
    format: PrefetchFormat,
    seq_aligns: usize,
    rows: crate::report::tabular::SubjectFetch,
) -> BatchLoads {
    if format.runs_at(limit, seq_aligns) {
        BatchLoads::Prefetched
    } else {
        BatchLoads::Read(rows)
    }
}

/// [`prefetch_off`] with the limit `limit` (`prefetch_seqs_limit`).
fn prefetch_off_at(limit: Option<i32>, seq_aligns: usize) -> bool {
    limit.is_some_and(|limit| {
        limit != i32::MAX
            && (limit == 0 || i64::try_from(seq_aligns).unwrap_or(i64::MAX) > i64::from(limit))
    })
}

/// The query batches of a call before a batch's prefetch that the call holds, for the run's record
/// of what NCBI's BLAST database data loader loaded for them ([`batch_prefetch`]'s `before`,
/// [`LoadedBefore::subjects`]): the hits of the call (`hits`, in each program's form: BLASTP's,
/// BLASTN's and TBLASTN's final hit lists by query, TBLASTX's reported hits in report order), the
/// queries of each batch (`spans`), the first format, whose prefetch the batches ask
/// (`format`, [`PrefetchFormat`]), the `PRE_FETCH_SEQS_LIMIT` that decides whether each batch's
/// prefetch is off (`limit`, [`prefetch_seqs_limit`] as the caller read it: once for the call in
/// BLASTP, TBLASTN and TBLASTX, where the record is built in BLASTN, so that the walk reads no
/// environment: review 6 of line RG-KB item 9b-2, R6-N1), which rows of the first format read a
/// subject where a batch's prefetch is off (`rows`, `TabularSpec::subject_fetch`), and the outfmt
/// 5 reports that NCBI's XML stream cuts before their hits (`cuts`, the call's [`XmlCuts`], which
/// the texts that they leave ask too: [`XmlReportsBefore`]).
pub(crate) struct LoadedBefore<'a, T> {
    pub(crate) hits: &'a [T],
    pub(crate) spans: &'a [std::ops::Range<usize>],
    pub(crate) format: PrefetchFormat,
    pub(crate) limit: Option<i32>,
    pub(crate) rows: crate::report::tabular::SubjectFetch,
    pub(crate) cuts: XmlCuts<'a>,
}

// By hand: a derive would ask `T: Copy` of the hits it only borrows.
impl<T> Clone for LoadedBefore<'_, T> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<T> Copy for LoadedBefore<'_, T> {}

impl<'a, T> LoadedBefore<'a, T> {
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:764-766 (cited above
    // `batch_loads`: no prefetch, the reports load what they read)
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:372-375 (cited at
    // `report::query_warnings::ReadCursor::cut`: an `Iteration` that the stream cut makes no
    // `Hit`, so it loads nothing)
    /// What NCBI's BLAST database data loader loaded for each held batch, in the order of the
    /// batches, each with the batch's number (its first query, as the stream numbers it for
    /// `TaxdbRun::note_loaded`): `loaded(span, hits, loads)` of the batch of the queries `span`,
    /// whose hits `batch` gives (`None`: the call does not hold them) and whose loads are
    /// `batch_loads_at` of their Seq-aligns (`seq_aligns(span, hits)`, [`subject_seq_aligns`]) at
    /// the run's limit (`limit`); where they are the reports' reads ([`BatchLoads::Read`]), of each
    /// query of the batch whose report NCBI writes (`span` its query alone; not one whose outfmt 5
    /// report the stream cut before its hits, `cuts`, which loads nothing: review 6 of line DBID
    /// loadord, H2). The walk over the batches and the one question whether a batch's prefetch is
    /// off are here, which of its reports load is [`BatchLoads::report_spans`]; how each program
    /// counts its Seq-aligns and which of its subjects a batch's loads read stay with its hit lists
    /// (review 4 of line DBID loadord, L4; [`BatchLoads::reported_rows`] where its prefetched set
    /// is its reported set).
    pub(crate) fn subjects<I>(
        self,
        batch: impl Fn(&'a [T], std::ops::Range<usize>) -> Option<&'a [T]> + 'a,
        seq_aligns: impl Fn(std::ops::Range<usize>, &'a [T]) -> usize + 'a,
        loaded: impl Fn(std::ops::Range<usize>, &'a [T], BatchLoads) -> I + 'a,
    ) -> impl Iterator<Item = (usize, I::Item)> + 'a
    where
        I: IntoIterator + 'a,
        I::IntoIter: 'a,
    {
        let Self {
            hits,
            spans,
            format,
            limit,
            rows,
            cuts,
        } = self;
        spans
            .iter()
            .flat_map(move |span| {
                let Some(held) = batch(hits, span.clone()) else {
                    return Vec::new();
                };
                let loads = batch_loads_at(limit, format, seq_aligns(span.clone(), held), rows);
                loads
                    .report_spans(cuts, span.clone())
                    .filter_map(|queries| {
                        Some((span.start, queries.clone(), batch(hits, queries)?, loads))
                    })
                    .collect()
            })
            .flat_map(move |(number, span, hits, loads)| {
                loaded(span, hits, loads)
                    .into_iter()
                    .map(move |subject| (number, subject))
            })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1417-1446
/// The number of Seq-aligns NCBI makes of a subject's `hsps` HSPs, which [`prefetch_off`]
/// counts: one for each HSP of a gapped search (`BLASTHspListToSeqAlign`), one for all of them
/// in an ungapped search (`BLASTUngappedHspListToSeqAlign`; TBLASTX's is always ungapped).
pub(crate) fn subject_seq_aligns(hsps: usize, gapped: bool) -> usize {
    if gapped {
        hsps
    } else {
        usize::from(hsps > 0)
    }
}

/// Whether NCBI's prefetch is off for every query batch of a run of the first format `format`:
/// `PRE_FETCH_SEQS_LIMIT` is 0 or negative, or the format is one that NCBI does not prefetch for
/// ([`prefetch_off`] of a batch without Seq-aligns). A run whose reports then read no subject
/// looks no taxid up, so it has no refusal of NCBI's taxonomy cache to ask for.
pub(crate) fn prefetch_always_off(format: PrefetchFormat) -> bool {
    prefetch_always_off_at(format, prefetch_seqs_limit())
}

/// [`prefetch_always_off`] with the limit `limit`, the run's [`prefetch_seqs_limit`]
/// ([`prefetch_may_be_off`]).
pub(crate) fn prefetch_always_off_at(format: PrefetchFormat, limit: Option<i32>) -> bool {
    !format.runs_at(limit, 0)
}

/// Whether the prefetch of each query's batch reads the batch's reported subjects
/// (`BatchPrefetch::reads`), by the one rule ([`PrefetchFormat::batch_prefetches`]): NCBI counts
/// each batch's Seq-aligns against a positive `PRE_FETCH_SEQS_LIMIT` ([`prefetch_off`]), so a
/// batch above it reads nothing of its subjects before its reports, whose formatters then read
/// them one by one, as every batch of a format that NCBI does not prefetch for (psiblast's PSSM
/// reads them so in outfmt 8, 9 and 11: review 5 of line DBID pfoff-4, H2 and H3). That matters for a call whose
/// reports read nothing of the subjects ([`ParsedShown::prefetched`], refused by
/// [`check_prefetched_parsed`]) and for the weak matches of NCBI's scope, which only such
/// reads make ([`BatchPrefetch::loads_one_by_one`], walked by
/// [`crate::report::db_subject::ScopeWalk`]). A batch whose prefetch runs and fails at a subject
/// whose lookup throws on the id (`ParsedSubject::prefetch_fails`, [`batch_prefetch`]'s warning)
/// leaves its later loads to its reports, which load its subjects one by one too
/// ([`BatchPrefetch::loads_one_by_one`]; line DBID pfoff-7).
#[derive(Debug)]
pub(crate) struct BatchPrefetch(Batches, BatchStarts, BatchFails, Limit);

/// The run's `PRE_FETCH_SEQS_LIMIT` that decided a call's [`BatchPrefetch`]
/// ([`prefetch_seqs_limit`]), for the call's other answers of the limit
/// ([`BatchPrefetch::limit`]).
#[derive(Debug)]
struct Limit(Option<i32>);

/// Whether the prefetch of the batch of each query of a call runs and fails at a subject whose
/// lookup throws on the id ([`BatchPrefetch`]).
#[derive(Debug)]
struct BatchFails(Vec<bool>);

/// The query batch of each query of a call ([`BatchPrefetch::report_read`]): the first query of
/// its batch, as the call's batch ranges number it; `None` for a query of no batch range.
#[derive(Debug)]
struct BatchStarts(Vec<Option<usize>>);

/// The prefetch of the batches of a call ([`BatchPrefetch`]).
#[derive(Debug)]
enum Batches {
    /// Every batch prefetches (no limit, `INT_MAX`, a subject set, a test).
    Every,
    /// No batch does (0 or below, a format that NCBI does not prefetch for).
    None,
    /// Whether the batch of each query of the call prefetches (a positive limit); `None` for a
    /// query of no batch range, which is taken both ways ([`BatchPrefetch::reads`]).
    Each(Vec<Option<bool>>),
}

/// The batches of a call of `queries` queries whose first is the run's query `first` (`batches`,
/// the queries of each batch as the run numbers them; the whole call as one batch where `batches`
/// is empty): of each, its first query as the run numbers it and its queries numbered from the
/// call's first, as the call's hit lists are (empty for a batch that the run wrote before the
/// call). The one numbering of a call's batches ([`BatchPrefetch::at`]; BLASTN's run reads,
/// `blastn::blast_engine::database::run_reads`; review RVU12B N6 of line RG-XT item X7-2h-U12).
pub(crate) fn call_batches(
    first: usize,
    queries: usize,
    batches: &[std::ops::Range<usize>],
) -> impl Iterator<Item = (usize, std::ops::Range<usize>)> + '_ {
    let whole = batches.is_empty().then_some(first..first + queries);
    (whole.into_iter())
        .chain(batches.iter().cloned())
        .map(move |batch| {
            let span = batch.start.saturating_sub(first).min(queries)
                ..batch.end.saturating_sub(first).min(queries);
            (batch.start, span)
        })
}

impl BatchPrefetch {
    /// The batches of a call of `queries` queries (its hit lists, numbered from 0) of a run of the
    /// first format `format`: `batches`, the ranges of the queries of each batch numbered from
    /// `first` (the call's first query; ranges before it are the batches written before), or the
    /// whole call as one batch where `batches` is empty; `seq_aligns` counts the Seq-aligns of the
    /// hit lists of a range of the call ([`subject_seq_aligns`]), and `fails` tells whether the
    /// prefetch of a range (numbered as the hit lists) would fail at one of its reported subjects
    /// whose lookup throws on the id and that the range's scope does not find as a query
    /// ([`BatchPrefetch::prefetch_fails_in`]; [`BatchPrefetch::prefetch_fails_among`] for
    /// TBLASTN, which passes no finds, with its open case), asked of the ranges that prefetch. A query
    /// of no range is taken both as prefetched and as read one by one.
    pub(crate) fn of(
        format: PrefetchFormat,
        queries: usize,
        first: usize,
        batches: &[std::ops::Range<usize>],
        seq_aligns: impl Fn(std::ops::Range<usize>) -> usize,
        fails: impl Fn(std::ops::Range<usize>) -> bool,
    ) -> Self {
        Self::at(
            prefetch_seqs_limit(),
            format,
            queries,
            first,
            batches,
            (seq_aligns, fails),
        )
    }

    /// [`BatchPrefetch::of`] with the limit `limit`, the run's [`prefetch_seqs_limit`] read once by
    /// the caller ([`prefetch_may_be_off`]).
    pub(crate) fn at(
        limit: Option<i32>,
        format: PrefetchFormat,
        queries: usize,
        first: usize,
        batches: &[std::ops::Range<usize>],
        (seq_aligns, fails): (
            impl Fn(std::ops::Range<usize>) -> usize,
            impl Fn(std::ops::Range<usize>) -> bool,
        ),
    ) -> Self {
        let mut starts = vec![None; queries];
        for (start, span) in call_batches(first, queries, batches) {
            starts[span].fill(Some(start));
        }
        let starts = BatchStarts(starts);
        // No batch's count decides where every count gives the same answer.
        let every = if !format.runs_at(limit, 0) {
            Batches::None
        } else if format.runs_at(limit, usize::MAX) {
            Batches::Every
        } else {
            let mut on = vec![None; queries];
            for (_, span) in call_batches(first, queries, batches) {
                if !span.is_empty() {
                    let prefetches = format.runs_at(limit, seq_aligns(span.clone()));
                    on[span].fill(Some(prefetches));
                }
            }
            Batches::Each(on)
        };
        // The batches that prefetch and whose prefetch fails.
        let mut failing = vec![false; queries];
        if !matches!(every, Batches::None) {
            for (_, span) in call_batches(first, queries, batches) {
                let prefetches = match &every {
                    Batches::Each(on) => on.get(span.start).copied().flatten() == Some(true),
                    Batches::Every | Batches::None => true,
                };
                if !span.is_empty() && prefetches && fails(span.clone()) {
                    failing[span].fill(true);
                }
            }
        }
        Self(every, starts, BatchFails(failing), Limit(limit))
    }

    /// The run's `PRE_FETCH_SEQS_LIMIT` that decided the call's batches, for its other answers of
    /// the limit (`TitleReads::of_outfmts`) without reading the environment again.
    pub(crate) fn limit(&self) -> Option<i32> {
        self.3 .0
    }

    /// Whether the batch of the call's query `query` prefetches; `None` for a query of no batch.
    fn batch_of(&self, query: usize) -> Option<bool> {
        match &self.0 {
            Batches::Every => Some(true),
            Batches::None => Some(false),
            Batches::Each(on) => on.get(query).copied().flatten(),
        }
    }

    /// Whether the prefetch of the batch of the call's query `query` runs (it may fail: a lookup
    /// that throws on the id ends its loads, one that fails on a file stops the run there,
    /// [`batch_prefetch`]); not for a query of no batch.
    pub(crate) fn prefetches(&self, query: usize) -> bool {
        self.batch_of(query) == Some(true)
    }

    /// Whether the batch of the call's query `query` prefetches and its prefetch fails at a
    /// subject whose lookup throws on the id.
    fn prefetch_fails(&self, query: usize) -> bool {
        self.2 .0.get(query).copied().unwrap_or(false)
    }

    /// Whether the prefetch of a batch of the call fails at a subject whose lookup throws on the
    /// id: [`batch_prefetch`] writes its warning there, also without `taxdb.bti`.
    pub(crate) fn fails_somewhere(&self) -> bool {
        self.2 .0.contains(&true)
    }

    /// Whether the reports of the batch of the call's query `query` may load the query's subjects
    /// one by one: its prefetch is off, or the query is of no batch (taken both ways, as in
    /// [`BatchPrefetch::reads`]), or its prefetch fails at a subject whose lookup throws on the id
    /// (NCBI's prefetch catches it and ends its loads; the reports load the subjects it did not).
    /// The one answer of every reader of the reports' loads (review 1 of line DBID pf7, H1 and
    /// M2): where a subject's load throws (`ParsedSubject::lookup_throws`), where NCBI's scope can
    /// match an id weakly ([`BatchPrefetch::report_read`], [`BatchPrefetch::reads`]), the texts of
    /// the reports' reads (each program's report model, after the batch's prefetch where it runs:
    /// the loads that a failed prefetch never made write theirs there) and psiblast's PSSM reads.
    pub(crate) fn loads_one_by_one(&self, query: usize) -> bool {
        !self.prefetches(query) || self.prefetch_fails(query)
    }

    /// The queries of each query batch of the call, numbered from 0 as the call's hit lists, in
    /// order (the queries of no batch range next to each other as one batch), each with whether
    /// its reports load the subjects one by one ([`BatchPrefetch::loads_one_by_one`]; a query of
    /// no batch range taken both ways). The batches of LOSAT's refusal of the `-subject` records
    /// that NCBI's scope finds one for the other (`report::db_subject::refuse_weak_batches`).
    pub(crate) fn report_batches(
        &self,
    ) -> impl Iterator<Item = (std::ops::Range<usize>, bool)> + '_ {
        let mut end = 0;
        self.1 .0.chunk_by(|a, b| a == b).map(move |batch| {
            let span = end..end + batch.len();
            end = span.end;
            let one_by_one = span.clone().any(|query| self.loads_one_by_one(query));
            (span, one_by_one)
        })
    }

    /// How the report of the call's query `query` reads its subjects, for the walk of the
    /// reports' loads (`report::db_subject::HitLoads::of_call`): one by one or not
    /// ([`BatchPrefetch::loads_one_by_one`]), after a prefetch that fails or not
    /// (`ReportRead::prefetch_fails`), in the scope of its query batch, named by the batch's
    /// first query as the call's batch ranges number it plus `base` (the number of the call's
    /// first batch range in the run's record, `TaxdbRun::loads_before`; `None` for a query of no
    /// batch range).
    pub(crate) fn report_read(
        &self,
        query: usize,
        base: usize,
    ) -> crate::report::db_subject::ReportRead {
        crate::report::db_subject::ReportRead {
            one_by_one: self.loads_one_by_one(query),
            batch: self
                .1
                 .0
                .get(query)
                .copied()
                .flatten()
                .map(|start| start + base),
            prefetch_fails: self.prefetch_fails(query),
        }
    }

    /// What the batches read of the subjects of `reported`, the (query of the call, ordinal id)
    /// of each reported subject of each query: the subjects that a batch whose prefetch is on
    /// reports, and those that a batch whose reports load them one by one reports (its prefetch
    /// is off or fails, [`BatchPrefetch::loads_one_by_one`]; `BatchReads::shown`). The subjects are
    /// listed only where a positive limit counts the batches' Seq-aligns or a prefetch fails.
    pub(crate) fn reads(&self, reported: impl IntoIterator<Item = (usize, u32)>) -> BatchReads {
        let each = match &self.0 {
            Batches::Every if !self.fails_somewhere() => return BatchReads(BatchesRead::Every),
            Batches::None => return BatchReads(BatchesRead::None),
            Batches::Every | Batches::Each(_) => {
                let mut on = std::collections::HashSet::new();
                for (query, ordinal) in reported {
                    if self.batch_of(query) != Some(false) {
                        on.insert(ordinal);
                    }
                }
                BatchesRead::Each { on }
            }
        };
        BatchReads(each)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297 (cited at
    // `prefetched_subjects`)
    /// Whether the prefetch of a batch whose reported subjects are `subjects` (each a key whose
    /// ordinal id `ordinal` gives and, with parsed Seq-ids, its parsed subject) fails at one whose
    /// lookup throws on the id (`ParsedSubject::prefetch_fails`) and whose place no query of the
    /// batch's scope (`queries`) takes ([`PrefetchQueries::hides`], the one predicate of the
    /// subjects that the prefetch leaves out): NCBI's scope gives the query's Bioseq for such an id
    /// before its data loader is asked, so the lookup neither throws nor fails the prefetch. The
    /// one answer of the batch's failure for its loads (the `fails` of [`BatchPrefetch::of`]:
    /// [`BatchPrefetch::loads_one_by_one`], `ReportRead::prefetch_fails`), in agreement with its
    /// warning ([`BatchPrefetch::warns_among`]): line DBID dlz-thr-f0, where the failure without
    /// the finds had made the reports load one by one and throw where NCBI writes the query's
    /// record. BLASTP, PSIBLAST, DELTABLAST, BLASTN and TBLASTX, which note every query that a
    /// scope finds for a reported subject, pass those finds ([`PrefetchQueries::of_finds`]);
    /// BLASTX and RPSTBLASTN, which note theirs after this answer
    /// (`blastx::database::ReportedSubjects::refuse_ids_of_queries`), pass the batch's scope itself
    /// (line DBID pig-rps-range). The finds, the scope and the ordinal ids are asked only of a subject whose
    /// lookup throws on the id: none on an ordinary run.
    pub(crate) fn prefetch_fails_in<'s, K>(
        subjects: impl IntoIterator<Item = (K, Option<&'s crate::report::db_subject::ParsedSubject>)>,
        ordinal: impl Fn(K) -> u32,
        queries: &PrefetchQueries<'_>,
    ) -> bool {
        let held = std::cell::OnceCell::new();
        subjects.into_iter().any(|(key, parsed)| {
            parsed.is_some_and(crate::report::db_subject::ParsedSubject::prefetch_fails)
                && !queries.hides(ordinal(key), parsed, &held)
        })
    }

    /// Whether the prefetch of a batch whose reported subjects are `subjects` fails at one whose
    /// lookup throws on the id ([`batch_prefetch`]'s warning; `ParsedSubject::prefetch_fails`),
    /// before the scope's finds ([`BatchPrefetch::prefetch_fails_in`] with none): the gate of
    /// [`BatchPrefetch::may_warn_among`] and of deltablast's `psi_round::may_fail_prefetch`, and the
    /// `fails` of [`BatchPrefetch::of`] of TBLASTN,
    /// which passes no finds (`PrefetchQueries::found`): a found subject whose lookup throws is
    /// refused before a report that would read its load (`FoundWriters::reads_found_loads`, X7-3
    /// PR-D).
    /// Open case (reviews 1 S2 and 2 S4 of line DBID item dlz-thr-f0): the prefetch itself does
    /// not fail at a subject that a query of the batch's scope takes ([`PrefetchQueries::hides`]),
    /// so TBLASTN writes no warning there, as NCBI, but its loads still count the batch as failed;
    /// and TBLASTN's readers of a throw read the call's record (`HitLoads::thrown`,
    /// `stops_report`, `HitLoads::merged`), not the report's
    /// (`HitLoads::thrown_in`, `HitLoads::in_report`), which is the same while every TBLASTN report
    /// that would read a found subject's throw is refused (its call spans the query batches):
    /// `TblastnDatabase::open_for_rows` and `subject_read_texts`,
    /// `tblastn::database::reported_subjects`, `tblastn::stage_e_report`'s default rows and
    /// `stopped_subject`, `common::tabular::TabularSubjects::stopped_subject`
    /// (with BLASTN's and TBLASTX's), `blast_xml::HitNames::of` and the organism report
    /// (`report::tax_report`). Its owner is line RG-KB's item x73-finds, the pull request after
    /// X7-3 PR-D (#2070): it asks [`BatchPrefetch::prefetch_fails_in`] instead of this, passes
    /// BLASTX's and RPSTBLASTN's finds to `CallReads::found` (TBLASTN's walk has them,
    /// `tblastn::database::found_keys`; BLASTX's are made after its walk) and TBLASTN's to
    /// [`PrefetchQueries::finding`], moves TBLASTN's readers to the report's answer and removes
    /// `FoundWriters::reads_found_loads`, with outfmt 18 rows and the rows `db.thr.tblastn.*`
    /// (`BATCH_SIZE=1`: one batch finds the subject as its query, another's lookup throws).
    pub(crate) fn prefetch_fails_among<'s>(
        subjects: impl IntoIterator<Item = Option<&'s crate::report::db_subject::ParsedSubject>>,
    ) -> bool {
        subjects
            .into_iter()
            .flatten()
            .any(crate::report::db_subject::ParsedSubject::prefetch_fails)
    }

    /// Whether the prefetch of a batch whose reported subjects have the parsed Seq-ids `subjects`
    /// (of `db`) can fail at all, before the scope's finds and the prefetch's selection
    /// ([`BatchPrefetch::warns_among`]): where a subject's lookup throws on its id
    /// ([`BatchPrefetch::prefetch_fails_among`]) or a load throws where a file of the run's
    /// taxonomy database (`run`) does not open ([`TaxdbRun::load_throws`]). Where it is false, so
    /// is the warning of every selection of those subjects (the selection only leaves some out).
    pub(crate) fn may_warn_among<'s>(
        db: &SeqDb,
        run: &TaxdbRun,
        subjects: impl IntoIterator<Item = Option<&'s crate::report::db_subject::ParsedSubject>>,
    ) -> bool {
        run.load_throws(db) || Self::prefetch_fails_among(subjects)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:768-788 (cited at
    // `PrefetchWarning`)
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297 (cited at
    // `prefetched_subjects`)
    /// Whether the prefetch of a batch whose reported subjects are `subjects` (of `db`, in the
    /// scope of `queries`: the call's finds noted, `PrefetchQueries::finding`) fails and so writes
    /// NCBI's warning `Error pre-fetching sequence data` ([`batch_prefetch`]): at a subject
    /// that the prefetch reaches ([`prefetch_selection`], the one selection of the prefetch's own
    /// posts: not one that a query of the batch's scope takes, which NCBI neither looks up nor
    /// loads) whose lookup throws on the id ([`BatchPrefetch::prefetch_fails_among`]), or at a load
    /// of one that throws where a file of the run's taxonomy database (`run`) does not open
    /// ([`TaxdbRun::prefetch_load_throws`]). The one predicate of the warning of a batch whose one
    /// prefetch LOSAT holds as several calls (deltablast's, [`PrefetchWarning`]), asked of each call
    /// after its finds and before any of them prefetches. Where a format writes its reports
    /// differently after such a load, the call refuses at its prefetch (`TaxonomyRefusal`), before
    /// the warning matters.
    pub(crate) fn warns_among<'s>(
        db: &SeqDb,
        run: &TaxdbRun,
        subjects: impl IntoIterator<Item = PrefetchSubject<'s>>,
        program: &str,
        queries: &PrefetchQueries<'_>,
    ) -> Result<bool> {
        let subjects: Vec<PrefetchSubject<'s>> = subjects.into_iter().collect();
        // Where no subject's lookup throws on its id and no load throws, none of those reached
        // does: the selection is not made.
        if !Self::may_warn_among(db, run, subjects.iter().map(|subject| subject.parsed)) {
            return Ok(false);
        }
        let reached = prefetch_selection(db, run, subjects, queries).subjects;
        if Self::prefetch_fails_among(reached.iter().map(|subject| subject.parsed)) {
            return Ok(true);
        }
        for subject in &reached {
            if run.prefetch_load_throws(db, subject.ordinal, subject.parsed, program)? {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753 (cited at
// `prefetch_may_be_off`)
/// The batches of each format of a call that writes several (a library call,
/// `api::local_blast`), as each format's own command line's run prefetches them: the call's
/// batches (its first format's, [`BatchPrefetch`]), or, for a later format whose prefetch reads
/// where the first's does not or the reverse ([`PrefetchFormat::batches_as`]: an archive after
/// outfmt 6, which NCBI writes in place of the prefetch, outfmt 6 after an archive, psiblast's
/// outfmt 8, 9 and 11 below `PRE_FETCH_SEQS_LIMIT=2147483647`), the one other answer of
/// `s_PreFetchSeqs`. The one owner of a later format's batches for the refusal of the records that
/// NCBI's scope finds one for the other (`report::db_subject::refuse_weak_batches`, of blastn,
/// tblastn and tblastx; blastp's, psiblast's and deltablast's `FormatReads`). Line DBID item
/// s7wk-a11, review 3 of the s7dl merge, S1: the archive's batches had taken outfmt 6's prefetch
/// and were refused.
#[derive(Debug, Default)]
pub(crate) struct FormatBatches {
    /// The batches of the formats that read by the other answer.
    other: Option<BatchPrefetch>,
    /// Whether each of the call's formats, by its index, reads by `other`.
    by_other: Vec<bool>,
}

impl FormatBatches {
    /// The batches of the call's prefetch formats `formats` (in order) at the call's limit `limit`
    /// ([`BatchPrefetch::limit`]): where a later format answers otherwise than the first, those
    /// that `batches_of` makes for it.
    pub(crate) fn of(
        formats: &[PrefetchFormat],
        limit: Option<i32>,
        batches_of: impl FnOnce(PrefetchFormat) -> BatchPrefetch,
    ) -> Self {
        let by_other = Self::formats_by_other(formats, limit);
        let other = by_other
            .iter()
            .position(|&other| other)
            .map(|index| batches_of(formats[index]));
        FormatBatches { other, by_other }
    }

    /// Whether each of the call's prefetch formats `formats` (in order) reads by the other answer
    /// than the first at the limit `limit`: the one rule of [`FormatBatches::by_other`], which the
    /// open of a run's database asks before any batch is made
    /// (`blastp::report_prep::run_answers`).
    pub(crate) fn formats_by_other(formats: &[PrefetchFormat], limit: Option<i32>) -> Vec<bool> {
        formats
            .iter()
            .map(|format| !format.batches_as(formats[0], limit))
            .collect()
    }

    /// The throw answer (`report::db_subject::FormatAnswers`, by the format's index in the call) of
    /// each of the call's formats `formats` that reads by the other answer than the first
    /// ([`FormatBatches::formats_by_other`] at the run's limit), `None` for the others: a format
    /// that is given one makes none of the first format's prefetch reads, so it writes none of
    /// their texts (`report::diag_log::Posts::write_own`, `led_by`). The one owner of that for the
    /// programs whose formats each are a throw answer of their own (BLASTN, BLASTX, TBLASTN and
    /// TBLASTX). A call of one format asks no environment.
    pub(crate) fn answers_by_other(
        formats: impl ExactSizeIterator<Item = PrefetchFormat>,
    ) -> Vec<Option<usize>> {
        if formats.len() < 2 {
            return vec![None; formats.len()];
        }
        Self::formats_by_other(&formats.collect::<Vec<_>>(), prefetch_seqs_limit())
            .into_iter()
            .enumerate()
            .map(|(index, other)| other.then_some(index))
            .collect()
    }

    /// The index, in the call's prefetch formats `formats`, of the one whose batches the call's
    /// one walk of its reports' loads takes (BLASTN, BLASTX, TBLASTN and TBLASTX, and what
    /// follows the walk: what the prefetch reads of a subject, the run's record of the loads): the
    /// first format whose reports read the subjects, since of outfmt 8, 9, 11 and 12, which NCBI
    /// writes without the prefetch, no loads are written
    /// ([`PrefetchFormat::reports_load_no_subject`]); the first where none does. Two formats that
    /// read the subjects prefetch alike at every limit ([`PrefetchFormat::reads_at`]). The texts on
    /// standard error are still those of the call's first format.
    pub(crate) fn loads_index(formats: impl IntoIterator<Item = PrefetchFormat>) -> usize {
        formats
            .into_iter()
            .position(|format| !format.reports_load_no_subject())
            .unwrap_or(0)
    }

    /// The first of the call's prefetch formats `formats` that prefetches at the limit `limit`
    /// where the call's first does not: a batch whose prefetch stops ends that format's run where
    /// the first's goes on ([`later_stop_refusal`]). Not always that of `loads_index`: at the limit
    /// `INT_MAX` outfmt 8, 9 and 12 prefetch too, after an archive ([`PrefetchFormat::reads_at`]).
    pub(crate) fn later_prefetch(
        formats: impl IntoIterator<Item = PrefetchFormat>,
        limit: Option<i32>,
    ) -> Option<PrefetchFormat> {
        let mut formats = formats.into_iter();
        if formats.next()?.reads_at(limit) {
            return None;
        }
        formats.find(|format| format.reads_at(limit))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// Whether two of the call's prefetch formats `formats` read the subjects in different scopes
    /// where the run has several query batches: outfmt 5, whose formatter keeps one scope for the
    /// run, and another format that reads or prefetches them at the limit `limit`
    /// ([`PrefetchFormat::reads_at`]), whose formatter empties its scope after each batch
    /// (`report::db_subject::FormatThrow::over_batches`). A table of fields that read nothing of a
    /// subject counts too: its batches prefetch.
    pub(crate) fn scopes_apart(
        formats: impl IntoIterator<Item = PrefetchFormat>,
        limit: Option<i32>,
    ) -> bool {
        let (mut run, mut batch) = (false, false);
        for format in formats {
            if format.outfmt == crate::blastinput::app::output_format::XML {
                run = true;
            } else {
                batch |= format.reads_at(limit);
            }
        }
        run && batch
    }

    /// The batches of the other answer, `None` where every format reads as the first.
    pub(crate) fn other(&self) -> Option<&BatchPrefetch> {
        self.other.as_ref()
    }

    /// Whether the call's format `index` reads by the other answer ([`FormatBatches::other`]).
    pub(crate) fn by_other(&self, index: usize) -> bool {
        self.other.is_some() && self.by_other.get(index) == Some(&true)
    }

    /// The batches of the call's format `index`: the call's `call`, or the other answer's.
    pub(crate) fn format<'a>(&'a self, index: usize, call: &'a BatchPrefetch) -> &'a BatchPrefetch {
        match &self.other {
            Some(other) if self.by_other(index) => other,
            _ => call,
        }
    }
}

/// What the batches of a call read of each subject they report ([`BatchPrefetch::reads`]).
#[derive(Debug)]
pub(crate) struct BatchReads(BatchesRead);

#[derive(Debug)]
enum BatchesRead {
    Every,
    None,
    /// The ordinal ids that a batch whose prefetch is on reports.
    Each {
        on: std::collections::HashSet<u32>,
    },
}

impl BatchReads {
    /// Whether a batch whose prefetch is on reports the subject `ordinal`.
    pub(crate) fn prefetched(&self, ordinal: u32) -> bool {
        match &self.0 {
            BatchesRead::Every => true,
            BatchesRead::None => false,
            BatchesRead::Each { on } => on.contains(&ordinal),
        }
    }

    /// What the reports `shown` show of the reported subject `ordinal` ([`ParsedShown::of_batches`]).
    pub(crate) fn shown(&self, shown: ParsedShown, ordinal: u32) -> ParsedShown {
        shown.of_batches(self.prefetched(ordinal))
    }
}

/// The limit of `PRE_FETCH_SEQS_LIMIT` (`app::prefetch_seqs_limit`); `None` when it is not set. A
/// value that NCBI cannot convert stops the first batch before its prefetch
/// (`app::check_prefetch_environment`), so no batch's prefetch is decided by it: the plans made
/// before the search count it as unset.
pub(crate) fn prefetch_seqs_limit() -> Option<i32> {
    crate::blastinput::app::prefetch_seqs_limit().ok().flatten()
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1372, 1439
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:58, 75-110
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:257-290, 441-462
// The BLAST database data loader loads a sequence for the id it is asked for (the blob is the OID
// with that id's handle) and asks its volume for the Bioseq with that id as the target: the
// Bioseq's ids are those of the first definition line that holds the target, so NCBI's scope
// indexes that line's ids alone; the loader registers in `m_Ids` the handle of every Seq-id of
// every definition line of the set (`RegisterIds` of the whole ASN.1 set that the Bioseq carries).
// Every load of a reported subject in NCBI's searches is a load by its Seq-align id (the reports,
// the batches' prefetch, psiblast's PSSM reads; `GetBioseq` of an OID without a target, whose
// Bioseq takes the first line's ids, puts nothing into a scope there), so the scope knows a
// sequence by the line of its own Seq-align id (review 3 of line DBID pfoff-4, M1). A load of a
// holder that the loader gives for a failing subject's id targets the line of that id; LOSAT
// refuses every such hold (`ParsedSubject::fetched`), so nothing after it is written.
/// The definition lines of a sequence in which one of NCBI's two places that answer a load before
/// its lookup finds its ids (`report::db_subject::ScopeHolders`): the one owner of that choice.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Lines {
    /// Every line: the BLAST database data loader's `m_Ids`, by exact handle.
    Every,
    /// The line by which a load by the sequence's own Seq-align id makes its Bioseq
    /// (`DeflineSet::bioseq_defline` of `DeflineSet::alignment_id`; none where no line holds it,
    /// where that load throws): NCBI's scope, by every handle that matches the id it is asked
    /// for.
    Loaded,
}

impl Lines {
    /// The Seq-ids of these lines of the set `set`, in order.
    fn ids(
        self,
        set: &crate::seqid::DeflineSet,
    ) -> impl Iterator<Item = &crate::seqid::ParsedSeqId> {
        let loaded = match self {
            Lines::Every => None,
            Lines::Loaded => Some(set.alignment_id().and_then(|id| set.bioseq_defline(id))),
        };
        set.deflines
            .iter()
            .enumerate()
            .filter(move |&(at, _)| loaded.is_none_or(|line| line == Some(at)))
            .flat_map(|(_, defline)| &defline.ids)
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471
/// The keys by which NCBI's scope finds a loaded Bioseq, of one definition line's ids, for a
/// subject's Seq-align id: those of the ids that it takes for that id (`defline_set::scope_keys`)
/// and of those that the id matches weakly (`id_scope::weak_keys`, a superset).
struct AnsweringLines {
    scope: Vec<u64>,
    weak: Vec<u64>,
}

impl AnsweringLines {
    fn of(subject: &crate::report::db_subject::ParsedSubject) -> Self {
        let (mut scope, mut weak) = (Vec::new(), Vec::new());
        crate::seqid::defline_set::scope_keys(subject.alignment_id(), &mut scope);
        crate::seqid::id_scope::weak_keys(subject.alignment_id(), &mut weak);
        AnsweringLines { scope, weak }
    }

    /// The definition lines of `set` whose ids the scope may take for the Seq-align id, in order.
    fn lines<'s>(&'s self, set: &'s crate::seqid::DeflineSet) -> impl Iterator<Item = usize> + 's {
        let mut held = Vec::new();
        let mut holds = move |id: &crate::seqid::ParsedSeqId| {
            held.clear();
            crate::seqid::defline_set::scope_keys(id, &mut held);
            if held.iter().any(|key| self.scope.contains(key)) {
                return true;
            }
            held.clear();
            crate::seqid::id_scope::kind_keys(id, &mut held);
            held.iter().any(|key| self.weak.contains(key))
        };
        (set.deflines.iter().enumerate())
            .filter(move |(_, defline)| defline.ids.iter().any(&mut holds))
            .map(|(line, _)| line)
    }
}

/// Whether a Seq-id of the lines `lines` of the sequence `ordinal` of `db` is one `CSeq_id_Handle`
/// with the key `handle` (`seqid::mask_handle::mask_handle_key`).
fn holds_handle(db: &SeqDb, ordinal: u32, handle: &[u8], lines: Lines) -> bool {
    let Ok(crate::seqdb::SequenceHeader::Parsed(set)) = db.read_header(ordinal) else {
        return false;
    };
    let held = lines.ids(&set).any(|id| {
        crate::seqid::mask_handle::mask_handle_key(id)
            .is_ok_and(|key| key.as_deref() == Some(handle))
    });
    held
}

/// The keys by which the lines of a sequence hold Seq-ids that NCBI's places give for another
/// sequence's Seq-align id: the same choices as [`HeaderReader::holds_key`] and
/// [`holds_handle`], kept as keys so that a run's reads can be compared without reading the
/// headers again (`blastp::blast_engine::archive_reads`).
#[derive(Debug, Default)]
pub(crate) struct HeldKeys {
    /// The key of the `CSeq_id_Handle` of every Seq-id of every line ([`Lines::Every`]).
    pub(crate) handles: Vec<Vec<u8>>,
    /// The scope keys and the kind keys of the Seq-ids of the loaded line ([`Lines::Loaded`]),
    /// which the Seq-align ids' scope keys and weak keys are matched against.
    pub(crate) loaded: Vec<u64>,
    /// A Seq-id whose handle depends on the other ids of the run (`TreeHandle`): its key is not
    /// known.
    pub(crate) unsure: bool,
}

/// What a sequence's lines hold ([`HeldKeys`]), of its definition lines `set`.
pub(crate) fn held_keys(set: &crate::seqid::DeflineSet) -> HeldKeys {
    let mut held = HeldKeys::default();
    for id in Lines::Every.ids(set) {
        match crate::seqid::mask_handle::mask_handle_key(id) {
            Ok(Some(key)) => held.handles.push(key),
            Ok(None) => {}
            Err(_) => held.unsure = true,
        }
    }
    for id in Lines::Loaded.ids(set) {
        crate::seqid::defline_set::scope_keys(id, &mut held.loaded);
        crate::seqid::relation::kind_keys(id, &mut held.loaded);
    }
    held
}

/// What a Seq-align id asks for ([`held_keys`] holds it): its handle's key, and its scope keys and
/// weak keys, as [`CaseHolders`] and [`WeakMatches`] ask. `None` for the handle where the id has
/// none, and `Err` where it is not known.
pub(crate) fn asked_keys(
    id: &crate::seqid::ParsedSeqId,
) -> (Result<Option<Vec<u8>>, ()>, Vec<u64>) {
    let handle = crate::seqid::mask_handle::mask_handle_key(id).map_err(|_| ());
    let mut keys = Vec::new();
    crate::seqid::defline_set::scope_keys(id, &mut keys);
    crate::seqid::relation::weak_keys(id, &mut keys);
    (handle, keys)
}

/// The words of a lookup's error `error` in LOSAT's own refusal texts: NCBI's message where it
/// has one, in LOSAT's words (`crate::wording::quoted_ncbi_message`).
fn error_words(error: &SeqDbError) -> String {
    error.ncbi_message().map_or_else(
        || error.to_string(),
        |text| crate::wording::quoted_ncbi_message(&text),
    )
}

/// The sequences that the searches of [`HeaderReader::case_holders`] find for a Seq-align id, and
/// what tells which hold an id that NCBI's scope takes for it.
struct CaseHolders<'r, 'd> {
    reader: &'r HeaderReader<'d>,
    folded: Vec<u32>,
    variants: Vec<u32>,
    /// The scope keys of the Seq-align id (`defline_set::scope_keys`).
    keys: Vec<u64>,
    /// The key of the Seq-align id's own handle, where a key in another letter case found one.
    handle: Option<Vec<u8>>,
}

impl<'r, 'd> CaseHolders<'r, 'd> {
    /// The OIDs, of `oids` (every OID of the lookup of the Seq-align id) and those found in
    /// another letter case, of the sequences whose lines `lines` hold an id that NCBI's scope
    /// takes for it: a scope key of it, or for one found under a key in another letter case, an
    /// id of its own handle. In their order, each as often as found.
    fn holders<'s>(
        &'s self,
        oids: &'s [u32],
        lines: Lines,
    ) -> impl Iterator<Item = u32> + use<'s, 'r, 'd> {
        let reader = self.reader;
        oids.iter()
            .chain(&self.folded)
            .map(|&oid| (oid, false))
            .chain(self.variants.iter().map(|&oid| (oid, true)))
            .filter(move |&(oid, variant)| {
                let other = reader.db.ordinal_of(oid);
                if variant {
                    self.handle
                        .as_deref()
                        .is_some_and(|handle| holds_handle(reader.db, other, handle, lines))
                } else {
                    reader.holds_key(
                        other,
                        &self.keys,
                        crate::seqid::defline_set::scope_keys,
                        lines,
                    )
                }
            })
            .map(|(oid, _)| oid)
    }
}

/// What [`HeaderReader::weak_matches`] finds for a Seq-align id.
enum WeakMatches {
    /// It matches nothing weakly (no weak keys).
    None,
    /// A version 5 database cannot list what it matches weakly (a name, a `pir` or `prf` id).
    Unlisted,
    /// Its weak keys (`id_scope::weak_keys`) and the OIDs of the sequences that may hold one.
    Found { keys: Vec<u64>, oids: Vec<u32> },
}

impl WeakMatches {
    /// The OIDs found whose lines `lines` hold an id of a weak key (`id_scope::kind_keys`), in
    /// their order, each as often as found.
    fn holders<'s, 'a>(
        &'s self,
        reader: &'s HeaderReader<'a>,
        lines: Lines,
    ) -> impl Iterator<Item = u32> + use<'s, 'a> {
        let (keys, oids): (&[u64], &[u32]) = match self {
            WeakMatches::Found { keys, oids } => (keys, oids),
            WeakMatches::None | WeakMatches::Unlisted => (&[], &[]),
        };
        oids.iter().copied().filter(move |&oid| {
            reader.holds_key(
                reader.db.ordinal_of(oid),
                keys,
                crate::seqid::id_scope::kind_keys,
                lines,
            )
        })
    }
}

impl<'a> HeaderReader<'a> {
    /// The reader of the headers of `db` for a call after calls of the run whose loads no record
    /// holds where `unrecorded` (`TaxdbRun::unrecorded_calls`).
    pub(crate) fn new(db: &'a SeqDb, unrecorded: bool) -> Self {
        Self {
            db,
            utf8: Default::default(),
            batches: std::cell::OnceCell::new(),
            lookup: std::cell::OnceCell::new(),
            indexed_lookup: std::cell::OnceCell::new(),
            unrecorded,
            taxdb: std::cell::OnceCell::new(),
            source_names: Default::default(),
            lookup_texts: std::cell::OnceCell::new(),
        }
    }

    /// The first of the batch's reads, in NCBI's order, of a record that holds a UTF8String where
    /// a VisibleString is expected, with the query it is posted with (`Utf8Read`): the reads of
    /// the batch's fetches and Seq-aligns (`note_earlier`), then the reader's own (`read_header`,
    /// in their order: the programs' `read_titles` read in NCBI's). The scope's reads come after
    /// them, at the loads (`ParsedSubject::scope_utf8`). NCBI's warning names it; `None` where
    /// no read names it any more (`SeqDb::names_utf8_reads`: the run has posted it, also for the
    /// BLAST archive alone).
    pub(crate) fn first_utf8(&self) -> Option<Utf8Read> {
        let note = self.utf8.first()?;
        if !self.db.names_utf8_reads() {
            return None;
        }
        Utf8Read::of_note(self.db, note)
    }

    /// `first_utf8` of the reads that NCBI makes up to the read of `phase` by `query` (a read
    /// that fails ends NCBI's Seq-aligns, before the scope reads anything).
    fn first_utf8_before(&self, phase: Utf8Phase, query: usize) -> Option<Utf8Read> {
        let note = self.utf8.first()?;
        if note.order > self.order(phase, query) || !self.db.names_utf8_reads() {
            return None;
        }
        Utf8Read::of_note(self.db, note)
    }

    /// Sets the first queries of NCBI's query batches among the reader's queries (`batches`):
    /// a search call that holds several batches reads each batch's fetches, then its
    /// Seq-aligns, before the next batch's (`Utf8Phase`).
    pub(crate) fn batch_starts(&self, starts: Vec<usize>) {
        let _ = self.batches.set(starts);
    }

    /// The first query of the batch of the reader's query `query` (`batches`; 0 without them).
    #[inline]
    pub(crate) fn batch_start(&self, query: usize) -> usize {
        self.batches.get().map_or(0, |starts| {
            starts[..starts.partition_point(|&start| start <= query)]
                .last()
                .copied()
                .unwrap_or(0)
        })
    }

    /// The place in NCBI's order of a read of `phase` by `query`: its batch's (`batch_start`),
    /// then its phase's, then its query's.
    fn order(&self, phase: Utf8Phase, query: usize) -> u128 {
        phase.order(self.batch_start(query), query)
    }

    /// Notes the reads of the batches' fetches and Seq-aligns that come before those of the
    /// reader in NCBI's order and that took a UTF8String for a VisibleString (`EarlierUtf8`).
    pub(crate) fn note_earlier(&self, earlier: EarlierUtf8) {
        for (phase, read) in [
            (Utf8Phase::Fetch, earlier.fetched),
            (Utf8Phase::Aligned, earlier.aligned),
        ] {
            if let Some((query, at)) = read {
                self.utf8.note(self.order(phase, query), at);
            }
        }
    }

    /// Notes the read of the sequence `ordinal` by query `query`, whose record holds a
    /// UTF8String or whose read failed (`first_utf8`), where it is the first.
    #[cold]
    #[inline(never)]
    fn note_utf8(&self, ordinal: u32, query: usize) {
        if self.db.names_utf8_reads() {
            self.utf8
                .note_ordinal(self.db, self.order(Utf8Phase::Reported, query), ordinal);
        }
    }

    /// The first read of the lookup `lookup` that took a UTF8String for a VisibleString
    /// (`SeqidLookup::take_utf8`: the version check of an accession), where the run has not
    /// posted NCBI's warning: the record read, which the load of the looked-up Seq-align id
    /// reads with the warning (`ParsedSubject::scope_utf8`). The record is a candidate of the
    /// volume's ISAM, which no OID of the database need name: the warning names its own member
    /// (`SeqDb::record_utf8_string_path`), not that of a sequence of its OID or ordinal id.
    fn lookup_utf8(
        &self,
        lookup: &crate::seqdb::lookup::SeqidLookup<'_>,
    ) -> Option<crate::seqdb::VolumeRecord> {
        let note = lookup.take_utf8()?;
        (!self.db.utf8_posted()).then(|| self.scoped_utf8(note.at.record()))
    }

    /// The taxonomy database of the search path (`taxdb`), asked at the first call: the database's
    /// files (`SeqDb::taxdb`), read without the texts of opening (`TaxDbFiles::database`), which
    /// are the run's (`TaxdbRun`).
    fn taxdb(&self) -> Option<&'a crate::seqdb::taxdb::TaxDb> {
        let db = self.db;
        *self.taxdb.get_or_init(|| {
            let taxdb = db.taxdb().filter(|_| db.taxdb_found())?;
            taxdb.database().ok()
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1146-1169
    // The Bioseq gets one source for each positive taxid, in the order of the definition lines
    // that `x_GetTaxDefline` gives (the one that holds the Seq-align id first), and
    // `CDeflineGenerator::x_SetFlags` takes the first (create_defline.cpp:1004-1011). An empty
    // scientific name is no name (`m_Taxname` empty). Without `taxdb.bti` on the search path
    // `GetTaxNames` finds nothing; a database that does not open names nothing either (its
    // texts are `LookupTexts`'). A lookup whose scientific name NCBI reads past its mapping of
    // `taxdb.btd` (`Err`: an empty `taxdb.btd`, where NCBI faults, or a record without its third
    // tab inside the mapping, where NCBI's result depends on its memory map) is refused where the
    // title is shown.
    /// The name that the taxonomy database gives the taxid `taxid` of a Bioseq's first source
    /// (`DeflineSet::first_source_taxid`: of a stored title its definition line's, of a sequence
    /// with parsed Seq-ids `ParsedSubject::first_source_taxid`; none: `Unnamed`), its titles made
    /// from (`report::defline::BioseqFacts::taxname`). The lookups are kept as NCBI's volume keeps
    /// them (`source_names`); their texts are `TaxdbRun`'s and `LookupTexts`'.
    fn source_taxname(&self, taxid: Option<i32>) -> crate::report::defline::SourceTaxname {
        use crate::report::defline::SourceTaxname;
        let Some(taxid) = taxid else {
            return SourceTaxname::Unnamed;
        };
        match self.source_names(taxid) {
            Ok(Some(names)) => SourceTaxname::of_names(&names),
            Ok(None) => SourceTaxname::Unnamed,
            Err(refused) => refused,
        }
    }

    /// The names that the taxonomy database gives the taxid `taxid` of a source of a Bioseq of
    /// the database (`CSeqDBVol::x_GetTaxonomy`'s Org-ref: the title's first source,
    /// [`HeaderReader::source_taxname`], and each source of the database loader's Bioseq of a
    /// query location, `blast_formatter::loader_bioseq`); `None` where the reader has no taxonomy
    /// database. Err: a lookup that NCBI faults on or whose result depends on its memory map, as
    /// the title's refusal.
    pub(crate) fn source_names(
        &self,
        taxid: i32,
    ) -> std::result::Result<
        Option<std::sync::Arc<crate::seqdb::taxdb::SourceNames>>,
        crate::report::defline::SourceTaxname,
    > {
        use crate::report::defline::SourceTaxname;
        let Some(taxdb) = self.taxdb() else {
            return Ok(None);
        };
        use crate::seqdb::taxdb::TaxLookup;
        let lookup = |messages: &mut Vec<String>| {
            match taxdb.lookup(taxid, messages) {
            Ok(TaxLookup::Named(names)) => Ok(Some(names)),
            Ok(TaxLookup::NotInIndex | TaxLookup::Unnamed) => Ok(None),
            Ok(TaxLookup::PastMapping(_)) => Err(SourceTaxname::Refused(
                "a title that NCBI BLAST+ makes from its taxid with the taxonomy database (an empty one, or the end of a protein title ending in ']'), whose lookup of that taxid reads the record past NCBI BLAST+'s mapping of taxdb.btd (NCBI BLAST+ 2.17.0 reads memory past its mapping there: its bytes, or whether it faults, depend on its memory map)",
            )),
            // NCBI crashes at the sequence's load (`SourceTaxname::NullMapped`).
            Err(SeqDbError::TaxdbNullMap { path, message }) => Err(SourceTaxname::NullMapped(
                crate::report::defline::NullMappedLookup {
                    path: path.into(),
                    message: message.into(),
                },
            )),
            Err(_) => Err(SourceTaxname::Refused(
                crate::report::defline::NULL_MAPPED_SOURCE,
            )),
        }
        };
        self.source_names
            .names(taxid, &mut Vec::new(), lookup)
            .map(Some)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:497-498
    // The Bioseq of a sequence without parsed Seq-ids has its definition line's title and a
    // source for its taxid as one with them has (`CSeqDBVol::x_GetTaxonomy`), so NCBI makes an
    // empty title from the source too: `Homo sapiens` for a nucleotide and `unnamed protein
    // product [Homo sapiens]` for a protein with taxid 9606 (outfmt 0's description and heading,
    // outfmt 18, the first word of the tabular subject ids), where the taxonomy database names
    // the taxid (review 1 of line DBID N1b L1, `blastdb-ids-20261021/R/titlesrc/review1/r2.tsv`;
    // probe of line RG T5, `remaining-gaps-20261112/T/t5`).
    // A protein title ending in `]` loses its end to `x_AdjustProteinTitleSuffix` where the
    // Bioseq has a source, named or not (`report::defline::adjust_protein_title_suffix`): the
    // first word that replaces `gnl|BL_ORD_ID|n` in the tabular ids is the adjusted title's
    // (`alpha` of `alpha, partial [Bacillus sp.]` with taxid 100002; `chi` of `chi, partial [ ]`
    // also without a name: probe of line RG T5c, `T/t5c/out/ncbi/psall.blastp.f6.*`). The other
    // reports show the stored title, or the description's without the adjustment. So the source
    // of such a title is asked only where the first word can depend on it: most titles ending in
    // `]` (`hypothetical protein [Bacillus sp.]`) keep their first word whatever the source
    // (`report::defline::protein_title_word_needs_source`) and ask nothing, as for any other title.
    // NCBI looks the taxid up where it loads the Bioseq, whatever the title: that lookup, and its
    // refusal of a record of an empty `taxdb.btd` (NCBI faults), are the prefetch's and the XML2
    // reports' (`TaxdbRun::load`).
    /// The source of the sequence `ordinal` without parsed Seq-ids, whose stored title is `title`
    /// and whose definition line's taxid is `taxid` (`StoredTitle::taxid`, read with the title;
    /// one definition line, so its positive taxid is the first source's,
    /// `DeflineSet::first_source_taxid` without a target: NCBI reads the sequence by its ordinal
    /// id), where a title that NCBI makes depends on it: the name from which it makes an empty
    /// title (`report::defline::bioseq_title_from_source`, where a taxonomy database opens), and
    /// for a protein title ending in `]` whose first word its rewritten end can change
    /// (`report::defline::protein_title_word_needs_source`) whether there is a source
    /// (`SourceTaxname::Nameless` without a name) and its name (`source_taxname`). Other titles
    /// ask nothing (`Unnamed`).
    pub(crate) fn stored_source(
        &self,
        title: &[u8],
        taxid: i32,
        ordinal: u32,
    ) -> crate::report::defline::SourceTaxname {
        use crate::report::defline::SourceTaxname;
        let taxid = (taxid > 0).then_some(taxid);
        if let Some(taxid) = taxid.filter(|_| {
            self.db.seqtype() == SeqType::Protein
                && crate::report::defline::protein_title_word_needs_source(title)
        }) {
            return match self.source_taxname(Some(taxid)) {
                SourceTaxname::Unnamed => SourceTaxname::Nameless,
                source => source,
            };
        }
        if !crate::report::defline::bioseq_title_from_source(title, Default::default)
            || self.taxdb().is_none()
        {
            return SourceTaxname::Unnamed;
        }
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1976-1981
        // `CSeq_id::GetSeqIdString()` (Seq_id.cpp:2145-2154, `seqid::label::content`) of the
        // Seq-align's `gnl|BL_ORD_ID|n`, the OID (with a taxid list, of the ordinal id):
        // `seqdb::Oid::content_label`.
        self.source_taxname(taxid)
            .of_stored(|| self.db.oid(ordinal).content_label().into_bytes())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:903-916
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:389-406
    // The data loader resolves a Seq-align id that no place before it answers by NCBI's lookup in
    // the search's own database, list included (`SeqidToOid`, the first OID found), and loads that
    // sequence's blob (step 4 of `report::db_subject::ScopeWalk::load`). Which place answers a load
    // is the walk's; the lookup's answer is the subject's own, made once here. Another sequence
    // that holds the same definition lines and letters is shown as the subject itself (the same
    // record in two volumes or two databases of an alias), one that differs only in their taxids
    // as the subject but by the reports that write taxids (`FoundInstead::OtherTaxids`, `copy_of`)
    // and, where a title can be made from them, those of a generated title (`CopyApart::Title`).
    /// What NCBI's lookup of the Seq-align id of the sequence `ordinal`, `subject`, gives
    /// ([`crate::report::db_subject::ScopeResolution`], the one producer): its answer where that
    /// is not the sequence (`found`), the sequence it gives first where that is another one
    /// (`gives`), the header with a UTF8String where a VisibleString is expected that it reads
    /// (`utf8`: its version check of an accession, `lookup_utf8`, or the sequence it gives first,
    /// `scope_read`), and in an API call after the first, whose calls before LOSAT has no record
    /// of (`unrecorded`), the other sequences that NCBI's places may give for it
    /// (`unrecorded_holders`). A lookup that fails is kept for the formats that read the Bioseq;
    /// the others never look the id up. A subject whose Bioseq NCBI's formatters do not find
    /// (`unfetchable`) is looked up too, for psiblast's PSSM read (its reports refuse it whatever
    /// the lookup gives). A giim id of a version 5 database is looked up only for a lookup that
    /// fails: NCBI's handles never take another sequence for it, but its prefetch looks it up as a
    /// string id in every LMDB file of the list, which stops at a file without the accession table
    /// (review 1 of line DBID mixdb, H1); of a version 4 database never.
    fn resolution(
        &self,
        subject: &crate::report::db_subject::ParsedSubject,
        ordinal: u32,
    ) -> crate::report::db_subject::ScopeResolution {
        use crate::report::db_subject::{FoundInstead, GivenBuild, ScopeResolution};
        use crate::seqid::relation::LoadedFind;
        let giim = matches!(subject.alignment_id(), crate::seqid::ParsedSeqId::Giim(_));
        let mut resolution = ScopeResolution::default();
        if giim && !self.db.is_version5() {
            return resolution;
        }
        let failed = |resolution: ScopeResolution, error: SeqDbError| ScopeResolution {
            found: Some(FoundInstead::Failed(
                crate::report::db_subject::LookupFailure::of_error(&error),
            )),
            unrecorded: self.unrecorded_holders(subject, ordinal, None),
            ..resolution
        };
        let lookup = match self.lookup.get() {
            Some(lookup) => lookup,
            None => match self.db.seqid_lookup() {
                Ok(lookup) => {
                    let _ = self.lookup.set(lookup);
                    self.lookup.get().expect("set above")
                }
                Err(error) => return failed(resolution, error),
            },
        };
        let id = subject.alignment_id();
        // NCBI's lookup (`SeqidToOid`), whose version check reads its candidates' headers, also
        // where it fails after them (`lookup_utf8`): the load of the id reads them first.
        let found = lookup.seqid_to_oid(id);
        resolution.utf8 = self.lookup_utf8(lookup);
        let versions = lookup.take_versions(self.db.oid(ordinal).get());
        if !versions.is_empty() {
            // The lookup reads their titles, which may post though no Seq-align names them.
            let mut read = versions.iter().map(|&oid| self.db.ordinal_of(oid));
            if read.any(|other| {
                bioseq_lines(self.db, other).is_ok_and(|set| {
                    let mut lines = set.deflines.iter();
                    lines.any(|line| line.replaced_title_bytes > 0)
                })
            }) {
                self.db.note_replaced_title();
            }
            self.db.note_version_reads(ordinal, versions);
        }
        // An id `lcl|Query_N`: a batch's scope may find its query `N`, also of a run whose queries
        // have generated ids alone ([`ParsedOf::named`]), so that the batch loads nothing for it.
        if crate::seqid::relation::generated_number(id).is_some() {
            self.db.note_other_given();
        }
        let first = match found {
            Ok(_) if giim => return resolution,
            Ok(first) => first,
            // A lookup that throws on the id (`SeqidLookup::throws_on_id`) loads nothing where the
            // formatters load the subject one by one, as one that fails on a file: the holders
            // that NCBI's scope may give for it without the lookup are listed alike.
            Err(error) => {
                return match lookup.throws_on_id(id) {
                    Some(exception) => ScopeResolution {
                        found: Some(FoundInstead::ThrowsOnId(exception)),
                        unrecorded: self.unrecorded_holders(subject, ordinal, None),
                        ..resolution
                    },
                    None => failed(resolution, error),
                }
            }
        };
        let own = self.db.oid(ordinal).get();
        let other = first
            .filter(|&first| first != own)
            .map(|first| self.db.ordinal_of(first));
        // The data loader reads the header of the sequence that this lookup gives first.
        if let Some(other) = other.filter(|_| resolution.utf8.is_none()) {
            resolution.utf8 = self.scope_read(other);
        }
        if other.is_some() {
            self.db.note_other_given();
        }
        resolution.gives = other.map(|other| self.db.sequence(other));
        resolution.found = match other {
            None => first.is_none().then_some(FoundInstead::Nothing),
            Some(other) => {
                let sequence = self.db.sequence(other);
                match self.copy_of(subject, ordinal, other) {
                    RecordCopy::Same => None,
                    RecordCopy::OtherTaxids => Some(FoundInstead::OtherTaxids(sequence)),
                    RecordCopy::Apart(cause) => Some(FoundInstead::CopyApart(sequence, cause)),
                    RecordCopy::Differs => {
                        // Its blob registers its lines where `x_GetOid` keeps it: a header with
                        // parsed Seq-ids or an ordinal one alike (`bioseq_lines`).
                        if let Ok(set) = bioseq_lines(self.db, other) {
                            // The load posts for its title, as for the subject's own.
                            let mut lines = set.deflines.iter();
                            if lines.any(|line| line.replaced_title_bytes > 0) {
                                self.db.note_replaced_title();
                            }
                            resolution.gives_keys = loader_keeps(&set, &subject.loader_id())
                                .then(|| subject.shown_keys(&set, sequence));
                            // Where `x_GetOid` keeps it and no line holds the id, `GetBioseq`
                            // throws (`scope_bioseq`): NCBI's prefetch stops there, and with the
                            // prefetch off its formats catch the throw with that sequence's
                            // length (`given_length`); where the line it builds the Bioseq of
                            // holds the id, it is a holder; else the scope gets no Bioseq for
                            // the id (`GivenBuild::Null`, an empty handle whose length NCBI
                            // reads of that sequence, `given_length`: line DBID item pdbblank),
                            // or one that the rest of the run's handles decide
                            // (`GivenBuild::Unsure`, refused). A header that does not read stays
                            // `Unread`.
                            let length = || self.given_length(other);
                            resolution.gives_build = match other_bioseq(&set, other, subject) {
                                Some(read) if read.throws => match length() {
                                    Ok(length) => GivenBuild::Throws(length),
                                    Err(error) => return failed(resolution, error),
                                },
                                Some(read) => match read.bioseq {
                                    LoadedFind::Found => GivenBuild::Bioseq,
                                    LoadedFind::NotFound => match length() {
                                        Ok(length) => GivenBuild::Null(length),
                                        Err(error) => return failed(resolution, error),
                                    },
                                    LoadedFind::Unsure => GivenBuild::Unsure,
                                },
                                None => match length() {
                                    Ok(length) => GivenBuild::Null(length),
                                    Err(error) => return failed(resolution, error),
                                },
                            };
                        }
                        Some(FoundInstead::Sequence(sequence))
                    }
                }
            }
        };
        if self.unrecorded {
            resolution.unrecorded =
                self.unrecorded_holders(subject, ordinal, Some((lookup, first)));
        }
        resolution
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
    /// The length of the sequence `ordinal` that the lookup of a Seq-align id gives
    /// (`GetSequenceLength`: `GetSeqLength` of the OID that `SeqidToOid` gives), in the database's
    /// letters: residues of a protein, bases of a nucleotide (read from the index, and for a
    /// nucleotide the last byte of its packed bases; `GivenBuild::Throws`, `GivenBuild::Null`).
    fn given_length(&self, ordinal: u32) -> std::result::Result<usize, SeqDbError> {
        match self.db.seqtype() {
            SeqType::Protein => self
                .db
                .protein_length(ordinal)
                .map(|residues| residues as usize),
            SeqType::Nucleotide => self.db.nucleotide_length(ordinal),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-396
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:864-880
    // NCBI's scope finds a Bioseq it holds for the Seq-align id before the data loader looks it
    // up, by the id's handle, an id that it takes for it, or a weak match, among the ids of the
    // definition line that each Bioseq was loaded by (`Lines::Loaded`), and the loader gives a
    // sequence it loaded for every Seq-id of every line of it (`RegisterIds`), by the handle
    // (reviews 1 to 3 of line DBID pfoff-4, H1 and H2, H1 and M1, M1). In an API call after the
    // first, LOSAT has no record of what the calls before loaded, so it lists the sequences that
    // either place may give from the database.
    /// For `resolution` in an API call after the first ([`HeaderReader::new`]'s `unrecorded`):
    /// the other sequences of the database that NCBI may give for the Seq-align id of the sequence
    /// `ordinal`, `subject`, without the lookup, where the calls before loaded them
    /// ([`crate::report::db_subject::ScopeHolders`]). `lookup`: the lookup that does not fail,
    /// with the OID that it gives first (`None`: the lookup fails on a file, and the holders are
    /// found in the LMDB files that have the accession table, `SeqidLookup::in_indexed_files`: a
    /// file without it holds no text id, and NCBI's lookup fails there, as the stop of a prefetch
    /// finds them, [`stop_lookup_unsure`]). The searches are a lookup's (every OID of the lookup and
    /// the keys in another letter case, [`HeaderReader::case_holders`], with the scope keys): the
    /// scope's, those whose definition line of their own Seq-align id (`Lines::Loaded`) holds a
    /// scope key of it, with those of its weak matches ([`HeaderReader::weak_matches`]) by that
    /// line; the data loader's, those whose lines (any, `Lines::Every`) hold an id of the Seq-align
    /// id's handle (`seqid::mask_handle::mask_handle_key`; every one where the id has no handle
    /// that a function can know). Each list keeps the sequences whose own Seq-align id's lookup
    /// does not fail (a load of one by that id would throw and load nothing), but the subject and
    /// the sequence that its lookup gives first (a load of either is the subject's own).
    /// `Holders::Unknown` where a list fails on a file, and for the scope's where the weak matches
    /// cannot be listed.
    fn unrecorded_holders(
        &self,
        subject: &crate::report::db_subject::ParsedSubject,
        ordinal: u32,
        lookup: Option<(&crate::seqdb::lookup::SeqidLookup<'a>, Option<u32>)>,
    ) -> crate::report::db_subject::ScopeHolders {
        use crate::report::db_subject::{Holders, ScopeHolders};
        if !self.unrecorded {
            return ScopeHolders::default();
        }
        let unknown = |error: &str| {
            let why = format!("the other sequences that hold it, which a call of the run before this one may have loaded ({error})");
            ScopeHolders {
                loader: Holders::Unknown(why.clone()),
                scope: Holders::Unknown(why),
            }
        };
        let (searched, first) = match lookup {
            Some((lookup, first)) => (lookup, first),
            None => {
                let indexed = self.indexed_lookup.get_or_init(|| {
                    self.db
                        .seqid_lookup()
                        .map(crate::seqdb::lookup::SeqidLookup::in_indexed_files)
                        .map_err(|error| error_words(&error))
                });
                match indexed {
                    Ok(indexed) => (indexed, None),
                    Err(error) => return unknown(error),
                }
            }
        };
        let id = subject.alignment_id();
        // LOSAT's own scans, not reads of NCBI's lookup: their version checks note nothing. A
        // Seq-align id whose lookup throws on the id: the sequences under the keys that
        // makeblastdb writes for it (`SeqidLookup::thrown_id_oids`), which `list` below keeps to
        // those whose lines hold it.
        let oids = if searched.throws_on_id(id).is_some() {
            searched.thrown_id_oids(id)
        } else {
            searched.seqid_to_oids(id, true)
        };
        let listed = oids.and_then(|oids| {
            let weak = self.weak_matches(searched, subject, &oids)?;
            Ok((self.case_holders(searched, subject)?, oids, weak))
        });
        let _ = (searched.take_utf8(), searched.take_versions(0));
        let (in_case, oids, weak) = match listed {
            Ok(listed) => listed,
            Err(error) => return unknown(&error_words(&error)),
        };
        let own = self.db.oid(ordinal).get();
        let lookup = self.lookup.get();
        let list = |found: &mut dyn Iterator<Item = u32>| {
            let mut holders: Vec<u32> = found
                .filter(|&oid| oid != own && Some(oid) != first)
                .map(|oid| self.db.ordinal_of(oid))
                .filter(|&other| {
                    let Ok(crate::seqdb::SequenceHeader::Parsed(set)) = self.db.read_header(other)
                    else {
                        return true;
                    };
                    set.alignment_id().is_none_or(|id| {
                        lookup.is_some_and(|lookup| lookup.seqid_to_oid(id).is_ok())
                    })
                })
                .collect();
            if let Some(lookup) = lookup {
                let _ = (lookup.take_utf8(), lookup.take_versions(0));
            }
            holders.sort_unstable();
            holders.dedup();
            holders
                .into_iter()
                .map(|other| self.db.sequence(other))
                .collect::<Vec<_>>()
        };
        let handle = crate::seqid::mask_handle::mask_handle_key(id)
            .ok()
            .flatten();
        // The loader knows every line of a sequence it loaded, the scope the line of its load
        // (`Lines`; review 3 of line DBID pfoff-4, M1).
        let loader = list(&mut in_case.holders(&oids, Lines::Every).filter(|&oid| {
            handle.as_deref().is_none_or(|handle| {
                holds_handle(self.db, self.db.ordinal_of(oid), handle, Lines::Every)
            })
        }));
        let scope = match weak {
            WeakMatches::Unlisted => Holders::Unknown(
                "the sequences that it matches weakly by its name, which a version 5 database cannot list"
                    .to_owned(),
            ),
            weak => Holders::Listed(list(
                &mut in_case
                    .holders(&oids, Lines::Loaded)
                    .chain(weak.holders(self, Lines::Loaded)),
            )),
        };
        ScopeHolders {
            loader: Holders::Listed(loader),
            scope,
        }
    }

    /// The other sequences, besides the one that its lookup gives (`given`), whose headers NCBI's
    /// load of the subject `ordinal` may read: those whose version the lookup compared
    /// (`SeqDb::version_reads`), and where the lookup gives another sequence, every other holder of
    /// the id, whose load before may answer this one (`m_Ids`); and whether there is such a holder
    /// (also where LOSAT cannot list them), so that the sequence whose blob the load keeps is not
    /// known. Without another sequence given it costs the look at the noted versions, else the key
    /// lookups of [`HeaderReader::id_holders`].
    fn more_loaded(
        &self,
        subject: &crate::report::db_subject::ParsedSubject,
        ordinal: u32,
        given: Option<u32>,
    ) -> (Vec<u32>, bool) {
        let another = |&other: &u32| other != ordinal && Some(other) != given;
        let mut more = self.db.version_reads(ordinal);
        more.retain(another);
        if given.is_none() {
            return (more, false);
        }
        let Some(oids) = self.id_holders(subject) else {
            return (more, true);
        };
        let versions = more.len();
        let holders = oids.into_iter().map(|oid| self.db.ordinal_of(oid));
        more.extend(holders.filter(another));
        let held = more.len() > versions;
        (more, held)
    }

    /// The OIDs of every sequence of the database that NCBI's scope or its data loader may give
    /// for the Seq-align id of `subject` in a run: every OID of its lookup (of the keys that
    /// makeblastdb writes for it where its lookup throws on the id), with the holders in another
    /// letter case ([`HeaderReader::case_holders`]) and those of its weak matches
    /// ([`HeaderReader::weak_matches`]) by any of their lines: the searches of
    /// [`HeaderReader::unrecorded_holders`] before it keeps only the sequences that a load gives,
    /// so this one list holds the sequences of both of its lists (the scope's and the data
    /// loader's). `None` where a search fails on a file or the weak matches cannot be listed.
    fn id_holders(&self, subject: &crate::report::db_subject::ParsedSubject) -> Option<Vec<u32>> {
        let lookup = match self.lookup.get() {
            Some(lookup) => lookup,
            None => {
                let _ = self.lookup.set(self.db.seqid_lookup().ok()?);
                self.lookup.get()?
            }
        };
        let id = subject.alignment_id();
        // LOSAT's own scans, not reads of NCBI's lookup: their version checks note nothing.
        let oids = if lookup.throws_on_id(id).is_some() {
            lookup.thrown_id_oids(id)
        } else {
            lookup.seqid_to_oids(id, true)
        };
        let listed = oids.and_then(|oids| {
            let weak = self.weak_matches(lookup, subject, &oids)?;
            Ok((self.case_holders(lookup, subject)?, oids, weak))
        });
        let _ = (lookup.take_utf8(), lookup.take_versions(0));
        let (in_case, oids, weak) = listed.ok()?;
        if matches!(weak, WeakMatches::Unlisted) {
            return None;
        }
        Some(
            oids.iter()
                .copied()
                .chain(in_case.holders(&oids, Lines::Every))
                .chain(weak.holders(self, Lines::Every))
                .collect(),
        )
    }

    /// The sequences that `lookup` finds for the Seq-align id of `subject` under its keys in
    /// another letter case, LOSAT's own searches (version 5: the upper-case key of an id without
    /// a text accession, the other keys of a name or a `pir` or `prf` id), with what tells which
    /// of them and of the OIDs of its lookup hold an id that NCBI's scope takes for it
    /// ([`CaseHolders::holders`]): where one of these searches fails, NCBI's exact lookup, which
    /// read the files before, still succeeds, so the holders are unknown (review 1 of line DBID
    /// pircase, L1; review 1 of line DBID v4late, L2).
    fn case_holders<'r>(
        &'r self,
        lookup: &crate::seqdb::lookup::SeqidLookup<'_>,
        subject: &crate::report::db_subject::ParsedSubject,
    ) -> std::result::Result<CaseHolders<'r, 'a>, SeqDbError> {
        let id = subject.alignment_id();
        let folded = lookup.case_folded_oids(id)?;
        let variants = lookup.case_variant_oids(id)?;
        let mut keys = Vec::new();
        crate::report::db_subject::scope_keys(subject, &mut keys);
        // A sequence found under a key in another letter case holds such an id where it holds one
        // of the Seq-align id's own handle, which keeps the alternatives and releases of a name
        // apart (`gb||locusy` and `emb||LOCUSY`, `sp||NAMEY` and `tr||namey`: review 1 of line DBID
        // pircase, H1), as the scope key of a name alone does (line RG-X item X7-1w).
        let handle = (!variants.is_empty())
            .then(|| {
                crate::seqid::mask_handle::mask_handle_key(id)
                    .ok()
                    .flatten()
            })
            .flatten();
        Ok(CaseHolders {
            reader: self,
            folded,
            variants,
            keys,
            handle,
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_lmdb.cpp:128-135
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb_lmdb.cpp:160-163
    // A version 5 database keys a text Seq-id as written, in its letter case, with no key for the
    // name of an id with an accession, and a `pir` or `prf` id by its FASTA text; the scope matches
    // names without case and across the alternatives (`CSeq_id_Mapper::GetMatchingHandles`), so the
    // lookup cannot list the holders of a name (review 1 of line DBID N2c,
    // `blastdb-ids-20261021/R/weak/REVIEW_weak_1.md` H1). A version 4 database's ISAM keys are in
    // lower case without the alternative.
    /// The sequences of the database that hold an id that the Seq-align id of `subject` matches
    /// weakly (`seqid::id_scope::weak_keys`), as `lookup` finds them: among the sequences that its
    /// lookup gives (`oids`: in both versions an accession without a version gives its versions,
    /// in version 4 a name its holders) and that the lookup of its name alone gives. In version 5
    /// a Seq-align id with a name, or a `pir` or `prf` one, with weak keys cannot be listed
    /// (`WeakMatches::Unlisted`). The one search of the weak matches of NCBI's scope that LOSAT
    /// makes in the database (`unrecorded_holders`).
    fn weak_matches(
        &self,
        lookup: &crate::seqdb::lookup::SeqidLookup<'_>,
        subject: &crate::report::db_subject::ParsedSubject,
        oids: &[u32],
    ) -> Result<WeakMatches, SeqDbError> {
        let id = subject.alignment_id();
        let Some(text) = id.textseq() else {
            return Ok(WeakMatches::None);
        };
        let mut keys = Vec::new();
        crate::seqid::id_scope::weak_keys(id, &mut keys);
        if keys.is_empty() {
            return Ok(WeakMatches::None);
        }
        let pir_or_prf = matches!(
            id,
            crate::seqid::model::ParsedSeqId::Pir(_) | crate::seqid::model::ParsedSeqId::Prf(_)
        );
        if self.db.is_version5() && (text.name.is_some() || pir_or_prf) {
            return Ok(WeakMatches::Unlisted);
        }
        let mut found = oids.to_vec();
        let name = match (&text.name, pir_or_prf) {
            (Some(name), _) => Some(name),
            (None, true) => text.accession.as_ref(),
            (None, false) => None,
        };
        if let Some(name) = name {
            let mut name_alone = id.clone();
            *name_alone.textseq_mut().expect("a text Seq-id") = crate::seqid::model::TextseqId {
                name: Some(name.clone()),
                accession: None,
                release: None,
                version: None,
            };
            // LOSAT's own scan, not a read of NCBI's lookup: its version checks note nothing.
            let alone = lookup.seqid_to_oids(&name_alone, true);
            let _ = lookup.take_utf8();
            found.extend(alone?);
        }
        Ok(WeakMatches::Found { keys, oids: found })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:393-406
    // The data loader resolves a Seq-align id to the first OID of `SeqidToOid` (seqdb.cpp:903-916,
    // `oids[0]`) and reads that sequence's header whatever it then keeps; it reads no other holder
    // of the id. So the header of another sequence that the lookup gives first is read wherever
    // the scope resolves the id: the prefetch and every format that reads the Bioseq, not the
    // archive (outfmt 11) nor the Seq-annots without the prefetch, psiblast's PSSM also (probe of
    // line RG item T5d fix 3, `T/t5d/fix3`: 580 NCBI runs; the other sequence after the subject
    // is never read).
    /// The read by NCBI's scope of the header of the sequence `other`, which the lookup of a
    /// reported sequence's Seq-align id gives first: `other` where its record holds a UTF8String
    /// where a VisibleString is expected and the run has not posted NCBI's warning. The load of
    /// the id posts it (`load_read_texts`), where NCBI's scope resolves the id: a batch's
    /// prefetch, or a report, or psiblast's PSSM, that reads the subject.
    #[cold]
    #[inline(never)]
    fn scope_read(&self, other: u32) -> Option<crate::seqdb::VolumeRecord> {
        if self.db.utf8_posted() {
            return None;
        }
        let at = self.db.location_of(other)?;
        self.db.utf8_string_path_at(at)?;
        Some(self.scoped_utf8(at.record()))
    }

    /// `other`, a record whose header the load of a reported sequence's Seq-align id reads with
    /// NCBI's warning, noted for the run (`SeqDb::note_scope_utf8`: its loads then look for it).
    #[cold]
    #[inline(never)]
    fn scoped_utf8(&self, other: crate::seqdb::VolumeRecord) -> crate::seqdb::VolumeRecord {
        self.db.note_scope_utf8();
        other
    }

    /// Whether a Seq-id of the lines `lines` of the sequence `ordinal` has one of the keys `keys`
    /// that `key_of` gives (`defline_set::scope_keys`: NCBI's scope can show it for a Seq-align id
    /// of those keys; `id_scope::kind_keys`: for a Seq-align id whose `weak_keys` they are).
    fn holds_key(
        &self,
        ordinal: u32,
        keys: &[u64],
        key_of: fn(&crate::seqid::model::ParsedSeqId, &mut Vec<u64>),
        lines: Lines,
    ) -> bool {
        let Ok(crate::seqdb::SequenceHeader::Parsed(set)) = self.db.read_header(ordinal) else {
            return false;
        };
        let mut held = Vec::new();
        let holds = lines.ids(&set).any(|id| {
            held.clear();
            key_of(id, &mut held);
            held.iter().any(|key| keys.contains(key))
        });
        holds
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1130-1139
    // NCBI's formatters show for the subject the sequence that its lookup or its scope gives
    // (`found_instead`): with the same definition lines and letters, they write the subject's
    // names, and the taxids of that sequence, which its volume looks up in the taxonomy database
    // when it fetches the sequence (`CSeqDBVol::x_GetTaxonomy`, the sources of its Bioseq). Of the
    // same record in two databases with other taxids, NCBI 2.17.0 writes the first database's
    // taxids in both rows (outfmt 6 `staxids`, `sscinames`, 15, 16) and the same bytes as for one
    // taxid in outfmt 0, 5, 6, 7 and 10, but the outfmt 0 title of an empty one made from the
    // source with the taxonomy database (probe of line DBID N1b, `blastdb-ids-20261021/R/copytaxid/p1`).
    /// How the sequence `b` differs from the sequence `a`, `subject`, as NCBI's formatters show
    /// one for the other: the same where both hold the same definition lines, as the reports
    /// read them, and letters; also where only the taxids of the definition lines differ
    /// (`RecordCopy::OtherTaxids`, which the reports of taxids and their names alone show apart).
    /// Shown apart (`RecordCopy::Apart`): by every report that reads the Bioseq where the
    /// taxonomy database's texts depend on which copy NCBI fetches, whose volume looks its taxids
    /// up (`LookupTexts::differ`; for the same taxids in another volume, the offset error,
    /// `LookupTexts::per_volume`), and by the reports that show a generated title where it can
    /// depend on the Bioseq's source (`ParsedSubject::title_reads_source`) and the sources
    /// differ.
    fn copy_of(
        &self,
        subject: &crate::report::db_subject::ParsedSubject,
        a: u32,
        b: u32,
    ) -> RecordCopy {
        let (
            Ok(crate::seqdb::SequenceHeader::Parsed(set_a)),
            Ok(crate::seqdb::SequenceHeader::Parsed(set_b)),
        ) = (self.db.read_header(a), self.db.read_header(b))
        else {
            return RecordCopy::Differs;
        };
        let without_taxids = |set: &crate::seqid::DeflineSet| -> Vec<crate::seqid::BlastDefline> {
            set.deflines
                .iter()
                .map(|defline| crate::seqid::BlastDefline {
                    taxid: None,
                    ..defline.clone()
                })
                .collect()
        };
        // A UTF8String where a VisibleString is expected reads as that string (`DeflineSet::utf8`):
        // a record that differs in that alone is the same to every report (probe of line RG item
        // T5d fix 3: NCBI writes the same bytes, with its warning).
        let copy = if set_a.deflines == set_b.deflines {
            RecordCopy::Same
        } else if without_taxids(&set_a) == without_taxids(&set_b) {
            RecordCopy::OtherTaxids
        } else {
            return RecordCopy::Differs;
        };
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:286-298
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1380-1386
        // No NCBI counterpart: LOSAT's copy-equivalence check (`copy_of`). `GetBioseq` returns a
        // null Bioseq when the signed 32-bit `GetSeqLengthProt` length is less than 1, so treat
        // such proteins as distinct without loading their sequence bytes into memory.
        let protein = self.db.seqtype() == SeqType::Protein;
        if protein {
            let (Ok(len_a), Ok(len_b)) =
                (self.db.protein_length_i32(a), self.db.protein_length_i32(b))
            else {
                return RecordCopy::Differs;
            };
            if len_a < 1 || len_b < 1 {
                return RecordCopy::Differs;
            }
        }
        let same_letters = if protein {
            let (Ok(block_a), Ok(block_b)) = (
                self.db.x_read_sequence_pooled(a),
                self.db.x_read_sequence_pooled(b),
            ) else {
                return RecordCopy::Differs;
            };
            block_a.protein(0) == block_b.protein(0)
        } else {
            // The letters of the formatters' fetch (the data loader's `GetAmbigSeq`).
            matches!(
                (
                    self.db.loader_iupac(a),
                    self.db.loader_iupac(b),
                ),
                (Ok(letters_a), Ok(letters_b)) if letters_a == letters_b
            )
        };
        if !same_letters {
            return RecordCopy::Differs;
        }
        use crate::report::db_subject::CopyApart;
        let texts = || *self.lookup_texts.get_or_init(|| LookupTexts::of(self.db));
        let taxids = subject.volume_taxids();
        match copy {
            RecordCopy::Same => {
                let other_volume = !matches!(
                    (self.db.volume_index(a), self.db.volume_index(b)),
                    (Ok(volume_a), Ok(volume_b)) if volume_a == volume_b
                );
                // The same taxids look the same up first: of the texts only the offset error
                // comes per volume.
                if other_volume && texts().per_volume(&taxids) {
                    return RecordCopy::Apart(CopyApart::TaxonomyTexts);
                }
                RecordCopy::Same
            }
            _ => {
                let Ok(copy) = crate::report::db_subject::ParsedSubject::new(set_b) else {
                    return RecordCopy::Differs;
                };
                // A copy whose title holds a byte read as '#' is taken to differ: what the reports
                // read of it posts (`check_reported_title`).
                if copy.replaced_title_bytes() {
                    return RecordCopy::Differs;
                }
                let other = copy.volume_taxids();
                // The texts first: every report that reads the Bioseq shows them, a generated
                // title only some (`ParsedSubject::generated_title_fetched`).
                if texts().differ(&taxids, &other) {
                    return RecordCopy::Apart(CopyApart::TaxonomyTexts);
                }
                // The titles made from the sources are the same where the names are.
                let named = self.source_taxname(subject.first_source_taxid())
                    != self.source_taxname(copy.first_source_taxid());
                if other != taxids && subject.title_reads_source(protein, named) {
                    return RecordCopy::Apart(CopyApart::Title);
                }
                RecordCopy::OtherTaxids
            }
        }
    }
}

/// `stored_title` of a program that also reads databases with parsed Seq-ids: the header of the
/// sequence `ordinal`, read as `stored_title` reads it, or with every Seq-id where the record has
/// parsed ones (`SeqDb::read_header`), with what NCBI's lookup of its Seq-align id finds
/// (`HeaderReader`). A parsed subject that LOSAT does not write as NCBI (`ParsedSubject::new`)
/// is LOSAT's refusal.
pub(crate) fn read_header(
    headers: &HeaderReader<'_>,
    ordinal: u32,
    query: usize,
    program: &str,
) -> Result<ReportedHeader> {
    reported_header(
        headers,
        headers.db.read_header(ordinal),
        ordinal,
        (query, None),
        false,
        program,
    )
}

/// [`read_header`] of a sequence of a search that has no formatter and so no data loader: no
/// lookup of its Seq-id is made in the database's id indexes, which NCBI's search of the repeats
/// of `-filtering_db` opens none of (line WQA D41).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/repeats_filter_cxx.cpp:374-399
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:206-213
pub(crate) fn read_header_without_lookup(
    headers: &HeaderReader<'_>,
    ordinal: u32,
    query: usize,
    program: &str,
) -> Result<ReportedHeader> {
    reported_header(
        headers,
        headers.db.read_header(ordinal),
        ordinal,
        (query, None),
        true,
        program,
    )
}

/// The definition lines of the database sequence `holder` of `db` as NCBI's data loader builds
/// its Bioseq of them ([`bioseq_lines`]: the parsed Seq-ids of its header, or an ordinal header's
/// `gnl|BL_ORD_ID|` line, line RG-KB item 12i-b): the reader of a call's walk for a holder that
/// no report of the call names (`report::db_subject::HolderLines`; the pairwise description line
/// looks its title up again by their display id). `None` for a header that LOSAT cannot read
/// (the walk then does not know the title).
pub(crate) fn holder_lines(
    db: &SeqDb,
    holder: crate::seqdb::DbSequence,
) -> Option<std::sync::Arc<crate::seqid::DeflineSet>> {
    bioseq_lines(db, holder.ordinal())
        .ok()
        .map(std::sync::Arc::new)
}

/// [`read_header`] of a sequence that NCBI's data loader loads by the Seq-id `id`, which can be
/// another definition line's than the Seq-align id of NCBI's search programs
/// (`ParsedSubject::of_seq_align_id`: blast_formatter's loads by the ids of an archive). With
/// `mapped`, the loader's map of ids holds `id` for the sequence (`x_GetOid` returns it before the
/// database's lookup): the lookup is not made, and gives nothing else.
pub(crate) fn read_header_of_id(
    headers: &HeaderReader<'_>,
    ordinal: u32,
    id: &crate::seqid::ParsedSeqId,
    mapped: bool,
    program: &str,
) -> Result<ReportedHeader> {
    reported_header(
        headers,
        headers.db.read_header(ordinal),
        ordinal,
        (0, Some(id)),
        mapped,
        program,
    )
}

/// The `read_header` of the header `header` of the sequence `ordinal` of the database of
/// `headers`, for the query `query` and the Seq-id of the load (`None`: the Seq-align id); `mapped`:
/// no lookup of the Seq-id is made, as the loader's map of ids gave the sequence
/// ([`read_header_of_id`]) or the search has no data loader ([`read_header_without_lookup`]).
fn reported_header(
    headers: &HeaderReader<'_>,
    header: std::result::Result<crate::seqdb::SequenceHeader, SeqDbError>,
    ordinal: u32,
    (query, id): (usize, Option<&crate::seqid::ParsedSeqId>),
    mapped: bool,
    program: &str,
) -> Result<ReportedHeader> {
    let db = headers.db;
    match &header {
        Ok(crate::seqdb::SequenceHeader::Parsed(set)) if set.utf8 => {
            headers.note_utf8(ordinal, query)
        }
        Ok(crate::seqdb::SequenceHeader::Ordinal(deflines))
            if deflines.first().is_some_and(|defline| defline.utf8) =>
        {
            headers.note_utf8(ordinal, query)
        }
        _ => {}
    }
    match header {
        Ok(crate::seqdb::SequenceHeader::Parsed(set)) => {
            crate::report::db_subject::ParsedSubject::of_seq_align_id(set, id)
                .map_err(|reason| parsed_refusal(db.oid(ordinal), &reason, program))
                .map(|subject| {
                    let resolution = if mapped {
                        crate::report::db_subject::ScopeResolution::default()
                    } else {
                        headers.resolution(&subject, ordinal)
                    };
                    ReportedHeader::Parsed(std::sync::Arc::new(
                        database_record(db, subject, ordinal, |taxid| {
                            headers.source_taxname(Some(taxid))
                        })
                        .resolved(resolution),
                    ))
                })
        }
        Ok(crate::seqdb::SequenceHeader::Ordinal(deflines)) => {
            let mut stored = stored_title(Ok(deflines), || db.oid(ordinal), query, program)?;
            if stored.replaced_bytes {
                db.note_replaced_title();
            }
            stored.source = headers.stored_source(&stored.title, stored.taxid, ordinal);
            Ok(ReportedHeader::Stored(stored))
        }
        Err(error) => {
            // NCBI's read posted the warning of a UTF8String before it failed (where the record
            // holds one before the failure), after the reads before it; the scope reads nothing
            // after a Seq-align fails.
            if headers.db.utf8_string_path(ordinal).is_some() {
                headers.note_utf8(ordinal, query);
            }
            Err(header_read_error(
                error,
                query,
                program,
                (
                    headers
                        .first_utf8_before(Utf8Phase::Reported, query)
                        .as_ref(),
                    Some(ordinal),
                ),
            ))
        }
    }
}

/// The record `subject` of the sequence `ordinal` of `db` as every report reads a database
/// sequence with parsed Seq-ids (`reported_header`, before the lookup of its Seq-align id, and
/// `ShownHolders::holder_record`): the name of its Bioseq's source (`names` of its taxid), the
/// database's GIs and positive list, and its sequence.
fn database_record(
    db: &SeqDb,
    subject: crate::report::db_subject::ParsedSubject,
    ordinal: u32,
    names: impl FnOnce(i32) -> crate::report::defline::SourceTaxname,
) -> crate::report::db_subject::ParsedSubject {
    if subject.replaced_title_bytes() {
        db.note_replaced_title();
    }
    subject
        .with_source(db.seqtype() == SeqType::Protein, names)
        .showing_gis(db.reports_show_gis())
        .under_positive_list(db.has_positive_list())
        .in_database(db.sequence(ordinal))
}

/// The record of the sequence `ordinal` of `db` as the reports read a reported sequence
/// (`database_record`), read by its ordinal id from the lines that NCBI's data loader builds its
/// Bioseq of ([`bioseq_lines`]: also an ordinal header's `gnl|BL_ORD_ID|` line, line RG-KB item
/// 12i-b): a holder of another subject's Seq-align id (`ShownHolders::holder_record`). `program`
/// names LOSAT's refusals.
pub(crate) fn sequence_record(
    db: &SeqDb,
    ordinal: u32,
    program: &str,
) -> Result<crate::report::db_subject::ParsedSubject> {
    let set = bioseq_lines(db, ordinal).map_err(|error| database_error(error, program))?;
    parsed_record(db, ordinal, set, program)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1844-1864
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1971-1994
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2219-2241
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-425
/// The definition lines of the sequence `ordinal` of `db` as NCBI's data loader reads them for
/// its Bioseq (`GetSeqIDs` in `x_GetOid`, then `GetBioseq`): the set of a header with parsed
/// Seq-ids as `SeqDb::read_header` gives it, and of an ordinal header (`gnl|BL_ORD_ID|` of its
/// own number) its whole set (`SeqDb::defline_set`), whose tag NCBI's read makes the OID: the
/// loader keeps that sequence for its `gnl|BL_ORD_ID|<OID>` and builds a Bioseq that holds it,
/// whose names, taxids and letters the formatters write for a subject whose Seq-align id the
/// lookup gives it for (line RG-KB item 12i-b: `gnl|BL_ORD_ID|6` of `pordt_v5` gives the second
/// sequence of `pordt_x`). The one reader of the lookup's other sequence (`resolution`) and of a
/// holder's record (`sequence_record`) and lines (`holder_lines`), and of the Bioseq of an
/// ordinal header that `x_GetOid` keeps ([`KeptHeader::into_bioseq`]: deltablast's domain
/// sequence, `blastp::blast_engine::database`'s `loader_shown`, and the dropped query's find).
pub(crate) fn bioseq_lines(
    db: &SeqDb,
    ordinal: u32,
) -> std::result::Result<crate::seqid::DeflineSet, SeqDbError> {
    match db.read_header(ordinal)? {
        crate::seqdb::SequenceHeader::Parsed(set) => Ok(set),
        crate::seqdb::SequenceHeader::Ordinal(_) => db.defline_set(ordinal),
    }
}

/// [`sequence_record`] of the definition lines `set` read from the header of the sequence
/// `ordinal` of `db`.
pub(crate) fn parsed_record(
    db: &SeqDb,
    ordinal: u32,
    set: crate::seqid::DeflineSet,
    program: &str,
) -> Result<crate::report::db_subject::ParsedSubject> {
    let subject = crate::report::db_subject::ParsedSubject::new(set)
        .map_err(|reason| parsed_refusal(db.oid(ordinal), &reason, program))?;
    let headers = HeaderReader::new(db, false);
    Ok(database_record(db, subject, ordinal, |taxid| {
        headers.source_taxname(Some(taxid))
    }))
}

/// With `-parse_deflines`, LOSAT's refusal of a reported database sequence whose Seq-align id is
/// the id of a query of a scope: `found`, what that scope finds for it
/// (`seqid::relation::QueryFinds::found` of `query_batch::QueryScopes::of_query` of a query that
/// reports it, which the caller asks once; a query whose ids the reports show: `-parse_deflines`,
/// and the PSSM query of `-in_pssm` whose Seq-id is not one local id): NCBI's scope finds the query
/// instead, so its
/// reports show the query's title and letters for the database sequence (`dropin-survey-20261029/DI7/DECISIONS.md` 8). Every report
/// of a query batch asks for its own scope, also of a sequence whose header an earlier batch read.
/// `oid` gives the sequence's OID, which the refusal names. The callers ask only where the
/// reports resolve the sequence's Seq-align id (`ParsedShown::resolves_subject`: a report reads
/// its Bioseq, or the batches' prefetch loads it); the Seq-annots, the archive and a table of
/// fields that read nothing of the subject, without the prefetch, write NCBI's bytes (review 2 of
/// line RG-KB item 12, N1). A PDB id's key is its handle's (`defline_set::scope_keys`), so the
/// query `pdb|1AB1|A` takes the place of a sequence whose Seq-align id is `pdb` 1AB1 with the chain
/// 321 or 65 and no chain-id. `effect` is what NCBI BLAST+ does with the query for the sequence
/// where LOSAT does not write it (`None`: it shows the query): of a PSSM query whose whole
/// Bioseq's titles LOSAT does not make and a report reads, the words of the same query's find by a
/// generated id (`report::query_bioseq::untitled_effect`).
pub(crate) fn refuse_id_of_a_query(
    subject: &crate::report::db_subject::ParsedSubject,
    oid: impl Fn() -> crate::seqdb::Oid,
    found: Option<crate::seqid::relation::Found>,
    program: &str,
    effect: Option<&str>,
) -> Result<()> {
    let Some(found) = found else {
        return Ok(());
    };
    let query = query_with_shown_ids(program);
    if !found.weak() {
        // A name without an accession keys no Seq-id type or release, which NCBI's scope weighs
        // (review 1 A2 of line XT item X7-2b, B2: `sp||NAMEY` shows the database sequence for a
        // query `gb||NAMEY`).
        let name_only = subject
            .alignment_id()
            .textseq()
            .is_some_and(|text| text.accession.is_none() && text.name.is_some());
        let shows = match effect {
            Some(effect) => effect,
            None if name_only => {
                "shows the query or the database sequence for it, by the Seq-id type and release"
            }
            None => "shows the query for it",
        };
        return Err(parsed_refusal(
            oid(),
            &format!(
                "has the Seq-id of {query} in the query batch that reports it (in any with \
                 outfmt 5; NCBI BLAST+ {shows})"
            ),
            program,
        ));
    }
    Err(parsed_refusal(
        oid(),
        &format!(
            "has the Seq-align id {}, which NCBI BLAST+'s scope can match weakly to the id \
             of {query} in the \
             query batch that reports it (in any with outfmt 5): an accession with a version for one without, a name with or \
             without an accession, a pir or prf accession as a name; NCBI BLAST+ then {}",
            String::from_utf8_lossy(&subject.alignment_fasta()),
            effect.unwrap_or("shows the query for it")
        ),
        program,
    ))
}

/// How the refusals of `refuse_id_of_a_query` and `refuse_display_id_of_a_query` name a query
/// whose ids the reports show, for `program` (its name in the refusals): one read with
/// `-parse_deflines`, or the PSSM query, which the user gives with `-in_pssm` (PSIBLAST, TBLASTN)
/// or, to PSIBLAST alone, as an alignment with `-in_msa` (line PS item PS6; the PSSM made of it
/// keeps the master sequence's id). The text of every other program is the one before PS6.
fn query_with_shown_ids(program: &str) -> &'static str {
    if program == "PSIBLAST" {
        "a query read with -parse_deflines (or of the PSSM query of -in_pssm or -in_msa)"
    } else {
        "a query read with -parse_deflines (or of the PSSM query of -in_pssm)"
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1588-1589, 432-433, 497-498
/// LOSAT's refusal of a database sequence that a description table shows (outfmt 0 to 4, the
/// first `-num_descriptions` subjects) whose display id (`ParsedSubject::display_id`, the id of its
/// description line) is, or is matched weakly by NCBI's scope to, the id of a query of the scope
/// `queries` (`DisplayIdScope::find`): the description line looks its title up again by that
/// id, a second lookup after the one by the Seq-align id (`refuse_id_of_a_query`, every format),
/// and NCBI's scope finds the query, so NCBI BLAST+ shows the query's title there (`gi|779|lcl|abc`
/// and a query `lcl|abc`; review 3 of line RG item T3a). `queries` holds the ids of queries read
/// with `-parse_deflines` (or of the PSSM query of `-in_pssm`), or, with `generated`, the local
/// ids `Query_N` of queries read without it (`report::query_bioseq::GENERATED_QUERY_ID`; line RG
/// item X7-1: in outfmt 0 too, probe `bp.qgi.f0`). Beside outfmt 5, whose scope is the run's, a
/// query of another batch is none that the description lines find, and several queries, whose
/// batches that scope does not tell, are judged by the reporting batch's keys, as the description
/// lines alone (`DisplayIdScope::find`).
fn refuse_display_id_of_a_query(
    subject: &crate::report::db_subject::ParsedSubject,
    oid: crate::seqdb::Oid,
    queries: DisplayIdScope<'_>,
    generated: bool,
    program: &str,
) -> Result<()> {
    match queries.find(subject.reported_keys()) {
        None => return Ok(()),
        Some(DisplayFind::Run(find)) => {
            return Err(crate::report::query_bioseq::earlier_batch_refusal(
                subject, oid, program, find,
            ));
        }
        Some(DisplayFind::Batch) => {}
    }
    let mut display = Vec::new();
    if let Some(id) = subject.display_id() {
        crate::seqid::label::fasta(id, &mut display);
    }
    let shown = format!("the id of {}", query_with_shown_ids(program));
    let (queries, weak) = if generated {
        (crate::report::query_bioseq::GENERATED_QUERY_ID, "")
    } else {
        (
            shown.as_str(),
            ", or an id that NCBI BLAST+'s scope matches weakly to it",
        )
    };
    Err(parsed_refusal(
        oid,
        &format!(
            "has the display id {} (the id of its description line), {queries} in the query \
             batch that reports it{weak}: NCBI BLAST+ shows that query's title in its \
             description line (outfmt 0 to 4)",
            String::from_utf8_lossy(&display)
        ),
        program,
    ))
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
/// The ranks among `ranks` (a query's description table) whose display ids
/// [`refuse_display_ids_of_queries`] still asks of the scope, where the pairwise report (outfmt 0)
/// and the query-anchored formats (outfmt 1 to 4, whose description tables are its) write a found
/// query's record or title (line RG item X7-3, `report::pairwise::FoundRecords`): a rank without
/// such a record (`shown`, by rank), or one that `refused` keeps refused (the subject's loads give
/// another sequence, line DBID hr2dl D-6); not one that the reports write as itself although the
/// keys of the query's batch find a query for its id (`itself`,
/// `query_bioseq::FoundFrom::writes_itself`). Each written record is checked as a shown title
/// ([`check_shown_parsed_subject`], `protein` for a protein database, which a found query's
/// record replaces by its own molecule, `ParsedSubject::bioseq_protein`; `oid_of` a rank's OID:
/// NCBI crashes on a title of punctuation). The one filter of every program with `-db`.
pub(crate) fn pairwise_unshown_ranks<R>(
    ranks: Vec<u32>,
    (refused, itself): (impl Fn(u32) -> bool, impl Fn(u32) -> bool),
    shown: impl Fn(u32) -> Option<R>,
    (protein, taxdb_found): (bool, bool),
    oid_of: impl Fn(u32) -> crate::seqdb::Oid,
    program: &str,
) -> Result<Vec<u32>>
where
    R: std::ops::Deref<Target = crate::report::db_subject::ParsedSubject>,
{
    let mut unshown = Vec::with_capacity(ranks.len());
    for rank in ranks {
        if refused(rank) {
            unshown.push(rank);
            continue;
        }
        if itself(rank) {
            continue;
        }
        let Some(record) = shown(rank) else {
            unshown.push(rank);
            continue;
        };
        check_shown_parsed_subject(&record, protein, taxdb_found, || oid_of(rank), program)?;
    }
    Ok(unshown)
}

/// The scope that the description lines of one query's report ask for a display id
/// (`refuse_display_ids_of_queries`): a scope of the query's batch, or, beside outfmt 5, the run's,
/// with the batches that tell which of its queries the description lines (outfmt 0 to 4), whose
/// scope holds that batch alone, can find (`QueryScopes::batch_of_display_find`; line RG item X7-2h,
/// review RV2H-1 B2-1).
#[derive(Clone, Copy)]
pub(crate) struct DisplayIdScope<'s> {
    finds: crate::seqid::relation::QueryFinds<'s>,
    /// The run's scopes and the call's query whose report asks.
    run: Option<(crate::blastinput::query_batch::QueryScopesFrom<'s>, usize)>,
}

/// What a `DisplayIdScope` finds for a display id.
enum DisplayFind {
    /// A query, or several, of the batch that reports the sequence.
    Batch,
    /// Beside outfmt 5, several queries of the run where the batches keep no keys, which no call
    /// reaches (`DisplayIdScope::find`).
    Run(crate::report::query_bioseq::EarlierFind),
}

impl<'s> DisplayIdScope<'s> {
    /// The scope of the call's query `query` in the run's `scopes`.
    pub(crate) fn of_run(
        scopes: crate::blastinput::query_batch::QueryScopesFrom<'s>,
        query: usize,
    ) -> Self {
        Self {
            finds: scopes.of_query(query),
            run: Some((scopes, query)),
        }
    }

    /// The scope `queries` of the query's batch alone.
    pub(crate) fn of_batch(queries: &'s crate::seqid::relation::QueryIndex) -> Self {
        Self {
            finds: crate::seqid::relation::QueryFinds::Index(queries),
            run: None,
        }
    }

    /// What the scope finds by the display id of a sequence with the scope keys `keys`. Not a
    /// query of an earlier or a later batch: each format writes that sequence as its command line
    /// alone (the description lines' scope does not hold the query, and outfmt 5 does not look a
    /// display id up). Several queries of the run's scope, whose batches it does not tell, are
    /// looked up in the reporting batch's scope alone where the batches keep their keys
    /// (`QueryScopes::with_batch_keys` beside outfmt 5): the description lines' own scope, as
    /// their command line alone (nothing where it finds none; review rv2011b M2 of line RG-KB).
    /// Without the keys such a find is refused in the words of both outcomes, which no call
    /// reaches: the batches keep their starts (`BatchOfFind::Untold` needs them) only in a
    /// database search whose call writes outfmt 5, and every builder of the run's `QueryScopes`
    /// that keeps them keeps the keys too where that call writes outfmt 0 to 4
    /// (`query_batch::outfmts_describe_beside_xml`; BLASTN by its typed formats), the only reports
    /// that ask this scope. The arm is the refusal of a builder that would not (review rv2011g L2
    /// of line RG-KB). Not taken: keys wherever starts are kept, which would hold one key set per
    /// batch in calls that never read it (a command line with outfmt 5 alone).
    fn find(&self, keys: &crate::seqid::relation::ReportedKeys) -> Option<DisplayFind> {
        use crate::blastinput::query_batch::BatchOfFind;
        use crate::report::query_bioseq::EarlierFind;
        let found = self.finds.display_found(keys)?;
        let Some((scopes, query)) = self.run else {
            return Some(DisplayFind::Batch);
        };
        let (found, batch) = scopes.batch_of_display_find(query, keys, found);
        match batch {
            BatchOfFind::Reporting => Some(DisplayFind::Batch),
            BatchOfFind::Untold => match scopes.batch_keys_of(query) {
                Some(batch) => batch.display_found(keys).map(|_| DisplayFind::Batch),
                None => Some(DisplayFind::Run(EarlierFind::Several {
                    display: true,
                    weak: found.weak(),
                })),
            },
            BatchOfFind::Earlier | BatchOfFind::Later => None,
        }
    }
}

/// The scope of the batch of a query for `refuse_display_ids_of_queries` (BLASTN, TBLASTN, TBLASTX
/// and BLASTX; BLASTP's own is `ListedTitles::refuse_display_ids_of_queries`): the one scope of
/// the run's reader (`scopes`: made where the reports show the queries' Seq-ids, with
/// `-parse_deflines` or a TBLASTN `-in_pssm` query shown with its ids, `believed_queries`), whose
/// queries are every record of a batch, those that a `-query_loc` range skips too (NCBI's scope
/// holds them: a sequence whose display id is a skipped record's shows that record's title, as for
/// a searched query's; BLASTN's description lines write it, `found_records`, and ask only for the
/// other sequences, `pairwise_unshown_ranks`; BLASTX, TBLASTN and TBLASTX refuse it); else the
/// generated local ids (`Query_N`) of the batch's records (`shown`). `scopes` is `None` exactly
/// when no query record has Seq-ids of its own (`QueryScopes::of_search`), so the records of
/// `shown` never have any: the callers of the four builders (BLASTN `report_write`, BLASTX
/// `write_pairwise`, TBLASTN `stage_e_report`, TBLASTX `anchored`) read the run's queries, and
/// `blast_formatter` (archives) writes its reports with its own writers (`blast_formatter::pairwise`),
/// which none of them reaches (line RG item X7-3 b-6, review B6b L1).
fn display_id_scope_of<'s>(
    scopes: Option<crate::blastinput::query_batch::QueryScopesFrom<'s>>,
    shown: &'s crate::blastinput::query_batch::AnchoredBatchScopes<'_>,
    query: usize,
) -> DisplayIdScope<'s> {
    match scopes {
        Some(scopes) => DisplayIdScope::of_run(scopes, query),
        None => DisplayIdScope::of_batch(shown.of_query(query)),
    }
}

/// `refuse_display_ids_of_queries` of BLASTN, BLASTX, TBLASTN and TBLASTX, the one place that
/// pairs the scope of each query's batch (`display_id_scope_of`: the run's `scopes`, else the
/// generated ids of `shown`) with the kind of its ids: generated (`Query_N`, only a local display
/// id can be one) exactly where the run has no scopes. With `-parse_deflines` the run's scopes
/// hold the queries' own Seq-ids, which any display id can be (rows `db.hr2.dl.*.qz.f0.reject`:
/// `ref|XX_000009.1|`; line RG item X7-3 b-6b, CI fix f1). The reported subjects' records are
/// the written ones (`parsed`), with no holders placed after them.
pub(crate) fn refuse_display_ids_in_run_scopes<'s>(
    queries: impl IntoIterator<Item = usize>,
    reported: impl FnMut(usize) -> Vec<u32>,
    described: impl FnMut(usize) -> Result<Vec<u32>>,
    parsed: &[Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>],
    oid_of: impl Fn(u32) -> crate::seqdb::Oid,
    (scopes, shown): (
        Option<crate::blastinput::query_batch::QueryScopesFrom<'s>>,
        &'s crate::blastinput::query_batch::AnchoredBatchScopes<'_>,
    ),
    program: &str,
) -> Result<()> {
    refuse_display_ids_of_queries(
        queries,
        reported,
        described,
        (parsed, &[]),
        oid_of,
        |query| display_id_scope_of(scopes, shown, query),
        scopes.is_none(),
        program,
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498
/// The description tables (outfmt 0 to 4) of every program with `-db` (BLASTP and psiblast,
/// BLASTN, TBLASTN, TBLASTX, BLASTX: line RG T3b): for each query of `queries` (the batch's
/// query indexes) that reports a sequence (`reported`, by rank) with parsed Seq-ids whose
/// display id the scope of the query's batch finds a query for (`scope_of`;
/// `DisplayIdScope::find`), with queries read without `-parse_deflines` (`generated`, their
/// `lcl|Query_N`) or with it, `refuse_display_id_of_a_query` of each sequence
/// whose description line its report shows (`described`, by rank: the description line looks the
/// title up again by that id and NCBI shows the query's title there). The display id is that of
/// the record that the reports write for the sequence (`written`, by rank; `oid_of` a rank's OID):
/// where its loads give another sequence's Bioseq, the holder's record
/// (`report::shown_bioseq::ShownBioseq`), whose display id is the one of the holder's line that
/// holds the Seq-align id, which NCBI's lookup by display id asks, not the sequence's own (line
/// DBID hr2dl, review B1 and N1: a query `ref|XX_000009.1|` and a holder's line
/// `gi|9001|ref|XX_000009.1|`). `written` is the reported subjects' places
/// (`parsed`, which BLASTN, BLASTX, TBLASTN and TBLASTX fill with the written records before
/// these refusals) and the holders' records that BLASTP places there after them (`held`, by rank
/// in ascending order, `ListedTitles::show_holders`; empty for the others). A sequence whose
/// Seq-align id is a query's is refused in every format that shows it by the batch's check
/// (`report::query_bioseq::check`, line RG item X7-1). The scope is asked for only where a
/// reported sequence may be found in it: with `generated`, only a local display id can be a
/// generated id (`ParsedSubject::display_id_is_local`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn refuse_display_ids_of_queries<'s>(
    queries: impl IntoIterator<Item = usize>,
    mut reported: impl FnMut(usize) -> Vec<u32>,
    mut described: impl FnMut(usize) -> Result<Vec<u32>>,
    (parsed, held): (
        &[Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>],
        &[(usize, crate::report::shown_bioseq::ShownBioseq)],
    ),
    oid_of: impl Fn(u32) -> crate::seqdb::Oid,
    scope_of: impl Fn(usize) -> DisplayIdScope<'s>,
    generated: bool,
    program: &str,
) -> Result<()> {
    if parsed.is_empty() {
        return Ok(());
    }
    debug_assert!(held.windows(2).all(|pair| pair[0].0 < pair[1].0));
    let parsed_of = |rank: u32| {
        held.binary_search_by_key(&(rank as usize), |&(held, _)| held)
            .ok()
            .map(|at| &*held[at].1.record)
            .or_else(|| parsed.get(rank as usize).and_then(Option::as_deref))
            .filter(|subject| !generated || subject.display_id_is_local())
    };
    for query in queries {
        let mut asked = None;
        if !reported(query).iter().any(|&rank| {
            parsed_of(rank).is_some_and(|subject| {
                asked
                    .get_or_insert_with(|| scope_of(query))
                    .find(subject.reported_keys())
                    .is_some()
            })
        }) {
            continue;
        }
        let scope = *asked.get_or_insert_with(|| scope_of(query));
        for rank in described(query)? {
            if let Some(subject) = parsed_of(rank) {
                refuse_display_id_of_a_query(subject, oid_of(rank), scope, generated, program)?;
            }
        }
    }
    Ok(())
}

/// Whether a sequence of `ordinals` (the ordinal ids that a query batch reports, in its order)
/// has parsed Seq-ids in `titles`: the check of `refuse_reported_ids_of_queries` asks about no
/// other, so a search of queries without `-parse_deflines` makes that check's inputs (its reports'
/// writers, `ParsedShown`) only for such a batch.
pub(crate) fn reports_parsed(
    titles: &std::collections::BTreeMap<u32, ReportedHeader>,
    ordinals: impl IntoIterator<Item = u32>,
) -> bool {
    let mut previous = None;
    ordinals.into_iter().any(|ordinal| {
        previous.replace(ordinal) != Some(ordinal)
            && matches!(titles.get(&ordinal), Some(ReportedHeader::Parsed(_)))
    })
}

/// The check of line RG item X7 (`report::query_bioseq::check` with `run`) of each reported
/// sequence of `reported` (a searched query, by its index in the run, a sequence that its report
/// names, by ordinal id, the subject ranges of the HSPs of that report, asked only where a report
/// reads the letters of a query found by a generated id, and whether an HSP is on the subject's
/// minus strand, `ReportedHsps::minus`; `oids` the database's OIDs) whose
/// header `titles` holds with
/// parsed Seq-ids, against the queries that NCBI's scope holds for that query's batch
/// (`queries`), where the reports `shown` resolve the sequences' Seq-align ids
/// (`ParsedShown::resolves_subject`). A program calls it for each query batch after it reads the
/// batch's titles: its cache of the titles keeps those of the batches before.
#[allow(clippy::too_many_arguments)]
pub(crate) fn refuse_reported_ids_of_queries<R: Fn() -> Vec<std::ops::Range<usize>>>(
    titles: &std::collections::BTreeMap<u32, ReportedHeader>,
    reported: impl IntoIterator<Item = (usize, u32, R, bool)>,
    oids: crate::seqdb::OidMap<'_>,
    queries: &crate::blastinput::query_batch::BatchQueries<'_>,
    shown: ParsedShown,
    seen: &mut crate::report::query_bioseq::FoundShown,
    run: &crate::report::query_bioseq::SeenRun<'_, '_>,
    program: &str,
) -> Result<()> {
    if !shown.resolves_subject() {
        return Ok(());
    }
    for (query, ordinal, ranges, minus) in reported {
        if let Some(ReportedHeader::Parsed(subject)) = titles.get(&ordinal) {
            crate::report::query_bioseq::check(
                seen,
                subject,
                crate::report::query_bioseq::Named::Database(&|| oids.oid(ordinal)),
                (query, ordinal),
                &crate::report::query_bioseq::ReportedHsps {
                    num_ident: 1,
                    ranges: &ranges,
                    minus,
                },
                queries,
                run,
                program,
            )?;
        }
    }
    Ok(())
}

/// LOSAT's refusal of a reported database sequence with parsed Seq-ids (`parsed_refusal`,
/// `refuse_joined_hits`), or of `-subject` records with parsed Seq-ids that NCBI's scope takes
/// for one (`parsed_records_refusal`). BLASTX finds one only when it reports a
/// batch, after the start of its document: a run that holds its XML, XML2 or JSON document
/// drops it on this error (`ReportedSubjects::for_batch`).
#[derive(Debug)]
pub(crate) struct ParsedRefusal {
    text: String,
    /// What the refusal is to the formats of a call ([`RefusalKind`]).
    kind: RefusalKind,
}

/// What a [`ParsedRefusal`] is to the formats of a call (`report::query_bioseq::per_format`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum RefusalKind {
    /// A refusal of the format's command line alone.
    Alone,
    /// One that a format's command line alone does not make ([`interim_refusal`]).
    Interim,
    /// One of the formats that keep the run's scope beside formats of one batch's
    /// ([`run_scope_refusal`]).
    RunScope,
}

impl ParsedRefusal {
    fn of(text: String) -> Self {
        Self {
            text,
            kind: RefusalKind::Alone,
        }
    }

    /// Whether the refusal is [`interim_refusal`]'s.
    pub(crate) fn interim(&self) -> bool {
        self.kind == RefusalKind::Interim
    }

    /// Whether the refusal is [`run_scope_refusal`]'s.
    pub(crate) fn of_run_scope(&self) -> bool {
        self.kind == RefusalKind::RunScope
    }
}

impl std::fmt::Display for ParsedRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.text)
    }
}

impl std::error::Error for ParsedRefusal {}

/// LOSAT's refusal of the database sequence `oid` with parsed Seq-ids for `reason` (what the
/// sequence has, `ParsedSubject`).
pub(crate) fn parsed_refusal(oid: crate::seqdb::Oid, reason: &str, program: &str) -> anyhow::Error {
    anyhow::Error::new(ParsedRefusal::of(refusal_text(oid, reason, program)))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
/// LOSAT's refusal of a library call whose formats read in different scopes
/// (`report::db_subject::ThrowRefusal::Scopes`; nothing is asked of any other call), where a query
/// hides a reported subject from the loads of some of them (outfmt 5's scope still finds an
/// earlier batch's query) and another sequence may answer the others' load, or their lookup throws
/// or gives what LOSAT refuses there, or gives no Bioseq (an empty handle,
/// `report::db_subject::HitLoads::found_apart`), or that load reads a title that posts
/// ([`check_loaded_title`]). `reported`: the query and the ordinal id of each
/// list with HSPs, `loads` the loads of those reports. A subject that no query hides is refused by
/// the checks of the loads themselves ([`check_reported_parsed`]). The refusal is one of the
/// shared search, after which the library gives each format its run alone
/// (`ReportOutputs::search_formats_alone`). The one rule of BLASTN, TBLASTN and TBLASTX; BLASTX,
/// whose walk loads the hidden subjects too, asks each of its subjects without the scope there
/// (`blastx::database::ReportedSubjects::for_batch`).
pub(crate) fn refuse_found_apart<'p>(
    db: &SeqDb,
    reported: impl IntoIterator<Item = (usize, u32)>,
    loads: &crate::report::db_subject::HitLoads,
    parsed: impl Fn(usize) -> Option<&'p crate::report::db_subject::ParsedSubject>,
    program: &str,
) -> Result<()> {
    if !loads.scopes_apart() {
        return Ok(());
    }
    for (query, ordinal) in reported {
        let key = ordinal as usize;
        let Some(subject) = parsed(key).filter(|_| loads.found(query, key)) else {
            continue;
        };
        if loads.found_apart(query, key, subject) {
            return Err(found_apart_refusal(db.oid(ordinal), subject, program));
        }
        // The load of the format whose scope does not hold the query reads the headers of the
        // id's other versions too; the walk's answer is that of a found subject.
        let load = crate::report::db_subject::HitLoad::Loaded;
        check_loaded_title(db, subject, load, false, program)?;
    }
    Ok(())
}

/// The refusal of [`refuse_found_apart`] for the subject `subject` of ordinal id `oid`.
pub(crate) fn found_apart_refusal(
    oid: crate::seqdb::Oid,
    subject: &crate::report::db_subject::ParsedSubject,
    program: &str,
) -> anyhow::Error {
    parsed_refusal(
        oid,
        &format!(
            "has the Seq-align id {}, by which a query is found, and for which the formats of the call may write different records",
            String::from_utf8_lossy(&subject.alignment_fasta()),
        ),
        program,
    )
}

/// [`parsed_refusal`] of a find that LOSAT refuses beside outfmt 5 only until the call writes each
/// format's own finds, where a report whose scope holds one batch shows the sequence itself
/// (`report::query_bioseq::earlier_batch_refusal`): that format's command line alone does not
/// refuse it, so it is not the error of a call where a format's command line alone refuses
/// (`report::query_bioseq::is_interim`; lead answer Q1, review RV2H-2 N3).
pub(crate) fn interim_refusal(
    oid: crate::seqdb::Oid,
    reason: &str,
    program: &str,
) -> anyhow::Error {
    anyhow::Error::new(ParsedRefusal {
        text: refusal_text(oid, reason, program),
        kind: RefusalKind::Interim,
    })
}

/// [`parsed_refusal`] of a find that the run's scope and one batch's can take apart, in a walk of a
/// call's formats that keep the run's scope (outfmt 5) and one batch's: of several queries of the
/// run, whose batches the scope does not tell, or of an earlier batch's query
/// (`report::query_bioseq::earlier_batch_refusal`). Each of those formats alone writes the find of
/// its own scope (item b5-2 of line RG-KB), which may differ, so the call's later walks note each
/// scope's finds apart and each format writes as its command line alone
/// (`report::query_bioseq::per_format`, `FoundWriters::split`; decision KB-65-PERFMT).
pub(crate) fn run_scope_refusal(
    oid: crate::seqdb::Oid,
    reason: &str,
    program: &str,
) -> anyhow::Error {
    anyhow::Error::new(ParsedRefusal {
        text: refusal_text(oid, reason, program),
        kind: RefusalKind::RunScope,
    })
}

/// The refusal `error` of a database sequence found by a Seq-id that `-parse_deflines` read, met by
/// a walk of a call's formats of both scopes, as [`run_scope_refusal`]'s
/// (`report::query_bioseq::check`): whatever it refuses, the later walks note each scope's finds
/// apart, so that a find that one scope's format notes is no other format's. Another error stays
/// as it is.
pub(crate) fn as_run_scope_refusal(mut error: anyhow::Error) -> anyhow::Error {
    if let Some(refusal) = error.downcast_mut::<ParsedRefusal>() {
        refusal.kind = RefusalKind::RunScope;
    }
    error
}

/// The text of [`parsed_refusal`].
fn refusal_text(oid: crate::seqdb::Oid, reason: &str, program: &str) -> String {
    format!("database sequence {oid} {reason}; this is not supported by LOSAT's {program}")
}

/// LOSAT's refusal `text` of `-subject` records with parsed Seq-ids
/// (`db_subject::refuse_weak_records`): a `ParsedRefusal`, so that BLASTX's reports pass it on as
/// LOSAT's refusal (`native::report_error`), not as NCBI's engine error.
pub(crate) fn parsed_records_refusal(text: String) -> anyhow::Error {
    anyhow::Error::new(ParsedRefusal::of(text))
}

/// The check of a search program's database where NCBI makes its formatter
/// (`FormatterReads::read`, after the XInclude check; not at the opening, line D35-E1): the
/// first header of each volume is read, as before line DBID, and only a header with parsed
/// Seq-ids is let through (`SeqDb::has_parsed_seqids`; every search program reads such a
/// database). Returns whether the database has parsed Seq-ids; such a database is LOSAT's refusal
/// where a variable changes NCBI's choice of its Seq-ids (`rank_variable`,
/// `ApplicationSettings::seq_id_rank_variable`).
fn check_seqids(db: &SeqDb, rank_variable: Option<&'static str>, program: &str) -> Result<bool> {
    let parsed = db
        .has_parsed_seqids()
        .map_err(|error| database_error(error, program))?;
    if let (true, Some(name)) = (parsed, rank_variable) {
        bail!(
            "the environment variable {name}, which changes the Seq-ids that NCBI BLAST+ chooses for a database with parsed Seq-ids, is not supported by LOSAT's {program}"
        );
    }
    Ok(parsed)
}

/// LOSAT's checks of the hits of query `query` (counted in the run) that NCBI's reports join
/// because their Seq-align ids match and LOSAT does not: those that follow each other in the
/// search's order (`refuse_joined_hits`), and those of an empty Bioseq handle that a sort of the
/// pairwise reports (`-sorthits`, `-sorthsps`) puts next to a hit whose id matches it
/// (`sorted_empty_handle_join`). Two other sequences that the sort makes neighbours are written as
/// NCBI writes them, one hit of the reread after it (`report::db_subject::rejoins_in_hit`). The one
/// rule of which hits of a query are checked, by what NCBI's run writes of its report, number
/// `report` of those of `loads` (`HitLoads::joining_hits`):
/// - a query whose report the run does not reach, since a load ended it before, is not checked;
/// - of the pairwise report whose load ended the run, only the pairs whose first hit is on a
///   description line that the report had written, since it wrote no alignment (every pair in
///   PHI-BLAST's, which may have written those of an occurrence before). A sort takes NCBI's
///   joined hits of the search's order, `-sorthits` by their total score, coverage or identity,
///   `-sorthsps` with the HSPs of both subjects in one order, which may begin with either. So
///   there those are checked in full, whatever the lines: LOSAT, which does not join them, does
///   not know which line shows such a hit, nor which alignment is the first;
/// - every hit of any other report.
///
/// `keys` gives the key of the subject of each HSP list with HSPs of the query's hit list, in its
/// order (more than the report shows do no harm); `subject` its records ([`ListedRecord`]; `None`
/// for a sequence without parsed Seq-ids). `reading` is that of the call's pairwise reports (`None`
/// where it has none), whose sorts (`PairwiseReading::sorts`) are asked each by itself: `reads`
/// makes the query's reads in the order of one of them, with the subjects named by `keys`, as the
/// writer reads them (`report::x_pairwise_par::QueryGroup::read_order`), and the hits of it that
/// show what is joined in them (`JoiningSort::hits`: all in outfmt 0, those of the description
/// table in outfmt 1 to 4) and that the run wrote are read. `-sorthsps` alone is asked too: a hit
/// that shows two copies may then end with the other one's HSP, whose id can match the hit beside
/// it. `reads` is called only where a subject of the hit list has an empty handle
/// (`ParsedSubject::scope_finds_none_of_other`), the only case in which that join can answer, so
/// that the other hit lists build no order. `oids` gives the OIDs, by which the refusals name the
/// subjects.
pub(crate) fn check_joined_hits<'a>(
    query: usize,
    (loads, report, joined): (&crate::report::db_subject::HitLoads, usize, JoinedHits),
    keys: impl IntoIterator<Item = usize>,
    subject: impl Fn(usize) -> Option<ListedRecord<'a>>,
    (reading, reads): (
        Option<crate::report::pairwise::PairwiseReading>,
        impl Fn(
            crate::report::pairwise::PairwiseReading,
        ) -> Result<crate::report::db_subject::PairwiseReads>,
    ),
    (oids, program): (crate::seqdb::OidMap<'_>, &str),
) -> Result<()> {
    if !loads.reaches(report) {
        return Ok(());
    }
    let shown = loads.joining_hits(report);
    let sorts = || {
        reading.into_iter().flat_map(|reading| {
            (reading.sorts().into_iter().flatten())
                .filter(|joining| joining.sort.sorts())
                .map(move |joining| (reading, joining))
        })
    };
    let hits = if sorts().next().is_some() {
        usize::MAX
    } else {
        shown
    };
    let subjects = keys.into_iter().map(&subject);
    if !refuse_joined_hits(query, subjects, (hits, joined), oids, program)? {
        return Ok(());
    }
    for (reading, joining) in sorts() {
        let hits = joining.hits.min(shown);
        if hits == 0 {
            continue;
        }
        let reads = reads(crate::report::pairwise::PairwiseReading {
            sort: joining.sort,
            ..reading
        })?;
        let hits = &reads.hits[..hits.min(reads.hits.len())];
        if let Some((empty, other)) = sorted_empty_handle_join(hits, &subject) {
            return Err(parsed_refusal(
                oids.oid(empty.ordinal),
                &format!(
                    "has the Seq-align id {}, {}; the {} order of NCBI BLAST+ 2.17.0's outfmt 0 to 4 puts it next to database sequence {}, another hit of query {} whose Seq-align id matches it, and the report shows the two as one hit",
                    String::from_utf8_lossy(&empty.own.alignment_fasta()),
                    empty.written.empty_handle_cause(),
                    if joining.sort.sorts_hits() {
                        "-sorthits"
                    } else {
                        "-sorthsps"
                    },
                    oids.oid(other),
                    query + 1
                ),
                program,
            ));
        }
    }
    Ok(())
}

/// LOSAT's refusal of two parsed subjects that follow each other in the hit list of query
/// `query`, whose Seq-align ids match (`report::db_subject::joined_in_reports`) and that are not
/// copies of one record (`joins_as_copy`): NCBI's outfmt 0 to 4, XML, XML2 and JSON reports show
/// their alignments as one hit, and its tabular `qcovs` and BLASTN's `qcovus` the coverage of both
/// on the first row (`N/A` on the other), which LOSAT does only for copies. Where a sort of the
/// hits makes two such sequences neighbours, the pairwise reports join them in the reread after it
/// as NCBI does (`report::db_subject::rejoins_in_hit`), so only the order before the sort is
/// refused here. `subjects` gives the records of the subject of each HSP list of the hit list, in
/// its order (`None` for a sequence without parsed Seq-ids); `oids` the OIDs, by which the refusal
/// names them. `joined` tells which subject of a hit the call's formats compare the next one with:
/// - the one before it (`by_previous`, outfmt 0 to 4): only the pairs whose first subject is in one
///   of the first `hits` hits are read, those with matching ids counted as one hit;
/// - the hit's first (`by_first`: NCBI's XML, XML2 and JSON reports and the coverage,
///   `blast_xml::hit_ranges`), in every hit: a subject that matches the first is refused also where
///   others of the hit stand between them, and one that matches the one before it alone is not.
///
/// Returns whether a subject that was read has an empty Bioseq handle where the lookup of its
/// Seq-align id gives another sequence first (`ParsedSubject::scope_finds_none_of_other`; with
/// `hits` of `usize::MAX` every subject is read), which `sorted_empty_handle_join` is asked about.
fn refuse_joined_hits<'a>(
    query: usize,
    subjects: impl IntoIterator<Item = Option<ListedRecord<'a>>>,
    (hits, joined): (usize, JoinedHits),
    oids: crate::seqdb::OidMap<'_>,
    program: &str,
) -> Result<bool> {
    let ids_match = |a: Option<ListedRecord<'_>>, b: Option<ListedRecord<'_>>| {
        a.zip(b).is_some_and(|(a, b)| {
            crate::report::db_subject::joined_in_reports(a.own.alignment_id(), b.own.alignment_id())
        })
    };
    // The first subject of the hit that the formats of `by_first` show, and whether it is
    // `previous`: then one comparison answers for both.
    let mut first: Option<ListedRecord<'_>> = None;
    let mut previous: Option<ListedRecord<'_>> = None;
    let mut one = true;
    let mut empty_handle = false;
    // The number of the hit of `previous`, from 1 (0 before the first).
    let mut hit = 0;
    for subject in subjects {
        if hit > hits && !joined.by_first {
            break;
        }
        empty_handle |= subject.is_some_and(|subject| subject.written.scope_finds_none_of_other());
        let read = hit <= hits;
        let matches = read && ids_match(previous, subject);
        hit += usize::from(!matches);
        let in_hit = match read && one {
            true => matches,
            false => ids_match(first, subject),
        };
        let before = previous.filter(|_| matches && joined.by_previous);
        let shown_by = first.filter(|_| in_hit && joined.by_first);
        let apart = joined_apart(before, subject).or_else(|| joined_apart(shown_by, subject));
        if let Some((before, ordinal)) = apart {
            let follows = previous.is_some_and(|previous| previous.ordinal == before);
            // Only the formats of `by_first` join a subject that matches the hit's first alone, and
            // only those of `by_previous` one that matches its neighbour alone.
            let place = match (follows, in_hit) {
                (true, true) => format!("follow each other in the hits of query {} and have Seq-align ids that NCBI BLAST+ takes for one sequence (its outfmt 0 to 5 and 13 to 16 reports show their alignments as one hit, its tabular qcovs and BLASTN's qcovus count them as one)", query + 1),
                (true, false) => format!("follow each other in the hits of query {} and have Seq-align ids that NCBI BLAST+ takes for one sequence (its outfmt 0 to 4 reports show their alignments as one hit)", query + 1),
                (false, _) => format!("are in the hits of query {} with only sequences between them that NCBI BLAST+ shows in the hit of the first, and have Seq-align ids that it takes for one sequence (its outfmt 5 and 13 to 16 reports show their alignments as one hit, its tabular qcovs and BLASTN's qcovus count them as one)", query + 1),
            };
            return Err(anyhow::Error::new(ParsedRefusal::of(format!(
                "database sequences {} and {} {place} but are not copies of one record; this is not supported by LOSAT's {program}",
                oids.oid(before),
                oids.oid(ordinal),
            ))));
        }
        previous = subject;
        one = !in_hit;
        if one {
            first = subject;
        }
    }
    Ok(empty_handle)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1743-1766
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3103-3118
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1523-1530
/// The first pair of subjects that one hit of `hits` shows (one query's hits as its pairwise
/// report reads them after its `-sorthits` or `-sorthsps` sort, each the keys of the subjects that
/// it shows, `PairwiseReads::hits`) and that only the reread after the sort put in one hit (their Seq-align
/// ids match, `report::db_subject::joined_in_reports`, and they are not in one hit before it,
/// `joins_in_hit`) where one subject's Bioseq handle is empty and the lookup of its Seq-align id
/// gives another sequence first (`ParsedSubject::scope_finds_none_of_other`): that subject's
/// records (by `subject` of its key) and the other's ordinal id. NCBI's sort
/// of a pairwise report (`SortSeqalignForSortableFormat`) groups the Seq-aligns into hits
/// (`HspListToHitList`), sorts them with `list::sort` (a merge sort whose `>=` comparators can
/// reverse ties, which `report::hit_sort::sort_query_hits` models and LOSAT's writer and `hits`
/// take) and lists their Seq-aligns again, after which its writers show following Seq-aligns whose
/// ids match as one hit (`report::x_pairwise_par::SortReread`, which `hits` took too, so the pair
/// is in one of them, never in two): `pdb|1ABC|` next to `pdb|1ABC|A` (`CPDB_seq_id::Match`;
/// -sorthits 2 and 4 of rows db.kb12i.blastp.pv4.f0s2 and f0s4 of line DBID item pdbblank). LOSAT
/// joins two sequences that have their Bioseqs so (line WQA's D63-sh1), but not an empty handle's
/// hit; where the sort keeps them apart (-sorthits 1 and 3, rows f0s1 and f0s3), NCBI shows them as
/// two hits, and so does LOSAT. An empty handle whose Seq-align id matches no other hit's (the
/// not-kept lookups of lines DBID N1, N2a and N2b: `lcl|300` never matches `bbs|300`) stays alone
/// in any order, and every report writes it (`ParsedSubject::empty_handle`).
fn sorted_empty_handle_join<'a>(
    hits: &[Vec<usize>],
    subject: impl Fn(usize) -> Option<ListedRecord<'a>>,
) -> Option<(ListedRecord<'a>, u32)> {
    use crate::report::db_subject::{joined_in_reports, joins_in_hit};
    hits.iter().find_map(|hit| {
        let subjects = || hit.iter().filter_map(|&key| subject(key));
        subjects().enumerate().find_map(|(at, a)| {
            subjects().skip(at + 1).find_map(|b| {
                if !joined_in_reports(a.own.alignment_id(), b.own.alignment_id())
                    || joins_in_hit(a.written, b.written)
                {
                    None
                } else if a.written.scope_finds_none_of_other() {
                    Some((a, b.ordinal))
                } else if b.written.scope_finds_none_of_other() {
                    Some((b, a.ordinal))
                } else {
                    None
                }
            })
        })
    })
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1025-1033
/// NCBI's count of a cut to `cut` subjects (`PruneSeqalign`; `TrimSeqAlign` counts so too): the
/// number of the entries at the start of `entries` (one for each HSP list of a hit list, in its
/// order) that the cut keeps, where an entry that follows one of the same subject
/// (`joined(previous, entry)`: their Seq-align ids match) is counted with it. An error of
/// `entries` or `joined` (a caller's read, or its refusal of the pair) ends the count. The one
/// count of that cut, which the reports (`joined_cut`) and RPS-BLAST's check of the profiles that
/// the reports show (`rps_search::volumes::formatter_kept`) take.
pub(crate) fn pruned_kept<T, E>(
    cut: usize,
    entries: impl IntoIterator<Item = std::result::Result<T, E>>,
    mut joined: impl FnMut(&T, &T) -> std::result::Result<bool, E>,
) -> std::result::Result<usize, E> {
    let mut previous: Option<T> = None;
    let mut counted = 0usize;
    let mut kept = 0usize;
    for entry in entries {
        let entry = entry?;
        let joins = match &previous {
            Some(previous) => joined(previous, &entry)?,
            None => false,
        };
        if !joins {
            counted += 1;
            if counted > cut {
                break;
            }
        }
        kept += 1;
        previous = Some(entry);
    }
    Ok(kept)
}

/// The number of HSP lists of a hit list (query `query`; `subjects` and `oids`, as
/// `refuse_joined_hits` takes them, but each subject with its own record: the cut is counted before
/// the reports' loads, which give the holders) that its cut to `max_target_seqs` subjects keeps, as
/// NCBI's formatter cuts it (`pruned_kept`): following Seq-aligns whose Seq-align ids match count
/// as those of one subject. A copy of one record that follows another (`joins_as_copy`) is kept
/// with it; two other parsed subjects that the count reaches with matching Seq-align ids are
/// LOSAT's refusal. psiblast cuts its traceback hit lists so, which are longer than
/// `-max_target_seqs`.
pub(crate) fn joined_cut<'a>(
    query: usize,
    max_target_seqs: usize,
    subjects: impl IntoIterator<Item = Option<(u32, &'a crate::report::db_subject::ParsedSubject)>>,
    oids: crate::seqdb::OidMap<'_>,
    program: &str,
) -> Result<usize> {
    pruned_kept(
        max_target_seqs,
        subjects.into_iter().map(Ok),
        |&previous, &subject| {
            // The cut is made before any load: each subject's own record.
            let listed = |(ordinal, own)| ListedRecord {
                ordinal,
                own,
                written: own,
            };
            if let Some((before, ordinal)) = joined_apart(previous.map(listed), subject.map(listed))
            {
                return Err(anyhow::Error::new(ParsedRefusal::of(format!(
                    "database sequences {} and {} follow each other in the hits of query {} that the cut to -max_target_seqs {max_target_seqs} counts and have Seq-align ids that NCBI BLAST+ takes for one sequence but are not copies of one record (it counts them as one sequence and keeps one more); this is not supported by LOSAT's {program}",
                    oids.oid(before),
                    oids.oid(ordinal),
                    query + 1
                ))));
            }
            Ok(matches!(
                (previous, subject),
                (Some((_, a)), Some((_, b))) if crate::report::db_subject::joins_as_copy(a, b)
            ))
        },
    )
}

/// A parsed subject of a hit list, for the checks of the hits that NCBI's reports join
/// ([`check_joined_hits`]): its ordinal id; its own record, whose Seq-align id its Seq-aligns hold
/// and NCBI compares whatever its loads give (line WQA item D63-sh1: with the holder's id, two
/// records of one id passed for copies or for strangers); and the record that the reports write
/// for it (its own, or a holder's: `report::shown_bioseq::Written`), which tells copies.
#[derive(Clone, Copy)]
pub(crate) struct ListedRecord<'a> {
    pub(crate) ordinal: u32,
    pub(crate) own: &'a crate::report::db_subject::ParsedSubject,
    pub(crate) written: &'a crate::report::db_subject::ParsedSubject,
}

/// The ordinal ids of `previous` and `subject`, parsed subjects of a hit list, where their Seq-align
/// ids match (`report::db_subject::joined_in_reports`) but the records that the reports write for
/// them are not copies of one record (`joins_as_copy`).
fn joined_apart(
    previous: Option<ListedRecord<'_>>,
    subject: Option<ListedRecord<'_>>,
) -> Option<(u32, u32)> {
    use crate::report::db_subject::{joined_in_reports, joins_as_copy};
    match (previous, subject) {
        (Some(a), Some(b))
            if joined_in_reports(a.own.alignment_id(), b.own.alignment_id())
                && !joins_as_copy(a.written, b.written) =>
        {
            Some((a.ordinal, b.ordinal))
        }
        _ => None,
    }
}

/// The refusal of a description id that NCBI's cut of the description line leaves no room for
/// (`description_line_refusal`).
const LONG_DESCRIPTION_ID: &str = "has an outfmt 0 description id longer than 65 bytes (NCBI BLAST+ 2.17.0 pads the description line without end)";

/// LOSAT's refusals of the outfmt 0 description and alignment heading of the subject with
/// parsed Seq-ids `subject` (`oid` gives its OID, which a refusal names; `protein` for a protein
/// database, the program's; a query found in the subject's place writes its titles by the rules
/// of its own molecule, `ParsedSubject::bioseq_protein`)
/// that it does not write as NCBI: a protein title of punctuation that NCBI's `x_CleanAndCompress`
/// reads past the end of (NCBI BLAST+ 2.17.0 crashes or does not end; approved exception 2 of
/// PD-LOSAT-NCBI-DEFECTS has BLASTN, TBLASTN and TBLASTX, the programs of a nucleotide database,
/// stop such a nucleotide title at the end of the string, as for a database without parsed
/// Seq-ids; BLASTX and RPSTBLASTN refuse a found nucleotide query's, decision KB-F1-5 of line
/// RG-KB), a title
/// that NCBI makes from a source that LOSAT refuses (`ParsedSubject::source`,
/// `SourceTaxname::Refused`; `SourceTaxname::NullMapped`, where NCBI crashes at the sequence's
/// load, is the load's refusal, [`null_mapped_refusal`], which fails the query batch that shows
/// the title), and one
/// that it makes from the
/// taxids of the same record that it can show for the sequence where `taxdb.bti` is found
/// (`taxdb_found`, `ParsedSubject::generated_title_fetched`). A title made from the sequence's
/// own source names its organism, and a generated heading title ending in `]` gets its end from
/// it (`ParsedSubject::with_source`, `report::defline::adjust_protein_title_suffix`).
pub(crate) fn check_shown_parsed_subject(
    subject: &crate::report::db_subject::ParsedSubject,
    protein: bool,
    taxdb_found: bool,
    oid: impl Fn() -> crate::seqdb::Oid,
    program: &str,
) -> Result<()> {
    let generated = subject.heading_generates_title();
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1586-1600
    // Check the protein description title for punctuation-only titles that NCBI's
    // `x_CleanAndCompress` reads past the end of; the `> 65`-byte description-id check lives in
    // `description_line_refusal` so it runs only where a report prints the description line. The
    // description writes a protein's title where the Bioseq it describes is one
    // (`description_protein`: a query that the display id names, line RG-KB X7-3), and a query
    // found in a subject's place its own molecule's (`bioseq_protein`, which its title and
    // heading follow, `ParsedSubject::bioseq_title`). A nucleotide title stops at the end of the
    // string only in the programs that approved exception 2 of PD-LOSAT-NCBI-DEFECTS names,
    // BLASTN, TBLASTX and TBLASTN, those of a nucleotide database (`protein` false), and only
    // where the subject's own Bioseq is a nucleotide too (a protein query found in a TBLASTN
    // subject's place keeps the refusal). The exception is the program's and the cleaning the
    // molecule's (decision KB-F1-5 of line RG-KB): BLASTX and RPSTBLASTN, of a protein
    // database, refuse a nucleotide query's title of punctuation found in a subject's place or
    // written on a sequence's description line, where NCBI BLAST+ 2.17.0 crashes.
    let outside_exception_2 = protein || subject.bioseq_protein(protein);
    let description_reads_past_end = (outside_exception_2 || subject.description_protein(protein))
        && subject.description_line(protein).1.reads_past_end;
    let heading_reads_past_end = outside_exception_2
        && generated
        && subject
            .bioseq_title(protein, false)
            .is_ok_and(|defline| defline.reads_past_end);
    if description_reads_past_end || heading_reads_past_end {
        let reason = if description_reads_past_end && subject.described_by_other() {
            concat!(
                "shows on its description line the title of the query that its display id names, ",
                crate::report::defline::punctuation_title!(
                    "NCBI BLAST+ 2.17.0 crashes in outfmt 0 to 4"
                )
            )
        } else {
            concat!(
                "has a title ",
                crate::report::defline::punctuation_title!(
                    "NCBI BLAST+ 2.17.0 crashes in outfmt 0"
                )
            )
        };
        return Err(parsed_refusal(oid(), reason, program));
    }
    if subject.pairwise_title_reads_source(protein, taxdb_found) {
        subject
            .generated_title_fetched()
            .map_err(|reason| parsed_refusal(oid(), &reason, program))?;
    }
    if let Err(reason) = subject.source().name() {
        // A lookup that reads a record of an empty `taxdb.btd`, where NCBI crashes at the
        // sequence's load: the load's refusal, which fails the query batch that shows the title,
        // as for a sequence without parsed Seq-ids ([`null_mapped_refusal`]).
        if let Some(lookup) = subject.source().null_mapped() {
            return Err(null_mapped_refusal(lookup, program));
        }
        return Err(parsed_refusal(oid(), &format!("has {reason}"), program));
    }
    Ok(())
}

/// The refusal of a description line whose `-show_gis` GI NCBI never sets
/// (`ParsedSubject::description_gi_unset`, `description_line_refusal`).
const UNSET_DESCRIPTION_GI: &str = "has a Seq-align id by which NCBI BLAST+'s scope gets no Bioseq, whose outfmt 0 to 4 description line with -show_gis prints a GI that NCBI BLAST+ 2.17.0 never sets (a different number in each run)";

/// [`check_shown_parsed_subject`] of a subject whose load in the pairwise reports is `load`
/// (`HitLoads::load`): one whose load throws, or whose Bioseq the scope does not get
/// (`ParsedSubject::empty_handle`), shows only its Seq-align id and `Unknown` in its
/// description line (`ParsedSubject::thrown_description`), with no heading, so that nothing is
/// refused here. What its description line shows is refused only where a report prints that line
/// (`refuse_described_lines`).
pub(crate) fn check_pairwise_parsed(
    subject: &crate::report::db_subject::ParsedSubject,
    load: crate::report::db_subject::HitLoad,
    protein: bool,
    taxdb_found: bool,
    oid: impl Fn() -> crate::seqdb::Oid,
    program: &str,
) -> Result<()> {
    if load != crate::report::db_subject::HitLoad::Throws && !subject.empty_handle() {
        return check_shown_parsed_subject(subject, protein, taxdb_found, oid, program);
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:913-917
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:886-892
/// The reason of LOSAT's refusal of the outfmt 0 to 4 description line of the subject `subject`
/// whose load in the pairwise reports is `load` (`HitLoads::load`), `None` where LOSAT writes it
/// as NCBI: a description id longer than 65 bytes (`description_start`, or of a subject whose
/// load throws or whose Bioseq the scope does not get, `thrown_description`: NCBI's unsigned
/// length wraps and NCBI BLAST+ 2.17.0 pads the line with spaces without end; probe of the ID2a
/// review, `tests/db_search/ids/refuse.faa`), and the `-show_gis` GI of a subject whose Bioseq the
/// scope does not get, which NCBI never sets (`ParsedSubject::description_gi_unset`). The title of
/// a Bioseq that NCBI's data loader makes of another definition line than the Seq-align id's is
/// that line's, as LOSAT writes it (`ParsedSubject::target`, line RG-KB item 12 review 2).
pub(crate) fn description_line_refusal(
    subject: &crate::report::db_subject::ParsedSubject,
    load: crate::report::db_subject::HitLoad,
    protein: bool,
) -> Option<String> {
    let unloaded = load == crate::report::db_subject::HitLoad::Throws || subject.empty_handle();
    if unloaded && subject.description_gi_unset() {
        return Some(UNSET_DESCRIPTION_GI.to_owned());
    }
    let id_length = if unloaded {
        subject.thrown_description().0.len()
    } else if subject.description_may_throw() {
        subject.description_line(protein).0.len()
    } else {
        subject.description_start().len()
    };
    (id_length > 65).then(|| LONG_DESCRIPTION_ID.to_owned())
}

/// LOSAT's refusals of the outfmt 0 to 4 description lines that the reports of a call print
/// (`description_line_refusal`), before any byte of the report that is not NCBI's own prefix (a
/// program that writes its reports batch by batch asks at each batch, after the prolog and the
/// earlier batches, which NCBI writes as LOSAT does before it pads the line): for each query
/// `0..num_queries` whose final hit list (`reported`, by rank) holds a sequence with parsed Seq-ids
/// (`parsed`, by rank; `load_of` its load in the pairwise reports, `oid_of` its OID) whose line
/// LOSAT does not write as NCBI, the sequences whose description lines its report shows
/// (`described`, by rank: `pairwise::blastp_described_subjects`, the first `-num_descriptions`); a
/// sequence below `-num_descriptions` prints no line and is not refused (review 1 of line RG-KB
/// item 12, R1). Nothing is asked where no sequence has such a line. Nor of a sequence that no
/// report of the run loads (`load_of` gives `HitLoad::Unread`): the reports that the run makes
/// load each sequence whose description line they print (`HitLoads`, `PairwiseReads::subjects`),
/// and NCBI's application ends at a report's load that throws, so a sequence that only the reports
/// after it describe has no line (line RG-XT item X7-2h-U12, a twin of U10G's KNOWN 1; row
/// `db.runend.bp.lng.0`). The `-subject` records go
/// through the same refusals (`refuse_described_records`). `protein`: whether the lines are those
/// of a protein program's subjects (`description_line_refusal`); `program`: the name in the
/// refusal (the running application's, also where it runs another program's strategy).
#[allow(clippy::too_many_arguments)]
pub(crate) fn refuse_described_lines(
    num_queries: usize,
    reported: impl FnMut(usize) -> Vec<u32>,
    described: impl FnMut(usize) -> Result<Vec<u32>>,
    parsed: &[Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>],
    load_of: impl Fn(u32) -> crate::report::db_subject::HitLoad,
    oid_of: impl Fn(u32) -> crate::seqdb::Oid,
    protein: bool,
    program: &str,
) -> Result<()> {
    match described_refusal(num_queries, reported, described, parsed, load_of, protein)? {
        Some((rank, reason)) => Err(parsed_refusal(oid_of(rank), &reason, program)),
        None => Ok(()),
    }
}

/// `refuse_described_lines` of the `-subject` records of a run under `-parse_deflines`
/// (`records`, `db_subject::parsed_records`, by subject index: each is its own Bioseq), whose
/// refusal names the record (`ParsedSubject::record_refusal`); `reported` and `described` give
/// subject indexes. One owner with the database's sequences: a record whose description line no
/// report prints is not refused (review 2 of line RG-KB item 12, N2). `protein` and `program` as
/// `refuse_described_lines` reads them.
pub(crate) fn refuse_described_records(
    num_queries: usize,
    reported: impl FnMut(usize) -> Vec<u32>,
    described: impl FnMut(usize) -> Result<Vec<u32>>,
    records: &[Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>],
    protein: bool,
    program: &str,
) -> Result<()> {
    // A record that the reports show as one read without `-parse_deflines` has its local id there
    // (`ParsedSubject::shown_as_record`).
    let shown: Vec<_> = records
        .iter()
        .map(|record| record.clone().filter(|record| !record.shown_as_record()))
        .collect();
    let loaded = |_| crate::report::db_subject::HitLoad::Loaded;
    match described_refusal(num_queries, reported, described, &shown, loaded, protein)? {
        Some((index, reason)) => Err(shown[index as usize]
            .as_deref()
            .expect("a refused record has parsed ids")
            .record_refusal(&reason, program)),
        None => Ok(()),
    }
}

/// The first refused description line of `refuse_described_lines`: its rank and the reason.
fn described_refusal(
    num_queries: usize,
    mut reported: impl FnMut(usize) -> Vec<u32>,
    mut described: impl FnMut(usize) -> Result<Vec<u32>>,
    parsed: &[Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>],
    load_of: impl Fn(u32) -> crate::report::db_subject::HitLoad,
    protein: bool,
) -> Result<Option<(u32, String)>> {
    let refusals: std::collections::BTreeMap<u32, String> = parsed
        .iter()
        .enumerate()
        .filter_map(|(rank, subject)| {
            // Only a parsed subject's line is refused: the walk is asked of those alone.
            let subject = subject.as_deref()?;
            let rank = u32::try_from(rank).ok()?;
            let load = Some(load_of(rank))
                .filter(|&load| load != crate::report::db_subject::HitLoad::Unread)?;
            description_line_refusal(subject, load, protein).map(|reason| (rank, reason))
        })
        .collect();
    if refusals.is_empty() {
        return Ok(None);
    }
    for query in 0..num_queries {
        if !reported(query)
            .iter()
            .any(|rank| refusals.contains_key(rank))
        {
            continue;
        }
        for rank in described(query)? {
            if let Some(reason) = refusals.get(&rank) {
                return Ok(Some((rank, reason.clone())));
            }
        }
    }
    Ok(None)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:478-487 (cited at
// `report::db_subject::joined_in_reports`)
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:629-643
/// How a call's formats show the alignments of following hits whose Seq-align ids match as one hit:
/// with which alignment of the hit NCBI compares the next one (`check_joined_hits`). A call of
/// several formats may do both.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct JoinedHits {
    /// The pairwise reports (outfmt 0 to 4): with the one before it.
    pub(crate) by_previous: bool,
    /// The structured documents (outfmt 5 and 13 to 16) and the tables with `qcovs` or BLASTN's
    /// `qcovus` (`TabularNeeds::joins_subjects`): with the hit's first.
    pub(crate) by_first: bool,
}

impl JoinedHits {
    pub(crate) fn any(self) -> bool {
        self.by_previous || self.by_first
    }

    /// Of the formats of either of two calls.
    pub(crate) fn or(self, other: Self) -> Self {
        Self {
            by_previous: self.by_previous || other.by_previous,
            by_first: self.by_first || other.by_first,
        }
    }
}

/// What the reports of a run show of their reported database sequences, for LOSAT's refusals of
/// those with parsed Seq-ids (`check_reported_parsed`).
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct ParsedShown {
    /// The tabular formats whose fields read the sequence found by the subject's Seq-align id
    /// (`report::tabular::reads_subject`: the default fields, the subject's ids, titles,
    /// taxonomy, strand and length, the alignment's letters; `sseqid`,
    /// `ParsedSubject::tabular_ids`). A table of other fields (`6 qseqid evalue`) writes the same
    /// whatever that lookup finds.
    pub(crate) tabular: bool,
    /// Outfmt 0 (`check_shown_parsed_subject`).
    pub(crate) pairwise: bool,
    /// The structured documents, outfmt 5 and 13 to 16, which read the subject's Bioseq for its
    /// ids and title.
    pub(crate) structured: bool,
    /// The formats that show the alignments of following hits whose Seq-align ids match as one
    /// hit, outfmt 0 to 5 and 13 to 16, and the tabular formats that count their coverage as one,
    /// with `qcovs` or BLASTN's `qcovus` (`TabularNeeds::joins_subjects`; `check_joined_hits`). The
    /// coverage groups the Seq-aligns by their ids without reading a Bioseq
    /// (`CBlastFormatUtil::InsertSubjectScores`).
    pub(crate) joined: JoinedHits,
    /// SAM (outfmt 17), which names a subject by an id of its Bioseq (`ParsedSubject::sam_id`).
    pub(crate) sam: bool,
    /// The formats that write the subjects' taxids or their names: outfmt 13 to 16, the
    /// tabular `staxid`, `staxids` and the names, and the organism report (outfmt 18, whose
    /// spec sets no other field: it writes no rows, `report::tabular::writes_rows`;
    /// `ParsedSubject::fetched`).
    pub(crate) taxonomy: bool,
    /// The subject ids that the tabular formats print (`ParsedSubject::check_printed_word`).
    pub(crate) words: crate::report::tabular::PrintedIds,
    /// Whether the batches' prefetch reads the subjects by their Seq-align ids (that of the call's
    /// first format whose reports read them, [`FormatBatches::loads_index`]: outfmt 0, 5, 6, 7,
    /// 10, 17 and 20, with `PRE_FETCH_SEQS_LIMIT=2147483647` also the Seq-annots 8, 9 and 12,
    /// [`prefetches_subjects`]), unless `PRE_FETCH_SEQS_LIMIT` turns it off for every batch
    /// ([`prefetch_always_off`]). Where no report reads their Bioseqs (the
    /// Seq-annots, a table of fields that read nothing of the subject), what the prefetch
    /// cannot read as NCBI does is refused (`check_prefetched_parsed`) for a subject that a
    /// batch whose prefetch is on reports ([`BatchReads::shown`], [`BatchPrefetch`]:
    /// a batch whose Seq-aligns outnumber a positive limit reads nothing).
    pub(crate) prefetched: bool,
    /// What the reports read of a definition line besides the Seq-aligns ([`TitleReads`],
    /// [`check_reported_title`]; by default the batches' prefetch or a formatter).
    pub(crate) titles: TitleReads,
    /// What the tables read of a holder besides its record ([`HolderTables`]).
    pub(crate) holder_tables: HolderTables,
    /// Whether two of the formats read in different scopes over several query batches
    /// ([`FormatBatches::scopes_apart`]).
    pub(crate) scopes_apart: bool,
}

/// What a program's tables read of a holder besides its record (`ShownHolders::shown`), the one
/// decision for every program: `light_length`, a table that writes `slen` without another field
/// that reads the subject's Bioseq (`report::tabular::TabularSpec::light_length`: NCBI looks that
/// length up apart, by the Seq-align id), and `search_identities`, a table that prints identities
/// that the program counts on the search's letters (`report::tabular::prints_identities`):
/// TBLASTN's alone, whose tables without rows count them as the search did, and so count them
/// again on a holder's letters where they differ (`tblastn::database::ReportedSubjects::recounted`).
/// BLASTN's, BLASTX's and TBLASTX's tables count them on the rows of the letters that the reports
/// read, and BLASTP recounts them on the holder's letters
/// (`blastp::blast_engine::report_prep::HeldLetters`), as NCBI counts them on the holder's.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct HolderTables {
    /// A table writes the light `slen`.
    pub(crate) light_length: bool,
    /// A table prints identities counted on the search's letters.
    pub(crate) search_identities: bool,
    /// A table prints where an HSP lies on the subject (`sstart`, `send`, `sframe`, `frames`):
    /// TBLASTN's and TBLASTX's places of a holder of another length (`ShownHolders::check_length`).
    pub(crate) places: bool,
}

impl HolderTables {
    /// What two formats' tables read of a holder.
    pub(crate) fn or(self, other: Self) -> Self {
        Self {
            light_length: self.light_length || other.light_length,
            search_identities: self.search_identities || other.search_identities,
            places: self.places || other.places,
        }
    }

    /// What the tables `tables` of `program` read of a holder (each table's fields; `None`, the
    /// default fields).
    pub(crate) fn of<'t>(
        program: crate::blastinput::app::Program,
        tables: impl IntoIterator<Item = Option<&'t crate::report::tabular::TabularSpec>>,
    ) -> Self {
        let counts_search = program == crate::blastinput::app::Program::Tblastn;
        tables
            .into_iter()
            .fold(Self::default(), |reads, spec| Self {
                light_length: reads.light_length
                    || spec.is_some_and(crate::report::tabular::TabularSpec::light_length),
                search_identities: reads.search_identities
                    || (counts_search && crate::report::tabular::prints_identities(spec)),
                places: reads.places
                    || spec.is_none_or(|spec| {
                        use crate::report::tabular::TabularField;
                        spec.has_any(&[
                            TabularField::SubjectStart,
                            TabularField::SubjectEnd,
                            TabularField::SubjectFrame,
                            TabularField::Frames,
                        ])
                    }),
            })
    }
}

/// The length that a holder must have for a program's rows to be NCBI's
/// (`ShownHolders::check_length`): the one rule of every program.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum HolderLength {
    /// Any: the rows read the holder's letters to its end and NCBI's gaps past it
    /// (`report::row_letters::shown_subject_row`: BLASTN's `pairwise::context_rows_into`,
    /// BLASTP's `report_prep::HeldLetters`, BLASTX's rows by `shown_subject_letter`).
    Any,
    /// Any where the rows read the holder within its end: NCBI translates the holder's letters
    /// at the Seq-align's coordinates (the subject's) and numbers the minus frames by the
    /// holder's length (TBLASTN, TBLASTX; `ShownHolders::check_length`).
    Subject,
}

impl HolderLength {
    /// The rule of `program`.
    fn of(program: crate::blastinput::app::Program) -> Self {
        use crate::blastinput::app::Program;
        match program {
            Program::Blastn | Program::Blastp | Program::Blastx => HolderLength::Any,
            Program::Tblastn | Program::Tblastx => HolderLength::Subject,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1773-1783
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3289-3300
// The prefetch (`LoadSequencesToScope`'s `GetBioseqHandles`) asks the scope only for the ids it
// has resolved, which it gets back as they were resolved, and the data loader for the others by
// their own ids; the data source's weak match (data_source.cpp:1439-1471) looks only among the
// blobs that the loader gives for that id. So the weak matches of
// `CDataSource_ScopeInfo::x_GetSeqMatch` (scope_info.cpp:865-882) come from the formatters' (and
// psiblast's PSSM's) own reads where the batch's prefetch is off. A later batch can get them back
// only where the scope is kept: psiblast's rounds of one query, and outfmt 5. Probe w0 of line
// DBID weakbatch (`blastdb-ids-20261021/R/weakbatch/w0/run_w0.sh`): a batch of 2 Seq-aligns under
// limit 2 shows each subject, the next batch of 4 shows `sp|P00001.1|NAME_B` for `sp||NAME_B`;
// outfmt 5 with the batches before kept, and a batch of 252 subjects, which the prefetch resolves
// 100 at a time, show each subject. `report::db_subject::ScopeWalk::bulk` resolves the prefetch's
// ids without the scope's index, and its `load` the formatters' reads with it.
impl ParsedShown {
    /// What the reports show of a subject that the batches' prefetch reads only where `read` (a
    /// batch that reports it prefetches; [`BatchReads::shown`]).
    pub(crate) fn of_batches(self, read: bool) -> Self {
        Self {
            prefetched: self.prefetched && read,
            ..self
        }
    }

    /// Whether a report reads the subject's Bioseq, which NCBI's formatters find by its
    /// Seq-align id (`ParsedSubject::fetched`); the Seq-annots, the archive and the tables of
    /// fields that read nothing of the subject write the Seq-align id or nothing of it.
    pub(crate) fn reads_bioseq(self) -> bool {
        self.tabular || self.pairwise || self.structured || self.sam || self.taxonomy
    }

    /// What the reports that read the subject's Bioseq write of it
    /// (`report::db_subject::BioseqReads`): the taxids, which the organism report also reads.
    pub(crate) fn bioseq_reads(self) -> crate::report::db_subject::BioseqReads {
        crate::report::db_subject::BioseqReads {
            taxonomy: self.taxonomy,
        }
    }

    /// Whether NCBI's scope resolves the subject's Seq-align id: a report reads its Bioseq
    /// (`reads_bioseq`), or the batches' prefetch loads it (`prefetched`), whose texts (the
    /// taxonomy database's lookups, the warnings and errors of the load) are those of the record
    /// that the scope finds. Where a query of the batch holds the id, the scope finds the query
    /// (`refuse_id_of_a_query`); the Seq-annots, the archive and a table of fields that read
    /// nothing of the subject, without the prefetch, write the Seq-align id alone.
    pub(crate) fn resolves_subject(self) -> bool {
        self.reads_bioseq() || self.prefetched
    }
}

/// LOSAT's refusals of the reported database sequence `ordinal` with parsed Seq-ids `subject` in
/// the reports `shown` (`protein` for a protein database; `taxdb_found`: `SeqDb::taxdb_found`),
/// as BLASTX's (`blastx::database::ReportedSubjects::for_batch`): a title with a byte outside
/// ' ' ..= '~' that the reports read besides the Seq-aligns (`check_reported_title`), a sequence that NCBI's
/// formatters do not find by its Seq-align id, an outfmt 0 description or heading that LOSAT
/// does not write as NCBI (`check_shown_parsed_subject`), a tabular id that it does not
/// write as NCBI (`ParsedSubject::tabular_ids`), and where only the prefetch reads the subject
/// (`shown.prefetched`), what it cannot read as NCBI does (`check_prefetched_parsed`). `db` is
/// the subject's database; `load`, what the reports do at the subject's `Hit`
/// (`report::db_subject::HitLoads`, the one answer: its `Hit` throws, or no report loads it,
/// `ParsedSubject::fetched`); `lookups`, the run's lookups that the batch's loads meet
/// ([`PrefetchLookups`]), and `answers`, what each batch's prefetch gave for the subject
/// (`report::db_subject::HitLoads::prefetched_batches`): where `load` is another sequence, the
/// prefetch check runs for each batch's another sequence with that batch's lookups
/// ([`PrefetchLookups::each_shown`]; RG-D pf-batch D2).
#[allow(clippy::too_many_arguments)]
pub(crate) fn check_reported_parsed(
    db: &SeqDb,
    subject: &crate::report::db_subject::ParsedSubject,
    shown: ParsedShown,
    load: crate::report::db_subject::HitLoad,
    protein: bool,
    taxdb_found: bool,
    (ordinal, lookups, answers): (
        u32,
        PrefetchLookups<'_>,
        &[crate::report::db_subject::PrefetchAnswer],
    ),
    seen_by_scope: bool,
    program: &str,
) -> Result<()> {
    check_reported_title(
        db,
        ordinal,
        subject.replaced_title_bytes(),
        shown.titles,
        program,
    )?;
    if shown.resolves_subject() {
        check_loaded_title(db, subject, load, seen_by_scope, program)?;
    }
    if shown.reads_bioseq() {
        subject
            .fetched_with_scope(shown.bioseq_reads(), load, seen_by_scope)
            .map_err(|reason| parsed_refusal(db.oid(ordinal), &reason, program))?;
    } else if shown.prefetched {
        // A holder's record is loaded (`report::shown_bioseq::Written::load`): its answers are
        // the subject's, not the record's.
        let answers = match load {
            crate::report::db_subject::HitLoad::Shown(_) => answers,
            _ => &[],
        };
        lookups.each_shown(answers, |answer, lookups| {
            check_prefetched_parsed(
                db,
                subject,
                answer.unwrap_or(load),
                (ordinal, lookups),
                seen_by_scope,
                program,
            )
        })?;
    }
    if shown.pairwise {
        check_pairwise_parsed(
            subject,
            load,
            protein,
            taxdb_found,
            || db.oid(ordinal),
            program,
        )?;
    }
    if shown.tabular {
        subject
            .check_tabular_ids(protein)
            .and_then(|()| subject.check_printed_word(protein, shown.words))
            .map_err(|problem| {
                parsed_refusal(db.oid(ordinal), &format!("has {problem}"), program)
            })?;
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1305-1470 (cited at
// `report::db_subject::ParsedSubject::shown_by`: the holder's Bioseq)
/// The Bioseqs of other sequences that the record writers write for subjects whose loads give
/// them (`HitLoads::written_holder`, `report::shown_bioseq::ShownBioseq`), one producer for every
/// program: each program puts the record, length and letters in the subject's place of its
/// reported subjects, and checks the record as its own (`check_reported_parsed` of the holder).
/// LOSAT refuses a subject whose holder it does not write as NCBI (`ShownHolders::shown`).
pub(crate) struct ShownHolders<'d> {
    db: &'d SeqDb,
    /// The program whose rows read the holders (`HolderLength`), of a protein database for BLASTP
    /// and BLASTX.
    rows: crate::blastinput::app::Program,
    program: &'d str,
    /// The run's reports as line RG item X7 sorts them (`None`: not given, BLASTX's), which
    /// compare the holder's record with the subject's own (`FoundWriters::held_effect`).
    writers: Option<&'d crate::report::query_bioseq::FoundWriters<'d>>,
    /// The texts of the taxonomy database's lookups (`LookupTexts`), read at the first holder.
    texts: std::sync::OnceLock<LookupTexts>,
    /// The run's lookups that the loads of the holders meet ([`PrefetchLookups`]).
    lookups: PrefetchLookups<'d>,
}

impl<'d> ShownHolders<'d> {
    /// The holders of the reported subjects of `db` for the reports of `rows` (`writers`, as line
    /// RG item X7 sorts them), with the refusals of `program` (its name: `psiblast` for BLASTP's),
    /// whose loads meet the run's lookups `lookups`.
    pub(crate) fn new(
        db: &'d SeqDb,
        (rows, writers): (
            crate::blastinput::app::Program,
            Option<&'d crate::report::query_bioseq::FoundWriters<'d>>,
        ),
        program: &'d str,
        lookups: PrefetchLookups<'d>,
    ) -> Self {
        Self {
            db,
            rows,
            program,
            writers,
            texts: std::sync::OnceLock::new(),
            lookups,
        }
    }

    /// Whether the database holds proteins (BLASTP's and BLASTX's).
    fn protein(&self) -> bool {
        use crate::blastinput::app::Program;
        matches!(self.rows, Program::Blastp | Program::Blastx)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2935-2969
    /// Whether every sequence that NCBI's light lookup of the length of the subject `ordinal`
    /// (`subject`) by its Seq-align id may give, in a batch without the prefetch
    /// (`HitLoads::read_alone`: one that the run loaded, or the subject's own), has the subject's
    /// length ([`HeaderReader::id_holders`]): the length is then the same whichever the run
    /// loaded (review 1 of line DBID hr2c3, nit 4). `false` where LOSAT cannot list them or read
    /// a length.
    fn one_length_for_id(
        &self,
        ordinal: u32,
        subject: &crate::report::db_subject::ParsedSubject,
    ) -> bool {
        let length = |ordinal: u32| {
            if self.protein() {
                self.db
                    .protein_length(ordinal)
                    .map(|length| length as usize)
            } else {
                self.db.nucleotide_length(ordinal)
            }
        };
        let Ok(own) = length(ordinal) else {
            return false;
        };
        HeaderReader::new(self.db, false)
            .id_holders(subject)
            .is_some_and(|oids| {
                oids.into_iter()
                    .all(|oid| length(self.db.ordinal_of(oid)).is_ok_and(|other| other == own))
            })
    }

    /// The Bioseq that the record writers write for the subject `key` of `loads` (`ordinal`, with
    /// the record `subject`) where its loads give another sequence's (`HitLoads::written_holder`),
    /// in the scope whose answers `loads` gives (`HitLoads::in_report`: BLASTP's and TBLASTN's
    /// checks, one record per scope of their call's walk, line DBID hlb; `HitLoads::merged`: the
    /// call's record, the one scope of the other programs' calls):
    /// that sequence's record as the reports read it (`holder_record`, by its ordinal id: also
    /// where an earlier query batch or call reported it), loaded by its line, with its length
    /// (the program's rule, `HolderLength`). `tables`: what the tables read of
    /// a holder besides its record ([`HolderTables`]; NCBI looks the light `slen` up apart, by the
    /// Seq-align id: the holder's length where the batch's prefetch gave it,
    /// `HitLoads::read_alone`). `None` where the loads give the subject itself, and where the
    /// scope of every query of the call that reports the subject finds a query for its Seq-align
    /// id (`finds.every`, `ScopeFinds`): NCBI's scope then gives that query's Bioseq before its
    /// data loader is asked, so the writers write the query's record or LOSAT refuses it as for
    /// any subject
    /// (`report::query_bioseq`; BLASTP, BLASTN, TBLASTN and TBLASTX, probe L-a of line DBID
    /// hr-2a, by a `-parse_deflines` id or a generated id). BLASTX passes none: it notes its
    /// scopes' queries after its holders (`blastx::database::ReportedSubjects::refuse_ids_of_queries`),
    /// its writers then write the query's record for each query whose scope finds the subject
    /// (`ReportedSubjects::seen_of`), as NCBI's BLASTX does too (review 2 of phase B, L1: `slen`
    /// the nucleotide query's length, `stitle` `N/A`), and LOSAT also checks the holder, which can
    /// refuse a subject though NCBI never reads it; a generated id refuses every BLASTX table
    /// (`report::query_bioseq::FoundWriters::generated_effect`). LOSAT's
    /// refusals: a database with a positive list (its Seq-aligns' `use_this_seqid`), a header read
    /// with a UTF8String or a taxonomy database whose texts of NCBI's load of the holder can differ
    /// from those of LOSAT's prefetch load of the subject (`PrefetchLookups::load_differs`, the
    /// shared check's question, with the run's lookups `lookups`), a subject that the scope of some query
    /// of the call that reports it finds by a generated id and that of another does not
    /// (`finds.generated`: NCBI writes the found query's record, which `check` lets through only
    /// as the subject's own, in the first's batch and the holder's in the other's) where a report
    /// writes a value that differs between the two records (`held_apart`; every such subject
    /// where the writers are not given; line DBID hr-2a, review 3 of phase B, M1: rows
    /// `db.hr2.*.gmi3.*`), a holder that the scope
    /// of a query of `queries` finds (NCBI's data
    /// loader may not load it), a subject for whose id outfmt 5's scope kept another
    /// sequence than the query that it finds (`HitLoads::kept_instead`, asked before every other
    /// answer), the lines of `holder_lines`, the light `slen` that a report of a batch without the
    /// prefetch reads where the sequences that may hold the Seq-align id
    /// differ in length (`one_length_for_id`), a holder of a length that the program's rows do not
    /// write as NCBI (`HolderLength`), a holder whose own Seq-align id is the subject's in other
    /// letter case (`differs_in_case_only`),
    /// a subject whose Bioseq is another row's of a query's section in outfmt 1 to 4
    /// (`HitLoads::anchored_row`), and a subject whose description line in a pairwise report writes
    /// the title of a Bioseq that LOSAT does not know (`HitLoads::described_line`; where it knows
    /// it, the record writes that line's title, `ShownBioseq::described_by`; where the load there
    /// threw, the line writes the subject's Seq-align id and `Unknown`, refused as such a line,
    /// `description_line_refusal`). Those about another sequence's record (the positive list, the
    /// UTF8String, the taxonomy texts, a generated id) are not asked where the holder is the
    /// subject's own record, whose blob the batch's prefetch reads without a lookup
    /// ([`PrefetchSubject::own_load`]; BLASTX gives the prefetch the record itself).
    pub(crate) fn shown(
        &self,
        loads: crate::report::db_subject::ScopeLoads<'_>,
        key: usize,
        (ordinal, subject): (u32, &crate::report::db_subject::ParsedSubject),
        (tables, finds): (HolderTables, crate::report::query_bioseq::ScopeFinds),
        queries: crate::report::query_bioseq::FoundFrom<'_>,
    ) -> Result<Option<crate::report::shown_bioseq::ShownBioseq>> {
        // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1769-1785
        // Outfmt 5's scope kept another sequence for the id of a subject that it finds as a query.
        if let Some(holder) = loads.loads().kept_instead(key) {
            return Err(shown_holder_refusal(
                self.db.oid(ordinal),
                subject,
                holder,
                HOLDER_BEFORE_OWN_QUERY,
                self.program,
            ));
        }
        let Some((holder, line)) = loads.written_holder(key) else {
            return Ok(None);
        };
        if finds.every {
            return Ok(None);
        }
        // The loader holds that sequence's blob for the id, but no Bioseq that the scope finds by it:
        // an empty handle. Every check of the holder's load is made for it too: NCBI loads that
        // blob, whose load writes and counts what any load of it does.
        let empty = line == crate::report::db_subject::NO_BIOSEQ as usize;
        let refuse = |why: &str| {
            let oid = self.db.oid(ordinal);
            if empty {
                let reason = format!(
                    "has the Seq-align id {}, {}: LOSAT does not write its reports {why}",
                    String::from_utf8_lossy(&subject.alignment_fasta()),
                    crate::report::db_subject::registered_cause(holder)
                );
                return parsed_refusal(oid, &reason, self.program);
            }
            shown_holder_refusal(oid, subject, holder, why, self.program)
        };
        // The subject's own record, which an earlier load of the run holds where its lookup alone
        // would leave the handle empty (`ScopeWalk::answer`): it is checked as a subject's own
        // (`HitLoad::Placed`). What another sequence's record would change (its Seq-ids under a
        // positive list, the values where a generated id finds a query, the texts of its load) is
        // not asked of it: NCBI loads its own blob without the lookup, and so does LOSAT's
        // prefetch (`PrefetchSubject::own_load`; BLASTX gives the prefetch the record itself), so
        // no text of the sequence that the lookup gives is written there; the subject for whose id
        // it was loaded is checked with this record as its holder. In a batch without the prefetch,
        // BLASTP, psiblast, BLASTN, TBLASTN and TBLASTX still read by the lookup and can write a
        // text of that sequence, which NCBI does not (over a damaged taxonomy database, or the
        // warning 803.10 where the title of that sequence is a UTF8String; open).
        let own = holder.ordinal() == ordinal;
        let record = self.holder_record(holder)?;
        let bioseq = if empty {
            let length = match (subject.given_length(), subject.load_reads_other()) {
                (Some(length), _) => Some(length),
                (None, _) if !subject.lookup_gives_sequence() => None,
                (None, other) => {
                    let looked_up = other.map_or(ordinal, |(other, _)| other.ordinal());
                    crate::report::query_bioseq::found_length(self.db, looked_up)
                }
            };
            let Some(length) = length else {
                return Err(refuse("where the lookup of that id gives no length"));
            };
            crate::report::shown_bioseq::ShownBioseq::empty(
                subject,
                self.db.sequence(ordinal),
                (holder, length),
            )
        } else {
            crate::report::shown_bioseq::ShownBioseq::new(&record, holder, line, subject)
                .map_err(|reason| parsed_refusal(self.db.oid(ordinal), &reason, self.program))?
        };
        if !own && self.db.has_positive_list() {
            return Err(refuse(
                "under a positive list (the Seq-aligns' use_this_seqid)",
            ));
        }
        // Some reporting queries' scopes find the subject by a generated id (`lcl|Query_N`) and
        // others do not: NCBI writes the query's record in the batches of the first and the
        // holder's in the others, LOSAT one record per subject and call (line DBID hr-2a, review
        // 2 of phase B, H1; review 3, M1: the holder's where the two write alike).
        if !own && finds.generated && (empty || self.held_apart(subject, &bioseq, ordinal)?) {
            return Err(refuse(
                "where the scope of a query that reports the subject finds its Seq-align id as a generated query id and that of another does not, and a report writes a value of that record that differs from the subject's own (NCBI writes that query's record in the first query's batch)",
            ));
        }
        if queries.finds(holder.ordinal()) {
            return Err(refuse(HOLDER_FOUND_BY_QUERY));
        }
        if !own && (subject.header_utf8() || record.header_utf8()) {
            return Err(refuse(
                "where a header holds a UTF8String (NCBI posts its warning at the load that reads it)",
            ));
        }
        let texts = *self.texts.get_or_init(|| LookupTexts::of(self.db));
        // LOSAT's prefetch writes the texts of its own load of the subject, which can be another
        // sequence's or nothing (`prefetch_load`; review 1 of RG-D bp-taxgate, H1), NCBI's those
        // of the holder's: the shared check's question (line DBID item pcnc, review of session
        // 5, F1: no text where no taxonomy database is found).
        let set = self
            .db
            .defline_set(holder.ordinal())
            .map_err(|error| database_error(error, self.program))?;
        // The written holder's texts against the lookups before each batch's prefetch that gave
        // another sequence for the subject (RG-D pf-batch D2).
        self.lookups
            .each_shown(loads.loads().prefetched_batches(key), |_, lookups| {
                if !own && lookups.load_differs(
                    self.db,
                    texts,
                    (ordinal, subject),
                    (holder.ordinal(), &set),
                    self.program,
                )? {
                    return Err(refuse(
                        "where the taxonomy database writes texts at its lookups (the holder's load writes them)",
                    ));
                }
                Ok(())
            })?;
        if let Some(why) = self.holder_lines(loads, key, (&set, line), subject.alignment_id()) {
            return Err(refuse(why));
        }
        if tables.light_length && loads.read_alone(key) && !self.one_length_for_id(ordinal, subject)
        {
            return Err(refuse(
                "in a table that writes slen without another field of the subject where a batch's prefetch is off (NCBI looks that length up apart, by the Seq-align id, among the sequences that the batch has loaded, and the sequences that may hold that id are not all as long as the subject)",
            ));
        }
        if differs_in_case_only(
            &subject.alignment_fasta(),
            std::slice::from_ref(record.alignment_id()),
        ) {
            return Err(refuse(
                "where its Seq-align id differs from this one in letter case only (NCBI takes the two for one handle, whose spelling decides the sequence that its places give)",
            ));
        }
        if loads.anchored_row(key) == Some(None) {
            return Err(refuse(
                "in outfmt 1 to 4 where that Bioseq is another row's of a query's section, whose rows LOSAT does not merge as NCBI does",
            ));
        }
        use crate::report::db_subject::Described;
        let bioseq = match loads.described_line(key) {
            None => bioseq,
            Some(Some(Described::Line(line))) => bioseq
                .described_by(line as usize)
                .map_err(|reason| parsed_refusal(self.db.oid(ordinal), &reason, self.program))?,
            // The description line writes the subject's Seq-align id and `Unknown`
            // (`HitLoads::describes_thrown`), refused as a thrown load's line is.
            Some(Some(Described::Thrown)) => {
                let thrown = crate::report::db_subject::HitLoad::Throws;
                if let Some(reason) = description_line_refusal(subject, thrown, self.protein()) {
                    return Err(parsed_refusal(self.db.oid(ordinal), &reason, self.program));
                }
                bioseq
            }
            Some(None) => {
                return Err(refuse(
                    "in a pairwise report whose description line looks its title up again by its display id, where LOSAT does not know the Bioseq that NCBI's places give for that id",
                ))
            }
        };
        Ok(Some(bioseq))
    }

    /// Whether a report of the run writes a value that differs between the holder's record
    /// `bioseq` and the subject's own `subject` (`ordinal`; `records_apart`). `true` where the
    /// writers are not given.
    fn held_apart(
        &self,
        subject: &crate::report::db_subject::ParsedSubject,
        bioseq: &crate::report::shown_bioseq::ShownBioseq,
        ordinal: u32,
    ) -> Result<bool> {
        let Some(writers) = self.writers else {
            return Ok(true);
        };
        let held = (&*bioseq.record, bioseq.ordinal());
        self.records_apart(writers, (subject, ordinal), held)
    }

    /// Whether a report of `writers` writes a value that differs between the records `own` and
    /// `held`, each with the ordinal id of the sequence whose letters it reads, in one database
    /// sequence's place: `FoundWriters::held_effect`, with how the letters compare (the lengths;
    /// the letters, read where a report shows them, `same_letters`). Under a positive list the
    /// organism report counts as apart (it reads the Seq-aligns' `use_this_seqid`).
    fn records_apart(
        &self,
        writers: &crate::report::query_bioseq::FoundWriters<'_>,
        (own, ordinal): (&crate::report::db_subject::ParsedSubject, u32),
        (held, holder): (&crate::report::db_subject::ParsedSubject, u32),
    ) -> Result<bool> {
        use crate::report::query_bioseq::{found_length, FoundMatch};
        let length = found_length(self.db, holder).is_some_and(|held_length| {
            found_length(self.db, ordinal).is_some_and(|length| length == held_length)
        });
        let letters = writers.needs_found_letters(1);
        let found = FoundMatch {
            length,
            aligned: length && letters && self.same_letters(ordinal, holder)?,
            unstraddled: length,
        };
        let taxdb = self.db.taxdb_found();
        Ok(writers
            .held_effect(
                (own, held),
                (self.protein(), taxdb, true, true),
                self.db.has_positive_list(),
                &|| found,
            )
            .is_some())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// The loads `loads` of a call's reports (by ordinal id; `parsed` gives the subject of one)
    /// with one record for each subject that all of its query batches' reports write, in a program
    /// that writes one record of a subject for a call (BLASTN, TBLASTX). NCBI's formatter empties
    /// its scope after each batch, so the loads of two batches can give two sequences for one
    /// Seq-align id, in an order that LOSAT may not know (`HitLoads::unsettled`): where no report
    /// writes any sequence that may hold the id apart from another (`one_record_for_id`), one
    /// record is taken, whose bytes are every other's.
    pub(crate) fn settled<'p>(
        &self,
        mut loads: crate::report::db_subject::HitLoads,
        parsed: impl Fn(usize) -> Option<&'p crate::report::db_subject::ParsedSubject>,
    ) -> crate::report::db_subject::HitLoads {
        let unsettled = loads.unsettled();
        let writers = (self.writers).filter(|writers| !writers.writes_records_apart());
        let Some(writers) = writers.filter(|_| !unsettled.is_empty()) else {
            return loads;
        };
        let headers = HeaderReader::new(self.db, false);
        for key in unsettled {
            let (Ok(ordinal), Some(record)) = (u32::try_from(key), parsed(key)) else {
                continue;
            };
            if self
                .one_record_for_id(&headers, writers, (ordinal, record))
                .unwrap_or(false)
            {
                loads.settle(key);
            }
        }
        loads
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-939
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
    /// Whether the reports `writers` surely write the same bytes whichever answer NCBI's scope and
    /// its data loader give for the Seq-align id of the subject `ordinal` (`subject`) in the run's
    /// batches. Each load gives a Bioseq: the lookup's ([`scope_bioseq`]), and that of each
    /// sequence that may hold the id (`HeaderReader::id_holders`, the subject itself among them)
    /// where the loader asks for its blob by the id ([`other_bioseq`]). And each definition line
    /// of those sequences by which the scope may hold them for the id ([`AnsweringLines`]: a blob
    /// loaded for another id of the sequence is built from that id's line) writes as the subject's
    /// own record (`records_apart`). No load writes a text of its own (`LookupTexts`, a header's
    /// UTF8String), and no line spells the id in another letter case. `false` where LOSAT cannot
    /// tell; an error where a read fails.
    fn one_record_for_id(
        &self,
        headers: &HeaderReader<'_>,
        writers: &crate::report::query_bioseq::FoundWriters<'_>,
        (ordinal, subject): (u32, &crate::report::db_subject::ParsedSubject),
    ) -> Result<bool> {
        use crate::seqid::relation::LoadedFind;
        let texts = *self.texts.get_or_init(|| LookupTexts::of(self.db));
        if texts.any()
            || subject.header_utf8()
            || subject.lookup_throws().is_some()
            || !scope_bioseq(self.db, ordinal, subject, self.program)?.bioseq
        {
            return Ok(false);
        }
        let Some(holders) = headers.id_holders(subject) else {
            return Ok(false);
        };
        // Each once: a sequence that the lookup gives may match the id weakly too.
        let mut holders: Vec<u32> = (holders.into_iter())
            .map(|oid| self.db.ordinal_of(oid))
            .collect();
        holders.sort_unstable();
        holders.dedup();
        if !holders.contains(&ordinal) {
            return Ok(false);
        }
        let answering = AnsweringLines::of(subject);
        let fasta = subject.alignment_fasta();
        for holder in holders {
            let record = sequence_record(self.db, holder, self.program)?;
            let set = record.defline_set();
            let loaded = other_bioseq(set, holder, subject)
                .is_some_and(|read| read.bioseq == LoadedFind::Found);
            if !loaded || record.header_utf8() {
                return Ok(false);
            }
            let own = (holder == ordinal).then(|| set.bioseq_defline(&subject.loader_id()));
            for line in answering.lines(set) {
                if differs_in_case_only(&fasta, &set.deflines[line].ids) {
                    return Ok(false);
                }
                if own == Some(Some(line)) {
                    continue;
                }
                let held =
                    crate::report::db_subject::ParsedSubject::shown_by(&record, line, subject)
                        .map_err(|reason| {
                            parsed_refusal(self.db.oid(ordinal), &reason, self.program)
                        })?;
                if self.records_apart(writers, (subject, ordinal), (&held, holder))? {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// The record of the holder `holder` as the reports read a reported sequence
    /// (`database_record`), read by its ordinal id: every program writes this one, whichever
    /// query batch or call of the run reported the holder (the scope and the loader keep it). Its
    /// own lookup is not made (`ParsedSubject::shown_by` takes the places' answer).
    fn holder_record(
        &self,
        holder: crate::seqdb::DbSequence,
    ) -> Result<crate::report::db_subject::ParsedSubject> {
        sequence_record(self.db, holder.ordinal(), self.program)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1359
    // (cited at `DeflineSet::bioseq_defline`: a load of the holder's blob for the Seq-align id
    // reads its Bioseq with that id as the target, and stops where no line holds it)
    /// Why LOSAT does not write the record of the holder with the definition lines `set`, loaded
    /// by its line `line`, for the subject `key` of `loads` whose Seq-align id is `target`: a
    /// load of its blob for that id by the
    /// loader (`HitLoads::loaded_for_id`; not the scope's weak match, `ShownBy::Weak`) where
    /// none of its lines holds it (`DeflineSet::bioseq_defline`: NCBI stops there; row
    /// `db.id.blastp.look.held.pdb.6.reject`, `pdb|1abc|A` for `pdb|1ABC|A`), and a line that
    /// holds it only as an id of another type of the same accession (`seqid::relation::matches`,
    /// `CSeq_id::Match`, across GenBank, EMBL, DDBJ and the others it takes together: NCBI then
    /// names the Bioseq's id in the Seq-align id's form, which LOSAT does not follow; rows
    /// `db.hr1.bp.lru*.6t`). `None` where neither holds.
    fn holder_lines(
        &self,
        loads: crate::report::db_subject::ScopeLoads<'_>,
        key: usize,
        (set, line): (&crate::seqid::DeflineSet, usize),
        target: &crate::seqid::ParsedSeqId,
    ) -> Option<&'static str> {
        use crate::report::db_subject::{HitLoad, ShownBy};
        let weak = matches!(loads.load(key), HitLoad::Shown(shown) if shown.by() == ShownBy::Weak);
        // Only a holder whose blob the loader loaded by the id is read with it as the target; one
        // that the scope's places held before (review 4's `zq` family: a `ref|` line for an
        // `emb|` id; review 3's `plZ`: `pdb|1ABC|A` for `pdb|1abc|A`) is not, and NCBI writes it.
        if !weak && loads.loaded_for_id(key) && set.bioseq_defline(target).is_none() {
            return Some(
                "where its definition lines do not hold the Seq-align id (NCBI BLAST+ 2.17.0 stops where it loads that sequence for the id: oid headers do not contain target gi/seq_id)",
            );
        }
        let held = |same: bool| {
            set.deflines.get(line).is_some_and(|defline| {
                defline.ids.iter().any(|id| {
                    crate::seqid::relation::matches(id, target)
                        && (id.alternative() == target.alternative()) == same
                })
            })
        };
        if !held(true) && held(false) {
            return Some(
                "where its line holds the Seq-align id as an id of another type of the same accession (NCBI then names the Bioseq's id in the Seq-align id's form)",
            );
        }
        None
    }

    /// Whether the sequences `ordinal` and `other` have the same letters (TBLASTN's pairwise
    /// reports and its tables that print identities without rows count a holder's identities
    /// again where they differ, `tblastn::database::ReportedSubjects::recounted`): the same
    /// length and the same letters as NCBI's data loader gives them. Of a nucleotide whose last
    /// slices read past ambiguity data shorter than their count, the reports read only the bases
    /// before them (`NucleotideAmbiguity::loader_readable`; a read past them is the error of the
    /// read, `check_holder_read`, each program's traceback), so the letters compared are those
    /// both sequences give there.
    pub(crate) fn same_letters(&self, ordinal: u32, other: u32) -> Result<bool> {
        if self.protein() {
            let letters = |ordinal: u32| {
                self.db
                    .x_read_sequence_pooled(ordinal)
                    .map(|block| block.protein(0).to_vec())
                    .map_err(|error| database_error(error, self.program))
            };
            return Ok(letters(ordinal)? == letters(other)?);
        }
        let ambiguity = |ordinal: u32| {
            self.db
                .nucleotide_ambiguity(ordinal, crate::seqdb::RebuildDna::Na8)
                .map_err(|error| database_error(error, self.program))
        };
        let (ambiguity, other_ambiguity) = (ambiguity(ordinal)?, ambiguity(other)?);
        if ambiguity.length() != other_ambiguity.length() {
            return Ok(false);
        }
        let readable = ambiguity
            .loader_readable()
            .min(other_ambiguity.loader_readable());
        if readable == 0 {
            return Ok(true);
        }
        let letters = |ordinal: u32, ambiguity| {
            self.db
                .loader_iupac_range_with(ordinal, 0, readable, ambiguity)
                .map_err(|error| database_error(error, self.program))
        };
        Ok(letters(ordinal, &ambiguity)? == letters(other, &other_ambiguity)?)
    }
}

impl<'d> ShownHolders<'d> {
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:283-299, :893-899
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1079-1083
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1233-1244
    /// LOSAT's refusal where the holder `bioseq` that `shown` gave for the subject `ordinal`
    /// (`subject`) is not as long as the subject, by the program's rule (`HolderLength`): NCBI's
    /// rows read the holder's letters at the Seq-align's coordinates (the subject's), its frames
    /// number the minus strand by the holder's length and `slen` is the holder's (review 2 of
    /// line DBID hr-2a, L1; survey hr2cs, class B), which TBLASTN's and TBLASTX's reports write
    /// (`PackedNucleotide::placed`: the holder's letters at the subject's places) where every
    /// aligned range ends within the holder, or no report reads the letters or the places
    /// (`reads_letters`, `tables`: the tables' identities, coordinates and frames). `reach` gives
    /// the highest base (from 1) of the subject's aligned ranges in a subject of the length it is
    /// given (the subject's), read only where the lengths differ and a report reads them. Past
    /// the holder's end NCBI clips the rows' segments there and fills them with gaps, which stops
    /// its TBLASTX tables and TBLASTN plus-strand tables (exit 255), posts its exception in the
    /// XML family and writes rows of letters and gaps on TBLASTN's minus strand: LOSAT refuses
    /// these.
    pub(crate) fn check_length(
        &self,
        (ordinal, subject): (u32, &crate::report::db_subject::ParsedSubject),
        bioseq: &crate::report::shown_bioseq::ShownBioseq,
        reach: impl FnOnce(usize) -> Result<usize>,
        (reads_letters, tables): (bool, HolderTables),
    ) -> Result<()> {
        if HolderLength::of(self.rows) == HolderLength::Any {
            return Ok(());
        }
        let holder = bioseq.source;
        let length = self
            .db
            .nucleotide_length(holder.ordinal())
            .map_err(|error| database_error(error, self.program))?;
        let subject_length = x_nucleotide_length(self.db, ordinal, self.program)?;
        let reads = reads_letters || tables.places || tables.search_identities;
        if subject_length == length || !reads {
            return Ok(());
        }
        if reach(subject_length)? <= length {
            return Ok(());
        }
        Err(shown_holder_refusal(
            self.db.oid(ordinal),
            subject,
            holder,
            &format!(
                "where that sequence ({length} letters) is not as long as the subject ({subject_length}) and an aligned range passes its end: NCBI reads its letters to its end and gaps after it (where the bases read are not a whole number of codons, NCBI BLAST+ 2.17.0 stops in some formats: Alignment translation: NA size expected to be divisible by 3)"
            ),
            self.program,
        ))
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:213-260
/// The rank whose store the query-anchored rows (outfmt 1 to 4) of TBLASTN and TBLASTX read for
/// each reported rank, from `held` (by rank: the ordinal id of the sequence whose letters its store
/// holds, its own or its holder's, and how many of them from base 0, the shorter of the two
/// lengths where its holder's letters are placed at the subject's length,
/// `PackedNucleotide::placed`): of the ranks that hold one sequence's letters, the one that holds
/// the most of them (the first of those). NCBI's section shows the subjects of one Bioseq in one
/// row (`report::pairwise::section_hsps`: the copies of a hit, a load of another subject's
/// Bioseq), which reads that Bioseq's letters at every HSP of the row, also a holder's HSPs past
/// the end of a shorter subject whose store is cut there. Every rank's HSPs end within the letters
/// its store holds (`ShownHolders::check_length`), so the rank chosen holds them all.
pub(crate) fn bioseq_ranks(held: &[(u32, usize)]) -> Vec<u32> {
    let mut most: std::collections::BTreeMap<u32, (usize, u32)> = Default::default();
    for (rank, &(ordinal, letters)) in (0u32..).zip(held) {
        most.entry(ordinal)
            .and_modify(|best| {
                if letters > best.0 {
                    *best = (letters, rank);
                }
            })
            .or_insert((letters, rank));
    }
    held.iter().map(|(ordinal, _)| most[ordinal].1).collect()
}

/// LOSAT's refusal of the subject `oid` (with the record `subject`, or the holder's record written
/// for it: its Seq-align id is the subject's) for which NCBI writes the record of `holder`
/// (`ShownHolders::shown`), with the reason `why`.
pub(crate) fn shown_holder_refusal(
    oid: crate::seqdb::Oid,
    subject: &crate::report::db_subject::ParsedSubject,
    holder: crate::seqdb::DbSequence,
    why: &str,
    program: &str,
) -> anyhow::Error {
    parsed_refusal(
        oid,
        &format!(
            "has the Seq-align id {}, for which NCBI BLAST+ 2.17.0 writes the record of database sequence {holder} (its places give that sequence's Bioseq): LOSAT does not write that record {why}",
            String::from_utf8_lossy(&subject.alignment_fasta())
        ),
        program,
    )
}

/// The reason of `shown_holder_refusal` for a subject that outfmt 5 shows as the sequence that its
/// scope kept for the id, in a report whose scope also finds a query for it
/// (`report::db_subject::HitLoads::kept_instead`): outfmt 5 alone refuses it too.
pub(crate) const HOLDER_BEFORE_OWN_QUERY: &str = "in outfmt 5 where a later query batch's query has the subject's Seq-align id (NCBI's scope of outfmt 5, which holds the queries of the whole run, keeps that sequence for the id in that query's batch and after it)";

/// The reason of `shown_holder_refusal` for a holder whose Seq-align id the scope of a query
/// finds (`report::query_bioseq::FoundShown::finds`): NCBI's scope gives that query for the
/// holder's own Seq-align id, so its data loader may never load the holder, whose lines then hold
/// nothing for the subject (NCBI writes the subject's own record in the batch of that query).
pub(crate) const HOLDER_FOUND_BY_QUERY: &str = "where a query's scope finds that sequence's Seq-align id (NCBI's scope then gives the query for it, so its data loader may not load that sequence)";

/// Whether an id of `ids` (a holder's own Seq-align id, `ShownHolders::shown`) is the Seq-align id
/// `alignment` (its FASTA form) in other letter case: NCBI's handles compare such ids without
/// case, so the two subjects' Seq-aligns share one handle, and which spelling it keeps (the
/// sequence its lookup gives for both) is not the walk's (rows `db.id.pcs.*` of line DBID hr-2:
/// `pir||PIRNAME` and `pir||pirname`, `gb||locusy` and `gb||LOCUSY` in two databases). An id
/// in other letter case in another line of the holder alone is the walk's (review 4's `L`
/// family: `ref|acc.1|` held by a sequence with `ref|ACC.1|` in another line).
fn differs_in_case_only(alignment: &[u8], ids: &[crate::seqid::ParsedSeqId]) -> bool {
    let mut fasta = Vec::new();
    ids.iter().any(|id| {
        fasta.clear();
        crate::seqid::label::fasta(id, &mut fasta);
        fasta != alignment && fasta.eq_ignore_ascii_case(alignment)
    })
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/format_flags.cpp:38-40 (the fields of
// `-outfmt 6` without a list)
/// The subject id of the default tabular fields (`saccver`) of each reported database sequence by
/// rank, for BLASTN, TBLASTN and TBLASTX: the `saccver` of a sequence without parsed Seq-ids
/// (`TabularSubjectId::accession`: the first word of the title that NCBI makes of the stored one,
/// an empty one made from the name of its source, `sources[rank]`, or `BL_ORD_ID:n`), or of a
/// sequence with parsed Seq-ids (`parsed[rank]`, `ParsedSubject::tabular_ids`). The custom fields
/// ask `sseqid` of it (`tabular_seqid`). `records[rank]` holds the stored title, `ordinals[rank]`
/// the ordinal id, `oids` the database's OIDs; `protein` for a protein database. `None` where the
/// lookup fails (`common::tabular::SubjectId`). An id that LOSAT cannot write as NCBI is its
/// refusal where a tabular report `reads` the subject (`report::tabular::reads_subject`), else
/// empty: a table of fields that read nothing of the subject prints none of its ids.
pub(crate) fn tabular_subject_ids(
    records: &[crate::blastinput::fasta_reader::FastaRecord],
    ordinals: &[u32],
    oids: crate::seqdb::OidMap<'_>,
    parsed: &[Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>],
    sources: &[crate::report::defline::SourceTaxname],
    protein: bool,
    reads: bool,
    program: &str,
) -> Result<Vec<crate::algorithm::common::tabular::SubjectId>> {
    records
        .iter()
        .zip(ordinals)
        .enumerate()
        .map(|(rank, (record, &ordinal))| {
            let id = match parsed.get(rank).and_then(Option::as_deref) {
                Some(subject) => {
                    return parsed_tabular_id(subject, oids.oid(ordinal), protein, reads, program);
                }
                None => tabular_subject_id(
                    &record.title,
                    sources
                        .get(rank)
                        .unwrap_or(&crate::report::defline::UNNAMED_SOURCE),
                    oids.oid(ordinal),
                    protein,
                    program,
                )
                .map(|id| match id {
                    TabularSubjectId::Unknown(_) => None,
                    id => Some(std::sync::Arc::from(id.accession())),
                }),
            };
            match id {
                Err(_) if !reads => Ok(Some(std::sync::Arc::from(&b""[..]))),
                id => id,
            }
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:837-842
/// The subject id of the default tabular fields of the record `subject` with parsed Seq-ids that
/// the reports write for the database sequence `oid` (its own or a holder's,
/// `ParsedSubject::tabular_saccver`), as `tabular_subject_ids` gives it: `None` where the lookup
/// fails, LOSAT's refusal of an id it cannot write as NCBI where a tabular report `reads` the
/// subject, else empty.
pub(crate) fn parsed_tabular_id(
    subject: &crate::report::db_subject::ParsedSubject,
    oid: crate::seqdb::Oid,
    protein: bool,
    reads: bool,
    program: &str,
) -> Result<crate::algorithm::common::tabular::SubjectId> {
    // An empty handle (`ParsedSubject::empty_handle`): `SetSubjectId` throws.
    if subject.empty_handle() {
        return Ok(None);
    }
    match subject.tabular_saccver(protein) {
        Ok(id) => Ok(id),
        Err(_) if !reads => Ok(Some(std::sync::Arc::from(&b""[..]))),
        Err(problem) => Err(parsed_refusal(oid, &format!("has {problem}"), program)),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/format_flags.cpp:38-40
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:837-842
/// A reported sequence as a caller of the library reads it (`FormatObserver::database_subjects`):
/// the id of the default tabular report (`tabular_subject_ids`) of the sequence `ordinal` with the
/// stored title `title` and the source `source` of its Bioseq (with parsed Seq-ids: `parsed`), and
/// the length of the sequence whose record that is (`slen`): the holder's where the reports write
/// another sequence's record for the subject (`ParsedSubject::database_sequence` of a record of
/// `ParsedSubject::shown_by`), whose id and length the tables write. The OID stays the subject's.
/// A sequence whose tabular id LOSAT refuses shows the first word of its title: only a tabular
/// report refuses that id, not the search.
pub(crate) fn library_subject(
    db: &SeqDb,
    title: &[u8],
    source: &crate::report::defline::SourceTaxname,
    ordinal: u32,
    parsed: Option<&crate::report::db_subject::ParsedSubject>,
    protein: bool,
    program: &str,
) -> Result<crate::api::local_blast::ReportedSubject> {
    let read = parsed
        .and_then(crate::report::db_subject::ParsedSubject::database_sequence)
        .map_or(ordinal, crate::seqdb::DbSequence::ordinal);
    let length = if protein {
        db.protein_length(read).map(|length| length as usize)
    } else {
        db.nucleotide_length(read)
    }
    .map_err(|error| database_error(error, program))?;
    let id = match parsed {
        Some(subject) => library_parsed_id(subject, title, protein),
        None => tabular_subject_id(title, source, db.oid(ordinal), protein, program)
            .ok()
            .filter(|id| !matches!(id, TabularSubjectId::Unknown(_)))
            .map_or_else(|| title_word(title), |id| id.accession().into_owned()),
    };
    Ok(crate::api::local_blast::ReportedSubject {
        oid: db.oid(ordinal).get(),
        id: crate::api::Id::new(&id),
        length,
    })
}

/// The id that the library's records give a sequence with the parsed Seq-ids `subject` whose
/// record's title is `title` (`library_subject`): its `saccver`, else (no `saccver`: the lookup
/// throws) the first word of the title, as for one without parsed ids.
pub(crate) fn library_parsed_id(
    subject: &crate::report::db_subject::ParsedSubject,
    title: &[u8],
    protein: bool,
) -> Vec<u8> {
    subject
        .tabular_saccver(protein)
        .ok()
        .flatten()
        .map_or_else(|| title_word(title), |id| id.to_vec())
}

/// The first word of a stored title, the library's id of a sequence whose tabular id LOSAT
/// refuses (`library_subject`).
fn title_word(title: &[u8]) -> Vec<u8> {
    title
        .split(|&byte| byte == b' ')
        .next()
        .unwrap_or_default()
        .to_vec()
}

/// `library_subject` of each reported sequence of a nucleotide database, by rank: `records` hold
/// the stored titles, `ordinals`, `parsed` and `sources` as in `tabular_subject_ids`.
pub(crate) fn library_subjects(
    db: &SeqDb,
    records: &[crate::blastinput::fasta_reader::FastaRecord],
    ordinals: &[u32],
    parsed: &[Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>],
    sources: &[crate::report::defline::SourceTaxname],
    program: &str,
) -> Result<Vec<crate::api::local_blast::ReportedSubject>> {
    records
        .iter()
        .zip(ordinals)
        .enumerate()
        .map(|(rank, (record, &ordinal))| {
            let subject = parsed.get(rank).and_then(Option::as_deref);
            library_subject(
                db,
                &record.title,
                sources
                    .get(rank)
                    .unwrap_or(&crate::report::defline::UNNAMED_SOURCE),
                ordinal,
                subject,
                false,
                program,
            )
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1865-1886
// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqinfosrc_seqdb.cpp:67-70
// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:306-313
// NCBI BLAST+ 2.17.0 shows `#` for a byte outside ' ' ..= '~' of a stored title and posts, for
// each such byte, each time it reads the definition line (`seqid::ber::title_replaced_chars`):
// where it makes a batch's Seq-aligns (`GetSeqIDs` of each subject of each query's hit list, through
// the volume's cache of header records, `SeqDb::read_header_record`; `seq_align_title_posts`), at
// each load of the subject's Bioseq (the prefetch, or the first read of a formatter: the header
// through that cache, and the registration of its ids, `prefetch_title_posts`), and at each read of
// the formatters (the formatter reads, at [`check_reported_title`]). Probes of lines RG-KB 9(b)
// and 9b-2, `K/kb/i9b/agent1/probe` (1,368 cases, 5 programs) and `K/kb/i9b2/probe`.
/// What the reports of a run read of a reported database sequence's definition line besides
/// NCBI's Seq-aligns of its batch ([`check_reported_title`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum TitleReads {
    /// Nothing: every format writes the Seq-aligns as they are (outfmt 8, 9, 11 and 12,
    /// `ReportFormat::writes_seqaligns`), the first one does not prefetch the subjects
    /// ([`prefetches_subjects`]: a `PRE_FETCH_SEQS_LIMIT` of `INT_MAX` makes 8, 9 and 12 prefetch),
    /// or the one format is a table whose rows load no subject ([`rows_load_subject`]) with a
    /// `PRE_FETCH_SEQS_LIMIT` of 0 or below, which turns every batch's prefetch off
    /// ([`prefetch_always_off_at`]);
    /// and the application is one of the five search programs (`blastn`, `blastp`, `blastx`,
    /// `tblastn`, `tblastx`; not `psiblast`, `rpsblast` or `rpstblastn`).
    SeqAligns,
    /// Each batch's prefetch loads the subjects (`PRE_FETCH_SEQS_LIMIT` turns it off for no
    /// batch: [`prefetch_may_be_off`]; `prefetch_title_posts`), and the run has one format, whose
    /// formatter's reads LOSAT writes NCBI's posts of (the formatter reads, at
    /// [`check_reported_title`]).
    Prefetched,
    /// A prefetch that may be off, several formats, `psiblast`, `rpsblast`, or `rpstblastn` reads
    /// it too.
    #[default]
    Reports,
}

impl TitleReads {
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:246-322
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:440-447
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:690-707
    // NCBI reference (598d8ae6): c++/src/app/blast/rpsblast_app.cpp:195-215
    // NCBI reference (598d8ae6): c++/src/app/blast/rpstblastn_app.cpp:191-209
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:250-262
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:374-400
    /// What the reports of the formats `outfmts` (NCBI's numbers, the first format first, each
    /// with whether its rows may load a subject, [`rows_load_subject`]) of a run of the
    /// application `app` read.
    ///
    /// `RequestKind::Psiblast`, `RequestKind::Deltablast`, `RequestKind::Rpsblast`, and
    /// `RequestKind::Rpstblastn` always return [`TitleReads::Reports`]:
    /// - `psiblast` reads subject definition lines when `CPsiBlastInputData` loads each included
    ///   subject through `CScope` to compute a PSSM (`-num_iterations` != 1, including 0, or
    ///   `-save_pssm_after_last_round` with `-out_pssm` or `-out_ascii_pssm`), and its traceback
    ///   makes Seq-aligns for the longer hit list before `CBlastFormatUtil::PruneSeqalign` cuts it
    ///   to `-max_target_seqs`.
    /// - `rpsblast` and `rpstblastn` construct a fresh `CLocalRPSBlast` per query batch and open a
    ///   fresh `CSearchDatabase` (`CSeqDB`, empty header cache) per volume in `s_RunLocalRpsSearch`,
    ///   making Seq-aligns in volume order before `s_CombineSearchSets` merges them and before
    ///   `PruneSeqalign` cuts them to `-max_target_seqs`.
    ///
    /// None of those extra reads or per-batch/per-volume caches is modelled, but the reads of the
    /// longer hit list are, for a title that only a subject without a Seq-align has
    /// (`ListedTitles::title_posts`).
    ///
    /// `limit` is the run's `PRE_FETCH_SEQS_LIMIT` ([`prefetch_seqs_limit`]), which the caller
    /// reads once for the run (review 3 of line RG-KB item 9b-2, R3-L2).
    pub(crate) fn of_outfmts(
        app: crate::report::archive::options::RequestKind,
        outfmts: impl IntoIterator<Item = (i32, bool)>,
        limit: Option<i32>,
    ) -> Self {
        use crate::blastinput::app::ReportFormat;
        if matches!(
            app,
            crate::report::archive::options::RequestKind::Psiblast
                | crate::report::archive::options::RequestKind::Deltablast
                | crate::report::archive::options::RequestKind::Rpsblast
                | crate::report::archive::options::RequestKind::Rpstblastn
        ) {
            return TitleReads::Reports;
        }
        let mut outfmts = outfmts.into_iter();
        let Some((first, rows_load)) = outfmts.next() else {
            return TitleReads::Reports;
        };
        let mut outfmts = outfmts.map(|(number, _)| number);
        let second = outfmts.next();
        // `s_IsPrefetchFormat` takes the tables 10 and 20 and the organism report 18 as 6 (cited at
        // `PrefetchFormat`), as each program's prefetch does.
        let prefetch = PrefetchFormat::of(
            match ReportFormat::from_number(first) {
                Some(
                    ReportFormat::CommaSeparatedValues
                    | ReportFormat::CommaSeparatedValuesWithHeader
                    | ReportFormat::TaxFormat,
                ) => crate::blastinput::app::output_format::TABULAR,
                _ => first,
            },
            // Only non-iterative apps reach here (Psiblast/Deltablast returned
            // `TitleReads::Reports` above), so none of them prefetch before writing an archive.
            false,
        );
        if second.is_none() && !rows_load && prefetch_always_off_at(prefetch, limit) {
            return TitleReads::SeqAligns;
        }
        // The Seq-annots and the archive are formats that the prefetch takes as they are.
        let seq_aligns = |number: i32| {
            ReportFormat::from_number(number).is_some_and(ReportFormat::writes_seqaligns)
        };
        let prefetches = prefetches_subjects_at(Some(prefetch), limit);
        if seq_aligns(first) && second.into_iter().chain(outfmts).all(seq_aligns) && !prefetches {
            return TitleReads::SeqAligns;
        }
        if second.is_none()
            && ReportFormat::from_number(first).is_some()
            && prefetches
            && !prefetch_may_be_off(prefetch, limit)
        {
            TitleReads::Prefetched
        } else {
            TitleReads::Reports
        }
    }
}

/// Whether a row of `program`'s report with the field list `spec` may load the subject's Bioseq,
/// and so read its header, where the batch's prefetch is off (`TabularSpec::subject_fetch`;
/// `slen` does not). `None`, a report without a field list or the default one, is taken to.
pub(crate) fn rows_load_subject(
    spec: Option<&crate::report::tabular::TabularSpec>,
    program: crate::blastinput::app::Program,
) -> bool {
    spec.is_none_or(|spec| {
        spec.subject_fetch(program) != crate::report::tabular::SubjectFetch::Never
    })
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:809-842
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1231-1268
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:375-385
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:360-388
// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:997-1019
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4735-4736
// Every read of a formatter decodes the header that the subject's Bioseq holds
// (`CSeqDB::ExtractBlastDefline`), not through the volume's cache: one that holds the stored bytes
// posts each time (`SeqDb::rewrites_header_at`). Counted by the probes of line RG-KB 9(b) (the
// 05:31 entry of `K/kb/i9b/agent1/logs/progress.log`) and 9b-2, the same in the five programs,
// with and without `-html`.
// The formatter reads: the reads of a reported subject's definition line that NCBI's formatter of
// each format makes, and the writer of LOSAT that posts for them.
// - None: SAM (17), and the formats that write the Seq-aligns as they are (8, 9, 11, 12).
// - One at each row whose fields read the definition line (`TabularSpec::reads_defline`): the
//   tables 6, 7, 10 and 20 (`TabularWriter::title_posts`).
// - Two at each description line, and one at each alignment heading of outfmt 0 (none in 1 to
//   4): the pairwise reports (`QueryWarnings::title_posts`, `ReportPlace::Titles`).
// - One at each `Hit` that loads its subject, after the load (`GetBioseqHandle`), before the
//   taxonomy lookups of its definition lines: BLAST XML (5), and the XML2 and JSON formats (13 to
//   16), which read all of a query's before its report (`HitPosts::hit`).
// - Two at each Seq-align that the organism report (18) does not skip (it skips one whose subject
//   is that of the last Seq-align it took without an exception of a title or a taxonomy lookup
//   and whose walk met no definition line without a Seq-id, so none where every lookup throws:
//   without a taxonomy database, as in the rows `db.tchar.*.18` and `.18h`):
//   `ExtractBlastDefline` after the load, then `GetDisplayIds` at its first definition line,
//   before that line's lookup, unless its title throws first (`report::tax_report`).
/// LOSAT's refusal of a reported database sequence `ordinal` of `db` whose stored title held a
/// byte outside ' ' ..= '~' (`replaced_bytes`, `StoredTitle`) where the run's reports read its
/// definition line where LOSAT does not write NCBI's posts of it (`reads`, [`TitleReads`]; with
/// the prefetch, in a database with parsed Seq-ids, or where an environment variable of NCBI's
/// object manager is set, which changes what it keeps between the batches:
/// `default_object_manager`), or where its volume filters the header records it reads (a seqid or
/// taxid list, of the search or of an alias, or an OID mask type; `SeqDb::filters_header_sets`):
/// NCBI's traceback then reads the headers of its fetches too (`check_oid_exclusion`). NCBI's
/// bytes are determined in all of these; LOSAT does not model them yet (line RG-KB item 9b-3: the
/// prefetch's order of parsed Seq-ids, known for packed ids, with the address order of the
/// handles of one key; the object manager's sizes; the traceback's header reads).
///
/// Asked for each reported subject: a title without such a byte, the default path, costs the
/// test alone (review 3 of line RG-KB item 9b-2, R3-L2's recovery); the rest is
/// `refuse_reported_title`.
#[inline]
pub(crate) fn check_reported_title(
    db: &SeqDb,
    ordinal: u32,
    replaced_bytes: bool,
    reads: TitleReads,
    program: &str,
) -> Result<()> {
    if replaced_bytes {
        refuse_reported_title(db, ordinal, reads, program)
    } else {
        Ok(())
    }
}

/// [`check_reported_title`] of a stored title that held such a byte.
#[cold]
fn refuse_reported_title(db: &SeqDb, ordinal: u32, reads: TitleReads, program: &str) -> Result<()> {
    if reads == TitleReads::Reports
        || db
            .location_of(ordinal)
            .is_none_or(|at| db.filters_header_sets(at))
        || (reads == TitleReads::Prefetched && !prefetch_title_posts_known(db))
    {
        return Err(reported_title_refusal(db, ordinal, program));
    }
    Ok(())
}

/// LOSAT's refusal of the database sequence `ordinal` where it does not model NCBI's reads of its
/// title ([`refuse_reported_title`], [`unsure_header_refusal`]).
#[cold]
fn reported_title_refusal(db: &SeqDb, ordinal: u32, program: &str) -> anyhow::Error {
    anyhow::anyhow!(
        "database sequence {} has a stored title with a byte outside ' ' to '~' (NCBI BLAST+ shows it as '#' and writes an error message each time it reads the definition line); this is not supported by LOSAT's {program}",
        db.oid(ordinal)
    )
}

/// LOSAT's refusal of a read of the header record of the sequence `ordinal`, whose title posts,
/// where the record may be in its slot of the volume's cache or not
/// (`HeaderRead::Unsure(other)`): NCBI posts at the read or not.
#[cold]
fn unsure_header_refusal(
    db: &SeqDb,
    ordinal: u32,
    other: Option<crate::seqdb::SeqLocation>,
    program: &str,
) -> anyhow::Error {
    match other {
        Some(other) => prefetch_title_refusal(db, ordinal, &format!("NCBI's data source may still hold the sequence {} from a batch before, whose load would read the header record that takes the same slot of the volume's cache", db.location_oid(&other)), program),
        None => reported_title_refusal(db, ordinal, program),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-203 (cited at
// `db_subject::RunLoads`)
// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqinfosrc_seqdb.cpp:67-70 (cited at
// `TitleReads`)
/// What NCBI's run reads of a reported subject, for LOSAT's refusals of it ([`RunReads`]; line
/// RG-XT unit U10, K-N, and review RV_U10 F1, F2: those refusals came where NCBI never read it;
/// line RG-XT item X7-2h-U12, review RVU12A F2: the one form of TBLASTN, TBLASTX, BLASTP and
/// psiblast; and its round of U10G's KNOWN 1, the reports' shown titles: also of BLASTN and
/// BLASTX). NCBI's application ends at a report's load that throws (`CATCH_ALL`), and the formats
/// that end a report at a `Hit` that throws load nothing after it there (`HitLoads`, the one answer
/// of the reports' loads).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum RankReads {
    /// Nothing: only the batches after the run's end report it, which NCBI never searches. Not
    /// `SeqAligns`: LOSAT still refuses a title that the Seq-aligns read where the subject's
    /// volume filters the header sets it reads (`SeqDb::filters_header_sets`: the search's taxid
    /// or seqid list, an id list of the volume's alias, a `MEMB_BIT`, an `OID_MASK_TYPE`), whose
    /// reads by the traceback it does not model ([`check_reported_title`]; under a taxid list that
    /// applies, `-no_taxid_expansion`, the CLI test
    /// `tblastn_refuses_no_title_of_the_batches_after_a_load_that_ends_a_restricted_run` and the
    /// rows `db.runend.bp.nva.6s` and `db.runend.tx.nvw.6s` tell the two apart).
    Never,
    /// Its batch's Seq-aligns alone (and the traceback's fetches): the run reaches the batch, but
    /// no load reads the subject: its prefetch is off and the subject's `Hit`s come after the
    /// run's end or after a `Hit` that threw, or no row reads it and its lookup throws
    /// (`HitLoad::Unread`).
    SeqAligns,
    /// A load too: the batch's prefetch, or a report's.
    Loaded,
}

impl RankReads {
    /// What the run's reports show of the subject, for LOSAT's refusals of it
    /// ([`check_reported_parsed`], [`check_reported_title`], [`StoredTitle::check_shown_source`]):
    /// the run's `shown` where a load reads it; where its batch's Seq-aligns alone read it, their
    /// read of its definition line and nothing else (no report writes a row, a description, a
    /// `Hit` or a name of it: its `Hit`s come after the run's end or after a `Hit` that threw, or
    /// its rows read nothing of it and its lookup throws; line RG-XT unit U10, U10G's KNOWN 1, row
    /// `db.tchar.tblastn.u10.titlesrc.0`); `None` where the run reads nothing of the subject, of
    /// which LOSAT then refuses nothing.
    pub(crate) fn shown(self, shown: ParsedShown) -> Option<ParsedShown> {
        match self {
            RankReads::Never => None,
            RankReads::SeqAligns => Some(ParsedShown {
                titles: TitleReads::SeqAligns,
                ..ParsedShown::default()
            }),
            RankReads::Loaded => Some(shown),
        }
    }

    /// Whether a report that the run makes shows the subject (a row, a description line, a `Hit`
    /// or a name of it): a load reads it ([`RankReads::shown`] keeps the run's `shown` there
    /// alone). For the checks of what the reports show that a program makes apart from
    /// [`RankReads::shown`]: BLASTP's and psiblast's shown titles of each pairwise format
    /// (`blast_engine::check_pairwise_shown_titles`), BLASTX's of each batch
    /// (`blastx::database::ReportedSubjects::for_batch`).
    pub(crate) fn shows(self) -> bool {
        self == RankReads::Loaded
    }

    /// The reads of the subject's definition line of [`RankReads::shown`] (`titles`, the run's
    /// where a load reads it), for a check of its stored title alone (BLASTP's and psiblast's
    /// `ListedTitles::check_reported_titles`).
    pub(crate) fn titles(self, titles: TitleReads) -> Option<TitleReads> {
        let shown = ParsedShown {
            titles,
            ..ParsedShown::default()
        };
        self.shown(shown).map(|shown| shown.titles)
    }
}

/// What NCBI's run reads of a subject that a query reports ([`rank_reads`]' `read`): nothing where
/// the run does not reach the query's batch (`reached`: `HitLoads::prefetches` of the batch's first
/// query, as the batches' title posts ask it, `HitLoads::reaches_batch`), a load too where the
/// batch's prefetch reads it (`prefetched`, `BatchPrefetch::prefetches` of the query) or a report's
/// load does (`load`, what the reports do at the subject's `Hit`, not `HitLoad::Unread`), its
/// batch's Seq-aligns alone otherwise. The answer of a call of one batch too, whose `reached` and
/// `prefetched` are the batch's (BLASTX's, `blastx::database::ReportedSubjects::for_batch`).
pub(crate) fn rank_read(
    reached: bool,
    prefetched: bool,
    load: crate::report::db_subject::HitLoad,
) -> RankReads {
    if !reached {
        RankReads::Never
    } else if prefetched || load != crate::report::db_subject::HitLoad::Unread {
        RankReads::Loaded
    } else {
        RankReads::SeqAligns
    }
}

/// What NCBI's run reads of each reported subject of a call ([`RankReads`], by rank), the one
/// answer of the checks of the reported subjects of TBLASTN, TBLASTX, BLASTN, BLASTP and psiblast
/// (BLASTX's call is one batch: [`rank_read`]): made once, at the first rank that asks
/// ([`RunReads::of`]) or for a check that asks every rank apart ([`RunReads::reads`]), and only
/// where a subject may be read by no load (`HitLoads::leaves_unread`, also every subject that only
/// the batches after the run's end report); every subject is loaded otherwise.
pub(crate) struct RunReads<'a, K> {
    /// The walk of the reports' loads, by the key that `key` gives a rank.
    loads: &'a crate::report::db_subject::HitLoads,
    /// The call's batches' prefetch (`BatchPrefetch::prefetches`).
    prefetch: &'a BatchPrefetch,
    /// The query ranges of the call's batches, in order.
    batches: &'a [std::ops::Range<usize>],
    key: K,
    ranks: usize,
    asks: bool,
    made: Option<Vec<RankReads>>,
}

impl<'a, K: Fn(usize) -> usize> RunReads<'a, K> {
    /// The reads of the `ranks` reported subjects of a call whose reports' loads the walk `loads`
    /// answers by the key `key` of a rank, whose batches (`batches`, the query ranges) prefetch as
    /// `prefetch`.
    pub(crate) fn new(
        loads: &'a crate::report::db_subject::HitLoads,
        prefetch: &'a BatchPrefetch,
        batches: &'a [std::ops::Range<usize>],
        key: K,
        ranks: usize,
    ) -> Self {
        Self {
            loads,
            prefetch,
            batches,
            key,
            ranks,
            asks: loads.leaves_unread(),
            made: None,
        }
    }

    /// What the run reads of the subject of rank `rank`; `reports` gives each (query, rank) of the
    /// call's reports, asked once where a subject may be read by no load ([`rank_reads`]).
    pub(crate) fn of<I: IntoIterator<Item = (usize, usize)>>(
        &mut self,
        rank: usize,
        reports: impl FnOnce() -> I,
    ) -> RankReads {
        if !self.asks {
            return RankReads::Loaded;
        }
        self.every_read(reports)[rank]
    }

    /// What the run reads of every rank ([`RunReads::of`] of each), for a check that asks them
    /// apart from these reads (BLASTN's checks of its records on the search's pool, BLASTP's and
    /// psiblast's shown titles of each pairwise format, `AnswerRecords::reads_of`): `None`
    /// where every subject is loaded.
    pub(crate) fn reads<I: IntoIterator<Item = (usize, usize)>>(
        mut self,
        reports: impl FnOnce() -> I,
    ) -> Option<Vec<RankReads>> {
        if !self.asks {
            return None;
        }
        self.every_read(reports);
        self.made
    }

    /// The reads of every rank, made once ([`rank_reads`] of `reports`).
    fn every_read<I: IntoIterator<Item = (usize, usize)>>(
        &mut self,
        reports: impl FnOnce() -> I,
    ) -> &[RankReads] {
        let (loads, prefetch, batches, ranks) =
            (self.loads, self.prefetch, self.batches, self.ranks);
        let key = &self.key;
        self.made.get_or_insert_with(|| {
            let read = |query, first, rank| {
                rank_read(
                    loads.prefetches(first),
                    prefetch.prefetches(query),
                    loads.load(key(rank)),
                )
            };
            rank_reads(reports(), batches, read, ranks)
        })
    }
}

/// What NCBI's run reads of each of `ranks` reported subjects (named by rank), of the reports
/// `reports` (each (query, rank) of a query's report; `batches`, the query ranges of their
/// batches): the most that a query that reports it reads (`read` of the query, the first query of
/// its batch and the rank, [`rank_read`]; a query in no range asks by itself). Made
/// where a rank asks and a subject may be read by no load ([`RunReads`]).
#[cold]
#[inline(never)]
pub(crate) fn rank_reads(
    reports: impl IntoIterator<Item = (usize, usize)>,
    batches: &[std::ops::Range<usize>],
    read: impl Fn(usize, usize, usize) -> RankReads,
    ranks: usize,
) -> Vec<RankReads> {
    let mut reads = vec![RankReads::Never; ranks];
    for (query, rank) in reports {
        if let Some(most) = reads.get_mut(rank) {
            if *most < RankReads::Loaded {
                *most = (*most).max(read(query, batch_first(batches, query), rank));
            }
        }
    }
    reads
}

/// The first query of the batch of `batches` (the query ranges of a call's batches, in order)
/// that holds the query `query`, or `query` itself where no batch holds it.
pub(crate) fn batch_first(batches: &[std::ops::Range<usize>], query: usize) -> usize {
    // The batches are in query order: the first whose end is past the query holds it.
    batches
        .get(batches.partition_point(|batch| batch.end <= query))
        .filter(|batch| batch.contains(&query))
        .map_or(query, |batch| batch.start)
}

/// Whether LOSAT models what the loads of NCBI's prefetch of the subjects of `db` post
/// ([`prefetch_title_posts`]): a database without parsed Seq-ids (whose `gnl|BL_ORD_ID|n` handles
/// the prefetch orders by their numbers alone, [`ordinal_prefetch_places`]); NCBI's object manager
/// is at its defaults (`OBJMGR_*` is ignored, `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 15).
/// The others are determined too but not modelled yet ([`check_reported_title`]).
#[cold]
fn prefetch_title_posts_known(db: &SeqDb) -> bool {
    matches!(db.has_parsed_seqids(), Ok(false))
}

/// NCBI's posts where it makes the Seq-aligns of a batch's results (`GetSeqIDs` of each subject,
/// [`check_reported_title`]): `reads` are the ordinal ids of the subjects of the batch's final hit
/// lists, also of one without a Seq-align ([`BatchSubjects`]), query by query in the order of each
/// list, every one a read of its header record through its volume's cache
/// (`SeqDb::read_header_record`); one that reads the record posts for each byte outside
/// ' ' ..= '~' of its titles (`SeqDb::title_posts_at`), with the post prefix of `program`. LOSAT's
/// refusal where a title posts and whether its read reads the record is not known
/// ([`unsure_header_refusal`]). Asked only where a reader met such a title
/// (`SeqDb::replaced_titles`). The caller writes them after the batch's reader messages, its
/// search strategy request's posts and NCBI's warning of its first read of a UTF8String header,
/// before its prefetch's texts.
#[cold]
#[inline(never)]
fn seq_align_title_posts(
    db: &SeqDb,
    reads: &mut dyn Iterator<Item = u32>,
    program: &str,
) -> Result<crate::report::diag_log::Posts> {
    use crate::seqdb::HeaderRead;
    let prefix = program.to_ascii_lowercase();
    let mut posts = crate::report::diag_log::Posts::default();
    for ordinal in reads {
        let Some(at) = db.location_of(ordinal) else {
            continue;
        };
        let read = db.read_header_record(at);
        if read == HeaderRead::Cached {
            continue;
        }
        let texts = db.title_posts_at(at, &prefix);
        match read {
            HeaderRead::Unsure(other) if !texts.is_empty() => {
                return Err(unsure_header_refusal(db, ordinal, other, program));
            }
            // Errors (`eDiag_Error`), which a BLAST archive saves as one message each.
            _ => posts.replaced(texts),
        }
    }
    Ok(posts)
}

/// [`seq_align_title_posts`] of a batch whose reads posted NCBI's warning of its first read of a
/// UTF8String header or not (`utf8_posted`), followed by those of the batch's loads (`loads`: what
/// the run's reports read, the distinct subjects with a Seq-align of `reads`,
/// [`BatchSubjects`], which [`TitleReads::SeqAligns`] does not ask, and their records with parsed
/// Seq-ids, by whose lookups the loads may read other sequences, [`LoadedRecords`]): where the batch's prefetch
/// loads them ([`TitleReads::Prefetched`]), the posts of those loads ([`prefetch_title_posts`]),
/// with the run's taxonomy database and the record of its lookups that the batch's prefetch meets
/// (`lookups`: [`PrefetchLookups::now`] before that prefetch or [`PrefetchLookups::of_batch`]
/// after it); [`TitleReads::Reports`]: LOSAT does not model the order and number of their loads,
/// so each may leave its header record in its slot or not from the next read on
/// (`SeqDb::pend_header_loads`), but those that the walk of the batch's reports then finds that no
/// load reads ([`narrow_title_loads`]); the titles that post of the loaded ones are refused
/// ([`check_reported_title`]), of the others not ([`RankReads::SeqAligns`]).
/// With that warning, LOSAT's refusal, which names the first of `reads` whose title posts (the
/// order of that warning among the Seq-aligns' or the loads' posts is not modelled,
/// [`utf8_title_order_refusal`]).
pub(crate) fn batch_title_posts(
    db: &SeqDb,
    reads: impl IntoIterator<Item = u32> + Clone,
    utf8_posted: bool,
    lookups: Option<PrefetchLookups<'_>>,
    loads: (TitleReads, &[u32], ParsedOf<'_, '_>),
    program: &str,
) -> Result<crate::report::diag_log::Posts> {
    batch_title_parts(db, reads, utf8_posted, lookups, loads, program)?.joined()
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:673-678
/// The distinct subjects of a batch's Seq-aligns, in the order of their first ones, which the
/// batch's prefetch loads ([`batch_title_parts`]): the reader of the batch's titles
/// (`read_titles`), which walks its final hit lists to read each title once, lists them. NCBI
/// reads the id of every subject of those lists, also of one whose HSPs all have score 0, which
/// gets no Seq-align (`core::blast_hits::has_seqalign`) and is not listed.
#[derive(Default)]
pub(crate) struct BatchSubjects {
    listed: Vec<u32>,
    seen: rustc_hash::FxHashSet<u32>,
    previous: Option<u32>,
}

impl BatchSubjects {
    /// The distinct ones of the subjects with a Seq-align `aligned`.
    pub(crate) fn of(aligned: impl IntoIterator<Item = u32>) -> Self {
        let mut subjects = Self::default();
        for ordinal in aligned {
            subjects.unlisted_read(ordinal, || true);
        }
        subjects
    }

    /// Lists the subject `ordinal` of this read where it has a Seq-align here (`aligned`), and
    /// returns whether it was not listed before the read, so its title may be unread. Consecutive
    /// queries often name one subject: the one listed or found before is compared first.
    #[inline]
    pub(crate) fn unlisted_read(&mut self, ordinal: u32, aligned: impl FnOnce() -> bool) -> bool {
        if self.previous == Some(ordinal) {
            return false;
        }
        if !aligned() {
            return !self.seen.contains(&ordinal);
        }
        self.previous = Some(ordinal);
        let first = self.seen.insert(ordinal);
        if first {
            self.listed.push(ordinal);
        }
        first
    }

    pub(crate) fn listed(&self) -> &[u32] {
        &self.listed
    }
}

/// The posts of a batch's title reads ([`batch_title_parts`]): those of its Seq-aligns, then
/// those of its prefetch's loads (empty without a prefetch), or LOSAT's refusal of those loads
/// ([`prefetch_title_posts`], asked before the prefetch, as the run's record of its lookups then
/// is, or the order of NCBI's warning of a UTF8String header among them,
/// [`utf8_title_order_refusal`]). A stop of that prefetch comes after the Seq-aligns and before
/// every load that posts ([`prefetch_stop`] refuses a posting load before the stop, and models
/// the texts of the loads before it), so a batch whose prefetch stops writes the Seq-align posts
/// alone, and the loads' part, posts or refusal, goes where the prefetch does not stop. LOSAT's
/// refusal where NCBI crashes at a load of the prefetch ([`batch_loads_error`]) takes the batch's
/// posts as a stop does: the loads' part goes with the refusal.
pub(crate) struct TitlePosts {
    pub(crate) seq_aligns: crate::report::diag_log::Posts,
    pub(crate) loads: Result<crate::report::diag_log::Posts>,
}

impl TitlePosts {
    /// The posts of a batch whose prefetch does not stop: the Seq-aligns', then the loads', or
    /// LOSAT's refusal of the loads.
    pub(crate) fn joined(mut self) -> Result<crate::report::diag_log::Posts> {
        self.seq_aligns.append(&self.loads?);
        Ok(self.seq_aligns)
    }
}

/// [`batch_title_posts`] in its two parts ([`TitlePosts`]), for a program that writes them where
/// its prefetch may stop.
pub(crate) fn batch_title_parts(
    db: &SeqDb,
    reads: impl IntoIterator<Item = u32> + Clone,
    utf8_posted: bool,
    lookups: Option<PrefetchLookups<'_>>,
    loads: (TitleReads, &[u32], ParsedOf<'_, '_>),
    program: &str,
) -> Result<TitlePosts> {
    let (posts, unasked) = batch_title_loads(db, reads, utf8_posted, lookups, loads, program)?;
    debug_assert!(unasked.is_none());
    Ok(posts)
}

/// [`batch_title_parts`] of a batch whose title posts come before the model of the loads of the
/// batches before it (TBLASTN's search reads the titles of every batch before the prefetches):
/// the check of its prefetch loads' texts ([`TitleLoads`]) is returned unasked, for the caller to
/// ask before the batch's prefetch.
pub(crate) fn batch_title_posts_before_loads(
    db: &SeqDb,
    reads: impl IntoIterator<Item = u32> + Clone,
    utf8_posted: bool,
    loads: (TitleReads, &[u32], ParsedOf<'_, '_>),
    program: &str,
) -> Result<(TitlePosts, Option<TitleLoads>)> {
    batch_title_loads(db, reads, utf8_posted, None, loads, program)
}

/// [`batch_title_posts`] and [`batch_title_posts_before_loads`]: `lookups` is the record that the
/// check of the prefetch's loads asks (`None`: the check is returned unasked).
fn batch_title_loads(
    db: &SeqDb,
    reads: impl IntoIterator<Item = u32> + Clone,
    utf8_posted: bool,
    lookups: Option<PrefetchLookups<'_>>,
    (titles, subjects, parsed): (TitleReads, &[u32], ParsedOf<'_, '_>),
    program: &str,
) -> Result<(TitlePosts, Option<TitleLoads>)> {
    // Asked once: the loads' model takes the slots that the Seq-aligns' reads left.
    let replaced = db.replaced_titles();
    let mut posts = TitlePosts {
        seq_aligns: if replaced {
            seq_align_title_posts(db, &mut reads.clone().into_iter(), program)?
        } else {
            Default::default()
        },
        loads: Ok(Default::default()),
    };
    // The batch writes its Seq-aligns' posts where its prefetch stops too.
    if utf8_posted && !posts.seq_aligns.is_empty() {
        return Err(utf8_title_order_refusal(db, reads, program));
    }
    // Distinct, and each one is a read; a read whose HSPs all have score 0 is not listed. Not in
    // the reads' order: of [x (score 0), y], [x] the list is y, x, NCBI's walk of the Seq-aligns.
    #[cfg(debug_assertions)]
    {
        let mut unread = BatchSubjects::of(reads.clone()).seen;
        assert!(subjects.iter().all(|ordinal| unread.remove(ordinal)));
    }
    let mut unasked = None;
    let read = || LoadedRecords::of(db, subjects, parsed);
    match titles {
        TitleReads::Prefetched if replaced => {
            let read = read();
            let mut loads = crate::report::diag_log::Posts::default();
            // The refusal of the loads is theirs, asked here (`lookups`) or not ([`TitlePosts`]).
            posts.loads =
                prefetch_title_posts(db, lookups, &read.kept, &mut loads, program).map(|check| {
                    unasked = check;
                    loads
                });
            unsure_title_loads(db, &read.unkept);
            if read.unsure_blobs {
                db.note_unsure_blobs();
            }
        }
        TitleReads::Prefetched => read().prefetch_blobs(db),
        TitleReads::Reports if replaced => {
            let own: Vec<_> = subjects.iter().copied().map(HeaderLoad::own).collect();
            unsure_title_loads(db, &own);
            unsure_title_loads(db, &read().others);
        }
        TitleReads::Reports | TitleReads::SeqAligns => {}
    }
    // The loads' posts with that warning: their refusal, which a stop of the prefetch drops.
    if utf8_posted && posts.loads.as_ref().is_ok_and(|loads| !loads.is_empty()) {
        posts.loads = Err(utf8_title_order_refusal(db, reads, program));
    }
    Ok((posts, unasked))
}

/// What a batch's load of a subject reads, for [`LoadedRecords`].
#[derive(Clone, Copy)]
pub(crate) enum LoadOf<'p> {
    /// Its own record: a subject without parsed Seq-ids, or one of a batch that loads none by its
    /// Seq-align id.
    Own,
    /// Nothing: the batch's scope finds a query for each id by which a report asks for it.
    Found,
    /// Its own or its lookup's sequence, or nothing: the scope may find a query for it (a weak
    /// match), or finds one by its Seq-align id and not by its display id, which the description
    /// table of outfmt 0 to 4 looks up again.
    Unsure(&'p crate::report::db_subject::ParsedSubject),
    /// What the lookup of its parsed Seq-id gives.
    Parsed(&'p crate::report::db_subject::ParsedSubject),
}

/// What the loads of a batch read of the subject of an ordinal id.
#[derive(Clone, Copy)]
pub(crate) struct ParsedOf<'a, 'p> {
    /// Whether the batch's scope may find a subject by a query's own id (`-parse_deflines`, the
    /// query of `-in_pssm`): without it, and where no lookup of the run gave another sequence, the
    /// loads are not asked. A subject with a generated id notes itself (`HeaderReader::resolution`).
    pub(crate) named: bool,
    pub(crate) of: &'a dyn Fn(u32) -> LoadOf<'p>,
}

impl ParsedOf<'static, 'static> {
    /// The loads of a batch that reads nothing by a parsed Seq-id.
    pub(crate) const NONE: Self = Self {
        named: false,
        of: &|_| LoadOf::Own,
    };
}

/// The scope of a batch's queries as its loads ask it, made at the first question.
pub(crate) struct LoadScope<'a> {
    pub(crate) named: bool,
    make: &'a dyn Fn() -> crate::blastinput::query_batch::ScopeQueries<'a>,
    queries: std::cell::OnceCell<crate::blastinput::query_batch::ScopeQueries<'a>>,
}

impl<'a> LoadScope<'a> {
    /// The scope that `make` gives; `named`: [`ParsedOf::named`].
    pub(crate) fn new(
        named: bool,
        make: &'a dyn Fn() -> crate::blastinput::query_batch::ScopeQueries<'a>,
    ) -> Self {
        Self {
            named,
            make,
            queries: Default::default(),
        }
    }

    /// What the batch's load of `subject` reads (`None`: one without parsed Seq-ids).
    pub(crate) fn load_of<'p>(
        &self,
        subject: Option<&'p crate::report::db_subject::ParsedSubject>,
    ) -> LoadOf<'p> {
        let Some(subject) = subject else {
            return LoadOf::Own;
        };
        let keys = subject.reported_keys();
        let queries = self.queries.get_or_init(self.make);
        if queries.surely_find_each(keys) {
            LoadOf::Found
        } else if queries.may_find(keys) {
            LoadOf::Unsure(subject)
        } else {
            LoadOf::Parsed(subject)
        }
    }
}

/// The subject with parsed Seq-ids of the ordinal id `ordinal` in `titles`.
pub(crate) fn titled_parsed(
    titles: &std::collections::BTreeMap<u32, ReportedHeader>,
    ordinal: usize,
) -> Option<&crate::report::db_subject::ParsedSubject> {
    match titles.get(&u32::try_from(ordinal).ok()?) {
        Some(ReportedHeader::Parsed(subject)) => Some(subject),
        _ => None,
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-406
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:259-271
// A load looks its Seq-align id up and reads the header of the sequence that the lookup gives
// first (`GetSeqIDs`), then loads that sequence (`x_LoadData`): where the same id is in an earlier
// volume, that volume's sequence and not the subject. NCBI's data source holds one blob a
// sequence, whichever subject's id gave it (NCBI 2.17.0's counts of `803.7` posts, prefetch on
// and off, versions 4 and 5: `a_load_reads_the_sequence_that_its_lookup_gives` of
// `tests/score0_title_posts.rs`).
/// The sequences whose header records the loads of a batch's subjects read, by ordinal id: each
/// subject's own, or the other one that its lookup gives (`ParsedSubject::load_reads_other`).
/// Not modelled, so each sequence that the load may read leaves its slot open and a later posting
/// read there is refused ([`HeaderReader::more_loaded`]): the headers of the other versions of an
/// accession, and a load that NCBI's data loader may answer by an id that another load registered,
/// after which no blob of the run is known to be held or not (`SeqDb::note_unsure_blobs`).
/// A subject that the batch's scope finds as a query is not loaded ([`LoadOf::Found`]).
pub(crate) struct LoadedRecords<'s> {
    /// The distinct sequences whose blobs the loads keep.
    kept: std::borrow::Cow<'s, [u32]>,
    /// The loads that read, or may read, another sequence, which their lookups give (where that is
    /// not known, that of the subject itself too).
    pub(crate) others: Vec<HeaderLoad>,
    /// The loads that read, or may read, a header without a blob of its sequence.
    unkept: Vec<HeaderLoad>,
    /// Whether a load keeps the blob of a sequence that LOSAT cannot name.
    unsure_blobs: bool,
}

impl<'s> LoadedRecords<'s> {
    /// The loads of the distinct `subjects`; they are the subjects where no lookup of the run
    /// gave another sequence (`SeqDb::other_given`) and the batch's scope finds none of them
    /// ([`ParsedOf::named`]).
    pub(crate) fn of(db: &SeqDb, subjects: &'s [u32], parsed: ParsedOf<'_, '_>) -> Self {
        let mut read = Self {
            kept: subjects.into(),
            others: Vec::new(),
            unkept: Vec::new(),
            unsure_blobs: false,
        };
        if !db.other_given() && !parsed.named {
            return read;
        }
        let mut kept = BatchSubjects::default();
        let holders = HeaderReader::new(db, false);
        for &ordinal in subjects {
            let (subject, unsure) = match (parsed.of)(ordinal) {
                LoadOf::Found => continue,
                LoadOf::Own => {
                    kept.unlisted_read(ordinal, || true);
                    continue;
                }
                LoadOf::Unsure(subject) => (subject, true),
                LoadOf::Parsed(subject) => (subject, false),
            };
            let other = subject.load_reads_other();
            let given = other.map(|(other, _)| other.ordinal());
            let (more, held) = holders.more_loaded(subject, ordinal, given);
            let unsure = unsure || held;
            let (loaded, keeps) = other.map_or((ordinal, true), |(_, keeps)| {
                (given.unwrap_or(ordinal), keeps)
            });
            let load = |read| HeaderLoad {
                read,
                subject: ordinal,
            };
            if unsure || !more.is_empty() {
                // Which headers the load reads besides that of the blob it keeps is not known:
                // their slots are open.
                let surely_kept = (keeps && !unsure).then_some(loaded);
                let reads = std::iter::once(ordinal).chain(given).chain(more);
                read.others.extend(reads.clone().map(load));
                read.unkept
                    .extend(reads.filter(|&one| Some(one) != surely_kept).map(load));
                read.unsure_blobs |= unsure;
            } else {
                if other.is_some() {
                    read.others.push(load(loaded));
                }
                if !keeps {
                    read.unkept.push(load(loaded));
                }
            }
            if keeps && !unsure {
                kept.unlisted_read(loaded, || true);
            }
        }
        read.kept = kept.listed.into();
        read
    }

    /// The prefetch of a batch whose loads nobody asks, no title that posts being met yet
    /// (`SeqDb::prefetch_blobs`).
    pub(crate) fn prefetch_blobs(&self, db: &SeqDb) {
        db.prefetch_blobs(&self.kept);
        if self.unsure_blobs {
            db.note_unsure_blobs();
        }
    }
}

/// LOSAT's refusal of the subject `subject` that a load of the run reads (`load`, what the reports
/// or the batch's prefetch do; not one that every reporting query's scope finds as a query,
/// `seen_by_scope`), where its lookup gives another sequence ([`LoadedRecords`]) whose title posts:
/// NCBI's posts of that load and of the reports' reads are not modelled, as of the subject's own
/// title ([`check_reported_title`]). Asked where the walk of the reports answers the load, so not
/// of a subject that the batch's Seq-aligns alone read.
pub(crate) fn check_loaded_title(
    db: &SeqDb,
    subject: &crate::report::db_subject::ParsedSubject,
    load: crate::report::db_subject::HitLoad,
    seen_by_scope: bool,
    program: &str,
) -> Result<()> {
    use crate::report::db_subject::HitLoad;
    if seen_by_scope || !db.replaced_titles() || !db.other_given() {
        return Ok(());
    }
    // The sequence that a place before the lookup gives (`HitLoad::Shown`), or the lookup's.
    let read = match load {
        HitLoad::Unread | HitLoad::Placed => None,
        HitLoad::Shown(shown) if shown.holder().is_some() => shown.holder(),
        _ => subject.load_reads_other().map(|(other, _)| other),
    };
    // The other versions whose headers the lookup reads (not other holders of the id, which the
    // walk names where one was loaded).
    let versions = match load {
        HitLoad::Unread | HitLoad::Placed => Vec::new(),
        _ => subject.version_reads(db),
    };
    let prefix = program.to_ascii_lowercase();
    let posts = |ordinal: &u32| {
        db.location_of(*ordinal)
            .is_some_and(|at| !db.title_posts_at(at, &prefix).is_empty())
    };
    let mut reads = read
        .map(|other| other.ordinal())
        .into_iter()
        .chain(versions);
    match reads.find(posts) {
        Some(other) => Err(reported_title_refusal(db, other, program)),
        None => Ok(()),
    }
}

/// The loads `loads` of a batch's subjects, which LOSAT does not model
/// ([`TitleReads::Reports`]), after the reads of its Seq-aligns: each may leave its header record
/// in its slot of NCBI's cache or not (`SeqDb::header_load_unsure`), from the next read of a
/// header record on (`SeqDb::pend_header_loads`), but those that [`narrow_title_loads`] leaves out.
#[cold]
pub(crate) fn unsure_title_loads(db: &SeqDb, loads: &[HeaderLoad]) {
    db.pend_header_loads(loads);
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2735-2790
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:1381-1460
// A lookup of a Seq-align id reads the headers of the sequences that hold its accession
// (`x_CheckVersions`), and the load reads that of the sequence it gives, which may be another one
// of the batch: a load of one subject may read the record of another with parsed Seq-ids. A
// sequence without them has the id `gnl|BL_ORD_ID|n` alone, which no other lookup takes but that
// of a parsed id of this form.
/// Leaves out, of the loads of the last batch that LOSAT does not model ([`unsure_title_loads`]),
/// those of the subjects that no load of the batch reads: `reads` (what the run reads of the
/// subject of an ordinal id, by the walk of that batch's reports: [`RunReads`]) is not
/// [`RankReads::Loaded`]. Their slots of NCBI's cache then hold what the Seq-aligns' reads left,
/// so a later title that posts there is written. Asked before the next batch's Seq-aligns, of a
/// search whose reads after its reports are none (not psiblast's, deltablast's, rpsblast's and
/// rpstblastn's). A load that reads another sequence than its subject ([`LoadedRecords`]) is asked
/// for by that subject, whose lookup gives the sequence. Kept: the own load of a subject with parsed
/// Seq-ids (`parsed`, by ordinal id), whose record the lookup of another subject's id may read, and
/// every one where a pending load reads a sequence with an id of the ordinal form
/// (`gnl|BL_ORD_ID|n`, `lcl|Subject_n`: `defline_set::replaces_an_id`). Nothing is done where no
/// title of the run posts.
pub(crate) fn narrow_title_loads<'p>(
    db: &SeqDb,
    parsed: impl Fn(u32) -> Option<&'p crate::report::db_subject::ParsedSubject>,
    mut reads: impl FnMut(u32) -> RankReads,
) {
    if !db.replaced_titles() {
        return;
    }
    let ordinal_form = |ordinal: u32| {
        parsed(ordinal).is_some_and(|subject| {
            let mut lines = subject.deflines().iter();
            lines.any(|line| crate::seqid::defline_set::replaces_an_id(&line.ids))
        })
    };
    db.narrow_header_loads(|pending| {
        if !pending.iter().any(|load| ordinal_form(load.read)) {
            pending.retain(|load| {
                (load.read == load.subject && parsed(load.read).is_some())
                    || reads(load.subject) == RankReads::Loaded
            });
        }
    });
}

/// LOSAT's refusal of a batch whose reads post NCBI's warning of a UTF8String header (803.10) and
/// a title with a byte outside ' ' to '~' (the posts of its Seq-aligns' or its loads' `reads`,
/// [`batch_title_loads`]): the order of that warning among those posts is not modelled. It names
/// the first of `reads` whose title posts.
#[cold]
#[inline(never)]
fn utf8_title_order_refusal(
    db: &SeqDb,
    reads: impl IntoIterator<Item = u32>,
    program: &str,
) -> anyhow::Error {
    let prefix = program.to_ascii_lowercase();
    let posting = reads.into_iter().find(|&ordinal| {
        db.location_of(ordinal)
            .is_some_and(|at| !db.title_posts_at(at, &prefix).is_empty())
    });
    anyhow::anyhow!(
        "database sequence {} has a stored title with a byte outside ' ' to '~', in a query batch whose reads also post NCBI BLAST+'s warning of a UTF8String header (803.10), whose order among their error messages LOSAT does not reproduce; this is not supported by LOSAT's {program}",
        posting.map_or_else(|| "?".to_string(), |ordinal| db.oid(ordinal).to_string())
    )
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:755-772
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1111-1149
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-406
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:259-271
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:58
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:74-110
// The prefetch loads the batch's Seq-align ids in the order of their Seq-id handles (by packed
// number: `gnl|BL_ORD_ID|1` to the last OID, then `gnl|BL_ORD_ID|0`; [`prefetch_places`]), each
// subject once, unless NCBI's data source still holds its blob from a batch before
// (`SeqDb::batch_blobs`). A load reads the subject's header through its volume's cache (`x_GetOid`'s
// `GetSeqIDs`, `GetBioseqNoData`: the first of them may read the record, the others find it), then
// decodes the header that the new Bioseq holds to register its ids (`RegisterIds`), which posts
// unless the Bioseq holds a header written again (`SeqDb::rewrites_header_at`).
/// The posts of the loads of a batch's prefetch of the subjects `batch` (those with a Seq-align,
/// [`BatchSubjects`]), after its Seq-aligns' `posts`. LOSAT's
/// refusal where what a load that posts does is not known: NCBI's data source may hold its blob or
/// not (a release of more than it keeps, in an order from the addresses of NCBI's objects; rule 3),
/// or its record may be in its slot of the header cache or not, after a load of another subject
/// whose blob NCBI may hold or not ([`unsure_header_refusal`]; such a load leaves its slot open for
/// the reads after it, `SeqDb::header_load_unsure`). And LOSAT's refusal of what NCBI determines but LOSAT does not model yet: a batch whose loads of a
/// subject with a positive taxid write texts of the run's taxonomy database ([`TitleLoads::ask`],
/// with the run's record of the loads before the batch's prefetch, `lookups`; `None`: the check is
/// returned for the caller to ask), and a batch whose map LOSAT does not know ([`UNNAMED_MAP`]).
#[cold]
#[inline(never)]
fn prefetch_title_posts(
    db: &SeqDb,
    lookups: Option<PrefetchLookups<'_>>,
    batch: &[u32],
    posts: &mut crate::report::diag_log::Posts,
    program: &str,
) -> Result<Option<TitleLoads>> {
    use crate::seqdb::{BlobHeld, HeaderRead};
    let prefix = program.to_ascii_lowercase();
    // Each subject with its place and what a read of its title posts.
    let subjects: Vec<(
        u32,
        Option<crate::seqdb::SeqLocation>,
        crate::report::serial::encoder::ReplacedPosts,
    )> = batch
        .iter()
        .map(|&ordinal| {
            let at = db.location_of(ordinal);
            let texts = at.map_or_else(Default::default, |at| db.title_posts_at(at, &prefix));
            (ordinal, at, texts)
        })
        .collect();
    let held = db.batch_blobs(batch);
    let places = ordinal_prefetch_places(db, batch);
    let refuse = |ordinal: u32, why: &str| prefetch_title_refusal(db, ordinal, why, program);
    let mut unasked: Option<TitleLoads> = None;
    for (index, (ordinal, _, texts)) in subjects.iter().enumerate() {
        if texts.is_empty() {
            continue;
        }
        if held[index] == BlobHeld::Unsure {
            return Err(refuse(*ordinal, "NCBI's data source may still hold its sequence from a batch before, after a release of more sequences than it keeps (10), in an order that comes from the addresses of NCBI's objects, or after a load of a Seq-id that several of its sequences hold"));
        }
        if let (BlobHeld::Out, Some(why)) = (held[index], places[index].many) {
            return Err(refuse(*ordinal, why));
        }
        // The first load that posts asks once whether the batch's loads write a text of the
        // run's taxonomy database, where the record of the loads before is there (`lookups`);
        // else the check is returned for the caller to ask.
        if held[index] == BlobHeld::Out && unasked.is_none() {
            let check = TitleLoads {
                ordinal: *ordinal,
                loads: subjects
                    .iter()
                    .zip(&held)
                    .filter(|(_, state)| **state != BlobHeld::Held)
                    .map(|((ordinal, _, _), _)| *ordinal)
                    .collect(),
            };
            match lookups {
                Some(lookups) => check.ask(db, lookups, program)?,
                None => unasked = Some(check),
            }
        }
    }
    let mut order: Vec<usize> = (0..subjects.len()).collect();
    order.sort_by_key(|&index| places[index].order);
    for index in order {
        let (ordinal, Some(at), texts) = &subjects[index] else {
            continue;
        };
        match held[index] {
            BlobHeld::Held => continue,
            // Its title posts nothing (refused above).
            BlobHeld::Unsure => {
                db.header_load_unsure(*at, true);
                continue;
            }
            BlobHeld::Out => {}
        }
        let read = db.read_header_record(*at);
        if texts.is_empty() {
            continue;
        }
        // An error (`eDiag_Error`), which a BLAST archive saves as one message.
        match read {
            HeaderRead::Cached => {}
            HeaderRead::Read => posts.replaced(texts.clone()),
            HeaderRead::Unsure(other) => {
                return Err(unsure_header_refusal(db, *ordinal, other, program));
            }
        }
        if !db.rewrites_header_at(*at) {
            posts.replaced(texts.clone());
        }
    }
    Ok(unasked)
}

/// The check of a batch's prefetch loads among the posts of their titles
/// ([`prefetch_title_posts`]): whether a load of the batch's prefetch writes a text of the run's
/// taxonomy database ([`TaxdbRun::title_loads_write_texts`]), asked with the run's record of the
/// loads before the batch's prefetch.
#[derive(Debug)]
pub(crate) struct TitleLoads {
    /// The first subject of the batch whose load's title posts, which LOSAT's refusal names.
    ordinal: u32,
    /// The subjects of the batch's prefetch whose loads NCBI's data source may not hold.
    loads: Vec<u32>,
}

impl TitleLoads {
    /// LOSAT's refusal where a load of the batch's prefetch writes a text of the run's taxonomy
    /// database (`lookups`: the run's record as that prefetch begins): NCBI writes it in the load
    /// that looks the taxid up, after its header read and before the decode
    /// (`CSeqDBVol::GetBioseq`'s `x_GetTaxonomy`), among the loads' posts, where LOSAT writes the
    /// prefetch's texts after its posts.
    #[cold]
    pub(crate) fn ask(
        &self,
        db: &SeqDb,
        lookups: PrefetchLookups<'_>,
        program: &str,
    ) -> Result<()> {
        let at = lookups.slots.unwrap_or(SlotsAt::AfterPrefetch);
        if lookups
            .run
            .title_loads_write_texts(db, at, self.loads.iter().copied())
        {
            return Err(prefetch_title_refusal(db, self.ordinal, "a load of the batch's prefetch writes a text of the run's taxonomy database (NCBI writes it in the load that looks a taxid up, after that load's header read and before its decode: the texts of opening the database at the run's first such load, the offset error at a lookup of its taxid that the volume's cache does not hold), among the loads' error messages, which LOSAT does not place among those messages yet", program));
        }
        Ok(())
    }
}

/// LOSAT's refusal of the prefetch of a batch whose subject `ordinal` has a stored title that
/// posts, for the reason `why` ([`prefetch_title_posts`], [`TitleLoads::ask`]).
#[cold]
fn prefetch_title_refusal(db: &SeqDb, ordinal: u32, why: &str, program: &str) -> anyhow::Error {
    anyhow::anyhow!(
        "database sequence {} has a stored title with a byte outside ' ' to '~' (NCBI BLAST+ shows it as '#' and writes an error message each time it reads the definition line), in a query batch whose prefetch LOSAT does not model: {why}; this is not supported by LOSAT's {program}",
        db.oid(ordinal)
    )
}

/// Why NCBI may load a sequence given instead of a stopping id at a prefetch stop
/// ([`prefetch_stop`], [`stop_loads`]).
const INSTEAD: &str = "the sequence that NCBI's BLAST database data loader gives for a stopping id before it whose lookup NCBI may not make, which NCBI loads where it does not";

/// The loads of a stopping prefetch ([`prefetch_stop`]) that may come before its stop, as
/// [`stop_load_title_refusal`] takes them: the ordinal ids of the batch's `subjects` that NCBI
/// loads before the stop (`before`, by subject: [`LoadBeforeStop::Yes`], without a reason), then
/// those of unknown order ([`LoadBeforeStop::Unknown`], with its reason), then the sequences given
/// `instead` of a stopping id whose lookup NCBI may not make (by the stopping subject, each with
/// [`INSTEAD`]).
fn stop_loads<'a>(
    before: &'a [LoadBeforeStop],
    subjects: &'a [PrefetchSubject<'_>],
    instead: &'a [(usize, Vec<u32>)],
) -> impl Iterator<Item = (u32, Option<&'static str>)> + 'a {
    let sure = before
        .iter()
        .zip(subjects)
        .filter(|(before, _)| **before == LoadBeforeStop::Yes)
        .map(|(_, subject)| (subject.ordinal, None));
    let unknown = before
        .iter()
        .zip(subjects)
        .filter_map(|(before, subject)| match before {
            LoadBeforeStop::Unknown(why) => Some((subject.ordinal, Some(*why))),
            _ => None,
        });
    let given = instead
        .iter()
        .flat_map(|(_, holders)| holders.iter().map(|&holder| (holder, Some(INSTEAD))));
    sure.chain(unknown).chain(given)
}

/// LOSAT's refusal of a prefetch stop where one of `loads`, the ordinal ids of the loads that
/// NCBI's prefetch makes before the stop (`None`) or may make before it (with the reason LOSAT does
/// not know), reads a stored title that posts ([`prefetch_stop`]): NCBI writes that load's posts
/// before its error, which LOSAT does not model; without such a load, a stopping batch writes the
/// posts of its Seq-aligns alone ([`TitlePosts`]).
#[cold]
#[inline(never)]
fn stop_load_title_refusal(
    db: &SeqDb,
    loads: impl IntoIterator<Item = (u32, Option<&'static str>)>,
    program: &str,
) -> Option<anyhow::Error> {
    let prefix = program.to_ascii_lowercase();
    let (ordinal, why) = loads.into_iter().find(|&(ordinal, _)| {
        db.location_of(ordinal)
            .is_some_and(|at| !db.title_posts_at(at, &prefix).is_empty())
    })?;
    let why = match why {
        None => "the prefetch loads it before its stop, and LOSAT does not model what such a load posts in a database with parsed Seq-ids".to_owned(),
        Some(why) => format!("NCBI's prefetch may load it before its stop ({why})"),
    };
    Some(prefetch_title_refusal(db, ordinal, &why, program))
}

/// NCBI's posts of each read of the definition lines of the reported database subjects that a
/// formatter makes (the formatter reads, at [`check_reported_title`]), as
/// [`crate::report::query_warnings::TitleDecodes`]
/// by rank, the key of every program's report writers: `ordinals` are the ordinal ids in `db` of
/// the reported subjects, by rank (the ranks that the final hit lists name them by). Only those
/// whose read posts (a title with a byte outside ' ' ..= '~', in a Bioseq that holds the stored
/// header: `SeqDb::rewrites_header_at`); none where no reader met such a title
/// (`SeqDb::replaced_titles`).
pub(crate) fn title_decodes(
    db: &SeqDb,
    ordinals: &[u32],
    program: &str,
) -> crate::report::query_warnings::TitleDecodes {
    if !db.replaced_titles() {
        return Default::default();
    }
    title_decode_reads(db, ordinals, program)
}

/// [`title_decodes`] of a run whose reader met such a title.
#[cold]
#[inline(never)]
fn title_decode_reads(
    db: &SeqDb,
    ordinals: &[u32],
    program: &str,
) -> crate::report::query_warnings::TitleDecodes {
    let prefix = program.to_ascii_lowercase();
    let mut decodes = crate::report::query_warnings::TitleDecodes::default();
    for (key, &ordinal) in (0u32..).zip(ordinals) {
        let Some(at) = db.location_of(ordinal) else {
            continue;
        };
        let texts = db.title_posts_at(at, &prefix);
        if !texts.is_empty() && !db.rewrites_header_at(at) {
            decodes.insert(key, texts);
        }
    }
    decodes
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:169-182 (the ids of a
// subject's list; for a sequence without parsed Seq-ids, the local id of the title's first word
// that `GetSeqIdList` makes, or its general id, showdefline.cpp:218-242 at
// `report::defline::database_subject_id`)
/// The subject id of the tabular formats of a database sequence without parsed Seq-ids
/// (`tabular_subject_id`): the first word of the title that NCBI makes of its stored title (an
/// empty one from the name of its source), which `GetSeqIdList` puts in the place of its id, or
/// where that word is empty its general id `gnl|BL_ORD_ID|n`, n its OID (`seqdb::Oid`; NCBI
/// BLAST+ 2.17.0, line DBID ordname, `blastdb-ids-20261021/R/ordname`).
/// `Unknown` where `GetSeqIdList` makes no id: the generated title throws
/// (`report::defline::SubjectWord::Unknown`, `report::tabular::SubjectLookup::Failed`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum TabularSubjectId {
    Word(Vec<u8>),
    General(crate::seqdb::Oid),
    Unknown(crate::seqdb::Oid),
}

impl TabularSubjectId {
    /// `sseqid`, and `sallseqid` of the one definition line: the word (a local id prints its
    /// label), or `gnl|BL_ORD_ID|n`; empty where the lookup fails (`Unknown`).
    pub(crate) fn id(&self) -> std::borrow::Cow<'_, [u8]> {
        match self {
            TabularSubjectId::Word(word) => std::borrow::Cow::Borrowed(word),
            TabularSubjectId::General(oid) => std::borrow::Cow::Owned(oid.fasta_id().into_bytes()),
            TabularSubjectId::Unknown(_) => std::borrow::Cow::Borrowed(&[]),
        }
    }

    /// `sacc` and `saccver`, and `sallacc`: the word, or the general id's content label
    /// `BL_ORD_ID:n`; empty where the lookup fails (`Unknown`, which the programs' id lists hold
    /// as `None`, `common::tabular::SubjectId`).
    pub(crate) fn accession(&self) -> std::borrow::Cow<'_, [u8]> {
        match self {
            TabularSubjectId::Word(word) => std::borrow::Cow::Borrowed(word),
            TabularSubjectId::General(oid) => {
                std::borrow::Cow::Owned(oid.content_label().into_bytes())
            }
            TabularSubjectId::Unknown(_) => std::borrow::Cow::Borrowed(&[]),
        }
    }
}

/// The failed lookup (`report::tabular::FailedLookup`) of the database sequence `oid` without
/// parsed Seq-ids: its Seq-align id `gnl|BL_ORD_ID|n` (`sallseqid`) and `BL_ORD_ID:n` (`sallacc`),
/// whose definition line also fails in `x_SetSubjectIds`.
pub(crate) fn failed_general_lookup(oid: crate::seqdb::Oid) -> [Vec<u8>; 2] {
    [
        oid.fasta_id().into_bytes(),
        oid.content_label().into_bytes(),
    ]
}

/// The subject id of the tabular formats (`sseqid`, `sacc`, `saccver`) of the database
/// sequence `oid` with the stored title `title` and the source `source` of its Bioseq, from
/// which NCBI makes an empty title and rewrites the end of a protein title ending in `]`
/// (`report::defline::database_subject_id` with `stored_facts`; `protein` for a protein
/// database; `HeaderReader::stored_source`). A title whose id LOSAT cannot write as NCBI, and a
/// source that it refuses (`SourceTaxname::Refused`), are LOSAT's refusals (`program` names the
/// program).
pub(crate) fn tabular_subject_id(
    title: &[u8],
    source: &crate::report::defline::SourceTaxname,
    oid: crate::seqdb::Oid,
    protein: bool,
    program: &str,
) -> Result<TabularSubjectId> {
    let facts = stored_facts(source, source_name(source, || oid, program)?);
    match crate::report::defline::database_subject_id(title, &facts, protein) {
        Ok(SubjectWord::Word(word)) => Ok(TabularSubjectId::Word(word)),
        Ok(SubjectWord::General) => Ok(TabularSubjectId::General(oid)),
        Ok(SubjectWord::Unknown) => Ok(TabularSubjectId::Unknown(oid)),
        Err(problem) => bail!(
            "database sequence {oid} has a title {problem}, which is not supported by LOSAT's {program}"
        ),
    }
}

/// The facts of the Bioseq of a database sequence without parsed Seq-ids whose source is
/// `source`, named `name` (`SourceTaxname::name`): `BioseqFacts::of_source`, with a source
/// without a name too (`SourceTaxname::Nameless`), for which `x_AdjustProteinTitleSuffix` runs as
/// well (`report::defline::adjust_protein_title_suffix`). One form for the tabular ids
/// (`tabular_subject_id`, `tabular_seqid`).
fn stored_facts(
    source: &crate::report::defline::SourceTaxname,
    name: Option<std::sync::Arc<[u8]>>,
) -> crate::report::defline::BioseqFacts {
    crate::report::defline::BioseqFacts {
        has_source: source.has_source(),
        ..crate::report::defline::BioseqFacts::of_source(name)
    }
}

/// `sseqid` of the database sequence `oid` without parsed Seq-ids with the stored title `title`
/// and the source `source` of its Bioseq, whose `saccver` is `accession` (`tabular_subject_ids`):
/// the accession, unless it is the general id's (`BL_ORD_ID:n`, `TabularSubjectId::General`),
/// where the title decides whether it is (an id of that form asks it again; a title whose first
/// word is `BL_ORD_ID:n` prints that word).
pub(crate) fn tabular_seqid<'a>(
    accession: &'a [u8],
    oid: crate::seqdb::Oid,
    title: &[u8],
    source: &crate::report::defline::SourceTaxname,
    protein: bool,
) -> std::borrow::Cow<'a, [u8]> {
    if accession.starts_with(b"BL_ORD_ID:")
        && accession == oid.content_label().as_bytes()
        && source.name().is_ok_and(|name| {
            crate::report::defline::database_subject_id(title, &stored_facts(source, name), protein)
                == Ok(SubjectWord::General)
        })
    {
        return std::borrow::Cow::Owned(oid.fasta_id().into_bytes());
    }
    std::borrow::Cow::Borrowed(accession)
}

/// LOSAT's rejection of the outfmt 0 title `title` of a protein database sequence without parsed
/// Seq-ids (`oid` gives its OID, which the rejection names) that it does not write as NCBI: a
/// title of punctuation that NCBI's `x_CleanAndCompress` reads past the end of when it makes the
/// title of the description table (NCBI BLAST+ 2.17.0 crashes there), as for the records of a
/// subject set (`check_shown_subject_titles`). Approved exception 2 of PD-LOSAT-NCBI-DEFECTS
/// covers the nucleotide subjects of BLASTN, so BLASTN does not use it.
///
/// The name of the Bioseq's source does not change the answer, so none is asked for: the title
/// is made from the source only where the stored one is empty, and the Bioseq of a sequence
/// without parsed Seq-ids (its one id `gnl|BL_ORD_ID|n` sets no flag of `BioseqFacts`) then gets
/// `unnamed protein product` and ` [name]`, which ends in `]` or a letter whatever the name is
/// (`report::defline::source_title`). A title made of the name alone (a RefSeq record's, which
/// can read past its end) has parsed Seq-ids: `check_shown_parsed_subject`, which every reader of
/// such a sequence asks. Pinned by the unit test
/// `a_stored_protein_title_from_any_source_ends_in_its_own_text`.
pub(crate) fn check_shown_protein_title(
    title: &[u8],
    oid: impl Fn() -> crate::seqdb::Oid,
    program: &str,
) -> Result<()> {
    let reads_past_end = crate::report::defline::generate_bioseq_defline(
        title,
        true,
        true,
        &crate::report::defline::BioseqFacts::default(),
    )
    .is_ok_and(|defline| defline.reads_past_end);
    if reads_past_end {
        bail!(
            concat!(
                "database sequence {} has a title ",
                crate::report::defline::punctuation_title!(
                    "NCBI BLAST+ 2.17.0 crashes in outfmt 0"
                ),
                "; this is not supported by LOSAT's {}"
            ),
            oid(),
            program
        );
    }
    Ok(())
}

/// Byte 0 of NCBIstdaa: the gap character (`-`), and the sentinel byte between the
/// sequences of a protein volume's sequence file.
const NCBISTDAA_GAP: u8 = 0;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:1559-1593
// A stored gap character (0, which makeblastdb writes for `-` in a protein FASTA) is a
// residue that scores `BLAST_SCORE_MIN` against every letter (row and column 0), as LOSAT's
// kernels score it: an ungapped extension stops at it and a gapped alignment goes round it
// with a gap. A byte that is no NCBIstdaa residue (28 or more) indexes NCBI's matrix past
// its rows and is rejected.
/// What makes a protein database sequence one that LOSAT cannot search as NCBI does
/// (`protein_defect`); `refusal` is LOSAT's refusal of it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ProteinDefect {
    /// The sequence is not between two 0 bytes in its sequence file (the volume is damaged).
    Sentinels,
    /// The sequence holds a byte that is no NCBIstdaa residue at this position (from 1).
    NonResidue(usize),
}

impl ProteinDefect {
    /// LOSAT's refusal of the database sequence `oid` with this defect, naming the running
    /// application `program`. The checks call it on their error path only, so a check of a
    /// sequence takes no name (the BLASTX reads check every sequence of a database once,
    /// `XStreamDb::x_check`).
    #[cold]
    pub(crate) fn refusal(self, oid: crate::seqdb::Oid, program: &str) -> anyhow::Error {
        match self {
            Self::Sentinels => anyhow::anyhow!(
                "database sequence {oid} is not between two NUL bytes in its sequence file (the volume is damaged), which is not supported by LOSAT's {program}"
            ),
            Self::NonResidue(position) => anyhow::anyhow!(
                "database sequence {oid} holds a byte that is no NCBIstdaa residue at position {position}, which is not supported by LOSAT's {program}"
            ),
        }
    }
}

/// The defect of a protein database sequence (`with_sentinels`: its residues with the byte before
/// and the byte after them in the sequence file) that LOSAT cannot search as NCBI does: a
/// sequence not between two 0 bytes, or one with a byte that is no NCBIstdaa residue (the first).
pub(crate) fn protein_defect(with_sentinels: &[u8]) -> std::result::Result<(), ProteinDefect> {
    let (first, last) = (with_sentinels[0], with_sentinels[with_sentinels.len() - 1]);
    if first != NCBISTDAA_GAP || last != NCBISTDAA_GAP {
        return Err(ProteinDefect::Sentinels);
    }
    let residues = &with_sentinels[1..with_sentinels.len() - 1];
    // Every residue must be a byte below BLASTAA_SIZE. The largest byte, taken over all bytes
    // without an early exit, is a loop the compiler vectorizes; the early exit of `all` made it a
    // loop over single bytes (LOSAT-only cost; NCBI checks nothing here).
    const _: () = assert!(crate::utils::matrix::BLASTAA_SIZE <= 256);
    let largest = residues.iter().copied().max().unwrap_or(0);
    if usize::from(largest) < crate::utils::matrix::BLASTAA_SIZE {
        return Ok(());
    }
    match residues
        .iter()
        .position(|&residue| usize::from(residue) >= crate::utils::matrix::BLASTAA_SIZE)
    {
        Some(position) => Err(ProteinDefect::NonResidue(position + 1)),
        None => Ok(()),
    }
}

/// Bytes of the sequence file that one read of `x_check_protein_stores` holds at most
/// (`SeqDb::next_block`). No NCBI counterpart: NCBI maps the volume files. The size
/// changes nothing but the number of reads.
const PROTEIN_STORE_BLOCK_BYTES: u64 = 1 << 20;

/// Reads every sequence of the protein database `db` once, in blocks of
/// `PROTEIN_STORE_BLOCK_BYTES` in ordinal order, as its sequence files store them, and checks
/// them: a reader error is NCBI's error of the preliminary search (`search_read_error`: NCBI
/// reads every sequence there); a sequence `program` cannot search as NCBI does is LOSAT's
/// refusal (`protein_defect`). The number of residues of each sequence is handed to
/// `each` (ordinal id, residues) and its bytes are dropped with its block. BLASTX's passes
/// (`blastx/x_db_stream.rs`) check the blocks they read the same way and take this order's first
/// error where one fails (`BlastxDatabase::x_check_stores`). NCBI searches the stored bytes in place
/// (blast_engine.c:1404, `eBlastEncodingProtein`) and its traceback and composition redo read
/// them again; the passes read the bytes NCBI does.
pub(crate) fn x_check_protein_stores(
    db: &SeqDb,
    program: &str,
    mut each: impl FnMut(u32, usize),
) -> Result<()> {
    let mut next_ordinal = 0u32;
    while let Some(range) = db.next_block(next_ordinal, PROTEIN_STORE_BLOCK_BYTES) {
        let block = db
            .read_protein_search_block(range)
            .map_err(|error| search_read_error(error, program))?;
        for i in 0..block.len() {
            let with_sentinels = block.protein_with_sentinels(i);
            let ordinal = range.first_ordinal + i as u32;
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1425-1432
            // No NCBI counterpart: LOSAT's stored-byte check (`x_check_protein_stores`). Proteins
            // with non-positive NCBI 32-bit length are skipped by NCBI and returned as `[0, 0]` by
            // `read_protein_search_block`, so skip byte validation and report length 0.
            if with_sentinels.len() == 2 {
                each(ordinal, 0);
                continue;
            }
            protein_defect(with_sentinels)
                .map_err(|defect| defect.refusal(db.oid(ordinal), program))?;
            each(ordinal, with_sentinels.len() - 2);
        }
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
        if block.stopped_at_negative() {
            break;
        }
        next_ordinal = range.end_ordinal();
    }
    Ok(())
}

#[cfg(test)]
#[path = "database_tests.rs"]
mod tests;

/// The prefix of a run's posts ([`TaxdbRun::prefix`]).
#[derive(Clone, Copy, Debug, Default)]
enum RunPrefix {
    /// The program's name in lower case.
    #[default]
    Program,
    /// NCBI's name of the running application, in lower case, where it is not the program's
    /// own: the application of a command line that runs another program's search strategy
    /// ([`TaxdbRun::running`]).
    App(&'static str),
    /// No prefix: blast_formatter sets none ([`TaxdbRun::unprefixed`]).
    Unset,
}

/// The taxonomy database of a run (`CTaxDBFileInfo`, a static of NCBI's `GetTaxNames`) and the
/// lookups the volumes have made (`CSeqDBVol::x_GetTaxonomy` caches them per volume), in the
/// order in which LOSAT records them ([`TaxdbRun::load`]).
///
/// NCBI's cache of a volume has 256 slots, one per `taxid & 255` (`CSeqDBVol::m_TaxCache`,
/// below): a lookup asks the taxonomy database where its slot holds nothing or another taxid,
/// and the taxid then takes the slot. Of the texts a lookup can write, those of opening come once per
/// process and only the offset error of the last entry (`TaxDb::offset_error_taxid`, `L`) comes
/// again at each lookup that misses, so the record keeps what decides the bytes
/// ([`VolumeLookups`]): per volume what `L`'s slot holds, which only the lookups of `L` and of
/// another positive taxid of its slot change; the taxonomy database is asked where `L` misses, and
/// at every other lookup only where a lookup can fault ([`TaxdbRun::volume_load`]). A run whose
/// volumes hold no such other taxid looks `L` up once per volume, in any order.
///
/// On a database with a volume that holds `L` and another taxid of its slot
/// ([`TaxdbRun::cache_collision`]), a batch's prefetch follows the slot in NCBI's order of its
/// loads, by the keys of their Seq-id handles; loads of one key, which NCBI orders by the
/// addresses of the handles' infos, are refused only where their order changes the texts or
/// leaves the slot to a later load's texts ([`prefetch_slot_plan`]). The reports' reads where a
/// prefetch is off ([`subject_read_texts`], [`prefetch_messages`]) and, in the XML2 and JSON
/// formats, a report with a subject that has a positive taxid ([`read_reported_taxonomy`]) are
/// refused on such a database where NCBI first fetches a subject. psiblast's PSSM
/// reads its subjects one by one in a known order after each query's report
/// ([`pssm_load_texts`]), so its loads follow the slot; there only a read of a sequence that the
/// run loaded before, which NCBI's scope may keep or load again, is refused where the two give
/// other bytes ([`VolumeLookups::offset_slot`]).
///
/// It lives on the database of the search, so a `run_local` call that writes outfmt 15 and 16
/// of one `-db` search shares it: the open and the volume-lookup messages are written for the
/// first of the two only (the CLI writes one format). NCBI, which runs each format alone, writes
/// them for both; the ABI callers that ask for both do not see them twice.
///
/// A later search of a held database ([`TaxdbRun::begin_search`]) keeps what the searches before
/// read of the taxonomy database's files here, and makes the records of its own lookups and loads
/// again. The files themselves are the database's (`SeqDb::taxdb`), open once for its searches and
/// their readers. The texts of opening come once per run: a later query batch of the run goes on
/// where the batches before left them ([`OpeningBefore`]); a search that stands for a run of its
/// own (another format's) gets them again.
#[derive(Default)]
pub(crate) struct TaxdbRun {
    lazy: std::sync::OnceLock<std::sync::Arc<crate::seqdb::taxdb::LazyTaxDb>>,
    volume_lookups: std::sync::Mutex<VolumeLookups>,
    found: std::sync::OnceLock<bool>,
    /// What the lookups of the run can write ([`TaxdbRun::prefetch_texts`]).
    texts: std::sync::OnceLock<PrefetchTexts>,
    /// The volumes where NCBI's cache can make the fetches write the offset error more than once,
    /// with the refusal of the reads of such a run as a reader's refusal
    /// ([`TaxdbRun::cache_collision`]); boxed, as only a damaged taxonomy database has them.
    collision: std::sync::OnceLock<Option<Box<CacheCollision>>>,
    /// The texts of opening the database when the rows of a tabular report opened it, kept for
    /// those rows ([`TaxdbRun::open_for_rows`], [`tabular_names`]).
    rows_open: std::sync::OnceLock<std::sync::Arc<std::sync::Mutex<Vec<String>>>>,
    /// NCBI's places after the loads of the run's batches, rounds and PSSM reads that the program
    /// recorded (`TaxdbRun::note_loaded`, `report::db_subject::ScopeRecord`), one record per throw
    /// answer of the run's formats ([`AnswerRecords`]).
    loaded: AnswerRecords,
    /// Whether a prefetch of the run can stop, so that the run keeps `loaded`
    /// ([`TaxdbRun::prefetch_can_stop`]), decided once.
    can_stop: std::sync::OnceLock<bool>,
    /// Whether every load of a sequence with a positive taxid throws
    /// ([`TaxdbRun::load_throws`]), decided once.
    load_throws: std::sync::OnceLock<bool>,
    /// The texts of the loads that the model of the reads placed where NCBI makes no load
    /// ([`TaxdbRun::load_texts`], `report::query_warnings::LoadTexts`).
    load_texts: std::sync::Arc<crate::report::query_warnings::LoadTexts>,
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:126
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:128
    // NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:100
    /// The prefix that every text of the run's lookups names (`SetDiagPostPrefix`, set once per
    /// process by the application, [`TaxdbRun::prefix`]).
    app: RunPrefix,
    /// Where the query batches of the run before this search left the texts of opening
    /// ([`TaxdbRun::begin_search`]); [`TaxdbRun::restart`] goes back to it.
    opening_before: OpeningBefore,
    /// Whether calls of the run before this one loaded sequences that no record here holds
    /// ([`TaxdbRun::note_calls_before`]).
    calls_before: bool,
    /// Whether XML2/JSON taxonomy reads (`read_reported_taxonomy`) belong to a secondary format
    /// behind a non-XML2 first format (e.g. a library call requesting `["5", "16"]` or `["6", "16"]`).
    /// On a cache-colliding volume (`TaxdbRun::cache_collision`), secondary XML2/JSON is refused
    /// (`TaxdbRun::refuse_cache_collision`); non-collision runs still share the run's taxonomy
    /// handle, open state, volume lookups, and `calls_before`.
    separate_xml2: bool,
    /// The state of the run alone of the formats of each other answer of NCBI's `s_PreFetchSeqs`
    /// that the model of the call's loads keeps apart from the run's, by answer
    /// ([`TaxdbRun::as_answer_run`]).
    answer_runs: std::sync::Mutex<Vec<(usize, AnswerRun)>>,
}

/// What of a run's lookups and loads the order of its batches' prefetches decides, for NCBI's run
/// alone of the formats of another answer than the call's first format's
/// ([`TaxdbRun::as_answer_run`]): the volume lookups ([`VolumeLookups`]), whether the handle has
/// handed over the texts of opening (`LazyTaxDb::swap_handed`), the posts of NCBI's warning of
/// a UTF8String header (`SeqDb::swap_utf8_run`) and the texts of its loads that NCBI does not make
/// (`TaxdbRun::load_texts`, `LoadTexts::swap`). A new run's looked nothing up.
#[derive(Default)]
struct AnswerRun {
    lookups: VolumeLookups,
    handed: bool,
    utf8: crate::seqdb::Utf8RunState,
    texts: crate::report::query_warnings::LoadTexts,
}

impl AnswerRun {
    /// The run as it is now, with a ledger of its own ([`TaxdbRun::mark`]).
    fn marked(&self) -> Self {
        let texts = crate::report::query_warnings::LoadTexts::default();
        texts.restore(self.texts.mark());
        AnswerRun {
            lookups: self.lookups.clone(),
            texts,
            ..*self
        }
    }
}

/// Where the query batches of a run left the texts of opening its taxonomy database, for the
/// search of a later batch ([`TaxdbRun::begin_search`]); the default for the run's first search.
#[derive(Default)]
struct OpeningBefore {
    /// Whether a lookup took the texts (`LazyTaxDb::handed`), so that none does again.
    handed_over: bool,
    /// [`VolumeLookups::looked_up`] of the batches before: a load of theirs opened the database.
    looked_up: bool,
    /// The texts that no row has written yet ([`TaxdbRun::rows_open`]), for the next that asks.
    for_rows: Vec<String>,
}

/// The run's records of its loads ([`TaxdbRun`]'s), one per throw answer of its formats
/// (`report::db_subject::FormatAnswers`, by answer: `FormatAnswers::FIRST`'s first), so that the
/// walks of each answer read and note what that answer's run, NCBI's run of its formats alone,
/// loaded (line RG item X7-2h, lead answer L14). Never empty: a run of one answer has one record.
/// The answers' index is the run's: the open of the database makes a record for each of the run's
/// answers ([`TaxdbRun::set_record_keeps_scope`]), and every call walks the same answers by it.
struct AnswerRecords(std::sync::RwLock<Vec<crate::report::db_subject::SharedRecord>>);

impl Default for AnswerRecords {
    fn default() -> Self {
        AnswerRecords(std::sync::RwLock::new(vec![
            crate::report::db_subject::SharedRecord::default(),
        ]))
    }
}

impl AnswerRecords {
    /// The record of answer `answer`. A database opened without the formats of the calls that walk
    /// its loads (deltablast's domain database, whose domain sections are deltablast's reports)
    /// has one record until a call walks a later answer: that answer's record, and those before
    /// it, start as copies of the first answer's as it is then, which is every answer's, as every
    /// call before had one answer and noted its walk in every record
    /// (`blastp::report_prep::record_answer_loads`).
    fn of(&self, answer: usize) -> crate::report::db_subject::SharedRecord {
        if let Some(record) = self.0.read().expect("the run's records").get(answer) {
            return record.clone();
        }
        let mut records = self.0.write().expect("the run's records");
        while records.len() <= answer {
            let first = records[0].read().expect("the run's record").clone();
            records.push(std::sync::Arc::new(std::sync::RwLock::new(first)));
        }
        records[answer].clone()
    }

    /// The number of answers that the run has records of.
    fn len(&self) -> usize {
        self.0.read().expect("the run's records").len()
    }

    /// A mark of each answer's record as it is now ([`TaxdbRun::mark`],
    /// `report::db_subject::ScopeRecord::mark`).
    fn marks(&self) -> Vec<crate::report::db_subject::ScopeRecordMark> {
        self.0
            .read()
            .expect("the run's records")
            .iter()
            .map(|record| record.read().expect("the run's record").mark())
            .collect()
    }

    /// Back to the records of `marks` ([`AnswerRecords::marks`], [`TaxdbRun::restore`]): the
    /// answers that the run had records of then, each as it was. A record only grows after a
    /// mark, so a reader that holds one (`LoadsBefore`, which reads the notes before its start)
    /// and started before the mark reads what it read; the walks that started after it are
    /// those of the calls that the return discards.
    fn restore(&self, marks: Vec<crate::report::db_subject::ScopeRecordMark>) {
        let mut records = self.0.write().expect("the run's records");
        records.truncate(marks.len());
        for (record, mark) in records.iter().zip(marks) {
            record.write().expect("the run's record").restore(mark);
        }
    }
}

/// The note of the loads of the query batch `batch`, `subjects`, in the record `record` (the
/// run's, `TaxdbRun::note_loaded`, or a stop's copy, [`TaxdbRun::loads_at_stop`]): its sequences
/// with parsed Seq-ids, with the batch's loads `held` that NCBI's places answered with another
/// sequence ([`TaxdbRun::note_loaded_with`]; `ScopeRecord::note_with`), none where it has neither,
/// and the order of the walk of the batch's loads where one ran (`order`,
/// `report::db_subject::WalkIds`); the one producer of a record's notes of batches.
fn note_batch<'s>(
    record: &mut crate::report::db_subject::ScopeRecord,
    batch: usize,
    subjects: impl IntoIterator<Item = PrefetchSubject<'s>>,
    (held, order): (
        &[&crate::report::db_subject::HeldLoad],
        Option<crate::report::db_subject::WalkIds>,
    ),
) {
    let parsed: Vec<&crate::report::db_subject::ParsedSubject> = subjects
        .into_iter()
        .filter_map(|subject| subject.parsed)
        .collect();
    if !parsed.is_empty() || !held.is_empty() {
        record.note_with(batch, parsed, held, order);
    }
}

/// What the lookups of a run's taxonomy database can write ([`TaxdbRun::prefetch_texts`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct PrefetchTexts {
    /// The positive taxid whose lookup writes the offset error (`TaxDb::offset_error_taxid`).
    offset_error_taxid: Option<i32>,
    /// Whether a lookup can fault: NCBI maps an empty `taxdb.btd` as a null pointer
    /// (`TaxDb::maps_null`).
    maps_null: bool,
    /// Whether opening the database writes texts (`TaxDb::open_messages`).
    opening: bool,
    /// Whether `taxdb.bti` is on the search path and `TaxDb::open` failed (`TaxdbRun::prefetch_texts`).
    open_failed: bool,
}

impl PrefetchTexts {
    /// What the lookups of the opened taxonomy database `taxdb` can write: the one producer for
    /// the search's loads ([`TaxdbRun::prefetch_texts`]) and the readers' ([`TaxdbRun::bioseq_loads`]).
    /// A lookup of the last entry's taxid that fails writes no offset error, and the null mapping
    /// and the texts of opening are the file's whatever that lookup gives: with an empty
    /// `taxdb.btd` its failure is NCBI's fault reading a record (an index whose search for that
    /// taxid ends on another entry), which the run's loads meet at their first lookup that reads
    /// one ([`TaxdbRun::volume_load`]).
    fn of(taxdb: &crate::seqdb::taxdb::TaxDb) -> Self {
        PrefetchTexts {
            // `x_GetTaxonomy` looks a positive taxid up only.
            offset_error_taxid: taxdb
                .offset_error_taxid()
                .ok()
                .flatten()
                .filter(|&taxid| taxid > 0),
            maps_null: taxdb.maps_null(),
            opening: !taxdb.open_messages().is_empty(),
            open_failed: false,
        }
    }

    /// Whether an opened taxonomy database has any text or fault to report.
    fn has_texts(self) -> bool {
        self.offset_error_taxid.is_some() || self.maps_null || self.opening
    }
}

/// The volumes of a run's database that hold the offset error's taxid `L` and another positive
/// taxid of its slot of NCBI's taxonomy cache of a volume ([`TaxdbRun::cache_collision`]).
#[derive(Debug)]
struct CacheCollision {
    /// `(path of taxdb.bti, reason)` of LOSAT's refusals, which names the first such volume.
    refusal: (std::path::PathBuf, String),
    /// Every such volume, by index in the database ([`TaxdbRun::collision_volume`]).
    volumes: Vec<usize>,
}

/// The size 256 of `CSeqDBVol::m_TaxCache`: the slots of a volume's taxonomy cache.
const TAX_CACHE_SLOTS: i32 = 256;

/// The slot of NCBI's taxonomy cache of a volume that `taxid` takes (`CSeqDBIntCache::Lookup`,
/// `key` ANDed with one less than the size of `m_Slots`).
fn tax_cache_slot(taxid: i32) -> i32 {
    taxid & (TAX_CACHE_SLOTS - 1)
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:77-79
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:555-575
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:93-95
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:2326-2369
// NCBI reference (598d8ae6): c++/src/objmgr/data_loader.cpp:984-987
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:434-437
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1111-1149
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
// A sequence that NCBI's BLAST database data loader loaded stays loaded while a handle holds it.
// A batch's prefetch links every sequence it loads to the Bioseq it adds to the scope, which holds
// them to the scope's reset after the batch; a report that reads with the prefetch off drops each
// handle after its read. Released, a sequence goes to the scope's queue of 10
// (`OBJMGR_SCOPE_AUTORELEASE_SIZE`; the loader lets its sequences be unloaded); one pushed out of
// that queue, and every one at the reset of the formatter's scope after each query batch (not in
// BLAST XML), goes to the data source's cache of 10 (`OBJMGR_BLOB_CACHE`, the smaller of it and the
// loader's own limit, which has none), whose oldest is dropped when it holds more. A read of a
// sequence that is in neither loads it again (its taxonomy lookups run again); one in either loads
// nothing.
/// The sequences that NCBI's scope keeps in its queue of released sequences, and the data source
/// in its cache, each (cited above): a released sequence is dropped only after this many others
/// were released after it twice over. LOSAT assumes NCBI's default object manager cache sizes and
/// ignores `OBJMGR_*` environment variables (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` approved
/// exception 15).
const RELEASED_KEPT: usize = 10;

/// Whether NCBI keeps every sequence of `db` that a run loads, so that a read again of one by the
/// same Seq-align id loads nothing: the data source's cache is dropped from only where it holds
/// more than [`RELEASED_KEPT`] sequences, so a database of no more sequences than that never loses
/// one.
fn keeps_every_load(db: &SeqDb) -> bool {
    db.num_oids() as usize <= RELEASED_KEPT
}

/// Whether a report's read of a sequence of `db` with the prefetch off may come after NCBI dropped
/// a sequence that the run read before, so that a later read loads it again where LOSAT does not
/// model it (a report's second read of a subject): each read releases what it read, and a
/// released sequence is dropped only after more than the scope's queue and the data source's cache
/// hold together ([`RELEASED_KEPT`]), so a database of no more sequences than that loses none.
fn reads_may_load_again(db: &SeqDb) -> bool {
    db.num_oids() as usize > 2 * RELEASED_KEPT
}

/// The lookups of a run at a query block's start ([`TaxdbRun::mark`]).
pub(crate) struct TaxdbMark {
    /// Whether the run's handle had handed over the texts of opening; `None`: no handle yet.
    handed: Option<bool>,
    volume_lookups: VolumeLookups,
    /// The rows' texts; `None`: none kept yet.
    rows_open: Option<Vec<String>>,
    load_texts: crate::report::query_warnings::LoadTextsMark,
    /// A mark of the run's records of loads (`TaxdbRun::loaded`), which the calls of the block's
    /// batches note (EXPERIMENT LOSAT_X_BPQBLOCK, `blastp::report_prep::record_loads`).
    loaded: Vec<crate::report::db_subject::ScopeRecordMark>,
    /// The runs of the other answers' formats (`TaxdbRun::as_answer_run`).
    answer_runs: Vec<(usize, AnswerRun)>,
}

/// The volume lookups of a run ([`TaxdbRun`]), in the order in which LOSAT records them
/// ([`TaxdbRun::load`]): only what decides the texts of opening and of the offset error, which
/// only a taxonomy database that writes such texts records ([`TaxdbRun::records_lookups`]).
/// Nothing grows with the taxids looked up.
#[derive(Clone, Default)]
struct VolumeLookups {
    /// By volume, what the slot of the offset error's taxid holds ([`OffsetSlot`]); only where
    /// the taxonomy database has that error.
    offset_slots: rustc_hash::FxHashMap<usize, OffsetSlot>,
    /// The blobs ([`BlobName`]), by the ordinal id of their sequence, whose loads looked up a
    /// taxid of that slot: a later read by the same Seq-id handle may find the blob in NCBI's
    /// scope or data source and load nothing, or load it again; one by another id is a load of
    /// its own, unless NCBI's scope still holds a Bioseq of those blobs for that id
    /// ([`VolumeLookups::blob_read`]).
    slot_blobs: rustc_hash::FxHashMap<u32, Vec<SlotBlob>>,
    /// A run of a program without NCBI's object manager ([`TaxdbRun::sequential`]): every read
    /// of a sequence is a load (`CSeqDB::GetBioseq`), a read again too.
    sequential: bool,
    /// NCBI keeps every sequence that the run loads across scope resets ([`keeps_every_load`] of
    /// the run's database, set at each use, [`TaxdbRun::volume_lookups`]): a read again loads
    /// nothing.
    kept: bool,
    /// NCBI keeps every sequence released in the current live scope until `ResetScopeHistory`
    /// (`!reads_may_load_again` of the run's database: at most `2 * RELEASED_KEPT` sequences,
    /// set at each use, [`TaxdbRun::volume_lookups`]).
    in_scope_kept: bool,
    /// Whether NCBI's formatter keeps its scope across query batches (`RunThrow::keeps_scope`:
    /// BLAST XML, outfmt 5), so [`Self::reset_scope`] leaves the scope intact.
    keeps_scope: bool,
    /// While the loads of one batch's prefetch are walked ([`Self::prefetch_slots`]): the number
    /// of blobs that each sequence had before it, the only ones that [`Self::blob_read`] meets
    /// (NCBI's prefetch asks its scope only for the ids that it resolved before, then its loader
    /// for every other handle: no blob of one prefetch stands in for another of it).
    prefetch_from: Option<rustc_hash::FxHashMap<u32, usize>>,
    /// Whether a load of the run looked a positive taxid up ([`TaxdbRun::load`]): the run's first
    /// lookup opened the taxonomy database and wrote its texts of opening. Only where the
    /// taxonomy database writes texts of opening or the offset error.
    looked_up: bool,
    /// The record as the prefetch of each query batch began, by the batch's number
    /// (`TaxdbRun::note_prefetch`, [`SlotsAt::BeforePrefetchOf`]).
    before_prefetch: rustc_hash::FxHashMap<usize, BeforePrefetch>,
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3299 (`x_GetBioseqHandlesSorted`)
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    // A prefetch resolves in its scope the ids that the scope resolved before, which holds what it
    // read until `ResetScopeHistory` (never in BLAST XML), and asks the data source for the others.
    /// Whether NCBI's live scope may hold a blob that `slot_blobs` does not name: a prefetch or a
    /// read of the run since the scope's last reset ([`Self::reset_scope`], which never clears it
    /// where the run keeps its scope), whose sequences may look no taxid of the slot up
    /// ([`TaxdbRun::note_scope_read`]). Without one, a load of a failed prefetch asks NCBI's data
    /// source for its blob whatever it loads ([`Self::release_failed`]).
    unrecorded_reads: bool,
}

/// What a run's record of its lookups ([`VolumeLookups`]) held as the prefetch of a query batch
/// began ([`TaxdbRun::note_prefetch`]): what decides the texts of the batch's prefetch loads, for
/// the checks after it ([`SlotsAt::BeforePrefetchOf`]).
#[derive(Clone, Default)]
struct BeforePrefetch {
    /// [`VolumeLookups::looked_up`] then.
    looked_up: bool,
    /// By volume, what the slot of the offset error's taxid held then.
    holds: rustc_hash::FxHashMap<usize, SlotHolds>,
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:209-209
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:441-462
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:2224-2246
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:986-1006
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1489-1491
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-882
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1769-1785
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1371
// NCBI's data source answers an id by its BLAST database data loader first, which names a blob by
// the OID with the id's Seq-id handle and loads a blob that the data source does not hold. A read
// of the reports finds a Bioseq that the scope holds without the loader, by the ids of that
// Bioseq (those of the definition line that its load targeted) or a handle that matches the id; a
// prefetch only by an id that the scope resolved before, and asks the loader for the batch's
// other handles. So a read of a sequence by another Seq-align id than its loads before is a load
// of its own where no Bioseq of those loads holds that id, and in one prefetch always (probe of
// line NP item O4b2-7, `tm_hd` and `tm_hdr`, four heap layouts: `gb|XYZ00002.1|` of the second
// volume, which the loader gives as the first sequence that holds it in its second line, looks
// that sequence's slot up again after its load by `gb|AAA00001.1|`: twice; with the handles'
// order the other way round, once).
/// NCBI's name of the blob that a load of a sequence reads for a Seq-align id
/// ([`VolumeLookups::offset_slot`]): the id's Seq-id handle, and the keys by which NCBI's scope
/// matches that id with the ids of a Bioseq that it holds ([`blob_name`]).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
struct BlobName {
    /// The key of the id's `CSeq_id_Handle` (`seqid::mask_handle::mask_handle_key`); `None`
    /// where NCBI makes a new handle at each call (a Textseq-id with neither accession nor name)
    /// or where no pure function knows it (a giim id).
    handle: Option<Vec<u8>>,
    /// The id's scope keys (`defline_set::scope_keys`) and its weak keys
    /// (`id_scope::weak_keys`).
    finds: (Vec<u64>, Vec<u64>),
    /// The keys of the ids of the blob's Bioseq (the definition line that the load targets).
    holds: BioseqKeys,
}

/// The keys of the ids of a Bioseq by which NCBI's scope finds it for an id ([`BlobName`]): their
/// handles, their scope keys, and the keys that weak matches find (`id_scope::kind_keys`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
struct BioseqKeys {
    handles: Vec<Vec<u8>>,
    scope: Vec<u64>,
    kinds: Vec<u64>,
}

impl BlobName {
    /// Whether NCBI's scope can give the Bioseq whose ids have the keys `bioseq` for this id
    /// without a load: one of its handle, an id that the scope takes for it, or a weak match.
    fn found_in(&self, bioseq: &BioseqKeys) -> bool {
        self.handle
            .as_ref()
            .is_some_and(|handle| bioseq.handles.contains(handle))
            || self.finds.0.iter().any(|key| bioseq.scope.contains(key))
            || self.finds.1.iter().any(|key| bioseq.kinds.contains(key))
    }
}

/// A blob of [`VolumeLookups::slot_blobs`]: its handle, its Bioseq's keys ([`BlobName`]), and
/// its scope lifetime state.
#[derive(Clone, Debug)]
struct SlotBlob {
    handle: Vec<u8>,
    holds: BioseqKeys,
    /// Whether NCBI loaded it for certain (else its scope may have given another blob's Bioseq
    /// for the id, so a later read by the handle may be its first load).
    sure: bool,
    /// Whether the blob's TSE is still indexed in NCBI's live scope since the last
    /// `ResetScopeHistory` ([`VolumeLookups::reset_scope`]).
    in_scope: bool,
    /// Whether a succeeding prefetch in the current live scope linked the blob's TSE via
    /// `SetLinkUsedTSE` (`blast_aux.cpp:1144-1153`), pinning it until the scope is reset.
    pinned: bool,
    /// Whether NCBI's data source holds the blob in its cache of released blobs without the
    /// scope indexing it: a load of a prefetch whose lookup failed, which the scope never took
    /// and whose cache kept it ([`VolumeLookups::release_failed`]), until the end of the batch.
    cached: bool,
}

/// How a load of a blob meets the run's blobs before ([`VolumeLookups::blob_read`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum BlobRead {
    /// NCBI loads it.
    Fresh,
    /// NCBI holds it from a load before ([`VolumeLookups::kept`]): no load.
    Kept,
    /// A load or none, as NCBI's scope and data source decide: the blob was read before, or
    /// NCBI's scope can give another blob's Bioseq of the sequence for its id.
    Again,
}

/// NCBI's name of the blob of the sequence `blob` of `db` that a read by the Seq-align id of the
/// subject `by` loads ([`BlobName`]): the id's handle and keys, and the keys of the ids of the
/// definition line of `blob` that the load targets (`DeflineSet::bioseq_defline`; a sequence
/// without parsed Seq-ids is `gnl|BL_ORD_ID|<OID>`, its Bioseq's one id).
fn blob_name(db: &SeqDb, blob: u32, by: u32, program: &str) -> Result<BlobName> {
    use crate::seqid::ParsedSeqId;
    let ordinal_id = |ordinal: u32| {
        ParsedSeqId::General(crate::seqid::model::Dbtag {
            db: b"BL_ORD_ID".to_vec(),
            tag: crate::seqid::model::ObjectId::Id(db.oid(ordinal).get() as i32),
        })
    };
    let header = |ordinal: u32| {
        db.read_header(ordinal)
            .map_err(|error| database_error(error, program))
    };
    let id = match header(by)? {
        crate::seqdb::SequenceHeader::Parsed(set) => set.alignment_id().cloned(),
        crate::seqdb::SequenceHeader::Ordinal(_) => None,
    }
    .unwrap_or_else(|| ordinal_id(by));
    let line: Vec<ParsedSeqId> = match header(blob)? {
        crate::seqdb::SequenceHeader::Parsed(set) => set
            .bioseq_defline(&id)
            .map(|line| set.deflines[line].ids.clone())
            .unwrap_or_default(),
        crate::seqdb::SequenceHeader::Ordinal(_) => vec![ordinal_id(blob)],
    };
    let mut holds = BioseqKeys::default();
    for held in &line {
        holds.handles.extend(
            crate::seqid::mask_handle::mask_handle_key(held)
                .ok()
                .flatten(),
        );
        crate::seqid::defline_set::scope_keys(held, &mut holds.scope);
        crate::seqid::id_scope::kind_keys(held, &mut holds.kinds);
    }
    let mut finds = (Vec::new(), Vec::new());
    crate::seqid::defline_set::scope_keys(&id, &mut finds.0);
    crate::seqid::id_scope::weak_keys(&id, &mut finds.1);
    Ok(BlobName {
        handle: crate::seqid::mask_handle::mask_handle_key(&id)
            .ok()
            .flatten(),
        finds,
        holds,
    })
}

/// What the slot of the offset error's taxid `L` holds in a volume's taxonomy cache.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum SlotHolds {
    /// Nothing or another taxid of the slot: a lookup of `L` asks the taxonomy database.
    #[default]
    Other,
    /// `L`: a lookup of `L` finds it.
    Last,
    /// `L` or another taxid, as NCBI's scope kept a sequence read before or loaded it again.
    Either,
}

/// A load that put a taxid of the slot of the offset error's taxid there, other than that taxid.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct SlotFetch {
    /// The sequence loaded, by ordinal id.
    ordinal: u32,
    /// The other taxid.
    taxid: i32,
    /// Whether it was a read again of a sequence loaded before (NCBI may have loaded nothing).
    again: bool,
    /// Whether it was a load of a prefetch whose lookup of a Seq-align id failed, which NCBI may
    /// make before that failure or not at all ([`SlotLoad::maybe`]).
    maybe: bool,
}

/// The slot of the offset error's taxid in a volume's taxonomy cache.
#[derive(Clone, Copy, Debug, Default)]
struct OffsetSlot {
    holds: SlotHolds,
    /// The latest load that put another taxid of the slot there, for LOSAT's refusal.
    other: Option<SlotFetch>,
    /// Where `holds` is `Either` because of the order of a prefetch's loads
    /// ([`VolumeLookups::unordered_slot`]): two of them, for LOSAT's refusal.
    unordered: Option<SlotOrder>,
}

/// Two loads of one batch's prefetch in the same volume whose order NCBI takes from the addresses
/// of their Seq-id handles ([`load_before_stop`]), which LOSAT does not reproduce, named by its
/// refusal: `first` a load that looks up the offset error's taxid where the group has one (else
/// the group's first load), or the load read again; `second` another load, one that looks up
/// the other taxid `taxid` of the slot where the group has one (else `taxid` is the offset
/// error's).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct SlotOrder {
    first: u32,
    second: u32,
    taxid: i32,
}

/// A load of the sequence `ordinal` whose texts of the offset error NCBI's scope decides
/// ([`VolumeLookups::offset_slot`]): `again`, a read of a sequence loaded before, where keeping
/// it and loading it again give other texts; else a load after such a read. `after`: the load of
/// the other taxid of the slot before it.
///
/// `order`: the cause is the order of a prefetch's loads instead ([`SlotOrder`]): the load
/// `ordinal` is one of them where their order decides how often its offset error is written
/// (`ordinal == order.first`), else a later load that meets what that order left in the slot.
/// `unnamed`: the cause is the load's Seq-align id, whose Seq-id handle LOSAT does not know
/// ([`BlobName::handle`]): NCBI makes a new one at each read, each a load of its own.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct SlotUncertain {
    ordinal: u32,
    again: bool,
    after: Option<SlotFetch>,
    order: Option<SlotOrder>,
    unnamed: bool,
}

/// One load's lookups of the slot of the offset error's taxid ([`SlotHolds::walk`]).
struct SlotWalk {
    /// What the slot holds after them.
    holds: SlotHolds,
    /// Which lookups of the taxid of the offset error miss the slot (NCBI asks the taxonomy
    /// database again).
    misses: Vec<bool>,
    /// The last other taxid of the slot that they look up.
    other: Option<i32>,
}

impl SlotHolds {
    // NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/impl/seqdbgeneral.hpp:1184-1196
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1142-1182 (the
    // constructor's initializer that gives `m_TaxCache` 256 slots) and 1142-1182
    // A volume's cache (`CSeqDBIntCache`) keeps one taxid per slot `taxid & 255`, which a lookup
    // of another taxid of the slot clears; `x_GetTaxonomy` asks `GetTaxNames` where it misses.
    // `use_taxinfo_cache` is true on the main thread, where psiblast makes its PSSMs.
    /// The lookups `lookups` of one load (in `x_GetTaxonomy`'s order), from this state of the slot
    /// of the offset error's taxid `last`: a lookup of `last` misses where the slot holds another
    /// taxid, and takes the slot; a lookup of another taxid of the slot takes it. `Err` where a
    /// lookup of `last` meets `Either`, with the other taxid of the slot that this load looked up
    /// before it.
    fn walk(self, lookups: &[i32], last: i32) -> std::result::Result<SlotWalk, Option<i32>> {
        let mut holds = self;
        let mut misses = vec![false; lookups.len()];
        let mut other = None;
        for (index, &taxid) in lookups.iter().enumerate() {
            if taxid == last {
                match holds {
                    SlotHolds::Last => {}
                    SlotHolds::Other => {
                        misses[index] = true;
                        holds = SlotHolds::Last;
                    }
                    SlotHolds::Either => return Err(other),
                }
            } else if tax_cache_slot(taxid) == tax_cache_slot(last) {
                holds = SlotHolds::Other;
                other = Some(taxid);
            }
        }
        Ok(SlotWalk {
            holds,
            misses,
            other,
        })
    }
}

impl VolumeLookups {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1144-1153
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:555-575
    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:2326-2371
    /// Whether NCBI is guaranteed to keep `blob` loaded without asking the data loader again:
    /// it was loaded for certain (`sure`) and is either pinned in the current scope by a
    /// succeeding prefetch (`pinned`), kept in the data source's cache across resets (`kept`),
    /// or kept in the current live scope's queue + data source cache (`in_scope && in_scope_kept`)
    /// or in that cache alone from a failed prefetch (`cached`, [`Self::release_failed`]).
    fn blob_kept(&self, blob: &SlotBlob) -> bool {
        blob.sure
            && (blob.pinned || self.kept || ((blob.in_scope || blob.cached) && self.in_scope_kept))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2638-2653
    /// Mirrors `CBlastFormat::ResetScopeHistory` at the end of a query batch: clears `in_scope`
    /// and `pinned` on every recorded blob unless `keeps_scope` is set (BLAST XML, outfmt 5), and
    /// takes a blob that a failed prefetch left in the data source's cache (`cached`) for one
    /// that NCBI may have dropped since (a read again is a load or none unless NCBI keeps every
    /// load, `kept`).
    fn reset_scope(&mut self) {
        for blobs in self.slot_blobs.values_mut() {
            for blob in blobs {
                // What a failed prefetch left in the data source's cache is followed to the end of
                // its batch only ([`Self::release_failed`]).
                blob.cached = false;
                if !self.keeps_scope {
                    blob.in_scope = false;
                    blob.pinned = false;
                }
            }
        }
        // The scope that the reset empties holds no read of the run.
        if !self.keeps_scope {
            self.unrecorded_reads = false;
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:453-462
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1769-1785
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2638-2653
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:540-551
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:885-953
    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1489-1517
    // A sequence that no fetch of the run has loaded is loaded (`x_LoadData`, whose
    // `CCachedSequence` asks `GetBioseqNoData` and so `x_GetTaxonomy`). One loaded before may
    // still be in NCBI's scope or data source, which then gives it without a load, or have been
    // released: review 4 of line DBID pssmread found a second query's PSSM loading a sequence again
    // after 40 other included subjects and not after none (`cc_big40`, `cc_ac`), which LOSAT does
    // not model. After `ResetScopeHistory` (`m_Scope->ResetDataAndHistory`), only blobs looked up
    // by the same `(oid, handle)` can hit `CDataSource::m_Blob_Map`; another handle cannot match a
    // cleared scope (`in_scope == false`) and is loaded fresh.
    /// How a load of the sequence `ordinal` by the blob name `name` (with a handle) meets the
    /// blobs of the run before whose loads looked up a taxid of the slot (`slot_blobs`): the same
    /// handle's blob is held where [`Self::blob_kept`] holds (`Kept`), else a load or none
    /// (`Again`); another handle's is `Kept` during a report read (`!in_prefetch`) when at least
    /// one `in_scope` blob holds that exact handle in its Bioseq (`holds.handles`) and every such
    /// `in_scope` blob satisfies [`Self::blob_kept`] (`x_FindBestTSEInIndex` picks the earliest
    /// loaded matching TSE), `Again` where an `in_scope` blob's Bioseq can match it
    /// ([`BlobName::found_in`]), and `Fresh` otherwise (including whenever all earlier blobs were
    /// cleared by `ResetScopeHistory`). In a prefetch, only the blobs before it count
    /// ([`Self::prefetch_from`]). A sequential run loads at every read.
    fn blob_read(&self, ordinal: u32, name: &BlobName) -> BlobRead {
        if self.sequential {
            return BlobRead::Fresh;
        }
        let (Some(blobs), Some(handle)) = (self.slot_blobs.get(&ordinal), &name.handle) else {
            return BlobRead::Fresh;
        };
        let in_prefetch = self.prefetch_from.is_some();
        let blobs = match &self.prefetch_from {
            Some(from) => &blobs[..from.get(&ordinal).copied().unwrap_or(0)],
            None => &blobs[..],
        };
        if let Some(same) = blobs.iter().find(|blob| &blob.handle == handle) {
            return if self.blob_kept(same) {
                BlobRead::Kept
            } else {
                BlobRead::Again
            };
        }
        if !in_prefetch {
            let mut exact = blobs
                .iter()
                .filter(|blob| blob.in_scope && blob.holds.handles.contains(handle))
                .peekable();
            if exact.peek().is_some() && exact.all(|blob| self.blob_kept(blob)) {
                return BlobRead::Kept;
            }
        }
        if blobs
            .iter()
            .any(|blob| blob.in_scope && name.found_in(&blob.holds))
        {
            BlobRead::Again
        } else {
            BlobRead::Fresh
        }
    }

    /// Marks the existing blob of `ordinal` matching `name.handle` as attached to the current live
    /// scope (and pinned when `pins` is true) after a [`BlobRead::Kept`] hit. Does nothing when
    /// `Kept` came from another blob's `holds.handles` (which is already in scope).
    fn touch_same_handle(&mut self, ordinal: u32, name: &BlobName, pins: bool) {
        let Some(handle) = &name.handle else {
            return;
        };
        if let Some(same) = self
            .slot_blobs
            .get_mut(&ordinal)
            .and_then(|blobs| blobs.iter_mut().find(|blob| &blob.handle == handle))
        {
            same.in_scope = true;
            same.cached = false;
            if pins {
                same.pinned = true;
            }
        }
    }

    /// Records the blob `name` of the sequence `ordinal` as loaded (`sure`) or maybe loaded
    /// ([`SlotBlob`]) in the current live scope (and pinned when `pins` is true), or updates its
    /// scope flags when its handle already has a blob of the sequence.
    fn record_blob(&mut self, ordinal: u32, name: &BlobName, sure: bool, pins: bool) {
        let Some(handle) = &name.handle else {
            return;
        };
        let blobs = self.slot_blobs.entry(ordinal).or_default();
        if let Some(same) = blobs.iter_mut().find(|blob| &blob.handle == handle) {
            same.in_scope = true;
            same.cached = false;
            if pins {
                same.pinned = true;
            }
        } else {
            blobs.push(SlotBlob {
                handle: handle.clone(),
                holds: name.holds.clone(),
                sure,
                in_scope: true,
                pinned: pins,
                cached: false,
            });
        }
    }

    /// Which of the lookups `lookups` of a load of the sequence `ordinal` in the volume `volume`
    /// by the blob name `name` ([`BlobName`]: NCBI's blob of the Seq-align id that reads it) ask
    /// the taxonomy database again for the taxid of the offset error `last` (a lookup that
    /// misses the slot after an earlier lookup of `last` in the volume), as NCBI's cache of the
    /// volume holds the slot of `last` after the lookups recorded before. A first load of a blob
    /// follows the slot ([`Self::blob_read`]: also another Seq-align id's read of a sequence
    /// loaded before, where no Bioseq of its blobs holds that id). A read again of a blob whose
    /// load looks up a taxid of the slot, or of one whose Bioseq NCBI's scope can give instead, is
    /// a load or none, as NCBI's scope decides: where loading it gives a text, LOSAT's refusal;
    /// else no text, and the slot holds what either leaves (`Either` where they differ). Where
    /// NCBI keeps every sequence of the run (`kept`), a read again of a blob it loaded for certain
    /// loads nothing: no lookup, the slot as it was. `Err` names the load that is not certain
    /// ([`SlotUncertain`]), also one by an id whose handle LOSAT does not know (`unnamed`: NCBI
    /// loads a blob at each read). In a sequential run every read is a first load: the slot is
    /// followed, never `Err`.
    fn offset_slot(
        &mut self,
        volume: usize,
        ordinal: u32,
        name: &BlobName,
        lookups: &[i32],
        last: i32,
    ) -> std::result::Result<Vec<bool>, SlotUncertain> {
        self.offset_slot_with_pins(volume, ordinal, name, lookups, last, false)
    }

    /// [`Self::offset_slot`], also pinning the blob in the current live scope when `pins` is true
    /// (for a prefetch load that `CSeqMap::CanResolveRange` links via `AddUsedTSE`).
    fn offset_slot_with_pins(
        &mut self,
        volume: usize,
        ordinal: u32,
        name: &BlobName,
        lookups: &[i32],
        last: i32,
        pins: bool,
    ) -> std::result::Result<Vec<bool>, SlotUncertain> {
        // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1769-1785
        // The read resolves its id in the scope, where a later prefetch finds it whatever its taxids
        // (`unrecorded_reads`).
        self.unrecorded_reads = true;
        let in_slot = |taxid: i32| tax_cache_slot(taxid) == tax_cache_slot(last);
        if !lookups.iter().any(|&taxid| in_slot(taxid)) {
            return Ok(vec![false; lookups.len()]);
        }
        let before = self.offset_slots.get(&volume).copied().unwrap_or_default();
        if !self.sequential && name.handle.is_none() {
            return Err(SlotUncertain {
                ordinal,
                again: false,
                after: before.other,
                order: None,
                unnamed: true,
            });
        }
        let read = self.blob_read(ordinal, name);
        if read == BlobRead::Kept {
            self.touch_same_handle(ordinal, name, pins);
            return Ok(vec![false; lookups.len()]);
        }
        let again = read == BlobRead::Again;
        self.record_blob(ordinal, name, !again, pins);
        let slot = self.offset_slots.entry(volume).or_default();
        let uncertain = |own: Option<i32>| SlotUncertain {
            ordinal,
            again,
            after: own
                .map(|taxid| SlotFetch {
                    ordinal,
                    taxid,
                    again,
                    maybe: false,
                })
                .or(before.other),
            order: before.unordered,
            unnamed: false,
        };
        let walk = before.holds.walk(lookups, last).map_err(uncertain)?;
        if !again {
            slot.holds = walk.holds;
            // A walk with a lookup of the slot leaves `L` or another taxid there.
            slot.unordered = None;
            if let Some(taxid) = walk.other {
                slot.other = Some(SlotFetch {
                    ordinal,
                    taxid,
                    again: false,
                    maybe: false,
                });
            }
            return Ok(walk.misses);
        }
        if let Some(index) = walk.misses.iter().position(|&miss| miss) {
            let own = lookups[..index]
                .iter()
                .rev()
                .find(|&&taxid| taxid != last && in_slot(taxid))
                .copied();
            return Err(uncertain(own));
        }
        if walk.holds != before.holds {
            slot.holds = SlotHolds::Either;
            slot.unordered = None;
            if let Some(taxid) = walk.other {
                slot.other = Some(SlotFetch {
                    ordinal,
                    taxid,
                    again: true,
                    maybe: false,
                });
            }
        }
        Ok(vec![false; lookups.len()])
    }

    /// The misses of the loads `loads` of one batch's prefetch that look a taxid of the slot of
    /// the offset error's taxid `last` up ([`SlotLoad`]), by the ordinal id of the reported
    /// subject, in NCBI's order of the prefetch's loads (cited above [`LoadBeforeStop`]): by the
    /// keys of their Seq-id handles, loads of one key (`order`) in the order of the addresses of
    /// the handles' infos, which LOSAT does not reproduce (all of a volume's loads where
    /// `unordered`: the batch has more than [`PREFETCH_ONE_MAP_IDS`] distinct Seq-align ids, or
    /// such a load's id is another subject's too). A load of its own key follows the slot
    /// ([`VolumeLookups::offset_slot_with_pins`]); loads of one key are one step
    /// ([`Self::unordered_slot`]). A blob of the prefetch is loaded whatever the prefetch loaded
    /// before it ([`Self::prefetch_from`]). Each load's [`SlotLoad::pins`] records whether
    /// `CSeqMap::CanResolveRange` pins its TSE in the live scope. `failed`: where a lookup of the
    /// batch's Seq-align ids failed, every load that LOSAT's model makes ([`FailedLoad`]), whose
    /// blobs the scope never takes ([`Self::release_failed`]). `Err`: the volume and the load
    /// whose texts NCBI's order or scope decides.
    fn prefetch_slots(
        &mut self,
        loads: &[SlotLoad],
        unordered: impl Fn(usize) -> bool,
        last: i32,
        failed: Option<&[FailedLoad]>,
    ) -> std::result::Result<rustc_hash::FxHashMap<u32, Vec<bool>>, (usize, SlotUncertain)> {
        self.prefetch_from = Some(
            self.slot_blobs
                .iter()
                .map(|(&ordinal, blobs)| (ordinal, blobs.len()))
                .collect(),
        );
        // What the scope and the data source held before the walk decides which loads go
        // through the data source (the walk records the prefetch's own blobs).
        let releases: Vec<FailedRelease> = match failed {
            Some(made) => made
                .iter()
                .map(|made| self.failed_release(loads, made))
                .collect(),
            None => Vec::new(),
        };
        let misses = self.prefetch_walks(loads, unordered, last);
        self.prefetch_from = None;
        if let (Ok(_), Some(made)) = (&misses, failed) {
            self.release_failed(loads, made, &releases);
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1110-1153
        // A prefetch that does not fail leaves every load in the scope (`unrecorded_reads`).
        self.unrecorded_reads = true;
        misses
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3299 (`x_GetBioseqHandlesSorted`)
    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:2000-2026
    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:2374-2396
    // The prefetch asks its scope for the ids that it resolved before, then the data source for
    // every other handle of the piece, which locks the blob that its loader loads or finds (taking
    // it out of the cache of released blobs, `x_SetLock`), each handle a blob of its own.
    /// How the load `made` of a prefetch whose lookup of a Seq-align id failed meets NCBI's data
    /// source ([`FailedRelease`]), by the blobs before the prefetch ([`Self::prefetch_from`]). A
    /// load of the slot (one of `loads`): a blob that the scope indexes for its handle is resolved
    /// there; one that only the data source holds, or a first load, goes through the data source
    /// where NCBI surely makes the load, and a first load that NCBI may make or not through it if
    /// made; any other read may. Another load: through the data source where NCBI surely makes it
    /// ([`FailedLoad::surely`]) and the scope has read nothing that the records do not name since
    /// its reset ([`Self::unrecorded_reads`]).
    fn failed_release(&self, loads: &[SlotLoad], made: &FailedLoad) -> FailedRelease {
        let Some(load) = loads.iter().find(|load| load.ordinal == made.ordinal) else {
            return if made.surely && !self.unrecorded_reads {
                FailedRelease::Released
            } else {
                FailedRelease::Maybe
            };
        };
        let Some(handle) = &load.name.handle else {
            return FailedRelease::Maybe;
        };
        let held = match self.blob_read(load.blob, &load.name) {
            BlobRead::Fresh => false,
            BlobRead::Kept => {
                let from = self
                    .prefetch_from
                    .as_ref()
                    .and_then(|from| from.get(&load.blob).copied())
                    .unwrap_or(0);
                let in_scope = self.slot_blobs.get(&load.blob).is_some_and(|blobs| {
                    blobs[..from]
                        .iter()
                        .any(|blob| &blob.handle == handle && (blob.in_scope || blob.pinned))
                });
                if in_scope {
                    return FailedRelease::Scope;
                }
                true
            }
            BlobRead::Again => return FailedRelease::Maybe,
        };
        match (load.maybe, held) {
            (false, _) => FailedRelease::Released,
            (true, false) => FailedRelease::Unheld,
            (true, true) => FailedRelease::Maybe,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:2000-2026
    // NCBI reference (598d8ae6): c++/src/objmgr/data_loader.cpp:764-769
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:974-999
    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:2326-2369
    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:2374-2396
    // `CDataSource::GetBlobs` holds the locks of the blobs that the prefetch's loads lock in its
    // local map of the batch's Seq-id handles until it returns them to the scope
    // (`CDataSource_ScopeInfo::GetBlobs`); a lookup that throws ends `CDataLoader::GetBlobs`
    // before that, so the map's destruction releases every blob that the loads before it locked,
    // whatever their taxids (one that the data loader loaded, or found in the data source's cache,
    // which takes it out of the cache: `x_SetLock`), into that cache of released blobs
    // (`x_ReleaseLastTSELock`), which takes each at its end and drops its oldest where it holds
    // more than `OBJMGR_BLOB_CACHE` (10, cited above `RELEASED_KEPT`): a blob is dropped where 10
    // or more are released after it, whatever the cache held before. The scope never indexes them,
    // and no `SetLinkUsedTSE` pins them. The map releases its entries from the largest key down:
    // probe `O4b2/impl10/r2` (NCBI 2.17.0, four heap layouts each, outfmt 0 and 5): of 11 loads of
    // taxid 99990 (`gb|FFF00011.1|` packed 11 to `gb|FFF00001.1|` packed 1) before the failed
    // lookup of `gnl|BL_ORD_ID|x050` (packed 50), the reports' read of `gb|FFF00011.1|` after a
    // load of taxid 150 of the same slot writes a second offset error (`pslotm_t5`: NCBI loads it
    // again), that of `gb|FFF00001.1|` none (`pslotr_t5`: the cache kept it); with `gb|FFF00001.1|`
    // of taxid 9606 (another slot), the same (`pslotmix_t5`), and of the failure's key, made or not
    // before 10 such loads, `gb|FFF00050.1|` is loaded again (`pslottie_t5`). Within the batch
    // nothing more is dropped where the scope keeps what it releases (`in_scope_kept`: the scope's
    // queue and the cache hold every blob).
    /// What NCBI's data source holds, after a prefetch whose lookup of a Seq-align id failed, of the
    /// blobs of its loads `loads` that look the slot up, among the loads that LOSAT's model makes,
    /// `made` ([`FailedLoad`], each met as `releases` says before the walk, [`FailedRelease`]): a
    /// blob that NCBI holds nowhere after [`RELEASED_KEPT`] others or more are released after it for
    /// certain (one released, or not made of a blob that NCBI did not hold) loses its record (a read
    /// again loads it); one released after fewer whatever NCBI made stays in the cache to the end of
    /// the batch ([`SlotBlob::cached`]); any other, and every load that NCBI may not make or whose
    /// id its scope may resolve, is a load or none at a read again (not `sure`). None of them is in
    /// the scope. A blob that a failed prefetch before left in the cache may be dropped by this one
    /// (no longer `cached`).
    fn release_failed(
        &mut self,
        loads: &[SlotLoad],
        made: &[FailedLoad],
        releases: &[FailedRelease],
    ) {
        if self.sequential || made.is_empty() {
            return;
        }
        for blobs in self.slot_blobs.values_mut() {
            for blob in blobs {
                blob.cached = false;
            }
        }
        for load in loads {
            let Some(at) = made.iter().position(|made| made.ordinal == load.ordinal) else {
                continue;
            };
            let release = releases[at];
            if release == FailedRelease::Scope {
                continue;
            }
            let (surely, most) = released_after(made, releases, at);
            let Some(handle) = &load.name.handle else {
                continue;
            };
            let Some(blobs) = self.slot_blobs.get_mut(&load.blob) else {
                continue;
            };
            let Some(index) = blobs.iter().position(|blob| &blob.handle == handle) else {
                continue;
            };
            // Released, or not made of a blob that NCBI held nowhere: dropped either way.
            let unheld = matches!(release, FailedRelease::Released | FailedRelease::Unheld);
            if unheld && surely >= RELEASED_KEPT {
                blobs.remove(index);
                continue;
            }
            let blob = &mut blobs[index];
            blob.in_scope = false;
            blob.pinned = false;
            blob.cached = release == FailedRelease::Released && most < RELEASED_KEPT;
            if !blob.cached {
                blob.sure = false;
            }
        }
    }

    /// [`Self::prefetch_slots`] once [`Self::prefetch_from`] is set.
    fn prefetch_walks(
        &mut self,
        loads: &[SlotLoad],
        unordered: impl Fn(usize) -> bool,
        last: i32,
    ) -> std::result::Result<rustc_hash::FxHashMap<u32, Vec<bool>>, (usize, SlotUncertain)> {
        let mut misses = rustc_hash::FxHashMap::default();
        let mut volumes: Vec<usize> = loads.iter().map(|load| load.volume).collect();
        volumes.sort_unstable();
        volumes.dedup();
        for volume in volumes {
            let all = unordered(volume);
            let mut members: Vec<&SlotLoad> =
                loads.iter().filter(|load| load.volume == volume).collect();
            // A sort that keeps the batch's order among loads of one key.
            members.sort_by_key(|load| if all { 0 } else { load.order });
            for group in members.chunk_by(|a, b| all || a.order == b.order) {
                match group {
                    [load] if !load.maybe => {
                        let own = self
                            .offset_slot_with_pins(
                                volume,
                                load.blob,
                                &load.name,
                                &load.lookups,
                                last,
                                load.pins,
                            )
                            .map_err(|cause| (volume, cause))?;
                        misses.insert(load.ordinal, own);
                    }
                    // Loads of one key, or a load that NCBI makes or not: one step whose cases
                    // LOSAT counts.
                    _ => {
                        for (ordinal, own) in self
                            .unordered_slot(volume, group, last)
                            .map_err(|cause| (volume, cause))?
                        {
                            misses.insert(ordinal, own);
                        }
                    }
                }
            }
        }
        Ok(misses)
    }

    // NCBI reference (598d8ae6): c++/include/objects/seq/seq_id_handle.hpp:201-208 (cited at
    // `load_before_stop`: handles of one packed number by their infos' addresses)
    /// The misses of the loads `group` of one prefetch in the volume `volume`, all of one key of
    /// NCBI's map of the batch's Seq-id handles, which NCBI makes in an order LOSAT does not
    /// reproduce: each load looks the slot of `last` up as its lookups go (`L` for `last`, `O`
    /// for another taxid of the slot), and a lookup of `L` misses after an `O` or where the slot
    /// held another taxid before the group; only the boundaries between the loads depend on their
    /// order ([`unordered_boundary_misses`]). A load of a blob that NCBI holds from before loads
    /// nothing ([`BlobRead::Kept`]), as does a second load of one handle in the group (NCBI's map
    /// holds a handle once); another handle of a sequence of the group is a load of its own (the
    /// prefetch asks the loader for every handle that its scope had not resolved before it); one
    /// that NCBI makes or not ([`BlobRead::Again`]: also a load of a prefetch whose lookup of a
    /// Seq-align id failed that NCBI may make before the failure or not at all, [`SlotLoad::maybe`],
    /// review of line NP item O4b2-10, F2) is counted both ways (review 1 of line NP item O4b2-3,
    /// F2), so a group may be one such load. Where every
    /// order and every such choice gives the same number of misses (from each state the slot may
    /// hold before), the texts are the same in every case: each load gets the misses of the
    /// batch's order with every such load made (the prefetch writes the texts of its loads as one,
    /// in any order of the loads: the texts of opening first, then offset errors of one text), and
    /// the slot holds what the last load leaves, or `Either` where the cases leave other taxids.
    /// `Err`: a Seq-align id whose handle LOSAT does not know (`SlotUncertain::unnamed`), more
    /// than [`UNORDERED_CHOICES`] loads made or not, or an order or a choice that changes the
    /// number of misses.
    fn unordered_slot(
        &mut self,
        volume: usize,
        group: &[&SlotLoad],
        last: i32,
    ) -> std::result::Result<Vec<(u32, Vec<bool>)>, SlotUncertain> {
        let in_slot = |taxid: i32| tax_cache_slot(taxid) == tax_cache_slot(last);
        let before = self.offset_slots.get(&volume).copied().unwrap_or_default();
        // A load with `L` and one with another taxid of the slot (or a second with `L`), named by
        // LOSAT's refusal.
        let first = group
            .iter()
            .find(|load| load.lookups.contains(&last))
            .unwrap_or(&group[0]);
        let (second, taxid) = group
            .iter()
            .filter(|load| load.ordinal != first.ordinal)
            .find_map(|load| {
                load.lookups
                    .iter()
                    .find(|&&taxid| taxid != last && in_slot(taxid))
                    .map(|&taxid| (load, taxid))
            })
            .unwrap_or((
                group
                    .iter()
                    .find(|load| load.ordinal != first.ordinal)
                    .unwrap_or(first),
                last,
            ));
        let order = SlotOrder {
            first: first.blob,
            second: second.blob,
            taxid,
        };
        let refusal = |load: &SlotLoad, again: bool, order: Option<SlotOrder>| SlotUncertain {
            ordinal: load.blob,
            again,
            after: before.other,
            order,
            unnamed: false,
        };
        if let Some(load) = group
            .iter()
            .find(|load| !self.sequential && load.name.handle.is_none())
        {
            return Err(SlotUncertain {
                unnamed: true,
                ..refusal(load, false, None)
            });
        }
        let reads: Vec<BlobRead> = group
            .iter()
            .enumerate()
            .map(|(at, load)| {
                let of_sequence = |other: &&&SlotLoad| other.blob == load.blob;
                if self.sequential {
                    BlobRead::Fresh
                } else if group[..at]
                    .iter()
                    .filter(of_sequence)
                    .any(|other| other.name.handle == load.name.handle)
                {
                    BlobRead::Kept
                } else {
                    match self.blob_read(load.blob, &load.name) {
                        BlobRead::Fresh if load.maybe => BlobRead::Again,
                        read => read,
                    }
                }
            })
            .collect();
        if reads.iter().all(|&read| read == BlobRead::Kept) {
            for load in group {
                self.touch_same_handle(load.blob, &load.name, load.pins);
            }
            return Ok(group
                .iter()
                .map(|load| (load.ordinal, vec![false; load.lookups.len()]))
                .collect());
        }
        let maybe: Vec<usize> = (0..group.len())
            .filter(|&at| reads[at] == BlobRead::Again)
            .collect();
        if maybe.len() > UNORDERED_CHOICES {
            // More cases than LOSAT counts: the first of those loads, which NCBI makes or not.
            return Err(refusal(group[maybe[0]], true, None));
        }
        // Each load's lookups of the slot (`true` for `L`).
        let marks: Vec<Vec<bool>> = group
            .iter()
            .map(|load| {
                load.lookups
                    .iter()
                    .filter(|&&taxid| in_slot(taxid))
                    .map(|&taxid| taxid == last)
                    .collect()
            })
            .collect();
        let starts: &[bool] = match before.holds {
            SlotHolds::Other => &[false],
            SlotHolds::Last => &[true],
            SlotHolds::Either => &[false, true],
        };
        let mut total = None;
        let mut leaves = None;
        let mut own_order = false;
        for choice in 0..1usize << maybe.len() {
            let made = |at: usize| match reads[at] {
                BlobRead::Fresh => true,
                BlobRead::Kept => false,
                BlobRead::Again => {
                    let bit = maybe
                        .iter()
                        .position(|&index| index == at)
                        .expect("a choice");
                    choice >> bit & 1 == 1
                }
            };
            // The loads made, each by its first and last lookup of the slot, a run of one taxid as
            // one, and the misses inside each (an `L` after an `O` of the same load).
            let mut counts = UnorderedLoads::default();
            let mut inside = 0;
            let mut ends = Vec::with_capacity(group.len());
            for marks in (0..group.len()).filter(|&at| made(at)).map(|at| &marks[at]) {
                let (starts_last, ends_last) = (marks[0], marks[marks.len() - 1]);
                counts.add(starts_last, ends_last);
                inside += marks.windows(2).filter(|pair| !pair[0] && pair[1]).count();
                ends.push(ends_last);
            }
            let ranges: Vec<(usize, usize)> = starts
                .iter()
                .map(|&held_last| unordered_boundary_misses(held_last, counts))
                .collect();
            if ranges.iter().any(|&(fewest, most)| fewest != most) {
                // The group's own order decides.
                return Err(refusal(first, false, Some(order)));
            }
            if ranges.iter().any(|&range| range != ranges[0]) {
                // Any order gives the same misses from each state, which an earlier load left
                // open: that load is the cause (`offset_slot`'s refusal of a load after it).
                return Err(refusal(first, false, before.unordered));
            }
            let misses = inside + ranges[0].0;
            if total.is_some_and(|total| total != misses) {
                // Whether NCBI makes a load decides.
                return Err(refusal(group[maybe[0]], true, None));
            }
            total = Some(misses);
            let end = match ends.first() {
                None => before.holds,
                Some(&end) if ends.iter().all(|&other| other == end) => {
                    if end {
                        SlotHolds::Last
                    } else {
                        SlotHolds::Other
                    }
                }
                Some(_) => {
                    own_order = true;
                    SlotHolds::Either
                }
            };
            leaves = Some(match leaves {
                Some(leaves) if leaves != end => SlotHolds::Either,
                _ => end,
            });
        }
        // The batch's order with every load made or not made gives the number of misses of every
        // case (from `Other` where the slot may hold either: the same number from each).
        let mut holds = match before.holds {
            SlotHolds::Last => SlotHolds::Last,
            _ => SlotHolds::Other,
        };
        let mut other = before.other;
        let mut misses = Vec::with_capacity(group.len());
        for (load, &read) in group.iter().zip(&reads) {
            if read == BlobRead::Kept {
                self.touch_same_handle(load.blob, &load.name, load.pins);
                misses.push((load.ordinal, vec![false; load.lookups.len()]));
                continue;
            }
            let walk = holds
                .walk(&load.lookups, last)
                .expect("a walk from a definite state");
            holds = walk.holds;
            if let Some(taxid) = walk.other {
                other = Some(SlotFetch {
                    ordinal: load.blob,
                    taxid,
                    again: read == BlobRead::Again && !load.maybe,
                    maybe: load.maybe,
                });
            }
            self.record_blob(load.blob, &load.name, read == BlobRead::Fresh, load.pins);
            misses.push((load.ordinal, walk.misses));
        }
        let slot = self.offset_slots.entry(volume).or_default();
        slot.other = other;
        slot.holds = leaves.expect("one case at least");
        slot.unordered = (slot.holds == SlotHolds::Either && own_order).then_some(order);
        Ok(misses)
    }
}

/// The most loads of one step of [`VolumeLookups::unordered_slot`] that NCBI makes or not
/// ([`BlobRead::Again`]), each of whose cases LOSAT counts: more are LOSAT's refusal.
const UNORDERED_CHOICES: usize = 8;

/// One load of a batch's prefetch that looks a taxid of the slot of the offset error's taxid up
/// ([`VolumeLookups::prefetch_slots`]).
struct SlotLoad {
    /// The reported subject, by ordinal id.
    ordinal: u32,
    /// The sequence loaded for it, by ordinal id ([`prefetch_reads`]).
    blob: u32,
    /// The blob's volume.
    volume: usize,
    /// The blob's lookups ([`blob_taxids`]).
    lookups: Vec<i32>,
    /// The key of the subject's Seq-id handle in NCBI's map of the batch's loads
    /// ([`prefetch_load_key`]).
    order: u64,
    /// NCBI's name of the blob ([`blob_name`] of the subject's Seq-align id).
    name: BlobName,
    /// Whether `CSeqMap::CanResolveRange` links this load's TSE via `AddUsedTSE` (`SetLinkUsedTSE`,
    /// pinning it in the live scope until `ResetScopeHistory`): true when the prefetch reaches
    /// `AddBioseq` without throwing and this subject precedes every empty `CBioseq_Handle` of the
    /// batch in `CSeq_id::CompareOrdered` order.
    pins: bool,
    /// Whether NCBI may not make the load: a prefetch whose lookup of a Seq-align id failed, and a
    /// load whose place to that failure LOSAT does not know ([`made_before_failure`]), which
    /// LOSAT takes as made or not ([`VolumeLookups::unordered_slot`]).
    maybe: bool,
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3299 (`x_GetBioseqHandlesSorted`)
// NCBI reference (598d8ae6): c++/src/objmgr/data_loader.cpp:764-769
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:2000-2026
// The loads of the handles before the failing one lock their blobs in the data source's map of
// the batch's handles, which the failure releases from the largest key down.
/// A load that LOSAT's model makes in a prefetch whose lookup of a Seq-align id failed
/// ([`made_before_failure`]), for what NCBI's data source holds after the failure
/// ([`VolumeLookups::release_failed`]), whether or not it looks the slot up.
#[derive(Clone, Copy, Debug)]
struct FailedLoad {
    /// The reported subject, by ordinal id.
    ordinal: u32,
    /// The key of its Seq-id handle in NCBI's map of the batch ([`prefetch_load_key`]), by which
    /// that map releases its blobs (the largest first); `None` where LOSAT does not know the map
    /// ([`LoadPlace::many`]).
    order: Option<u64>,
    /// Whether NCBI surely makes it and loads a blob for it: a place before the failure that LOSAT
    /// knows ([`LoadBeforeStop::Yes`]), a sequence that its data loader gives for the Seq-align id
    /// ([`prefetch_reads`]), in a call with no calls of the run before it, whose scope LOSAT has
    /// not followed ([`TaxdbRun::unrecorded_calls`]).
    surely: bool,
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3299 (`x_GetBioseqHandlesSorted`)
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:2326-2369
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:2374-2396
// A handle that the scope resolved before asks no data source; every other one locks a blob
// there (taking it out of the cache of released blobs), which the failure releases into that
// cache unless another lock holds it.
/// How a load of a prefetch whose lookup of a Seq-align id failed meets NCBI's data source
/// ([`VolumeLookups::failed_release`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum FailedRelease {
    /// The scope resolves its id with a blob that it holds: the load asks no data source, and
    /// nothing is released.
    Scope,
    /// NCBI makes it through the data source, which releases the blob at the failure.
    Released,
    /// NCBI makes it through the data source or does not make it at all, and holds no blob of it
    /// before (a first load).
    Unheld,
    /// Any of these.
    Maybe,
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:2000-2026
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:2326-2369
// The failure releases the locks of the data source's map from the largest key down (cited at
// `VolumeLookups::release_failed`), each into the cache of released blobs at its end.
/// Of the loads `made` of a prefetch whose lookup of a Seq-align id failed (each met as `releases`
/// says, [`FailedRelease`]), how many NCBI's data source releases after that of `made[at]`: for
/// certain (released, of a smaller key of a map that LOSAT knows) and at most (any that the scope
/// does not resolve, of a key not larger or not known).
fn released_after(made: &[FailedLoad], releases: &[FailedRelease], at: usize) -> (usize, usize) {
    let own = made[at].order;
    let mut surely = 0;
    let mut most = 0;
    for (index, (other, &release)) in made.iter().zip(releases).enumerate() {
        if index == at || release == FailedRelease::Scope {
            continue;
        }
        match (own, other.order) {
            (Some(own), Some(key)) => {
                surely += usize::from(key < own && release == FailedRelease::Released);
                most += usize::from(key <= own);
            }
            _ => most += 1,
        }
    }
    (surely, most)
}

/// The loads of one step of [`VolumeLookups::unordered_slot`], by the first and the last of their
/// lookups of the slot (`L`: the offset error's taxid; `O`: another taxid of the slot).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct UnorderedLoads {
    /// First and last `L`.
    ll: usize,
    /// First `L`, last `O`.
    lo: usize,
    /// First `O`, last `L`.
    ol: usize,
    /// First and last `O`.
    oo: usize,
}

impl UnorderedLoads {
    fn add(&mut self, starts_last: bool, ends_last: bool) {
        match (starts_last, ends_last) {
            (true, true) => self.ll += 1,
            (true, false) => self.lo += 1,
            (false, true) => self.ol += 1,
            (false, false) => self.oo += 1,
        }
    }
}

/// The fewest and the most misses at the boundaries of the loads `loads` over every order of
/// them, after a slot that holds `L` (`held_last`) or another taxid: a load whose first lookup is
/// `L` misses where the load before it (or the slot before the first) left another taxid. The
/// misses inside each load are the same in every order. Most: each `O` before an `L` gives one,
/// a chain of `LO` loads after one `O` (an `OO` load or the slot) all, and each `O` that heads a
/// chain one more for an `LL` load at its end; without such an `O` the first `LO` heads one
/// unmissed. Fewest: each `L` before (an `OL` load or the slot) protects a chain of `LL` loads and
/// one `LO` load at its end; without such an `L` an `LL` load takes one miss and protects as
/// much, and `LO` loads without a chain miss each (`tests::unordered_misses_are_every_order`
/// counts every order of up to seven loads).
fn unordered_boundary_misses(held_last: bool, loads: UnorderedLoads) -> (usize, usize) {
    let heads_o = loads.oo + usize::from(!held_last);
    let most = if heads_o > 0 {
        loads.lo + loads.ll.min(heads_o)
    } else if loads.lo > 0 {
        loads.lo - 1 + loads.ll.min(1)
    } else {
        0
    };
    let heads_l = loads.ol + usize::from(held_last);
    let fewest = if heads_l > 0 {
        loads.lo.saturating_sub(heads_l)
    } else if loads.ll > 0 {
        loads.lo.max(1)
    } else {
        loads.lo
    };
    (fewest, most)
}

impl TaxdbRun {
    /// The run of the application `app` (NCBI's lower-case name), whose posts all carry its
    /// prefix, also where the search it runs is another program's; an empty `app`, one that sets
    /// no prefix (blast_formatter), whose posts carry none (`ncbi_exception::post_line`).
    pub(crate) fn running(app: &'static str) -> Self {
        TaxdbRun {
            app: RunPrefix::App(app),
            ..TaxdbRun::default()
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:218-221
    /// Starts a later search of a held database ([`super::held_database::HeldDatabase::open`]).
    /// NCBI's process reads the taxonomy database's files once (the static `CTaxDBFileInfo` of
    /// `GetTaxNames`), so what the searches before found of the files, and of the database's taxids
    /// with them, is kept: the run's handle over the files, `found`, `texts`, `load_throws` and
    /// `collision` (these four until a search looks names up otherwise than the one before,
    /// [`TaxdbRun::set_reads_tax_names`]). The records of the lookups and the loads, and what the program sets where it
    /// opens its database, are the search's own, made again as the opening made them.
    ///
    /// The texts of opening are the run's. `later_batch`: the search is a later query batch of the
    /// run of the searches before, which goes on where they left the texts ([`OpeningBefore`]).
    /// Else it stands for a run of its own (another format's, whose archive holds the texts as the
    /// command line's run of that format alone), and its first lookup gives them again.
    pub(crate) fn begin_search(&mut self, later_batch: bool) {
        // Every field, so that a new one is decided here.
        let TaxdbRun {
            lazy,
            volume_lookups,
            found,
            texts,
            collision,
            rows_open,
            loaded: _,
            can_stop: _,
            load_throws,
            load_texts: _,
            app,
            opening_before: _,
            calls_before: _,
            separate_xml2: _,
            answer_runs,
        } = std::mem::take(self);
        // A later batch is searched for one format (`api::batches`), which has no other answer.
        debug_assert!(
            !later_batch
                || (answer_runs.into_inner())
                    .expect("the answers' runs")
                    .is_empty(),
            "a later batch of a call of several formats: the other answers' runs go on there"
        );
        let opening_before = if later_batch {
            OpeningBefore {
                handed_over: lazy.get().is_some_and(|lazy| lazy.handed()),
                looked_up: volume_lookups
                    .into_inner()
                    .expect("the volume lookups")
                    .looked_up,
                for_rows: rows_open.get().map_or_else(Vec::new, |rows| {
                    std::mem::take(&mut *rows.lock().expect("the rows' texts"))
                }),
            }
        } else {
            OpeningBefore::default()
        };
        *self = TaxdbRun {
            lazy,
            found,
            texts,
            collision,
            load_throws,
            app,
            opening_before,
            ..TaxdbRun::default()
        };
        self.restart();
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:112-147
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:126
    // The search applications set their prefix in `Init`; blast_formatter's sets none.
    /// The run of blast_formatter, which sets no diagnostic prefix: its posts carry none
    /// (`Error: Error: Offset error at end of taxdb file.`, as `prefetch_warning_of(None)`).
    pub(crate) fn unprefixed() -> Self {
        TaxdbRun {
            app: RunPrefix::Unset,
            ..TaxdbRun::default()
        }
    }

    /// The prefix of the run's posts: the running application's name, else `program`'s in lower
    /// case; `None` where the application sets none ([`TaxdbRun::unprefixed`]).
    pub(crate) fn prefix(&self, program: &str) -> Option<String> {
        match self.app {
            RunPrefix::Program => Some(program.to_ascii_lowercase()),
            RunPrefix::App(app) => Some(app.to_owned()),
            RunPrefix::Unset => None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753 (cited at
    // `FormatBatches`)
    /// `model` (the model of the batches' prefetches of the formats of the throw answer `answer`,
    /// which prefetch by the other answer of `s_PreFetchSeqs` than the call's first format,
    /// `blastp::report_prep::other_answer_prefetch_posts`) in the state of NCBI's run alone of
    /// those formats, a process of its own: its volume lookups, its handle's texts of opening, its
    /// posts of NCBI's warning of a UTF8String header and the texts that its loads left out (the
    /// reads of its reports one by one, point 4 (a)), as its model of the calls before left
    /// them (a new run's at the first), the run's own state kept as it was for the call's reports
    /// and the calls after (line WQA's walk F2, piece (d), open point 2: the model of that answer
    /// had looked the taxonomy database up and claimed the warning in the call's state, which the
    /// first format's run, which reads nothing then, posts at its own read of a later batch).
    /// What a reader met and what the database can write are the search's and stay.
    /// `keeps_scope`: whether the formatter of that answer's formats keeps its scope across the
    /// batches ([`TaxdbRun::set_keeps_scope`], of the later format, not of the call's first).
    pub(crate) fn as_answer_run<T>(
        &self,
        db: &SeqDb,
        (answer, keeps_scope): (usize, bool),
        model: impl FnOnce() -> T,
    ) -> T {
        let mut run = {
            let mut runs = self.answer_runs.lock().expect("the answers' runs");
            match runs.iter().position(|(of, _)| *of == answer) {
                Some(index) => runs.swap_remove(index).1,
                None => AnswerRun::default(),
            }
        };
        run.lookups.keeps_scope = keeps_scope;
        self.swap_run(db, &mut run);
        let modelled = model();
        self.swap_run(db, &mut run);
        // The search's read posts the warning for the other formats only (`Utf8Read::post`).
        db.note_utf8_answer(answer, &run.utf8);
        self.answer_runs
            .lock()
            .expect("the answers' runs")
            .push((answer, run));
        modelled
    }

    /// Swaps the run's state that the order of its prefetches decides with `run`'s
    /// ([`TaxdbRun::as_answer_run`]); whether the run is sequential stays, as at
    /// [`TaxdbRun::restart`]; whether its scope is kept across batches is each run's own.
    fn swap_run(&self, db: &SeqDb, run: &mut AnswerRun) {
        {
            let mut lookups = self.volume_lookups.lock().expect("the volume lookups");
            run.lookups.sequential = lookups.sequential;
            std::mem::swap(&mut *lookups, &mut run.lookups);
        }
        if let Some(lazy) = self.lazy.get() {
            run.handed = lazy.swap_handed(run.handed);
        }
        db.swap_utf8_run(&mut run.utf8);
        self.load_texts.swap(&run.texts);
    }

    /// Back to the state in which the search began, a run that has looked nothing up or a later
    /// batch's ([`OpeningBefore`]), for a search of the batches before again (BLASTP's
    /// `ErrorAfterBatchReports`: a later batch failed, and the batches before it are searched
    /// again alone): their prefetch and reports write the texts of opening the database
    /// and of each volume's first lookups again, as the first pass made them, before the error.
    /// What does not depend on the lookups (`found`, the texts the database can write, the
    /// refusal of its cache) is kept.
    /// The run's handle stays and writes the texts of opening again at its next lookup
    /// (`LazyTaxDb::restart`), as a new handle would, unless batches before this search wrote them.
    /// The runs of the other answers' formats ([`TaxdbRun::as_answer_run`]) start again too.
    pub(crate) fn restart(&self) {
        let before = &self.opening_before;
        if let Some(lazy) = self.lazy.get().filter(|_| !before.handed_over) {
            lazy.restart();
        }
        let mut record = self.volume_lookups.lock().expect("the volume lookups");
        *record = VolumeLookups {
            sequential: record.sequential,
            keeps_scope: record.keeps_scope,
            looked_up: before.looked_up,
            ..VolumeLookups::default()
        };
        drop(record);
        *self.rows_open().lock().expect("the rows' texts") = before.for_rows.clone();
        self.load_texts.clear();
        self.answer_runs.lock().expect("the answers' runs").clear();
    }

    // No NCBI counterpart: NCBI searches and formats each query batch once; LOSAT searches a
    // query block's batches before a failed one again (`blast_engine.rs` `search_after_formatter`).
    /// What the lookups of the run have done at a query block's start: the record of the
    /// volumes' lookups, the rows' texts, the loads' texts left out, whether the run's handle
    /// handed over the texts of opening, the run's records of loads (`loaded`, which the
    /// calls of the block search note, EXPERIMENT LOSAT_X_BPQBLOCK), and the same of the runs of
    /// the other answers' formats ([`TaxdbRun::as_answer_run`]) ([`TaxdbMark`]).
    /// [`TaxdbRun::restore`] goes back to it, as [`TaxdbRun::restart`] goes back to the run's
    /// start, for the search again of the block's batches before a failed one: their prefetch and
    /// reports write the texts of the lookups that the blocks before did not make, as the first
    /// pass made them, and their walks start from the loads of the blocks before alone.
    pub(crate) fn mark(&self) -> TaxdbMark {
        TaxdbMark {
            handed: self.lazy.get().map(|lazy| lazy.handed()),
            volume_lookups: self
                .volume_lookups
                .lock()
                .expect("the volume lookups")
                .clone(),
            rows_open: self
                .rows_open
                .get()
                .map(|rows| rows.lock().expect("the rows' texts").clone()),
            load_texts: self.load_texts.mark(),
            loaded: self.loaded.marks(),
            answer_runs: (self.answer_runs.lock().expect("the answers' runs").iter())
                .map(|(answer, run)| (*answer, run.marked()))
                .collect(),
        }
    }

    /// Back to the lookups of `mark` ([`TaxdbRun::mark`]). A handle opened after the mark owes
    /// the texts of opening again (`LazyTaxDb::restart`), as a new handle would.
    pub(crate) fn restore(&self, mark: TaxdbMark) {
        if let Some(lazy) = self.lazy.get() {
            lazy.restore_handed(mark.handed.unwrap_or(false));
        }
        *self.volume_lookups.lock().expect("the volume lookups") = mark.volume_lookups;
        if let Some(rows_open) = self.rows_open.get() {
            *rows_open.lock().expect("the rows' texts") = mark.rows_open.unwrap_or_default();
        }
        self.load_texts.restore(mark.load_texts);
        self.loaded.restore(mark.loaded);
        *self.answer_runs.lock().expect("the answers' runs") = mark.answer_runs;
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313
    /// Records whether NCBI's formatter keeps its scope across query batches (`RunThrow::
    /// keeps_scope`: BLAST XML, outfmt 5, where `CBlastFormat::ResetScopeHistory` leaves the scope
    /// intact). Set once where the program opens its database.
    pub(crate) fn set_keeps_scope(&mut self, keeps: bool) {
        self.volume_lookups
            .get_mut()
            .expect("the volume lookups")
            .keeps_scope = keeps;
    }

    /// Records the run's throw answers (`report::db_subject::FormatAnswers`) by whether each
    /// one's [`crate::report::db_subject::ScopeRecord`] keeps earlier batches' scopes across
    /// batches (`keeps`, by answer; `FormatThrow::record_keeps_scope`: `Some(false)` drops earlier
    /// batches on every new batch; `Some(true)` or `None` keeps them for outfmt 5 or
    /// unknown/multi-format calls): one record per answer ([`AnswerRecords`]), an answer's new
    /// record starting as a copy of the first answer's.
    pub(crate) fn set_record_keeps_scope(&mut self, keeps: impl IntoIterator<Item = Option<bool>>) {
        let records = self.loaded.0.get_mut().expect("the run's records");
        let mut answers = 0;
        for keeps in keeps {
            if answers == records.len() {
                let first = records[0].read().expect("the run's record").clone();
                records.push(std::sync::Arc::new(std::sync::RwLock::new(first)));
            }
            records[answers]
                .write()
                .expect("the run's record")
                .set_keeps_scope(keeps);
            answers += 1;
        }
        records.truncate(answers.max(1));
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// Records whether each query batch's scope is reset as soon as it is noted (single-round
    /// programs calling `CBlastFormat::ResetScopeHistory` at the end of every batch).
    pub(crate) fn set_single_round_scope(&mut self, single_round: bool) {
        for record in self.loaded.0.get_mut().expect("the run's records").iter() {
            record
                .write()
                .expect("the run's record")
                .set_single_round_scope(single_round);
        }
    }

    /// Records that the run's first format is not XML2/JSON (`!FormatThrow::is_xml2`), so any
    /// secondary XML2/JSON lookup on a cache-colliding volume (`read_reported_taxonomy`) is
    /// refused (`TaxdbRun::refuse_cache_collision`), while non-collision runs still share the
    /// run's taxonomy handle, open state, volume lookups, and `calls_before`.
    pub(crate) fn set_separate_xml2(&mut self, separate: bool) {
        self.separate_xml2 = separate;
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2638-2653
    /// Mirrors `CBlastFormat::ResetScopeHistory` at the end of a query batch (or of a query's
    /// rounds in psiblast, `psiblast_app.cpp:513`): clears live-scope state on recorded blobs
    /// unless the run keeps its scope (`set_keeps_scope`), and on those of the other answers' runs
    /// ([`TaxdbRun::as_answer_run`]), whose batch ends there too, each by its own formatter's
    /// rule. Returns without locking when the run has not recorded an offset-error taxid.
    pub(crate) fn reset_scope(&self) {
        for record in self.loaded.0.read().expect("the run's records").iter() {
            record.write().expect("the run's record").reset_scope();
        }
        if self
            .texts
            .get()
            .is_none_or(|texts| texts.offset_error_taxid.is_none())
        {
            return;
        }
        self.volume_lookups
            .lock()
            .expect("the volume lookups")
            .reset_scope();
        for (_, run) in (self.answer_runs.lock())
            .expect("the answers' runs")
            .iter_mut()
        {
            run.lookups.reset_scope();
        }
    }

    /// Keeps the run's record of its lookups ([`VolumeLookups`]: what each volume's slot of the
    /// offset error's taxid holds, and whether a load looked a taxid up) as the prefetch of the
    /// query batch numbered `batch` begins (`VolumeLookups::before_prefetch`), for the checks
    /// after it of the subjects whose loads it gave ([`SlotsAt::BeforePrefetchOf`]): the one
    /// record of the lookups that the loads of the batches before made, which the check of the
    /// batch's prefetch loads among the posts of their titles asks too
    /// ([`TaxdbRun::title_loads_write_texts`]; review 8 of line RG-KB item 9b-2, M1). Nothing
    /// where the lookups write neither texts of opening nor the offset error. A number noted again
    /// keeps its first record: without a taxonomy cache collision a slot that holds the taxid
    /// keeps it (`SlotHolds::Last`), so only a later record could take a load that NCBI's order
    /// writes again (line DBID item pcnc, review of session 5, F3).
    fn note_prefetch(&self, db: &SeqDb, batch: usize) {
        if !self.records_lookups(db) {
            return;
        }
        let mut guard = self.volume_lookups.lock().expect("the volume lookups");
        let record = &mut *guard;
        record
            .before_prefetch
            .entry(batch)
            .or_insert_with(|| BeforePrefetch {
                looked_up: record.looked_up,
                holds: record
                    .offset_slots
                    .iter()
                    .map(|(&volume, slot)| (volume, slot.holds))
                    .collect(),
            });
    }

    /// Whether the run records its loads' lookups ([`VolumeLookups::looked_up`],
    /// [`TaxdbRun::note_prefetch`]): its taxonomy database writes texts of opening or the offset
    /// error.
    fn records_lookups(&self, db: &SeqDb) -> bool {
        let texts = self.prefetch_texts(db);
        texts.opening || texts.offset_error_taxid.is_some()
    }

    /// What the slot of the offset error's taxid holds in the volume `volume` in the record `at`:
    /// after the lookups recorded so far ([`SlotsAt::Now`]), or as the prefetch of a batch began
    /// ([`SlotsAt::BeforePrefetchOf`]); `SlotHolds::Other` where the record holds nothing.
    fn slot_holds(&self, volume: usize, at: SlotsAt) -> SlotHolds {
        let record = self.volume_lookups.lock().expect("the volume lookups");
        match at {
            SlotsAt::Now => record.offset_slots.get(&volume).map(|slot| slot.holds),
            SlotsAt::BeforePrefetchOf(batch) => record
                .before_prefetch
                .get(&batch)
                .and_then(|before| before.holds.get(&volume).copied()),
            SlotsAt::AfterPrefetch => None,
        }
        .unwrap_or_default()
    }

    /// Whether a load of the run looked a positive taxid up in the record `at`
    /// ([`VolumeLookups::looked_up`], as [`TaxdbRun::slot_holds`] reads the record): the texts of
    /// opening the taxonomy database are written then. `false` where the record holds nothing.
    fn looked_up(&self, at: SlotsAt) -> bool {
        let record = self.volume_lookups.lock().expect("the volume lookups");
        match at {
            SlotsAt::Now => record.looked_up,
            SlotsAt::BeforePrefetchOf(batch) => record
                .before_prefetch
                .get(&batch)
                .is_some_and(|before| before.looked_up),
            SlotsAt::AfterPrefetch => false,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1769-1785
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3299 (`x_GetBioseqHandlesSorted`)
    // A read resolves its id in the scope, where a later prefetch finds it without the data source.
    /// Records that NCBI's live scope may hold a blob that the run's records of the slot do not
    /// name (`VolumeLookups::unrecorded_reads`): a read of the reports, of a prefetch or of
    /// psiblast's PSSM, of any sequence, until the scope's reset ([`TaxdbRun::reset_scope`]).
    fn note_scope_read(&self) {
        self.volume_lookups
            .lock()
            .expect("the volume lookups")
            .unrecorded_reads = true;
    }

    /// Whether a prefetch of the run can stop at a lookup that fails on a file with NCBI's
    /// exception ([`batch_prefetch`]; every producer of `FoundInstead::Failed` with NCBI's message,
    /// `HeaderReader::found_instead`), the one gate of what the run keeps for such a stop (its
    /// record of loads, `TaxdbRun::note_loaded`; the scopes of the batches before in outfmt 5,
    /// BLASTX's `BatchScopes` and BLASTN's `QueryScope` of its batch loop): the lookup of `db`
    /// cannot be opened, or one of its LMDB files has no accession table
    /// (`SeqidLookup::lacks_an_accession_table`), or an ISAM of a version 4 volume may fail to open
    /// (`SeqDb::isams_may_fail_to_open`: the lookup's own open of a string or PIG ISAM, which
    /// fails with NCBI's `Error: Could not open input file` where both files are regular files
    /// and one does not open; review 3 of line DBID loadord, M1, and review 4, H1). Asked once, at
    /// the first record of the run's loads (`note_loaded`, before it makes its subjects, review
    /// 4, M1), of psiblast's PSSM's reads, or of BLASTN's first batch read in outfmt 5 (its
    /// `QueryScope`): the files are opened, never read, and a database whose lookups cannot stop
    /// keeps nothing for the rest of the run.
    pub(crate) fn prefetch_can_stop(&self, db: &SeqDb) -> bool {
        *self.can_stop.get_or_init(|| {
            db.seqid_lookup()
                .map_or(true, |lookup| lookup.lacks_an_accession_table())
                || db.isams_may_fail_to_open()
        })
    }

    /// Records that NCBI's BLAST database data loader has loaded `subjects` in the run (a query
    /// batch's, or a psiblast round's; [`PrefetchSubject`], in any order), for the walks of the
    /// later reports' loads ([`TaxdbRun::loads_before`]) and the stop of a later batch's prefetch
    /// ([`stop_lookup_unsure`]): the loader keeps the Seq-ids of every sequence that it loaded
    /// (`RegisterIds`), the scope the Bioseqs of the batch (of the run in outfmt 5). A batch's
    /// loads are every subject of its Seq-aligns where its prefetch is on, else the subjects that
    /// the reports NCBI writes (after their cut to `-max_target_seqs`; not an outfmt 5 report that
    /// its XML stream cut before its hits) and psiblast's PSSM read ([`batch_loads`],
    /// [`LoadedBefore::subjects`]; review 3 of line DBID loadord, H2; review 6, H1 and H2). A
    /// caller that searches the queries of a run in several calls, or writes each batch's reports
    /// before it searches the next (BLASTX), records each batch that does not stop; the callers
    /// that hold a call's batches give the loads of the batches before to the stop itself
    /// ([`batch_prefetch`]'s `before`, [`TaxdbRun::loads_at_stop`]). Only the sequences with
    /// parsed Seq-ids are kept (one without them holds no id that a load can find), each as
    /// `ScopeRecord::note_with` keeps it; the callers ask it only of a database with parsed Seq-ids.
    /// `batch`: the query batch of these loads, as the program numbers its batches for its walks
    /// of the reports' loads (`BatchPrefetch::report_read`; psiblast's rounds of a query, its
    /// batch, share the number), whose scope holds them until a record of another batch
    /// ([`TaxdbRun::loads_before`]).
    #[cfg(test)]
    pub(crate) fn note_loaded<'s, I>(&self, batch: usize, subjects: impl FnOnce() -> I)
    where
        I: IntoIterator<Item = PrefetchSubject<'s>>,
    {
        note_batch(
            &mut self
                .loaded
                .of(crate::report::db_subject::FormatAnswers::FIRST)
                .write()
                .expect("the run's record"),
            batch,
            subjects(),
            (&[], None),
        );
    }

    /// `TaxdbRun::note_loaded` with the loads of the batch that NCBI's places answered before
    /// the lookup with another sequence than its (`held`, the walk's
    /// `report::db_subject::HitLoads::held_loads`), which the record takes instead of those
    /// subjects' own (`ScopeRecord::note_with`; review 1 of line DBID hr-3, H1), and the order of
    /// the walk of the batch's loads (`order`: `report::db_subject::WalkIds`, consumed here so its
    /// tables are freed before the note allocates), which tells
    /// which of the batch's sequences registered a handle last (line DBID ord-hold), in the
    /// record of the throw answer `answer` (`report::db_subject::FormatAnswers`), whose walk they
    /// are.
    pub(crate) fn note_loaded_with<'s, I>(
        &self,
        answer: usize,
        batch: usize,
        subjects: impl FnOnce() -> I,
        (held, order): (
            &[&crate::report::db_subject::HeldLoad],
            Option<crate::report::db_subject::WalkIds>,
        ),
    ) where
        I: IntoIterator<Item = PrefetchSubject<'s>>,
    {
        note_batch(
            &mut self.loaded.of(answer).write().expect("the run's record"),
            batch,
            subjects(),
            (held, order),
        );
    }

    /// EXPERIMENT (LOSAT_X_BPQBLOCK): the walk `walk` of a call of the block search, whose state the
    /// record of the throw answer `answer` takes as it is (`ScopeRecord::take_walk`), where the
    /// other programs' calls note their loads ([`TaxdbRun::note_loaded_with`]).
    pub(crate) fn take_walk(&self, answer: usize, walk: crate::report::db_subject::WalkIds) {
        let record = self.loaded.of(answer);
        record.write().expect("the run's record").take_walk(walk);
    }

    /// The loads before the stop of a batch's prefetch ([`batch_prefetch`]): the run's record
    /// after the loads of the call's batches before that the caller still holds (`before`, each
    /// subject with its batch's number, the batches in order), each batch a note of its own as
    /// `TaxdbRun::note_loaded` makes it where the batch's reports are written before the next
    /// batch, in a copy of the record. The record itself is left as it was: the held batches'
    /// reports, written after the stop one batch at a time, each walk from the record that the
    /// stream's walk had and record their batch ([`TaxdbRun::loads_before`]), so that both paths
    /// write the same bytes (review of line RG D-SO-5, H1). Without held batches, the record. The
    /// record of the first format's throw answer (`report::db_subject::FormatAnswers::FIRST`): a
    /// later format whose batches stop where the first goes on is refused there, and its run alone
    /// gives its error (`api::alone`, `ReportOutputs::search_formats_alone`).
    pub(crate) fn loads_at_stop<'s>(
        &self,
        before: impl IntoIterator<Item = (usize, PrefetchSubject<'s>)>,
    ) -> crate::report::db_subject::LoadsBefore {
        let answer = crate::report::db_subject::FormatAnswers::FIRST;
        let mut before = before.into_iter().peekable();
        if before.peek().is_none() {
            return self.loads_before(answer, None);
        }
        let mut copy = self
            .loaded
            .of(answer)
            .read()
            .expect("the run's record")
            .clone();
        while let Some((batch, first)) = before.next() {
            let mut subjects = vec![first];
            while let Some((_, subject)) = before.next_if(|(next, _)| *next == batch) {
                subjects.push(subject);
            }
            note_batch(&mut copy, batch, subjects, (&[], None));
        }
        self.loads_of(&std::sync::Arc::new(std::sync::RwLock::new(copy)), None)
    }

    /// Records that calls of the run before this one loaded sequences that no record here holds
    /// where `unrecorded` (`api::run_batches`' calls after the first, each a query batch whose
    /// loads are recorded apart: the call's first query is not the run's first,
    /// `first_query_ordinal` above 0), so that every sequence of the database may have been loaded
    /// before the call: the one owner of that fact for the walks of the reports' loads
    /// ([`TaxdbRun::loads_before`], [`TaxdbRun::calls_before`]) and the stops of the prefetch
    /// ([`stop_lookup_unsure`]). Set where the search takes its database
    /// ([`super::held_database::HeldDatabase::open`]).
    pub(crate) fn note_calls_before(&mut self, unrecorded: bool) {
        self.calls_before = unrecorded;
    }

    /// Whether calls of the run before this one loaded what no record here holds
    /// ([`TaxdbRun::note_calls_before`]).
    pub(crate) fn unrecorded_calls(&self) -> bool {
        self.calls_before
    }

    /// The loads before a walk of the reports' loads that takes no record of this call's own
    /// (TBLASTN and TBLASTX, which keep none where a lookup can fail, and the walks of the batches
    /// that the call still holds at a stop): those of the calls before
    /// ([`TaxdbRun::note_calls_before`]).
    pub(crate) fn calls_before(&self) -> crate::report::db_subject::LoadsBefore {
        crate::report::db_subject::LoadsBefore::after_calls(self.calls_before)
    }

    /// The sequences whose blobs the run's record registered, by ordinal id, in order: the
    /// sequences whose ids NCBI's BLAST database data loader may hold in `m_Ids` after the loads
    /// recorded so far (`ScopeRecord::registered_sequences`), which the check of a batch's dropped
    /// queries' Seq-ids at the end of the batch reads in a run of one query batch
    /// (`query_bioseq::DroppedQueries::refuse_batch_loads`, review 37 of line RG item X7-2c, F1d):
    /// the record of the first format's throw answer (`report::db_subject::FormatAnswers::FIRST`).
    pub(crate) fn loaded(&self) -> Vec<u32> {
        self.loaded
            .of(crate::report::db_subject::FormatAnswers::FIRST)
            .read()
            .expect("the run's record")
            .registered_sequences()
    }

    /// The loads before a walk of the reports' loads whose first report is of the query batch
    /// `batch` ([`TaxdbRun::loads_of`]): the run's record as it is now, whose last batch's scope
    /// the reports share where it is `batch` (psiblast's rounds before of the query; `None`: the
    /// record's last batch), after the calls of the run before ([`TaxdbRun::note_calls_before`]):
    /// the record of the throw answer `answer` (`report::db_subject::FormatAnswers`), whose walk
    /// it is.
    pub(crate) fn loads_before(
        &self,
        answer: usize,
        batch: Option<usize>,
    ) -> crate::report::db_subject::LoadsBefore {
        self.loads_of(&self.loaded.of(answer), batch)
    }

    /// The number of the run's throw answers that it has records of
    /// (`report::db_subject::FormatAnswers`, [`TaxdbRun::set_record_keeps_scope`]), after it has
    /// those of a call of `answers` answers (`AnswerRecords::of`: before the call notes any): a
    /// call of one answer notes its walk in each.
    pub(crate) fn answer_records(&self, answers: usize) -> usize {
        if let Some(last) = answers.checked_sub(1) {
            let _ = self.loaded.of(last);
        }
        self.loaded.len()
    }

    /// The loads before in the record `record` (the run's, [`TaxdbRun::loads_before`], or a stop's
    /// copy, [`TaxdbRun::loads_at_stop`]) for the query batch `batch`, after the calls of the run
    /// before: the one producer of a `db_subject::LoadsBefore` from a record.
    fn loads_of(
        &self,
        record: &crate::report::db_subject::SharedRecord,
        batch: Option<usize>,
    ) -> crate::report::db_subject::LoadsBefore {
        crate::report::db_subject::LoadsBefore::new(record, batch, self.calls_before)
    }

    /// Sets whether the search looks the names of its subjects' taxids up
    /// (`SeqDb::set_reads_tax_names`, [`TaxNameReads::of_formats`]), before its first read of the
    /// run. A held database's answers of the taxonomy files (`found` and what is decided with it)
    /// come from an earlier search ([`TaxdbRun::begin_search`]): where that one looked names up and
    /// this one does not, or the reverse, they are asked again; also where the one before found no
    /// taxonomy files, to the same answer.
    pub(crate) fn set_reads_tax_names(&mut self, db: &mut SeqDb, reads_tax_names: bool) {
        db.set_reads_tax_names(reads_tax_names);
        // The other three are decided only once `found` is.
        if (self.found.get()).is_some_and(|&found| found != reads_tax_names) {
            self.found.take();
            self.texts.take();
            self.collision.take();
            self.load_throws.take();
        }
    }

    /// [`SeqDb::taxdb_found`] of the run's database, asked once: the search path is not
    /// looked through again for each batch.
    pub(crate) fn found(&self, db: &SeqDb) -> bool {
        *self.found.get_or_init(|| db.taxdb_found())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1146-1155 (cited
    // at `taxdb_error`)
    /// Whether a file of the run's taxonomy database does not open where NCBI's `CMemoryFile`
    /// throws (`SeqDbError::TaxdbThrows`, `seqdb::taxdb`'s `throws_at_every_lookup`): every load
    /// of a sequence with a positive taxid throws then, so psiblast's PSSM reads no letters of
    /// such a subject (`Failed to retrieve sequence`, `ListedTitles::pssm_reads` of BLASTP), its
    /// loads write no text ([`pssm_load_texts`]) and the organism report leaves its HSPs out
    /// (`report::tax_report::SubjectTable::with_loads_that_throw`). Decided once, without
    /// `taxdb.bti` on the search path as false; the files are read through the run's handle,
    /// whose texts of opening stay for its first lookup (`LazyTaxDb::database`).
    pub(crate) fn load_throws(&self, db: &SeqDb) -> bool {
        *self.load_throws.get_or_init(|| {
            self.found(db)
                && self.lazy_taxdb(db).is_some_and(|taxdb| {
                    matches!(taxdb.database(), Err(SeqDbError::TaxdbThrows { .. }))
                })
        })
    }

    /// Whether a batch prefetch's load of the subject `ordinal` of `db` (its parsed Seq-ids
    /// `parsed`) throws where a file of the run's taxonomy database does not open
    /// ([`TaxdbRun::load_throws`]): the blob that its Seq-align id reads ([`prefetch_reads`]; a
    /// subject without parsed Seq-ids is read by its ordinal id) looks a positive taxid up
    /// ([`blob_taxids`]), which [`TaxdbRun::load`] asks the taxonomy database for, as
    /// [`load_read_texts`] loads it in the prefetch ([`batch_prefetch`], whose loads catch
    /// that throw with NCBI's warning). False for one whose read the prefetch makes nothing of, or
    /// refuses (that refusal is the prefetch's own, where the batch reads it).
    pub(crate) fn prefetch_load_throws(
        &self,
        db: &SeqDb,
        ordinal: u32,
        parsed: Option<&crate::report::db_subject::ParsedSubject>,
        program: &str,
    ) -> Result<bool> {
        if !self.load_throws(db) {
            return Ok(false);
        }
        let blob = match parsed {
            Some(subject) => match prefetch_reads(db, ordinal, subject, true, false, program)? {
                Ok(Some(blob)) => blob,
                Ok(None) | Err(_) => return Ok(false),
            },
            None => ordinal,
        };
        Ok(!blob_taxids(db, ordinal, parsed, blob, program)?.is_empty())
    }

    /// Whether a load of a sequence with a positive taxid can write a text or throw in this run
    /// ([`PrefetchTexts`] of a damaged taxonomy database, [`TaxdbRun::load_throws`]): where NCBI's
    /// scope finds a query for a reported sequence it loads nothing of that sequence, which LOSAT's
    /// prefetch ([`batch_prefetch`]) and its reports' loads follow (and psiblast's and
    /// deltablast's PSSM reads, line RG-XT item X7-2d); a run whose loads still load it
    /// (`report::query_bioseq::SeenRun::loads_found`: BLASTX, TBLASTN, RPSTBLASTN) keeps LOSAT's
    /// refusal of it (`report::query_bioseq::check`: of a
    /// generated id, its `LOAD_EFFECT`; of a `-parse_deflines` id, [`refuse_id_of_a_query`], as
    /// such a run shows no query for a database sequence, `SeenRun::shows`), after the batch's
    /// prefetch.
    pub(crate) fn loads_write_texts(&self, db: &SeqDb) -> bool {
        self.prefetch_texts(db).has_texts() || self.load_throws(db)
    }

    /// Whether [`subject_read_texts`] on `db` can write any text or fail: `db` has a UTF8String
    /// scope load (`db.scope_utf8_loads()`), or `taxdb.bti` is on `db`'s search path and opening
    /// it fails or yields a non-empty [`PrefetchTexts`].
    pub(crate) fn subject_reads_can_post(&self, db: &SeqDb) -> bool {
        if db.scope_utf8_loads() {
            return true;
        }
        if !self.found(db) {
            return false;
        }
        let texts = self.prefetch_texts(db);
        texts.has_texts() || texts.open_failed
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1306-1324, 1455-1466
    // A load looks each positive taxid of its definition lines up after it reads the header,
    // before it decodes it (`x_GetTaxonomy`), through the volume's 256-slot cache (cited at
    // `SlotHolds::walk`): the run's first lookup opens the database (its texts of opening), a
    // lookup of the offset error's taxid that misses its slot writes that error, a lookup that
    // reads a record faults where `taxdb.btd` is mapped as a null pointer, and every lookup throws
    // where a file throws.
    /// Whether a load of the sequences `loads` (ordinal ids in `db`: the loads of a batch's
    /// prefetch, those that NCBI's data source may hold included) may write a text of the run's
    /// taxonomy database or throw, after the lookups of the run's record `at` (the one record of
    /// the loads before, [`TaxdbRun::note_prefetch`]; `SlotsAt::Now` asked before the batch's
    /// prefetch, `SlotsAt::BeforePrefetchOf` after it): a load of a sequence with a positive taxid
    /// (or taxids LOSAT cannot read) where every lookup can (a file that throws), where a lookup
    /// faults ([`TaxdbRun::load_faults`], the one rule of a fault with a null mapping, which LOSAT
    /// refuses apart, [`TaxdbRun::volume_load`]), or before the run's first lookup where opening
    /// the database writes texts ([`TaxdbRun::looked_up`]), and a load with the offset error's
    /// taxid in a volume whose slot of that taxid the record does not hold it in
    /// ([`TaxdbRun::slot_holds`]), or where another taxid of that volume can take its slot
    /// ([`TaxdbRun::collision_volume`]; R3-N1 of line RG-KB item 9b-2: NCBI's cache is the
    /// volume's).
    fn title_loads_write_texts(
        &self,
        db: &SeqDb,
        at: SlotsAt,
        loads: impl IntoIterator<Item = u32>,
    ) -> bool {
        if !self.loads_write_texts(db) {
            return false;
        }
        let texts = self.prefetch_texts(db);
        let throws = self.load_throws(db);
        let opened = self.looked_up(at);
        loads.into_iter().any(|ordinal| {
            let taxids = db.defline_taxids(ordinal).ok();
            if !taxids
                .as_ref()
                .is_none_or(|taxids| taxids.iter().any(|&taxid| taxid > 0))
            {
                return false;
            }
            throws
                || self.load_faults(db, taxids.as_deref())
                || (texts.opening && !opened)
                || texts.offset_error_taxid.is_some_and(|last| {
                    taxids.as_ref().is_none_or(|taxids| taxids.contains(&last))
                        && db.volume_index(ordinal).map_or(true, |volume| {
                            self.collision_volume(db, volume)
                                || self.slot_holds(volume, at) != SlotHolds::Last
                        })
                })
        })
    }

    /// The run's taxonomy database for the checks of NCBI's loads that fault, read through the
    /// run's handle without its texts of opening, which stay for the run's first lookup
    /// (`LazyTaxDb::database`): `None` where it does not open. Its lookups keep no state
    /// (`TaxDb::lookup`), so every check asks the same answers of it
    /// ([`TaxdbRun::load_faults`]; review 3 of line DBID item pcnc, N-b).
    fn check_taxdb(&self, db: &SeqDb) -> Option<&crate::seqdb::taxdb::TaxDb> {
        self.lazy_taxdb(db)?.database().ok()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:217-300
    // (cited at `TaxDb::lookup`: a lookup that reads a record of an empty `taxdb.btd`, mapped as
    // a null pointer, faults)
    /// Whether a load (NCBI's, and LOSAT's: [`TaxdbRun::volume_load`] fails alike) of a sequence
    /// whose definition lines carry the taxids `taxids` faults as its volume looks the positive
    /// ones up: the taxonomy database of `db` maps `taxdb.btd` as a null pointer
    /// (`TaxDb::maps_null`) and the lookup of one of them reads a record (`TaxDb::lookup`'s `Err`,
    /// as the taxid alone decides). Such a lookup never stores its taxid in the volume's cache, so
    /// the load asks it whatever the run looked up before; LOSAT's own load of it fails
    /// ([`TaxdbRun::volume_load`]). A taxid outside the index, or one whose record is empty or the
    /// offset error's, is answered (no clause refuses it). The database is read without the
    /// texts of opening, which stay for the run's first lookup ([`TaxdbRun::check_taxdb`]); one
    /// that does not open is taken to fault. The one rule of such a fault, which the check of a
    /// holder's load in a subject's place ([`PrefetchLookups::apart`], line DBID item pcnc) and
    /// the check of a batch's prefetch loads among the posts of their titles
    /// ([`TaxdbRun::title_loads_write_texts`], line RG-KB item 9b-2) ask. `None`: taxids that
    /// LOSAT cannot read (`SeqDb::defline_taxids`' `Err`), taken to fault where `taxdb.btd` is
    /// mapped as a null pointer (review 3 of line RG-KB item 9b-2, R3-L1).
    fn load_faults(&self, db: &SeqDb, taxids: Option<&[i32]>) -> bool {
        if !self.prefetch_texts(db).maps_null {
            return false;
        }
        let Some(taxids) = taxids else {
            return true;
        };
        let mut looked_up = taxids.iter().copied().filter(|&taxid| taxid > 0).peekable();
        if looked_up.peek().is_none() {
            return false;
        }
        let Some(taxdb) = self.check_taxdb(db) else {
            return true;
        };
        looked_up.any(|taxid| taxdb.lookup(taxid, &mut Vec::new()).is_err())
    }

    /// The rejection of a load of a sequence of `db` whose lookups are `lookups` (the positive
    /// taxids in `CSeqDBVol::x_GetTaxonomy`'s order) where it faults
    /// ([`TaxdbRun::load_faults`]): the words of its first lookup that reads a record of the empty
    /// `taxdb.btd` (`SeqDbError::TaxdbNullMap`, [`taxdb_error`], naming `program`), a
    /// [`TaxonomyRefusal`] where NCBI crashes, which fails the query batch whose loads make it
    /// ([`batch_loads_error`]); `None` where the load does not fault. The loads of deltablast's
    /// domain database (`-rpsdb`) that NCBI's scope makes for the subjects whose Seq-align ids it
    /// holds (`ListedTitles::domain_shown`; PD-LOSAT-NCBI-DEFECTS 1.131, review 1 of line DBID
    /// item dlz, S3), which no walk of `-db`'s loads makes.
    pub(crate) fn load_fault(
        &self,
        db: &SeqDb,
        lookups: &[i32],
        program: &str,
    ) -> Option<anyhow::Error> {
        if !self.load_faults(db, Some(lookups)) {
            return None;
        }
        // `load_faults` holds only where the database opens (`prefetch_texts`).
        let taxdb = self.check_taxdb(db)?;
        lookups
            .iter()
            .filter(|&&taxid| taxid > 0)
            .find_map(|&taxid| taxdb.lookup(taxid, &mut Vec::new()).err())
            .map(|error| taxdb_error(error, program))
    }

    /// [`PrefetchTexts`] of the run, read once ([`PrefetchTexts::of`]): none without `taxdb.bti`
    /// on the search path.
    fn prefetch_texts(&self, db: &SeqDb) -> PrefetchTexts {
        *self.texts.get_or_init(|| {
            if !self.found(db) {
                return PrefetchTexts::default();
            }
            let Some(taxdb) = self.lazy_taxdb(db) else {
                return PrefetchTexts::default();
            };
            // Through the run's handle, whose texts of opening stay for its first lookup; a
            // database that does not open fails at that lookup.
            let Ok(taxdb) = taxdb.database() else {
                return PrefetchTexts {
                    open_failed: true,
                    ..PrefetchTexts::default()
                };
            };
            PrefetchTexts::of(taxdb)
        })
    }

    // NCBI's 256-slot cache of a volume (cited at `SlotHolds::walk`): a fetch of a sequence with
    // another taxid of the slot of `L` clears it, and the next fetch of `L` asks `GetTaxNames`
    // again, which writes the offset error again. How often it repeats in a prefetch follows the
    // order in which the object manager loads the batch's subjects, the keys of their Seq-id
    // handles and, for one key (every unpacked id), the addresses of their infos (review 1 of item
    // T: one query on a volume of the taxids 99990, 150, 99990 writes the message twice, two
    // queries once; fix 1: the same query once with a version 4 database or an absolute
    // `BLASTDB`): `prefetch_slot_plan` follows the keys and refuses where the addresses decide.
    /// Whether a volume of the database holds the taxid `L` of the offset error and another
    /// positive taxid of its slot, where NCBI's fetches can write the offset error more than once
    /// in a volume: the taxonomy database has the offset error of a positive taxid `L`
    /// ([`TaxdbRun::prefetch_texts`]), and a volume of the database holds `L` and another
    /// positive taxid of the same cache slot (`T & 255 == L & 255`), in any definition line of any
    /// sequence, whether or not a search reports them. One pass over the headers
    /// ([`SeqDb::visit_defline_set_taxids`] in ranges of [`crate::seqdb::HEADER_RANGE_SEQS`]), made
    /// only for such a damaged taxonomy database and once for the run; a header whose taxids do
    /// not decode is left to the lookups of the batches, which fail on it where it is reported.
    /// `(path of taxdb.bti, reason)` for the taxonomy cache collision, where a batch's prefetch
    /// ([`prefetch_slot_plan`]) and the reports' reads ([`load_read_texts`]) follow NCBI's order,
    /// the XML2 and JSON reports' too (they prefetch as the other formats,
    /// [`prefetches_subjects`]), and refuse what that order does not decide.
    fn cache_collision(&self, db: &SeqDb) -> Option<&(std::path::PathBuf, String)> {
        self.collisions(db).map(|collision| &collision.refusal)
    }

    /// Whether the volume `volume` of `db` is one of [`TaxdbRun::cache_collision`]'s: NCBI's cache
    /// is the volume's (`CSeqDBVol::m_TaxCache`), so another volume's taxids never take its slots.
    fn collision_volume(&self, db: &SeqDb, volume: usize) -> bool {
        self.collisions(db)
            .is_some_and(|collision| collision.volumes.contains(&volume))
    }

    /// [`CacheCollision`] of the run, found once ([`taxonomy_cache_collisions`]).
    fn collisions(&self, db: &SeqDb) -> Option<&CacheCollision> {
        self.collision
            .get_or_init(|| {
                let last = self.prefetch_texts(db).offset_error_taxid?;
                let volumes = taxonomy_cache_collisions(db, last);
                let &(volume, other) = volumes.first()?;
                let path = db.search_path()?.resolve_file(b"taxdb.bti")?;
                let volume_name = db
                    .volumes()
                    .get(volume)
                    .map_or_else(String::new, |vol| vol.base().display().to_string());
                let refusal = (
                    crate::utils::os_bytes::path_from_bytes(path),
                    format!(
                        "taxid {last}, the last entry of the taxonomy database, begins past the \
                         end of taxdb.btd, and the volume {volume_name} holds it and taxid \
                         {other}, which takes the same slot of NCBI BLAST+'s 256-slot taxonomy \
                         cache of a volume: NCBI writes \
                         \"{}\" again for each fetch of taxid {last} after one of {other}, in an \
                         order of fetches that LOSAT does not reproduce",
                        crate::seqdb::taxdb::MSG_OFFSET_ERROR
                    ),
                );
                Some(Box::new(CacheCollision {
                    refusal,
                    volumes: volumes.into_iter().map(|(volume, _)| volume).collect(),
                }))
            })
            .as_deref()
    }

    /// Whether a fetch of the run may be refused because of NCBI's taxonomy cache: a volume holds
    /// the offset error's taxid and another taxid of its slot ([`TaxdbRun::cache_collision`]).
    /// Such a run refuses a batch's prefetch or a report's read (in every format) where NCBI's
    /// order of its loads, or its keeping of a sequence read before, decides the texts ([`prefetch_slot_plan`], [`load_read_texts`]), which can be a later batch: BLASTX holds its XML document (outfmt 5, and 13 to 16) then, which
    /// the refusal drops; BLASTP's block search, and BLASTN's and TBLASTX's report streams,
    /// write the refusal in the block or batch that meets it, after the reports of the blocks or
    /// batches before.
    pub(crate) fn cache_may_refuse(&self, db: &SeqDb) -> bool {
        self.cache_collision(db).is_some()
    }

    /// LOSAT's refusal of a fetch of the run where NCBI's taxonomy cache would repeat the offset
    /// error ([`TaxdbRun::cache_collision`]), as a reader's refusal ([`TaxonomyRefusal`]) that names
    /// `program`; `Ok` for any other run. Used for secondary XML2/JSON taxonomy reads
    /// (`separate_xml2`, [`read_reported_taxonomy`]).
    fn refuse_cache_collision(&self, db: &SeqDb, program: &str) -> Result<()> {
        match self.cache_collision(db) {
            Some((path, message)) => Err(taxdb_error(
                SeqDbError::Unsupported {
                    path: path.clone(),
                    message: message.clone(),
                },
                program,
            )),
            None => Ok(()),
        }
    }

    /// The open of the database by the rows of a query batch whose report looks names up, made
    /// after the batch's prefetch ([`prefetch_messages`]) and before the next batch's: NCBI writes
    /// a batch's rows before it fetches the next batch, and a plural name looks taxid 0 up, which
    /// the prefetch does not, so the run's first lookup can be such a row's. The texts of opening,
    /// when this call opens the database, are kept for the rows ([`tabular_names`]). blast_formatter
    /// calls it at the first row that looks a name up, after the loads before that row. Nothing
    /// without `taxdb.bti` on the search path.
    pub(crate) fn open_for_rows(&self, db: &SeqDb, program: &str) -> Result<()> {
        if !self.found(db) {
            return Ok(());
        }
        let Some(taxdb) = self.lazy_taxdb(db) else {
            return Ok(());
        };
        let texts = match taxdb.open() {
            Ok(texts) => texts,
            // A file that does not open throws at each lookup and writes nothing: the rows decide
            // (the organism report leaves the HSP out, `report::tax_report::TaxLookups::look_up`;
            // a name field is refused, `tabular_names`).
            Err(SeqDbError::TaxdbThrows { .. }) => return Ok(()),
            Err(error) => return Err(taxdb_error(error, program)),
        };
        self.rows_open()
            .lock()
            .expect("the texts of opening")
            .extend(texts);
        Ok(())
    }

    /// The texts of opening that the `Hit`s of a held report made where NCBI makes it
    /// ([`TaxdbRun::open_for_rows`] at the first `Hit` that asks, in the [`subject_read_texts`] of
    /// its arrival), as the posts of `program` that the first `Hit` that asks writes
    /// (`report::blast_xml2::HeldArrival::opening`).
    pub(crate) fn take_rows_opening(&self, program: &str) -> Vec<u8> {
        let prefix = self.prefix(program);
        std::mem::take(&mut *self.rows_open().lock().expect("the texts of opening"))
            .iter()
            .flat_map(|line| {
                let mut post =
                    crate::seqdb::taxdb::err_post_line(prefix.as_deref(), line).into_bytes();
                post.push(b'\n');
                post
            })
            .collect()
    }

    /// The texts of opening kept for the rows ([`TaxdbRun::open_for_rows`]), made at the first use.
    fn rows_open(&self) -> &std::sync::Arc<std::sync::Mutex<Vec<String>>> {
        self.rows_open.get_or_init(Default::default)
    }

    /// The run's taxonomy database, a handle that opens it at its first name asked for and hands
    /// the texts of opening to the run's first lookup: the run's own handle over the files of `db`
    /// (`SeqDb::taxdb`, opened once for the database's runs and readers), or the handle of the run
    /// that this one follows ([`TaxdbRun::sequential_after`], [`TaxdbRun::sequential_with`]) or
    /// shares it with ([`TaxdbRun::share_taxdb_of`]), or the one that a request without a database
    /// made before in the run ([`TaxdbRun::request_taxdb`]). Each run is NCBI's process, whose first
    /// lookup writes the texts of opening, so another run of the same database writes them again
    /// at its own first lookup. `None` where `db` has no search path.
    fn taxdb(&self, db: &SeqDb) -> Option<std::sync::Arc<crate::seqdb::taxdb::LazyTaxDb>> {
        self.lazy_taxdb(db).map(std::sync::Arc::clone)
    }

    /// The run's taxonomy database where a request without a database looks names up, through the
    /// search path `path` of the run's settings ([`TaxdbSetting::taxdb_search_path`]): one handle
    /// for the run, as [`TaxdbRun::taxdb`]'s.
    fn request_taxdb(&self, path: SearchPath) -> std::sync::Arc<crate::seqdb::taxdb::LazyTaxDb> {
        std::sync::Arc::clone(
            self.lazy
                .get_or_init(|| std::sync::Arc::new(crate::seqdb::taxdb::LazyTaxDb::new(path))),
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:217-220
    /// The run's taxonomy database ([`TaxdbRun::request_taxdb`]) for the organism report of a
    /// request without a database (blast_formatter), where `taxdb.bti` is on the search path of
    /// the run's settings `setting`: the objects of one archive read one handle, so that the texts
    /// of opening come once, at the first lookup of any of them.
    pub(crate) fn request_report_taxdb(&self, setting: &TaxdbSetting) -> Option<SubjectTaxdb> {
        let path = setting.taxdb_search_path()?;
        Some(SubjectTaxdb(self.request_taxdb(path)))
    }

    /// [`TaxdbRun::taxdb`], borrowed.
    fn lazy_taxdb(&self, db: &SeqDb) -> Option<&std::sync::Arc<crate::seqdb::taxdb::LazyTaxDb>> {
        if let Some(taxdb) = self.lazy.get() {
            return Some(taxdb);
        }
        let files = db.taxdb()?;
        Some(self.lazy.get_or_init(|| {
            std::sync::Arc::new(crate::seqdb::taxdb::LazyTaxDb::over(std::sync::Arc::clone(
                files,
            )))
        }))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:218-221
    /// Takes the taxonomy database handle of `other` (the run of `other_db`) for this run's: NCBI
    /// builds one `CTaxDBFileInfo` per process (`static`, at the first `GetTaxNames`), which
    /// deltablast's domain database (`-rpsdb`) and `-db` share, so the texts of opening come once,
    /// at the first lookup of either (probes `txall.bad_magic` and `pt.bad_magic` of review 1 of
    /// line DBID item dlz, S2). The handle reads the files of `other_db`, which the domain
    /// database's readers read too (`SeqDb::share_taxdb_of`). A run that has asked for its own
    /// handle already keeps it.
    pub(crate) fn share_taxdb_of(&self, other: &TaxdbRun, other_db: &SeqDb) {
        if let Some(taxdb) = other.lazy_taxdb(other_db) {
            let _ = self.lazy.set(std::sync::Arc::clone(taxdb));
        }
    }

    /// NCBI's lookups of the volume's taxonomy cache where it loads the sequence `ordinal` of `db`:
    /// the positive taxids `lookups` in the order of `CSeqDBVol::x_GetTaxonomy`, a taxid of several
    /// definition lines once for each ([`blob_taxids`]). The texts of opening come with the run's
    /// first lookup; the taxonomy database is asked where a lookup of the offset error's taxid
    /// misses its slot of the cache ([`VolumeLookups::offset_slot`]) and, where `taxdb.btd` is mapped
    /// as a null pointer, at every lookup of another taxid ([`TaxdbRun::volume_load`]). Returns what
    /// each lookup that wrote a text wrote, by taxid, in the order of the lookups. A load whose texts NCBI's scope decides (a read again of a
    /// sequence loaded before, where its scope keeping it and loading it again write other texts,
    /// or a load after such a read) is LOSAT's refusal ([`TaxonomyRefusal`]), naming `program`.
    /// `planned`: the misses of a load of a batch's prefetch that NCBI's order of the loads gave
    /// ([`prefetch_slot_plan`]), recorded there. `by`: the subject whose Seq-align id asks for
    /// the sequence (NCBI's blob of that id, [`blob_name`]).
    #[allow(clippy::too_many_arguments)]
    fn load(
        &self,
        db: &SeqDb,
        taxdb: &crate::seqdb::taxdb::LazyTaxDb,
        ordinal: u32,
        by: u32,
        lookups: &[i32],
        planned: Option<&[bool]>,
        program: &str,
    ) -> Result<Vec<(i32, Vec<String>)>> {
        if lookups.is_empty() {
            return Ok(Vec::new());
        }
        let volume = db
            .volume_index(ordinal)
            .map_err(|error| database_error(error, program))?;
        let texts = self.prefetch_texts(db);
        let misses = match (texts.offset_error_taxid, planned) {
            (Some(_), Some(planned)) => Some(planned.to_vec()),
            (Some(last), None) => {
                let name = if lookups
                    .iter()
                    .any(|&taxid| tax_cache_slot(taxid) == tax_cache_slot(last))
                {
                    blob_name(db, ordinal, by, program)?
                } else {
                    BlobName::default()
                };
                Some(
                    self.slot_misses(db, volume, ordinal, &name, lookups, last)
                        .map_err(|cause| {
                            taxdb_error(slot_uncertain_error(db, volume, last, cause), program)
                        })?,
                )
            }
            (None, _) => None,
        };
        let open = taxdb.open().map_err(|error| taxdb_error(error, program))?;
        if self.records_lookups(db) {
            self.volume_lookups
                .lock()
                .expect("the volume lookups")
                .looked_up = true;
        }
        let mut answers = Vec::new();
        self.volume_load(
            taxdb,
            texts,
            misses.as_deref(),
            lookups.iter().copied(),
            open,
            &mut |taxid, messages| answers.push((taxid, messages)),
        )
        .map_err(|error| taxdb_error(error, program))?;
        Ok(answers)
    }

    /// Which of the lookups `lookups` of a load of the sequence `ordinal` by the blob name `name`
    /// in the volume `volume` ask the taxonomy database again for the offset error's taxid `last`
    /// ([`VolumeLookups::offset_slot`]).
    fn slot_misses(
        &self,
        db: &SeqDb,
        volume: usize,
        ordinal: u32,
        name: &BlobName,
        lookups: &[i32],
        last: i32,
    ) -> std::result::Result<Vec<bool>, SlotUncertain> {
        self.volume_lookups(db)
            .offset_slot(volume, ordinal, name, lookups, last)
    }

    /// The run's [`VolumeLookups`] on `db`, whose `kept` and `in_scope_kept` are NCBI's for `db`
    /// ([`keeps_every_load`], `!reads_may_load_again`; never in a sequential run, whose reads are
    /// all loads).
    fn volume_lookups(&self, db: &SeqDb) -> std::sync::MutexGuard<'_, VolumeLookups> {
        let mut record = self.volume_lookups.lock().expect("the volume lookups");
        record.kept = !record.sequential && keeps_every_load(db);
        record.in_scope_kept = !record.sequential && !reads_may_load_again(db);
        record
    }

    // NCBI asks `GetTaxNames` where the volume's 256-slot cache misses (cited at
    // `SlotHolds::walk`). Of what such an ask does, only three things reach the output of a load,
    // whose names nothing writes (`GetBioseq`'s sources; a title made from one asks the names
    // itself): the texts of opening the database at the process's first ask, the offset error at
    // each ask of its taxid `L`, and a fault where `taxdb.btd` is mapped as a null pointer. A
    // record read past a mapping that is not null is not a fault for certain and writes nothing
    // (`TaxDb::lookup`). So the taxonomy database is asked where `L` misses its slot
    // (`VolumeLookups::offset_slot`) and, with a null mapping, at every lookup of another taxid (the
    // first one that reads a record is NCBI's fault); the cache's other slots decide nothing.
    /// The asks of a load ([`TaxdbRun::load`]) whose lookups are `lookups`, by what the run's
    /// taxonomy database `taxdb` can write (`texts`) and which lookups of the offset error's taxid
    /// miss its slot (`misses`, [`TaxdbRun::slot_misses`]; `None` without that error): each ask
    /// given to `answer` with its texts, `open` (the texts of opening the database, where the
    /// load opened it) with the first lookup. Nothing is recorded per taxid, and a load of a run
    /// whose taxonomy database writes no offset error and maps a `taxdb.btd` that is not empty
    /// asks nothing.
    #[inline]
    fn volume_load(
        &self,
        taxdb: &crate::seqdb::taxdb::LazyTaxDb,
        texts: PrefetchTexts,
        misses: Option<&[bool]>,
        lookups: impl Iterator<Item = i32>,
        mut open: Vec<String>,
        answer: &mut impl FnMut(i32, Vec<String>),
    ) -> std::result::Result<(), SeqDbError> {
        for (index, taxid) in lookups.enumerate() {
            let ask = if Some(taxid) == texts.offset_error_taxid {
                misses.is_some_and(|misses| misses[index])
            } else {
                texts.maps_null
            };
            if ask || !open.is_empty() {
                let mut messages = std::mem::take(&mut open);
                if ask {
                    taxdb.lookup(taxid, &mut messages)?;
                }
                answer(taxid, messages);
            }
        }
        Ok(())
    }

    /// The run of a program that reads sequences without NCBI's object manager: dustmasker's and
    /// segmasker's `CMaskBDBReader`, blastdbcmd's formatters. Each read of a sequence is a load
    /// (`CSeqDB::GetBioseq`), whose lookups follow the volume's cache in the order of the reads
    /// ([`TaxdbRun::bioseq_texts`]); the names, `GetTaxInfo` and `-tax_info` ask the same
    /// taxonomy database ([`TaxdbRun::lookup`]), NCBI's one per process.
    pub(crate) fn sequential() -> Self {
        TaxdbRun {
            volume_lookups: std::sync::Mutex::new(VolumeLookups {
                sequential: true,
                ..VolumeLookups::default()
            }),
            ..TaxdbRun::default()
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:218-222 (one
    // `CTaxDBFileInfo` per process, made at the first `GetTaxNames`)
    /// A sequential run ([`TaxdbRun::sequential`]) of another `CSeqDB` of the process of this run:
    /// the taxonomy database is the one this run opened (NCBI's one per process), so its texts of
    /// opening are not written again; the volumes' caches are the new database's, whose lookups
    /// write their texts again (NCBI 2.17.0, windowmasker `-mk_counts -infmt blastdb`, line RG
    /// T8 survey W1: the open error once in three passes, the offset error in each).
    pub(crate) fn sequential_after(&self) -> Self {
        let run = TaxdbRun::sequential();
        if let Some(lazy) = self.lazy.get() {
            let _ = run.lazy.set(std::sync::Arc::clone(lazy));
        }
        if let Some(&texts) = self.texts.get() {
            let _ = run.texts.set(texts);
        }
        if let Some(&found) = self.found.get() {
            let _ = run.found.set(found);
        }
        run
    }

    /// [`TaxdbRun::sequential`] of one `CSeqDB` of a program that opens several, each with its
    /// volumes' caches, while the taxonomy database `taxdb` is the process's (NCBI's static
    /// `CTaxDBFileInfo`): blastdbcheck opens each volume as a database of its own. The texts of
    /// opening `taxdb` come with the first lookup of any of them.
    pub(crate) fn sequential_with(taxdb: std::sync::Arc<crate::seqdb::taxdb::LazyTaxDb>) -> Self {
        let run = Self::sequential();
        let _ = run.lazy.set(taxdb);
        run
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1462-1466
    // `GetBioseq` makes the sources of a Bioseq it gives (one with definition lines and, with its
    // data, letters) through `x_GetTaxonomy` (cited at `SlotHolds::walk`), whose `GetTaxNames`
    // writes its texts through `ERR_POST` where it reads them.
    /// The `ERR_POST` texts of `CSeqDB::GetBioseq` of NCBI's OID `oid` of `db` in a sequential run
    /// ([`TaxdbRun::sequential`]), whose definition lines are `set` and target `target`: the
    /// lookups of its positive taxids in the order of `x_GetTaxonomy`
    /// (`DeflineSet::taxonomy_order`, the target's line first) write the texts of opening the
    /// taxonomy database at the run's first lookup, and the offset error where a lookup of its
    /// taxid misses the volume's cache ([`VolumeLookups::offset_slot`]). Err: a lookup that reads a
    /// record of an empty `taxdb.btd` (NCBI maps it as a null pointer and faults) or a taxonomy
    /// database that does not open or read: LOSAT's refusal. A record read past NCBI's mapping of
    /// a `taxdb.btd` that is not empty is not refused here: nothing of its names is written (NCBI
    /// reads memory past its mapping there; whether it faults depends on its memory map). One path
    /// for every load, the search's ([`TaxdbRun::volume_load`]): the taxonomy database is asked
    /// only where a lookup can write a text or fault; a load of a run without the offset error
    /// asks nothing and allocates nothing. Inlined up to its first test: a sequence without a
    /// positive taxid, or a run without `taxdb.bti` on the search path once a load found none,
    /// asks nothing (the readers ask it of every sequence). After the run's first load, a load of
    /// a run whose taxonomy database has no offset error makes its asks here, in the reader's
    /// code: there is no slot to follow.
    #[inline]
    pub(crate) fn bioseq_texts(
        &self,
        db: &SeqDb,
        oid: u32,
        set: &crate::seqid::DeflineSet,
        target: Option<&crate::seqid::ParsedSeqId>,
    ) -> std::result::Result<Vec<String>, SeqDbError> {
        if self.found.get() == Some(&false) {
            return Ok(Vec::new());
        }
        let taxids = set.taxonomy_order(target);
        if let (Some(taxdb), Some(&prefetch)) = (self.lazy.get(), self.texts.get()) {
            if prefetch.offset_error_taxid.is_none() {
                let mut texts = Vec::new();
                self.volume_load(
                    taxdb,
                    prefetch,
                    None,
                    taxids,
                    Vec::new(),
                    &mut |_, messages| texts.extend(messages),
                )?;
                return Ok(texts);
            }
        }
        self.bioseq_loads(db, oid, taxids)
    }

    /// [`TaxdbRun::bioseq_texts`] of the run's first load of a sequence with a positive taxid
    /// (it resolves `taxdb.bti` and opens the database) and of each load where the slot of the
    /// offset error's taxid is followed (out of line: the readers' own code holds the rest).
    #[inline(never)]
    fn bioseq_loads(
        &self,
        db: &SeqDb,
        oid: u32,
        taxids: crate::seqid::defline_set::TaxonomyOrder<'_>,
    ) -> std::result::Result<Vec<String>, SeqDbError> {
        // NCBI's first lookup opens the database: at the first sequence with a positive taxid.
        if taxids.clone().next().is_none() {
            return Ok(Vec::new());
        }
        let mut open = Vec::new();
        let (taxdb, prefetch) = match (self.lazy.get(), self.texts.get()) {
            (Some(taxdb), Some(prefetch)) => (taxdb, *prefetch),
            _ => {
                let Some(taxdb) = self.lazy_taxdb(db).filter(|_| self.found(db)) else {
                    return Ok(Vec::new());
                };
                // The run's first lookup opens the database (its texts of opening come first);
                // the offset error's taxid and the null mapping are the same database's.
                open = taxdb.open()?;
                let prefetch = PrefetchTexts::of(taxdb.database()?);
                let _ = self.texts.set(prefetch);
                (taxdb, prefetch)
            }
        };
        // Only the slot of the offset error's taxid is followed: its volume, where the run's
        // taxonomy database has that error.
        let misses = match prefetch.offset_error_taxid {
            Some(last) => {
                let volume = db.oid_volume(oid)?;
                let lookups: Vec<i32> = taxids.clone().collect();
                // A read by the OID (`CSeqDB::GetBioseq`), not by a Seq-id handle: one name for
                // each sequence.
                let name = BlobName {
                    handle: Some([b"oid".as_slice(), &oid.to_le_bytes()].concat()),
                    ..BlobName::default()
                };
                Some(
                    self.slot_misses(db, volume, oid, &name, &lookups, last)
                        .map_err(|cause| slot_uncertain_error(db, volume, last, cause))?,
                )
            }
            None => None,
        };
        let mut texts = Vec::new();
        self.volume_load(
            taxdb,
            prefetch,
            misses.as_deref(),
            taxids,
            open,
            &mut |_, messages| texts.extend(messages),
        )?;
        Ok(texts)
    }

    /// `CSeqDBTaxInfo::GetTaxNames` of `taxid` through the run's taxonomy database (`GetTaxInfo`, the
    /// names of a title, `-tax_info`): the texts of opening it, when this call opens it, and of the
    /// lookup are appended to `messages`. [`TaxLookup::NotInIndex`] without a search path.
    ///
    /// [`TaxLookup::NotInIndex`]: crate::seqdb::taxdb::TaxLookup::NotInIndex
    pub(crate) fn lookup(
        &self,
        db: &SeqDb,
        taxid: i32,
        messages: &mut Vec<String>,
    ) -> std::result::Result<crate::seqdb::taxdb::TaxLookup, SeqDbError> {
        match self.lazy_taxdb(db) {
            Some(taxdb) => taxdb.lookup(taxid, messages),
            None => Ok(crate::seqdb::taxdb::TaxLookup::NotInIndex),
        }
    }

    /// The run's texts of the loads that NCBI does not make (`report::query_warnings::LoadTexts`),
    /// where its lookups can write a text (the offset error, or texts of opening the database):
    /// the model then records what each read's load looks up (`subject_read_texts`).
    fn load_texts(
        &self,
        db: &SeqDb,
    ) -> Option<std::sync::Arc<crate::report::query_warnings::LoadTexts>> {
        let texts = self.prefetch_texts(db);
        (texts.offset_error_taxid.is_some() || texts.opening).then(|| self.ledger())
    }

    /// The run's ledger of the texts of the loads that NCBI does not make (`load_texts`), also
    /// where the lookups write none: a load whose Seq-align id's lookup reads a UTF8String header
    /// leaves NCBI's warning there (`ReadLoad::of_scope_utf8`).
    fn ledger(&self) -> std::sync::Arc<crate::report::query_warnings::LoadTexts> {
        std::sync::Arc::clone(&self.load_texts)
    }

    /// [`TaxdbRun::volume_lookups_of`] of a load, with the length of the start of its text that
    /// is the texts of opening the database (the run's first load writes them before the texts of
    /// its asks, `TaxdbRun::load`; the only text of a lookup is the offset error).
    #[allow(clippy::too_many_arguments)]
    fn load_text(
        &self,
        db: &SeqDb,
        taxdb: &crate::seqdb::taxdb::LazyTaxDb,
        (ordinal, by): (u32, u32),
        lookups: &[i32],
        planned: Option<&[bool]>,
        lower: Option<&str>,
        program: &str,
    ) -> Result<(Vec<u8>, usize)> {
        let mut text = String::new();
        let mut opening = 0;
        for (_, messages) in self.load(db, taxdb, ordinal, by, lookups, planned, program)? {
            for line in messages {
                let opens = line != crate::seqdb::taxdb::MSG_OFFSET_ERROR;
                text.push_str(&crate::seqdb::taxdb::err_post_line(lower, &line));
                text.push('\n');
                if opens {
                    opening = text.len();
                }
            }
        }
        Ok((text.into_bytes(), opening))
    }

    /// [`TaxdbRun::load`] of the sequence `ordinal` by the Seq-align id of the subject `by`, its
    /// texts appended to `text` as `ERR_POST` lines of the program `lower`.
    #[allow(clippy::too_many_arguments)]
    fn volume_lookups_of(
        &self,
        db: &SeqDb,
        taxdb: &crate::seqdb::taxdb::LazyTaxDb,
        (ordinal, by): (u32, u32),
        lookups: &[i32],
        lower: Option<&str>,
        text: &mut String,
        program: &str,
    ) -> Result<()> {
        for (_, messages) in self.load(db, taxdb, ordinal, by, lookups, None, program)? {
            for line in messages {
                text.push_str(&crate::seqdb::taxdb::err_post_line(lower, &line));
                text.push('\n');
            }
        }
        Ok(())
    }
}

/// LOSAT's refusal of a load in the volume `volume` of `db` whose texts of the offset error of
/// taxid `last` NCBI's scope decides ([`SlotUncertain`], [`VolumeLookups::offset_slot`]): the
/// reader's refusal of `taxdb.bti` that names the read and the load of the other taxid of the
/// slot before it ([`taxdb_error`] makes it a [`TaxonomyRefusal`] that names the program).
fn slot_uncertain_error(db: &SeqDb, volume: usize, last: i32, cause: SlotUncertain) -> SeqDbError {
    let volume_name = volume_name(db, volume);
    let path = taxdb_bti_path(db);
    if let Some(order) = cause.order {
        return SeqDbError::Unsupported {
            path,
            message: slot_order_message(db, &volume_name, last, cause, order),
        };
    }
    if cause.unnamed {
        return SeqDbError::Unsupported {
            path,
            message: format!(
                "taxid {last}, the last entry of the taxonomy database, begins past the end of \
                 taxdb.btd, and the run reads database sequence {} of the volume {volume_name}, \
                 which holds it or another taxid of its slot of NCBI BLAST+'s 256-slot taxonomy \
                 cache of a volume, by a Seq-align id \
                 whose Seq-id handle LOSAT does not know (a text id with neither accession nor \
                 name, for which NCBI makes a new handle and so a new load at each read, or a giim \
                 id): those loads decide how often NCBI writes \"{}\", which LOSAT does not \
                 reproduce",
                db.oid(cause.ordinal),
                crate::seqdb::taxdb::MSG_OFFSET_ERROR
            ),
        };
    }
    let read = if cause.again {
        format!(
            "reads database sequence {} of the volume {volume_name}, which holds it, again",
            db.oid(cause.ordinal)
        )
    } else {
        format!(
            "fetches database sequence {} of the volume {volume_name}, which holds it,",
            db.oid(cause.ordinal)
        )
    };
    let after = match cause.after {
        Some(fetch) if fetch.ordinal == cause.ordinal => {
            format!("after its own taxid {}", fetch.taxid)
        }
        Some(SlotFetch {
            ordinal,
            taxid,
            maybe: true,
            ..
        }) => format!(
            "after the prefetch of a query batch, whose lookup of a Seq-align id failed, loaded \
             database sequence {} with taxid {taxid} before that failure or not at all",
            db.oid(ordinal)
        ),
        Some(SlotFetch {
            ordinal,
            taxid,
            again: false,
            ..
        }) => format!(
            "after the run's fetch of database sequence {} with taxid {taxid}",
            db.oid(ordinal)
        ),
        Some(SlotFetch {
            ordinal,
            taxid,
            again: true,
            ..
        }) => format!(
            "after the run read database sequence {} again, whose load looks up taxid {taxid}",
            db.oid(ordinal)
        ),
        None => "after another taxid".to_string(),
    };
    let scope = match cause.after {
        _ if cause.again => {
            "there again where its scope loads that sequence again and not where it keeps it"
                .to_string()
        }
        Some(fetch) if fetch.maybe => format!(
            "there or not as that prefetch loaded database sequence {} or not",
            db.oid(fetch.ordinal)
        ),
        Some(fetch) => format!(
            "there or not as its scope loaded database sequence {} again or kept it",
            db.oid(fetch.ordinal)
        ),
        None => "there or not as its scope kept the sequences read before".to_string(),
    };
    SeqDbError::Unsupported {
        path,
        message: format!(
            "taxid {last}, the last entry of the taxonomy database, begins past the end of \
             taxdb.btd, and the run {read} {after}, which takes the same slot of NCBI \
             BLAST+'s 256-slot taxonomy cache of a volume: \
             NCBI writes \"{}\" {scope}, which LOSAT does not reproduce",
            crate::seqdb::taxdb::MSG_OFFSET_ERROR
        ),
    }
}

/// The reason of [`slot_uncertain_error`] where the order of a batch's prefetch is the cause
/// ([`SlotOrder`]): of the loads of one key whose order changes the number of offset errors, or of
/// a later load after them.
fn slot_order_message(
    db: &SeqDb,
    volume_name: &str,
    last: i32,
    cause: SlotUncertain,
    order: SlotOrder,
) -> String {
    let pair = if order.first == order.second {
        format!(
            "database sequence {} of the volume {volume_name} twice",
            db.oid(order.first)
        )
    } else {
        format!(
            "database sequences {} and {} of the volume {volume_name}",
            db.oid(order.first),
            db.oid(order.second)
        )
    };
    let taxa = if order.taxid == last {
        format!("taxid {last}")
    } else {
        format!("taxids {last} and {}", order.taxid)
    };
    let what = if cause.again && (cause.ordinal == order.first || cause.ordinal == order.second) {
        format!(
            "the prefetch of a query batch reads {pair}, database sequence {} again (NCBI's data \
             loader may keep it from an earlier load)",
            db.oid(cause.ordinal)
        )
    } else if cause.again {
        format!(
            "the run reads database sequence {} again (NCBI's data loader may keep it from an \
             earlier load), after the prefetch of a query batch read {pair}",
            db.oid(cause.ordinal)
        )
    } else if cause.ordinal == order.first {
        format!("the prefetch of a query batch reads {pair}")
    } else {
        format!(
            "the run fetches database sequence {}, which holds it, after the prefetch of a query \
             batch read {pair}",
            db.oid(cause.ordinal)
        )
    };
    format!(
        "taxid {last}, the last entry of the taxonomy database, begins past the end of taxdb.btd, \
         and {what}: their lookups of {taxa} take the same slot of NCBI BLAST+'s 256-slot taxonomy \
         cache of a volume, and NCBI loads them in the \
         order of the addresses of their Seq-id handles, which decides how often it writes \
         \"{}\"; LOSAT does not reproduce that order",
        crate::seqdb::taxdb::MSG_OFFSET_ERROR
    )
}

/// LOSAT's refusal of a taxonomy database record (`read_reported_taxonomy`): a name NCBI reads
/// past its mapping of `taxdb.btd`, or a record of an empty one (NCBI faults). A run that
/// holds its XML2 or JSON document drops it on this error and no other (BLASTX,
/// `XmlRefusal::of_taxonomy`); the other errors of the lookups (a read error of a file) are not
/// refusals, and the held document is written as NCBI writes what it has.
#[derive(Debug)]
pub(crate) struct TaxonomyRefusal {
    text: String,
    /// The refusal is of a load of a subject with a taxid where a file of the taxonomy database
    /// does not open (`SeqDbError::TaxdbThrows`): NCBI's load throws there, which its prefetch
    /// catches ([`batch_prefetch`]) and its reports do not read as LOSAT does.
    load_throws: bool,
    /// The refusal is of a lookup that reads a record of an empty `taxdb.btd`
    /// (`SeqDbError::TaxdbNullMap`), or of a title made from the source that such a lookup names
    /// (`report::defline::SourceTaxname::NullMapped`, [`null_mapped_refusal`]), where NCBI
    /// crashes ([`batch_loads_error`]).
    ncbi_crashes: bool,
}

impl TaxonomyRefusal {
    /// Whether `error` is the refusal of a load that throws where a file of the taxonomy database
    /// does not open ([`TaxonomyRefusal::load_throws`]).
    fn of_load_that_throws(error: &anyhow::Error) -> bool {
        error
            .downcast_ref::<TaxonomyRefusal>()
            .is_some_and(|refusal| refusal.load_throws)
    }

    /// Whether `error` is the refusal of a lookup where NCBI crashes
    /// ([`TaxonomyRefusal::ncbi_crashes`]), which fails the query batch whose loads make it after
    /// the reports of the batches before ([`batch_loads_error`]); a run that holds its BLAST XML,
    /// XML2 or JSON document writes what it holds of those batches (BLASTX,
    /// `blast_xml::drops_held_document`). Any other refusal is returned as it is: each program's
    /// loop places it, after the reports of the batches before in BLASTN's and TBLASTX's streams
    /// (TBLASTX: D-SO-5), before the run's first byte where the program models every batch first.
    pub(crate) fn fails_its_batch(error: &anyhow::Error) -> bool {
        error
            .downcast_ref::<TaxonomyRefusal>()
            .is_some_and(|refusal| refusal.ncbi_crashes)
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:259-277
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:767-790
/// The error `error` of the loads of the query batch whose first query is `query` (in the
/// numbering of the search call that makes them: its prefetch, and where that is off or fails its
/// reports' reads of the subjects one by one and the lookups of their rows), as every search
/// program's batch loop takes it. LOSAT's refusal of a lookup that reads a record of an empty
/// `taxdb.btd` ([`TaxonomyRefusal::ncbi_crashes`]) is of a step where NCBI crashes: NCBI's
/// mapping of the file is a null pointer, and its run ends at that load, after it wrote the reports
/// of the batches before. So the refusal fails that batch
/// (`blastinput::app::ErrorAfterBatchReports`, as NCBI's own error of a lookup of the batch's
/// prefetch does, [`prefetch_stop`]): the prologs, the reports of the batches before without the
/// epilog, then the refusal, in every program and format (line DBID rf-1, DECISIONS 62 (22);
/// drop-in survey DECISIONS 44, the Owner's 2026-11-03 (b): no check before the search, extended
/// to every program, Owner-delegated; the form the Owner chose for TBLASTX's X2c refusal, Q-X2c,
/// 2026-11-16). Any other error is returned as it is.
pub(crate) fn batch_loads_error(query: usize, error: anyhow::Error) -> anyhow::Error {
    if TaxonomyRefusal::fails_its_batch(&error) {
        return ErrorAfterBatchReports::of_batch(query, error).into();
    }
    error
}

/// [`batch_loads_error`] for a program that models every batch's loads before it writes a report
/// and ends the run at the failing batch itself (TBLASTN): `Ok` with the batch of the searched
/// queries `span` and the error that it fails with, `Err` with any other error.
pub(crate) fn batch_loads_failure(
    span: std::ops::Range<usize>,
    error: anyhow::Error,
) -> Result<(std::ops::Range<usize>, anyhow::Error)> {
    match batch_loads_error(span.start, error).downcast::<ErrorAfterBatchReports>() {
        Ok(failure) => Ok((span, failure.error)),
        Err(error) => Err(error),
    }
}

impl std::fmt::Display for TaxonomyRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.text)
    }
}

impl std::error::Error for TaxonomyRefusal {}

/// [`taxdb_error`] for the tests of the callers' error handling.
#[cfg(test)]
pub(crate) fn taxdb_error_for_tests(error: SeqDbError) -> anyhow::Error {
    taxdb_error(error, "BLASTX")
}

/// The error of a taxonomy database lookup or open: [`TaxonomyRefusal`] for a refusal of the
/// reader (`SeqDbError::Unsupported`), [`database_error`] for the others.
fn taxdb_error(error: SeqDbError, program: &str) -> anyhow::Error {
    if let SeqDbError::TaxdbThrows { .. } = &error {
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1146-1155
        // The Bioseq's taxonomy catches only a `CSeqDBException`: the load throws `CMemoryFile`'s
        // exception, and each report then reads the subject as its own `catch` decides (line WQA
        // D18b probe 12: `Unknown` ids and titles, `N/A` names, alignments without sequences, or
        // the exception, exit status 255), which LOSAT does not write. The formats that NCBI
        // writes the same are not refused (`report::db_subject::unchanged_by_load_throws`); the
        // words say what the user can do.
        return anyhow::Error::new(TaxonomyRefusal {
            text: format!(
                "{error}; NCBI BLAST+ 2.17.0 then fails at each taxonomy lookup and writes this \
                 output differently or stops, which LOSAT's {program} does not support; make the \
                 file readable, or move it off the BLASTDB path"
            ),
            load_throws: true,
            ncbi_crashes: false,
        });
    }
    let ncbi_crashes = matches!(error, SeqDbError::TaxdbNullMap { .. });
    let refused = ncbi_crashes || matches!(error, SeqDbError::Unsupported { .. });
    let error = database_error(error, program);
    if refused {
        anyhow::Error::new(TaxonomyRefusal {
            text: format!("{error:#}"),
            load_throws: false,
            ncbi_crashes,
        })
    } else {
        error
    }
}

/// The Blast-def-line taxid of each reported subject by rank (0 for none and for a subject
/// that is not in `reported`), which the XML2 and JSON formats write in the `Hit` description,
/// and what the taxonomy database says about it. They are read apart from the titles, for those
/// formats only. `ordinals[rank]` is the ordinal id of the subject of rank `rank`.
///
/// NCBI writes the scientific name of a taxid when it finds `taxdb.bti` on the search path
/// (`data4xml2format.cpp x_InitCommon`, `blastxml2_format.cpp:380-386`; validity is not
/// checked): `taxonomy[rank]` is then `Named`, or `NotFound` when the taxonomy database does
/// not know the taxid (the description is the id alone). Without `taxdb.bti`, or without a
/// taxid, `taxonomy` is empty. A taxonomy database that LOSAT cannot read as NCBI does is a
/// refusal made here, before any byte is written (a scientific name of any bytes is written as
/// NCBI's streams write it).
///
/// NCBI's messages about the taxonomy database go to standard error, and not here: those of the
/// loads of the reported subjects (the lookup that the volume makes for each taxid of a fetched
/// subject, `CSeqDBVol::x_GetTaxonomy`, once per volume and taxid) are the batch's prefetch's
/// ([`batch_prefetch`]) or, where it is off, the reads of the `Hit`s ([`subject_read_texts`]),
/// which the caller models before this call; the texts of opening the database where a `Hit`'s
/// own lookup opens it ([`TaxdbRun::open_for_rows`], [`RowLookups::Taxids`]) are in the returned
/// [`TaxdbNotes`], which writes them at the first `Hit` that asks, and those of the lookup of each
/// `Hit` are in `taxonomy` and written at the hit ([`TaxdbPrinter::at_hit`]). `program` is the
/// program that refuses, as LOSAT's refusals name it (`BLASTP`); its messages name it in lower
/// case.
///
/// The database's reported sequences can have parsed Seq-ids (`parsed[rank]`, empty where none
/// has): the third vector holds, by rank, what the taxonomy database said about the taxid of each
/// definition line of such a sequence (empty where nothing was asked), as NCBI's `HitDescr` loop
/// asks it (`SubjectNames::of_parsed`): `Unnamed` for a definition line without a taxid, and no
/// answer after the first `NotFound` nor from the first definition line without a Seq-id on
/// (NCBI's loop ends there). The volume's lookups are those of
/// `ParsedSubject::volume_taxids`.
///
/// On a database whose volume holds the offset error's taxid and another taxid of its slot
/// ([`TaxdbRun::cache_collision`]), a secondary XML2/JSON format after a non-XML2 first format
/// (`TaxdbRun::set_separate_xml2`) is refused (`TaxdbRun::refuse_cache_collision`); otherwise those
/// loads are the caller's model too: a batch's prefetch in the order of its Seq-id handles
/// ([`prefetch_slot_plan`]), or with the prefetch off each `Hit`'s read in the report's order
/// ([`load_read_texts`]), as for the other formats, which refuse what that order does not decide.
///
/// `opens`: whether these lookups are where NCBI makes them. A held report of psiblast's XML2 and
/// JSON (`report::blast_xml2::HeldArrival`) makes them later, at the next report's arrival, whose
/// model writes the texts of opening (`TaxdbRun::take_rows_opening`): without `opens` the run's
/// database is not opened here and no texts of opening are returned (the answers come from a
/// handle of the same files where the run's has not opened it yet).
pub(crate) fn read_reported_taxonomy<P>(
    db: &SeqDb,
    run: &TaxdbRun,
    ordinals: &[u32],
    reported: &std::collections::BTreeSet<usize>,
    parsed: &[Option<P>],
    (program, opens): (&str, bool),
) -> Result<(
    Vec<i32>,
    Vec<crate::report::blast_xml::HitTaxonomy>,
    Vec<Vec<crate::report::blast_xml::HitTaxonomy>>,
    TaxdbNotes,
)>
where
    P: std::ops::Deref<Target = crate::report::db_subject::ParsedSubject>,
{
    use crate::report::blast_xml::HitTaxonomy;
    let parsed_subject = |rank: usize| parsed.get(rank).and_then(Option::as_deref);
    let defline_taxids = |subject: &crate::report::db_subject::ParsedSubject| -> Vec<i32> {
        subject
            .deflines()
            .iter()
            .map(|defline| defline.taxid.unwrap_or(0))
            .collect()
    };
    let mut taxids = vec![0; ordinals.len()];
    let mut any_taxid = false;
    for &rank in reported {
        if let Some(subject) = parsed_subject(rank) {
            any_taxid |= defline_taxids(subject).iter().any(|&taxid| taxid != 0);
            continue;
        }
        let defline_taxids = db
            .defline_taxids(ordinals[rank])
            .map_err(|error| database_error(error, program))?;
        // One definition line per reported sequence (`stored_title`).
        taxids[rank] = defline_taxids.first().copied().unwrap_or(0);
        any_taxid |= taxids[rank] != 0;
    }
    if !any_taxid || !db.taxdb_found() {
        return Ok((taxids, Vec::new(), Vec::new(), TaxdbNotes::default()));
    }
    let Some(lazy) = run.taxdb(db) else {
        return Ok((taxids, Vec::new(), Vec::new(), TaxdbNotes::default()));
    };
    if run.separate_xml2 && run.cache_collision(db).is_some() {
        run.refuse_cache_collision(db, program)?;
    }
    // NCBI opens the database at its first lookup: a load's (the texts are the load's, modelled
    // before this call) or a `Hit`'s, whose texts the caller's model of the batches kept
    // ([`TaxdbRun::open_for_rows`]); the texts are written at the first `Hit` that asks. The open
    // here makes texts only where that model opened nothing (no `Hit` asks). A held report's
    // lookups (not `opens`) read the run's database without its texts of opening, which stay for
    // the run's first lookup (`LazyTaxDb::database`). The `Hit`s' lookups read the opened
    // database (`TaxDb::names`), so they take no text of opening either way.
    let open = if opens {
        let mut open = std::mem::take(&mut *run.rows_open().lock().expect("the texts of opening"));
        open.extend(lazy.open().map_err(|error| taxdb_error(error, program))?);
        open
    } else {
        Vec::new()
    };
    lazy.database()
        .map_err(|error| taxdb_error(error, program))?;
    let notes = TaxdbNotes {
        program: run.prefix(program),
        open,
    };
    let mut lookups = HitLookups {
        taxdb: lazy,
        asked: Default::default(),
        program,
        open: Some(Vec::new()),
    };
    let mut taxonomy = vec![HitTaxonomy::Unnamed; taxids.len()];
    let mut parsed_taxonomy = vec![Vec::new(); if parsed.is_empty() { 0 } else { taxids.len() }];
    for &rank in reported {
        match parsed_subject(rank) {
            Some(subject) => parsed_taxonomy[rank] = lookups.of_deflines(subject.deflines())?,
            None if taxids[rank] == 0 => {}
            None => taxonomy[rank] = lookups.of(taxids[rank])?,
        }
    }
    Ok((taxids, taxonomy, parsed_taxonomy, notes))
}

/// The lookups of the taxids of XML2's and JSON's `Hit` descriptions (`CSeqDB::GetTaxInfo`) in
/// the taxonomy database `taxdb`, each taxid once: those of a report's database sequences
/// ([`read_reported_taxonomy`]) and of the definition lines that a request's Bioseqs carry
/// ([`HitLookups::for_request_lines`]), one path for both.
pub(crate) struct HitLookups<'p> {
    taxdb: Arc<crate::seqdb::taxdb::LazyTaxDb>,
    asked: std::collections::BTreeMap<i32, crate::report::blast_xml::HitTaxonomy>,
    /// The program that refuses ([`taxdb_error`]).
    program: &'p str,
    /// The texts of opening, kept for the first `Hit` that asks ([`TaxdbNotes`]), where these
    /// lookups open the database themselves (`for_request_lines`): `None` before the first
    /// lookup; [`read_reported_taxonomy`] opens it before its lookups, and returns its texts.
    open: Option<Vec<String>>,
}

impl<'p> HitLookups<'p> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/data4xml2format.cpp:147-151
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:379-386
    /// The lookups of the definition lines of a request's Bioseqs (an `ASN1_BlastDefLine` user
    /// object, `writedb::deflines::decode_request_deflines`), which XML2 and JSON make as for a
    /// database sequence's lines where `taxdb.bti` is on the search path (`m_TaxDBFound`): that of
    /// the database `db`, or without one that of the run's settings `setting` (`CSeqDB::GetTaxInfo`
    /// opens its taxonomy database through it). `None` where it is not found: no name is looked
    /// up. The database opens at the first lookup, whose texts go to the first `Hit` that asks
    /// ([`HitLookups::into_notes`]).
    pub(crate) fn for_request_lines(
        run: &TaxdbRun,
        db: Option<&SeqDb>,
        setting: &TaxdbSetting,
        program: &'p str,
    ) -> Option<Self> {
        let taxdb = match db {
            Some(db) => run.found(db).then(|| run.taxdb(db)).flatten()?,
            None => run.request_taxdb(setting.taxdb_search_path()?),
        };
        Some(HitLookups {
            taxdb,
            asked: Default::default(),
            program,
            open: None,
        })
    }

    /// What the taxonomy database says about `taxid` (`CSeqDB::GetTaxInfo` of a `Hit`
    /// description): `Named` with the scientific name, or `NotFound` with the lookup's messages.
    fn of(&mut self, taxid: i32) -> Result<crate::report::blast_xml::HitTaxonomy> {
        use crate::report::blast_xml::HitTaxonomy;
        if let std::collections::btree_map::Entry::Vacant(slot) = self.asked.entry(taxid) {
            let mut messages = Vec::new();
            // The texts of opening were taken before (`open`), or stay for the run's first lookup
            // (a held report, `read_reported_taxonomy`): these reads take none.
            let found = self
                .taxdb
                .database()
                .and_then(|taxdb| taxdb.names(taxid, &mut messages))
                .map_err(|error| taxdb_error(error, self.program))?;
            // The scientific name reaches NCBI's stream as it is (raw bytes of `taxdb.btd`): the
            // XML stream writes or throws on them (`report::serial::xml`), JSON writes them.
            let answer = match found {
                Some(names) => HitTaxonomy::Named(names.scientific_name),
                None => HitTaxonomy::NotFound(messages),
            };
            slot.insert(answer);
        }
        Ok(self.asked[&taxid].clone())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:370-386
    /// What the taxonomy database says about the taxid of each definition line of `deflines`, as
    /// NCBI's `HitDescr` loop asks it (`SubjectNames::of_parsed`): `Unnamed` for a line without a
    /// taxid, and no answer after the first `NotFound` nor from the first line without a Seq-id
    /// on (the loop throws there before it looks its taxid up). Empty where no line has a taxid
    /// (nothing is asked).
    pub(crate) fn of_deflines(
        &mut self,
        deflines: &[crate::seqid::BlastDefline],
    ) -> Result<Vec<crate::report::blast_xml::HitTaxonomy>> {
        use crate::report::blast_xml::HitTaxonomy;
        if deflines
            .iter()
            .all(|defline| defline.taxid.unwrap_or(0) == 0)
        {
            return Ok(Vec::new());
        }
        if self.open.is_none() {
            let texts = self
                .taxdb
                .open()
                .map_err(|error| taxdb_error(error, self.program))?;
            self.open = Some(texts);
        }
        let ends = deflines.iter().position(|defline| defline.ids.is_empty());
        let mut answers = Vec::new();
        for defline in deflines.iter().take(ends.unwrap_or(usize::MAX)) {
            let answer = match defline.taxid.unwrap_or(0) {
                0 => HitTaxonomy::Unnamed,
                taxid => self.of(taxid)?,
            };
            let stop = matches!(answer, HitTaxonomy::NotFound(_));
            answers.push(answer);
            if stop {
                break;
            }
        }
        Ok(answers)
    }

    /// These lookups' texts of opening the database into `notes`, for the first `Hit` that asks
    /// (the run's first lookup: NCBI writes a query's whole document after its lookups).
    pub(crate) fn into_notes(self, run: &TaxdbRun, notes: &mut TaxdbNotes) {
        let Some(texts) = self.open.filter(|texts| !texts.is_empty()) else {
            return;
        };
        if notes.open.is_empty() {
            notes.program = run.prefix(self.program);
        }
        notes.open.extend(texts);
    }
}

/// The `[BLAST] BLASTDB` value of a run's application settings (`ApplicationSettings::blastdb`):
/// the registry's part of the search path through which a `-subject` search's reports look for the
/// taxonomy database (`subject_taxonomy`). The command line takes it from its settings; the library
/// API (`api::run`, with the call's start) and LOSAT Web (`web/adapter`, with its run's start) give
/// it to a search of records (`api::start::give_subject_taxdb`).
#[derive(Clone, Debug)]
pub struct TaxdbSetting(Option<Vec<u8>>);

impl TaxdbSetting {
    /// The value of `settings`.
    pub(crate) fn of(settings: &ApplicationSettings) -> Self {
        TaxdbSetting(settings.blastdb.clone())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:217-220
    /// The search path of this setting (the current directory, `BLASTDB` and the registry's
    /// `[BLAST] BLASTDB`, `SeqDB_ResolveDbPath`) where `taxdb.bti` is on it, through which NCBI's
    /// lookups of a taxid without a database (`CSeqDB::GetTaxInfo`) open the taxonomy database;
    /// `None` where it is not.
    pub(crate) fn taxdb_search_path(&self) -> Option<SearchPath> {
        let path = SearchPath::from_environment(self.0.as_deref());
        path.resolve_file(b"taxdb.bti").is_some().then_some(path)
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:126-135
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:582-606
/// The tabular specification of the `-outfmt` value `outfmt` for `app` (`None`: not a tabular
/// format, or a value that does not parse) ([`outfmts_need_subject_taxdb`]).
fn tabular_spec_for_taxdb(
    outfmt: impl AsRef<[u8]>,
    app: crate::report::archive::options::RequestKind,
) -> Option<crate::report::tabular::TabularSpec> {
    let choice = crate::blastinput::app::parse_formatting_string(outfmt).ok()?;
    let report = crate::blastinput::app::ReportFormat::from_number(choice.number)?;
    crate::report::tabular::TabularSpec::of_app(report, &choice, app)
}

/// Whether any format in `outfmts` looks every taxid up for a `-subject` search (`x_CheckTaxDB`
/// plural names or outfmt 18, `TabularSpec::looks_up_every_taxid`): the taxonomy files of a run
/// (`report::log_inputs::db_use`).
pub(crate) fn outfmts_need_subject_taxdb<O: AsRef<[u8]>>(
    outfmts: impl IntoIterator<Item = O>,
    kind: crate::report::archive::options::RequestKind,
) -> bool {
    outfmts.into_iter().any(|outfmt| {
        tabular_spec_for_taxdb(outfmt, kind).is_some_and(|spec| spec.looks_up_every_taxid())
    })
}

/// What the tabular reports of a `-subject` search know of the taxonomy database
/// (`subject_taxonomy`).
#[derive(Clone, Debug, Default)]
pub(crate) struct SubjectTaxonomy {
    /// The organism report's database (outfmt 18, `SubjectTaxdb`), when `taxdb.bti` is on the
    /// search path.
    pub(crate) taxdb: Option<SubjectTaxdb>,
    /// Whether `taxdb.bti` is on the search path; `None` when no report looks every taxid up.
    pub(crate) found: Option<bool>,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:582-606
/// What the tabular reports `specs` of a `-subject` search ask of the
/// taxonomy database where NCBI makes their formatters: whether `taxdb.bti` is on the search path
/// of `setting` (`x_CheckTaxDB`'s `SeqDB_ResolveDbPath` of `taxdb.bti`: the current directory,
/// `BLASTDB` and the registry's `[BLAST] BLASTDB`, as a database is looked for, `seqdb::SearchPath`)
/// for the plural names, which warn without it, and the organism report, whose lookups open it
/// (`SubjectTaxdb`). A report of singular names reads nothing: NCBI looks a singular name up by
/// the subject's taxid, and the records of `-subject` have none. `setting` `None`: not found (a
/// search whose caller gives no settings).
///
/// The command line and the searches of records of the library and of LOSAT Web (with their run's
/// settings, `api::start::give_subject_taxdb`) call it at the same point, after the options are
/// processed (each program's `open_search_database`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:126-134
pub(crate) fn subject_taxonomy<'s>(
    setting: Option<&TaxdbSetting>,
    specs: impl IntoIterator<Item = &'s crate::report::tabular::TabularSpec>,
) -> SubjectTaxonomy {
    let (mut looks_up, mut tax_report) = (false, false);
    for spec in specs {
        looks_up |= spec.looks_up_every_taxid();
        tax_report |= spec.kind == crate::report::tabular::TabularKind::TaxReport;
    }
    if !looks_up {
        return SubjectTaxonomy::default();
    }
    let Some(setting) = setting else {
        return SubjectTaxonomy {
            taxdb: None,
            found: Some(false),
        };
    };
    let path = setting.taxdb_search_path();
    let found = path.is_some();
    // The organism report's lookups open the run's own database.
    let taxdb = path.filter(|_| tax_report).map(|path| {
        SubjectTaxdb(std::sync::Arc::new(crate::seqdb::taxdb::LazyTaxDb::new(
            path,
        )))
    });
    SubjectTaxonomy {
        taxdb,
        found: Some(found),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:217-220
/// The taxonomy database of a `-subject` search's organism report (outfmt 18): NCBI's
/// `GetTaxNames` opens its static `CTaxDBFileInfo` through the search path of NCBI's databases at
/// the report's first lookup. One per run, as a `-db` search's (`TaxdbRun`), made by
/// `subject_taxonomy` (none where the search has no settings: every lookup fails); for
/// blast_formatter, whose run may print several requests, [`TaxdbRun::request_report_taxdb`].
#[derive(Clone, Debug)]
pub struct SubjectTaxdb(std::sync::Arc<crate::seqdb::taxdb::LazyTaxDb>);

impl SubjectTaxdb {
    /// The names that the organism report of a query batch asks for in it
    /// (`TabularNames::for_report`); a database that LOSAT cannot read as NCBI does is refused as
    /// in [`tabular_names`]. `prefix`: of the messages ([`TaxdbRun::prefix`]).
    pub(crate) fn report_names(
        &self,
        prefix: Option<&str>,
    ) -> crate::report::tabular::TabularNames {
        crate::report::tabular::TabularNames::for_report(
            crate::report::tax_report::TaxNamesDb::new(
                std::sync::Arc::clone(&self.0),
                None,
                taxdb_error,
            ),
            prefix,
        )
    }
}

/// The names of the taxonomy database that the rows of a tabular report with a name field look
/// up (`report::tabular::TabularNames`) for its subjects `taxonomies`, through the run's
/// database; `None` without a name field or without `taxdb.bti` on the search path (every lookup
/// fails, silently). A taxonomy database that LOSAT cannot read as NCBI does is refused as in
/// [`read_reported_taxonomy`], before any byte of the report.
pub(crate) fn tabular_names<'t>(
    db: &SeqDb,
    run: &TaxdbRun,
    spec: &crate::report::tabular::TabularSpec,
    taxonomies: impl IntoIterator<Item = &'t crate::report::tabular::TabularTaxonomy>,
    program: &str,
) -> Result<Option<crate::report::tabular::TabularNames>> {
    if !spec.needs().taxonomy_names || !run.found(db) {
        return Ok(None);
    }
    let Some(taxdb) = run.taxdb(db) else {
        return Ok(None);
    };
    // The organism report (outfmt 18) looks each taxid up itself where NCBI's report does
    // (`report::tax_report::TaxLookups`), the texts of an open by earlier rows first.
    if spec.kind == crate::report::tabular::TabularKind::TaxReport {
        return Ok(Some(crate::report::tabular::TabularNames::for_report(
            crate::report::tax_report::TaxNamesDb::new(
                taxdb,
                Some(std::sync::Arc::clone(run.rows_open())),
                taxdb_error,
            )
            .where_loads_throw(run.load_throws(db)),
            run.prefix(program).as_deref(),
        )));
    }
    let names = crate::report::tabular::TabularNames::look_up(
        spec,
        &taxdb,
        taxonomies,
        run.prefix(program).as_deref(),
    )
    .map_err(|error| taxdb_error(error, program))?;
    // No NCBI counterpart: NCBI writes these texts where its first lookup opens the taxonomy
    // database; LOSAT's report calls are per query batch. The texts of opening of an open by the
    // rows of an earlier batch ([`TaxdbRun::open_for_rows`]), which the first row that looks a
    // name up writes: a report without such a row leaves them for the next report of the run.
    if !names.looks_up() {
        return Ok(Some(names));
    }
    let opened = std::mem::take(&mut *run.rows_open().lock().expect("the texts of opening"));
    Ok(Some(names.opened_before(opened)))
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:578-695
/// The names that the rows of a tabular report without a database look up
/// (`report::tabular::TabularNames`) for its subjects `taxonomies`: NCBI's `CSeqDB::GetTaxInfo`
/// opens the taxonomy database through the search path of the run's settings `setting`
/// ([`TaxdbSetting::taxdb_search_path`]), as [`tabular_names`] looks them up through the
/// database's. Only the definition lines that a request's Bioseq carries (an `ASN1_BlastDefLine`
/// user object) give a subject a taxonomy there; a Bioseq's own is the default one, whose rows
/// look nothing up. `None` without a name field, where no subject has a taxonomy, or without
/// `taxdb.bti` on that path. Refused as in [`tabular_names`].
pub(crate) fn request_tabular_names(
    setting: &TaxdbSetting,
    run: &TaxdbRun,
    spec: &crate::report::tabular::TabularSpec,
    taxonomies: &[crate::report::tabular::TabularTaxonomy],
    program: &str,
) -> Result<Option<crate::report::tabular::TabularNames>> {
    if !spec.needs().taxonomy_names
        || spec.kind == crate::report::tabular::TabularKind::TaxReport
        || taxonomies
            .iter()
            .all(|taxonomy| *taxonomy == Default::default())
    {
        return Ok(None);
    }
    let Some(search_path) = setting.taxdb_search_path() else {
        return Ok(None);
    };
    let names = crate::report::tabular::TabularNames::look_up(
        spec,
        &run.request_taxdb(search_path),
        taxonomies,
        run.prefix(program).as_deref(),
    )
    .map_err(|error| taxdb_error(error, program))?;
    Ok(names.looks_up().then_some(names))
}

/// NCBI's messages about the taxonomy database when a query batch prefetches the subjects it
/// reports, for the formats that prefetch ([`prefetches_subjects`]): the texts of opening it and of the lookup that a volume makes the first time it
/// fetches a subject with a taxid (`CSeqDBVol::x_GetTaxonomy`, once per volume and positive
/// taxid in the run, `TaxdbRun`), on standard error. `subjects` are the batch's reported
/// sequences (ordinal id, and the definition lines of one with parsed Seq-ids, whose volume
/// lookups are `ParsedSubject::volume_taxids`; the others have one definition line, whose
/// taxid is read here), in any order: the only text of a lookup is the same offset error, and
/// a volume looks the taxid of that error up once in the run unless it holds another taxid of
/// that taxid's slot of NCBI's cache, which is refused (`TaxdbRun::cache_collision`, at the
/// run's first call, before its subjects are looked at, so also in a first batch that reports
/// nothing), so the order of the subjects does not change the bytes. The callers decide where
/// they ask: BLASTX, which writes each batch's reports before it searches the next, calls it
/// from its first batch on, unless no batch can fetch a subject (`prefetch_always_off` with
/// rows that read none); BLASTN, TBLASTN and TBLASTX call it only where NCBI fetches a subject,
/// so a run that fetches none is not refused: TBLASTN makes every batch's lookups before any
/// report, and BLASTN's and TBLASTX's report streams write a later batch's refusal after the
/// reports of the batches before, as their other refusals of a batch's reported subjects
/// (BLASTN's `x_rpt_stream`, TBLASTX's `report_stream`); a lookup that reads a record of an empty
/// `taxdb.btd`, where NCBI crashes, fails its batch after the reports of the batches before in
/// every program ([`batch_loads_error`]). The caller writes the
/// text after the reader's messages of the batch and before the warnings of its first query,
/// where NCBI's prefetch comes. Empty, and nothing read, without `taxdb.bti` on the search
/// path. A taxonomy database that LOSAT cannot read as NCBI does is refused as in
/// [`read_reported_taxonomy`].
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:716-772
/// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:284-288
///
/// Where a subject's Seq-align id has a lookup that reads a header with a UTF8String where a
/// VisibleString is expected (`ParsedSubject::scope_utf8`), NCBI's warning (803.10) comes at that
/// subject's load, in the order of `subjects` (a query's report, whose batch's prefetch is off,
/// writes the texts of its reads before the report: `load_read_texts`).
pub(crate) fn prefetch_messages<'s>(
    db: &SeqDb,
    run: &TaxdbRun,
    subjects: impl IntoIterator<Item = (u32, Option<&'s crate::report::db_subject::ParsedSubject>)>,
    program: &str,
) -> Result<Vec<u8>> {
    let reads = subject_read_texts(
        db,
        run,
        subjects
            .into_iter()
            .map(|(ordinal, parsed)| (0, ordinal, parsed)),
        (RowLookups::None, &nothing_found),
        program,
    )?;
    Ok(reads.into_iter().flat_map(|read| read.text).collect())
}

/// The `found` of [`subject_read_texts`] where no read of a found subject writes a text (BLASTX's,
/// RPSTBLASTN's and TBLASTN's, whose reports write a found query only where its read writes none,
/// `query_bioseq::check`, `SeenRun::loads_found`: a found subject is read as the others, line RG
/// item X7-3), or the caller drops them itself ([`prefetch_messages`]' callers).
pub(crate) fn nothing_found(_: u32) -> bool {
    false
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:756-788
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1110-1113
// blast_formatter's prefetch (`BlastFormatter_PreFetchSequenceData`) loads the subject ids of every
// Seq-align of the archive with one `LoadSequencesToScope`, the call of the searches' prefetch.
/// NCBI's texts of the taxonomy database at blast_formatter's prefetch of the archive's database
/// subjects `subjects` (each `(ordinal, parsed Seq-ids)` once, in the order of their first
/// Seq-align): the loads of one batch's prefetch ([`batch_prefetch`]'s, without a failed lookup:
/// the caller writes its reports where the prefetch reads every Seq-align), in the order of NCBI's
/// map of their Seq-id handles ([`batch_map`], [`prefetch_slot_plan`], [`prefetch_loads`]), which
/// decides the misses in the slot of the offset error's taxid ([`LoadsOrder::Prefetch`]). Where
/// the prefetch is off, the reports load the subjects one by one, in the order of their reads
/// ([`prefetch_messages`]).
pub(crate) fn formatter_prefetch_texts<'s>(
    db: &SeqDb,
    run: &TaxdbRun,
    subjects: impl IntoIterator<Item = (u32, Option<&'s crate::report::db_subject::ParsedSubject>)>,
    program: &str,
) -> Result<Vec<u8>> {
    let loaded: Vec<(u32, Option<&crate::report::db_subject::ParsedSubject>)> =
        subjects.into_iter().collect();
    let handles: Vec<PrefetchSubject<'_>> = loaded
        .iter()
        .map(|&(ordinal, parsed)| PrefetchSubject::unflipped(ordinal, parsed))
        .collect();
    let map = batch_map(db, &handles);
    let planned = prefetch_slot_plan(db, run, &loaded, None, true, map, program)?;
    let order = LoadsOrder::Prefetch(planned.as_ref());
    let reads = prefetch_loads(db, run, &loaded, false, order, map, program)?;
    Ok(reads.into_iter().flat_map(|read| read.text).collect())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1110-1113
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3299 (cited at
// `loads_before_failure`)
// `LoadSequencesToScope` loads the batch's Seq-align ids with one `GetBioseqHandles`, in the order
// of the map of their Seq-id handles; the texts of a set of loads do not depend on their order
// but where a load posts NCBI's warning of a UTF8String header (`scope_utf8_prefetch_loads`).
/// The loads of a batch's prefetch of `subjects` (each `(ordinal, parsed Seq-ids)`;
/// [`subject_read_texts`] with no key): [`batch_prefetch`]'s. Where the load of a subject's
/// Seq-align id posts NCBI's warning of a UTF8String header (`ParsedSubject::scope_utf8`,
/// `load_read_texts`), the loads come in NCBI's order ([`scope_utf8_prefetch_loads`]); else in
/// the order of `subjects` (the bytes of a set of loads do not depend on their order:
/// [`prefetch_messages`]). `at_posts`: the loads' texts are made again where the batch's posts are
/// written (`diag_log::Posts::loads`), where a load that asks the taxonomy database takes the texts
/// that a load NCBI does not make left (`ReadLoad::placed`). Each read's `subject` is the index of
/// its load in `subjects` (the caller's checks of a load whose place LOSAT does not know). `map`:
/// why LOSAT does not know NCBI's map of the batch ([`batch_map`]).
fn prefetch_loads(
    db: &SeqDb,
    run: &TaxdbRun,
    subjects: &[(u32, Option<&crate::report::db_subject::ParsedSubject>)],
    at_posts: bool,
    order: LoadsOrder<'_>,
    map: Option<&'static str>,
    program: &str,
) -> Result<crate::report::query_warnings::QueryReads> {
    if db.scope_utf8_loads() && scope_utf8_among(subjects) {
        return scope_utf8_prefetch_loads(db, run, subjects, at_posts, order, map, program);
    }
    load_read_texts(
        db,
        run,
        subjects
            .iter()
            .enumerate()
            .map(|(index, &(ordinal, parsed))| (index as u32, ordinal, SubjectLoad::Read(parsed))),
        RowLookups::None,
        order,
        program,
    )
}

/// Whether one of `subjects` has a Seq-align id whose lookup reads a header with a UTF8String
/// where a VisibleString is expected (`ParsedSubject::scope_utf8`).
fn scope_utf8_among(subjects: &[(u32, Option<&crate::report::db_subject::ParsedSubject>)]) -> bool {
    subjects
        .iter()
        .any(|(_, parsed)| parsed.is_some_and(|subject| subject.scope_utf8_read().is_some()))
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3346-3366 (cited at `load_before_stop`)
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-406 (cited
// at `report::db_subject::ParsedSubject::scope_utf8` and above `StopUnsure`)
// The prefetch loads the batch's Seq-align ids in the order of a map of Seq-id handles (by packed
// number, then by the address of each handle's info, `load_before_stop`); each load looks its id
// up (`x_GetOid`: the version check and the header of the first OID, where the warning comes)
// before it loads the blob, whose taxonomy writes the load's texts (`TaxdbRun::load`).
/// [`prefetch_loads`] where a load posts NCBI's warning of a UTF8String header: the loads in
/// NCBI's order of their Seq-id handles ([`prefetch_load_key`]; a batch of more than
/// [`PREFETCH_ONE_MAP_IDS`] ids, or two subjects of one Seq-align id, in an order that LOSAT does
/// not know), so that the warning comes after the texts of the loads before it. The batch is
/// refused where a load whose order to the warning's comes from the addresses of NCBI's Seq-id
/// infos (a handle of the same packed number, both unpacked included; the probe of line DBID
/// loadord: `gnl|BL_ORD_ID|3` before `ref|NP_000003.1|` with one command line and after it with
/// another) or is not known could change the bytes: another load whose lookup posts a warning that
/// names another member (one of the same member writes the same bytes, fix 5), or one that asks
/// the taxonomy database (in a run whose lookups can write a text, `ReadLoad`) for what no load
/// before the warning surely asked ([`asks_first`]), where the batch's loads write a text of it or
/// may take one that a report before left (`at_posts`).
#[cold]
#[inline(never)]
fn scope_utf8_prefetch_loads(
    db: &SeqDb,
    run: &TaxdbRun,
    subjects: &[(u32, Option<&crate::report::db_subject::ParsedSubject>)],
    at_posts: bool,
    loads_order: LoadsOrder<'_>,
    map: Option<&'static str>,
    program: &str,
) -> Result<crate::report::query_warnings::QueryReads> {
    let places = prefetch_places(db, subjects, map);
    let mut order: Vec<usize> = (0..subjects.len()).collect();
    order.sort_by_key(|&index| places[index].order);
    let reads = load_read_texts(
        db,
        run,
        order.iter().map(|&index| {
            (
                index as u32,
                subjects[index].0,
                SubjectLoad::Read(subjects[index].1),
            )
        }),
        RowLookups::None,
        loads_order,
        program,
    )?;
    let lead = |read: &crate::report::query_warnings::SubjectRead| {
        read.load.as_ref().map_or(0, |load| load.lead)
    };
    let Some(posting) = reads.iter().position(|read| lead(read) > 0) else {
        return Ok(reads);
    };
    let at = places[reads[posting].subject as usize];
    // `at_posts`: the texts that the loads NCBI did not make before left (a BLAST XML report that
    // the stream cut, `ReadLoad::left_out`) go to the first load that asks for them where the
    // posts are written, which the model of the batch does not know yet.
    let taxonomy_texts = at_posts || reads.iter().any(|read| read.text.len() > lead(read));
    // The loads that NCBI surely makes before the one that posts the warning.
    let before: Vec<&crate::report::query_warnings::ReadLoad> = reads[..posting]
        .iter()
        .filter(|read| {
            let place = places[read.subject as usize];
            place.unknown.is_none() && place.order < at.order
        })
        .filter_map(|read| read.load.as_ref())
        .collect();
    for (index, read) in reads.iter().enumerate() {
        let place = places[read.subject as usize];
        let Some(why) = place.order_unknown(at).filter(|_| index != posting) else {
            continue;
        };
        // Another load whose lookup reads such a header changes what the prefetch writes only
        // where its warning names another member (the run writes the first load's).
        let scoped = subjects[read.subject as usize]
            .1
            .is_some_and(|subject| subject.scope_utf8_read().is_some())
            && scope_utf8_path(db, subjects[read.subject as usize].1)
                != scope_utf8_path(db, subjects[reads[posting].subject as usize].1);
        let asks = read
            .load
            .as_ref()
            .is_some_and(|load| asks_first(db, run, load, &before));
        if scoped || (asks && taxonomy_texts) {
            let (ordinal, parsed) = subjects[reads[posting].subject as usize];
            let other = parsed
                .and_then(|subject| subject.scope_utf8_read())
                .expect("the load that posts the warning reads such a header");
            return Err(parsed_refusal(
                db.oid(ordinal),
                &format!(
                    "has a Seq-align id by which NCBI BLAST+'s lookup gives {} first, whose header holds a UTF8String where a VisibleString is expected: NCBI BLAST+ 2.17.0's prefetch writes its warning (803.10) at the load of that id, and the load of database sequence {} ({}) may come before it or after it ({why}), which changes what the prefetch writes before the warning",
                    db.record_name(other),
                    db.oid(subjects[read.subject as usize].0),
                    if scoped {
                        "whose lookup reads such a header with another member"
                    } else {
                        "which asks the taxonomy database"
                    },
                ),
                program,
            ));
        }
    }
    Ok(reads)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:217-221
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1142-1183
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:209
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-387
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:440-462
// The process opens the taxonomy database once (a static), and a volume keeps what it looked up of
// a taxid (`m_TaxCache`, also where the lookup failed). So a load writes only the texts of what no
// load before it asked. A sequence that a load registered for another subject's id is such a case:
// `x_GetOid` gives it for its own id too, and that load makes a second blob (a blob's name is the
// OID with the id's handle), whose taxids the volume holds.
/// Whether `load`, a load of a prefetch that the loads `before` surely come before, may write a
/// text of the taxonomy database ([`scope_utf8_prefetch_loads`]): it asks something that none of
/// them asked. On a database where a volume can ask for the offset error's taxid again
/// ([`TaxdbRun::cache_collision`]), a load before does not answer for that taxid.
fn asks_first(
    db: &SeqDb,
    run: &TaxdbRun,
    load: &crate::report::query_warnings::ReadLoad,
    before: &[&crate::report::query_warnings::ReadLoad],
) -> bool {
    let opens = load.looks_up && !before.iter().any(|other| other.looks_up);
    opens
        || (load.offset
            && (run.cache_collision(db).is_some()
                || !before
                    .iter()
                    .any(|other| other.offset && other.volume == load.volume)))
}

/// Why the order of two loads of NCBI's prefetch whose Seq-id handles have the same packed number
/// (or are both unpacked) is not known ([`scope_utf8_prefetch_loads`]).
const ADDRESS_ORDER: &str = "their Seq-id handles have the same packed number, or neither is packed, and NCBI's map orders such handles by the address of their info";

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3279-3300, 3345-3368
// NCBI reference (598d8ae6): c++/src/objmgr/seq_id_sort.cpp:47-121, 144-163
// NCBI reference (598d8ae6): c++/include/objmgr/impl/seq_id_sort.hpp:100
// The prefetch sorts the batch's Seq-id handles by `CSortableSeq_id` (a general id by its
// database, then its numeric tag: `gnl|BL_ORD_ID|n` by n, OID 0 first) without repeats; of more
// than 200 it takes pieces of 100 while more than 150 are left, then the rest, and each piece
// loads its subjects in the order of its map of Seq-id handles (by packed number: OID 0 last).
/// The place of each of `ordinals` (a batch's prefetch's loads, a sequence possibly more than
/// once) of a database without parsed Seq-ids, whose Seq-align ids are `gnl|BL_ORD_ID|n`, in
/// NCBI's order of the loads ([`load_places`] in the map of [`batch_map`]); of a batch of more
/// than [`PREFETCH_ONE_MAP_IDS`] ids, the place of its piece first, then its place in the piece's
/// map.
fn ordinal_prefetch_places(db: &SeqDb, ordinals: &[u32]) -> Vec<LoadPlace> {
    let subjects: Vec<PrefetchSubject<'_>> = ordinals
        .iter()
        .map(|&ordinal| PrefetchSubject::unflipped(ordinal, None))
        .collect();
    let map = batch_map(db, &subjects);
    let mut places = load_places(db, &subjects, map);
    if map != Some(MANY_IDS) {
        return places;
    }
    let mut oids: Vec<u32> = ordinals
        .iter()
        .map(|&ordinal| db.oid(ordinal).get())
        .collect();
    oids.sort_unstable();
    oids.dedup();
    // The first sorted index of each piece.
    let mut starts = Vec::new();
    let mut pos = 0;
    while pos < oids.len() {
        starts.push(pos);
        let left = oids.len() - pos;
        pos += if left > 150 { 100 } else { left };
    }
    for (place, &ordinal) in places.iter_mut().zip(ordinals) {
        let index = oids
            .binary_search(&db.oid(ordinal).get())
            .expect("every OID is sorted");
        let piece = starts.partition_point(|&start| start <= index) - 1;
        // The handle's place in its piece's map: `gnl|BL_ORD_ID|n` at n - 1, OID 0 last.
        let in_piece = place.order.min(u64::from(u32::MAX));
        place.order = ((piece as u64) << 32) | in_piece;
        place.many = None;
        place.unknown = None;
    }
    places
}

/// The place of each of `subjects` (a batch's prefetch's loads) in NCBI's map of Seq-id handles
/// ([`LoadPlace`] without the stops, as [`load_before_stop`] makes it), of a batch whose map LOSAT
/// does not know for the reason `map` ([`batch_map`]; `None`: it knows it).
fn prefetch_places(
    db: &SeqDb,
    subjects: &[(u32, Option<&crate::report::db_subject::ParsedSubject>)],
    map: Option<&'static str>,
) -> Vec<LoadPlace> {
    let prefetched: Vec<PrefetchSubject<'_>> = subjects
        .iter()
        .map(|&(ordinal, parsed)| PrefetchSubject::unflipped(ordinal, parsed))
        .collect();
    load_places(db, &prefetched, map)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:819-838
/// [`prefetch_messages`] of `subjects`, each `(key, ordinal, parsed Seq-ids)`, by subject: the
/// text that the first read of each subject writes, with the subject's `key` (the name a report
/// writer gives it), in the order of `subjects`; a subject whose read writes nothing has no
/// entry, unless the run's lookups can write a text (`TaxdbRun::load_texts`): then each read
/// that loads a blob has one, with what its load looks up (`ReadLoad`), and its text holds the
/// texts that loads NCBI did not make left to it (a BLAST XML report that the stream cut,
/// `report::query_warnings::ReadCursor::cut`, before this batch). A query's report whose batch's
/// prefetch is off writes each where it reads the subject
/// (`report::query_warnings::SubjectReads`). `rows`: which of the report's rows look their
/// subject's taxid up themselves ([`RowLookups`]), each after it loads its subject, so the first
/// such row opens the taxonomy database after its subject's read, where no read before did.
/// `found(key)`: whether the scope of the report's batch finds the subject `key` as a query
/// (`report::db_subject::HitLoads::found`; [`nothing_found`] where no read of a found subject
/// writes a text): its read writes no text, and its row, the found query's, looks no taxid up, so it
/// opens nothing ([`SubjectLoad::Found`]).
pub(crate) fn subject_read_texts<'s>(
    db: &SeqDb,
    run: &TaxdbRun,
    subjects: impl IntoIterator<
        Item = (
            u32,
            u32,
            Option<&'s crate::report::db_subject::ParsedSubject>,
        ),
    >,
    (rows, found): (RowLookups, &dyn Fn(u32) -> bool),
    program: &str,
) -> Result<crate::report::query_warnings::QueryReads> {
    load_read_texts(
        db,
        run,
        subjects.into_iter().map(|(key, ordinal, parsed)| {
            let load = if found(key) {
                SubjectLoad::Found
            } else {
                SubjectLoad::Read(parsed)
            };
            (key, ordinal, load)
        }),
        rows,
        LoadsOrder::Reads,
        program,
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:357-360
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:476-509
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1444
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:750-763
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:877-890
/// Filters a single query's one-by-one report subject keys (`ranks`, in hit-list order) to match
/// the `Hit` reads NCBI actually makes:
/// - When `joins_copies` is true (BLAST XML, XML2, JSON), drops the keys that join the `Hit`
///   before them as the same record as its first (`joins_as_copy`, matching
///   `blast_xml::hit_ranges`).
/// - Drops keys never reached by any report (`HitLoads::reached`).
/// - When `ends_on_throw` is true (`AfterThrow::EndsReport` / `EndsRun`), truncates immediately
///   after the first key whose lookup throws in the query's report (`ScopeLoads::stops_report` of
///   `loads`, the query's report's loads, `HitLoads::in_report`, where the call is of several
///   batches: BLASTP's; else the call's record, `HitLoads::merged`), so subjects after a throwing
///   `Hit` in that query do not perform phantom taxonomy/slot loads even if a later query reaches
///   them.
pub(crate) fn one_by_one_query_reads<P>(
    ranks: impl IntoIterator<Item = usize>,
    parsed: impl Fn(usize) -> Option<P>,
    loads: crate::report::db_subject::ScopeLoads<'_>,
    joins_copies: bool,
    ends_on_throw: bool,
) -> Vec<usize>
where
    P: std::ops::Deref<Target = crate::report::db_subject::ParsedSubject>,
{
    let mut out = Vec::new();
    // The first subject of the last `Hit`.
    let mut first: Option<usize> = None;
    for rank in ranks {
        if joins_copies {
            let joins = first.is_some_and(|first| {
                first == rank
                    || matches!(
                        (parsed(first), parsed(rank)),
                        (Some(earlier), Some(later))
                            if crate::report::db_subject::joins_as_copy(&earlier, &later)
                    )
            });
            if joins {
                continue;
            }
            first = Some(rank);
        }
        if !loads.loads().reached(rank) {
            continue;
        }
        out.push(rank);
        if ends_on_throw && loads.stops_report(rank) {
            break;
        }
    }
    out
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:819-838 (cited above)
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:380-386 (the `Hit`
// asks `CSeqDB::GetTaxInfo` for each taxid that is not 0)
/// Which rows of a report look their subject's taxid up in the taxonomy database themselves,
/// after the row's read of its subject: the first such row opens the database where no load
/// before it did ([`TaxdbRun::open_for_rows`]), so its texts of opening come there.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum RowLookups {
    /// None: the rows show no name of the taxonomy database.
    #[default]
    None,
    /// Every row, taxid 0 too: a tabular report with a plural name, the organism report.
    Every,
    /// A row whose subject has a taxid that is not 0: the `Hit` of the XML2 and JSON formats
    /// (outfmt 13 to 16; a negative taxid too, which no load asks for).
    Taxids,
}

impl RowLookups {
    /// The rows of the first format `first` that look a taxid up, of a tabular report whose
    /// field list has a plural name (`plural_names`, `TabularSpec::looks_up_every_taxid`, the
    /// organism report included): the plural names, or the XML2 and JSON `Hit`s.
    pub(crate) fn of_first_format(
        first: Option<crate::blastinput::app::ReportFormat>,
        plural_names: bool,
    ) -> Self {
        use crate::blastinput::app::ReportFormat;
        if plural_names {
            RowLookups::Every
        } else if matches!(
            first,
            Some(
                ReportFormat::Json | ReportFormat::Xml2 | ReportFormat::JsonS | ReportFormat::Xml2S
            )
        ) {
            RowLookups::Taxids
        } else {
            RowLookups::None
        }
    }

    /// Whether the row of the subject `ordinal` (`parsed`: its definition lines, where it has
    /// parsed Seq-ids) looks a taxid up.
    pub(crate) fn asks(
        self,
        db: &SeqDb,
        ordinal: u32,
        parsed: Option<&crate::report::db_subject::ParsedSubject>,
        program: &str,
    ) -> Result<bool> {
        Ok(match self {
            RowLookups::None => false,
            RowLookups::Every => true,
            RowLookups::Taxids => match parsed {
                Some(subject) => subject
                    .deflines()
                    .iter()
                    .any(|defline| defline.taxid.is_some_and(|taxid| taxid != 0)),
                // One definition line per reported sequence (`read_reported_taxonomy`).
                None => db
                    .defline_taxids(ordinal)
                    .map_err(|error| database_error(error, program))?
                    .first()
                    .is_some_and(|&taxid| taxid != 0),
            },
        })
    }

    /// The open of the taxonomy database by the rows of the subjects `subjects` (each its ordinal
    /// id and parsed Seq-ids), after their batch's prefetch and before the next batch's
    /// ([`TaxdbRun::open_for_rows`]), where one of the rows asks.
    pub(crate) fn open_after_prefetch<'s>(
        self,
        db: &SeqDb,
        run: &TaxdbRun,
        subjects: impl IntoIterator<Item = (u32, Option<&'s crate::report::db_subject::ParsedSubject>)>,
        program: &str,
    ) -> Result<()> {
        if self == RowLookups::None {
            return Ok(());
        }
        for (ordinal, parsed) in subjects {
            if self.asks(db, ordinal, parsed, program)? {
                return run.open_for_rows(db, program);
            }
        }
        Ok(())
    }
}

/// How NCBI orders the loads of one call of [`load_read_texts`], as far as it decides the texts of
/// the offset error on a database whose volume holds its taxid and another taxid of its slot
/// ([`TaxdbRun::cache_collision`]).
#[derive(Clone, Copy)]
enum LoadsOrder<'p> {
    /// A report's reads, in NCBI's order of the reads: each load follows the slot
    /// ([`VolumeLookups::offset_slot`]; a read of a sequence that NCBI keeps loads nothing). On
    /// such a database, LOSAT's refusal of a load of that slot where a query batch may read more
    /// sequences than NCBI keeps ([`slot_load_checks`]), and where a BLAST XML report that the
    /// stream cuts leaves such a load out (`report::query_warnings::ReadLoad::cut_refusal`).
    Reads,
    /// A batch's prefetch ([`batch_prefetch`], and the loads before a stop, [`prefetch_stop`]):
    /// the misses of each load in the slot of the offset error's taxid that NCBI's order of the
    /// loads gives (`planned`, by the reported subject's ordinal id, [`prefetch_slot_plan`]; `None`
    /// where no volume holds that taxid and another of its slot, whose loads give the same texts
    /// in any order and follow the slot one by one). A load of that slot that `planned` does not
    /// hold (one whose place before a stop LOSAT does not know) is refused.
    Prefetch(Option<&'p PrefetchSlots>),
}

/// What one load of [`load_read_texts`] reads.
#[derive(Clone, Copy)]
enum SubjectLoad<'s> {
    /// The read of a subject by its Seq-align id (the definition lines of one with parsed
    /// Seq-ids), or by its ordinal id (`None`).
    Read(Option<&'s crate::report::db_subject::ParsedSubject>),
    /// A report's read of a subject whose Seq-align id the scope of the report's batch finds as a
    /// query (`report::db_subject::HitLoads::found`): NCBI's scope gives the query's Bioseq before
    /// its BLAST database data loader is asked, so nothing is looked up or loaded and no text is
    /// written; the subject's row is the found query's, whose Bioseq has no taxid, so it looks
    /// nothing up and opens no taxonomy database (`x_SetTaxInfo`, tabular.cpp:605-606, and
    /// `x_SetTaxInfoAll`, 671-672, return at no taxid).
    Found,
    /// The load of a sequence that NCBI's BLAST database data loader gives for the Seq-align id
    /// of the stopping subject `stop` (`by`) without its lookup, as an earlier load registered
    /// that id (`RegisterIds`; [`StopUnsure::instead`]): the sequence's own blob, whose taxids
    /// the loader asks for by that id ([`blob_taxids`]).
    Instead {
        stop: u32,
        by: &'s crate::report::db_subject::ParsedSubject,
    },
}

/// [`subject_read_texts`] of the loads `loads`, each `(key, ordinal, what it reads)`: also the
/// loads of the sequences that a skipped stopping lookup is given instead ([`prefetch_stop`]).
/// The first load of a subject whose Seq-align id's lookup reads a header with a UTF8String where a
/// VisibleString is expected (`ParsedSubject::scope_utf8`) posts NCBI's warning (803.10) where the
/// run has not: the start of its text (`ReadLoad::lead`), before the texts of its blob's taxonomy,
/// also without `taxdb.bti` on the search path. The loads come in NCBI's order (the callers': a
/// report's reads, a prefetch's Seq-id handles, [`prefetch_loads`], [`prefetch_stop`]); `order` says
/// how that order decides the misses in the slot of the offset error's taxid ([`LoadsOrder`]).
fn load_read_texts<'s>(
    db: &SeqDb,
    run: &TaxdbRun,
    loads: impl IntoIterator<Item = (u32, u32, SubjectLoad<'s>)>,
    rows: RowLookups,
    order: LoadsOrder<'_>,
    program: &str,
) -> Result<crate::report::query_warnings::QueryReads> {
    use crate::report::query_warnings::{ReadLoad, SubjectRead};
    let prefix = run.prefix(program);
    let lower = prefix.as_deref();
    let taxonomy = run.found(db).then(|| run.taxdb(db)).flatten();
    // NCBI's warning of a UTF8String header that a load's lookup reads (`ParsedSubject::scope_utf8`):
    // only in a run whose reader met such a subject and that has not posted it.
    let scope_utf8 = db.scope_utf8_loads();
    // Which load posts it: a report's reads or a prefetch's (`SeqDb::take_archive_utf8_post`).
    let kind = match order {
        LoadsOrder::Reads => crate::seqdb::Utf8Load::Report,
        LoadsOrder::Prefetch(_) => crate::seqdb::Utf8Load::Prefetch,
    };
    let Some(taxdb) = taxonomy else {
        if !scope_utf8 {
            return Ok(Vec::new());
        }
        return Ok(scope_utf8_reads(db, run, loads, lower, kind));
    };
    let (planned, report_reads) = match order {
        LoadsOrder::Reads => (None, true),
        LoadsOrder::Prefetch(planned) => (planned, false),
    };
    let texts = run.load_texts(db);
    let offset_taxid = run.prefetch_texts(db).offset_error_taxid;
    // On a database whose volume holds the offset error's taxid and another of its slot, the
    // taxid whose slot a load's lookups take, if they take it ([`slot_load_checks`]).
    let collision = offset_taxid.filter(|_| run.cache_collision(db).is_some());
    let mut reads = Vec::new();
    // NCBI's blobs read (the sequence with the subject whose Seq-align id reads it, `blob_name`):
    // a load that a stopping id is given instead is another blob than the sequence's own read.
    let mut fetched: std::collections::HashSet<(u32, u32)> = Default::default();
    let mut thrown: std::collections::HashSet<u32> = Default::default();
    let mut row_opened = false;
    let mut scope_read = false;
    for (key, ordinal, load) in loads {
        // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1769-1785
        // The scope keeps the ids that its reads resolve until its reset
        // ([`TaxdbRun::note_scope_read`]).
        if !std::mem::replace(&mut scope_read, true) {
            run.note_scope_read();
        }
        // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297 (cited at
        // `ParsedSubject::hidden_by_query`)
        // A subject that the scope finds as a query loads nothing: no lookup, no blob, no text;
        // its row, the query's, looks nothing up.
        if let SubjectLoad::Found = load {
            continue;
        }
        // A subject whose lookup throws (`ParsedSubject::lookup_throws`, a report that reads one by
        // one reaches it: `HitLoads::reached`) has read the candidates' headers first, so its load
        // posts NCBI's warning of a UTF8String among them and nothing else: no blob is read, no
        // taxonomy text comes, and a row of it opens nothing (`rows` waits for the first
        // subject that loads).
        if let SubjectLoad::Read(Some(subject)) = load {
            if subject.lookup_throws().is_some() {
                if thrown.insert(ordinal) && scope_utf8 {
                    reads.extend(scope_utf8_read(db, run, key, subject, lower, kind));
                }
                continue;
            }
        }
        // A load that a stopping id is given instead is NCBI's blob of that id's handle, not the
        // one of the sequence's own read, at a place that LOSAT does not know: on such a database
        // it is refused where it takes the slot, also after the sequence's own load.
        if let (SubjectLoad::Instead { stop, by }, Some(last)) = (load, collision) {
            instead_slot_check(db, ordinal, stop, by, last, program)?;
        }
        let by = match load {
            SubjectLoad::Read(_) | SubjectLoad::Found => ordinal,
            SubjectLoad::Instead { stop, .. } => stop,
        };
        if !fetched.insert((ordinal, by)) {
            continue;
        }
        let (parsed, lookups_of) = match load {
            SubjectLoad::Read(parsed) => (parsed, None),
            SubjectLoad::Found => (None, None),
            SubjectLoad::Instead { stop, by } => (None, Some((stop, by))),
        };
        // The lookup of the Seq-align id comes before the blob's load (`x_GetOid`).
        let lead = if scope_utf8 {
            scope_utf8_lead(db, parsed, lower, kind)
        } else {
            Vec::new()
        };
        let scoped = parsed.is_some_and(|subject| subject.scope_utf8_read().is_some());
        // A subject with parsed Seq-ids is read by its Seq-align id (`prefetch_reads`: the blob of
        // the sequence the scope gets, whose taxids its volume looks up). In
        // the formats that read the Bioseq, `ParsedSubject::fetched` refuses every subject that
        // is not itself, with the same reason (BLASTN and TBLASTX ask it after the batch loop, so
        // such a subject can be refused here first); psiblast's beyond its cut are checked before
        // (`ListedTitles::check_prefetched_traceback`). One without them is read by its ordinal
        // id, its own blob.
        let blob = match parsed {
            Some(subject) => match prefetch_reads(db, ordinal, subject, true, false, program)? {
                Ok(Some(blob)) => Some(blob),
                Ok(None) => None,
                Err(reason) => return Err(parsed_refusal(db.oid(ordinal), &reason, program)),
            },
            None => Some(ordinal),
        };
        let (text, load) = match blob {
            Some(blob) => {
                let lookups = match lookups_of {
                    Some((stop, by)) => blob_taxids(db, stop, Some(by), blob, program)?,
                    None => blob_taxids(db, ordinal, parsed, blob, program)?,
                };
                let slot = collision.filter(|&last| {
                    lookups
                        .iter()
                        .any(|&taxid| tax_cache_slot(taxid) == tax_cache_slot(last))
                });
                let cut_refusal = match slot {
                    Some(last) => {
                        slot_load_checks(db, ordinal, blob, last, report_reads, planned, program)?
                    }
                    None => None,
                };
                let misses = planned.map(|planned| planned.misses(ordinal, lookups.len()));
                // The subject whose Seq-align id asks for the blob (`blob_name`).
                let (text, opening) = run.load_text(
                    db,
                    &taxdb,
                    (blob, by),
                    &lookups,
                    misses.as_deref(),
                    lower,
                    program,
                )?;
                let load = texts.as_ref().map(|texts| {
                    Ok::<_, anyhow::Error>(ReadLoad {
                        texts: std::sync::Arc::clone(texts),
                        volume: db
                            .volume_index(blob)
                            .map_err(|error| database_error(error, program))?
                            as u32,
                        looks_up: !lookups.is_empty(),
                        offset: offset_taxid.is_some_and(|taxid| lookups.contains(&taxid)),
                        lead: 0,
                        opening,
                        scope_utf8: scoped,
                        cut_refusal: cut_refusal.clone(),
                    })
                });
                (text, load.transpose()?)
            }
            None => (Vec::new(), None),
        };
        // A load that NCBI does not make leaves its warning to the next that reads such a header
        // (`ReadLoad::left_out`): every load of such a subject has the facts of its load.
        let load = match load {
            None if scoped => Some(ReadLoad::of_scope_utf8(run.ledger())),
            load => load,
        };
        match load {
            Some(mut load) => {
                let text = load.place_after(lead, text);
                reads.push(SubjectRead {
                    subject: key,
                    text,
                    load: Some(load),
                });
            }
            None if !text.is_empty() || !lead.is_empty() => reads.push(SubjectRead {
                subject: key,
                text: [lead, text].concat(),
                load: None,
            }),
            None => {}
        }
        // The first row that looks a taxid up opens the database after its read (a later call
        // of the run finds it open: `open_for_rows` makes the texts once).
        if !row_opened && rows.asks(db, ordinal, parsed, program)? {
            row_opened = true;
            run.open_for_rows(db, program)?;
        }
    }
    Ok(reads)
}

/// The checks of a load of [`load_read_texts`] of the sequence `blob` for the subject `ordinal`
/// whose lookups take the slot of the offset error's taxid `last`, on a database whose volume
/// holds that taxid and another of its slot ([`TaxdbRun::cache_collision`]):
/// - a report's read (`reads`) where NCBI may have dropped a sequence that the run read before
///   ([`reads_may_load_again`]): NCBI may load it again at a read that LOSAT does not model, which
///   looks the slot up again, so LOSAT's refusal;
/// - a load of a batch's prefetch whose misses NCBI's order does not give (`planned` without it:
///   a load before a stop whose place LOSAT does not know, [`prefetch_stop`]): LOSAT's refusal.
///
/// Else the refusal that the load's read carries where NCBI does not make it after all (a BLAST
/// XML report that the stream cuts, `report::query_warnings::ReadLoad::left_out`): the slot that
/// LOSAT followed through it is then not NCBI's.
fn slot_load_checks(
    db: &SeqDb,
    ordinal: u32,
    blob: u32,
    last: i32,
    reads: bool,
    planned: Option<&PrefetchSlots>,
    program: &str,
) -> Result<Option<std::sync::Arc<str>>> {
    let volume = db
        .volume_index(blob)
        .map_err(|error| database_error(error, program))?;
    let fetch = |what: &str| {
        slot_refusal(
            db,
            format!(
                "taxid {last}, the last entry of the taxonomy database, begins past the end of \
                 taxdb.btd, and {what} database sequence {} of the volume {}, which holds it and \
                 another taxid of its slot of NCBI BLAST+'s 256-slot taxonomy cache of a volume",
                db.oid(blob),
                volume_name(db, volume)
            ),
        )
    };
    let message = crate::seqdb::taxdb::MSG_OFFSET_ERROR;
    if reads && reads_may_load_again(db) {
        return Err(taxdb_error(
            fetch(&format!(
                "a report reads, of a database of more than {} sequences: NCBI BLAST+ may release \
                 a sequence that the run read and load it again at a later read, which looks the \
                 slot up again and can write \"{message}\" again, as the reads come; LOSAT does \
                 not reproduce that",
                2 * RELEASED_KEPT
            )),
            program,
        ));
    }
    if planned.is_some_and(|planned| !planned.misses.contains_key(&ordinal)) {
        return Err(taxdb_error(
            fetch(&format!(
                "the prefetch of a query batch that stops at a lookup that fails loads, at a \
                 place among its loads that LOSAT does not know (before the stop or not): that \
                 place decides how often NCBI writes \"{message}\"; LOSAT does not reproduce that"
            )),
            program,
        ));
    }
    let refusal = taxdb_error(
        fetch(&format!(
            "a report that NCBI's XML stream cut reads, which LOSAT's model of the loads had \
             made: NCBI does not make that load, so the later loads look the slot up from another \
             state and may write \"{message}\" more or less often; LOSAT does not reproduce that"
        )),
        program,
    );
    Ok(Some(std::sync::Arc::from(format!("{refusal:#}"))))
}

/// LOSAT's refusal of the load of the sequence `holder` that the stopping subject `stop` (its
/// parsed Seq-ids `by`) is given instead ([`SubjectLoad::Instead`]) where its lookups take the slot
/// of the offset error's taxid `last`, on a database whose volume holds that taxid and another of
/// its slot ([`TaxdbRun::cache_collision`]): NCBI makes that load or not, at a place among the
/// prefetch's loads that LOSAT does not know, and as the blob of the stopping id's handle, which
/// looks the slot up again after the sequence's own load (`blob_name`).
fn instead_slot_check(
    db: &SeqDb,
    holder: u32,
    stop: u32,
    by: &crate::report::db_subject::ParsedSubject,
    last: i32,
    program: &str,
) -> Result<()> {
    let lookups = blob_taxids(db, stop, Some(by), holder, program)?;
    if !lookups
        .iter()
        .any(|&taxid| tax_cache_slot(taxid) == tax_cache_slot(last))
    {
        return Ok(());
    }
    let volume = db
        .volume_index(holder)
        .map_err(|error| database_error(error, program))?;
    Err(taxdb_error(
        slot_refusal(
            db,
            format!(
                "taxid {last}, the last entry of the taxonomy database, begins past the end of \
                 taxdb.btd, and the prefetch of a query batch that stops at a lookup that fails \
                 may load, for the Seq-align id {} of database sequence {} whose lookup NCBI \
                 BLAST+ may not make, database sequence {} of the volume {}, which holds it and \
                 another taxid of its slot of NCBI BLAST+'s 256-slot taxonomy cache of a volume: \
                 whether and where NCBI makes that load \
                 decides how often it writes \"{}\"; LOSAT does not reproduce that",
                String::from_utf8_lossy(&by.alignment_fasta()),
                db.oid(stop),
                db.oid(holder),
                volume_name(db, volume),
                crate::seqdb::taxdb::MSG_OFFSET_ERROR
            ),
        ),
        program,
    ))
}

/// The reader's refusal of `taxdb.bti` of the run's search path with `message` (as
/// [`slot_uncertain_error`]'s).
fn slot_refusal(db: &SeqDb, message: String) -> SeqDbError {
    SeqDbError::Unsupported {
        path: taxdb_bti_path(db),
        message,
    }
}

/// The path of `taxdb.bti` on the search path of `db` (`taxdb.bti` where none resolves), which
/// LOSAT's refusals of the taxonomy cache name.
fn taxdb_bti_path(db: &SeqDb) -> std::path::PathBuf {
    db.search_path()
        .and_then(|search_path| search_path.resolve_file(b"taxdb.bti"))
        .map_or_else(
            || std::path::PathBuf::from("taxdb.bti"),
            crate::utils::os_bytes::path_from_bytes,
        )
}

/// The name of the volume `volume` of `db` (empty where it has none), as LOSAT's refusals of the
/// taxonomy cache name it.
fn volume_name(db: &SeqDb, volume: usize) -> String {
    db.volumes()
        .get(volume)
        .map_or_else(String::new, |vol| vol.base().display().to_string())
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:393-406 (cited
// at `report::db_subject::ParsedSubject::scope_utf8`)
/// The warning (803.10) that the load of `parsed`'s Seq-align id posts, where its lookup reads a
/// header with a UTF8String where a VisibleString is expected (`ParsedSubject::scope_utf8`) and
/// the run has not posted it (`SeqDb::claim_utf8_post` by a load of `kind`, once):
/// `Warning: (803.10) [<program>] ...` naming the member of that header
/// (`seqid::ber::utf8_string_warning`); else empty.
#[cold]
#[inline(never)]
fn scope_utf8_lead(
    db: &SeqDb,
    parsed: Option<&crate::report::db_subject::ParsedSubject>,
    lower: Option<&str>,
    kind: crate::seqdb::Utf8Load,
) -> Vec<u8> {
    let Some(path) = scope_utf8_path(db, parsed) else {
        return Vec::new();
    };
    if !db.claim_utf8_post(kind) {
        return Vec::new();
    }
    crate::seqid::ber::utf8_string_warning(lower, &path)
}

/// The member of the UTF8String that the lookup of `parsed`'s Seq-align id reads in the header of
/// a candidate of its version check or of the sequence it gives first (`ParsedSubject::scope_utf8`,
/// `SeqDb::record_utf8_string_path`): what NCBI's warning of that load names. `None` where it reads
/// none.
#[cold]
#[inline(never)]
fn scope_utf8_path(
    db: &SeqDb,
    parsed: Option<&crate::report::db_subject::ParsedSubject>,
) -> Option<String> {
    db.record_utf8_string_path(parsed.and_then(|subject| subject.scope_utf8_read())?)
}

/// [`load_read_texts`] without `taxdb.bti` on the search path, in a run whose reader met a subject
/// whose Seq-align id's lookup reads a UTF8String header (`SeqDb::scope_utf8_seen`): the loads
/// write no taxonomy text, and each load of such a subject has an entry, the first posting NCBI's
/// warning (`scope_utf8_lead`, loads of `kind`).
#[cold]
#[inline(never)]
fn scope_utf8_reads<'s>(
    db: &SeqDb,
    run: &TaxdbRun,
    loads: impl IntoIterator<Item = (u32, u32, SubjectLoad<'s>)>,
    lower: Option<&str>,
    kind: crate::seqdb::Utf8Load,
) -> crate::report::query_warnings::QueryReads {
    let mut fetched: std::collections::HashSet<u32> = Default::default();
    let mut reads = Vec::new();
    for (key, ordinal, load) in loads {
        // A subject found as a query is not looked up (`SubjectLoad::Found`).
        if matches!(load, SubjectLoad::Found) || !fetched.insert(ordinal) {
            continue;
        }
        let SubjectLoad::Read(Some(parsed)) = load else {
            continue;
        };
        reads.extend(scope_utf8_read(db, run, key, parsed, lower, kind));
    }
    reads
}

/// The read of `parsed` (key `key`) that only NCBI's lookup of its Seq-align id makes: where that
/// lookup reads a header with a UTF8String where a VisibleString is expected
/// (`ParsedSubject::scope_utf8_read`), the warning (`scope_utf8_lead`, a load of `kind`) in a
/// load of the run's ledger; none otherwise. The one producer of the read of a subject whose
/// lookup then throws
/// (`ParsedSubject::lookup_throws`: it read the candidates' headers first, and loads nothing of
/// the subject, `load_read_texts`) and of every load without `taxdb.bti` (`scope_utf8_reads`).
fn scope_utf8_read(
    db: &SeqDb,
    run: &TaxdbRun,
    key: u32,
    parsed: &crate::report::db_subject::ParsedSubject,
    lower: Option<&str>,
    kind: crate::seqdb::Utf8Load,
) -> Option<crate::report::query_warnings::SubjectRead> {
    use crate::report::query_warnings::{ReadLoad, SubjectRead};
    parsed.scope_utf8_read()?;
    let mut load = ReadLoad::of_scope_utf8(run.ledger());
    let text = load.place_after(scope_utf8_lead(db, Some(parsed), lower, kind), Vec::new());
    Some(SubjectRead {
        subject: key,
        text,
        load: Some(load),
    })
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:513
/// The texts of the taxonomy database where psiblast's PSSM of a query whose batch reads one by
/// one reads the sequence `blob` by the Seq-align id of the subject `by`, the lookups of its load
/// `lookups` (the positive taxids in `x_GetTaxonomy`'s order, [`blob_taxids`];
/// `ListedTitles::pssm_load_texts`),
/// which NCBI writes there, after the query's report: the run's loads ([`TaxdbRun::load`], as
/// [`prefetch_messages`] for the reports' reads) write the texts of opening with the run's first
/// lookup and ask the taxonomy database where a lookup of the offset error's taxid misses its slot
/// of the volume's 256-slot cache, which keeps the taxid across the run's queries and rounds, and,
/// where `taxdb.btd` is mapped as a null pointer, at every lookup of another taxid
/// ([`TaxdbRun::volume_load`]). The PSSM's reads come in the order of its Seq-aligns, so the first
/// load of a sequence in the run writes NCBI's texts, a taxid of the slot looked up between two
/// lookups of that taxid included. NCBI's scope does not keep what a query loaded for its later
/// rounds or queries (`ResetScopeHistory` after each query; review 4 of line DBID pssmread: a second
/// query or round loads a sequence again after 40 other included subjects and not after none): a
/// sequence loaded before (the query's report, an earlier query or round) is loaded again or not,
/// which LOSAT does not model, so such a read is refused where the two give other texts (the slot
/// then holds another taxid) and else writes nothing. The lookups are the run's from then on. Empty
/// without `taxdb.bti` on the search path, and where every such load throws
/// ([`TaxdbRun::load_throws`]). Where the lookup of the read's Seq-align id (of the subject
/// `parsed`) reads a header with a UTF8String where a VisibleString is expected and the run has not
/// posted NCBI's warning (an off batch whose report read nothing of the subject), the read posts it
/// before those texts (`load_read_texts`); a load that throws posts it too, since the lookup reads
/// the header before the taxonomy database throws.
pub(crate) fn pssm_load_texts(
    db: &SeqDb,
    run: &TaxdbRun,
    parsed: Option<&crate::report::db_subject::ParsedSubject>,
    (blob, by): (u32, u32),
    lookups: &[i32],
    program: &str,
) -> Result<Vec<u8>> {
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1769-1785
    // The scope keeps the id that the PSSM's read resolves until its reset
    // ([`TaxdbRun::note_scope_read`]).
    run.note_scope_read();
    let lead = if db.scope_utf8_loads() {
        scope_utf8_lead(
            db,
            parsed,
            run.prefix(program).as_deref(),
            crate::seqdb::Utf8Load::Pssm,
        )
    } else {
        Vec::new()
    };
    // A load that throws at its first lookup writes no text of the taxonomy database
    // ([`TaxdbRun::load_throws`]).
    if lookups.is_empty() || !run.found(db) || run.load_throws(db) {
        return Ok(lead);
    }
    let Some(taxdb) = run.taxdb(db) else {
        return Ok(lead);
    };
    let mut text = String::from_utf8(lead).expect("NCBI's warning is ASCII");
    run.volume_lookups_of(
        db,
        &taxdb,
        (blob, by),
        lookups,
        run.prefix(program).as_deref(),
        &mut text,
        program,
    )?;
    Ok(text.into_bytes())
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3289-3299
// NCBI reference (598d8ae6): c++/src/objmgr/data_loader.cpp:764-769
// NCBI reference (598d8ae6): c++/include/objects/seq/seq_id_handle.hpp:201-208
// `LoadSequencesToScope` (cited at `check_prefetched_parsed`) first loads the blob of every
// subject of the batch (`GetBioseqHandles`), in the order of a map of Seq-id handles: the ids
// that NCBI's Seq-id mapper packs (GIs, accessions of a prefix and digits, the text tag's
// `gnl|BL_ORD_ID|0`) by their packed value, then the others by the address of each id's
// `CSeq_id_Info` (review 1 of line DBID pfwarn, M1: `gb|FFF00093.1|` loads before the text tag,
// `lcl|zzz` never), which LOSAT models only where a lookup stops the run ([`load_before_stop`]).
// A lookup that throws on its id there ends the loads, and the subjects after it are read by the
// reports, so which subjects were loaded before it is not known here; the throw is caught with
// `Error pre-fetching sequence data` (`ERR_POST`, on standard error, after the texts of the
// loads before). A lookup that fails on a file is a `CSeqDBException`, which the prefetch
// rethrows (`FoundInstead::Failed`, refused where it is read). A minus-strand Seq-align of a subject
// without a Bioseq throws after every blob was loaded (`prefetch_gets_no_bioseq`): the texts of
// the whole batch, then the warning. Either way the prefetch reads no sequence data, which no
// text comes with (probe of line DBID pfwarn, `R/pfwarn/w0`).
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364,489-490
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:768-788
/// Which call writes the warning of a query batch's failed prefetch ([`batch_prefetch`]).
/// deltablast prefetches its round-1 results of a batch of several queries once, and with one
/// round its domain results, where LOSAT holds a call for each query: the batch's one prefetch
/// fails where a subject of any of them fails it ([`BatchPrefetch::warns_among`]: a lookup that
/// throws on the id, or a load that throws where a file of the taxonomy database does not open, of
/// a subject that no query of the batch's scope takes, [`prefetch_selection`]), and its one warning
/// is written once.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum PrefetchWarning {
    /// The batch's own subjects decide (every batch but such a deltablast one).
    #[default]
    Own,
    /// The call that writes the warning of the batch's one prefetch (its first with a reported
    /// subject): its own subjects, or the batch's other calls' where `true` (one of them fails the
    /// prefetch).
    Taker(bool),
    /// Another call of that batch: the taker writes the batch's warning.
    Other,
}

impl PrefetchWarning {
    /// Whether the call writes the warning, where its own subjects fail the prefetch (`own`).
    fn writes(self, own: bool) -> bool {
        match self {
            Self::Own => own,
            Self::Taker(others) => own || others,
            Self::Other => false,
        }
    }
}

/// The queries that NCBI's scope holds at a batch's prefetch ([`PrefetchQueries`]).
#[derive(Clone, Copy)]
enum PrefetchScope<'a> {
    /// An index of them, made where a subject asks ([`PrefetchQueries::new`]).
    Made(&'a dyn Fn() -> crate::seqid::relation::QueryIndex),
    /// What the run's scopes of `-parse_deflines` ids hold of them
    /// ([`PrefetchQueries::shown_by`]).
    Shown(crate::seqid::relation::FindsAtPrefetch<'a>),
}

/// What the stop of a query batch's prefetch ([`prefetch_stop`]) asks of the batch's queries, made
/// by each program where it prefetches a batch ([`batch_prefetch`]).
#[derive(Clone, Copy)]
pub(crate) struct PrefetchQueries<'a> {
    /// The query that the stop's [`ErrorAfterBatchReports`] names (the batch's first query of the
    /// searched queries of the call; BLASTX, which writes each batch's reports before it searches
    /// the next, names 0).
    pub(crate) error_query: usize,
    /// The batch's number in the run's record, as the walk of its loads names it
    /// (`BatchPrefetch::report_read`, `report::db_subject::ReportRead::batch`: the one producer
    /// of the number). `None`: a batch that the walk does not number, whose
    /// prefetch notes nothing ([`batch_prefetch`]).
    pub(crate) batch: Option<usize>,
    /// The query records that NCBI's scope holds at the batch's prefetch, asked only by a subject
    /// that a query may take the place of ([`PrefetchQueries::surely_finds`],
    /// [`PrefetchQueries::holds_query_of`]): the one owner of the ids of the queries of a scope is
    /// `seqid::relation::QueryIndex` (`query_batch::index_of_shown_records`). They are the input records that
    /// NCBI's reader has added for the batch (a record that `-query_loc` drops included, and the
    /// query of a PSSM), and in outfmt 5, whose scope the formatter does not reset
    /// (`CBlastFormat::ResetScopeHistory`, cited at [`stop_lookup_unsure`]), those of the batches
    /// before too; never those of the batches after.
    scope: PrefetchScope<'a>,
    /// The outfmt 5 reports of the queries before the batch, where outfmt 5 is the first format
    /// of a program that writes them after the stop ([`PrefetchQueries::after_xml_reports`]).
    xml_before: Option<&'a XmlReportsBefore<'a>>,
    /// Whether the reports of the run write the same where every load of a subject with a
    /// positive taxid throws ([`PrefetchQueries::where_reports_unchanged_by_load_throws`]).
    reports_unchanged_by_load_throws: bool,
    /// The query Bioseqs that the scopes of the run's queries find for reported subjects (none:
    /// the default; BLASTX's and TBLASTN's, whose reports note them in their own walk,
    /// `ReportedSubjects::seen_of` and `ShownSubjects::reported_finds`, line RG item X7-3).
    found: crate::report::query_bioseq::FoundFrom<'a>,
    /// `found` narrowed to this batch's searched queries (`FoundFrom::narrow`).
    batch_found: crate::report::query_bioseq::FoundFrom<'a>,
    /// Which call writes the warning of the batch's failed prefetch ([`PrefetchWarning`]).
    warning: PrefetchWarning,
}

impl<'a> PrefetchQueries<'a> {
    /// The batch whose stop names the query `error_query`, numbered `batch` in the run's record
    /// (`BatchPrefetch::report_read`'s `ReportRead::batch`), and whose scope of queries at its
    /// prefetch `scope` makes.
    pub(crate) fn new(
        error_query: usize,
        batch: Option<usize>,
        scope: &'a dyn Fn() -> crate::seqid::relation::QueryIndex,
    ) -> Self {
        Self {
            error_query,
            batch,
            scope: PrefetchScope::Made(scope),
            xml_before: None,
            reports_unchanged_by_load_throws: false,
            found: Default::default(),
            batch_found: Default::default(),
            warning: PrefetchWarning::Own,
        }
    }

    /// The queries of a batch of a program that notes every query that a scope finds for a reported
    /// subject (`found`; the batch's searched queries `batch` in its numbering,
    /// [`PrefetchQueries::finding`]), for the reports' answer of the batch's failure
    /// ([`BatchPrefetch::prefetch_fails_in`]), which needs no more than those finds: its scope
    /// holds no query, it has no number and names no query of a stop.
    pub(crate) fn of_finds(
        found: crate::report::query_bioseq::FoundFrom<'a>,
        batch: std::ops::Range<usize>,
    ) -> Self {
        Self::new(0, None, &crate::seqid::relation::QueryIndex::default).finding(found, batch)
    }

    /// The same batch, whose failed prefetch's warning `warning` decides ([`PrefetchWarning`]).
    pub(crate) fn with_warning(self, warning: PrefetchWarning) -> Self {
        Self { warning, ..self }
    }

    /// The same batch, whose scope the run's scopes of `-parse_deflines` ids hold already
    /// (`finds`, `query_batch::QueryScopes::at_prefetch`), so that no index is made of it; `None`:
    /// unchanged, the scope that [`PrefetchQueries::new`]'s maker gives.
    pub(crate) fn shown_by(
        self,
        finds: Option<crate::seqid::relation::FindsAtPrefetch<'a>>,
    ) -> Self {
        Self {
            scope: finds.map_or(self.scope, PrefetchScope::Shown),
            ..self
        }
    }

    /// Whether the batch's scope surely finds a query for a reported sequence with the keys `keys`
    /// (`seqid::relation::QueryIndex::surely_finds`). `made` keeps the index of a scope that is
    /// made where asked.
    pub(crate) fn surely_finds(
        &self,
        keys: &crate::seqid::relation::ReportedKeys,
        made: &std::cell::OnceCell<crate::seqid::relation::QueryIndex>,
    ) -> bool {
        match self.scope {
            PrefetchScope::Made(make) => made.get_or_init(make).surely_finds(keys),
            PrefetchScope::Shown(finds) => finds.surely_finds(keys),
        }
    }

    /// Whether the batch's scope finds a query for a reported sequence with the keys `keys`, by
    /// the id itself or weakly (`seqid::relation::QueryIndex::found`).
    fn holds_query_of(&self, keys: &crate::seqid::relation::ReportedKeys) -> bool {
        match self.scope {
            PrefetchScope::Made(make) => make().found(keys).is_some(),
            PrefetchScope::Shown(finds) => finds.finds(keys),
        }
    }

    /// The same batch of a run whose formats write the same where every load of a subject with a
    /// positive taxid throws (`unchanged`: `report::db_subject::unchanged_by_load_throws` of each
    /// format). Where a file of the taxonomy database does not open, such a load throws at the
    /// batch's prefetch, which catches it with the warning ([`batch_prefetch`]), and then at the
    /// loads of the reports, which such a run writes as LOSAT does; another run is refused there
    /// ([`TaxonomyRefusal`]).
    pub(crate) fn where_reports_unchanged_by_load_throws(self, unchanged: bool) -> Self {
        Self {
            reports_unchanged_by_load_throws: self.reports_unchanged_by_load_throws || unchanged,
            ..self
        }
    }

    /// The same batch after the outfmt 5 reports `xml_before` of the queries before it
    /// ([`XmlReportsBefore`]; `None` for other first formats, and for BLASTX, whose model of a
    /// batch follows the reports of the batches before), asked only where the batch stops
    /// ([`prefetch_stop`], line RG K4h's E2). The batch's other answers keep their lifetime
    /// (`'a`), so a caller asks them after the reports `xml_before` too (BLASTN's row opens,
    /// [`PrefetchQueries::finds`]).
    pub(crate) fn after_xml_reports<'b>(
        self,
        xml_before: Option<&'b XmlReportsBefore<'b>>,
    ) -> PrefetchQueries<'b>
    where
        'a: 'b,
    {
        PrefetchQueries {
            error_query: self.error_query,
            batch: self.batch,
            scope: self.scope,
            xml_before,
            reports_unchanged_by_load_throws: self.reports_unchanged_by_load_throws,
            found: self.found,
            batch_found: self.batch_found,
            warning: self.warning,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297 (cited at
    // `prefetched_subjects`)
    /// The same batch, whose searched queries are `batch` in the numbering of `found` (the query
    /// Bioseqs that the scopes of the run's queries find for reported subjects,
    /// `report::query_bioseq::FoundShown`): a subject that the batch's scope finds as a query is
    /// neither looked up nor loaded by its prefetch ([`PrefetchQueries::finds`]; step 0 of line
    /// RG item X7-2a-2).
    pub(crate) fn finding(
        self,
        found: crate::report::query_bioseq::FoundFrom<'a>,
        batch: std::ops::Range<usize>,
    ) -> Self {
        Self {
            found,
            batch_found: found.narrow(batch),
            ..self
        }
    }

    /// The query Bioseqs that the scopes of the run's queries find for reported subjects
    /// ([`PrefetchQueries::finding`]), in the numbering of the batch's queries there: the run's
    /// record of the batches before asks it ([`LoadedBefore::subjects`]'s callers).
    pub(crate) fn found(&self) -> crate::report::query_bioseq::FoundFrom<'a> {
        self.found
    }

    /// Whether the batch's scope finds the subject `ordinal` as a query
    /// (`FoundFrom::finds_in_batch` of the batch's searched queries; of a generated id, a query that the
    /// scope holds at the prefetch, not a later batch's of outfmt 5:
    /// `report::query_bioseq::note_generated_find`): its prefetch neither looks it up nor loads
    /// it. False on an ordinary run (no found subject: one test).
    #[inline(always)]
    pub(crate) fn finds(&self, ordinal: u32) -> bool {
        self.batch_found.finds_in_batch(ordinal)
    }

    /// Whether a query of the batch's scope takes the place of the subject `ordinal` (parsed
    /// Seq-ids `parsed`) at its prefetch: the scope finds it as a query ([`PrefetchQueries::finds`])
    /// or hides it (`ParsedSubject::hidden_by_query`, of the batch's scope, whose index, where one
    /// is made, `held` keeps). The answer of the subjects that the prefetch leaves out before its
    /// stop is decided ([`prefetched_subjects`]; psiblast's
    /// `ListedTitles::check_prefetched_traceback`), so that their lookups neither stop nor fail
    /// the batch. Not one predicate with [`prefetch_selection`]'s
    /// `taken_by_query`, which asks the same scope (`QueryIndex::surely_finds`) about the subjects
    /// left here (no find noted, as in the programs without [`PrefetchQueries::finding`], such as
    /// BLASTX and TBLASTN) and leaves one out only after the stop is decided, where its load would
    /// write a text and its lookup neither stops nor fails.
    #[inline(always)]
    pub(crate) fn hides(
        &self,
        ordinal: u32,
        parsed: Option<&crate::report::db_subject::ParsedSubject>,
        held: &std::cell::OnceCell<crate::seqid::relation::QueryIndex>,
    ) -> bool {
        self.finds(ordinal)
            || parsed
                .is_some_and(|parsed| parsed.hidden_by_query(|keys| self.surely_finds(keys, held)))
    }
}

/// One reported sequence of a query batch whose prefetch is on ([`batch_prefetch`]).
#[derive(Clone, Copy)]
pub(crate) struct PrefetchSubject<'s> {
    /// The ordinal id.
    pub(crate) ordinal: u32,
    /// The definition lines of a sequence with parsed Seq-ids.
    pub(crate) parsed: Option<&'s crate::report::db_subject::ParsedSubject>,
    /// Whether the batch has a Seq-align of it on the query's minus strand and the subject's plus
    /// strand, whose length NCBI's prefetch asks for.
    pub(crate) flipped: bool,
    /// What the batch's prefetch gives for its Seq-align id in the run's one walk
    /// (`report::db_subject::HitLoads::prefetched`, `RunLoads::prefetched`), which the caller
    /// sets where it is flipped or the lookup alone leaves its handle empty
    /// ([`PrefetchSubject::given`]; `None`: the lookup's sequence, or the subject's own blob, as
    /// for a subject without parsed Seq-ids).
    pub(crate) load: Option<crate::report::db_subject::HitLoad>,
}

impl<'s> PrefetchSubject<'s> {
    /// A sequence without a minus-strand Seq-align (a protein subject or query).
    pub(crate) fn unflipped(
        ordinal: u32,
        parsed: Option<&'s crate::report::db_subject::ParsedSubject>,
    ) -> Self {
        Self {
            ordinal,
            parsed,
            flipped: false,
            load: None,
        }
    }

    /// The subject with what the prefetch of its batch gives for it (`at`: the batch's number and
    /// the subject's key in `loads`, `HitLoads::prefetched`), asked only where the lookup of its
    /// Seq-align id alone leaves the handle empty (`ParsedSubject::scope_finds_none_of_other`): a
    /// load of another subject may have registered its own record for the id.
    pub(crate) fn given(
        self,
        loads: &crate::report::db_subject::HitLoads,
        at: (Option<usize>, usize),
    ) -> Self {
        match self.parsed {
            Some(subject) if subject.scope_finds_none_of_other() => Self {
                load: loads.prefetched(at),
                ..self
            },
            _ => self,
        }
    }

    /// The subject where the prefetch gives the sequence itself for the Seq-align id before the
    /// lookup, which gives another one (`HitLoad::Shown` of its own record): NCBI reads this
    /// sequence's blob and makes no lookup (`ParsedSubject::loaded_as_itself`).
    fn own_load(&self) -> Option<&'s crate::report::db_subject::ParsedSubject> {
        let Some(crate::report::db_subject::HitLoad::Shown(shown)) = self.load else {
            return None;
        };
        if shown.holder()?.ordinal() != self.ordinal {
            return None;
        }
        self.parsed
    }

    /// Whether its load stops the batch's prefetch (`ParsedSubject::prefetch_stops`; the batch's
    /// subjects that a query hides are left out before, [`batch_prefetch`]).
    fn stops(&self) -> bool {
        self.parsed
            .is_some_and(|parsed| parsed.prefetch_stops().is_some())
    }
}

/// The BLAST XML (outfmt 5) reports of the queries before a batch whose prefetch stops
/// ([`batch_prefetch`], [`PrefetchQueries::after_xml_reports`]), where outfmt 5 is the first
/// format of a program that models every batch before it writes a report (BLASTP, TBLASTN,
/// TBLASTX, and BLASTN where its report stream does not act: the run's ledger of the texts left
/// out, `report::query_warnings::LoadTexts`, holds none of these reports' yet; BLASTN's report
/// stream, `blastn::blast_engine::x_rpt_stream`, writes each batch's reports before the next
/// batch's prefetch, as BLASTX does, so the ledger holds them): by query, the model's reads of its report (`reads`: those
/// of the reports of a batch whose prefetch is off, which load their subjects), whether NCBI's XML
/// stream throws in its `Iteration` before the first `Hit` (`cut`,
/// `report::blast_xml::names::iteration_cut_before_hits`), and the posts written before its
/// report (`prefetched`: those of the prefetch of the batch it begins, whose loads' texts are
/// made where they are written, `diag_log::Posts::loads`). Asked only where the batch's prefetch
/// stops. Made by [`XmlCuts::reports_before`], so that its cuts are those of the run's record of
/// the batches' loads ([`LoadedBefore`]'s `cuts`).
pub(crate) struct XmlReportsBefore<'a> {
    pub reads: &'a [crate::report::query_warnings::QueryReads],
    cuts: XmlCuts<'a>,
    pub prefetched: &'a dyn Fn(usize) -> Option<&'a crate::report::diag_log::Posts>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:372-375 (cited at
// `report::query_warnings::ReadCursor::cut`)
/// The outfmt 5 reports of a call's queries that NCBI's XML stream cuts before their first `Hit`
/// (`report::blast_xml::names::iteration_cut_before_hits` of the query's record, at its
/// `Iteration_query-ID` or `Iteration_query-def`), where outfmt 5 is the first format; none for
/// any other first format. Such a report makes none of its loads: the one answer to whether a
/// report before a stopping batch loaded its subjects, for the run's record of the batches'
/// loads ([`LoadedBefore`]'s `cuts`) and for the texts that the loads not made leave
/// ([`XmlReportsBefore`], `report::query_warnings::LoadTexts::left_before`), so that one stop
/// never holds two answers (review 6 of line DBID loadord, H2).
#[derive(Clone, Copy)]
pub(crate) struct XmlCuts<'a> {
    cut: Option<&'a dyn Fn(usize) -> bool>,
}

impl<'a> XmlCuts<'a> {
    /// No report is cut: the first format is not outfmt 5, or the record is of batches whose
    /// reports no outfmt 5 writes (TBLASTX's report stream, which never writes it,
    /// `report_stream`).
    pub(crate) const NONE: XmlCuts<'static> = XmlCuts { cut: None };

    /// The cuts where outfmt 5 is the first format (`xml_first`): `cut(query)` by query of the
    /// call (the predicate of the query's record); else none.
    pub(crate) fn of(xml_first: bool, cut: &'a dyn Fn(usize) -> bool) -> Self {
        Self {
            cut: xml_first.then_some(cut),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:372-375 (cited at
    // `report::query_warnings::ReadCursor::cut`)
    /// Whether NCBI's XML stream cuts the outfmt 5 `Iteration` of `query` before its first `Hit`,
    /// looking up the shown record in `records` via `scopes` (`query_batch::xml_shown_of`).
    pub(crate) fn record_cut(
        records: &[crate::blastinput::fasta_reader::FastaRecord],
        scopes: Option<crate::blastinput::query_batch::QueryScopesFrom<'_>>,
        query: usize,
    ) -> bool {
        let shown = crate::blastinput::query_batch::xml_shown_of(scopes, query);
        records.get(shown).is_some_and(|record| {
            crate::report::blast_xml::names::iteration_cut_before_hits(
                record.local_id.as_bytes(),
                record.warning_id(),
                record.believed(),
                record.seq_loc_believed(),
                &record.title,
                false,
                None,
            )
        })
    }

    /// Whether NCBI's XML stream cuts the report of query `query` before its first `Hit`.
    pub(crate) fn cut(&self, query: usize) -> bool {
        self.cut.is_some_and(|cut| cut(query))
    }

    /// The outfmt 5 reports before a batch (`reads`, `prefetched`: [`XmlReportsBefore`]) with
    /// these cuts, where outfmt 5 is the first format (`None` for any other).
    pub(crate) fn reports_before(
        self,
        reads: &'a [crate::report::query_warnings::QueryReads],
        prefetched: &'a dyn Fn(usize) -> Option<&'a crate::report::diag_log::Posts>,
    ) -> Option<XmlReportsBefore<'a>> {
        self.cut.map(|_| XmlReportsBefore {
            reads,
            cuts: self,
            prefetched,
        })
    }
}

impl XmlReportsBefore<'_> {
    /// The texts that the loads NCBI did not make (a report that the stream cut before its hits,
    /// `report::query_warnings::ReadLoad::left_out`) left and that no load of the reports and
    /// prefetches of the queries before `query` took (`ReadLoad::placed`), where they are written
    /// in NCBI's order (`report::query_warnings::LoadTexts::left_before`, the writers' model);
    /// `None` where none is left.
    /// `Err`: LOSAT's refusal of a load that such a report left out and whose lookups took the
    /// slot of the offset error's taxid on a database whose volume holds that taxid and another of
    /// its slot (`report::query_warnings::ReadLoad::cut_refusal`).
    fn left_texts(
        &self,
        query: usize,
    ) -> Result<Option<std::sync::Arc<crate::report::query_warnings::LoadTexts>>> {
        let left = crate::report::query_warnings::LoadTexts::left_before(
            self.reads,
            &|before| self.cuts.cut(before),
            self.prefetched,
            query,
        )
        .map_err(|refusal| {
            anyhow::Error::new(TaxonomyRefusal {
                text: refusal.to_string(),
                load_throws: false,
                ncbi_crashes: false,
            })
        })?;
        Ok((!left.is_empty()).then_some(left))
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3346-3366 (cited at `batch_map`)
// `GetBioseqHandles` counts every Seq-align id of the batch in its map before it asks the scope
// or a data source for any; a query Bioseq in the batch's scope that takes a subject's place
// resolves that id before the BLAST database data loader is called, which then neither looks it
// up nor loads it.
/// The map of a batch's prefetch whose reported sequences are `subjects` ([`batch_map`] of every
/// one of them, those that a query hides included: the one map of the batch's loads and stops),
/// and the subjects that the prefetch's lookups and loads reach: those that no query of the
/// batch's scope (`queries`, made where a subject asks) takes the place of
/// ([`PrefetchQueries::hides`]: one that the scope finds as a query, or hides,
/// `ParsedSubject::hidden_by_query`).
fn prefetched_subjects<'s>(
    db: &SeqDb,
    subjects: impl IntoIterator<Item = PrefetchSubject<'s>>,
    queries: &PrefetchQueries<'_>,
) -> (Option<&'static str>, Vec<PrefetchSubject<'s>>) {
    let subjects: Vec<PrefetchSubject<'s>> = subjects.into_iter().collect();
    let map = batch_map(db, &subjects);
    let query_scope = std::cell::OnceCell::new();
    let reached = subjects
        .into_iter()
        .filter(|subject| !queries.hides(subject.ordinal, subject.parsed, &query_scope))
        .collect();
    (map, reached)
}

/// The subjects of a query batch's prefetch that its lookups and loads reach ([`prefetched_subjects`]
/// of `subjects`, its reported sequences in the scope of `queries`), and whether it stops
/// ([`stops_before_failure`]): every one (psiblast's whole traceback hit lists too), but a
/// stopping one where the batch does not stop and one whose load NCBI's scope leaves to a query of
/// the batch (below). The one selection of the subjects of a batch's prefetch, of its posts
/// ([`batch_prefetch`]) and of the share of a batch whose one prefetch LOSAT holds as several
/// calls ([`BatchPrefetch::warns_among`]), so that a subject that a query of the batch's scope
/// takes is left out of both (line DBID item dlzpdb, fix round 9: rows btd.dl.fa, btd.dl.fb,
/// btd.dl.mfa, btd.dl.mfb).
fn prefetch_selection<'s>(
    db: &SeqDb,
    run: &TaxdbRun,
    subjects: impl IntoIterator<Item = PrefetchSubject<'s>>,
    queries: &PrefetchQueries<'_>,
) -> PrefetchSelection<'s> {
    let (map, mut subjects) = prefetched_subjects(db, subjects, queries);
    let stops = stops_before_failure(db, &subjects, map);
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297 (cited at
    // `prefetched_subjects`)
    // The loads that it reads; not a stopping one after the failure, nor one of a subject for which
    // NCBI's scope surely finds a query of the batch's scope
    // (`seqid::relation::QueryIndex::surely_finds`: by an id that it takes for the subject's own;
    // LOSAT's weak keys are a superset of NCBI's weak match, so a weak find loads, as NCBI's
    // prefetch does where its match misses; where it matches, the load is X7-2a-2's step 0: review
    // 1 of line XT item X7-2a-1, B1) and whose load would write a text
    // (`ParsedSubject::load_writes_text`): that query is the one NCBI's scope finds, which loads
    // nothing of the sequence (for a generated id such a sequence is refused at its batch's
    // reports, after this prefetch's texts: line RG item X7-1r). The key of a name-only text Seq-id
    // holds neither its alternative nor its release (line RG item X7-1w).
    // A subject whose lookup stops the batch stays: `stops` is the answer of those of the list,
    // and a stopping one that a query may take is refused (`stop_lookup_unsure`; review 1 of line
    // RG item X7-1r, D1). One whose lookup throws on its id and that the scope surely finds is not
    // in the list (`PrefetchQueries::hides`). The scope is made only where
    // such a subject asks. Not one predicate with `PrefetchQueries::hides` (line RG item X7-2a-2):
    // that one leaves out, before `stops` is decided, every find noted for the batch and the
    // subjects of `ParsedSubject::hidden_by_query`, whose lookups then neither stop nor fail it;
    // this one acts on the subjects left (no find noted, as in the programs without
    // `PrefetchQueries::finding`, such as BLASTX and TBLASTN), after `stops`, and only on a load
    // that would write a text.
    let load_texts = std::cell::OnceCell::new();
    let query_scope = std::cell::OnceCell::new();
    let taken_by_query = |subject: &PrefetchSubject<'_>| {
        subject.parsed.is_some_and(|parsed| {
            !subject.stops()
                && parsed.load_writes_text(*load_texts.get_or_init(|| run.loads_write_texts(db)))
                && queries.surely_finds(parsed.reported_keys(), &query_scope)
        })
    };
    subjects.retain(|subject| (stops || !subject.stops()) && !taken_by_query(subject));
    PrefetchSelection {
        map,
        stops,
        subjects,
    }
}

/// What [`prefetch_selection`] gives: the map of the batch ([`batch_map`]), whether its prefetch
/// stops, and the subjects that its lookups and loads reach.
struct PrefetchSelection<'s> {
    map: Option<&'static str>,
    stops: bool,
    subjects: Vec<PrefetchSubject<'s>>,
}

/// Whether NCBI's prefetch of a query batch whose reported sequences are `subjects` (in any
/// order; psiblast's whole traceback hit lists) stops the run with its `BLAST Database error`
/// ([`batch_prefetch`]), in the scope of `queries`: [`stops_before_failure`] of the subjects that
/// it reaches, in the map of them all ([`prefetched_subjects`]). The one answer of the batch,
/// for [`batch_prefetch`] and for the programs that cut their reports there (BLASTP's and
/// psiblast's `ListedTitles::prefetch_stop`, TBLASTN's `prefetch_stop`, BLASTX's
/// `ReportedSubjects::for_batch`).
pub(crate) fn batch_stops<'s>(
    db: &SeqDb,
    subjects: impl IntoIterator<Item = PrefetchSubject<'s>>,
    queries: &PrefetchQueries<'_>,
) -> bool {
    let subjects: Vec<PrefetchSubject<'s>> = subjects.into_iter().collect();
    if !subjects.iter().any(PrefetchSubject::stops) {
        return false;
    }
    let (map, reached) = prefetched_subjects(db, subjects, queries);
    stops_before_failure(db, &reached, map)
}

/// LOSAT's refusal of a call's later format whose run alone stops at the prefetch of a batch of
/// the subjects `subjects` ([`batch_stops`]; ordinal id and definition lines, `oid` names one),
/// where the call's first format prefetches nothing and goes on (outfmt 6 after outfmt 8): it ends
/// the call's shared search before the batch is reported, after which the library gives each
/// format its run alone, with its own error or its reports (`ReportOutputs::search_formats_alone`).
pub(crate) fn later_stop_refusal<'s>(
    subjects: impl IntoIterator<Item = (u32, Option<&'s crate::report::db_subject::ParsedSubject>)>,
    oid: impl Fn(u32) -> crate::seqdb::Oid,
    program: &str,
) -> anyhow::Error {
    let (ordinal, words) = subjects
        .into_iter()
        .find_map(|(ordinal, parsed)| Some((ordinal, parsed?.prefetch_stop_words()?)))
        .unwrap_or_default();
    parsed_refusal(
        oid(ordinal),
        &format!("{words}, in a call whose first format reads no subject before its report"),
        program,
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-396 (cited
// at `prefetch_stop`)
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:767-788
// The loads go in the order of the map's handles, and the first lookup that throws ends them: one
// that throws on its id with an exception that the prefetch catches (its warning; the reports
// then read the subjects one by one), one that fails on a file or whose Bioseq's build throws
// with a `CSeqDBException` that it rethrows (the run stops). Whichever comes first decides.
/// Whether the prefetch of a batch whose reached subjects are `subjects` (`map`: [`batch_map`] of
/// the whole batch, [`prefetched_subjects`]) stops: one of them stops it
/// ([`PrefetchSubject::stops`]), unless a lookup that throws on its id
/// (`ParsedSubject::prefetch_fails`) surely comes before every stopping one (`Yes` in the order of
/// the stopping batch's loads, [`load_before_stop`]), which ends the loads there: the batch's
/// prefetch fails, and its reports read the stopping subjects one by one, as where it is off
/// (review of the merge of line DBID pfoff-9, M1). Where such a lookup may come before a stop or
/// not, the batch stops, and [`prefetch_stop`] refuses it.
fn stops_before_failure(
    db: &SeqDb,
    subjects: &[PrefetchSubject<'_>],
    map: Option<&'static str>,
) -> bool {
    let fails = |subject: &PrefetchSubject<'_>| {
        subject.parsed.is_some_and(|parsed| parsed.prefetch_fails())
    };
    if !subjects.iter().any(PrefetchSubject::stops) || !subjects.iter().any(fails) {
        return subjects.iter().any(PrefetchSubject::stops);
    }
    !load_before_stop(db, subjects, map)
        .at_first_stop()
        .iter()
        .zip(subjects)
        .any(|(before, subject)| *before == LoadBeforeStop::Yes && fails(subject))
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3346-3366 (cited at `batch_map`)
/// NCBI's prefetch of one query batch's reported subjects on standard error, for a first format
/// that prefetches ([`prefetches_subjects`]) and a batch whose prefetch is on: the posts of the
/// taxonomy database's texts of the loads (those of [`prefetch_messages`], none without
/// `taxdb.bti` on the search path), then `Warning: [<program>] Error pre-fetching sequence data`
/// where the prefetch fails. The loads' texts are made where the posts are written
/// (`diag_log::Posts::loads`): a BLAST XML report of a batch before that the stream cut left the
/// texts of loads NCBI did not make to them (`report::query_warnings::ReadCursor::cut`), which
/// a program that models every batch before it writes a report (BLASTN without its report stream
/// among them) cannot know here.
/// `subjects` are the batch's reported sequences ([`PrefetchSubject`]), in any order. The
/// prefetch fails at a subject whose lookup throws on its id (`ParsedSubject::prefetch_fails`),
/// which loads nothing, and at a flipped Seq-align of a subject without a Bioseq
/// ([`prefetch_gets_no_bioseq`]). A failed lookup ends the loads in NCBI's order of the batch's
/// Seq-id handles (of a map that counts every Seq-align id of the batch, [`batch_map`]): the loads
/// before it write their texts, those after it are not made ([`made_before_failure`]), and the
/// blobs of those made go to NCBI's data source's cache, not to the scope
/// ([`VolumeLookups::release_failed`]); a load whose place to it LOSAT does not know (a handle of
/// its key, a Seq-align id of two subjects, a map that LOSAT does not know) is made or not,
/// refused where it writes a text, where it reads a header with a UTF8String before a load that
/// NCBI surely makes does ([`unknown_utf8_load`]), and where it changes what a later lookup of the
/// slot of the offset error's taxid writes on a database whose volume holds that taxid and
/// another of its slot ([`prefetch_slot_plan`]). Such a batch asks no flipped Seq-align for its
/// length (NCBI's lookup throws before). The caller writes the text
/// where the batch's prefetch messages go, after the reader's messages of the batch and before the
/// warnings of its first query.
///
/// A subject whose load throws a `CSeqDBException` that the prefetch rethrows
/// (`ParsedSubject::prefetch_stops`: a lookup that fails on a file of the database with NCBI's own
/// exception, as in a list of version 5 databases with and without the accession table, or the
/// build of the Bioseq of the sequence that the lookup gives) stops the run there, unless a query
/// of the batch's scope takes its place (`ParsedSubject::hidden_by_query`, which leaves the
/// subject out of the prefetch's lookups and loads, not out of its map: [`prefetched_subjects`])
/// or a lookup that throws on its id surely comes before it (the prefetch fails there, and the
/// stopping subject is a load after the failure, not made: [`stops_before_failure`], the batch's
/// one answer, [`batch_stops`]): `Err` with an [`ErrorAfterBatchReports`] of the query that `queries` names
/// (`PrefetchQueries::error_query`) whose error is NCBI's `BLAST Database error: <message>`
/// (exit status 2), after the texts of the loads that NCBI's prefetch makes before it in the order
/// of the batch's Seq-id handles ([`load_before_stop`]). Each program writes then what NCBI wrote
/// before: the prologs, the reports of the batches before (without the epilog) and the batch's
/// reader messages. That batch is refused where a load whose order to the stop LOSAT does not know
/// writes a text, and where another subject's lookup throws on its id and may come before it (the
/// prefetch catches that one and ends its loads); where the batch has several stopping ids, its
/// loads end at the first lookup that NCBI makes ([`prefetch_stop`]). `before`: the subjects that
/// NCBI's BLAST database data loader loaded for the batches of the call before this one
/// ([`batch_loads`]), each with its batch's number ([`LoadedBefore::subjects`]), read only where
/// the batch stops, after the run's record of what its loader may hold
/// ([`TaxdbRun::loads_at_stop`], which leaves the record as it was); a caller that records each
/// batch itself (`TaxdbRun::note_loaded`) gives none. The outfmt 5 reports of the queries
/// before the batch, for that stop, are the queries' ([`PrefetchQueries::after_xml_reports`],
/// [`XmlReportsBefore`]).
///
/// The subjects are those whose Seq-align ids NCBI's map counts (`GetBioseqHandles`' ids: one
/// that a query hides or that the lookup finds nowhere too), and the prefetch reads every one
/// that no query takes the place of: also psiblast's, rpsblast's and deltablast's traceback hit
/// lists beyond `-max_target_seqs`, where the load of a Seq-align id that gives another
/// sequence's header with a UTF8String posts NCBI's warning as BLASTP's does.
pub(crate) fn batch_prefetch<'s, 'b>(
    db: &SeqDb,
    run: &TaxdbRun,
    before: impl IntoIterator<Item = (usize, PrefetchSubject<'b>)>,
    subjects: impl IntoIterator<Item = PrefetchSubject<'s>>,
    program: &str,
    queries: &PrefetchQueries<'_>,
) -> Result<crate::report::diag_log::Posts> {
    // The batch's number in the run's record is the walk's (`queries.batch`,
    // `report::db_subject::ReportRead::batch`); a batch that the walk does not number is not
    // noted (RG-D pf-batch D3).
    if let Some(batch) = queries.batch {
        run.note_prefetch(db, batch);
    }
    let PrefetchSelection {
        map,
        stops,
        subjects,
    } = prefetch_selection(db, run, subjects, queries);
    if stops {
        let loads = run.loads_at_stop(before);
        return Err(prefetch_stop(
            db, run, &loads, &subjects, map, program, queries,
        ));
    }
    let mut failed_lookup: Option<(u32, String)> = None;
    let mut failing = Vec::new();
    let mut fails = false;
    let mut uncertain: Option<(u32, String)> = None;
    let mut asked: std::collections::HashSet<u32> = Default::default();
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-396
    // `x_GetOid` gives the sequence that an earlier load registered for the id before it looks
    // the id up: such a subject's load reads its own blob, never the lookup's sequence.
    // One record for each sequence, however many entries (TBLASTX: one for each HSP) name it.
    let mut own: std::collections::HashMap<u32, crate::report::db_subject::ParsedSubject> =
        Default::default();
    for subject in subjects.iter() {
        if let Some(parsed) = subject.own_load() {
            own.entry(subject.ordinal)
                .or_insert_with(|| parsed.loaded_as_itself());
        }
    }
    let mut loaded = Vec::new();
    let mut flips = Vec::new();
    for prefetched @ PrefetchSubject {
        ordinal,
        parsed,
        flipped,
        load,
    } in subjects
    {
        if let Some(subject) = parsed {
            if subject.prefetch_fails() {
                failed_lookup.get_or_insert_with(|| {
                    (
                        ordinal,
                        String::from_utf8_lossy(&subject.alignment_fasta()).into_owned(),
                    )
                });
                failing.push(prefetched);
                continue;
            }
            if flipped {
                flips.push((ordinal, subject, load));
            }
        }
        loaded.push((ordinal, own.get(&ordinal).or(parsed)));
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1110-1141
    // `LoadSequencesToScope` asks the handle of a flipped Seq-align for its length only after
    // `GetBioseqHandles` returned, which a failed lookup ends with its exception: a batch with
    // one asks no length. What NCBI's places give at the prefetch for the id is the run's one
    // walk's (`PrefetchSubject::load`).
    if failed_lookup.is_none() {
        for (ordinal, subject, load) in flips {
            if fails {
                break;
            }
            if asked.insert(ordinal) {
                match prefetch_gets_no_bioseq(db, ordinal, subject, load, program)? {
                    Ok(no_bioseq) => fails = no_bioseq,
                    Err(reason) => {
                        uncertain.get_or_insert((ordinal, reason));
                    }
                }
            }
        }
    }
    // A handle that depends on the scope's earlier reads matters only where no other flipped
    // Seq-align fails the prefetch.
    if let Some((ordinal, reason)) = uncertain.filter(|_| !fails) {
        return Err(parsed_refusal(
            db.oid(ordinal),
            &format!("{reason}, and has a Seq-align on the query's minus strand and its plus strand, whose length NCBI BLAST+ 2.17.0's prefetch asks for"),
            program,
        ));
    }
    // The failed lookup ends the loads: NCBI's warning of a UTF8String header that a load's
    // lookup reads comes before it where that load does, else not in the prefetch.
    let utf8_loads = db.scope_utf8_loads() && scope_utf8_among(&loaded);
    let posted = !(failed_lookup.is_some() && utf8_loads)
        || scope_utf8_before_failure(db, &loaded, &failing, map, program)?;
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3299 (cited at
    // `loads_before_failure`)
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:768-788
    // The failed lookup ends the loads in the order of the batch's Seq-id handles: the loads
    // before it are made, those after it are not (their subjects are loaded where a report reads
    // them, one by one), and those whose place LOSAT does not know are made in the model after
    // the others and refused where they matter ([`made_before_failure`]).
    let unknown = match &failed_lookup {
        Some(stop) => {
            let whys;
            (loaded, whys) = made_before_failure(db, loaded, &failing, map);
            unknown_utf8_load(db, stop, &loaded, &whys, map, program)?;
            whys
        }
        None => Vec::new(),
    };
    let failure = failed_lookup.as_ref().map(|stop| FailedPrefetch {
        stop,
        unknown: &unknown,
    });
    let first_utf8 = loaded
        .iter()
        .find(|(_, parsed)| parsed.is_some_and(|subject| subject.scope_utf8_read().is_some()))
        .map(|&(ordinal, _)| ordinal);
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:768-788
    // A load that throws where a file of the taxonomy database does not open ends the prefetch's
    // loads, which catches it as a `CException` with the warning (line WQA D18b probe 12). The
    // loads write no text then: the taxonomy database never opens.
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1131-1153
    // NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:1085-1097
    // A prefetch pins its loaded TSEs via `SetLinkUsedTSE` only when it reaches `AddBioseq`
    // without throwing on a failed lookup or a flipped no-bioseq alignment; within `AddBioseq`,
    // `CanResolveRange` pins segments in `CSeq_id::CompareOrdered` order up to the first empty
    // `CBioseq_Handle` (computed per load in `prefetch_slot_plan`).
    let pins = !fails && failed_lookup.is_none();
    let planned = prefetch_slot_plan(db, run, &loaded, failure.as_ref(), pins, map, program);
    let mut reads = match planned.and_then(|planned| {
        let order = LoadsOrder::Prefetch(planned.as_ref());
        if posted {
            prefetch_loads(db, run, &loaded, true, order, map, program)
        } else {
            db.without_scope_utf8_loads(|| {
                prefetch_loads(db, run, &loaded, true, order, map, program)
            })
        }
    }) {
        Err(error)
            if queries.reports_unchanged_by_load_throws
                && TaxonomyRefusal::of_load_that_throws(&error) =>
        {
            // Which loads NCBI makes before the first that throws (a subject with a taxid, in
            // the order of the Seq-id handles) decides whether a lookup that reads a UTF8String
            // header posts NCBI's warning here (merge 6 of line RG item T5d).
            if let Some(ordinal) = first_utf8.filter(|_| utf8_loads) {
                return Err(parsed_refusal(
                    db.oid(ordinal),
                    "has a Seq-align id whose lookup reads a header with a UTF8String where a VisibleString is expected, in a prefetch whose loads throw where a file of the taxonomy database does not open: NCBI BLAST+ 2.17.0 writes its warning (803.10) there or not by the order of its loads, which LOSAT does not reproduce; make the file readable, or move it off the BLASTDB path",
                    program,
                ));
            }
            fails = true;
            Vec::new()
        }
        reads => reads.map_err(|error| batch_loads_error(queries.error_query, error))?,
    };
    if let Some(failure) = &failure {
        // NCBI's warning of a UTF8String header before the failure is not a text of the
        // taxonomy database (`scope_utf8_before_failure`).
        if let Some((read, why)) = reads
            .iter()
            .find_map(|read| Some((read, failure.unknown_text(read)?)))
        {
            return Err(failed_lookup_refusal(
                db,
                failure.stop,
                (loaded[read.subject as usize].0, why),
                "makes the taxonomy database write a text",
                program,
            ));
        }
    }
    // The reads' keys are the loads' indexes (`prefetch_loads`), which nothing reads after
    // these checks.
    for read in &mut reads {
        read.subject = 0;
    }
    let mut posts = crate::report::diag_log::Posts::new();
    posts.loads(reads);
    if queries.warning.writes(failed_lookup.is_some() || fails) {
        posts.lines(&prefetch_warning_of(run.prefix(program).as_deref()));
    }
    Ok(posts)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:277-318
/// The subjects `subjects` of a query batch's prefetch (BLASTN's and TBLASTX's, whose
/// Seq-aligns can flip, [`PrefetchSubject::flipped`]) with what the prefetch gives for each
/// Seq-align id in the run's one walk (`run`, `RunLoads::prefetched` after the run's record on
/// `taxdb`, [`TaxdbRun::loads_before`]), for [`batch_prefetch`]. The walk is of the batch's own
/// scope (`queries`' batch: its first query in the call, as the record names it,
/// `TaxdbRun::note_loaded`): NCBI's batch loop resets the scope after each batch, so the
/// prefetch never finds the batch before's places (only outfmt 5's run keeps one scope), and the
/// walk's order of the batch's loads is the one that the record of the batch takes (line DBID
/// ord-hold, `report::db_subject::WalkIds`).
pub(crate) fn walk_prefetch<'s>(
    taxdb: &TaxdbRun,
    run: &crate::report::db_subject::RunLoads,
    subjects: &[PrefetchSubject<'s>],
    queries: &PrefetchQueries<'_>,
) -> Vec<PrefetchSubject<'s>> {
    // Each sequence once (TBLASTX gives one for each HSP); not one that the batch's scope finds
    // as a query, which the prefetch does not load (`PrefetchQueries::finds`).
    let set: std::collections::BTreeMap<usize, &crate::report::db_subject::ParsedSubject> =
        subjects
            .iter()
            .filter(|subject| !queries.finds(subject.ordinal))
            .filter_map(|subject| Some((subject.ordinal as usize, subject.parsed?)))
            .collect();
    let answers = run.prefetched(
        taxdb.loads_before(
            crate::report::db_subject::FormatAnswers::FIRST,
            Some(queries.error_query),
        ),
        set,
    );
    subjects
        .iter()
        .map(|&subject| PrefetchSubject {
            load: answers.get(&(subject.ordinal as usize)).copied(),
            ..subject
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3299 (cited at
// `loads_before_failure`)
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:768-788
// The failed lookup ends the prefetch's loads in the order of the batch's Seq-id handles, and the
// prefetch writes its warning: a load whose place to it LOSAT does not know is made or not.
/// LOSAT's refusal of a batch's prefetch with a Seq-align id whose lookup fails (`stop`: the
/// subject's ordinal id and the id, [`batch_prefetch`]) where a load whose place to the failure
/// LOSAT does not know matters (`load`: the loaded subject's ordinal id and why its place is not
/// known, [`made_before_failure`]; `what`: what that load does that NCBI does only where it makes
/// the load before the failure).
fn failed_lookup_refusal(
    db: &SeqDb,
    stop: &(u32, String),
    (load, why): (u32, &str),
    what: &str,
    program: &str,
) -> anyhow::Error {
    let (ordinal, id) = stop;
    parsed_refusal(
        db.oid(*ordinal),
        &format!(
            "has the Seq-align id {id}, whose lookup in the database fails where NCBI BLAST+ 2.17.0's prefetch loads the batch's subjects, in an order that LOSAT does not reproduce: database sequence {}, which the prefetch may load before or not at all ({why}), {what}",
            db.oid(load)
        ),
        program,
    )
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_loader.cpp:764-769 (cited at
// `loads_before_failure`)
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:768-788
// The lookup that throws ends `CDataLoader::GetBlobs`, and the prefetch catches the exception
// with its warning; the loads before it have written their texts.
/// A batch's prefetch with a Seq-align id whose lookup fails ([`batch_prefetch`]): the id
/// (`stop`: the failing subject's ordinal id and the id) and, for each load that LOSAT's model
/// makes (in the order of [`made_before_failure`]'s loads), why NCBI may not make it before the
/// failure (`None`: it surely does).
struct FailedPrefetch<'a> {
    stop: &'a (u32, String),
    unknown: &'a [Option<&'static str>],
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_loader.cpp:764-769 (cited at
// `loads_before_failure`)
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:768-788
impl FailedPrefetch<'_> {
    // NCBI reference (598d8ae6): c++/src/objmgr/data_loader.cpp:764-769 (cited at
    // `loads_before_failure`)
    // A load that NCBI may not make before the failed lookup writes its texts only where it is
    // made: a text of the taxonomy database (opening, an offset error) then depends on its place.
    /// Why NCBI may not make the load of the prefetch's read `read` (keyed by its load's index,
    /// [`prefetch_loads`]) whose text holds more than NCBI's warning of a UTF8String header, a text
    /// of the taxonomy database (`None`: the load writes none, or NCBI surely makes it).
    fn unknown_text(
        &self,
        read: &crate::report::query_warnings::SubjectRead,
    ) -> Option<&'static str> {
        let lead = read.load.as_ref().map_or(0, |load| load.lead);
        self.unknown[read.subject as usize].filter(|_| read.text.len() > lead)
    }
}

/// The misses of a batch's prefetch in the slot of the offset error's taxid, by the ordinal id of
/// the reported subject ([`prefetch_slot_plan`]).
struct PrefetchSlots {
    misses: rustc_hash::FxHashMap<u32, Vec<bool>>,
}

impl PrefetchSlots {
    /// The misses of the load for the subject `ordinal`, whose lookups are `lookups` long: none
    /// for a load that looks no taxid of the slot up.
    fn misses(&self, ordinal: u32, lookups: usize) -> Vec<bool> {
        self.misses
            .get(&ordinal)
            .cloned()
            .unwrap_or_else(|| vec![false; lookups])
    }
}

/// The Seq-align id `gnl|BL_ORD_ID|<OID>` of a database sequence without parsed Seq-ids.
pub(crate) fn ordinal_seqid(db: &SeqDb, ordinal: u32) -> crate::seqid::ParsedSeqId {
    bl_ord_id(db.oid(ordinal).get())
}

/// The Seq-id `gnl|BL_ORD_ID|n`.
pub(crate) fn bl_ord_id(n: u32) -> crate::seqid::ParsedSeqId {
    crate::seqid::ParsedSeqId::General(crate::seqid::model::Dbtag {
        db: b"BL_ORD_ID".to_vec(),
        tag: crate::seqid::model::ObjectId::Id(n as i32),
    })
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:667-697
// NCBI reference (598d8ae6): c++/include/algo/blast/api/blast_aux.hpp:186-200
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1113-1153
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3346-3369
// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:1036-1097
// NCBI reference (598d8ae6): c++/src/objmgr/bioseq_handle.cpp:941-944
/// Computes the empty `CBioseq_Handle` Seq-align ids that stop `CSeqMap::CanResolveRange` from
/// calling `AddUsedTSE` on later segments of a prefetch's delta Bioseq. `s_ExtractSeqidsAndRanges`
/// orders the batch's ids by `CConstRefCSeqId_LessThan` (`CSeq_id::CompareOrdered`),
/// `CScope_Impl::GetBioseqHandles` restores that order (`RestoreOrder`) even beyond 200 ids, and
/// `CanResolveRange` walks the delta segments in that order until the first empty handle.
/// Returns `Ok(None)` when the batch cannot be assumed to pin anything (`!pins`, a `GetBioseq`
/// throw before `AddBioseq`, or `ParsedSubject::holders_unknown`), and `Ok(Some(empty_ids))`
/// otherwise (a load pins iff its id strictly precedes every id in `empty_ids` under
/// `compare_ordered`).
fn prefetch_pin_stops(
    db: &SeqDb,
    loaded: &[(u32, Option<&crate::report::db_subject::ParsedSubject>)],
    pins: bool,
    program: &str,
) -> Result<Option<Vec<crate::seqid::ParsedSeqId>>> {
    if !pins {
        return Ok(None);
    }
    let mut empty_ids = Vec::new();
    for &(ordinal, parsed) in loaded {
        if let Some(subject) = parsed {
            let bioseq = scope_bioseq(db, ordinal, subject, program)?;
            if bioseq.throws || subject.holders_unknown() {
                return Ok(None);
            }
            if !bioseq.bioseq {
                empty_ids.push(subject.alignment_id().clone());
            }
        }
    }
    Ok(Some(empty_ids))
}

/// The misses in the slot of the offset error's taxid of the loads of a batch's prefetch
/// ([`batch_prefetch`]), `loaded` its subjects in the batch's order (each ordinal once, as
/// [`load_read_texts`] reads them), on a database whose volume holds that taxid and another of
/// its slot ([`TaxdbRun::cache_collision`]); `None` on any other database, whose loads give the
/// same texts in any order. NCBI loads the batch's Seq-align ids in the order of its map of their
/// Seq-id handles (cited above [`LoadBeforeStop`]; [`load_places`]), ties by the addresses of
/// the handles' infos; so LOSAT follows the slot through the loads by their handles' keys and
/// takes the loads of one key as one step whose order only the boundaries between them decide
/// ([`VolumeLookups::prefetch_slots`]). LOSAT's refusal where that order changes the texts, or
/// leaves a slot that a later load's texts depend on (`SlotHolds::Either`). The reads of each
/// subject are [`load_read_texts`]'s, whose refusals come first. `stop`: a Seq-align id of the
/// batch whose lookup fails ([`batch_prefetch`]), where NCBI's loads end: `loaded` are then the
/// loads that LOSAT's model makes ([`made_before_failure`]); a load of the slot whose place to
/// the failure LOSAT does not know is made or not ([`SlotLoad::maybe`]), refused where that
/// changes the texts or leaves a slot that a later lookup depends on ([`failed_lookup_refusal`]),
/// and NCBI's data source holds what the loads leave as it releases them at the failure
/// ([`VolumeLookups::release_failed`]). `pins`: whether the batch's
/// prefetch reaches `AddBioseq` without throwing on a failed lookup or a flipped no-bioseq
/// alignment, so that loads strictly preceding every empty `CBioseq_Handle` in
/// `CSeq_id::CompareOrdered` order ([`prefetch_pin_stops`]) are marked pinned via `SetLinkUsedTSE`
/// (`SlotLoad::pins`). `map`: why LOSAT does not know NCBI's map of the batch ([`batch_map`]).
fn prefetch_slot_plan(
    db: &SeqDb,
    run: &TaxdbRun,
    loaded: &[(u32, Option<&crate::report::db_subject::ParsedSubject>)],
    stop: Option<&FailedPrefetch<'_>>,
    pins: bool,
    map: Option<&'static str>,
    program: &str,
) -> Result<Option<PrefetchSlots>> {
    if !run.found(db) || db.search_path().is_none() || run.cache_collision(db).is_none() {
        return Ok(None);
    }
    let Some(last) = run.prefetch_texts(db).offset_error_taxid else {
        return Ok(None);
    };
    let pin_stops = prefetch_pin_stops(db, loaded, pins, program)?;
    // NCBI's map of the batch's Seq-id handles ([`load_places`]): each load's key, and whether its
    // place among the loads of its key is not known (a batch of more than `PREFETCH_ONE_MAP_IDS`
    // distinct ids, or a Seq-align id of two subjects), so that LOSAT takes all of its volume's
    // loads as one key.
    let places = prefetch_places(db, loaded, map);
    let mut seen = std::collections::HashSet::new();
    let mut loads = Vec::new();
    let mut unordered = std::collections::HashSet::new();
    // Every load that the model makes, for what NCBI's data source holds after a failure, and
    // each load of the slot that NCBI may not make (its blob, its subject and why).
    let mut made = Vec::new();
    let mut whys = Vec::new();
    for (index, (&(ordinal, parsed), place)) in loaded.iter().zip(&places).enumerate() {
        if !seen.insert(ordinal) {
            continue;
        }
        let maybe = stop.and_then(|failure| failure.unknown[index]);
        let blob = match parsed {
            Some(subject) => match prefetch_reads(db, ordinal, subject, true, false, program)? {
                Ok(blob) => blob,
                Err(reason) => return Err(parsed_refusal(db.oid(ordinal), &reason, program)),
            },
            None => Some(ordinal),
        };
        made.push(FailedLoad {
            ordinal,
            order: place.many.is_none().then_some(place.order),
            surely: maybe.is_none() && blob.is_some() && !run.unrecorded_calls(),
        });
        let Some(blob) = blob else {
            continue;
        };
        let lookups = blob_taxids(db, ordinal, parsed, blob, program)?;
        if !lookups
            .iter()
            .any(|&taxid| tax_cache_slot(taxid) == tax_cache_slot(last))
        {
            continue;
        }
        if let Some(why) = maybe {
            whys.push((blob, ordinal, why));
        }
        let volume = db
            .volume_index(blob)
            .map_err(|error| database_error(error, program))?;
        if place.unknown.is_some() {
            unordered.insert(volume);
        }
        // A load pins iff `CanResolveRange` reaches it before any empty handle in
        // `CSeq_id::CompareOrdered` order (uncertain patent ties return `None` -> unpinned).
        let load_pins = pin_stops.as_ref().is_some_and(|empty| {
            if empty.is_empty() {
                return true;
            }
            let ordinal_id;
            let id = match parsed {
                Some(subject) => subject.alignment_id(),
                None => {
                    ordinal_id = ordinal_seqid(db, ordinal);
                    &ordinal_id
                }
            };
            empty.iter().all(|other| {
                crate::seqid::defline_set::compare_ordered(id, other)
                    == Some(std::cmp::Ordering::Less)
            })
        });
        loads.push(SlotLoad {
            ordinal,
            blob,
            volume,
            lookups,
            order: place.order,
            name: blob_name(db, blob, ordinal, program)?,
            pins: load_pins,
            maybe: maybe.is_some(),
        });
    }
    // A prefetch that does not fail holds what it loads to the end of the batch (cited above
    // `RELEASED_KEPT`): the batch's reports read the sequences again without a load. One whose
    // lookup failed leaves them to the data source's cache.
    let misses = run
        .volume_lookups(db)
        .prefetch_slots(
            &loads,
            |volume| unordered.contains(&volume),
            last,
            stop.map(|_| &made[..]),
        )
        .map_err(|(volume, cause)| {
            // Whether NCBI makes a load that it may make before the failure or not at all decides.
            let maybe = whys
                .iter()
                .find(|&&(blob, _, _)| blob == cause.ordinal)
                .filter(|_| cause.again && cause.order.is_none());
            match stop.zip(maybe) {
                Some((failure, &(_, ordinal, why))) => failed_lookup_refusal(
                    db,
                    failure.stop,
                    (ordinal, why),
                    &format!("looks up a taxid of the slot of taxid {last} in NCBI BLAST+'s 256-slot taxonomy cache of a volume that holds that taxid and another of its slot, which decides what the prefetch writes"),
                    program,
                ),
                None => taxdb_error(slot_uncertain_error(db, volume, last, cause), program),
            }
        })?;
    Ok(Some(PrefetchSlots { misses }))
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3299 (`x_GetBioseqHandlesSorted`)
// NCBI reference (598d8ae6): c++/src/objmgr/data_loader.cpp:764-769
// The prefetch's loads go in the order of the map of their Seq-id handles; the lookup that throws
// on its id (`GetRecords` -> `x_GetOid`) ends them, and the prefetch catches it with its warning
// (blast_app_util.cpp:778-788): a load after it is not made, so its lookup reads no header
// there. Probe `T/t5d/fix5/probe` (NCBI 2.17.0 n1, 5 programs): `gnl|BL_ORD_ID|x002` (packed 2)
// before `gb|DUP00005.1|` (5) writes `Error pre-fetching sequence data` and no warning in a batch
// whose reports read nothing of the subjects; the warning comes at the next batch's prefetch.
/// Where a load of a batch's prefetch whose lookup throws on its id (`failing`, which ends the
/// loads, [`batch_prefetch`]) and one whose lookup reads a header with a UTF8String where a
/// VisibleString is expected (`ParsedSubject::scope_utf8`) are among its loads `loaded`: whether
/// the first such load in NCBI's order of the Seq-id handles ([`load_places`]) comes before every
/// failing lookup (`true`: the prefetch writes NCBI's warning there, before its own,
/// [`prefetch_loads`]) or after one (`false`: NCBI makes none of these loads, so the prefetch
/// writes no warning, which a later load or read of the run may write; the reports of such a
/// batch that read a subject read the one whose lookup throws, which LOSAT refuses,
/// `ParsedSubject::fetched`). LOSAT's refusal where their order comes from the addresses of
/// NCBI's Seq-id infos or is not known.
#[cold]
#[inline(never)]
fn scope_utf8_before_failure(
    db: &SeqDb,
    loaded: &[(u32, Option<&crate::report::db_subject::ParsedSubject>)],
    failing: &[PrefetchSubject<'_>],
    map: Option<&'static str>,
    program: &str,
) -> Result<bool> {
    let subjects: Vec<PrefetchSubject<'_>> = loaded
        .iter()
        .map(|&(ordinal, parsed)| PrefetchSubject::unflipped(ordinal, parsed))
        .chain(failing.iter().copied())
        .collect();
    let places = load_places(db, &subjects, map);
    let (loads, fails) = places.split_at(loaded.len());
    let Some((index, at)) = loads
        .iter()
        .enumerate()
        .filter(|(index, _)| {
            loaded[*index]
                .1
                .is_some_and(|subject| subject.scope_utf8_read().is_some())
        })
        .min_by_key(|(_, place)| place.order)
    else {
        return Ok(true);
    };
    let (ordinal, parsed) = loaded[index];
    let other = db.record_name(
        parsed
            .and_then(|subject| subject.scope_utf8_read())
            .expect("a subject whose lookup reads such a header"),
    );
    let failure = fails
        .iter()
        .zip(failing)
        .min_by_key(|(place, _)| place.order)
        .expect("a failing lookup");
    match at.order_unknown(*failure.0) {
        None => Ok(at.order < failure.0.order),
        Some(why) => Err(parsed_refusal(
            db.oid(ordinal),
            &format!(
                "has a Seq-align id by which NCBI BLAST+'s lookup gives {other} first, whose header holds a UTF8String where a VisibleString is expected: NCBI BLAST+ 2.17.0's prefetch writes its warning (803.10) at the load of that id where it loads that id before the lookup of {}, which throws and ends its loads, and no warning where it loads it after ({why})",
                String::from_utf8_lossy(
                    &failure
                        .1
                        .parsed
                        .expect("a failing lookup has parsed Seq-ids")
                        .alignment_fasta()
                ),
            ),
            program,
        )),
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3299 (`x_GetBioseqHandlesSorted`)
// NCBI reference (598d8ae6): c++/src/objmgr/data_loader.cpp:764-769
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:768-788
// The prefetch asks the data loader for the blobs of the batch's Seq-align ids in the order of its
// map of their Seq-id handles; the first lookup in that order that throws on its id ends the asks,
// and the prefetch catches the exception with its warning. So the loads of the handles before
// that lookup are made (their texts, their steps through the taxonomy cache's slot), and those
// after it are not, here (a report that reads such a subject later loads it then). Probe
// `O4b2/p10/probe` (NCBI 2.17.0, six programs, four heap layouts each, BLASTDB with the offset
// error of taxid 99990): `gb|FFF00092.1|` (packed 92) before `gnl|BL_ORD_ID|0` (a text tag, not
// packed) writes the offset error, then the warning; `gb|FFF00094.1|` (94) after
// `gnl|BL_ORD_ID|x002` (packed 2) writes the warning alone; of `gb|FFF00010.1|` (10),
// `gnl|BL_ORD_ID|x050` (50, fails) and `gb|FFF00090.1|` (90, taxid 150 of the same slot), one offset
// error, then the warning.
/// [`LoadBeforeStop`] of each of the loads `loaded` (each `(ordinal, parsed Seq-ids)`, in any order)
/// of a batch's prefetch whose lookups that throw on their ids are `failing` ([`batch_prefetch`]):
/// `Yes` for a load whose Seq-id handle comes before the first failing one's in NCBI's map
/// ([`load_places`]), `No` for one after it, `Unknown` for a handle of the same key (the same packed
/// number, or neither packed: [`ADDRESS_ORDER`]; one handle is one load) and for every load whose
/// place is not known ([`LoadPlace::unknown`]: a Seq-align id that another subject has too, a batch
/// whose map LOSAT does not know).
fn loads_before_failure(
    db: &SeqDb,
    loaded: &[(u32, Option<&crate::report::db_subject::ParsedSubject>)],
    failing: &[PrefetchSubject<'_>],
    map: Option<&'static str>,
) -> Vec<LoadBeforeStop> {
    let subjects: Vec<PrefetchSubject<'_>> = loaded
        .iter()
        .map(|&(ordinal, parsed)| PrefetchSubject::unflipped(ordinal, parsed))
        .chain(failing.iter().copied())
        .collect();
    let places = load_places(db, &subjects, map);
    let (loads, fails) = places.split_at(loaded.len());
    let failure = *fails
        .iter()
        .min_by_key(|place| place.order)
        .expect("a failing lookup");
    loads
        .iter()
        .map(
            |place| match place.unknown.or_else(|| place.order_unknown(failure)) {
                Some(why) => LoadBeforeStop::Unknown(why),
                None if place.order < failure.order => LoadBeforeStop::Yes,
                None => LoadBeforeStop::No,
            },
        )
        .collect()
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3299 (cited at
// `loads_before_failure`)
// NCBI reference (598d8ae6): c++/src/objmgr/data_loader.cpp:764-769 (cited at
// `loads_before_failure`)
// The loads before the failed lookup in the order of the map are made, those after it are not;
// one of the failure's key goes before it or after it by the address of its handle's info.
/// The loads of a batch's prefetch with a Seq-align id whose lookup fails ([`batch_prefetch`])
/// that LOSAT's model makes, of the loads `loaded` (each `(ordinal, parsed Seq-ids)`, in the
/// batch's order) and the failing lookups `failing` ([`loads_before_failure`]): those that NCBI
/// surely makes before the failure (`Yes`), in the batch's order, then those whose place to it
/// LOSAT does not know (`Unknown`), which NCBI makes, if at all, after every `Yes` one, each with
/// why (`None` for a `Yes` one). The loads after the failure (`No`) are not made: they write no
/// text there and take no step through the taxonomy cache's slot. One rule for every program
/// (they share [`batch_prefetch`]).
fn made_before_failure<'s>(
    db: &SeqDb,
    loaded: Vec<(u32, Option<&'s crate::report::db_subject::ParsedSubject>)>,
    failing: &[PrefetchSubject<'_>],
    map: Option<&'static str>,
) -> (
    Vec<(u32, Option<&'s crate::report::db_subject::ParsedSubject>)>,
    Vec<Option<&'static str>>,
) {
    let before = loads_before_failure(db, &loaded, failing, map);
    let mut made: Vec<_> = loaded
        .iter()
        .zip(&before)
        .filter(|(_, before)| **before == LoadBeforeStop::Yes)
        .map(|(&load, _)| (load, None))
        .collect();
    made.extend(
        loaded
            .iter()
            .zip(&before)
            .filter_map(|(&load, before)| match before {
                LoadBeforeStop::Unknown(why) => Some((load, Some(*why))),
                _ => None,
            }),
    );
    made.into_iter().unzip()
}

// NCBI reference (598d8ae6): c++/src/serial/objistrasnb.cpp:299-310
// NCBI reference (598d8ae6): c++/include/corelib/ncbidiag.hpp:621-622
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:393-406 (cited
// at `report::db_subject::ParsedSubject::scope_utf8`)
// The reader posts the warning with `ERR_POST_X_ONCE`: the first read of such a header in the
// process posts it, and no later one. So where a load that NCBI surely makes before the failure
// reads such a header and comes first in the map's order (a smaller key), the prefetch posts it
// there, whether a later load is made or not.
/// LOSAT's refusal of a batch's prefetch with a Seq-align id whose lookup fails (`stop`) where a
/// load whose place to the failure LOSAT does not know (`unknown`, by the loads `loaded` that the
/// model makes, [`made_before_failure`]) reads by its lookup a header with a UTF8String where a
/// VisibleString is expected (`ParsedSubject::scope_utf8`), in a run that posts NCBI's warning
/// (803.10) of such a read (`SeqDb::scope_utf8_loads`): NCBI posts it at that load where it makes
/// it first, so where the prefetch writes it depends on that place. Not where a load that NCBI
/// surely makes reads such a header with a smaller key of the batch's map (which LOSAT knows,
/// `map`, [`batch_map`]): that load posts it, and no later one does.
#[cold]
#[inline(never)]
fn unknown_utf8_load(
    db: &SeqDb,
    stop: &(u32, String),
    loaded: &[(u32, Option<&crate::report::db_subject::ParsedSubject>)],
    unknown: &[Option<&'static str>],
    map: Option<&'static str>,
    program: &str,
) -> Result<()> {
    if !db.scope_utf8_loads() {
        return Ok(());
    }
    let utf8 = |index: usize| {
        loaded[index]
            .1
            .is_some_and(|subject| subject.scope_utf8_read().is_some())
    };
    let places = prefetch_places(db, loaded, map);
    // The smallest key of a load that NCBI surely makes and whose lookup reads such a header.
    let first = (0..loaded.len())
        .filter(|&index| unknown[index].is_none() && utf8(index))
        .map(|index| places[index].order)
        .min();
    let posted_before = |index: usize| {
        places[index].many.is_none() && first.is_some_and(|first| first < places[index].order)
    };
    match (0..loaded.len()).find_map(|index| {
        let why = unknown[index]?;
        (utf8(index) && !posted_before(index)).then_some((loaded[index].0, why))
    }) {
        Some(load) => Err(failed_lookup_refusal(
            db,
            stop,
            load,
            "reads by its lookup a header with a UTF8String where a VisibleString is expected, whose warning (803.10) NCBI writes at that load",
            program,
        )),
        None => Ok(()),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:778-786
/// NCBI's warning where the prefetch of a query batch fails ([`batch_prefetch`], and BLASTX's and
/// RPSTBLASTN's Seq-align of a subject row whose range it cannot take,
/// `blastx::empty_rows::prefetch_reads_unranged_row`): the one producer of its text.
/// NCBI's `Warning: [<app>] Error pre-fetching sequence data` (no prefix when `app` is `None`,
/// as in blast_formatter, which sets no diagnostic prefix).
pub(crate) fn prefetch_warning_of(app: Option<&str>) -> Vec<u8> {
    let prefix = app.map(str::to_ascii_lowercase);
    crate::ncbi_exception::post_line(
        crate::ncbi_exception::Severity::Warning,
        None,
        prefix.as_deref(),
        b"Error pre-fetching sequence data",
    )
}

pub(crate) fn prefetch_warning(app: &str) -> Vec<u8> {
    // A post of NCBI's main thread (`ncbi_exception::post_line`: the header alone after the run's diagnostic
    // stream failed).
    prefetch_warning_of(Some(app))
}
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3346-3366
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:2014-2026
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:389-396
// The prefetch's `GetBioseqHandles` (`LoadSequencesToScope`, cited at `check_prefetched_parsed`)
// loads the distinct Seq-align ids of a batch of at most 200 of them in one map of Seq-id handles
// (`x_GetBioseqHandlesSorted`, scope_impl.cpp:3280-3299; `CDataLoader::GetBlobs`, cited above
// `PrefetchSubject`): by `m_Packed` less 1 as an unsigned number (`seqid::mask_handle`), then by the
// address of the handle's info. Each load asks the BLAST database for the id's OID first, so the
// first id in that order whose lookup fails with NCBI's exception ends the loads, and the loads
// before it have written their texts (probe of line DBID loadord, `R/loadord/logs/probe.tsv`:
// `gnl|BL_ORD_ID|1` and `|2` load before `ref|NP_000003.1|`, `|4` to `|7` never, `|3` before it
// with one command line and after it with another (`-outfmt 6` and `0`); every packed id before
// `pdb|1ABC|A`, `sp|P00007.1|NAME_X` and `lcl|abc`). More ids are first sorted by
// `CSortableSeq_id` (seq_id_sort.cpp: a `general` id by its database and tag parts, the others by
// `CSeq_id_Handle::PLessOrdered`) and loaded in pieces of 100, an order that LOSAT does not
// model: of the probe's 201 ids, the first 100 `gnl|BL_ORD_ID|n` load before `dbj|AB000001.1|`
// (a `ddbj` id sorts after every `general` one), where 200 ids load it first.
/// Whether NCBI's prefetch of a batch that stops ([`prefetch_stop`]) loads one of the batch's
/// other subjects before the first lookup that stops it, or that of a batch whose lookup of a
/// Seq-align id throws on the id, before the first such lookup ([`loads_before_failure`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum LoadBeforeStop {
    Yes,
    No,
    /// LOSAT does not know, with the reason.
    Unknown(&'static str),
}

/// The most distinct Seq-align ids that NCBI's prefetch loads in one map of Seq-id handles
/// (`CScope_Impl::GetBioseqHandles`, cited at [`load_before_stop`]; the walk's pieces,
/// `report::db_subject::PASS_ONE_PIECE_IDS`).
const PREFETCH_ONE_MAP_IDS: usize = crate::report::db_subject::PASS_ONE_PIECE_IDS;

/// The key of the Seq-id handle of the Seq-align id of `subject` in NCBI's map of a batch's loads:
/// its position among handles of different `m_Packed` (`seqid::mask_handle::mask_handle_order`)
/// and its identity (`mask_handle_key`; `None` where no pure function knows it: a new handle for
/// each Seq-id, or a giim id). A sequence without parsed Seq-ids is `gnl|BL_ORD_ID|<OID>`.
fn prefetch_load_key(db: &SeqDb, subject: &PrefetchSubject<'_>) -> (u64, Option<Vec<u8>>) {
    use crate::seqid::mask_handle::{mask_handle_key, mask_handle_order, mask_handle_packed};
    let ordinal_id;
    let id = match subject.parsed {
        Some(parsed) => parsed.alignment_id(),
        None => {
            ordinal_id = crate::seqid::ParsedSeqId::General(crate::seqid::model::Dbtag {
                db: b"BL_ORD_ID".to_vec(),
                tag: crate::seqid::model::ObjectId::Id(db.oid(subject.ordinal).get() as i32),
            });
            &ordinal_id
        }
    };
    (
        mask_handle_order(mask_handle_packed(id)),
        mask_handle_key(id).ok().flatten(),
    )
}

/// [`LoadBeforeStop`] of each of `subjects` (a stopping batch's reported sequences, in any order,
/// a sequence possibly more than once) in NCBI's order of the loads (cited above
/// [`LoadBeforeStop`]), and the order of the lookups that may stop it ([`LoadOrder`]): the
/// subjects whose lookups stop the batch (`ParsedSubject::prefetch_stops`) load nothing; the
/// others load by their handle's place to the stops ([`LoadOrder::before`]). Unknown besides: a
/// Seq-align id that another subject has too, and every subject of a batch whose map LOSAT does
/// not know (`map`: [`batch_map`] of the whole batch, the subjects that a query hides included,
/// [`batch_prefetch`]), whose stops' order LOSAT does not know either.
/// The one owner of NCBI's order of a stopping batch's loads and lookups.
fn load_before_stop(
    db: &SeqDb,
    subjects: &[PrefetchSubject<'_>],
    map: Option<&'static str>,
) -> LoadOrder {
    let places = load_places(db, subjects, map);
    let many = map.is_some();
    // The stopping subjects, each ordinal once, by their index in `subjects`.
    let mut ordinals = std::collections::HashSet::new();
    let mut stopping: Vec<usize> = (0..subjects.len())
        .filter(|&index| ordinals.insert(subjects[index].ordinal) && places[index].stops)
        .collect();
    assert!(
        !stopping.is_empty(),
        "a stopping batch has a stopping subject"
    );
    // A sort that keeps the order of the batch among the handles of one key (ties).
    stopping.sort_by_key(|&index| if many { 0 } else { places[index].order });
    LoadOrder {
        places,
        stops: stopping,
        many,
    }
}

/// The place of each of a batch's reported sequences `subjects` (in any order, a sequence possibly
/// more than once) in NCBI's map of the prefetch's Seq-id handles (cited above
/// [`LoadBeforeStop`]): its handle's key ([`prefetch_load_key`]), whether its lookup stops the
/// batch (`ParsedSubject::prefetch_stops`), and why its place is not known: a Seq-align id that
/// another subject has too, and every subject of a batch whose map LOSAT does not know (`many`,
/// [`batch_map`] of the whole batch). The one owner of that map for the stops
/// ([`load_before_stop`]), for the loads before a lookup that throws on its id
/// ([`loads_before_failure`]) and for the place of NCBI's warning of a UTF8String header among
/// the loads ([`scope_utf8_prefetch_loads`]).
fn load_places(
    db: &SeqDb,
    subjects: &[PrefetchSubject<'_>],
    many: Option<&'static str>,
) -> Vec<LoadPlace> {
    let keys: Vec<(u64, Option<Vec<u8>>)> = subjects
        .iter()
        .map(|subject| prefetch_load_key(db, subject))
        .collect();
    let mut ordinals = std::collections::HashSet::new();
    let mut handles: std::collections::HashMap<&[u8], u32> = Default::default();
    let mut shared = std::collections::HashSet::new();
    for (subject, (_, handle)) in subjects.iter().zip(&keys) {
        if !ordinals.insert(subject.ordinal) {
            continue;
        }
        let Some(handle) = handle else {
            continue;
        };
        match handles.entry(handle) {
            std::collections::hash_map::Entry::Vacant(entry) => {
                entry.insert(subject.ordinal);
            }
            std::collections::hash_map::Entry::Occupied(entry) => {
                shared.insert(*entry.get());
                shared.insert(subject.ordinal);
            }
        }
    }
    subjects
        .iter()
        .zip(&keys)
        .map(|(subject, (order, handle))| LoadPlace {
            order: *order,
            handle: handle.as_ref().map(|handle| {
                use std::hash::{Hash, Hasher};
                let mut hasher = std::collections::hash_map::DefaultHasher::new();
                handle.hash(&mut hasher);
                hasher.finish()
            }),
            many,
            stops: subject.stops(),
            unknown: many.or_else(|| {
                shared
                    .contains(&subject.ordinal)
                    .then_some("another subject of the batch has the same Seq-align id")
            }),
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3346-3366
// NCBI reference (598d8ae6): c++/src/objmgr/seq_id_sort.cpp:154-163
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-699
// `GetBioseqHandles` counts the distinct Seq-id handles of every id that the prefetch gives it
// (`CSortedSeq_ids`, whose `GetSortedIds` keeps one of equal handles), one for each range of the
// batch's Seq-aligns (`s_ExtractSeqidsAndRanges`), before it asks the scope or a data source for
// any: the ids that a query of the scope resolves (`x_GetBioseqHandlesSorted` takes them from the
// scope) and those whose lookup fails count too.
/// Why LOSAT does not know NCBI's map of the Seq-id handles of the batch whose reported sequences
/// are `subjects` (every one of the batch, in any order, a sequence possibly more than once):
/// [`map_unknown`] of their Seq-align ids, counted as NCBI counts them. `None` where it knows it.
fn batch_map(db: &SeqDb, subjects: &[PrefetchSubject<'_>]) -> Option<&'static str> {
    let keys: Vec<(u64, Option<Vec<u8>>)> = subjects
        .iter()
        .map(|subject| prefetch_load_key(db, subject))
        .collect();
    let ids: std::collections::HashSet<&[u8]> = keys
        .iter()
        .filter_map(|(_, handle)| handle.as_deref())
        .collect();
    map_unknown(&keys, ids.len())
}

/// Why LOSAT does not know NCBI's map of the Seq-id handles of a batch whose Seq-align ids have
/// the keys `keys` ([`prefetch_load_key`]), `ids` of them distinct handles that LOSAT knows: more
/// than [`PREFETCH_ONE_MAP_IDS`] ids, which NCBI's prefetch sorts otherwise and loads in pieces;
/// or an id without such a handle, as NCBI makes a new handle for each Seq-align of a Textseq-id
/// with neither accession nor name (one for each HSP of a gapped search) and LOSAT does not know a
/// giim id's, so the number of handles in the map is not known (review 1 of line NP item O4b2-3,
/// F6; re-review of item O4b2-7, R2-H1).
fn map_unknown(keys: &[(u64, Option<Vec<u8>>)], ids: usize) -> Option<&'static str> {
    if keys.iter().any(|(_, handle)| handle.is_none()) {
        Some(UNNAMED_MAP)
    } else {
        (ids > PREFETCH_ONE_MAP_IDS).then_some(MANY_IDS)
    }
}

/// Why NCBI's order of a batch's loads is not known where it has more than
/// [`PREFETCH_ONE_MAP_IDS`] Seq-align ids ([`load_places`]).
const MANY_IDS: &str = "the batch has more than 200 Seq-align ids, which NCBI's prefetch sorts by Seq-id and loads in pieces of 100";

/// Why NCBI's order of a batch's loads is not known where a Seq-align id has no Seq-id handle
/// that LOSAT knows ([`load_places`]).
const UNNAMED_MAP: &str = "a Seq-align id of the batch has no Seq-id handle that LOSAT knows (NCBI makes one for each Seq-align of a text id with neither accession nor name; a giim id), so the number of ids in NCBI's map, which decides whether its prefetch sorts them by Seq-id in pieces of 100, is not known";

/// NCBI's order of the loads and lookups of a stopping batch's subjects ([`load_before_stop`]).
struct LoadOrder {
    /// The place of each subject's load, in the order of the batch's subjects.
    places: Vec<LoadPlace>,
    /// The stopping subjects (their indexes in the batch's subjects, each sequence once) in the
    /// order of NCBI's lookups of their Seq-align ids: by their handles' keys
    /// ([`LoadOrder::stop_key`]), a group of one key in the batch's order (NCBI orders a group by
    /// the addresses of the handles' infos).
    stops: Vec<usize>,
    /// LOSAT does not know NCBI's map of the batch ([`LoadPlace::many`]).
    many: bool,
}

/// The place of one subject's load in NCBI's map of a stopping batch's Seq-id handles
/// ([`LoadOrder`]).
#[derive(Clone, Copy, Debug)]
struct LoadPlace {
    /// Its handle's key among handles of different `m_Packed` ([`prefetch_load_key`]).
    order: u64,
    /// Its lookup stops the batch (`ParsedSubject::prefetch_stops`): it loads nothing.
    stops: bool,
    /// Why LOSAT does not know its place, whatever the stops' keys.
    unknown: Option<&'static str>,
    /// Its handle's identity (a hash of [`prefetch_load_key`]'s; `None` where no pure function
    /// knows it): two subjects of one handle are one load of NCBI's map.
    handle: Option<u64>,
    /// Why LOSAT knows the order of none of the batch's loads ([`MANY_IDS`], [`UNNAMED_MAP`]).
    many: Option<&'static str>,
}

impl LoadPlace {
    /// Why NCBI's order of this load and the load `other` is not known, for the place of NCBI's
    /// warning of a UTF8String header among a prefetch's loads ([`scope_utf8_prefetch_loads`]) and
    /// for the place of a load to a lookup that throws on its id ([`loads_before_failure`]):
    /// a batch whose map LOSAT does not know (`many`), or two handles of one key (one packed
    /// number, or neither packed), which NCBI's map orders by the address of their info
    /// ([`ADDRESS_ORDER`]); `None` where the keys order them or they are one handle (one load).
    fn order_unknown(self, other: LoadPlace) -> Option<&'static str> {
        if let Some(why) = self.many {
            return Some(why);
        }
        if self.order != other.order || (self.handle.is_some() && self.handle == other.handle) {
            return None;
        }
        Some(ADDRESS_ORDER)
    }
}

impl LoadOrder {
    /// The key of the stopping subject `index` (of the batch's subjects) in the order of the
    /// lookups: its handle's, or one key for all where the batch has more than
    /// [`PREFETCH_ONE_MAP_IDS`] ids, whose order LOSAT does not know.
    fn stop_key(&self, index: usize) -> u64 {
        if self.many {
            0
        } else {
            self.places[index].order
        }
    }

    /// The key of the first stopping lookup in NCBI's order.
    fn first_stop_key(&self) -> u64 {
        self.stop_key(self.stops[0])
    }

    /// [`LoadOrder::before`] where the loads end at the first stopping lookup.
    fn at_first_stop(&self) -> Vec<LoadBeforeStop> {
        let first = self.first_stop_key();
        self.before(first, first)
    }

    /// [`LoadBeforeStop`] of each subject (in the order of the batch's subjects) where NCBI's loads
    /// end at a stopping lookup whose key lies between `first` (the first stopping key) and `last`
    /// (where they end for sure, [`prefetch_stop`]): `No` for the stopping subjects and the
    /// handles after `last`, `Yes` for those before `first`; `Unknown` for a handle of the key of
    /// `first` or of `last` (both unpacked included), whose order NCBI takes from its info's
    /// address, for one between them (loaded where the lookups before it are not made), and for
    /// the subjects whose place is not known ([`LoadPlace::unknown`]).
    fn before(&self, first: u64, last: u64) -> Vec<LoadBeforeStop> {
        self.places
            .iter()
            .map(|place| {
                if place.stops {
                    LoadBeforeStop::No
                } else if let Some(why) = place.unknown {
                    LoadBeforeStop::Unknown(why)
                } else if place.order < first {
                    LoadBeforeStop::Yes
                } else if place.order > last {
                    LoadBeforeStop::No
                } else if place.order == first || place.order == last {
                    LoadBeforeStop::Unknown("its Seq-id handle has the same packed number as a stopping one's (or neither is packed), which NCBI orders by their address")
                } else {
                    LoadBeforeStop::Unknown("its Seq-id handle comes after the first stopping one's and before the one whose lookup NCBI surely makes: NCBI loads it only where it makes none of the stopping lookups before it, and LOSAT does not know whether it makes them")
                }
            })
            .collect()
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-387
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297 (cited at
// `load_before_stop`): `GetBioseqHandle` of `ids[i]` with `CScope::eGetBioseq_Resolved` first, then the
// data sources by priority, the queries' entries (`AddTopLevelSeqEntry`) before the BLAST
// database's loader.
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:2032-2068 and 1449-1468
// A data source without a loader (the queries' entries) finds a Bioseq of the id itself or, where
// it holds none, of an id that the id matches weakly (`x_GetSeqMatch`), as the reports' reads
// find a query (`refuse_id_of_a_query`'s keys, `QueryFinds::found`).
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313
/// Why NCBI's prefetch may never make the lookup of the Seq-align id of the stopping subject
/// `parsed` of the batch of `queries` that fails with its exception (reviews 1 to 3 of
/// line DBID loadord, line DBID DECISIONS 60 (5) to (10)), and what NCBI then loads instead:
/// NCBI's scope finds a query by its id before it asks the BLAST database's data loader, and that
/// loader keeps every Seq-id of each sequence that the run has loaded (`RegisterIds`) and gives
/// that sequence for the id without a lookup. So the lookup may not be made where
/// - a query that the scope holds at the batch's prefetch ([`PrefetchQueries::holds_query_of`])
///   has an id that the scope takes for the stopping id, or that the stopping id
///   matches weakly (the keys of [`refuse_id_of_a_query`]): nothing is loaded instead;
/// - a load of the batch that may come before the stop (`before` of `subjects`, from
///   [`load_before_stop`]: `Yes` or `Unknown`) gives a sequence (the first OID of its Seq-align
///   id's lookup, `x_GetOid`; an unparsed subject's own) that holds an id of the stopping id's
///   Seq-id handle;
/// - another sequence of the database that holds such an id may have been loaded before the batch:
///   the run's record of its loads holds it (`record`, [`TaxdbRun::loads_at_stop`]: the prefetches,
///   the reads of the reports where a prefetch is off and the PSSMs' reads of the batches,
///   queries and rounds before) and its own Seq-align id's lookup does not fail (a sequence whose
///   own lookup fails loads nothing, and a copy with the same Seq-align id is the same lookup,
///   which would have stopped the run there), or it is the first sequence that the lookup of an id
///   of a sequence loaded before gives (NCBI's reads by another id of that sequence, a superset);
///   and, after calls whose loads nothing recorded ([`TaxdbRun::note_calls_before`]),
///   any such sequence whose own lookup does not fail (found in the LMDB files that have the
///   accession table, [`crate::seqdb::lookup::SeqidLookup::in_indexed_files`]).
///
/// None of these sequences is a reason where its load by the id throws as the lookup's does
/// (`ParsedSubject::throws_alike_from`): the sequence that the lookup gives, whose Bioseq's build
/// throws (`ParsedSubject::bioseq_load_throws`), which `x_GetOid` gives from `m_Ids` as from the
/// lookup, so the prefetch stops there the same way (review of line DBID pf9b, M1: the dual
/// record that a batch before loaded, whose throwing load registered the id, for a subject whose
/// lookup gives it). A sequence that `m_Ids` holds spares a lookup that fails on a file.
///
/// The sequences that may then be given instead are each of those that hold such an id
/// ([`StopUnsure::instead`]), loaded by the stopping id where the batch's loads go on to a later
/// stop ([`prefetch_stop`]). `None`: NCBI looks it up.
fn stop_lookup_unsure(
    db: &SeqDb,
    record: &crate::report::db_subject::LoadsBefore,
    subjects: &[PrefetchSubject<'_>],
    before: &[LoadBeforeStop],
    queries: &PrefetchQueries<'_>,
    parsed: &crate::report::db_subject::ParsedSubject,
) -> Result<Option<StopUnsure>> {
    // Reached by a find that `PrefetchQueries::hides` leaves in the prefetch: in BLASTX and
    // TBLASTN, which note no find for it (no `PrefetchQueries::finding`; rows `db.ldo.bx.query.6`,
    // `db.ldo.tn.query.6`), and in the programs that note them only by a find that
    // `report::query_bioseq::check` never sees (psiblast's traceback hit list beyond
    // `-max_target_seqs`, `ListedTitles::check_prefetched_traceback`): `check` notes every other find, which
    // `hides` leaves out, or refuses it before the prefetch (`refuse_id_of_a_query`; a later
    // batch's generated id of outfmt 5 is not in this scope, `GeneratedQueries::held_at_prefetch`).
    if queries.holds_query_of(parsed.reported_keys()) {
        return Ok(Some(StopUnsure {
            why: "NCBI's scope holds a query (of the batch, or in outfmt 5 of a batch before) with an id that it takes for this one, or that this one matches weakly, at the batch's prefetch, where it finds that query before it asks the database".to_owned(),
            instead: Some(Vec::new()),
        }));
    }
    // The first reason, and every sequence that may be given instead (by OID).
    let mut why: Option<String> = None;
    let mut instead: Option<Vec<u32>> = Some(Vec::new());
    let mut give = |oid: u32, reason: &dyn Fn() -> String| {
        why.get_or_insert_with(reason);
        if let Some(instead) = instead.as_mut() {
            instead.push(oid);
        }
    };
    // A sequence that the data loader gives for the id without the lookup is a reason only where
    // its load by the id does not throw as the stop does (`ParsedSubject::throws_alike_from`: the
    // sequence that the lookup gives, whose Bioseq's build throws the same exception at the same
    // place; review of line DBID pf9b, M1); its OID.
    let other_load = |sequence: crate::seqdb::DbSequence| {
        (!parsed.throws_alike_from(sequence)).then(|| db.oid(sequence.ordinal()).get())
    };
    // A load of the batch that may come before the stop registers the blob that its lookup
    // gives (`ParsedSubject::registered_by`; an id without a handle that a function can know
    // may be any of them).
    let unknown_handle = parsed.id_handle_unknown();
    for (subject, before) in subjects.iter().zip(before) {
        if *before == LoadBeforeStop::No {
            continue;
        }
        let given = match subject.parsed {
            Some(other) => parsed.registered_by(other),
            None => unknown_handle.then(|| db.sequence(subject.ordinal)),
        };
        if let Some(oid) = given.and_then(other_load) {
            give(oid, &|| {
                format!(
                "a load of the batch's prefetch that may come before it gives a sequence of the database (OID {oid}) that holds an id that NCBI's Seq-id handles take for it, which registers the id in NCBI's BLAST database data loader, which then gives that sequence for it without the lookup"
            )
            });
        }
    }
    // The data loader's record of the run's loads before the batch (`ScopeRecord`): the
    // sequences that registered the id's handle there, the last one (each where a note of
    // several registered it).
    let registrants = record.registrants_of(parsed);
    for oid in registrants.into_iter().filter_map(other_load) {
        give(oid, &|| {
            format!("another sequence of the database (OID {oid}) holds an id that NCBI's Seq-id handles take for it, and the run loaded that sequence before the batch: its load there registers the id in NCBI's BLAST database data loader, which then gives that sequence for it without the lookup")
        });
    }
    // After calls whose loads nothing recorded, every other holder whose own lookup does not
    // fail (`HeaderReader::unrecorded_holders`, found in the LMDB files that have the accession
    // table).
    if record.after_unrecorded_calls() {
        match parsed.unrecorded_loader() {
            Ok(holders) => {
                for oid in holders.iter().copied().filter_map(other_load) {
                    give(oid, &|| {
                        format!("another sequence of the database (OID {oid}) holds an id that NCBI's Seq-id handles take for it, and a load of that sequence by its own Seq-align id in a call of the run before this one, whose reports LOSAT has no record of here, registers the id in NCBI's BLAST database data loader, which then gives that sequence for it without the lookup")
                    });
                }
            }
            Err(error) => {
                why.get_or_insert_with(|| format!(
                    "a call of the run before this one, whose reports LOSAT has no record of here, may have loaded another sequence of the database that holds an id that NCBI's Seq-id handles take for it, and LOSAT cannot look for one ({error})"
                ));
                instead = None;
            }
        }
    }
    Ok(why.map(|why| StopUnsure {
        why,
        instead: instead.map(|oids| ordinals_of(db, oids)),
    }))
}

/// The ordinal ids of the OIDs `oids`, each once, in their order.
fn ordinals_of(db: &SeqDb, mut oids: Vec<u32>) -> Vec<u32> {
    oids.sort_unstable();
    oids.dedup();
    oids.into_iter().map(|oid| db.ordinal_of(oid)).collect()
}

/// Why NCBI's prefetch may not make a stopping lookup ([`stop_lookup_unsure`]).
#[derive(Debug, PartialEq, Eq)]
struct StopUnsure {
    /// The first reason.
    why: String,
    /// The sequences (ordinal ids) that NCBI's BLAST database data loader may give for the
    /// stopping id without its lookup (empty where only the scope finds it, which loads nothing);
    /// `None` where LOSAT cannot tell which.
    instead: Option<Vec<u32>>,
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:767-777
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-396 (quoted
// in parts at `stop_lookup_unsure` and above `LoadBeforeStop`): `x_GetOid` of each handle of the
// map in its order, `m_Ids.find` first, then `SeqidToOid`, whose exception ends the loads; the
// handles after it are never looked up.
/// The end of a batch's prefetch whose subjects `subjects` (those that no query of the batch's
/// scope hides; `map`: why LOSAT does not know NCBI's map of the whole batch, [`batch_map`]) hold
/// one or more whose loads throw NCBI's exception
/// (`ParsedSubject::prefetch_stops`, [`batch_prefetch`]), after the lookups and the loads that
/// `record` holds ([`TaxdbRun::loads_at_stop`]): the [`ErrorAfterBatchReports`] of `queries`
/// (its `error_query`) with the texts of the loads before the stop in NCBI's order
/// ([`load_before_stop`]; with the texts
/// that loads NCBI did not make left to them, `report::query_warnings::ReadLoad::place`: those
/// of an outfmt 5 report before the batch that NCBI's XML stream cut, also where the program
/// writes that report after the stop, [`PrefetchQueries::after_xml_reports`], line RG K4h) and
/// NCBI's `BLAST Database error`, or LOSAT's refusal where what NCBI writes depends on what LOSAT
/// does not know.
///
/// NCBI's loads end at the first stopping lookup that it makes, in the order of the handles
/// (`LoadSequencesToScope` rethrows the `CSeqDBException`, cited at `check_prefetched_parsed`):
/// the stops are asked in that order ([`LoadOrder::stops`]) until one that NCBI surely makes
/// ([`stop_lookup_unsure`]: `None`), with the others of its key. A stop before it that NCBI may not
/// make (review 3 of line DBID loadord, H1) does not refuse the batch by itself: the loads from
/// the first stop's key to the sure one's and the sequences that such a skipped lookup is given
/// instead ([`StopUnsure::instead`]) are loads whose place LOSAT does not know, which refuse the
/// batch where one of them writes a text (as a load of the first stop's packed number), and the
/// stops that NCBI may end at must have one message. Refused: no stop that NCBI surely makes (it
/// may then go on), a sequence given instead that LOSAT cannot name.
fn prefetch_stop(
    db: &SeqDb,
    run: &TaxdbRun,
    record: &crate::report::db_subject::LoadsBefore,
    subjects: &[PrefetchSubject<'_>],
    map: Option<&'static str>,
    program: &str,
    queries: &PrefetchQueries<'_>,
) -> anyhow::Error {
    let stopping = |index: usize| {
        let subject = &subjects[index];
        let parsed = subject
            .parsed
            .expect("a stopping subject has parsed Seq-ids");
        let message = parsed
            .prefetch_stops()
            .expect("the stopping subject's lookup fails with NCBI's exception");
        (subject.ordinal, parsed, message)
    };
    // What stops there, in LOSAT's words (`ParsedSubject::prefetch_stop_words`).
    let stops_words = |parsed: &crate::report::db_subject::ParsedSubject| {
        parsed.prefetch_stop_words().unwrap_or_default()
    };
    let may_not_look_up = |index: usize, why: &str| {
        let (ordinal, parsed, _) = stopping(index);
        parsed_refusal(
            db.oid(ordinal),
            &format!(
                "{}, but which NCBI's prefetch may not look up: {why}",
                stops_words(parsed)
            ),
            program,
        )
    };
    let order = load_before_stop(db, subjects, map);
    let first = order.first_stop_key();
    // The stops that NCBI's loads may end at, in the order of the lookups, up to the key of the
    // first that NCBI surely makes; the sequences given instead for those it may not make.
    let mut ends = Vec::new();
    let mut sure: Option<(u64, usize)> = None;
    let mut unsure: Option<(usize, String)> = None;
    let mut unnamed: Option<(usize, String)> = None;
    let mut instead: Vec<(usize, Vec<u32>)> = Vec::new();
    for &index in &order.stops {
        let key = order.stop_key(index);
        if sure.is_some_and(|(last, _)| key > last) {
            break;
        }
        let (_, parsed, _) = stopping(index);
        match stop_lookup_unsure(
            db,
            record,
            subjects,
            &order.before(first, key),
            queries,
            parsed,
        ) {
            Ok(None) => {
                sure.get_or_insert((key, index));
            }
            Ok(Some(StopUnsure {
                why,
                instead: given,
            })) => {
                match given {
                    Some(given) => instead.push((index, given)),
                    None => {
                        unnamed.get_or_insert((index, why.clone()));
                    }
                }
                unsure.get_or_insert((index, why));
            }
            Err(error) => return error,
        }
        ends.push(index);
    }
    let Some((last, deciding)) = sure else {
        let (index, why) = unsure.expect("a stop that NCBI may not look up");
        return may_not_look_up(index, &why);
    };
    if let Some((index, why)) = unnamed {
        return may_not_look_up(
            index,
            &format!("{why}; where it does not, NCBI's loads go on to a later stop after a load that LOSAT cannot name"),
        );
    }
    let (_, parsed, message) = stopping(deciding);
    let refuse = |what: &str| {
        parsed_refusal(
            db.oid(subjects[deciding].ordinal),
            &format!(
                "{}, in a batch of which LOSAT does not know what that prefetch writes before it: {what}",
                stops_words(parsed)
            ),
            program,
        )
    };
    if let Some(&other) = ends.iter().find(|&&index| stopping(index).2 != message) {
        let (_, other_parsed, other_message) = stopping(other);
        return refuse(&format!(
            "the prefetch may also end at the lookup of {}, which fails with another message ({}), as NCBI makes it or not",
            String::from_utf8_lossy(&other_parsed.alignment_fasta()),
            // LOSAT's own refusal text.
            String::from_utf8_lossy(other_message)
        ));
    }
    let before = order.before(first, last);
    if subjects.iter().zip(&before).any(|(subject, before)| {
        *before != LoadBeforeStop::No
            && subject.parsed.is_some_and(|parsed| parsed.prefetch_fails())
    }) {
        // One that surely comes before every stop makes the batch a failed prefetch
        // (`stops_before_failure`).
        return refuse("another of its subjects has an id whose lookup throws, which the prefetch catches and which ends its loads, and which may come before it");
    }
    // The loads before the stop, then those whose order LOSAT does not know, then the sequences
    // that a skipped stopping lookup is given instead (loaded by that stopping id). The bytes of a
    // set of loads do not depend on their order ([`prefetch_messages`]: a text comes with the
    // run's first open of the taxonomy database or where a lookup asks it, a volume's first
    // lookup of a taxid, and the lookup of the offset error's taxid that misses its slot needs
    // another taxid of the slot, whose loads follow NCBI's order below; a lookup that reads a
    // record of an empty `taxdb.btd`, where NCBI faults, is refused whichever load makes it,
    // `TaxdbRun::volume_load`), so where those of unknown order write nothing after the others, no
    // part of them writes anything before the stop.
    let mut unknown = None;
    // Where a load's lookup reads a header with a UTF8String where a VisibleString is expected
    // (`ParsedSubject::scope_utf8`), NCBI's warning comes at that load (`load_read_texts`), after
    // the texts of the loads before it: the loads before the stop come in the order of their
    // Seq-id handles (by key; of one key, in an order that LOSAT does not know, below).
    let scope_utf8 = db.scope_utf8_loads();
    let mut yes: Vec<usize> = (0..subjects.len())
        .filter(|&index| before[index] == LoadBeforeStop::Yes)
        .collect();
    if scope_utf8 {
        yes.sort_by_key(|&index| order.places[index].order);
    }
    let reads = yes
        .iter()
        .map(|&index| (None, index))
        .chain((0..subjects.len()).filter_map(|index| match before[index] {
            LoadBeforeStop::Unknown(why) => Some((Some(why), index)),
            _ => None,
        }))
        .map(|(why, index)| {
            let subject = &subjects[index];
            (why, subject.ordinal, SubjectLoad::Read(subject.parsed))
        });
    // The subject of each load (its index in `subjects`), by its place in `whys`.
    let indexes: Vec<usize> = yes
        .iter()
        .copied()
        .chain(
            (0..subjects.len())
                .filter(|&index| matches!(before[index], LoadBeforeStop::Unknown(_))),
        )
        .collect();
    let given = instead.iter().flat_map(|(index, holders)| {
        let (ordinal, parsed, _) = stopping(*index);
        holders.iter().map(move |&holder| {
            (
                Some(INSTEAD),
                holder,
                SubjectLoad::Instead {
                    stop: ordinal,
                    by: parsed,
                },
            )
        })
    });
    // Nothing loads before the stop: no read, so no refusal of the run's taxonomy cache either
    // (review 1 of line DBID loadord, L5: NCBI writes its error alone). Each load is named by its
    // place in `whys` (`load_read_texts` reads each sequence once).
    let (whys, loads): (Vec<Option<&'static str>>, Vec<_>) = reads
        .chain(given)
        .enumerate()
        .map(|(index, (why, ordinal, load))| (why, (index as u32, ordinal, load)))
        .unzip();
    // On a database whose volume holds the offset error's taxid and another of its slot, the loads
    // that surely come before the stop follow NCBI's order of a prefetch's loads
    // ([`prefetch_slot_plan`]); one whose place LOSAT does not know and that takes that slot is
    // refused (`slot_load_checks`).
    let mut reads = if loads.is_empty() {
        Vec::new()
    } else {
        let sure: Vec<(u32, Option<&crate::report::db_subject::ParsedSubject>)> = yes
            .iter()
            .map(|&index| (subjects[index].ordinal, subjects[index].parsed))
            .collect();
        let read =
            prefetch_slot_plan(db, run, &sure, None, false, map, program).and_then(|planned| {
                load_read_texts(
                    db,
                    run,
                    loads,
                    RowLookups::None,
                    LoadsOrder::Prefetch(planned.as_ref()),
                    program,
                )
            });
        match read {
            Ok(reads) => reads,
            Err(error) => return batch_loads_error(queries.error_query, error),
        }
    };
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1440-1466
    // (cited at `TaxdbRun::load`)
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:372-375 (cited at
    // `report::query_warnings::ReadCursor::cut`)
    // A BLAST XML report before the batch that NCBI's stream cuts before its hits makes none of
    // its loads, whose texts (in the model, those of its reads: the texts of opening the taxonomy
    // database at the run's first ask, a volume's offset error at its first lookup of that taxid)
    // go to NCBI's next loads that make the same asks (`report::query_warnings::ReadLoad::left_out`;
    // line RG K4h, review 3 H1 = E2): the loads of the reports and prefetches after it, then those
    // of this prefetch before the stop. BLASTX, which writes each batch's reports before it models
    // the next, has placed them in the run's ledger already (`ReadLoad::place` in
    // `load_read_texts`), and so has BLASTN where its report stream acts. The four programs that
    // model every batch before they write a report
    // (`XmlReportsBefore`, [`PrefetchQueries::after_xml_reports`]) place them here by the same
    // model, run over the reports and prefetches of the queries before the batch in the order the
    // writers write them (`LoadTexts::left_before`; review 5 of line DBID loadord, M1). The texts
    // go to the first load that makes the same ask in the order of `reads`: the loads before the
    // stop (whose order among themselves does not change the bytes, as the texts left are the
    // texts of opening, which no load's own text holds after the run's first ask, and offset
    // errors of one text), then those whose place LOSAT does not know, which are refused below
    // where they take one. The loads after the stop ([`load_before_stop`]'s `No`) are not made: a
    // text that no load before the stop asks for is never written (NCBI writes its error alone).
    let mut left_to_unknown = None;
    let left = match queries
        .xml_before
        .map(|before| before.left_texts(queries.error_query))
        .transpose()
    {
        Ok(left) => left.flatten(),
        Err(error) => return error,
    };
    if let Some(left) = left {
        for read in &mut reads {
            let own = read.text.len();
            read.place_left(&left);
            if read.text.len() > own {
                if let Some(why) = whys[read.subject as usize] {
                    left_to_unknown.get_or_insert(why);
                }
            }
        }
    }
    if let Some(why) = left_to_unknown {
        return refuse(&format!(
            "the load of another of its subjects, which LOSAT does not know NCBI's prefetch to make before the stop ({why}), asks the taxonomy database for what a BLAST XML report before it did not (NCBI's XML stream cut its Iteration at a query title or id outside US-ASCII, so it made none of its loads), and NCBI writes there the texts of those asks where it makes it"
        ));
    }
    let lead = |read: &crate::report::query_warnings::SubjectRead| {
        read.load.as_ref().map_or(0, |load| load.lead)
    };
    // NCBI's warning of a UTF8String header at a load before the stop: another load of the same
    // key (whose order to it comes from the addresses of NCBI's Seq-id infos) may come before it,
    // which changes the bytes where that load's lookup reads such a header too, or where it asks
    // the taxonomy database and the loads write a text of it.
    if let Some(posting) = reads
        .iter()
        .find(|read| lead(read) > 0 && whys[read.subject as usize].is_none())
    {
        let at = order.places[indexes[posting.subject as usize]];
        let taxonomy_texts = reads.iter().any(|read| read.text.len() > lead(read));
        for read in &reads {
            if std::ptr::eq(read, posting) || whys[read.subject as usize].is_some() {
                continue;
            }
            let index = indexes[read.subject as usize];
            if order.places[index].order_unknown(at).is_none() {
                continue;
            }
            let scoped = subjects[index]
                .parsed
                .is_some_and(|parsed| parsed.scope_utf8_read().is_some());
            let asks = read
                .load
                .as_ref()
                .is_some_and(|load| load.looks_up || load.offset);
            if scoped || (asks && taxonomy_texts) {
                return refuse(&format!(
                    "NCBI's prefetch writes the warning (803.10) of a UTF8String header at the load of database sequence {} before the stop, and the load of database sequence {} may come before it or after it ({ADDRESS_ORDER})",
                    db.oid(subjects[indexes[posting.subject as usize]].ordinal),
                    db.oid(subjects[index].ordinal),
                ));
            }
        }
    }
    let mut text = Vec::new();
    let mut unknown_utf8 = None;
    for read in &reads {
        match whys[read.subject as usize] {
            Some(why) if lead(read) > 0 => {
                unknown_utf8.get_or_insert((indexes[read.subject as usize], why));
            }
            Some(why) if !read.text.is_empty() => {
                unknown.get_or_insert(why);
            }
            Some(_) => {}
            None => text.extend_from_slice(&read.text),
        }
    }
    if let Some((index, why)) = unknown_utf8 {
        let other = db.record_name(
            subjects[index]
                .parsed
                .and_then(|parsed| parsed.scope_utf8_read())
                .expect("a load whose lookup reads such a header"),
        );
        return refuse(&format!(
            "the lookup of another of its subjects' Seq-align id gives {other} first, whose header holds a UTF8String where a VisibleString is expected, and LOSAT does not know NCBI's prefetch to make that load before the stop ({why}), where it writes its warning (803.10)"
        ));
    }
    if let Some(why) = unknown {
        return refuse(&format!(
            "the load of another of its subjects, which LOSAT does not know NCBI's prefetch to make before the stop ({why}), makes the taxonomy database write a text"
        ));
    }
    // The loads before the stop, those of unknown order and the sequences given instead, as
    // above: none of them may read a title that posts (`stop_load_title_refusal`).
    let loads = stop_loads(&before, subjects, &instead);
    if let Some(refusal) = stop_load_title_refusal(db, loads, program) {
        return refusal;
    }
    anyhow::Error::new(ErrorAfterBatchReports {
        query: Some(queries.error_query),
        error: NativeError {
            exit: 2,
            message: [
                text.as_slice(),
                DATABASE_ERROR.as_bytes(),
                b" ",
                message,
                b"\n",
            ]
            .concat(),
        }
        .into(),
        utf8: None,
        title_reads: Vec::new(),
        prefetch_posts: Default::default(),
        made_first_walk: None,
    })
}

/// The volumes of `db` that hold the taxid `last` and another positive taxid of the same slot of
/// NCBI's taxonomy cache of a volume (`taxid & 255`, `TaxdbRun::cache_collision`), each with
/// that taxid (the first met), in volume order; empty when no volume does. Every definition
/// line's taxid of every sequence, parsed Seq-ids or not, in one pass over the headers, which
/// leaves a volume once it is found; a header whose taxids do not decode is skipped.
fn taxonomy_cache_collisions(db: &SeqDb, last: i32) -> Vec<(usize, i32)> {
    let slot = tax_cache_slot;
    let volumes = db.volumes().len();
    let mut holds_last = vec![false; volumes];
    let mut same_slot: Vec<Option<i32>> = vec![None; volumes];
    let found = |holds_last: &[bool], same_slot: &[Option<i32>], volume: usize| {
        same_slot[volume].filter(|_| holds_last[volume])
    };
    for range in db.header_ranges(crate::seqdb::HEADER_RANGE_SEQS) {
        let volume = range.volume;
        if volume >= volumes || found(&holds_last, &same_slot, volume).is_some() {
            continue;
        }
        db.visit_defline_set_taxids(range, |_ordinal, taxids| {
            let Ok(taxids) = taxids else {
                return true;
            };
            for taxid in taxids {
                if taxid == last {
                    holds_last[volume] = true;
                } else if taxid > 0 && slot(taxid) == slot(last) {
                    same_slot[volume].get_or_insert(taxid);
                }
            }
            found(&holds_last, &same_slot, volume).is_none()
        });
    }
    (0..volumes)
        .filter_map(|volume| Some((volume, found(&holds_last, &same_slot, volume)?)))
        .collect()
}

/// LOSAT's load of the reported sequence `ordinal` with parsed Seq-ids `subject` at its batch's
/// prefetch, as the prefetch's texts take it ([`load_read_texts`]): `Some((blob, taxids))` the
/// sequence by ordinal id whose blob it loads ([`prefetch_reads`] with texts) with the positive
/// taxids that its volume looks up, each once ([`blob_taxids`]), or the subject with none where
/// it loads nothing (a lookup that throws, `ParsedSubject::lookup_throws`, or a read of nothing);
/// `None` where LOSAT's prefetch refuses the subject. The one answer of the shared check
/// ([`check_prefetched_parsed`]) and the holder writer (`ShownHolders::shown`) of the load that
/// NCBI's load of a holder takes the place of ([`PrefetchLookups::same_texts`]), neither of which
/// asks it for a subject whose Seq-align id a query's scope finds (`seen_by_scope`, where NCBI's
/// prefetch loads nothing): the check takes that subject's load as its own, and the holder writer
/// writes no holder for it.
fn prefetch_load(
    db: &SeqDb,
    ordinal: u32,
    subject: &crate::report::db_subject::ParsedSubject,
    program: &str,
) -> Result<Option<(u32, Vec<i32>)>> {
    if subject.lookup_throws().is_some() {
        return Ok(Some((ordinal, Vec::new())));
    }
    Ok(
        match prefetch_reads(db, ordinal, subject, true, false, program)? {
            Ok(Some(blob)) => {
                let mut taxids: Vec<i32> = Vec::new();
                for taxid in blob_taxids(db, ordinal, Some(subject), blob, program)? {
                    if !taxids.contains(&taxid) {
                        taxids.push(taxid);
                    }
                }
                Some((blob, taxids))
            }
            Ok(None) => Some((ordinal, Vec::new())),
            Err(_) => None,
        },
    )
}

/// The end of the reason of a refusal by [`prefetch_reads`] where no report reads the
/// subject's Bioseq.
const PREFETCH_READS_IT: &str = "and NCBI BLAST+ 2.17.0's prefetch reads it by that id though the report reads nothing of it (outfmt 8, 9 and 12 with PRE_FETCH_SEQS_LIMIT=2147483647, a tabular field list that reads nothing of the subject)";

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1340-1355
// The prefetch rethrows a `CSeqDBException` (`BlastFormatter_PreFetchSequenceData`, cited at
// `ParsedSubject::prefetched`): NCBI stops with `BLAST Database error` (exit 2; probe of line DBID
// P3, `pdb|1ABC|A` and `pdb|1abc|A` in the two databases of `ids/pshare_cd`).
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1465-1466
// The blob that the loader reads for the Seq-align id is that of the sequence the scope gets
// (`scope_bioseq`), whose taxids its volume looks up: another sequence's where the lookup gives
// that one first and the loader keeps it (review 2 of line DBID pssmread, H3: `gi|777` of
// `lcl|777 ^A gi|777` after `gi|777|gb|YYY00001.1|` of taxid 99990 and a taxonomy database with a
// wrong magic number writes its text at the prefetch).
/// What NCBI's prefetch reads for the database sequence `ordinal` with parsed Seq-ids `subject`,
/// which it loads by its Seq-align id where no report may read its Bioseq (psiblast's traceback
/// hit lists beyond `-max_target_seqs`, the reports of `ParsedShown::prefetched` that read
/// nothing of it; `ParsedSubject::prefetched`): `Ok(Some(blob))` the sequence, by ordinal id, whose
/// taxids it looks up (`ordinal` itself, `ParsedSubject::volume_taxids`, or another sequence that
/// the lookup gives first and the data loader keeps, [`scope_bioseq`]), `Ok(None)` nothing whose
/// lookups write a text, and `Err` with the reason of LOSAT's refusal: a lookup that fails (NCBI's
/// prefetch writes `Error pre-fetching sequence data`, [`batch_prefetch`]; the reports that read
/// it stop), another sequence that NCBI's data loader can take for it whose definition lines hold
/// no id that `s_SeqDB_SeqIdIn` takes for the Seq-align id (`DeflineSet::bioseq_defline`:
/// `GetBioseq` throws and NCBI stops), and with `texts` (`taxdb.bti` on the search path) where the
/// taxonomy database's texts can differ between what the prefetch can read (`LookupTexts::differ`:
/// the subject or another sequence that also holds the id, as the blobs read before decide; the
/// sequence the lookup gives or none where another holder's Bioseq can stand for it; the same
/// record in another volume). Without `texts` nothing is looked up (`Ok(None)` but for the subject
/// itself). The other sequence's definition lines are read from `db`.
pub(crate) fn prefetch_reads(
    db: &SeqDb,
    ordinal: u32,
    subject: &crate::report::db_subject::ParsedSubject,
    texts: bool,
    seen_by_scope: bool,
    program: &str,
) -> Result<std::result::Result<Option<u32>, String>> {
    use crate::report::db_subject::Prefetched;
    let (other, reason) = match subject.prefetched_with_scope(seen_by_scope) {
        Prefetched::Itself => return Ok(Ok(Some(ordinal))),
        Prefetched::Nothing => return Ok(Ok(None)),
        Prefetched::Failed(reason) => return Ok(Err(reason)),
        Prefetched::Another {
            other: None,
            reason,
        } => return Ok(if texts { Err(reason) } else { Ok(None) }),
        Prefetched::Another {
            other: Some(other),
            reason,
        } => (other, reason),
    };
    let other = other.ordinal();
    let set = db
        .defline_set(other)
        .map_err(|error| database_error(error, program))?;
    // `x_GetOid` keeps the OID only where one of its ids compares equal to the Seq-align id
    // (`scope_bioseq`), else the prefetch reads nothing.
    let read = other_bioseq(&set, other, subject);
    if read.is_some_and(|read| read.throws) {
        return Ok(Err(format!(
            "{reason}; NCBI BLAST+ 2.17.0 can read that sequence for it, whose definition lines do not hold the Seq-align id, and then stops (oid headers do not contain target gi/seq_id)"
        )));
    }
    if !texts {
        return Ok(Ok(None));
    }
    Ok(Ok(read.map(|_| other)))
}

/// LOSAT's refusal of the reported sequence `ordinal` with parsed Seq-ids `subject` where the
/// batches' prefetch reads it though no report reads its Bioseq (`ParsedShown::prefetched`), with
/// or without `taxdb.bti` on the search path: another sequence whose definition lines do not
/// hold its Seq-align id, which NCBI reads for it and stops ([`prefetch_reads`] without
/// texts; the texts are `prefetch_messages`'s), and where NCBI's places give another sequence for
/// its Seq-align id at the prefetch (`load`, `HitLoad::Shown`: `report::db_subject::ScopeWalk`)
/// with `taxdb.bti` on the search path, a sequence whose taxonomy texts can differ from the
/// subject's (`LookupTexts::differ`; any where LOSAT does not name it), unless the two loads
/// write the same texts ([`PrefetchLookups::same_texts`]: in one volume, or after the run's
/// lookups before the batch, `lookups`). The holder that the subject's own lookup gives first
/// (`ParsedSubject::lookup_gives_holder`) is the prefetch's read of that lookup
/// ([`prefetch_reads`], whose texts are `prefetch_messages`'s), as before line DBID hr-2a's
/// review 3 M2 answered it `HitLoad::Shown`. A lookup that fails is not refused: the batch's
/// prefetch writes its warning ([`batch_prefetch`]).
pub(crate) fn check_prefetched_parsed(
    db: &SeqDb,
    subject: &crate::report::db_subject::ParsedSubject,
    load: crate::report::db_subject::HitLoad,
    (ordinal, lookups): (u32, PrefetchLookups<'_>),
    seen_by_scope: bool,
    program: &str,
) -> Result<()> {
    // A subject whose Seq-align id every reporting query's scope finds loads nothing at NCBI's
    // prefetch (`ParsedSubject::prefetched_with_scope`): no other sequence takes its place, as
    // `report::db_subject::HitLoads::load_seen` answers for the reports. That takes LOSAT's
    // prefetch texts as NCBI's only where LOSAT's prefetch leaves the subject out by the same
    // predicate: BLASTX's `seen_by_scope` is
    // `ParsedSubject::hidden_by_query` of its prefetch's scope, the predicate of the subjects that
    // LOSAT's prefetch reads (`prefetched_subjects`); BLASTN's, TBLASTN's and TBLASTX's loads are
    // `load_seen`'s (never `Shown` where seen); BLASTP's `check_prefetched_traceback` passes `false`.
    // BLASTP's `check_prefetched` passes `FoundFrom::hides_ordinal` (`finds.every`), wider than
    // `hidden_by_query` (which also needs the data loader's load of the id to give no Bioseq or
    // throw), so its seen subject can be one whose texts LOSAT's prefetch still writes: it runs
    // only without `taxdb.bti` on the search path, where no lookup writes a text and NCBI's
    // prefetch, which finds the query, reads no holder to stop at. A caller with the taxonomy
    // database passes its prefetch's predicate.
    let shown = match load {
        crate::report::db_subject::HitLoad::Shown(shown) if !seen_by_scope => Some(shown),
        _ => None,
    };
    let by_lookup = |holder| subject.lookup_gives_holder(holder);
    if let Some(shown) = shown.filter(|shown| !shown.holder().is_some_and(by_lookup)) {
        // The holder's blob is loaded by the id: where no line of it holds the id as
        // `GetBioseqNoData`'s filter takes it, NCBI's prefetch stops (`other_bioseq`); else the
        // prefetch looks its taxids up instead.
        let other = match shown.holder() {
            Some(holder) => Some((
                holder.ordinal(),
                db.defline_set(holder.ordinal())
                    .map_err(|error| database_error(error, program))?,
            )),
            None => None,
        };
        let stops = other
            .as_ref()
            .is_some_and(|(_, set)| set.bioseq_defline(subject.alignment_id()).is_none());
        // LOSAT's prefetch writes the texts of its own load of the subject ([`prefetch_load`]:
        // the blob that the lookup gives, maybe a third sequence in another volume; review 1 of
        // RG-D bp-taxgate, H1), NCBI's those of the holder's.
        let differs = stops
            || (db.taxdb_found()
                && match &other {
                    None => true,
                    Some((holder, set)) => lookups.load_differs(
                        db,
                        LookupTexts::of(db),
                        (ordinal, subject),
                        (*holder, set),
                        program,
                    )?,
                });
        if differs {
            let reason = subject.shown_reason(shown);
            let reason = if stops {
                format!(
                    "{reason}; NCBI BLAST+ 2.17.0 can read that sequence for it, whose definition lines do not hold the Seq-align id, and then stops (oid headers do not contain target gi/seq_id)"
                )
            } else {
                reason
            };
            return Err(parsed_refusal(
                db.oid(ordinal),
                &format!("{reason}, {PREFETCH_READS_IT}"),
                program,
            ));
        }
        return Ok(());
    }
    // A lookup that throws on the id is the prefetch's warning, one that fails on a file with
    // NCBI's exception its stop (`batch_prefetch`).
    if subject.prefetch_fails() || subject.prefetch_stops().is_some() {
        return Ok(());
    }
    match prefetch_reads(db, ordinal, subject, false, seen_by_scope, program)? {
        Ok(_) => Ok(()),
        Err(reason) => Err(parsed_refusal(
            db.oid(ordinal),
            &format!("{reason}, {PREFETCH_READS_IT}"),
            program,
        )),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1113-1134
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:678-687
// A Seq-align on the query's minus strand and the subject's plus strand (BLASTN's minus-strand
// HSPs, TBLASTX's of a minus query frame and a plus subject frame: the strand of the first
// Std-seg) asks the handle for the length; a null handle throws, which the prefetch catches with
// `Error pre-fetching sequence data` (probe of line DBID P3: `lcl|777` before `gi|777` in
// `ids/nrefuse_v5`, TBLASTX). The protein side of TBLASTN and BLASTX has no strand.
// Where the data loader reads a blob for the Seq-align id, the scope's handle is that blob's
// Bioseq or none, whatever else holds the id: `gi|777` of `lcl|777 ^A gi|777` warns in every run of
// review 2 of line DBID pssmread (`nunf_ah_a nunf_ah_c8`, `nx_unf_0y_4 nu_a_4`, `nz_unf_0y
// nz_unf_a`: BLASTN's three tasks and TBLASTX, versions 4 and 5) though another sequence holds it.
// Where it reads none, a Bioseq that the scope holds from an earlier read can stand for it: for
// `gb|AAA00001.1|` after `lcl|AAA00001.1` with `gb|ZZZ00001.1| ^A emb|AAA00001.1|` also held
// (`nah4`), NCBI warns in some runs and not in others of the same database.
/// Whether NCBI's prefetch gets no Bioseq of the database sequence `ordinal` with parsed Seq-ids
/// `subject` by its Seq-align id (a null handle of `GetBioseqHandles`, [`scope_bioseq`]): `Err`
/// with the reason of LOSAT's refusal where that depends on what LOSAT does not know (NCBI's
/// places give another sequence for the id at the prefetch, `load`, but LOSAT does not know
/// which: `HitLoad::Shown` without a holder, or in an order LOSAT does not know) or where
/// `GetBioseq` throws (NCBI's prefetch stops with the `CSeqDBException`). A holder that the
/// places give is loaded by the line that holds the id's handle, whose Bioseq holds the id: a
/// handle. Where the batch has a Seq-align of it on the query's minus strand and the subject's
/// plus strand, a null handle fails NCBI's prefetch ([`batch_prefetch`]; review 2 of line DBID
/// pssmread, H5).
fn prefetch_gets_no_bioseq(
    db: &SeqDb,
    ordinal: u32,
    subject: &crate::report::db_subject::ParsedSubject,
    load: Option<crate::report::db_subject::HitLoad>,
    program: &str,
) -> Result<std::result::Result<bool, String>> {
    use crate::report::db_subject::{HitLoad, ShownBy};
    let read = || scope_bioseq(db, ordinal, subject, program);
    if let Some(HitLoad::Shown(shown)) = load {
        // Every place before the lookup that gives a sequence gives a blob loaded by a line that
        // holds the id, whose Bioseq holds it: a handle. Where LOSAT does not know which place
        // answers (whether `m_Ids` still holds a handle, an order), a lookup that gives a Bioseq
        // too makes it a handle either way (review 1 of line DBID hr-3, L1).
        return Ok(match (shown.holder(), shown.by()) {
            // The loader holds a blob for the id whose Bioseq the scope does not find by it.
            _ if shown.no_bioseq() => Ok(true),
            (Some(_), ShownBy::Holder | ShownBy::Weak) => Ok(false),
            _ if read()?.letters().is_some() => Ok(false),
            _ => Err(format!(
                "{}: NCBI BLAST+ 2.17.0's prefetch of a minus-strand alignment then writes Error pre-fetching sequence data or not, as its reads decide",
                subject.shown_reason(shown)
            )),
        });
    }
    let read = read()?;
    if let Some(other) = read.blob.filter(|_| read.throws) {
        return Ok(Err(format!(
            "has the Seq-align id {}, by which NCBI BLAST+'s lookup gives database sequence {}, whose definition lines do not hold that id: NCBI BLAST+ 2.17.0's prefetch stops there (oid headers do not contain target gi/seq_id)",
            String::from_utf8_lossy(&subject.alignment_fasta()),
            db.oid(other)
        )));
    }
    Ok(Ok(!read.bioseq))
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1129-1140
/// The lookups of the volume's taxonomy cache where NCBI loads the blob of the sequence `blob` for a
/// read of the subject `ordinal` by its Seq-align id (`CSeqDBVol::x_GetTaxonomy`, of the definition
/// lines of `x_GetTaxDefline`): their positive taxids in that order, a taxid of several lines once
/// for each ([`TaxdbRun::load`]). The subject's own (`ParsedSubject::volume_lookups`, the line
/// that holds the Seq-align id first) where it has parsed Seq-ids (`parsed`) and the read loads its
/// own blob, another sequence's lines where the read loads that one (`DeflineSet::taxonomy_lookups`
/// of the subject's Seq-align id, which the data loader asks that blob for), and for a subject
/// without parsed Seq-ids, which has one definition line (`stored_title`) and is read by its
/// ordinal id, the first positive taxid of that line. The one producer of these for the prefetch
/// ([`prefetch_messages`]) and psiblast's PSSM ([`pssm_load_texts`]).
pub(crate) fn blob_taxids(
    db: &SeqDb,
    ordinal: u32,
    parsed: Option<&crate::report::db_subject::ParsedSubject>,
    blob: u32,
    program: &str,
) -> Result<Vec<i32>> {
    Ok(match parsed {
        Some(subject) if blob == ordinal => subject.volume_lookups(),
        Some(subject) => db
            .defline_set(blob)
            .map_err(|error| database_error(error, program))?
            .taxonomy_lookups(Some(subject.alignment_id())),
        None => db
            .defline_taxids(blob)
            .map_err(|error| database_error(error, program))?
            .first()
            .copied()
            .filter(|&taxid| taxid > 0)
            .into_iter()
            .collect(),
    })
}

/// The positive taxids of the definition lines `set`, each once, in their order: the taxids that
/// NCBI looks up where it loads that sequence's blob (`DeflineSet::taxonomy_lookups` without the
/// repeats and the place of the line that holds the id), for the checks that ask which taxids a
/// load can look up.
pub(crate) fn defline_set_taxids(set: &crate::seqid::DeflineSet) -> Vec<i32> {
    let mut taxids: Vec<i32> = Vec::new();
    for defline in &set.deflines {
        if let Some(taxid) = defline.taxid.filter(|&taxid| taxid > 0) {
            if !taxids.contains(&taxid) {
                taxids.push(taxid);
            }
        }
    }
    taxids
}

/// What NCBI's scope gets by the Seq-align id of a database sequence with parsed Seq-ids
/// ([`scope_bioseq`]). `Gets` answers whether it gets the Bioseq of `blob`: the three-way
/// `seqid::relation::LoadedFind` of a sequence's load ([`kept_bioseq`], [`other_bioseq`]), whose
/// `Unsure` every reader matches (refused, line RG-KB item 12i-c), and `bool` once that is
/// refused ([`ScopeBioseq::sure`], [`scope_bioseq`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct ScopeBioseq<Gets = bool> {
    /// The sequence, by ordinal id, whose blob NCBI's data loader reads for the id: the subject's
    /// own where the lookup gives it first (or the same record), another sequence that the lookup
    /// gives first where `x_GetOid` keeps it (one of its ids compares equal to the Seq-align id,
    /// [`loader_keeps`]); `None` where it reads none (the lookup gives nothing, fails, or gives a
    /// sequence that `x_GetOid` does not keep).
    pub(crate) blob: Option<u32>,
    /// Whether the scope gets the Bioseq of `blob` (a handle): the definition line that
    /// `GetBioseqNoData`'s filter keeps holds the Seq-align id (the Bioseq's ids are that
    /// line's): the subject's own line an id that compares equal to it
    /// (`ParsedSubject::bioseq_holds_alignment_id`), another sequence's an id by whose handle the
    /// scope finds it (`seqid::relation::loaded_find`, `kept_bioseq`). Else a null handle. Of a
    /// load, a third answer: the one or the other by the Seq-id handles that the run holds
    /// besides that sequence's own, which LOSAT does not know (`LoadedFind::Unsure`: a `pir` or
    /// `prf` accession alone of up to 4 letters then digits and a line that holds that name
    /// alone).
    pub(crate) bioseq: Gets,
    /// Whether `GetBioseqNoData`'s filter keeps no definition line of `blob` (no line holds an id
    /// that `s_SeqDB_SeqIdIn` takes for the Seq-align id or its local form): it throws a
    /// `CSeqDBException` (`oid headers do not contain target gi/seq_id`) before the taxonomy of
    /// the blob is looked up.
    pub(crate) throws: bool,
}

impl ScopeBioseq {
    /// The sequence whose taxids `GetBioseqNoData` looks up (`x_GetTaxonomy`, after the filter):
    /// `blob` but where the filter throws (review 2 of line DBID pssmread, M1).
    pub(crate) fn taxonomy(&self) -> Option<u32> {
        self.blob.filter(|_| !self.throws)
    }

    /// The sequence whose letters the scope gives for the id (`blob` where it gets its Bioseq).
    pub(crate) fn letters(&self) -> Option<u32> {
        self.blob.filter(|_| self.bioseq)
    }
}

impl ScopeBioseq<crate::seqid::relation::LoadedFind> {
    /// The read with the answer whether the scope gets the Bioseq; `None` where the rest of the
    /// run's handles decide it (`LoadedFind::Unsure`), which the caller refuses
    /// (`seqid::relation::UNSURE_FIND`).
    pub(crate) fn sure(self) -> Option<ScopeBioseq> {
        use crate::seqid::relation::LoadedFind;
        let bioseq = match self.bioseq {
            LoadedFind::Found => true,
            LoadedFind::NotFound => false,
            LoadedFind::Unsure => return None,
        };
        Some(ScopeBioseq {
            blob: self.blob,
            bioseq,
            throws: self.throws,
        })
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1340-1372 and
// 1437-1439
// NCBI's scope gets a Seq-align id's Bioseq from the data loader (`x_GetOid`, cited at
// `ParsedSubject::found_instead` and [`loader_keeps`]): the blob of the first sequence the
// lookup gives where one of its ids compares equal to the id, whose Bioseq `GetBioseqNoData`
// builds with the ids of the first definition line that holds the id or its local form; the scope
// finds the Bioseq where those ids hold the id. So `gnl|DB|SEQA` reads a sequence whose second
// line holds it (`gnl|DB|OTHER ^A gnl|DB|SEQA`), not the formatters' shown line (H2), and
// `gi|777` reads none of a sequence `lcl|777 ^A gi|777` (the local form's line, review 1 H3 (b));
// probes of review 2 of line DBID pssmread (`R/pssmread/review2`: `xg_0y`, `nz_unf_0y`,
// `nu_0y`).
/// What NCBI's scope gets by the Seq-align id of the database sequence `ordinal` with parsed
/// Seq-ids `subject` ([`ScopeBioseq`]), from what the lookup finds (`ParsedSubject::found`; a
/// giim id, which NCBI's handles never take again, reads its own blob and gets no Bioseq): the one
/// producer of psiblast's PSSM reads (`ListedTitles::pssm_reads`) and of the prefetch's handles
/// ([`prefetch_gets_no_bioseq`], [`prefetch_reads`]). A subject whose definition line the
/// formatters do not find (`unfetchable`) is read by the scope as any other. LOSAT's refusal where
/// the scope gets another sequence's Bioseq or not by the rest of the run's handles
/// (`LoadedFind::Unsure`, [`ScopeBioseq::sure`]), so that every caller reads a sure answer.
pub(crate) fn scope_bioseq(
    db: &SeqDb,
    ordinal: u32,
    subject: &crate::report::db_subject::ParsedSubject,
    program: &str,
) -> Result<ScopeBioseq> {
    use crate::report::db_subject::FoundInstead;
    let none = ScopeBioseq {
        blob: None,
        bioseq: false,
        throws: false,
    };
    match subject.found() {
        Some(FoundInstead::Sequence(other)) => {
            let set = db
                .defline_set(other.ordinal())
                .map_err(|error| database_error(error, program))?;
            match other_bioseq(&set, other.ordinal(), subject) {
                None => Ok(none),
                Some(read) => read.sure().ok_or_else(|| {
                    parsed_refusal(
                        db.oid(ordinal),
                        &subject.scope_unsure_reason(*other),
                        program,
                    )
                }),
            }
        }
        Some(FoundInstead::Nothing | FoundInstead::ThrowsOnId(_) | FoundInstead::Failed(_)) => {
            Ok(none)
        }
        // The loader does not keep the sequence that the lookup gives for the id's handle
        // (`ParsedSubject::scope_finds_none`): no blob is loaded.
        _ if subject.scope_finds_none() => Ok(none),
        // `GetBioseqNoData` throws before `x_GetTaxonomy` (`ParsedSubject::bioseq_load_throws`,
        // line DBID pfoff-9).
        _ if subject.bioseq_load_throws() => Ok(ScopeBioseq {
            blob: Some(ordinal),
            bioseq: false,
            throws: true,
        }),
        None | Some(FoundInstead::OtherTaxids(_) | FoundInstead::CopyApart(..)) => {
            Ok(ScopeBioseq {
                blob: Some(ordinal),
                bioseq: subject.bioseq_holds_alignment_id(),
                throws: false,
            })
        }
    }
}

/// [`scope_bioseq`] of the sequence `other`, of the definition lines `set`, that the lookup of
/// the Seq-align id of `subject` gives first ([`kept_bioseq`]): `None` where `x_GetOid` does not
/// keep it.
pub(crate) fn other_bioseq(
    set: &crate::seqid::DeflineSet,
    other: u32,
    subject: &crate::report::db_subject::ParsedSubject,
) -> Option<ScopeBioseq<crate::seqid::relation::LoadedFind>> {
    let id = subject.loader_id();
    loader_keeps(set, &id).then(|| kept_bioseq(set, other, &id))
}

/// [`ScopeBioseq`] of the sequence `other`, of the definition lines `set`, that `x_GetOid` keeps
/// for the handle's Seq-id `id` ([`loader_keeps_header`] holds): the scope gets its Bioseq where
/// the line `GetBioseq` builds it from (the first that holds `id` or its local form) holds an id
/// by whose handle the scope finds `id`, with the handles of every id of `set`, which the load
/// registers (`seqid::relation::loaded_find`; `LoadedFind::Unsure` where the rest of the run's
/// handles decide, which every reader matches); `GetBioseqNoData` throws where no line holds `id`
/// or its local form.
fn kept_bioseq(
    set: &crate::seqid::DeflineSet,
    other: u32,
    id: &crate::seqid::ParsedSeqId,
) -> ScopeBioseq<crate::seqid::relation::LoadedFind> {
    let kept = set.bioseq_defline(id);
    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:3467-3481 and 3552-3572
    // The scope then finds the loaded Bioseq by the id's handle or a handle that matches it
    // (`x_GetSeqMatch`), not by `CSeq_id::Compare` as `x_GetOid` does: `pdb|1ABC|` without a
    // chain compares equal to `pdb|1ABC|AB`, but a PDB handle matches only those of its own
    // molecule and chain, so the Bioseq of `pdb|1ABC|AB` is not found for it and NCBI writes no
    // sequence (`Unknown`, "no longer exists in database"; line RG-KB item 12i).
    use crate::seqid::relation::LoadedFind;
    ScopeBioseq {
        blob: Some(other),
        bioseq: kept.map_or(LoadedFind::NotFound, |line| {
            crate::seqid::relation::loaded_find(
                &set.deflines[line].ids,
                || set.ids(),
                id,
                crate::seqid::relation::NameBlockers::Unknown,
            )
        }),
        throws: kept.is_none(),
    }
}

/// [`loader_keeps_header`] of a header with parsed Seq-ids, the definition lines `set`; also
/// blast_formatter's test of the database sequence that its lookup of an archive's Seq-id gives
/// (`blast_formatter::tabular::database_sequence_of`).
pub(crate) fn loader_keeps(
    set: &crate::seqid::DeflineSet,
    loader_id: &crate::seqid::ParsedSeqId,
) -> bool {
    holds_loader_id(set.ids(), loader_id)
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:397-414
/// `CBlastDbDataLoader::x_GetOid`'s test of the sequence, of the header `header`, that the lookup
/// of a Seq-id gives: one of its ids (`GetSeqIDs`: every definition line's, or the
/// `gnl|BL_ORD_ID|n` of each line of a sequence without parsed Seq-ids) compares equal to
/// `loader_id`, the Seq-id of the handle that the loader is asked for
/// (`ParsedSubject::loader_id`). Where none does, the loader serves nothing for the id and the
/// scope asks its next loader (deltablast's domain loader before `-db`'s,
/// `ListedTitles::domain_shown`). No local form of a content label counts here, unlike the line
/// that `GetBioseq` then builds the Bioseq of (`DeflineSet::bioseq_defline`).
fn loader_keeps_header(
    header: &crate::seqdb::SequenceHeader,
    loader_id: &crate::seqid::ParsedSeqId,
) -> bool {
    match header {
        crate::seqdb::SequenceHeader::Parsed(set) => loader_keeps(set, loader_id),
        crate::seqdb::SequenceHeader::Ordinal(lines) => lines
            .iter()
            .any(|line| holds_loader_id(std::iter::once(&bl_ord_id(line.bl_ord_id)), loader_id)),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:397-414
/// Whether `CBlastDbDataLoader::x_GetOid`'s read of the header of the sequence `ordinal` of `db`
/// that the lookup of a Seq-id gives (`GetSeqIDs`, before its test of the ids,
/// [`loader_keeps_header`]) posts NCBI's warning of a UTF8String read for a VisibleString: the
/// header holds such a string (`SeqDb::utf8_string_path`) and the run has not posted the warning
/// (`utf8_posted`: `SeqDb::utf8_posted` of the scope's databases, as NCBI posts it once per
/// process). The loader reads that header whether it then keeps the sequence or not (probe `u8b`
/// of line DBID item dlz; cells `u1.gb.f15` and `u2.lcl.f15` of review 36 of line RG item X7-2c).
/// LOSAT refuses such an ask ([`LoaderOid::HeaderUtf8`]).
fn loader_posts_utf8(db: &SeqDb, ordinal: u32, utf8_posted: bool) -> bool {
    !utf8_posted && db.utf8_string_path(ordinal).is_some()
}

/// What `CBlastDbDataLoader::x_GetOid` answers for a Seq-id that the scope asks a BLAST database
/// data loader for ([`loader_oid`]), with the reads on its way that post NCBI's warning of a
/// UTF8String read for a VisibleString.
#[derive(Debug)]
pub(crate) enum LoaderOid {
    /// The lookup (`CSeqDB::SeqidToOid`) throws: its error.
    LookupFails(SeqDbError),
    /// A read of the lookup itself, the version check of an accession in a version 4 database
    /// (`SeqidLookup::take_utf8`), took a UTF8String in the header of this record while the run
    /// has not posted the warning: NCBI posts it there, whether the lookup then gives a sequence
    /// or not (review 36b of line RG item X7-2c, F1). The record need not be a sequence of an
    /// OID of the database (`SeqDb::record_oid`).
    LookupUtf8(crate::seqdb::VolumeRecord),
    /// The lookup gives no sequence: `x_GetOid` returns -1, and the scope asks its next loader.
    NotFound,
    /// The header of the lookup's first OID, this record, holds a UTF8String while the run has
    /// not posted the warning ([`loader_posts_utf8`]): `GetSeqIDs` posts it before the test of
    /// the ids, whether `x_GetOid` then keeps the sequence or not.
    HeaderUtf8(crate::seqdb::VolumeRecord),
    /// `x_GetOid` does not keep the lookup's first OID ([`loader_keeps_header`]): it returns -1
    /// and tries no other sequence that the lookup gives (review 36 of line RG item X7-2c, m1:
    /// cell `s1.lcl.f15`), and the scope asks its next loader.
    NotKept,
    /// `x_GetOid` keeps the lookup's first OID.
    Kept(KeptOid),
}

/// The sequence whose OID `x_GetOid` returns ([`LoaderOid::Kept`]): its OID, its place in the
/// database (`SeqDb::ordinal_of`) and its header.
#[derive(Debug)]
pub(crate) struct KeptOid {
    pub(crate) oid: u32,
    pub(crate) ordinal: u32,
    pub(crate) header: KeptHeader,
}

/// The header of the sequence that `x_GetOid` keeps ([`KeptOid`]).
#[derive(Debug)]
pub(crate) enum KeptHeader {
    /// Parsed Seq-ids: its definition lines, and what the scope gets of its load for the handle's
    /// Seq-id ([`kept_bioseq`], whose `LoadedFind::Unsure` each caller refuses).
    Parsed(
        crate::seqid::DeflineSet,
        ScopeBioseq<crate::seqid::relation::LoadedFind>,
    ),
    /// No parsed Seq-ids (`gnl|BL_ORD_ID|n`): its definition lines.
    Ordinal(Vec<crate::seqdb::OrdinalDefline>),
}

impl KeptHeader {
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1971-1994
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2219-2241
    /// The definition lines that NCBI's loader builds the Bioseq of the kept sequence `ordinal`
    /// of `db` of ([`bioseq_lines`]), and what the scope gets of that load for the handle's
    /// Seq-id `loader_id` ([`kept_bioseq`]): those of a header with parsed Seq-ids as
    /// [`loader_oid`] read them, and of an ordinal header its whole set, whose
    /// `gnl|BL_ORD_ID|<OID>` the loader kept (a parsed `gnl|BL_ORD_ID|n` of a subject or a
    /// query that the lookup gives as the sequence of OID `n` without parsed Seq-ids, line RG-KB
    /// item 12i-b; rows `db.dlz.pbo.*`). The one reader of that Bioseq for the loader's callers:
    /// deltablast's domain loader for a subject with parsed Seq-ids
    /// (`ListedTitles::loader_shown`) and the dropped query's find
    /// (`report::query_bioseq::ScopeDatabase::serves`), each of which refuses the answer that
    /// the rest of the run's handles decide (`LoadedFind::Unsure`, line RG-KB item 12i-c).
    /// `Err`: the read of the ordinal header's set fails.
    pub(crate) fn into_bioseq(
        self,
        db: &SeqDb,
        ordinal: u32,
        loader_id: &crate::seqid::ParsedSeqId,
    ) -> Result<
        (
            crate::seqid::DeflineSet,
            ScopeBioseq<crate::seqid::relation::LoadedFind>,
        ),
        SeqDbError,
    > {
        match self {
            KeptHeader::Parsed(set, read) => Ok((set, read)),
            KeptHeader::Ordinal(_) => {
                let set = bioseq_lines(db, ordinal)?;
                let read = kept_bioseq(&set, ordinal, loader_id);
                Ok((set, read))
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:380-424
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:903-916
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:1381-1462
/// `CBlastDbDataLoader::x_GetOid` of a fresh loader of `db` (its lookup `lookup`) for the Seq-id
/// `id` of a handle, whose Seq-id `loader_id` (`report::db_subject::loader_seq_id`,
/// `ParsedSubject::loader_id`) the test compares: `SeqidToOid` gives the lookup's first OID
/// alone (`SeqidLookup::seqid_to_oid`: version 5 the first of the key's OIDs in the LMDB files'
/// order, version 4 the first that the volumes' ISAMs give in order, the search's list's OIDs
/// only), `GetSeqIDs` reads its header, and the loader keeps that OID where one of its ids
/// compares equal to `loader_id` ([`loader_keeps_header`]); for parsed Seq-ids, what the scope
/// then gets of its load ([`kept_bioseq`]; of an ordinal header, read on ask:
/// [`KeptHeader::into_bioseq`]). `utf8_posted`: whether the run has posted NCBI's
/// warning of a UTF8String read (`SeqDb::utf8_posted` of the scope's databases), which the
/// lookup's own reads ([`LoaderOid::LookupUtf8`]) and the header read
/// ([`LoaderOid::HeaderUtf8`]) post. The one front end of the loader's rule: the dropped
/// query's find (`report::query_bioseq::ScopeDatabase::serves`) and deltablast's
/// `-show_domain_hits` loaders (`ListedTitles::loader_shown`). The ids that the loader's
/// earlier loads registered (`m_Ids`, which `x_GetOid` answers first) are the caller's: the
/// dropped query's find asks them before the search where several batches are searched (every
/// other sequence that holds an id of the handle, `ScopeDatabase::other_holder`), and after the
/// search, at the end of the query's batch, of the sequences that the batch loaded
/// (`ScopeDatabase::loaded_holder`, from `DroppedQueries::refuse_batch_loads`); the domain
/// loader (`ListedTitles::loader_shown`) asks none yet (line DBID item dlzmid). `Err`: the read
/// of the header fails.
pub(crate) fn loader_oid(
    db: &SeqDb,
    lookup: &crate::seqdb::lookup::SeqidLookup<'_>,
    id: &crate::seqid::ParsedSeqId,
    loader_id: &crate::seqid::ParsedSeqId,
    utf8_posted: bool,
) -> Result<LoaderOid, SeqDbError> {
    // A note of an earlier lookup (LOSAT's own lookups of the same files) is not this ask's.
    let _ = lookup.take_utf8();
    let found = lookup.seqid_to_oid(id);
    if let Some(note) = lookup.take_utf8().filter(|_| !utf8_posted) {
        return Ok(LoaderOid::LookupUtf8(note.at.record()));
    }
    let oid = match found {
        Ok(Some(oid)) => oid,
        Ok(None) => return Ok(LoaderOid::NotFound),
        Err(error) => return Ok(LoaderOid::LookupFails(error)),
    };
    let ordinal = db.ordinal_of(oid);
    if let Some(at) = db
        .location_of(ordinal)
        .filter(|_| loader_posts_utf8(db, ordinal, utf8_posted))
    {
        return Ok(LoaderOid::HeaderUtf8(at.record()));
    }
    let header = db.read_header(ordinal)?;
    if !loader_keeps_header(&header, loader_id) {
        return Ok(LoaderOid::NotKept);
    }
    let header = match header {
        crate::seqdb::SequenceHeader::Parsed(set) => {
            let read = kept_bioseq(&set, ordinal, loader_id);
            KeptHeader::Parsed(set, read)
        }
        crate::seqdb::SequenceHeader::Ordinal(lines) => KeptHeader::Ordinal(lines),
    };
    Ok(LoaderOid::Kept(KeptOid {
        oid,
        ordinal,
        header,
    }))
}

/// Whether one of the ids of `header` (`GetSeqIDs`, as [`loader_keeps_header`] reads them) is of
/// the Seq-id handle whose key is `key` (`seqid::mask_handle::mask_handle_key`; the test of
/// each id is `seqid::relation::has_handle`): a load of that sequence registers the handle for it
/// (`CCachedSequence::RegisterIds`).
pub(crate) fn header_holds_handle(header: &crate::seqdb::SequenceHeader, key: &[u8]) -> bool {
    let of = |id: &crate::seqid::ParsedSeqId| crate::seqid::relation::has_handle(id, key);
    match header {
        crate::seqdb::SequenceHeader::Parsed(set) => set.ids().any(of),
        crate::seqdb::SequenceHeader::Ordinal(lines) => {
            lines.iter().any(|line| of(&bl_ord_id(line.bl_ord_id)))
        }
    }
}

/// Whether one of the ids of `header` compares equal to `id` ([`holds_loader_id`]).
pub(crate) fn header_holds_match(
    header: &crate::seqdb::SequenceHeader,
    id: &crate::seqid::ParsedSeqId,
) -> bool {
    match header {
        crate::seqdb::SequenceHeader::Parsed(set) => holds_loader_id(set.ids(), id),
        crate::seqdb::SequenceHeader::Ordinal(_) => false,
    }
}

/// Whether one of `ids` compares equal to `loader_id` (`CSeq_id::Compare` gives `e_YES`).
fn holds_loader_id<'a>(
    mut ids: impl Iterator<Item = &'a crate::seqid::ParsedSeqId>,
    loader_id: &crate::seqid::ParsedSeqId,
) -> bool {
    ids.any(|id| {
        crate::seqid::defline_set::compare(id, loader_id) == crate::seqid::defline_set::Sic::Yes
    })
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:262-266 (cited at
// `PrefetchFormat`)
/// Whether the first format `format` of a call is one whose batches prefetch their reported
/// subjects where the limit allows (`PrefetchFormat::reads_at`): outfmt 0 to 7 and 13
/// to 18 (`s_IsPrefetchFormat` leaves out 8, 9, 11 and 12 alone), with
/// `PRE_FETCH_SEQS_LIMIT=2147483647` the Seq-annots 8, 9 and 12 too, and there psiblast's archive
/// 11, whose rounds prefetch before their test of the archive. The posts of a batch's prefetch
/// (`prefetch_messages`) go with the query warnings of its first query, written with the first
/// format (the Seq-annots write only the reader's, the archive keeps them as its messages): after
/// the prolog that NCBI wrote before the batch loop, the XML2 and JSON documents' start too
/// (`CBlastFormat::PrintProlog`, before the reports of the batch; DECISIONS 48 (1) said these
/// formats prefetch nothing, which `s_IsPrefetchFormat` does not say: line DBID taxpf-1). The
/// archive of the other applications, which write it without calling the prefetch, prefetches
/// nothing.
pub(crate) fn prefetches_subjects(format: Option<PrefetchFormat>) -> bool {
    prefetches_subjects_at(format, prefetch_seqs_limit())
}

/// [`prefetches_subjects`] with the limit `limit`, the run's [`prefetch_seqs_limit`]
/// ([`prefetch_may_be_off`]).
pub(crate) fn prefetches_subjects_at(format: Option<PrefetchFormat>, limit: Option<i32>) -> bool {
    // `s_IsPrefetchFormat` takes the query-anchored formats 1 to 4 as 0 (DECISIONS T3-4); the
    // limit's rule of the Seq-annots and of psiblast's archive is that of the prefetch's reads.
    format
        .is_some_and(|format| matches!(format.outfmt(), 0..=9 | 11..=17) && format.reads_at(limit))
}

/// How many taxonomy database entries cost as much to check as one database sequence: the
/// taxonomy side is chosen when `entries <= TAXDB_ENTRIES_PER_SEQUENCE * sequences`. Measured
/// (OF5b fix, 1 thread, hot page cache): the pass over NCBI's taxdb takes 0.15 s for 2,314,695
/// entries (about 0.065 us each), the database side 0.25 s for 2,000,000 sequences (about
/// 0.125 us each), so an entry costs about half a sequence.
const TAXDB_ENTRIES_PER_SEQUENCE: u64 = 2;

/// The most database sequences the per-sequence side of [`taxdb_may_refuse`] reads after the
/// taxonomy side found a record that could be refused (about 0.3 us each, so a few seconds);
/// a larger database is held without reading it.
const PREPASS_DB_SEQUENCES_MAX: u64 = 1 << 22;

/// Whether [`read_reported_taxonomy`] or [`prefetch_messages`] could refuse for some sequence of
/// the database, which a run that writes its batches one by one cannot take back (OF5b BLASTX,
/// DECISIONS 32): a name read past NCBI's mapping of `taxdb.btd` or a record of an empty one
/// (the prefetch's loads refuse only the second, `TaxdbRun::volume_load`), or a header or the
/// taxonomy database that cannot be read. A superset of what a search
/// reports: limits (`-gilist`, `-taxidlist`) and the hits themselves are ignored. `false`
/// without `taxdb.bti` on the search path and for a database without taxids. The refusal of
/// NCBI's cache (`TaxdbRun::cache_collision`) is not asked here: it is a property of the run
/// (`TaxdbRun::cache_may_refuse`), which BLASTX asks apart.
///
/// The answer comes from whichever side is cheaper: the taxonomy side when the entries of
/// `taxdb.bti` (from its header) number at most [`TAXDB_ENTRIES_PER_SEQUENCE`] times the
/// sequences of the database (`SeqDb::num_seqs`), else the database side:
/// * [`taxdb_side`]: one sequential pass over the taxonomy database asks whether any taxid's
///   lookup could be refused; none -> `false`, without reading the database. This is the
///   normal case for NCBI's taxdb, so the cost does not grow with the database.
/// * [`database_side`]: the first definition line's taxid of every sequence, each distinct
///   non-zero one looked up. It decides the cases the taxonomy side leaves open. When the
///   taxonomy side ran first (the taxonomy database has at most twice as many entries as the
///   database has sequences) and found something, a database of more than
///   [`PREPASS_DB_SEQUENCES_MAX`] sequences is held without this pass.
///
/// "No hold" means that no lookup of the run can refuse after a byte: the taxonomy side proves it
/// for every taxid, the database side for every taxid the database holds.
///
/// It reads the database's taxonomy files (`SeqDb::taxdb`) without the texts of opening, which
/// stay for the run's first lookup (`TaxDbFiles::database`), so the run's [`TaxdbRun`], its volume
/// lookups and the notes that [`TaxdbPrinter`] writes are as they would be without this call, and
/// the run's lookups read the files that this call read. Its reads are by position and keep
/// nothing (`TaxDb::any_lookup_may_fail`, `TaxDb::names`).
pub(crate) fn taxdb_may_refuse(db: &SeqDb) -> bool {
    if !db.taxdb_found() {
        return false;
    }
    let Some(taxdb) = db.taxdb() else {
        return false;
    };
    let sequences = u64::from(db.num_seqs());
    // An index that cannot be opened is left to the database side, which asks for a name only
    // when a sequence has a taxid.
    let taxdb_first = taxdb
        .entry_count()
        .is_ok_and(|entries| entries <= TAXDB_ENTRIES_PER_SEQUENCE * sequences);
    if taxdb_first {
        if taxdb_side(taxdb) == Some(false) {
            return false;
        }
        if sequences > PREPASS_DB_SEQUENCES_MAX {
            return true;
        }
    }
    database_side(db, taxdb)
}

/// The taxonomy side of [`taxdb_may_refuse`]: `Some(false)` when no lookup of any taxid can be
/// refused, which is only where a lookup reads a record past NCBI's mapping of `taxdb.btd`
/// ([`crate::seqdb::taxdb::TaxDb::any_lookup_may_fail`], whose pass holds for any order of the
/// index; no scientific name is refused for its bytes: NCBI's streams write them); `Some(true)`
/// when one can; `None` when the taxonomy database cannot be opened or read, which only the
/// lookups of the database's taxids can answer.
fn taxdb_side(taxdb: &crate::seqdb::taxdb::TaxDbFiles) -> Option<bool> {
    taxdb.any_lookup_may_fail().ok()
}

/// The database side of [`taxdb_may_refuse`]: whether the lookup of the first definition line's
/// taxid of some sequence would be refused, looking each distinct non-zero taxid up with the
/// `names` code `read_reported_taxonomy` uses (refused: a record of an empty `taxdb.btd`, or one
/// past NCBI's mapping without its third tab inside it, `TaxLookup::into_names`; the prefetch's
/// loads, which write no name, refuse only the first). The headers are read in
/// ranges of [`crate::seqdb::HEADER_RANGE_SEQS`] sequences, one read per MiB
/// ([`SeqDb::visit_defline_taxids`]). A header that cannot be read answers `true`. Memory: the
/// distinct taxids, nothing per sequence.
fn database_side(db: &SeqDb, taxdb: &crate::seqdb::taxdb::TaxDbFiles) -> bool {
    let mut seen: std::collections::HashSet<i32> = Default::default();
    let mut refused = false;
    for range in db.header_ranges(crate::seqdb::HEADER_RANGE_SEQS) {
        let whole = db.visit_defline_taxids(range, |_ordinal, defline_taxids| {
            let Ok(defline_taxids) = defline_taxids else {
                refused = true;
                return false;
            };
            // One definition line per sequence (`read_reported_taxonomy`).
            let taxid = defline_taxids.first().copied().unwrap_or(0);
            if taxid == 0 || !seen.insert(taxid) {
                return true;
            }
            let mut messages = Vec::new();
            refused = taxdb
                .database()
                .and_then(|taxdb| taxdb.names(taxid, &mut messages))
                .is_err();
            !refused
        });
        if !whole {
            return refused;
        }
    }
    false
}

/// NCBI's texts of opening the taxonomy database where the lookup of a `Hit` opens it (the run's
/// first lookup, where no load of the reported subjects asked the database before,
/// [`TaxdbRun::open_for_rows`]): NCBI's XML2 and JSON writers make a query's whole document, and
/// its lookups, before they write it, so the texts come before the document, where the first
/// `Hit` that asks is made; they are kept here and written by [`TaxdbPrinter::at_hit`]. The
/// texts of the loads are the batch's prefetch's, or of the reads of the `Hit`s where it is off
/// ([`read_reported_taxonomy`]).
#[derive(Default)]
pub(crate) struct TaxdbNotes {
    /// The prefix of the messages ([`TaxdbRun::prefix`]).
    program: Option<String>,
    /// The texts of opening the database, when a `Hit` of these reports opened it.
    open: Vec<String>,
}

impl TaxdbNotes {
    /// A printer that writes these notes as the `Hit`s of a report come.
    pub(crate) fn printer(&self) -> TaxdbPrinter<'_> {
        TaxdbPrinter {
            notes: self,
            opened: false,
        }
    }
}

/// Writes the taxonomy database's messages of a report in NCBI's order: the texts of opening at
/// the first `Hit` that asks, before the messages of the `Hit`'s own lookup.
pub(crate) struct TaxdbPrinter<'a> {
    notes: &'a TaxdbNotes,
    opened: bool,
}

impl TaxdbPrinter<'_> {
    /// NCBI's messages at the `Hit` of a subject of taxid `taxid` (`taxonomy` what its lookup
    /// said): the texts of opening, where a `Hit` first asks, then the messages of the `Hit`'s
    /// lookup (`CSeqDB::GetTaxInfo`, every time), to `sink`.
    pub(crate) fn at_hit(
        &mut self,
        taxid: i32,
        taxonomy: &crate::report::blast_xml::HitTaxonomy,
        sink: &mut dyn std::io::Write,
    ) -> std::io::Result<()> {
        self.write(taxid != 0, std::iter::once(taxonomy), sink)
    }

    /// `at_hit` of the `Hit` of a subject named `names`: a subject with parsed Seq-ids has the
    /// lookup of each `HitDescr`.
    pub(crate) fn at_names(
        &mut self,
        names: &crate::report::blast_xml::subjects::SubjectNames,
        sink: &mut dyn std::io::Write,
    ) -> std::io::Result<()> {
        if names.descriptions.is_empty() {
            return self.at_hit(names.taxid, &names.taxonomy, sink);
        }
        let lookups = names
            .descriptions
            .iter()
            .map(|description| &description.taxonomy);
        self.write(Self::asks(names), lookups, sink)
    }

    /// [`TaxdbPrinter::at_names`] of the `Hit` of a held database report, which NCBI makes where
    /// it makes the report (`blast_xml2::Xml2Document::arrive`): whether the `Hit` asks the
    /// taxonomy database, and the messages of its lookups (with the texts of opening that these
    /// notes hold, where it is the first `Hit` that asks).
    pub(crate) fn held_hit(
        &mut self,
        names: &crate::report::blast_xml::subjects::SubjectNames,
    ) -> std::io::Result<crate::report::blast_xml2::HeldHitText> {
        let mut text = Vec::new();
        self.at_names(names, &mut text)?;
        Ok(crate::report::blast_xml2::HeldHitText {
            asks: Self::asks(names),
            text,
        })
    }

    /// Whether the `Hit` of a subject named `names` asks the taxonomy database (`at_names`).
    fn asks(names: &crate::report::blast_xml::subjects::SubjectNames) -> bool {
        use crate::report::blast_xml::HitTaxonomy;
        if names.descriptions.is_empty() {
            return names.taxid != 0;
        }
        !names.volume_taxids.is_empty()
            || names.descriptions.iter().any(|description| {
                description.taxid != 0 || matches!(description.taxonomy, HitTaxonomy::NotFound(_))
            })
    }

    /// The messages of a `Hit` that asks the taxonomy database (`asks`): opening, where a `Hit`
    /// first asks, then the messages of the `Hit`'s own lookups (`lookups`, in order).
    fn write<'t>(
        &mut self,
        asks: bool,
        lookups: impl Iterator<Item = &'t crate::report::blast_xml::HitTaxonomy>,
        sink: &mut dyn std::io::Write,
    ) -> std::io::Result<()> {
        use crate::seqdb::taxdb::err_post_line;
        let mut text = String::new();
        let program = self.notes.program.as_deref();
        let mut push = |line: &str| {
            text.push_str(&err_post_line(program, line));
            text.push('\n');
        };
        if asks && !std::mem::replace(&mut self.opened, true) {
            self.notes.open.iter().for_each(|line| push(line));
        }
        for taxonomy in lookups {
            if let crate::report::blast_xml::HitTaxonomy::NotFound(messages) = taxonomy {
                messages.iter().for_each(|line| push(line));
            }
        }
        if text.is_empty() {
            return Ok(());
        }
        sink.write_all(text.as_bytes())?;
        sink.flush()
    }
}

#[cfg(test)]
#[path = "database_taxdb_notes_tests.rs"]
mod taxdb_notes_tests;

#[cfg(test)]
#[path = "database_taxdb_prepass_tests.rs"]
mod taxdb_prepass_tests;
