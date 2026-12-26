//! The database that the searches of a run share (line LIB-SESSION, PR A: `Held`), one type for
//! the database type of every program ([`HeldDatabase`], [`SearchDatabase`]).
//!
//! A run (the command line's, or one library call, `api::held`) opens its `-db` database at its
//! first search and each later search reads that object. Each program's one open function
//! (`BlastpDatabase::open_held` and its siblings) opens through [`HeldDatabase::open`], with its
//! own opening (`open_restricted`) as the closure, and the search gives the database back at its
//! end ([`HeldDatabase::give_back`]).
//!
//! # Reuse proof
//!
//! A held database, at a later search, equals a fresh opening in every value the search reads:
//!
//! - its opened [`SeqDb`] gets the search state of its opening back ([`SeqDb::begin_search`]; the
//!   proof of its fields is `seqdb::held`'s);
//! - its taxonomy run (the run's taxonomy reads, their records and posts, what `after_calls` and
//!   `keeping_scope` set) is made again as a fresh opening makes it, with the opening's prefix of
//!   the posts ([`TaxdbRun::begin_search`]);
//! - its name is the opening's: one run searches one `-db` with one application;
//! - its answers of the reads at the formatter (`common::database::FormatterReads`) are database
//!   data that every read gives again: the check of the Seq-ids and the statistics. An error is
//!   not kept, so a later search meets it again;
//! - the program's own fields are proved, and made again where a search writes them, at
//!   [`SearchDatabase::begin_own_fields`], whose exhaustive pattern does not build when a field is
//!   added until it is put there;
//! - the opening's writes (the list's and the alias files' warnings) are written again where the
//!   later search would open the database (`report::archive::DiagnosticWrites::write_again`).

use anyhow::Result;

use super::database::{names_total_length, open_for_total, OpenedDatabase, TaxdbRun};
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::report::archive::{ArchiveHandle, DiagnosticWrites, RunDiagnostics};
use crate::seqdb::held::SearchState;
use crate::seqdb::{SeqDb, SeqType};

/// The database type of a program (`BlastpDatabase` and its siblings), as [`HeldDatabase`] holds
/// it from search to search.
pub(crate) trait SearchDatabase {
    /// The type of the sequences that the program's `-db` holds.
    const SEQTYPE: SeqType;

    /// The opened database.
    fn db(&self) -> &SeqDb;

    /// The opened database, whose search state a later search starts again.
    fn db_mut(&mut self) -> &mut SeqDb;

    /// The `-db` value as NCBI keeps it.
    fn db_name(&self) -> &[u8];

    /// The taxonomy database of the run, which a later search starts again.
    fn taxdb_mut(&mut self) -> &mut TaxdbRun;

    /// Makes the fields of the program's own that a search writes again, as a fresh opening makes
    /// them, before a later search (not `db` and `taxdb`, which [`HeldDatabase::open`] starts
    /// again). It names every field of the type (an exhaustive pattern); its doc proves the
    /// program's own (module doc).
    fn begin_own_fields(&mut self);
}

/// The database of a run of type `D` (module doc): opened by the run's first search and read by
/// each later one ([`HeldDatabase::open`]), and the total length that the mixer of BLASTN's
/// application reads for its first batch size, read once per run ([`HeldDatabase::total_length`]).
pub(crate) struct HeldDatabase<D> {
    opened: Option<Opened<D>>,
    /// The opening made before the run's first search, for the mixer's size (`open_for_total`) or
    /// for a check of the alias files' counts ([`HeldDatabase::hand_opening`]), which that search
    /// takes ([`HeldDatabase::open`]), its error too.
    sized: Option<OpenedDatabase>,
    /// The total length of the mixer's first size ([`HeldDatabase::total_length`]), once read: the
    /// name records' sum (`names_total_length`: each name opened alone, without the list), the
    /// same for every search of the run.
    total: Option<i64>,
}

/// The held database and what a later search starts from ([`HeldDatabase`]).
struct Opened<D> {
    /// `None` while a search reads it ([`HeldDatabase::open`], [`HeldDatabase::give_back`]), and
    /// after a search whose opening failed after the open (the next search opens the database
    /// again).
    database: Option<D>,
    /// The database's search state right after its opening ([`SeqDb::search_state`]).
    state: SearchState,
    /// The opening's writes, which each later search writes again where it would open it.
    writes: DiagnosticWrites,
}

// By hand: a derived one would ask for `D: Default`.
impl<D> Default for HeldDatabase<D> {
    fn default() -> Self {
        Self {
            opened: None,
            sized: None,
            total: None,
        }
    }
}

impl<D: SearchDatabase> HeldDatabase<D> {
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:213-219
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_db_adapter.cpp:125-148
    /// The database `name` of a search: the one opened by an earlier search of the run, as a fresh
    /// opening (module doc), with the opening's writes written again to `stream` (as messages of
    /// the archive `archive`) where this search opens it; else the one that `fresh` opens, the
    /// program's opening, kept for the later searches. `fresh` gets the diagnostics of the opening
    /// and the opening made before the search, where there is one. NCBI's application makes one
    /// `CLocalDbAdapter` of one `CSeqDB` for its run, which every query batch's search reads (its
    /// sequence source, `m_SeqSrc`, made once).
    pub(crate) fn open(
        &mut self,
        name: &[u8],
        stream: &mut dyn std::io::Write,
        archive: Option<&ArchiveHandle>,
        fresh: impl FnOnce(&mut RunDiagnostics<'_>, Option<OpenedDatabase>) -> Result<D>,
    ) -> Result<D> {
        if let Some(opened) = self.opened.as_mut() {
            if let Some(mut database) = opened.database.take() {
                // One run searches one `-db` (`api::held`).
                debug_assert!(database.db_name() == name, "a held database of another -db");
                database.db_mut().begin_search(&opened.state);
                database.taxdb_mut().begin_search();
                database.begin_own_fields();
                opened
                    .writes
                    .write_again(&mut RunDiagnostics::new(stream, archive))?;
                return Ok(database);
            }
        }
        let mut writes = DiagnosticWrites::default();
        let database = fresh(
            &mut RunDiagnostics::keeping(stream, archive, &mut writes),
            self.sized.take(),
        )?;
        self.opened = Some(Opened {
            state: database.db().search_state(),
            writes,
            database: None,
        });
        Ok(database)
    }

    /// Takes the database back after its search ([`HeldDatabase::open`]), for the run's later
    /// searches.
    pub(crate) fn give_back(&mut self, database: D) {
        if let Some(opened) = self.opened.as_mut() {
            opened.database = Some(database);
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:261-272
    /// The total length of the database `name` that the mixer of BLASTN's application reads for
    /// its first batch size (`names_total_length`; `masks`: the search has a database mask), of a
    /// BLASTN search and of a TBLASTX strategy that the application runs, once per run: from the
    /// held database where a search opened it, else from the opening handed to the next search
    /// ([`HeldDatabase::hand_opening`]), else from an opening made for it (`open_for_total`),
    /// which the run's first search takes ([`HeldDatabase::open`]).
    pub(crate) fn total_length(
        &mut self,
        name: &[u8],
        settings: &ApplicationSettings,
        masks: bool,
    ) -> i64 {
        if let Some(total) = self.total {
            return total;
        }
        let total = match (self.held(), &self.sized) {
            (Some(database), _) => names_total_length(database.db(), name, masks),
            // An opening handed to the next search: its total, as `open_for_total` reads it of its
            // own opening (0 where it failed).
            (None, Some(opened)) => opened
                .as_ref()
                .map_or(0, |db| names_total_length(db, name, masks)),
            (None, None) => {
                let (total, opened) = open_for_total(name, D::SEQTYPE, settings, masks);
                self.sized = Some(opened);
                total
            }
        };
        self.total = Some(total);
        total
    }

    /// Whether a search of the run opened the database and gave it back
    /// ([`HeldDatabase::give_back`]), so the next search reads it.
    pub(crate) fn holds_database(&self) -> bool {
        self.held().is_some()
    }

    /// Hands `opened`, an opening of the database made before the search (`-filtering_db`'s check
    /// of the alias files' counts, `blastn`'s `repeat_search_hits`), to the next search, which
    /// takes it as it takes the opening of the mixer's size ([`HeldDatabase::open`]).
    pub(crate) fn hand_opening(&mut self, opened: OpenedDatabase) {
        debug_assert!(!self.holds_database(), "a held database opened again");
        self.sized = Some(opened);
    }

    /// The database that the next search reads, where a search opened it and gave it back.
    fn held(&self) -> Option<&D> {
        self.opened
            .as_ref()
            .and_then(|opened| opened.database.as_ref())
    }
}
