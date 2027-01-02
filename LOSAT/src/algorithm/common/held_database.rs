//! The database that the searches of a run share (line LIB-SESSION, PR A: `Held`), one type for
//! the database type of every program ([`HeldDatabase`], [`SearchDatabase`]).
//!
//! A run (the command line's, or one library call, `api::held`) opens its `-db` database at its
//! first search and each later search reads that object. Each program's one open function
//! (`BlastpDatabase::open_held` and its siblings) opens through [`HeldDatabase::open`], with its
//! own opening (`open_restricted`) as the closure, and searches it in
//! [`HeldDatabase::search_opened`], which gives the database back at the search's end.
//!
//! # Reuse proof
//!
//! A held database, at a later search, equals a fresh opening in every value the search reads:
//!
//! - its opened [`SeqDb`] gets the search state of its opening back ([`SeqDb::begin_search`]; the
//!   proof of its fields is `seqdb::held`'s, with what a later query batch of the run keeps);
//! - its taxonomy run keeps what the searches before read of the taxonomy database's files, which
//!   a new run of the same formats would read again to the same answers
//!   ([`TaxdbRun::set_reads_tax_names`] asks them again for a search that looks names up where the
//!   one before did not, or the reverse), and the prefix of the posts. The files are
//!   open once for the held database's searches and their readers (`SeqDb::taxdb`), as in NCBI's
//!   process. The records of the run's lookups and loads, and what `keeping_scope` sets, are
//!   made again as a fresh opening makes them. The texts of opening the files come again where the
//!   search stands for a run of its own, as with a fresh opening. In a later query batch of the run
//!   they do not: there the held database differs from a fresh opening on purpose, as the command
//!   line writes them once ([`TaxdbRun::begin_search`]);
//! - a database that took state of another one of its run (deltablast's domain database takes
//!   `-db`'s) has its own again before it is given back ([`SeqDb::end_sharing`],
//!   [`TaxdbRun::end_sharing`]), so that its next search starts again what is its own alone, and
//!   takes `-db`'s anew;
//! - its name is the opening's: a search of another `-db` value drops what is held and opens its
//!   own ([`HeldDatabase::hold_for`]). One run searches with one application, one list and one
//!   mask;
//! - its answers of the reads at the formatter (`common::database::FormatterReads`) are database
//!   data that every read gives again: the check of the Seq-ids and the statistics. An error is
//!   not kept, so a later search meets it again;
//! - the program's own fields are proved, and made again where a search writes them, at
//!   [`SearchDatabase::begin_own_fields`], whose exhaustive pattern does not build when a field is
//!   added until it is put there;
//! - its files are those of the opening: a run reads them as NCBI's process does, whatever becomes
//!   of their names; a session drops the held databases before a call where a file has changed
//!   (`utils::files_read`);
//! - the opening's writes (the list's and the alias files' warnings) are written again where the
//!   later search would open the database (`report::archive::DiagnosticWrites::write_again`);
//! - the list of the command line (`-seqidlist`, `-taxids` and their siblings) is in the opened
//!   database, which was restricted to it, so a later search reads no list; the writes of its read
//!   come again where the later search would read it ([`HeldDatabase::list`]).

use anyhow::Result;

use super::database::{names_total_length, open_for_total, OpenedDatabase, TaxdbRun};
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::report::archive::{ArchiveHandle, DiagnosticWrites, RunDiagnostics};
use crate::seqdb::held::SearchState;
use crate::seqdb::{DbList, SeqDb, SeqType};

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

    /// The taxonomy run of the database, which [`HeldDatabase::open`] starts for each search.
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
    /// The `-db` value whose database, opening and total the other fields hold
    /// ([`HeldDatabase::hold_for`]).
    name: Vec<u8>,
    opened: Option<Opened<D>>,
    /// The opening made before the run's first search, for the mixer's size (`open_for_total`) or
    /// for a repeat search's check of the alias files' counts ([`HeldDatabase::hand_opening`]),
    /// which that search takes ([`HeldDatabase::open`]), its error too.
    sized: Option<OpenedDatabase>,
    /// The total length of the mixer's first size ([`HeldDatabase::total_length`]), once read: the
    /// name records' sum (`names_total_length`: each name opened alone, without the list), the
    /// same for every search of the run. The 0 of an opening that failed is not kept.
    total: Option<i64>,
    /// The writes of the last read of the run's list ([`HeldDatabase::list`]); `None` before it.
    list_writes: Option<DiagnosticWrites>,
    /// Whether the search has no list of its own because the held database is restricted to it
    /// ([`HeldDatabase::list`]), so that it must not open the database itself.
    list_in_held: bool,
    /// Whether the search only opens the database ([`HeldDatabase::set_only_opens`]).
    only_opens: bool,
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
            name: Vec::new(),
            opened: None,
            sized: None,
            total: None,
            list_writes: None,
            list_in_held: false,
            only_opens: false,
        }
    }
}

impl<D: SearchDatabase> HeldDatabase<D> {
    /// The type of the sequences of the program's `-db`.
    pub(crate) const SEQTYPE: SeqType = D::SEQTYPE;

    /// Drops what is held for another `-db` value than `name`, so that the database `name` is
    /// opened. The searches of one run ask for one name (`api::held`).
    fn hold_for(&mut self, name: &[u8]) {
        if self.name != name {
            *self = Self {
                name: name.to_vec(),
                only_opens: self.only_opens,
                ..Self::default()
            };
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2478-2511
    /// The list of the command line for the database `name` (`None`: no `-db`), which `read` reads
    /// (`DbFilterArgs::resolve`), where the handler of the database arguments reads it. Where an
    /// earlier search of the run opened the database, it is restricted to the list already: nothing
    /// is read, the writes of the read are written again to `stream` (as messages of the archive
    /// `archive`), and the answer is `None`, which [`HeldDatabase::open`] does not look at. NCBI's
    /// application reads its list before it makes the run's one `CSeqDB`, and not again for a
    /// query batch (psiblast's second `SetOptions` of a PHI-BLAST search with rounds reads it once
    /// more: `BlastpArgs::db_handler_writes`).
    pub(crate) fn list(
        &mut self,
        name: Option<&[u8]>,
        stream: &mut dyn std::io::Write,
        archive: Option<&ArchiveHandle>,
        read: impl FnOnce(&mut RunDiagnostics<'_>) -> Result<Option<DbList>>,
    ) -> Result<Option<DbList>> {
        if let Some(name) = name {
            self.hold_for(name);
        }
        self.list_in_held = self.holds_database() && self.list_writes.is_some();
        if let (true, Some(writes)) = (self.list_in_held, &self.list_writes) {
            writes.write_again(&mut RunDiagnostics::new(stream, archive))?;
            return Ok(None);
        }
        let mut writes = DiagnosticWrites::default();
        let list = read(&mut RunDiagnostics::keeping(stream, archive, &mut writes))?;
        self.list_writes = Some(writes);
        Ok(list)
    }

    /// The writes of the read of the run's list ([`HeldDatabase::list`]).
    pub(crate) fn list_writes(&self) -> DiagnosticWrites {
        self.list_writes.clone().unwrap_or_default()
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:213-219
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_db_adapter.cpp:125-148
    /// The database `name` of a search: the one opened by an earlier search of the run, as a fresh
    /// opening (module doc), with the opening's writes written again to `stream` (as messages of
    /// the archive `archive`) where this search opens it; else the one that `fresh` opens, the
    /// program's opening, kept for the later searches. `first_query_ordinal` is the place of the
    /// search's first query in the run: above 0, the search is a later query batch of the run of
    /// the searches before (`api::run_batches`), whose loads no record of this search holds
    /// ([`TaxdbRun::note_calls_before`]) and whose texts of opening the taxonomy database this
    /// search does not write again ([`TaxdbRun::begin_search`]). `fresh` gets the diagnostics of
    /// the opening and the opening made before the search, where there is one. NCBI's application
    /// makes one `CLocalDbAdapter` of one `CSeqDB` for its run, which every query batch's search
    /// reads (its sequence source, `m_SeqSrc`, made once).
    pub(crate) fn open(
        &mut self,
        name: &[u8],
        first_query_ordinal: usize,
        stream: &mut dyn std::io::Write,
        archive: Option<&ArchiveHandle>,
        fresh: impl FnOnce(&mut RunDiagnostics<'_>, Option<OpenedDatabase>) -> Result<D>,
    ) -> Result<D> {
        // Read before `hold_for`, which forgets it for another name.
        let list_in_held = self.list_in_held;
        self.hold_for(name);
        let later_batch = first_query_ordinal > 0;
        if let Some(opened) = self.opened.as_mut() {
            if let Some(mut database) = opened.database.take() {
                debug_assert!(
                    database.db_name() == name,
                    "the program's opening keeps the name it is asked for"
                );
                database.db_mut().begin_search(&opened.state, later_batch);
                let taxdb = database.taxdb_mut();
                taxdb.begin_search(later_batch);
                taxdb.note_calls_before(later_batch);
                database.begin_own_fields();
                opened
                    .writes
                    .write_again(&mut RunDiagnostics::new(stream, archive))?;
                return Ok(database);
            }
        }
        anyhow::ensure!(
            !list_in_held,
            "LOSAT internal error: a search whose list is in the held database opens its own"
        );
        let mut writes = DiagnosticWrites::default();
        let mut database = fresh(
            &mut RunDiagnostics::keeping(stream, archive, &mut writes),
            self.sized.take(),
        )?;
        database.taxdb_mut().note_calls_before(later_batch);
        self.opened = Some(Opened {
            state: database.db().search_state(),
            writes,
            database: None,
        });
        Ok(database)
    }

    // No NCBI counterpart: NCBI's application opens its database for its one run; the opening of a
    // library session (`api::open_session`) is the run of a search up to this point.
    /// Whether the next searches end once their database is open and given back
    /// ([`HeldDatabase::search_opened`]): the opening search of a library session
    /// (`api::open_session`), which alone sets it.
    pub(crate) fn set_only_opens(&mut self, only: bool) {
        self.only_opens = only;
    }

    /// `search` of `database`, which the program's opening gave ([`HeldDatabase::open`]): each
    /// program's one step from its opened database on. The database is given back for the run's
    /// later searches, after an error too: what the search changed in it is given back before the
    /// next, but for a later query batch ([`HeldDatabase::open`]). A session's opening search ends
    /// here, before `search` ([`HeldDatabase::set_only_opens`]).
    pub(crate) fn search_opened(
        &mut self,
        database: D,
        search: impl FnOnce(&D) -> Result<()>,
    ) -> Result<()> {
        let searched = match self.only_opens {
            true => Ok(()),
            false => search(&database),
        };
        self.give_back(database);
        searched
    }

    /// Takes the database back after its search ([`HeldDatabase::search_opened`]), for the run's
    /// later searches. deltablast's domain database comes back where its search ends, without that
    /// function (`blastp::blast_engine::DeltaRun`).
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
        self.hold_for(name);
        if let Some(total) = self.total {
            return total;
        }
        let total = match (self.held(), &self.sized) {
            (Some(database), _) => names_total_length(database.db(), name, masks),
            // An opening handed to the next search: its total, as `open_for_total` reads it of its
            // own opening (0 where it failed).
            (None, Some(Ok(db))) => names_total_length(db, name, masks),
            (None, Some(Err(_))) => return 0,
            (None, None) => {
                let (total, opened) = open_for_total(name, D::SEQTYPE, settings, masks);
                if self.sized.insert(opened).is_err() {
                    return total;
                }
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

    /// Hands `opened`, an opening of the database `name` made before the search (`-filtering_db`'s,
    /// after its check of the alias files' counts, `blastn`'s `repeat_search_hits`), to the next
    /// search of that name, which takes it as it takes the opening of the mixer's size
    /// ([`HeldDatabase::open`]).
    pub(crate) fn hand_opening(&mut self, name: &[u8], opened: OpenedDatabase) {
        self.hold_for(name);
        debug_assert!(!self.holds_database(), "a held database opened again");
        self.sized = Some(opened);
    }

    // No NCBI counterpart: a run of NCBI's application ends with the error of its opening.
    /// Drops the error of an opening made for a search that did not take it (the batches of
    /// `api::run_batches` dropped before their first), which belongs to the run that made it: the
    /// next call of a library session is a run of its own (`api::open_session`).
    pub(crate) fn drop_failed_opening(&mut self) {
        self.sized.take_if(|opened| opened.is_err());
    }

    /// The database that the next search reads, where a search opened it and gave it back.
    fn held(&self) -> Option<&D> {
        self.opened
            .as_ref()
            .and_then(|opened| opened.database.as_ref())
    }
}

#[cfg(test)]
#[path = "held_database_tests.rs"]
mod tests;
