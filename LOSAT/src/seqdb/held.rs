//! What a search changes in an opened database (line LIB-SESSION, PR A: `Held`), so that a later
//! search of the same database object reads it as a fresh opening.
//!
//! A library call opens its database once and every search of the call (each format group,
//! each format's run alone, each batch of `api::run_batches`) reads that one object, as
//! NCBI's application opens one `CSeqDB` for its run and every query batch reads it. (After a search
//! refused right after its opening, before it starts, the next one can open it again.)
//!
//! # Reuse proof
//!
//! A held [`SeqDb`], after a search, equals a fresh opening in every value a later search reads.
//! Each field of `SeqDb` is one of two kinds, and [`SeqDb::search_state`] names every field
//! (an exhaustive pattern: a new field does not build until it is put in one kind; so do
//! `Volume::search_state` and `SeqDb::utf8_run_state` for the fields of `Volume` and `Utf8Post`):
//!
//! - Database data: written by the opening and the restriction (`open_tree`,
//!   `common::database::open_search_database`, `common::database::restrict_database`) from the
//!   database's files and the search's options (the `-db` name, its lists and masks, which a
//!   held database's searches share: one `Search`), and never by a search; or read from the
//!   files at first use and the same for every later read (`lookup_files`, `lookup_isams`,
//!   `mask_algorithms`, `included_length`, `parsed_seqids`, `taxdb`, the volumes' lazily opened
//!   files): `seqtype`, `volumes`, `volume_ranges`, `num_oids`, `title`, `date`, `num_seqs`,
//!   `counts`, `stats_num_seqs`, `stats_total_length`, `printed_num_seqs`, `printed_total_length`,
//!   `volume_set_length`, `included_length`, `alias_totals`, `all_bits_shape`, `list_applied`,
//!   `alias_scanned`, `alias_range`, `oid_list_error`, `oid_list_fails_scan`, `listed_tree`,
//!   `unlisted_oid_list_error`, `search_reads_meet_oid_list`, `alias_cerr`, `filter`,
//!   `search_path`, `positive_list`, `list_taxids`, `list_gis`, `lookup_files`, `lookup_isams`,
//!   `mask_algorithms`, `parsed_seqids` (the answer of the check of the Seq-ids; an error is not
//!   kept), `taxdb` (the taxonomy database's files, whose texts of opening are not taken there: they
//!   are each run's, `common::database::TaxdbRun`). The records of the `-db` names (`name_records`,
//!   `names_read`) too: each name opened alone without the list, once for the call's one `-db` value
//!   and masks; a later search's read of them gives the first read's lines and errors again
//!   without opening the names (`SeqDb::read_name_records`), and a read that failed kept nothing.
//!   `opened_names`, what the opening of a `-db` list read of each name, is taken by the first read
//!   of those records (the room for the files counts from it before that, at the opening): where
//!   that read failed, the next one resolves the names and reads their files again, as a fresh
//!   opening's.
//! - Search state ([`SearchState`]): written while a search runs, read by the same search later
//!   (message-once flags of NCBI's run, the models of its caches, the lines of the formatter's
//!   opening of the names), or set by each search for itself (`reports_show_gis`,
//!   `reads_tax_names`, `mt_stop_at_negative`, `formatter_keeps_scope`). One is a mark of each
//!   volume: whether a read of its headers failed (`Volume::header_read_failed`), by which the
//!   writer of a failed search knows that NCBI had built its OID list. Their values right after the
//!   opening are taken once ([`SeqDb::search_state`]) and given back before each later search
//!   ([`SeqDb::begin_search`]), so each search starts from the opening's values. A later query
//!   batch of the run of the searches before (`api::run_batches`) differs on purpose: NCBI's
//!   process reads all its batches through one `CSeqDB`, so what a batch posted or read stays (the
//!   warning of a UTF8String title, 803.10, once per process; the caches of header records and of
//!   released blobs, which decide the title posts, 803.7; the lines of the alias files' id lists,
//!   once per build of the OID list), and only what each search sets for itself starts again.
//!
//! The opening's own writes (the list's and the alias files' warnings and `cerr` lines) are
//! kept with their kinds and written again where a later search would open the database
//! (`report::archive::DiagnosticWrites::write_again`), so every search's diagnostics and
//! archive messages are a fresh opening's. The opening writes nowhere else: the database reader
//! and the opening (`common::database::open_search_database`, `restrict_database`) write no
//! standard error of their own and post only through the run's `RunDiagnostics` (its `post` and
//! `cerr`). Its posts are written in the state of the call's diagnostic stream at the opening
//! (`ncbi_exception::main_diag_failbit`), which only a psiblast or tblastn `-in_pssm` search fails,
//! after its opening (`psiblast_stop_at_pssm_query`): a later search of the call writes them as
//! the command line's run of its formats alone writes them, whole.
//!
//! What a search reads lazily from the database is database data too: a volume's sequence,
//! header and column files (`Volume::seq`, `hdr`, `columns`: the files' bytes, opened at first
//! use; a failed open is tried again, not kept), the ISAM and LMDB lookups and the masks' files
//! (`lookup_files`, `lookup_isams`, `mask_algorithms`; the lookups' caches of one read are the
//! reader's, not the database's). BLASTP's blocks of queries (LOSAT_X_BPQBLOCK) hand the search
//! state on from block to block within one search, and a return to a block's start or to the
//! search's (`SeqDb::restore_reads`, `SeqDb::restart_run`) goes back to what this search began with,
//! a later batch's too. The answers of the reads at the formatter (`common::database::FormatterReads`: whether
//! the database has parsed Seq-ids, its statistics) are kept by the program's database type and are
//! the same for every search; an error is not kept, so a later search meets it again.

use super::SeqDb;
use std::sync::atomic::Ordering::Relaxed;

/// The values of a [`SeqDb`]'s search state (module doc) right after its opening.
pub(crate) struct SearchState {
    oid_list_set_up: u8,
    /// The volumes a read of whose headers had failed (`Volume::header_read_failed`).
    failed_header_volumes: Vec<usize>,
    alias_cerr_taken: bool,
    name_cerr: Vec<Vec<u8>>,
    reports_show_gis: bool,
    reads_tax_names: bool,
    utf8_run: super::Utf8RunState,
    scope_utf8: bool,
    scope_utf8_held: bool,
    mt_stop_at_negative: bool,
    replaced_titles: bool,
    other_given: bool,
    formatter_keeps_scope: bool,
}

impl SeqDb {
    /// The search state of the database as it is now (module doc): taken right after the
    /// opening, which is what each later search starts from (`begin_search`).
    pub(crate) fn search_state(&self) -> SearchState {
        // Every field, so that a field added to `SeqDb` is put in one kind before it builds.
        let SeqDb {
            seqtype: _,
            volumes,
            volume_ranges: _,
            num_oids: _,
            title: _,
            date: _,
            num_seqs: _,
            counts: _,
            stats_num_seqs: _,
            stats_total_length: _,
            printed_num_seqs: _,
            printed_total_length: _,
            volume_set_length: _,
            included_length: _,
            parsed_seqids: _,
            alias_totals: _,
            all_bits_shape: _,
            oid_list_set_up,
            list_applied: _,
            alias_scanned: _,
            alias_range: _,
            oid_list_error: _,
            oid_list_fails_scan: _,
            listed_tree: _,
            unlisted_oid_list_error: _,
            search_reads_meet_oid_list: _,
            alias_cerr: _,
            alias_cerr_taken,
            name_cerr,
            filter: _,
            search_path: _,
            taxdb: _,
            reports_show_gis,
            reads_tax_names,
            positive_list: _,
            list_taxids: _,
            list_gis: _,
            name_records: _,
            names_read: _,
            opened_names: _,
            lookup_files: _,
            lookup_isams: _,
            mask_algorithms: _,
            // Read by `SeqDb::utf8_run_state`; the answers that posted are none yet.
            utf8_post: _,
            scope_utf8_ended: _,
            scope_utf8,
            scope_utf8_held,
            mt_stop_at_negative,
            replaced_titles,
            other_given,
            version_reads,
            title_caches,
            formatter_keeps_scope,
        } = self;
        // The models of NCBI's caches are made by a search's reads of a reported title
        // (`SeqDb::note_replaced_title`) or its batches' loads (`SeqDb::prefetch_blobs`) only, and
        // the versions that the lookups compared are noted by its reported subjects
        // (`SeqDb::note_version_reads`), never by the opening.
        debug_assert!(title_caches
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .is_none());
        debug_assert!(version_reads
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .is_empty());
        SearchState {
            oid_list_set_up: oid_list_set_up.bits(),
            failed_header_volumes: (volumes.iter().enumerate())
                .filter(|(_, volume)| volume.header_read_failed())
                .map(|(at, _)| at)
                .collect(),
            alias_cerr_taken: alias_cerr_taken.load(Relaxed),
            name_cerr: name_cerr
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner)
                .clone(),
            reports_show_gis: *reports_show_gis,
            reads_tax_names: *reads_tax_names,
            utf8_run: self.utf8_run_state(),
            scope_utf8: scope_utf8.load(Relaxed),
            scope_utf8_held: scope_utf8_held.load(Relaxed),
            mt_stop_at_negative: *mt_stop_at_negative,
            replaced_titles: replaced_titles.load(Relaxed),
            other_given: other_given.load(Relaxed),
            formatter_keeps_scope: *formatter_keeps_scope,
        }
    }

    // NCBI reference (598d8ae6): c++/include/corelib/ncbidiag.hpp:617-622
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1979-1988
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262
    /// Starts a later search of the held database (module doc), with the search state `state` taken
    /// right after the opening (`search_state`). `later_batch`: the search is a later query batch
    /// of the run of the searches before, which keeps what they posted and read
    /// (`common::database::TaxdbRun::begin_search`, the same rule for the taxonomy database). Else
    /// it stands for a run of its own (another format's), and gets every value of `state` back.
    /// A later batch is one query batch, so it never searches batches before it again
    /// (`SeqDb::restart_utf8_loads`, `SeqDb::restart_header_reads`).
    pub(crate) fn begin_search(&mut self, state: &SearchState, later_batch: bool) {
        #[cfg(test)]
        HELD_SEARCHES.fetch_add(1, Relaxed);
        // Every field, so that a new one is decided here.
        let SearchState {
            oid_list_set_up,
            failed_header_volumes,
            alias_cerr_taken,
            name_cerr,
            reports_show_gis,
            reads_tax_names,
            utf8_run,
            scope_utf8,
            scope_utf8_held,
            mt_stop_at_negative,
            replaced_titles,
            other_given,
            formatter_keeps_scope,
        } = state;
        // What each search sets for itself.
        self.reports_show_gis = *reports_show_gis;
        self.reads_tax_names = *reads_tax_names;
        self.mt_stop_at_negative = *mt_stop_at_negative;
        self.formatter_keeps_scope = *formatter_keeps_scope;
        // The lines of the formatter's opening of the names, which its read makes again
        // (`SeqDb::read_name_records`).
        self.name_cerr
            .get_mut()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .clone_from(name_cerr);
        if later_batch {
            return;
        }
        self.oid_list_set_up.restore(*oid_list_set_up);
        for (at, volume) in self.volumes.iter_mut().enumerate() {
            *volume.search_state() = failed_header_volumes.contains(&at);
        }
        self.alias_cerr_taken.store(*alias_cerr_taken, Relaxed);
        // The answers whose runs posted the warning are none (`SeqDb::restart_utf8_loads`), as after
        // the opening; then the opening's own state of it.
        self.restart_utf8_loads();
        self.swap_utf8_run(&mut { *utf8_run });
        self.scope_utf8.store(*scope_utf8, Relaxed);
        self.scope_utf8_held.store(*scope_utf8_held, Relaxed);
        self.replaced_titles.store(*replaced_titles, Relaxed);
        *self
            .title_caches
            .get_mut()
            .unwrap_or_else(std::sync::PoisonError::into_inner) = None;
        self.other_given.store(*other_given, Relaxed);
        self.version_reads
            .get_mut()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .clear();
    }
}

/// The later searches of a held database in this process (`SeqDb::begin_search`), which with the
/// openings (`common::database::SEARCH_OPENINGS`) count a call's searches in a test's child
/// process of its own: each search opens its database or reads the held one.
#[cfg(test)]
pub(crate) static HELD_SEARCHES: std::sync::atomic::AtomicUsize =
    std::sync::atomic::AtomicUsize::new(0);
