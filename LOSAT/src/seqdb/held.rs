//! What a search changes in an opened database (line LIB-SESSION, PR A: `Held`), so that a later
//! search of the same database object reads it as a fresh opening.
//!
//! A library call opens its database once and every search of the call (each format group,
//! each archive's search alone, each batch of `api::run_batches`) reads that one object, as
//! NCBI's application opens one `CSeqDB` for its run and every query batch reads it.
//!
//! # Reuse proof
//!
//! A held [`SeqDb`], after a search, equals a fresh opening in every value a later search reads.
//! Each field of `SeqDb` is one of two kinds, and [`SeqDb::search_state`] names every field
//! (an exhaustive pattern: a new field does not build until it is put in one kind):
//!
//! - Database data: written by the opening and the restriction (`open_tree`,
//!   `common::database::open_search_database`, `common::database::restrict_database`) from the
//!   database's files and the search's options (the `-db` name, its lists and masks, which a
//!   held database's searches share: one `Search`), and never by a search; or read from the
//!   files at first use and the same for every later read (`lookup_files`, `lookup_isams`,
//!   `mask_algorithms`, `included_length`, the volumes' lazily opened files): `seqtype`,
//!   `volumes`, `volume_ranges`, `num_oids`, `title`, `date`, `num_seqs`, `counts`,
//!   `stats_num_seqs`, `stats_total_length`, `printed_num_seqs`, `printed_total_length`,
//!   `volume_set_length`, `included_length`, `alias_totals`, `all_bits_shape`, `list_applied`,
//!   `alias_scanned`, `alias_range`, `oid_list_error`, `oid_list_fails_scan`, `listed_tree`,
//!   `unlisted_oid_list_error`, `search_reads_meet_oid_list`, `alias_cerr`, `filter`,
//!   `search_path`, `positive_list`, `list_taxids`, `list_gis`, `lookup_files`, `lookup_isams`,
//!   `mask_algorithms`.
//! - Search state ([`SearchState`]): written while a search runs, read by the same search
//!   later (message-once flags of NCBI's run, the models of its caches, the formatter's name
//!   records and their lines), or set by each search for itself (`reports_show_gis`,
//!   `mt_stop_at_negative`, `formatter_keeps_scope`). Their values right after the opening are
//!   taken once ([`SeqDb::search_state`]) and given back before each later search
//!   ([`SeqDb::begin_search`]), so each search starts from the opening's values.
//!   `name_records` and `names_read` are read again by a later search when the opening had not
//!   read them (their lines and warnings come again, `name_cerr`).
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
//! reader's, not the database's). BLASTP's block checks of the titles (LOSAT_X_BPQBLOCK,
//! `x_titles_allow_blocks` and its siblings) read the database again for each search and keep
//! nothing; what their reads note (the UTF-8 posts, the title caches' models) is search state
//! above. The answers of the reads at the formatter (`common::database::FormatterReads`: whether
//! the database has parsed Seq-ids, its statistics) are kept by the program's held type and are
//! the same for every search; an error is not kept, so a later search meets it again.

use super::SeqDb;
use std::sync::atomic::Ordering::Relaxed;

/// The values of a [`SeqDb`]'s search state (module doc) right after its opening.
pub(crate) struct SearchState {
    oid_list_set_up: bool,
    alias_cerr_taken: bool,
    name_cerr: Vec<Vec<u8>>,
    names_read: bool,
    reports_show_gis: bool,
    utf8_posted: bool,
    scope_utf8: bool,
    scope_utf8_ended: bool,
    utf8_claimed: u8,
    utf8_archive_posted: bool,
    scope_utf8_held: bool,
    mt_stop_at_negative: bool,
    replaced_titles: bool,
    unmodelled_prefetch: bool,
    formatter_keeps_scope: bool,
}

impl SeqDb {
    /// The search state of the database as it is now (module doc): taken right after the
    /// opening, which is what each later search starts from (`begin_search`).
    pub(crate) fn search_state(&self) -> SearchState {
        // Every field, so that a field added to `SeqDb` is put in one kind before it builds.
        let SeqDb {
            seqtype: _,
            volumes: _,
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
            #[cfg(any(test, feature = "parallel"))]
                included_length: _,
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
            reports_show_gis,
            positive_list: _,
            list_taxids: _,
            list_gis: _,
            name_records: _,
            names_read,
            lookup_files: _,
            lookup_isams: _,
            mask_algorithms: _,
            utf8_posted,
            scope_utf8,
            scope_utf8_ended,
            utf8_claimed,
            utf8_archive_posted,
            scope_utf8_held,
            mt_stop_at_negative,
            replaced_titles,
            title_caches,
            unmodelled_prefetch,
            formatter_keeps_scope,
        } = self;
        // The models of NCBI's header caches are made by a search's reads of a reported title
        // only (`SeqDb::note_replaced_title`), never by the opening.
        debug_assert!(title_caches
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .is_none());
        SearchState {
            oid_list_set_up: oid_list_set_up.load(Relaxed),
            alias_cerr_taken: alias_cerr_taken.load(Relaxed),
            name_cerr: name_cerr
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner)
                .clone(),
            names_read: names_read.get().is_some(),
            reports_show_gis: *reports_show_gis,
            utf8_posted: utf8_posted.load(Relaxed),
            scope_utf8: scope_utf8.load(Relaxed),
            scope_utf8_ended: scope_utf8_ended.load(Relaxed),
            utf8_claimed: utf8_claimed.load(Relaxed),
            utf8_archive_posted: utf8_archive_posted.load(Relaxed),
            scope_utf8_held: scope_utf8_held.load(Relaxed),
            mt_stop_at_negative: *mt_stop_at_negative,
            replaced_titles: replaced_titles.load(Relaxed),
            unmodelled_prefetch: unmodelled_prefetch.load(Relaxed),
            formatter_keeps_scope: *formatter_keeps_scope,
        }
    }

    /// Gives the search state back its values of `state` (taken right after the opening,
    /// `search_state`) before a later search of the held database (module doc).
    pub(crate) fn begin_search(&mut self, state: &SearchState) {
        #[cfg(test)]
        HELD_SEARCHES.fetch_add(1, Relaxed);
        self.oid_list_set_up.store(state.oid_list_set_up, Relaxed);
        self.alias_cerr_taken.store(state.alias_cerr_taken, Relaxed);
        *self
            .name_cerr
            .get_mut()
            .unwrap_or_else(std::sync::PoisonError::into_inner) = state.name_cerr.clone();
        if !state.names_read {
            self.name_records = std::sync::OnceLock::new();
            self.names_read = std::sync::OnceLock::new();
        }
        self.reports_show_gis = state.reports_show_gis;
        self.utf8_posted.store(state.utf8_posted, Relaxed);
        self.scope_utf8.store(state.scope_utf8, Relaxed);
        self.scope_utf8_ended.store(state.scope_utf8_ended, Relaxed);
        self.utf8_claimed.store(state.utf8_claimed, Relaxed);
        self.utf8_archive_posted
            .store(state.utf8_archive_posted, Relaxed);
        self.scope_utf8_held.store(state.scope_utf8_held, Relaxed);
        self.mt_stop_at_negative = state.mt_stop_at_negative;
        self.replaced_titles.store(state.replaced_titles, Relaxed);
        *self
            .title_caches
            .get_mut()
            .unwrap_or_else(std::sync::PoisonError::into_inner) = None;
        self.unmodelled_prefetch
            .store(state.unmodelled_prefetch, Relaxed);
        self.formatter_keeps_scope = state.formatter_keeps_scope;
    }
}

/// The later searches of a held database in this process (`SeqDb::begin_search`), which with the
/// openings (`common::database::SEARCH_OPENINGS`) count a call's searches in a test's child
/// process of its own: each search opens its database or reads the held one.
#[cfg(test)]
pub(crate) static HELD_SEARCHES: std::sync::atomic::AtomicUsize =
    std::sync::atomic::AtomicUsize::new(0);
