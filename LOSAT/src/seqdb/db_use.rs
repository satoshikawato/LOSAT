//! What a run can open of a database's files, by its program, its options and the database's own
//! alias files (line WQA D26), and of the taxonomy files found beside them on the search path
//! (line WQA D35).
//!
//! No NCBI counterpart: `-logfile` must not name a file that the run reads
//! ([`SeqDb::read_paths`](super::SeqDb::read_paths), [`taxdb::read_paths`](super::taxdb::read_paths)),
//! and which of a database's files a run can open depends on what it is asked to do and on what
//! the database holds. A search opens the sequence, header and index files, and the id indexes of
//! each volume (the string index, the GI index and the trace-id index), where it looks its hits
//! and its id lists up: which of them it opens depends on the ids that the database holds, which
//! the check does not read, so all of them are counted. The LMDB lookup files of a version 5 volume are counted with an option or an alias
//! file's list that asks for their kind, the masks with a mask option, the RPS files for the RPS
//! searches and `blastdbcheck -cdd_delta`. A tool that reads the sequences in OID order
//! (dustmasker, segmasker, windowmasker, makembindex) opens no more than the sequence, header and
//! index files and the id indexes that the database's alias files' lists ask for, and
//! makeblastdb's copy of a database adds its masks. A name that the run cannot open is not a file
//! it reads, so it is not refused (it is the run's log).
//!
//! The taxonomy files are looked for along the search path, the working directory first: NCBI's
//! taxonomy name database (`taxdb.bti`, then the `taxdb.btd` beside the one found) by every run
//! whose reading of a database looks taxonomy names up (a search, a tool that writes or checks
//! definition lines) and by a search whose report looks every taxid up without one, and
//! `taxonomy4blast.sqlite3` by a run that widens the taxonomy filter of its own options to the
//! taxids below (WQA DECISIONS 62: the files that the native open trace shows the run checking or
//! opening).

use super::id_list::IdListKind;

/// What a run can open of the files of a database (see the module).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct DbUse {
    /// The string index of a version 4 volume (`.nsi`/`.nsd`): a search's lookups, a string id
    /// of an id list.
    string_index: bool,
    /// The GI index (`.nni`/`.nnd`): a search's lookups of the hits of a database with GIs, a GI
    /// list.
    gi_index: bool,
    /// The trace-id index (`.nti`/`.ntd`): a search's lookups of a database with trace ids, a
    /// trace-id list.
    trace_index: bool,
    /// The IPG index (`.npi`/`.npd`): `-ipglist` or `-negative_ipglist`.
    ipg_index: bool,
    /// The LMDB file of the sequence ids of a version 5 volume that a negative seqid list reads
    /// (`.nos`): `-seqidlist` or `-negative_seqidlist`, an alias file's `SEQIDLIST`.
    seqid_lmdb: bool,
    /// The LMDB files of the taxonomy ids of a version 5 volume (`.not`, `.ntf`, `.nto`):
    /// `-taxids`, `-negative_taxids`, `-taxidlist`, `-negative_taxidlist`, an alias file's
    /// `TAXIDLIST`.
    taxid_lmdb: bool,
    /// The run's own `-taxids`, `-negative_taxids`, `-taxidlist` or `-negative_taxidlist`: a
    /// taxonomy filter that the run widens to the taxids below with `taxonomy4blast.sqlite3`
    /// unless `-no_taxid_expansion`. Not an alias file's `TAXIDLIST`, nor the taxids of an
    /// imported strategy (`-no_taxid_expansion` ones, `report::archive::read::import`) or of an
    /// archive: the native open trace shows no run looking the file up for them.
    taxid_filter: bool,
    /// The run is asked for a database mask (`-db_soft_mask`, `-db_hard_mask`, an imported
    /// search strategy, which may hold either, or makembindex's `-db_mask`), or copies the
    /// database's masks (makeblastdb's `-input_type blastdb`): the column files of the volumes,
    /// their GI index and the GI-mask files.
    masks: bool,
    /// The run is an RPS search, or `blastdbcheck -cdd_delta`: the four RPS files of each volume.
    rps: bool,
    /// `blastdbcheck -cdd_delta`: the two files of the CDD delta search of each volume
    /// (`.wcounts`, `.obsr`) besides the RPS files.
    cdd_delta: bool,
    /// The run is a tool that is not a search and looks the database up by its options
    /// (`blastdbcmd`, `blastdb_aliastool`, `blastdbcheck`, `blast_formatter`, ...): every file of
    /// the database that a tool of its kind may open, whatever its options say.
    tool: bool,
    /// Reading the database looks for NCBI's taxonomy name database whatever the run's options
    /// say (the native open trace): a search's subjects (`-db`, BLASTN's `-filtering_db`, a
    /// strategy's database; `SeqDb::taxdb_found`, whatever its report), a tool that reads the
    /// sequences in OID order (their definition lines), `blastdbcmd` and `blastdbcheck`; not
    /// `deltablast`'s domain database, makeblastdb's copy, `blastdb_aliastool` nor
    /// `blast_formatter`'s formats 8, 9, 11 and 12.
    taxonomy: bool,
    /// The run looks NCBI's taxonomy name database up even without a database: a report of the
    /// search looks every taxid of its subjects up, those of `-subject` too (the plural names and
    /// the organism report, `TabularSpec::looks_up_every_taxid`).
    looks_up_taxonomy: bool,
    /// `-no_taxid_expansion`: a taxonomy filter keeps its own taxids, and the run does not look
    /// for `taxonomy4blast.sqlite3`.
    no_taxid_expansion: bool,
}

impl DbUse {
    /// The use of a tool that is not a search and looks the database up by its options: the
    /// database's files that any such tool opens.
    pub(crate) const TOOL: Self = Self {
        string_index: true,
        gi_index: true,
        trace_index: true,
        ipg_index: true,
        seqid_lmdb: true,
        taxid_lmdb: true,
        masks: true,
        rps: false,
        cdd_delta: false,
        tool: true,
        taxonomy: true,
        looks_up_taxonomy: false,
        no_taxid_expansion: false,
        taxid_filter: false,
    };

    /// The use of a tool that reads every sequence and its definition line in OID order
    /// (`seqmasks_io::bdb_reader::MaskBdbReader`: dustmasker, segmasker, windowmasker and
    /// makembindex with a database input) before its options and the database's alias files are
    /// read: the alias files and each volume's index, header and sequence files and LMDB file.
    pub(crate) const SEQUENCES: Self = Self {
        string_index: false,
        gi_index: false,
        trace_index: false,
        ipg_index: false,
        seqid_lmdb: false,
        taxid_lmdb: false,
        masks: false,
        rps: false,
        cdd_delta: false,
        tool: false,
        taxonomy: true,
        looks_up_taxonomy: false,
        no_taxid_expansion: false,
        taxid_filter: false,
    };

    /// The use of `deltablast`'s domain database (`-rpsdb`, default `cdd_delta`): a search with
    /// the four RPS files and the two CDD delta files (`.wcounts`, `.obsr`), without `-db`'s
    /// filter or mask options; its domains' names are not looked up in the taxonomy name database.
    pub(crate) const CDD_DELTA_SEARCH: Self = Self {
        string_index: true,
        gi_index: true,
        trace_index: true,
        rps: true,
        cdd_delta: true,
        taxonomy: false,
        ..Self::SEQUENCES
    };

    /// The use of `program` before its options are read: a search opens its sequence, header and
    /// index files and the id indexes, and the RPS files for `rpsblast` and `rpstblastn`; a tool
    /// that reads the sequences in OID order [`DbUse::SEQUENCES`]; makeblastdb, which copies a
    /// database's sequences with their masks (`-input_type blastdb`), those and the masks; any
    /// other tool [`DbUse::TOOL`] (`blastdb_aliastool` without the taxonomy name database).
    pub(crate) fn of_program(program: &str) -> Self {
        let search = Self {
            string_index: true,
            gi_index: true,
            trace_index: true,
            ..Self::SEQUENCES
        };
        match program {
            "blastn" | "blastp" | "blastx" | "tblastn" | "tblastx" | "psiblast" | "deltablast" => {
                search
            }
            "rpsblast" | "rpstblastn" => Self {
                rps: true,
                ..search
            },
            "dustmasker" | "segmasker" | "windowmasker" | "makembindex" => Self::SEQUENCES,
            "makeblastdb" => Self {
                masks: true,
                taxonomy: false,
                ..Self::SEQUENCES
            },
            "blastdb_aliastool" => Self {
                taxonomy: false,
                ..Self::TOOL
            },
            _ => Self::TOOL,
        }
    }

    /// Takes in the option `name` (its canonical name) of the run's arguments, when it was given
    /// a value or is a flag that was given.
    pub(crate) fn note_option(&mut self, name: &str) {
        match name {
            "db_soft_mask" | "db_hard_mask" | "db_mask" => self.masks = true,
            "gilist" | "negative_gilist" => self.note_list(IdListKind::Gi),
            "ipglist" | "negative_ipglist" => self.ipg_index = true,
            "seqidlist" | "negative_seqidlist" => self.note_list(IdListKind::Si),
            "taxids" | "negative_taxids" | "taxidlist" | "negative_taxidlist" => {
                self.note_list(IdListKind::TaxId);
                self.taxid_filter = true;
            }
            // The strategy file may hold any of the options above, and a database.
            "import_search_strategy" => {
                self.masks = true;
                self.ipg_index = true;
                for kind in IdListKind::ALL {
                    self.note_list(kind);
                }
            }
            "cdd_delta" => {
                self.rps = true;
                self.cdd_delta = true;
            }
            "no_taxid_expansion" => self.no_taxid_expansion = true,
            _ => {}
        }
    }

    /// Takes in that a report of the search looks every taxid of its subjects up in NCBI's
    /// taxonomy name database (`TabularSpec::looks_up_every_taxid` of an `-outfmt`).
    pub(crate) fn note_every_taxid(&mut self) {
        self.looks_up_taxonomy = true;
    }

    /// Takes in that the run's report does not look the subjects of its databases up in NCBI's
    /// taxonomy name database (blast_formatter's formats 8, 9, 11 and 12,
    /// `blast_formatter::outfmt_taxonomy`).
    pub(crate) fn note_report_without_taxonomy(&mut self) {
        self.taxonomy = false;
    }

    /// Takes in an id list of `kind` over the database (an option or an alias file's `GILIST`,
    /// `TILIST`, `SEQIDLIST` or `TAXIDLIST`): the files that look its ids up. A seqid list may
    /// hold ids of every kind: the string index, the GI and trace-id indexes and the LMDB file of
    /// the ids.
    pub(super) fn note_list(&mut self, kind: IdListKind) {
        match kind {
            IdListKind::Gi => self.gi_index = true,
            IdListKind::Ti => self.trace_index = true,
            IdListKind::Si => {
                self.string_index = true;
                self.gi_index = true;
                self.trace_index = true;
                self.seqid_lmdb = true;
            }
            IdListKind::TaxId => self.taxid_lmdb = true,
        }
    }

    /// Whether the run can open the GI-mask files of the database's `MASKLIST` and the column
    /// files of its volumes (`column::read_paths`).
    pub(super) fn reads_masks(self) -> bool {
        self.masks
    }

    /// Whether the run can open the file `.<mol><ext>` of a volume (`ext` of
    /// `VOLUME_EXTENSIONS`) or the file `ext` beside a version 5 volume's LMDB file (`ext` of
    /// `LMDB_EXTENSIONS`, `filter::lmdb_file_beside`). The column files `aa`, `ab` and `ac` are
    /// the columns' producer's (`column::read_paths`).
    pub(super) fn reads_extension(self, ext: &str) -> bool {
        match ext {
            // Opened by every run that reads a database: the volume's index, header and sequence
            // files, the alias file, and the LMDB file of a version 5 volume.
            "al" | "in" | "hr" | "sq" | "db" => true,
            "si" | "sd" => self.string_index,
            "ni" | "nd" => self.gi_index,
            "ti" | "td" => self.trace_index,
            "pi" | "pd" => self.ipg_index,
            "os" => self.seqid_lmdb,
            "ot" | "tf" | "to" => self.taxid_lmdb,
            // The GI index of a volume, opened with its GI masks.
            "og" => self.masks,
            "aa" | "ab" | "ac" => false,
            // The hash index, the metadata, the lock files: no search opens them.
            _ => self.tool,
        }
    }

    /// Whether the run can open the four RPS files of a volume (`rps::RPS_SEARCH_EXTENSIONS`).
    pub(super) fn reads_rps(self) -> bool {
        self.rps
    }

    /// Whether the run can open the two files of the CDD delta search of a volume
    /// (`rps::CddFreqsKind::Wcounts`, `Obsr`).
    pub(super) fn reads_cdd_delta(self) -> bool {
        self.cdd_delta
    }

    /// Whether the run can open the metadata file `.<mol>js` of an alias file.
    pub(super) fn reads_alias_metadata(self) -> bool {
        self.tool
    }

    /// Whether reading a database of this use looks for NCBI's taxonomy name database
    /// (`taxonomy`).
    pub(crate) fn database_looks_for_taxonomy(self) -> bool {
        self.taxonomy
    }

    /// Whether the run looks for NCBI's taxonomy name database on its search path
    /// (`taxdb::read_paths`): a run that reads a database whose reading looks for it
    /// (`reads_database`: [`DbUse::database_looks_for_taxonomy`] of one of its databases' uses),
    /// and a search that looks it up without one (`looks_up_taxonomy`).
    pub(crate) fn reads_taxonomy_names(self, reads_database: bool) -> bool {
        reads_database || self.looks_up_taxonomy
    }

    /// Whether the run looks for `taxonomy4blast.sqlite3` on its search path to widen the
    /// taxonomy filter of the database it reads (`reads_database`) to the taxids below
    /// (`blastinput::db_filter`, `blastdbcmd -taxids`): a taxonomy filter of the run's own
    /// options (`taxid_filter`) without `-no_taxid_expansion`.
    pub(crate) fn reads_taxonomy_tree(self, reads_database: bool) -> bool {
        self.reads_taxonomy_names(reads_database) && self.taxid_filter && !self.no_taxid_expansion
    }
}
