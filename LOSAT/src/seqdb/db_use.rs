//! What a run can open of a database's files, by its program, its options and the database's own
//! alias files (line WQA D26).
//!
//! No NCBI counterpart: `-logfile` must not name a file that the run reads
//! ([`SeqDb::read_paths`](super::SeqDb::read_paths)), and which of a database's files a run can
//! open depends on what it is asked to do and on what the database holds. Every run that opens a
//! database opens its alias files, the index file of each volume and the LMDB file of a version 5
//! volume. A search also opens the sequence and header files, and the id indexes of each volume
//! (the string index, the GI index and the trace-id index) where it looks its hits up: which of
//! them depends on the ids that the database holds, which the check does not read, so each index
//! that the volume has is counted ([`IdLookups::Held`]); an id list or an id that an option names
//! opens its index whether the volume has it or not ([`IdLookups::Asked`]). A version 5 volume
//! keeps its string ids in its LMDB file and opens no string index. The LMDB lookup files of a version 5 volume are
//! counted with an option or an alias file's list that asks for their kind, the masks with a mask
//! option ([`MaskUse`]), the RPS files for the RPS searches (their frequency ratios only with
//! composition-based statistics) and `blastdbcheck -cdd_delta`. A tool that reads the sequences
//! in OID order (dustmasker, segmasker, windowmasker, makembindex) opens no more than the sequence,
//! header and index files and the id indexes that the database's alias files' lists ask for, and
//! makeblastdb's copy of a database adds its masks. The tools that look a database up by their
//! options open what their options ask for, as traced (`blastdbcmd`: its mode and its `-outfmt`,
//! read by its own reader `blastdbcmd::OutputReads`; `blastdb_aliastool`: its id lists;
//! `blastdbcheck`: the sequences and the lookups of their ids; `blast_formatter`: the sequences
//! for the formats that show them, `blast_formatter::reads_subject_sequences`, and what the
//! archive's options ask, `blast_formatter::ArchiveDatabases`); any other tool may open every
//! file. A run that opens no database (`blastdbcmd`'s discovery options, a blast_formatter
//! `-outfmt` that the formatter refuses first) counts none of its files. A name that the run
//! cannot open is not a file it reads, so it is not refused (it is the run's log).

use std::ffi::OsStr;

use super::id_list::IdListKind;
use super::rps::CddFreqsKind;
use super::SeqType;

/// How much of a database's masks a run reads (traced, line WQA D26). The masks of a database
/// whose alias files name GI masks are those (`SeqDb::open_search_in`): its GI-mask files, and the
/// GI of each OID (`.nog`) for the ranges; its volumes' columns are not read. The masks of any
/// other database are its volumes' columns (`column::read_paths`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum MaskUse {
    /// No mask.
    None,
    /// The check of a filtering algorithm's id (`blastdbcmd -mask_sequence_with`): the columns
    /// (a database with GI masks has the ids of its alias files).
    AlgorithmIds,
    /// The filtering algorithms with their descriptions (`blastdbcmd -info`, the filtering
    /// algorithm of a blast_formatter archive): the columns, or the GI-mask files.
    Algorithms,
    /// The masks of the sequences (a search's mask option, `blastdbcmd`'s `%m` and the letters
    /// that `-mask_sequence_with` masks): the columns, or the GI-mask files and the `.nog`.
    Ranges,
    /// The columns, and the GI-mask files and the `.nog` of a database with GI masks:
    /// makeblastdb's copy of a database, which copies its columns too, makembindex's
    /// `-db_mask`, and any other tool.
    Every,
}

impl MaskUse {
    /// The mask files that this use reads of a database with GI masks (`gi_masks`) or without:
    /// `(the volumes' columns, the GI-mask files, the volumes' .nog)`.
    pub(super) fn files(self, gi_masks: bool) -> (bool, bool, bool) {
        match (self, gi_masks) {
            (MaskUse::None, _) => (false, false, false),
            (MaskUse::Every, gi_masks) => (true, gi_masks, gi_masks),
            (_, false) => (true, false, false),
            (MaskUse::AlgorithmIds, true) => (false, false, false),
            (MaskUse::Algorithms, true) => (false, true, false),
            (MaskUse::Ranges, true) => (false, true, true),
        }
    }
}

/// How a run looks ids up in an id index of a volume (the string index, the GI index, the
/// trace-id index; traced, line WQA D26).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum IdLookups {
    /// No lookup.
    None,
    /// The lookups of the ids that the database's own sequences hold (a search's hits,
    /// `blastdbcheck`, blast_formatter's alignments): makeblastdb writes an index for each kind of
    /// id that a volume holds, so the run opens an index that the volume has, and no other. A
    /// trace id that the string index holds is looked up in the trace-id index first.
    Held,
    /// The lookups of an id list (an option's or an alias file's) or of an id that an option
    /// names: the index whether the volume has it or not.
    Asked,
}

/// The program whose options a [`DbUse`] reads, for the options whose meaning differs between
/// programs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Reader {
    /// A search, or a tool that reads the sequences of a database (the maskers, makembindex,
    /// makeblastdb's copy).
    Search,
    /// `blastdbcmd`, with what its options ask for.
    BlastDbCmd(CmdRequest),
    /// `blastdb_aliastool`.
    AliasTool,
    /// `blastdbcheck`.
    BlastDbCheck,
    /// `blast_formatter`.
    BlastFormatter,
    /// Any other tool that is not a search: every file of the database.
    Tool,
}

/// What the options of a `blastdbcmd` run ask for, of which its mode decides
/// ([`DbUse::resolved`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct CmdRequest {
    /// What `-outfmt` reads of each sequence written (the FASTA formatter without it).
    output: crate::blastdbcmd::OutputReads,
    /// `-entry` other than `all`, `-entry_batch`: the lookups of ids.
    entries: bool,
    /// `-ipg`, `-ipg_batch`: the lookups of PIGs.
    pigs: bool,
    /// `-taxids`, `-taxidlist`: the OIDs of taxids.
    taxids: bool,
    /// One of `-entry`, `-entry_batch`, `-ipg`, `-ipg_batch`, `-taxids` and `-taxidlist`: the
    /// retrieval of sequences.
    retrieves: bool,
    /// `-mask_sequence_with`.
    mask_with: bool,
    /// `-info`, `-metadata`, `-tax_info`.
    info: bool,
    metadata: bool,
    tax_info: bool,
    /// One of the discovery options (`-show_blastdb_search_path`, `-list`, `-recursive`,
    /// `-remove_redundant_dbs`, `-list_outfmt`), which `Run` answers before it opens a database
    /// and which exclude `-db` (a usage error then).
    discovery: bool,
    /// `-list`'s lines open each database they list (`-list_outfmt` with a letter that reads it,
    /// `blastdbcmd::list::list_outfmt_opens`; not the default `%f %p`).
    list_opens: bool,
}

impl CmdRequest {
    const NONE: Self = Self {
        output: crate::blastdbcmd::OutputReads::FASTA,
        entries: false,
        pigs: false,
        taxids: false,
        retrieves: false,
        mask_with: false,
        info: false,
        metadata: false,
        tax_info: false,
        discovery: false,
        list_opens: false,
    };

    fn note(&mut self, name: &str, value: Option<&OsStr>) {
        let value = value.map(OsStr::as_encoded_bytes);
        match name {
            "outfmt" => {
                if let Some(value) = value {
                    self.output = crate::blastdbcmd::OutputReads::of_outfmt(value);
                }
            }
            "entry" => {
                self.retrieves = true;
                self.entries |= value != Some(b"all".as_slice());
            }
            "entry_batch" => {
                self.retrieves = true;
                self.entries = true;
            }
            "ipg" | "ipg_batch" => {
                self.retrieves = true;
                self.pigs = true;
            }
            "taxids" | "taxidlist" => {
                self.retrieves = true;
                self.taxids = true;
            }
            "mask_sequence_with" => self.mask_with = true,
            "info" => self.info = true,
            "metadata" => self.metadata = true,
            "tax_info" => self.tax_info = true,
            "list_outfmt" => {
                self.discovery = true;
                self.list_opens = value.is_some_and(crate::blastdbcmd::list_outfmt_opens);
            }
            "show_blastdb_search_path" | "list" | "recursive" | "remove_redundant_dbs" => {
                self.discovery = true
            }
            _ => {}
        }
    }
}

/// What a run can open of the files of a database (see the module).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct DbUse {
    /// The program whose options are read.
    reader: Reader,
    /// The header files of the volumes (`.nhr`): the definition lines.
    headers: bool,
    /// The sequence files of the volumes (`.nsq`): the letters.
    letters: bool,
    /// The lengths of the sequences, which a nucleotide volume reads from its sequence file (a
    /// protein volume from its index file).
    lengths: bool,
    /// Whether the run opens the database at all.
    opens: bool,
    /// The string index of a version 4 volume (`.nsi`/`.nsd`): a search's lookups, a string id
    /// of an id list.
    string_index: IdLookups,
    /// The GI index (`.nni`/`.nnd`): a search's lookups of the hits of a database with GIs, a GI
    /// list.
    gi_index: IdLookups,
    /// The trace-id index (`.nti`/`.ntd`): a search's lookups of a database with trace ids, a
    /// trace-id list.
    trace_index: IdLookups,
    /// The IPG index (`.npi`/`.npd`): `-ipglist` or `-negative_ipglist`, `blastdbcmd -ipg`.
    ipg_index: bool,
    /// The LMDB file of the sequence ids of a version 5 volume that a negative seqid list reads
    /// (`.nos`): `-seqidlist` or `-negative_seqidlist`, an alias file's `SEQIDLIST`.
    seqid_lmdb: bool,
    /// The LMDB files of the taxonomy ids of a version 5 volume: the taxids of the database
    /// (`.ntf`), the OIDs of each (`.nto`) and the taxids of each OID (`.not`). A search's
    /// `-taxids`, `-negative_taxids`, `-taxidlist`, `-negative_taxidlist` and an alias file's
    /// `TAXIDLIST` open all three; `blastdbcmd -taxids`, `blastdb_aliastool -taxidlist` and a
    /// blast_formatter archive's taxid list the first two, `blastdbcmd -tax_info` the first.
    taxids: bool,
    taxid_oids: bool,
    oid_taxids: bool,
    /// The masks that the run reads.
    masks: MaskUse,
    /// The run lists the files of the database (`blastdbcmd -metadata`): every file of each
    /// volume (`VOLUME_EXTENSIONS`, LMDB files but the lock files) and the alias files' metadata.
    listing: bool,
    /// The run is an RPS search, or `blastdbcheck -cdd_delta`: the four RPS files of each volume.
    rps: bool,
    /// The command line's `-comp_based_stats` asks for no composition-based statistics (a value
    /// that `rps_composition_mode` reads as 0), under which `rpsblast` and `rpstblastn` never
    /// open the frequency ratios (`.freq`) of the volumes.
    no_composition_stats: bool,
    /// The run imports a search strategy, which keeps its own composition-based statistics
    /// whatever the command line gives (`import::kept_input`).
    imports_strategy: bool,
    /// `blastdbcheck -cdd_delta`: the two files of the CDD delta search of each volume
    /// (`.wcounts`, `.obsr`) besides the RPS files.
    cdd_delta: bool,
    /// The run is a tool that none of the others is: the lock files of the LMDB files too.
    tool: bool,
}

impl DbUse {
    /// The use of a run that opens the database and reads none of its sequences: the alias
    /// files, and the index file and the LMDB file of each volume.
    const OPENING: Self = Self {
        reader: Reader::Search,
        headers: false,
        letters: false,
        lengths: false,
        opens: true,
        string_index: IdLookups::None,
        gi_index: IdLookups::None,
        trace_index: IdLookups::None,
        ipg_index: false,
        seqid_lmdb: false,
        taxids: false,
        taxid_oids: false,
        oid_taxids: false,
        masks: MaskUse::None,
        listing: false,
        rps: false,
        no_composition_stats: false,
        imports_strategy: false,
        cdd_delta: false,
        tool: false,
    };

    /// The use of a tool that none of [`DbUse::of_program`]'s programs is: every file of the
    /// database that a tool may open, whatever its options say, but the RPS files.
    pub(crate) const TOOL: Self = Self {
        reader: Reader::Tool,
        headers: true,
        letters: true,
        lengths: true,
        string_index: IdLookups::Asked,
        gi_index: IdLookups::Asked,
        trace_index: IdLookups::Asked,
        ipg_index: true,
        seqid_lmdb: true,
        taxids: true,
        taxid_oids: true,
        oid_taxids: true,
        masks: MaskUse::Every,
        listing: true,
        tool: true,
        ..Self::OPENING
    };

    /// The use of a tool that reads every sequence and its definition line in OID order
    /// (`seqmasks_io::bdb_reader::MaskBdbReader`: dustmasker, segmasker, windowmasker and
    /// makembindex with a database input) before its options and the database's alias files are
    /// read: the alias files and each volume's index, header and sequence files and LMDB file.
    pub(crate) const SEQUENCES: Self = Self {
        headers: true,
        letters: true,
        ..Self::OPENING
    };

    /// The use of a search: [`DbUse::SEQUENCES`] and the id indexes of the hits' lookups.
    const SEARCH: Self = Self {
        string_index: IdLookups::Held,
        gi_index: IdLookups::Held,
        trace_index: IdLookups::Held,
        ..Self::SEQUENCES
    };

    /// The use of `deltablast`'s domain database (`-rpsdb`, default `cdd_delta`): a search with
    /// the four RPS files and the two CDD delta files (`.wcounts`, `.obsr`), without `-db`'s
    /// filter or mask options.
    pub(crate) const CDD_DELTA_SEARCH: Self = Self {
        rps: true,
        cdd_delta: true,
        ..Self::SEARCH
    };

    /// The use of `program` before its options are read: a search opens its sequence, header and
    /// index files and the id indexes, and the RPS files for `rpsblast` and `rpstblastn`; a tool
    /// that reads the sequences in OID order [`DbUse::SEQUENCES`]; makeblastdb, which copies a
    /// database's sequences with their masks (`-input_type blastdb`), those and the masks;
    /// `blastdbcheck` the sequences and the lookups of their ids; `blast_formatter` the
    /// sequences of its default format and their ids' lookups; `blastdbcmd` the FASTA of the
    /// sequences that its options ask for; `blastdb_aliastool` the opening; any other tool
    /// [`DbUse::TOOL`].
    pub(crate) fn of_program(program: &str) -> Self {
        match program {
            "blastn" | "blastp" | "blastx" | "tblastn" | "tblastx" | "psiblast" | "deltablast" => {
                Self::SEARCH
            }
            "rpsblast" | "rpstblastn" => Self {
                rps: true,
                ..Self::SEARCH
            },
            "dustmasker" | "segmasker" | "windowmasker" | "makembindex" => Self::SEQUENCES,
            "makeblastdb" => Self {
                masks: MaskUse::Every,
                ..Self::SEQUENCES
            },
            "blastdbcheck" => Self {
                reader: Reader::BlastDbCheck,
                ..Self::SEARCH
            },
            "blast_formatter" => Self {
                reader: Reader::BlastFormatter,
                ..Self::SEARCH
            },
            "blastdbcmd" => Self {
                reader: Reader::BlastDbCmd(CmdRequest::NONE),
                ..Self::OPENING
            },
            "blastdb_aliastool" => Self {
                reader: Reader::AliasTool,
                ..Self::OPENING
            },
            _ => Self::TOOL,
        }
    }

    /// Takes in the option `name` (its canonical name) of the run's arguments, with its `value`
    /// (`None` for a flag), when it was given a value or is a flag that was given, as the run's
    /// program reads it.
    pub(crate) fn note_option(&mut self, name: &str, value: Option<&OsStr>) {
        match &mut self.reader {
            Reader::BlastDbCmd(request) => request.note(name, value),
            Reader::AliasTool => match name {
                // The lists of a new alias file: their ids are looked up, and the lengths of the
                // sequences of an empty one read (traced).
                "gilist" => {
                    self.gi_index = IdLookups::Asked;
                    self.lengths = true;
                }
                "seqidlist" => {
                    self.string_index = IdLookups::Asked;
                    self.lengths = true;
                }
                "taxidlist" => {
                    self.taxids = true;
                    self.taxid_oids = true;
                    self.lengths = true;
                }
                _ => {}
            },
            Reader::BlastDbCheck => match name {
                "no_isam" => {
                    self.string_index = IdLookups::None;
                    self.gi_index = IdLookups::None;
                    self.trace_index = IdLookups::None;
                }
                "cdd_delta" => {
                    self.rps = true;
                    self.cdd_delta = true;
                }
                _ => {}
            },
            Reader::BlastFormatter => {
                if name == "outfmt" {
                    let outfmt = value.map_or(&[][..], OsStr::as_encoded_bytes);
                    let shows = crate::blast_formatter::reads_subject_sequences(outfmt);
                    let lookups = if shows {
                        IdLookups::Held
                    } else {
                        IdLookups::None
                    };
                    self.opens = crate::blast_formatter::formats_before_database(outfmt);
                    self.headers = shows;
                    self.letters = shows;
                    self.string_index = lookups;
                    self.gi_index = lookups;
                    self.trace_index = lookups;
                }
            }
            Reader::Search | Reader::Tool => self.note_search_option(name, value),
        }
    }

    /// [`DbUse::note_option`] of a search, of a tool that reads the sequences and of any other
    /// tool.
    fn note_search_option(&mut self, name: &str, value: Option<&OsStr>) {
        match name {
            "db_soft_mask" | "db_hard_mask" => self.masks = self.masks.max(MaskUse::Ranges),
            "db_mask" => self.masks = MaskUse::Every,
            "gilist" | "negative_gilist" => self.note_list(IdListKind::Gi),
            "ipglist" | "negative_ipglist" => self.ipg_index = true,
            "seqidlist" | "negative_seqidlist" => self.note_list(IdListKind::Si),
            "taxids" | "negative_taxids" | "taxidlist" | "negative_taxidlist" => {
                self.note_list(IdListKind::TaxId);
            }
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:549-575
            // rpsblast and rpstblastn open `.freq` for composition-based statistics only.
            "comp_based_stats" => {
                self.no_composition_stats = value.is_some_and(|value| {
                    crate::algorithm::rpsblast::args::rps_composition_mode(value.as_encoded_bytes())
                        == 0
                });
            }
            // The strategy file may hold any of the options above.
            "import_search_strategy" => {
                self.imports_strategy = true;
                self.masks = self.masks.max(MaskUse::Ranges);
                self.ipg_index = true;
                for kind in IdListKind::ALL {
                    self.note_list(kind);
                }
            }
            "cdd_delta" => {
                self.rps = true;
                self.cdd_delta = true;
            }
            _ => {}
        }
    }

    /// Takes in what the options of a blast_formatter archive's first search object ask
    /// (`blast_formatter::ArchiveDatabases`): a taxid list, to which each database is restricted
    /// (the taxids of the database and the OIDs of each, traced), and a filtering algorithm,
    /// whose description each database's names read.
    pub(crate) fn note_archive_options(&mut self, taxid_list: bool, filtering: bool) {
        if taxid_list {
            self.taxids = true;
            self.taxid_oids = true;
        }
        if filtering {
            self.masks = self.masks.max(MaskUse::Algorithms);
        }
    }

    /// Takes in an id list of `kind` over the database (an option or an alias file's `GILIST`,
    /// `TILIST`, `SEQIDLIST` or `TAXIDLIST`): the files that look its ids up. A seqid list may
    /// hold ids of every kind: the string index, the GI and trace-id indexes and the LMDB file of
    /// the ids.
    pub(super) fn note_list(&mut self, kind: IdListKind) {
        match kind {
            IdListKind::Gi => self.gi_index = IdLookups::Asked,
            IdListKind::Ti => self.trace_index = IdLookups::Asked,
            IdListKind::Si => {
                self.string_index = IdLookups::Asked;
                self.gi_index = IdLookups::Asked;
                self.trace_index = IdLookups::Asked;
                self.seqid_lmdb = true;
            }
            IdListKind::TaxId => {
                self.taxids = true;
                self.taxid_oids = true;
                self.oid_taxids = true;
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:1179-1214
    /// The use that the run's options make, once they are all read: `blastdbcmd`'s mode, in
    /// the order of NCBI's `Run` (`-info`, then `-metadata`, then `-tax_info`, then the
    /// retrieval of what `-entry`, `-entry_batch`, `-ipg`, `-ipg_batch`, `-taxids` or
    /// `-taxidlist` asks, which reads what its `-outfmt` and `-mask_sequence_with` ask of each
    /// sequence; traced); this use for any other program.
    pub(super) fn resolved(self) -> Self {
        let Reader::BlastDbCmd(request) = self.reader else {
            return self;
        };
        if request.discovery {
            return Self {
                opens: false,
                ..self
            };
        }
        if request.info {
            return Self {
                masks: MaskUse::Algorithms,
                ..self
            };
        }
        if request.metadata {
            return Self {
                listing: true,
                ..self
            };
        }
        if request.tax_info {
            return Self {
                taxids: true,
                ..self
            };
        }
        if !request.retrieves {
            return self;
        }
        let output = request.output;
        let entries = if request.entries {
            IdLookups::Asked
        } else {
            IdLookups::None
        };
        let masks = if output.masks || (request.mask_with && output.masked_letters) {
            MaskUse::Ranges
        } else if request.mask_with {
            MaskUse::AlgorithmIds
        } else {
            MaskUse::None
        };
        Self {
            headers: output.headers,
            letters: output.letters,
            lengths: output.lengths,
            string_index: entries,
            gi_index: entries,
            trace_index: entries,
            ipg_index: request.pigs,
            taxids: request.taxids,
            taxid_oids: request.taxids,
            masks,
            ..self
        }
    }

    /// The use of each database that the run's walk of a directory finds (`blastdbcmd -list`,
    /// `blastdbcheck -dir`, `seqdb::find::walk_blast_dbs`; line WQA D40): `blastdbcmd` opens one
    /// only for the letters of its `-list_outfmt` that read it, and reads none of its sequences;
    /// `blastdbcheck` checks each as it checks its `-db`.
    pub(crate) fn walked(self) -> Self {
        match self.reader {
            Reader::BlastDbCmd(request) => Self {
                opens: request.list_opens,
                ..Self::OPENING
            },
            _ => self,
        }
    }

    /// The masks that the run reads ([`MaskUse::files`]).
    pub(super) fn masks(self) -> MaskUse {
        self.masks
    }

    /// Whether the run can open the file `.<mol><ext>` of a volume of `seqtype` (`ext` of
    /// `VOLUME_EXTENSIONS`) or the file `ext` beside a version 5 volume's LMDB file (`ext` of
    /// `LMDB_EXTENSIONS`, `filter::lmdb_file_beside`). The columns (`aa`, `ab`, `ac`) and the
    /// GI of each OID (`og`) are also the masks' ([`MaskUse::files`]).
    pub(super) fn reads_extension(self, ext: &str, seqtype: SeqType) -> bool {
        let read = match ext {
            // Opened by every run that opens a database: the alias file, the volume's index file,
            // and the LMDB file of a version 5 volume.
            "al" | "in" | "db" => true,
            "hr" => self.headers,
            "sq" => self.letters || (self.lengths && seqtype == SeqType::Nucleotide),
            "pi" | "pd" => self.ipg_index,
            "os" => self.seqid_lmdb,
            "tf" => self.taxids,
            "to" => self.taxid_oids,
            "ot" => self.oid_taxids,
            "db-lock" | "tf-lock" => self.tool,
            // The columns, the GI of each OID, the hash index, the metadata; the id indexes
            // ([`DbUse::reads_id_index`]).
            _ => false,
        };
        read || (self.listing && !ext.ends_with("-lock"))
    }

    /// Whether the run opens the database at all ([`DbUse::resolved`]): not with `blastdbcmd`'s
    /// discovery options or a blast_formatter `-outfmt` that the formatter refuses first.
    pub(super) fn opens_database(self) -> bool {
        self.resolved().opens
    }

    /// Whether the run can open the id index file `.<mol><ext>` (`ext` one of `si`, `sd`, `ni`,
    /// `nd`, `ti`, `td`) of a volume of version 5 (`version5`) or 4, where `has(ext)` tells whether
    /// the volume has the file `.<mol><ext>` ([`IdLookups`]): an index that an id list or an
    /// option asks for, whether the volume has it or not; for the lookups of the ids that the
    /// database holds, an index that the volume has (the trace-id index also where the volume
    /// has a string index, whose trace ids are looked up in the trace-id index first). A version
    /// 5 volume keeps its string ids, its trace ids among them, in its LMDB file: it opens no
    /// string index, except for a tool that opens every file, and no trace-id index for the
    /// lookups of its own ids.
    pub(super) fn reads_id_index(
        self,
        ext: &str,
        version5: bool,
        has: impl Fn(&str) -> bool,
    ) -> bool {
        let lookups = match ext {
            "si" | "sd" if version5 && !self.tool => IdLookups::None,
            "si" | "sd" => self.string_index,
            "ni" | "nd" => self.gi_index,
            "ti" | "td" => self.trace_index,
            _ => IdLookups::None,
        };
        match lookups {
            IdLookups::None => false,
            IdLookups::Asked => true,
            IdLookups::Held => match ext {
                "si" | "sd" => has("si"),
                "ni" | "nd" => has("ni"),
                _ => !version5 && (has("ti") || has("si")),
            },
        }
    }

    /// Whether the run can open the RPS file `ext` (one of `rps::RPS_EXTENSIONS`) of a volume:
    /// each of the four, except the frequency ratios (`.freq`) when the command line asks for no
    /// composition-based statistics and imports no strategy.
    pub(super) fn reads_rps_file(self, ext: &str) -> bool {
        let freq_ratios = CddFreqsKind::Freq.ext().strip_prefix('.') == Some(ext);
        self.rps && (!freq_ratios || !self.no_composition_stats || self.imports_strategy)
    }

    /// Whether the run can open the two files of the CDD delta search of a volume
    /// (`rps::CDD_DELTA_FILES`).
    pub(super) fn reads_cdd_delta(self) -> bool {
        self.cdd_delta
    }

    /// Whether the run can open the metadata file `.<mol>js` of an alias file.
    pub(super) fn reads_alias_metadata(self) -> bool {
        self.listing
    }
}
