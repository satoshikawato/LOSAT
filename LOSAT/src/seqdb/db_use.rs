//! What a run can open of a database's files, by its program, its options and the database's own
//! alias files (line WQA D26), and of the taxonomy files found beside them on the search path
//! (line WQA D35).
//!
//! No NCBI counterpart: `-logfile` must not name a file that the run reads
//! ([`SeqDb::read_paths`](super::SeqDb::read_paths),
//! [`taxdb::read_paths`](super::taxdb::read_paths)), and which of a database's files a run can open
//! depends on what it is asked to do and on what the database holds. Every run that opens a
//! database opens its alias files, the index file of each volume and the LMDB file of a version 5
//! volume. A search also opens the sequence and header files. An id index of a volume (the string
//! index, the GI index, the trace-id index: two files each) is opened by a run that looks an id
//! of its kind up, and only where the other file of the pair is there (line WQA D41): the kinds
//! that an id list or an option's id asks ([`IdLookups::Asked`]), or those that the volume's
//! sequences hold ([`IdLookups::Held`]: a search's hits, `blastdbcheck`, blast_formatter). A pair
//! that has both files is one that makeblastdb wrote for a kind that the volume holds (or that an
//! earlier run's `-logfile` completed); where only one file is there (the other is what `-logfile`
//! would make), or where `-logfile` names a file of a complete pair that a run of the held kinds
//! reads, whether the sequences hold that kind is read from the volume's headers, and
//! `blastdbcmd`'s kinds from its `-entry_batch`, only for a file that `-logfile` names
//! ([`super::PendingRead`]); every other file of a complete pair counts as read. A version 5 volume keeps its string
//! ids in its LMDB file and opens no string index. The LMDB lookup files of a version 5 volume are
//! counted with an option or an alias file's list that asks for their kind, the masks with a mask
//! option ([`MaskUse`]), the RPS files for the RPS searches (their frequency ratios only with
//! composition-based statistics) and `blastdbcheck -cdd_delta`. A tool that reads the sequences
//! in OID order (dustmasker, segmasker, windowmasker, makembindex) opens no more than the sequence,
//! header and index files and the id indexes that the database's alias files' lists ask for, and
//! makeblastdb's copy of a database adds its masks. The tools that look a database up by their
//! options open what their options ask for, as traced (`blastdbcmd`: its mode and its `-outfmt`,
//! read by its own reader into an [`OutputReads`]; `blastdb_aliastool`: its id lists;
//! `blastdbcheck`: the sequences and the lookups of their ids; `blast_formatter`: the sequences
//! for every report that shows them (all but `-outfmt` 8, 9, 11 and 12, and 13 and 14 on the
//! standard output, `reads_subject_sequences`), by the archive's program for
//! SAM (17, blastn's alone) and the organism report (18, the letters of nucleotide subjects
//! alone), and what the archive's options ask, `blast_formatter::ArchiveDatabases`); any other
//! tool may open every file. A run that opens no database (`blastdbcmd`'s discovery options, a
//! blast_formatter `-outfmt` that the formatter refuses first, SAM of an archive that is not
//! blastn's) counts none of its files. A name that the run cannot open is not a file it
//! reads, so it is not refused (it is the run's log).
//!
//! The taxonomy files are looked for along the search path, the working directory first: NCBI's
//! taxonomy name database (`taxdb.bti`, then the `taxdb.btd` beside the one found) by every run
//! whose reading of a database looks taxonomy names up (a search whose report reaches its
//! subjects, a tool that writes or checks definition lines, `blastdbcmd` where its mode prints the
//! names) and by a search whose organism report looks every taxid up without one; `taxdb.bti`
//! alone by a `-subject` search whose plural names look every taxid up and by LOSAT's opening of
//! BLASTN's `-filtering_db` ([`TaxonomyRead`]); and `taxonomy4blast.sqlite3` by a run that widens
//! the taxonomy filter of its own options to the taxids below (a search's under `-db`,
//! `blastdbcmd`'s retrieval), whatever it reads of the database (WQA DECISIONS 62, 187 and 190: the
//! files that the native open trace shows the run checking or opening, as NCBI BLAST+ 2.17.0's
//! trace does).
//!
//! A search at `-outfmt` 13 or 14 without a file `-out` ends at NCBI's XInclude error
//! (`UseXInclude`) and reads what its opening reads: the alias files, each volume's index file and
//! LMDB file, and what its lists ask for (of a taxid list, the taxids of each OID for a negative
//! one alone) and of its masks the algorithm tables; no header, sequence or length of its subjects,
//! no lookup of the ids they hold and no RPS file ([`DbUse::resolved`]), no taxonomy name
//! ([`DbUse::taxonomy_names`]), and no file of the databases that the search opens inside it,
//! BLASTN's `-filtering_db` and `deltablast`'s `-rpsdb`, but the opening of the domain database
//! that `-show_domain_hits` opens before ([`DbUse::opened_by`]). LOSAT's engines read those where
//! NCBI makes its formatter or later, after the XInclude check (line WQA D35, item E1). One read of
//! a search follows LOSAT's engines where NCBI's run opens less (WQA DECISIONS 190): a `-db` search
//! at `-outfmt` 8, 9, 11 and 12 looks for the taxonomy name database (LOSAT's engines look for it
//! there; NCBI's report looks no name up). A refusal narrower than the run's own opens would let
//! the run read its own log, so it narrows in the change that makes the engines open what NCBI
//! opens (line WQA D35, item E2).

use std::ffi::OsStr;

use super::id_list::IdListKind;
use super::rps::CddFreqsKind;
use super::SeqType;
use crate::blastinput::app::{
    ends_at_xinclude, formatting_handler_check_with, output_format, FormatChoice,
};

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
    /// algorithm of a blast_formatter archive, a search's mask option where the search ends at
    /// the XInclude error, `DbUse::ending_at_xinclude`): the columns, or the GI-mask files.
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
    /// `blastdbcheck`, blast_formatter's alignments): makeblastdb writes both files of an index
    /// for each kind of id that a volume holds, so the run opens an index whose two files are
    /// there; where only one file is there, it opens the other (which `-logfile` would make) if
    /// the volume's sequences hold that kind ([`IndexRead::IfHeld`]). A trace id that the string
    /// index holds is looked up in the trace-id index first.
    Held,
    /// The lookups of an id list (an option's or an alias file's) or of an id that an option
    /// names: a file of the index whose other file is there, whether the file itself is or not.
    Asked,
}

/// The program type of a search's options handle (the factory handle of the program that the
/// option builder computes and adjusts), as the formatter reads it: its name
/// (`Blast_ProgramNameFromType`), whether its subjects are nucleotide (`Blast_SubjectIsNucleotide`)
/// and whether it is `eBlastTypeBlastn` (the check of SAM).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct ProgramType {
    pub(crate) name: &'static str,
    pub(crate) subject_nucleotide: bool,
    pub(crate) blastn: bool,
}

/// What a run of the `-outfmt` format `choice` (`None`: a value that reads as no format,
/// `parse_formatting_string`), with an `-out` that names a file
/// (`out_names_a_file`) or the standard output (`-`, its default), reads of the subjects of the
/// archive's databases (no NCBI counterpart: line WQA D26 and D35, WQA DECISIONS 186 and 187, the
/// files of `-logfile` that the run reads, `seqdb::DbUse`; traced): every report that shows the
/// subjects reads their definition lines and letters (0-7, 10, 13-16 and 20), and SAM (17) and the
/// organism report (18) what the archive's program lets them ([`SubjectReads::of`]); the Seq-align
/// reports (8, 9, 12) and the archive (11) open the database without them, and so does JSON or
/// XML2 (13, 14) on the standard output, which ends with NCBI's error after the database opens
/// (`ends_at_xinclude`); the formats of other programs (19, 21) end the run before it opens the
/// database (`formats_before_database`), and so does a value that reads as no format.
pub(crate) fn reads_subject_sequences(
    choice: Option<&FormatChoice>,
    out_names_a_file: bool,
) -> SubjectReads {
    use output_format::{
        ARCHIVE_FORMAT, ASN_BINARY, ASN_TEXT, COMMA_SEPARATED_VALUES_WITH_HEADER, JSON_SEQALIGN,
        PAIRWISE, SAM, TAX_FORMAT,
    };
    let Some(choice) = choice else {
        return SubjectReads::NoSubjects;
    };
    let shows = matches!(
        choice.number,
        PAIRWISE..=TAX_FORMAT | COMMA_SEPARATED_VALUES_WITH_HEADER
    ) && !matches!(
        choice.number,
        ASN_TEXT | ASN_BINARY | ARCHIVE_FORMAT | JSON_SEQALIGN
    ) && !ends_at_xinclude(choice, out_names_a_file);
    match choice.number {
        _ if !shows => SubjectReads::NoSubjects,
        SAM => SubjectReads::Sam,
        TAX_FORMAT => SubjectReads::Organism,
        _ => SubjectReads::Sequences,
    }
}

/// What a blast_formatter report reads of the subjects of the archive's databases
/// ([`reads_subject_sequences`]), as far as its `-outfmt` and `-out` decide.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum SubjectReads {
    /// None of the subjects: the database opens without them.
    NoSubjects,
    /// Their definition lines and letters.
    Sequences,
    /// SAM (17): those of a blastn archive; the archive of another program ends the run before it
    /// opens the database (`sam_check` in `blast_formatter`).
    Sam,
    /// The organism report (18): their definition lines, and their letters where the program's
    /// subjects are nucleotide (traced: the report of a protein search reads no letter).
    Organism,
}

/// What a blast_formatter run reads of its archive's databases ([`SubjectReads::of`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct DatabaseReads {
    /// The run reaches the opening of the databases (no `sam_check` of `blast_formatter` ends it
    /// before).
    pub(crate) opens: bool,
    /// It reads the subjects' definition lines (and looks their names up).
    pub(crate) definition_lines: bool,
    /// It reads the subjects' letters.
    pub(crate) letters: bool,
}

impl SubjectReads {
    /// What the run reads of the databases of an archive whose first search object's program is
    /// `program` (`ArchiveDatabases`; the program of `Run::search_options`), or, where the
    /// archive is not read (`None`), the most that the archive of any program reads.
    pub(crate) fn of(self, program: Option<ProgramType>) -> DatabaseReads {
        let blastn = program.is_none_or(|program| program.blastn);
        let nucleotide = program.is_none_or(|program| program.subject_nucleotide);
        let (opens, definition_lines, letters) = match self {
            Self::NoSubjects => (true, false, false),
            Self::Sequences => (true, true, true),
            Self::Sam => (blastn, blastn, blastn),
            Self::Organism => (true, true, nucleotide),
        };
        DatabaseReads {
            opens,
            definition_lines,
            letters,
        }
    }
}

/// Whether a run of the `-outfmt` format `choice` opens the archive's databases (no NCBI
/// counterpart: line WQA D26, `seqdb::DbUse`; traced): blast_formatter reads the formatting
/// (`extract_formatting`) before it opens them, so a format that the formatter refuses
/// (`formatting_handler_check_with`: the formats of other programs, a delimiter that conflicts)
/// ends the run first, as a value that reads as no format (`parse_formatting_string`) does.
pub(crate) fn formats_before_database(choice: &FormatChoice) -> bool {
    formatting_handler_check_with(choice, true).is_ok()
}

/// The program whose options a [`DbUse`] reads, for the options whose meaning differs between
/// programs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Reader {
    /// A search, with whether its report reaches the subjects ([`ReportReads`]).
    Search(ReportReads<bool>),
    /// A tool that opens a database or reads its sequences (the maskers, makembindex,
    /// makeblastdb's copy).
    Sequences,
    /// `blastdbcmd`, with what its options ask for.
    BlastDbCmd(CmdRequest),
    /// `blastdb_aliastool`.
    AliasTool,
    /// `blastdbcheck`.
    BlastDbCheck,
    /// `blast_formatter`, with what its report reads of the subjects ([`ReportReads`]).
    BlastFormatter(ReportReads<SubjectReads>),
    /// Any other tool that is not a search: every file of the database.
    Tool,
}

/// What the run's report reads of the subjects (blast_formatter's
/// `reads_subject_sequences` of its `-outfmt`, with its `-out`) or whether it
/// reaches them (a search's that does not end at NCBI's XInclude error,
/// `blastinput::app::ends_at_xinclude`): the answers for an `-out` that names a file and for the
/// standard output (its default), and which one the run has, as its last `-outfmt` and `-out` say.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct ReportReads<T> {
    to_file: T,
    to_stdout: T,
    out_names_a_file: bool,
}

impl<T: Copy> ReportReads<T> {
    /// The pairwise report (`-outfmt 0`, the default), which reads `reads` of the subjects.
    const fn pairwise(reads: T) -> Self {
        Self {
            to_file: reads,
            to_stdout: reads,
            out_names_a_file: false,
        }
    }

    /// Takes in the option `name` with its `value` where it is `-outfmt` or `-out`, with
    /// `answer`, what a report of an `-outfmt` format (`None`: a value that reads as no format,
    /// `parse_formatting_string`) to a file (`true`) or to the standard output reads of the
    /// subjects; whether it was one of them, with the format of an `-outfmt` (parsed once for
    /// both answers and for the caller: line WQA D35, WQA DECISIONS 198).
    fn note(
        &mut self,
        name: &str,
        value: Option<&OsStr>,
        answer: fn(Option<&FormatChoice>, bool) -> T,
    ) -> Option<Option<FormatChoice>> {
        match name {
            "outfmt" => {
                let outfmt = value.map_or(&[][..], OsStr::as_encoded_bytes);
                let choice = crate::blastinput::app::parse_formatting_string(outfmt).ok();
                self.to_file = answer(choice.as_ref(), true);
                self.to_stdout = answer(choice.as_ref(), false);
                Some(choice)
            }
            // `-out -` is the standard output, as NCBI's `xinclude_check` reads it.
            "out" => {
                self.out_names_a_file = value.is_some_and(|out| out != "-");
                Some(None)
            }
            _ => None,
        }
    }

    fn reads(self) -> T {
        if self.out_names_a_file {
            self.to_file
        } else {
            self.to_stdout
        }
    }
}

/// The id kinds that the sequences of a volume hold, read from its headers
/// (`SeqDb::volume_held_id_kinds`) for a file of an id-index pair that `-logfile` names
/// ([`IndexRead::IfHeld`], [`IndexRead::UnlessUnheld`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct HeldIdKinds {
    pub(super) string: bool,
    pub(super) gi: bool,
    pub(super) ti: bool,
}

impl HeldIdKinds {
    pub(super) const ALL: Self = Self {
        string: true,
        gi: true,
        ti: true,
    };

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2686-2709
    /// Whether a run that looks up the ids that the sequences hold opens the id index file
    /// `.<mol><ext>` (`ext` one of `si`, `sd`, `ni`, `nd`, `ti`, `td`) of a volume whose
    /// trace-id pair has both files or not (`ti_pair`): the string index for a string id, and for
    /// a trace id where the trace-id index does not open (`ti_pair` false); the GI index for a
    /// GI; the trace-id index for a trace id.
    pub(super) fn open(self, ext: &str, ti_pair: bool) -> bool {
        match ext {
            "si" | "sd" => self.string || (self.ti && !ti_pair),
            "ni" | "nd" => self.gi,
            "ti" | "td" => self.ti,
            _ => false,
        }
    }
}

/// Whether a run opens an id index file of a volume ([`DbUse::reads_id_index`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum IndexRead {
    No,
    Yes,
    /// Where the volume's sequences hold an id of the file's kind ([`HeldIdKinds::open`]): the
    /// file of a half pair (missing, its other file there) under [`IdLookups::Held`], which only
    /// `-logfile` can make, so the headers are read only for a file that `-logfile` names
    /// ([`super::PendingRead`]).
    IfHeld,
    /// The file of a complete pair under [`IdLookups::Held`]: counted as read (LOSAT Web stages
    /// it), except that a `-logfile` naming it is no input of the run where the volume's
    /// sequences hold no id of its kind ([`HeldIdKinds::open`]; the pair can be complete only
    /// because an earlier run's log made it). The headers are read only for a file that
    /// `-logfile` names, as for [`IndexRead::IfHeld`] ([`super::PendingRead`]).
    UnlessUnheld,
    /// A file of the string-index pair of a version 4 volume that only a bare number asks
    /// (`blastdbcmd -entry`, `-entry_batch` with `-get_dups`): the run looks the number up as a
    /// GI of the database first and opens the string indexes only where that finds no OID. The
    /// GIs are looked up only for a file that `-logfile` names ([`super::PendingRead::GiMiss`]);
    /// a file of a complete pair counts as read until then.
    IfGiMisses,
}

/// The id kinds that a `blastdbcmd` `-entry` or `-entry_batch` request looks up in volume ISAMs
/// (`get_oids_v4`, `get_oids_v5`, `batch_entry_no_dup`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct EntryKinds {
    /// String ISAM (`.nsi`/`.nsd`, `.psi`/`.psd`) on version 4 volumes.
    pub(crate) string: bool,
    /// GI ISAM (`.nni`/`.nnd`, `.pni`/`.pnd`) on version 4 and 5 volumes.
    pub(crate) gi: bool,
    /// Trace-id ISAM (`.nti`/`.ntd`, `.pti`/`.ptd`) on version 4 volumes.
    pub(crate) ti: bool,
    /// PIG ISAM (`.npi`/`.npd`, `.ppi`/`.ppd`).
    pub(crate) pig: bool,
    /// Direct ordinal id (`gnl|BL_ORD_ID|n`), which reads no ISAM.
    pub(crate) oid: bool,
    /// A bare numeric id (`numeric_target`), which tries GI first and falls back to the version 4
    /// string ISAM when no GI lookup succeeds (or before GI in `-entry_batch` without `-get_dups`).
    pub(crate) numeric: bool,
    /// An id that is no bare number but whose version 5 key (`preprocess_accession_for_v5`) is one
    /// (`gi|N`): a version 5 volume looks it up as a GI and, where that finds no OID, as an
    /// accession of its LMDB file (`get_oids_v5`).
    pub(crate) numeric_label: bool,
    /// A trace id (`SeqDbIdType::Ti`), which falls back to the version 4 string ISAM when no TI
    /// ISAM exists on the volume.
    pub(crate) ti_string_fallback: bool,
}

impl EntryKinds {
    /// Conservative set for a batch input that cannot be pre-read (stdin or non-regular file).
    pub(crate) const ALL: Self = Self {
        string: true,
        gi: true,
        ti: true,
        pig: true,
        oid: true,
        numeric: true,
        numeric_label: true,
        ti_string_fallback: true,
    };

    pub(crate) fn merge(&mut self, other: Self) {
        self.string |= other.string;
        self.gi |= other.gi;
        self.ti |= other.ti;
        self.pig |= other.pig;
        self.oid |= other.oid;
        self.numeric |= other.numeric;
        self.numeric_label |= other.numeric_label;
        self.ti_string_fallback |= other.ti_string_fallback;
    }
}

/// What the retrieval reads of each sequence it writes, by its `-outfmt` (no NCBI counterpart:
/// line WQA D26, the files of a database that `-logfile` must not name, [`DbUse`]), as `blastdbcmd`'s
/// own reader of the request's format gives it (`blastdbcmd::output_reads`: [`DbUse::note_cmd_output`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct OutputReads {
    /// The definition lines (the header file): the FASTA and Bioseq formatters, a specifier
    /// that reads them (`FormatSpec::reads_deflines`, `%d`).
    pub(crate) headers: bool,
    /// The letters (the sequence file): the FASTA and Bioseq formatters, `%s` and the hash `%h`.
    pub(crate) letters: bool,
    /// The length of each sequence (`%l`), which a nucleotide volume reads from its sequence
    /// file.
    pub(crate) lengths: bool,
    /// The masks of each sequence (`%m`).
    pub(crate) masks: bool,
    /// Letters that `-mask_sequence_with` masks: the FASTA formatter, `%s`.
    pub(crate) masked_letters: bool,
    /// The names of each sequence's taxids, looked up in NCBI's taxonomy name database: the FASTA
    /// and Bioseq formatters (`GetBioseq`), a specifier that looks them up
    /// (`FormatSpec::looks_up_taxonomy`, `%L %B %K %S %C %N`).
    pub(crate) tax_names: bool,
}

impl OutputReads {
    /// The output without `-outfmt`: the FASTA formatter.
    pub(crate) const FASTA: Self = Self {
        headers: true,
        letters: true,
        lengths: false,
        masks: false,
        masked_letters: true,
        tax_names: true,
    };
}

/// What the options of a `blastdbcmd` run ask for, of which its mode decides
/// ([`DbUse::resolved`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct CmdRequest {
    /// What `-outfmt` reads of each sequence written (the FASTA formatter without it), as
    /// `blastdbcmd`'s reader gives it ([`DbUse::note_cmd_output`]).
    output: OutputReads,
    /// `-entry all`: every sequence in OID order without ISAM lookups.
    all_entries: bool,
    /// The id kinds named by `-entry` (other than `all`: [`DbUse::note_cmd_entries`]) and by an
    /// `-entry_batch` that was read ([`DbUse::with_entry_batch`]).
    entries: EntryKinds,
    /// A bare numeric id appeared in `-entry_batch` (which looks up the string ISAM before the GI
    /// ISAM on version 4 volumes unless `-get_dups` is set).
    batch_numeric: bool,
    /// An `-entry_batch` file whose ids are not read: the run asks every kind
    /// ([`EntryKinds::ALL`]). The check reads the file only where `-logfile`
    /// names a file that its kinds decide ([`super::PendingRead::EntryBatch`]), or a taxonomy file
    /// that the run looks for where they reach a sequence ([`super::EntryReach::Batch`]), so that
    /// a run reads it once otherwise.
    batch: bool,
    /// `-get_dups`.
    get_dups: bool,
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
    /// as `blastdbcmd`'s reader gives it: [`DbUse::note_list_opens`]; not the default `%f %p`).
    list_opens: bool,
}

impl CmdRequest {
    const NONE: Self = Self {
        output: OutputReads::FASTA,
        all_entries: false,
        entries: EntryKinds {
            string: false,
            gi: false,
            ti: false,
            pig: false,
            oid: false,
            numeric: false,
            numeric_label: false,
            ti_string_fallback: false,
        },
        batch_numeric: false,
        batch: false,
        get_dups: false,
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

    /// Takes in the option `name` with its `value` ([`DbUse::note_option`]); what `-outfmt`,
    /// `-entry` and `-list_outfmt` ask for by their text is `blastdbcmd`'s own readers', which the
    /// caller notes after this option ([`DbUse::note_cmd_output`], [`DbUse::note_cmd_entries`],
    /// [`DbUse::note_list_opens`]).
    fn note(&mut self, name: &str, value: Option<&OsStr>) {
        let value = value.map(OsStr::as_encoded_bytes);
        match name {
            "entry" => {
                self.retrieves = true;
                if value == Some(b"all".as_slice()) {
                    self.all_entries = true;
                }
            }
            "entry_batch" => {
                self.retrieves = true;
                // The standard input (`-`) asks every kind; it is read by the run alone.
                match value {
                    Some(b"-") | Some(b"") | None => {
                        self.batch_numeric = true;
                        self.entries.merge(EntryKinds::ALL);
                    }
                    Some(_) => self.batch = true,
                }
            }
            "get_dups" => self.get_dups = true,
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
            "show_blastdb_search_path"
            | "list"
            | "list_outfmt"
            | "recursive"
            | "remove_redundant_dbs" => self.discovery = true,
            _ => {}
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:125-146
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:582-606
/// How far a run reads NCBI's taxonomy name database (line WQA D35, the native open trace,
/// WQA DECISIONS 190): not at all, its index alone (`taxdb.bti`, looked for along the search path:
/// the plural names of a `-subject` search's tabular report, whose subjects carry no taxid to look
/// up, and LOSAT's opening of BLASTN's `-filtering_db`), or with the data file beside the index
/// found (`taxdb.btd`, opened with it for the lookups of names: the subjects of a database whose
/// report reaches them, the organism report). Ordered: each reads what the one before does.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum TaxonomyRead {
    #[default]
    None,
    Index,
    Names,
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
    /// Whether an alias file's `TILIST` asked for the trace-id ISAM (which opens `.nti`/`.ntd`
    /// even on version 5 volumes, unlike `-entry` and hit lookups).
    ti_list: bool,
    /// A bare number of `-entry` (or of `-entry_batch` with `-get_dups`), which the run looks up
    /// as a GI of the database and, where that finds no OID, in the version 4 string ISAMs
    /// ([`IndexRead::IfGiMisses`]).
    numeric_fallback: bool,
    /// An `-entry` id whose version 5 key is a number though the id is not (`gi|N`,
    /// [`EntryKinds::numeric_label`]): a version 5 volume looks it up as an accession of
    /// its LMDB file where the GI lookup finds no OID.
    numeric_label: bool,
    /// Trace-id `-entry` lookup that falls back to the version 4 string ISAM only when the volume
    /// lacks a complete TI ISAM.
    ti_fallback: bool,
    /// `blastdbcmd` retrieving solely by `-entry` (not `all`) or `-entry_batch`: a volume with no
    /// complete lookup index for any asked kind yields no OIDs and opens neither `.hr` nor `.sq`.
    entry_only: bool,
    /// Direct OID entry (`gnl|BL_ORD_ID|n`) in `blastdbcmd -entry`/`-entry_batch`, which needs no
    /// ISAM index in a version 4 volume (a version 5 volume does not resolve it).
    entry_oid: bool,
    /// The IPG index (`.npi`/`.npd`): `-ipglist` or `-negative_ipglist`, `blastdbcmd -ipg`.
    ipg_index: bool,
    /// The LMDB file of the sequence ids of a version 5 volume that a negative seqid list reads
    /// (`.nos`): `-seqidlist` or `-negative_seqidlist`, an alias file's `SEQIDLIST`.
    seqid_lmdb: bool,
    /// The LMDB files of the taxonomy ids of a version 5 volume: the taxids of the database
    /// (`.ntf`), the OIDs of each (`.nto`) and the taxids of each OID (`.not`). A search's
    /// `-taxids`, `-negative_taxids`, `-taxidlist`, `-negative_taxidlist` and an alias file's
    /// `TAXIDLIST` open all three (a search's positive list the first two where the search ends at
    /// the XInclude error, `negative_taxid_list`); `blastdbcmd -taxids`,
    /// `blastdb_aliastool -taxidlist` and a blast_formatter archive's taxid list the first two,
    /// `blastdbcmd -tax_info` the first.
    taxids: bool,
    taxid_oids: bool,
    oid_taxids: bool,
    /// The search's own `-negative_taxids` or `-negative_taxidlist`, or an imported strategy, which
    /// may hold one: a negative taxid list, whose exclusion NCBI's database opening makes with the
    /// taxids of each OID (`.not`), before the XInclude error ([`DbUse::ending_at_xinclude`]); a
    /// positive one looks its taxids' OIDs up (`.ntf`, `.nto`) and reads no taxid of an OID there.
    negative_taxid_list: bool,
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
    /// The search's own `-taxids`, `-negative_taxids`, `-taxidlist` or `-negative_taxidlist`
    /// (`blastdbcmd`'s retrieval of `-taxids`, `-taxidlist`: [`DbUse::resolved`]): a taxonomy
    /// filter that the run widens to the taxids below with `taxonomy4blast.sqlite3` unless
    /// `-no_taxid_expansion`. Not an alias file's `TAXIDLIST`, `blastdb_aliastool -taxidlist`,
    /// nor the taxids of an imported strategy (`-no_taxid_expansion` ones,
    /// `report::archive::read::import`) or of an archive: the native open trace shows no run
    /// looking the file up for them.
    taxid_filter: bool,
    /// The search's command line gives `-db`, under which NCBI's database arguments make the
    /// taxonomy filter (`CBlastDatabaseArgs::ExtractAlgorithmOptions`; a strategy's import reads
    /// them only when the command line gives `-db` or `-subject`).
    db_given: bool,
    /// Reading the database looks for NCBI's taxonomy name database whatever the run's options
    /// say (the native open trace): a search's subjects (`-db`, BLASTN's `-filtering_db`, a
    /// strategy's database; `SeqDb::taxdb_found`, whatever its report), a tool that reads the
    /// sequences in OID order (their definition lines), `blastdbcheck`, and `blastdbcmd`'s
    /// `-tax_info` and retrieval of the names (`OutputReads::tax_names`, [`DbUse::resolved`]); not
    /// `deltablast`'s domain database, makeblastdb's copy, `blastdb_aliastool` nor a
    /// `blast_formatter` report that does not read the subjects' definition lines (the formats 8,
    /// 9, 11 and 12, 13 and 14 on the standard output, and SAM of an archive that is not
    /// blastn's, `reads_subject_sequences`). Each reads the names
    /// ([`TaxonomyRead::Names`]), but LOSAT's opening of BLASTN's `-filtering_db`, which looks for
    /// the index alone ([`DbUse::REPEATS`]).
    taxonomy: TaxonomyRead,
    /// What the run reads of NCBI's taxonomy name database even without a database: a report of
    /// the search looks every taxid of its subjects up, those of `-subject` too
    /// (`TabularSpec::looks_up_every_taxid`): the organism report reads the names, the plural names
    /// the index ([`TaxonomyRead`]).
    report_taxonomy: TaxonomyRead,
    /// `-no_taxid_expansion`: a taxonomy filter keeps its own taxids, and the run does not look
    /// for `taxonomy4blast.sqlite3`.
    no_taxid_expansion: bool,
    /// The database is one that the search opens inside it, after NCBI makes its formatter
    /// ([`DbUse::opened_by`]): BLASTN's `-filtering_db` ([`DbUse::REPEATS`]) and `deltablast`'s
    /// `-rpsdb` ([`DbUse::CDD_DELTA_SEARCH`]).
    in_search: bool,
    /// `deltablast`'s `-show_domain_hits`, under which its domain database is opened before NCBI
    /// makes its formatter ([`DbUse::opened_by`]).
    shows_domain_hits: bool,
}

impl DbUse {
    /// The use of a run that opens the database and reads none of its sequences: the alias
    /// files, and the index file and the LMDB file of each volume.
    const OPENING: Self = Self {
        reader: Reader::Sequences,
        headers: false,
        letters: false,
        lengths: false,
        opens: true,
        string_index: IdLookups::None,
        gi_index: IdLookups::None,
        trace_index: IdLookups::None,
        ti_list: false,
        numeric_fallback: false,
        numeric_label: false,
        ti_fallback: false,
        entry_only: false,
        entry_oid: false,
        ipg_index: false,
        seqid_lmdb: false,
        taxids: false,
        taxid_oids: false,
        oid_taxids: false,
        negative_taxid_list: false,
        masks: MaskUse::None,
        listing: false,
        rps: false,
        no_composition_stats: false,
        imports_strategy: false,
        cdd_delta: false,
        tool: false,
        taxid_filter: false,
        db_given: false,
        taxonomy: TaxonomyRead::Names,
        report_taxonomy: TaxonomyRead::None,
        no_taxid_expansion: false,
        in_search: false,
        shows_domain_hits: false,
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

    /// The use of BLASTN's `-filtering_db` (and a strategy's repeat filter database): the repeat
    /// search reads the sequences alone ([`DbUse::SEQUENCES`]) and looks no name up; LOSAT's
    /// opening of the database looks for the taxonomy name database's index (`SeqDb::taxdb_found`;
    /// NCBI's looks for none, line WQA D35 item E2). The repeat search masks the queries inside
    /// the search ([`DbUse::opened_by`]).
    pub(crate) const REPEATS: Self = Self {
        taxonomy: TaxonomyRead::Index,
        in_search: true,
        ..Self::SEQUENCES
    };

    /// The use of a search: [`DbUse::SEQUENCES`] and the id indexes of the hits' lookups, with
    /// a report that reaches the subjects until its options say otherwise.
    const SEARCH: Self = Self {
        reader: Reader::Search(ReportReads::pairwise(true)),
        string_index: IdLookups::Held,
        gi_index: IdLookups::Held,
        trace_index: IdLookups::Held,
        ..Self::SEQUENCES
    };

    /// The use of `deltablast`'s domain database (`-rpsdb`, default `cdd_delta`): a search with
    /// the four RPS files and the two CDD delta files (`.wcounts`, `.obsr`), without `-db`'s
    /// filter or mask options; its domains' names are not looked up in the taxonomy name database.
    /// The search's first round opens it ([`DbUse::opened_by`]).
    pub(crate) const CDD_DELTA_SEARCH: Self = Self {
        rps: true,
        cdd_delta: true,
        taxonomy: TaxonomyRead::None,
        in_search: true,
        ..Self::SEARCH
    };

    /// The use of `program` before its options are read: a search opens its sequence, header and
    /// index files and the id indexes, and the RPS files for `rpsblast` and `rpstblastn`; a tool
    /// that reads the sequences in OID order [`DbUse::SEQUENCES`]; makeblastdb, which copies a
    /// database's sequences with their masks (`-input_type blastdb`), those and the masks;
    /// `blastdbcheck` the sequences and the lookups of their ids; `blast_formatter` the
    /// sequences of its default format and their ids' lookups; `blastdbcmd` the opening, without
    /// the taxonomy name database until its mode asks for the names ([`DbUse::resolved`]);
    /// `blastdb_aliastool` the opening, without the taxonomy name database; any other tool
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
                taxonomy: TaxonomyRead::None,
                ..Self::SEQUENCES
            },
            "blastdbcheck" => Self {
                reader: Reader::BlastDbCheck,
                ..Self::SEARCH
            },
            "blast_formatter" => Self {
                reader: Reader::BlastFormatter(ReportReads::pairwise(SubjectReads::Sequences)),
                ..Self::SEARCH
            },
            "blastdbcmd" => Self {
                reader: Reader::BlastDbCmd(CmdRequest::NONE),
                taxonomy: TaxonomyRead::None,
                ..Self::OPENING
            },
            "blastdb_aliastool" => Self {
                reader: Reader::AliasTool,
                taxonomy: TaxonomyRead::None,
                ..Self::OPENING
            },
            _ => Self::TOOL,
        }
    }

    /// Takes in the option `name` (its canonical name) of the run's arguments, with its `value`
    /// (`None` for a flag), when it was given a value or is a flag that was given, as the run's
    /// program reads it.
    pub(crate) fn note_option(&mut self, name: &str, value: Option<&OsStr>) {
        if name == "no_taxid_expansion" {
            self.no_taxid_expansion = true;
        }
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
            Reader::BlastFormatter(report) => {
                let Some(choice) = report.note(name, value, reads_subject_sequences) else {
                    return;
                };
                if name == "outfmt" {
                    self.opens = choice.as_ref().is_some_and(formats_before_database);
                }
                // The archive's program is read with its options (`note_archive_options`).
                let reads = report.reads().of(None);
                self.note_formatter_reads(reads);
            }
            Reader::Search(report) => {
                // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:250-276
                // The search ends at `UseXInclude` before it runs: its report looks no subject up.
                let _ = report.note(name, value, |choice, to_file| {
                    !choice.is_some_and(|choice| {
                        crate::blastinput::app::ends_at_xinclude(choice, to_file)
                    })
                });
                self.note_search_option(name, value);
            }
            Reader::Sequences | Reader::Tool => self.note_search_option(name, value),
        }
    }

    /// Takes in what `blastdbcmd`'s `-outfmt` reads of each sequence written, as its own reader of
    /// the option's text gives it (`blastdbcmd::output_reads`), after [`DbUse::note_option`] of
    /// that option: the last one decides. The use of another program is unchanged.
    pub(crate) fn note_cmd_output(&mut self, output: OutputReads) {
        if let Reader::BlastDbCmd(request) = &mut self.reader {
            request.output = output;
        }
    }

    /// Takes in the id kinds of a `blastdbcmd` `-entry` other than `all`, as its own reader of the
    /// option's text gives them (`blastdbcmd::entry_kinds`), after [`DbUse::note_option`] of that
    /// option: with the kinds of the others. The use of another program is unchanged.
    pub(crate) fn note_cmd_entries(&mut self, kinds: EntryKinds) {
        if let Reader::BlastDbCmd(request) = &mut self.reader {
            request.entries.merge(kinds);
        }
    }

    /// Takes in whether the lines of a `blastdbcmd` `-list` open each database they list, as its
    /// own reader of `-list_outfmt` gives it (`blastdbcmd::list_outfmt_opens`), after
    /// [`DbUse::note_option`] of that option: the last one decides. The use of another program is
    /// unchanged.
    pub(crate) fn note_list_opens(&mut self, opens: bool) {
        if let Reader::BlastDbCmd(request) = &mut self.reader {
            request.list_opens = opens;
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
                self.taxid_filter = true;
                self.negative_taxid_list |= name.starts_with("negative_");
                self.note_list(IdListKind::TaxId);
            }
            "show_domain_hits" => self.shows_domain_hits = true,
            "db" => self.db_given = true,
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:549-575
            // rpsblast and rpstblastn open `.freq` for composition-based statistics only.
            "comp_based_stats" => {
                self.no_composition_stats =
                    value.is_some_and(|value| rps_composition_mode(value.as_encoded_bytes()) == 0);
            }
            // The strategy file may hold any of the options above.
            "import_search_strategy" => {
                self.imports_strategy = true;
                self.negative_taxid_list = true;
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

    /// Takes in what a report of the search reads of NCBI's taxonomy name database as it looks
    /// every taxid of its subjects up (`TabularSpec::looks_up_every_taxid` of an `-outfmt`).
    pub(crate) fn note_report_taxonomy(&mut self, read: TaxonomyRead) {
        self.report_taxonomy = self.report_taxonomy.max(read);
    }

    /// Takes in what the options of a blast_formatter archive's first search object ask
    /// (`blast_formatter::ArchiveDatabases`): a taxid list, to which each database is restricted
    /// (the taxids of the database and the OIDs of each, traced), a filtering algorithm, whose
    /// description each database's names read, and their `program`, which decides what the
    /// run's report reads of the databases (`SubjectReads::of`; none where the
    /// archive was not read).
    pub(crate) fn note_archive_options(
        &mut self,
        taxid_list: bool,
        filtering: bool,
        program: Option<ProgramType>,
    ) {
        if let (Reader::BlastFormatter(report), Some(_)) = (self.reader, program) {
            self.note_formatter_reads(report.reads().of(program));
        }
        if taxid_list {
            self.taxids = true;
            self.taxid_oids = true;
        }
        if filtering {
            self.masks = self.masks.max(MaskUse::Algorithms);
        }
    }

    /// Takes in what a blast_formatter run reads of its archive's databases: where it opens them,
    /// the definition lines with the lookups of their ids, and the letters, as its report reads
    /// them. The reports that read the subjects' definition lines look their names up in the
    /// taxonomy name database (line WQA D35, the native open trace).
    fn note_formatter_reads(&mut self, reads: DatabaseReads) {
        self.opens &= reads.opens;
        let lookups = if reads.definition_lines {
            IdLookups::Held
        } else {
            IdLookups::None
        };
        self.headers = reads.definition_lines;
        self.letters = reads.letters;
        self.taxonomy = if reads.definition_lines {
            TaxonomyRead::Names
        } else {
            TaxonomyRead::None
        };
        self.string_index = lookups;
        self.gi_index = lookups;
        self.trace_index = lookups;
    }

    /// Takes in an id list of `kind` over the database (an option or an alias file's `GILIST`,
    /// `TILIST`, `SEQIDLIST` or `TAXIDLIST`): the files that look its ids up. A seqid list may
    /// hold ids of every kind: the string index, the GI and trace-id indexes and the LMDB file of
    /// the ids.
    pub(super) fn note_list(&mut self, kind: IdListKind) {
        match kind {
            IdListKind::Gi => self.gi_index = IdLookups::Asked,
            IdListKind::Ti => {
                self.trace_index = IdLookups::Asked;
                self.ti_list = true;
            }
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
    // NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:320-347
    /// The use that the run's options make, once they are all read: `blastdbcmd`'s mode, in
    /// the order of NCBI's `Run` (`-info`, then `-metadata`, then `-tax_info`, which looks the
    /// names up, then the retrieval of what `-entry`, `-entry_batch`, `-ipg`, `-ipg_batch`,
    /// `-taxids` or `-taxidlist` asks, which reads what its `-outfmt` and `-mask_sequence_with`
    /// ask of each sequence, the taxonomy's names among them, and widens `-taxids` and
    /// `-taxidlist` with `taxonomy4blast.sqlite3` (`x_InitBlastDB_TaxIdList`); traced); a search
    /// that ends at NCBI's XInclude error ([`DbUse::ending_at_xinclude`]); this use for any other
    /// program.
    pub(super) fn resolved(self) -> Self {
        let request = match self.reader {
            Reader::BlastDbCmd(request) => request,
            Reader::Search(_) if self.ends_at_xinclude() => return self.ending_at_xinclude(),
            _ => return self,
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
                taxonomy: TaxonomyRead::Names,
                ..self
            };
        }
        if !request.retrieves {
            return self;
        }
        let mut request = request;
        if request.batch {
            request.entries.merge(EntryKinds::ALL);
            request.batch_numeric = true;
        }
        let output = request.output;
        let asked = |flag: bool| {
            if flag {
                IdLookups::Asked
            } else {
                IdLookups::None
            }
        };
        let entry_only = !request.all_entries && !request.pigs && !request.taxids;
        let batch_string = request.batch_numeric && !request.get_dups;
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
            string_index: asked(request.entries.string || batch_string),
            gi_index: asked(request.entries.gi),
            trace_index: asked(request.entries.ti),
            numeric_fallback: request.entries.numeric && !batch_string,
            numeric_label: request.entries.numeric_label,
            ti_fallback: request.entries.ti_string_fallback,
            entry_only,
            entry_oid: request.entries.oid,
            ipg_index: request.pigs || request.entries.pig,
            taxids: request.taxids,
            taxid_oids: request.taxids,
            masks,
            taxonomy: if output.tax_names {
                TaxonomyRead::Names
            } else {
                TaxonomyRead::None
            },
            taxid_filter: request.taxids,
            ..self
        }
    }

    /// Whether the run is a search that ends at NCBI's XInclude error before it runs (`-outfmt` 13
    /// or 14 without a file `-out`, `blastinput::app::ends_at_xinclude`): its report reaches no
    /// subject.
    fn ends_at_xinclude(self) -> bool {
        matches!(self.reader, Reader::Search(report) if !report.reads())
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:255-258
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbgilistset.cpp:332-336
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb_lmdb.cpp:708-715
    /// The use of a search that ends at NCBI's XInclude error before it runs (`-outfmt` 13 or 14
    /// without a file `-out`, `UseXInclude`): the opening's files alone. It reads no header, no
    /// sequence and no length of its subjects, and looks up no id that they hold
    /// ([`IdLookups::Held`]); the lookups of its id lists ([`IdLookups::Asked`]) are made where
    /// NCBI's database is opened, before the error, and are kept, and so is the read of each OID's
    /// taxids (`.not`) of a negative taxid list (`negative_taxid_list`), which the opening makes to
    /// exclude its OIDs; a positive taxid list reads none there. Of a mask option it reads the
    /// algorithm tables that the formatter's resolution of the option reads
    /// ([`MaskUse::Algorithms`], `blastinput::database::open_names_at_formatter`), not
    /// the ranges (a database with GI masks: the `.nog`), which only its search reads. It opens no
    /// RPS file: `rpsblast` opens them at its search and `rpstblastn` where it sets its search up,
    /// after the XInclude check; `rpsblast`'s check of composition-based statistics before it
    /// (`CheckForFreqRatioFile`) only looks whether the first volume's `.freq` is there, as
    /// NCBI's does, and a file that is only looked at is not read: the log of a `-logfile` that
    /// names it is made before the check, by NCBI and by LOSAT, and the run ends without opening
    /// it. LOSAT's engines make the reads of the subjects' headers and of OID 0's length where
    /// NCBI makes its formatter (`blastinput::database::FormatterReads`, after the
    /// XInclude check; line D35-E1).
    fn ending_at_xinclude(self) -> Self {
        let asked = |lookups: IdLookups| {
            if lookups == IdLookups::Asked {
                IdLookups::Asked
            } else {
                IdLookups::None
            }
        };
        Self {
            headers: false,
            letters: false,
            lengths: false,
            string_index: asked(self.string_index),
            gi_index: asked(self.gi_index),
            trace_index: asked(self.trace_index),
            oid_taxids: self.oid_taxids && self.negative_taxid_list,
            masks: self.masks.min(MaskUse::Algorithms),
            rps: false,
            cdd_delta: false,
            ..self
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/repeats_filter_cxx.cpp:374-399
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_db_adapter.cpp:54-58
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:244-259
    /// The use of a database that the search opens inside it (`in_search`: BLASTN's
    /// `-filtering_db`, whose repeat search masks the queries, and `deltablast`'s `-rpsdb`, which
    /// its first round opens), as the run of use `run` reads it: this use where the run's search
    /// runs; where the run ends at NCBI's XInclude error before it runs
    /// ([`DbUse::ending_at_xinclude`]), no file of it, but for the domain database of
    /// `deltablast`'s `-show_domain_hits`, which NCBI and LOSAT open as a sequence database before
    /// the formatter is made: its opening alone ([`DbUse::ending_at_xinclude`], without the RPS
    /// files). Any other use is kept.
    pub(crate) fn opened_by(self, run: Self) -> Self {
        if !self.in_search || !run.ends_at_xinclude() {
            return self;
        }
        if self.cdd_delta && run.shows_domain_hits {
            return self.ending_at_xinclude();
        }
        Self {
            opens: false,
            ..self
        }
    }

    /// Whether the run has an `-entry_batch` whose ids are not read ([`CmdRequest::batch`]).
    pub(super) fn has_unread_entry_batch(self) -> bool {
        matches!(self.reader, Reader::BlastDbCmd(request) if request.batch)
    }

    /// This use with the ids of the run's `-entry_batch` read: their kinds `kinds`
    /// (`blastdbcmd::entry_batch_kinds`), in place of every kind; this use where the run has
    /// none.
    pub(crate) fn with_entry_batch(self, kinds: EntryKinds) -> Self {
        let Reader::BlastDbCmd(mut request) = self.reader else {
            return self;
        };
        if !request.batch {
            return self;
        }
        request.batch = false;
        request.batch_numeric |= kinds.numeric;
        request.entries.merge(kinds);
        Self {
            reader: Reader::BlastDbCmd(request),
            ..self
        }
    }

    /// The use of each database that the run's walk of a directory finds (`blastdbcmd -list`,
    /// `blastdbcheck -dir`, `seqdb::find::find`): `blastdbcmd` opens one
    /// only for the letters of its `-list_outfmt` that read it, and reads none of its sequences;
    /// `blastdbcheck` checks each as it checks its `-db`.
    pub(crate) fn walked(self) -> Self {
        match self.reader {
            Reader::BlastDbCmd(request) => Self {
                opens: request.list_opens,
                taxonomy: TaxonomyRead::None,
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
    /// discovery options, a blast_formatter `-outfmt` that the formatter refuses first or SAM of
    /// an archive that is not blastn's (`SubjectReads::of`).
    pub(crate) fn opens_database(self) -> bool {
        self.resolved().opens
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbisam.cpp:1201-1209
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:161-224
    // NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:190-196
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:1190-1206
    /// Whether the run can open the id index file `.<mol><ext>` (`ext` one of `si`, `sd`, `ni`,
    /// `nd`, `ti`, `td`) of a volume of version 5 (`version5`) or 4, where `has(ext)` tells whether
    /// the volume has the file `.<mol><ext>` as a regular file (line WQA D41).
    ///
    /// A run opens an id index only where the other file of its pair (`mate`) is there: with
    /// neither file, the file that `-logfile` makes leaves the pair incomplete, and the lookup
    /// reads neither. [`IdLookups::Asked`] opens the file then; [`IdLookups::Held`] opens a file of
    /// a pair that has both files ([`IndexRead::UnlessUnheld`]: unless `-logfile` names the file
    /// and the volume's sequences hold no id of its kind) and the missing file of a half pair where
    /// the volume's sequences hold that kind ([`IndexRead::IfHeld`]). A bare number that
    /// `blastdbcmd` asks (`x_GetOids`) opens the string index only where `GiToOidwFilterCheck`
    /// finds it in no volume ([`IndexRead::IfGiMisses`]). Version 5 volumes keep
    /// string and trace ids in LMDB and never read `.Xsi`/`.Xsd`, nor `.Xti`/`.Xtd` except for an
    /// alias `TILIST`. A tool that none of the others is opens every file.
    pub(super) fn reads_id_index(
        self,
        ext: &str,
        version5: bool,
        has: &dyn Fn(&str) -> bool,
    ) -> IndexRead {
        if self.tool {
            return IndexRead::Yes;
        }
        let (mate, lookups) = match ext {
            "si" | "sd" if version5 => return IndexRead::No,
            "si" | "sd" => {
                let mate = if ext == "si" { "sd" } else { "si" };
                let mut lookups = self.string_index;
                if lookups == IdLookups::None && self.ti_fallback && !(has("ti") && has("td")) {
                    lookups = IdLookups::Asked;
                }
                if lookups == IdLookups::None && self.numeric_fallback {
                    return if has(mate) {
                        IndexRead::IfGiMisses
                    } else {
                        IndexRead::No
                    };
                }
                (mate, lookups)
            }
            "ni" | "nd" => {
                let mate = if ext == "ni" { "nd" } else { "ni" };
                (mate, self.gi_index)
            }
            "ti" | "td" if version5 && !self.ti_list => return IndexRead::No,
            "ti" | "td" => {
                let mate = if ext == "ti" { "td" } else { "ti" };
                (mate, self.trace_index)
            }
            _ => return IndexRead::No,
        };
        match lookups {
            IdLookups::None => IndexRead::No,
            _ if !has(mate) => IndexRead::No,
            IdLookups::Asked => IndexRead::Yes,
            IdLookups::Held if has(ext) => IndexRead::UnlessUnheld,
            IdLookups::Held => IndexRead::IfHeld,
        }
    }

    /// Whether a `blastdbcmd -entry`/`-entry_batch` lookup can yield an OID from this volume (and
    /// thus open its `.hr` or `.sq` files). Always true outside `entry_only` mode or when the
    /// volume's index header could not be read (`!lmdb_known`). An ordinal id (`gnl|BL_ORD_ID|N`)
    /// is an OID only in a version 4 volume: a version 5 volume looks every accession up in its
    /// LMDB file, which holds no ordinal ids (NCBI 2.17.0 seqdbimpl.cpp:1237-1239, from
    /// blastdbcmd.cpp:203), so there it yields nothing. An id whose version 5 key is a number
    /// (`gi|N`) is looked up there as an accession of the LMDB file where no GI index finds it
    /// (blastdbcmd.cpp:186-197), so it can yield whatever the volume's GI index (an upper bound:
    /// what the LMDB file holds decides).
    pub(super) fn volume_can_yield_entries(
        self,
        version5: bool,
        lmdb_known: bool,
        has: &dyn Fn(&str) -> bool,
    ) -> bool {
        if !self.entry_only || !lmdb_known || (self.entry_oid && !version5) {
            return true;
        }
        if self.gi_index == IdLookups::Asked && has("ni") && has("nd") {
            return true;
        }
        if self.ipg_index && has("pi") && has("pd") {
            return true;
        }
        let asks_string_or_ti = self.string_index == IdLookups::Asked
            || self.trace_index == IdLookups::Asked
            || self.numeric_fallback
            || self.ti_fallback;
        if version5 {
            return asks_string_or_ti || self.numeric_label;
        }
        ((self.string_index == IdLookups::Asked || self.numeric_fallback || self.ti_fallback)
            && has("si")
            && has("sd"))
            || (self.trace_index == IdLookups::Asked && has("ti") && has("td"))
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

    /// What reading a database of this use reads of NCBI's taxonomy name database (`taxonomy`, in
    /// `blastdbcmd`'s mode: [`DbUse::resolved`]).
    pub(crate) fn database_taxonomy(self) -> TaxonomyRead {
        self.resolved().taxonomy
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:125-146
    /// What the run reads of NCBI's taxonomy name database along its search path
    /// (`taxdb::read_paths`): the most of what its databases' reading reads (`database`: the
    /// greatest [`DbUse::database_taxonomy`] of its databases' uses) and what its report reads
    /// without them (`report_taxonomy`), where its report reaches the subjects: NCBI's taxonomy
    /// name database is opened at the first lookup of a name (`CSeqDBTaxInfo`), which a search
    /// that ends at the XInclude error (`-outfmt 13` and `14` without a file `-out`) does not
    /// reach.
    pub(crate) fn taxonomy_names(self, database: TaxonomyRead) -> TaxonomyRead {
        if !self.ends_at_xinclude() {
            database.max(self.report_taxonomy)
        } else {
            TaxonomyRead::None
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2492-2503
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3820-3822
    /// Whether the run looks for `taxonomy4blast.sqlite3` on its search path to widen its taxonomy
    /// filter to the taxids below (`blastinput::db_filter`, `blastdbcmd -taxids`), whatever it
    /// reads of the database and whatever its report: a taxonomy filter of the run's own options
    /// (`taxid_filter`: a search's with `-db`, `db_given`; `blastdbcmd`'s retrieval) without
    /// `-no_taxid_expansion`.
    pub(crate) fn reads_taxonomy_tree(self) -> bool {
        let filter = match self.reader {
            Reader::BlastDbCmd(_) => self.resolved().taxid_filter,
            _ => self.taxid_filter && self.db_given,
        };
        filter && !self.no_taxid_expansion
    }

    /// Whether the run looks for a taxonomy file on its search path (`taxdb::read_paths`): the
    /// taxonomy name database ([`DbUse::taxonomy_names`] of `database`) or
    /// `taxonomy4blast.sqlite3` ([`DbUse::reads_taxonomy_tree`]).
    pub(crate) fn reads_taxonomy_files(self, database: TaxonomyRead) -> bool {
        self.taxonomy_names(database) != TaxonomyRead::None || self.reads_taxonomy_tree()
    }
}

/// The composition-based statistics mode of a `-comp_based_stats` value as RPS-BLAST reads it:
/// its first letter only, `D`/`d` and any unknown letter as 0, `T`/`t` as 1.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:836-865
pub(crate) fn rps_composition_mode(value: impl AsRef<[u8]>) -> u8 {
    match value.as_ref().first() {
        Some(b'1' | b'T' | b't') => 1,
        Some(b'2') => 2,
        Some(b'3') => 3,
        _ => 0,
    }
}

#[cfg(test)]
#[path = "db_use_tests.rs"]
mod tests;
