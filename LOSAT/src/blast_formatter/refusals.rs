//! What LOSAT's blast_formatter refuses, by name: the one list of its refusals. Each refusal
//! stops the run with LOSAT's message instead of writing something else; the manual's "What
//! LOSAT refuses" names each one (`cli::manual_refusals_tests`). No NCBI counterpart: NCBI's
//! blast_formatter writes every output format from binary, text and XML archives, fetches the
//! results of `-rid` from NCBI's servers and asks them for the sequences of a database it does
//! not open (LOSAT's search programs refuse `-remote` alike, line RG DECISIONS 7 and F3-5), and
//! on some archives that its own programs do not write it reads memory the archive does not
//! decide or aborts; on a stored message of severity Fatal it stops with a stack trace of its own
//! binary.

use crate::blastinput::app::output_format;
use crate::ncbi_app::Diag;

/// The output formats that blast_formatter writes; it refuses the others by name
/// (`Refusal::OutputFormat`).
pub(crate) const WRITTEN_FORMATS: [i32; 20] = [
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 20,
];

/// The name of the output formats of a `Refusal::NotCovered`: its words, the formats' numbers in
/// parentheses, and whether they name several formats (`are`) or one (`is`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct FormatsName {
    pub(crate) words: &'static str,
    pub(crate) several: bool,
}

/// The tabular formats' name in `Refusal::NotCovered`.
pub(crate) const TABULAR_FORMATS: FormatsName = FormatsName {
    words: "tabular output formats (6, 7, 10 and 20)",
    several: true,
};

/// The pairwise and query-anchored formats' name in `Refusal::NotCovered`.
pub(crate) const PAIRWISE_FORMATS: FormatsName = FormatsName {
    words: "pairwise and query-anchored output formats (0 to 4)",
    several: true,
};

/// The structured XML / JSON formats' name in `Refusal::NotCovered`.
pub(crate) const STRUCTURED_FORMATS: FormatsName = FormatsName {
    words: "structured XML and JSON output formats (5, 13, 14, 15 and 16)",
    several: true,
};

/// The name in `Refusal::NotCovered` of the formats that write the output format `number`: of the
/// refusals of the readers that the tabular, pairwise, structured, SAM and organism reports share
/// (`tabular::ObjectInputs::formats`).
pub(crate) fn formats_of(number: i32) -> FormatsName {
    if super::structured::is_structured(number) {
        STRUCTURED_FORMATS
    } else if (output_format::PAIRWISE..=output_format::FLAT_QUERY_ANCHORED_NO_IDENTITIES)
        .contains(&number)
    {
        PAIRWISE_FORMATS
    } else if number == output_format::SAM {
        SAM_FORMAT
    } else if number == output_format::TAX_FORMAT {
        ORGANISM_FORMAT
    } else {
        TABULAR_FORMATS
    }
}

/// The archive formats' name in `Refusal::NotCovered`: `-outfmt 11` in each encoding of
/// `ARCHIVE_FORMAT`.
pub(crate) const ARCHIVE_FORMATS: FormatsName = FormatsName {
    words: "archive output formats (11 in ASN.1 text, binary or XML)",
    several: true,
};

/// The SAM output format's name in `Refusal::NotCovered`.
pub(crate) const SAM_FORMAT: FormatsName = FormatsName {
    words: "SAM output format (17)",
    several: false,
};

/// The organism report's name in `Refusal::NotCovered`.
pub(crate) const ORGANISM_FORMAT: FormatsName = FormatsName {
    words: "organism report (18)",
    several: false,
};

/// The output formats of NCBI's blast_formatter (0 to 18 and 20; `-help`, probe P2.201): the
/// tests' list of the refusals (`documented`).
#[cfg(test)]
const NCBI_FORMATS: [i32; 20] = [
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 20,
];

/// A run that LOSAT's blast_formatter refuses.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum Refusal {
    /// `-rid`: the results of a search that NCBI's servers ran, which NCBI's blast_formatter
    /// fetches from them; refused where NCBI asks for them (the row of the one list of refused
    /// arguments, `ncbi_app::args::refusal`, read by `cli::run_refusal`).
    Rid,
    /// An output format of NCBI's blast_formatter that LOSAT's does not write
    /// (`WRITTEN_FORMATS`).
    OutputFormat(i32),
    /// The database of an archive (its name) that NCBI's database reader does not open with the
    /// archive's taxid list: NCBI's blast_formatter then asks NCBI's servers for its sequences.
    Database(String),
    /// A Seq-id of the archive (a subject of its Seq-aligns, or a row's query id, which
    /// `tabular::database_sequence` looks up) that its database (the name), opened here, does not
    /// hold, the id in FASTA form: NCBI's scope then asks NCBI's servers for its sequence (not for
    /// a local or SRA Seq-id, `tabular::asks_no_server`, whose subject the reports write as NCBI
    /// writes an empty Bioseq handle, `tabular::SubjectSource::NoBioseq`).
    NotInDatabase { database: String, id: String },
    /// An archive on which NCBI's code reads memory that the archive does not decide, follows a
    /// null pointer or aborts (`report::archive::read::Stop`, the format guess's undecided
    /// answer): what NCBI meets.
    Undecided(&'static str),
    /// A Seq-id, in FASTA form, whose aligned sequence neither the archive nor its database holds
    /// (`own_record`): a hit's of an object without a database, or a query's.
    LostSequence(String),
    /// Hits or masks whose query the archive does not tell (`Stop::HitsOutOfOrder`).
    HitsOutOfOrder,
    /// A form of a BLAST archive that LOSAT's reader does not read (its text).
    UnreadArchive(String),
    /// A stored message of the severity `Fatal`, whose post ends NCBI's program (`abort`).
    FatalMessage,
    /// `PRE_FETCH_SEQS_LIMIT=2147483647` with an output format that LOSAT writes (0 to 5, 8, 9, 12
    /// and 13 to 16; the run's number): NCBI's blast_formatter then loads each subject of the
    /// results through its data loaders (its BLAST database loader, or NCBI's servers where the
    /// database or the subjects lack one), which may post their own texts (decision C3-1 of line
    /// RG).
    Prefetch(i32),
    /// An archive of the mapper (its task, `mapr2g`), whose name NCBI's formatter maps back to
    /// the mapper; NCBI's programs write no such archive (PHI-BLAST's archives end with NCBI's
    /// engine error instead, `search_program::blast_type`).
    Program(&'static str),
    /// A value that LOSAT's encoder of the output format does not write yet
    /// (`report::serial::SerialError`), in an archive's results (`-outfmt 12`) or in its request
    /// or results (`-outfmt 11`, which writes the archive again), what it is and the format (a
    /// limit of LOSAT's writers, not of the input): the values the encoders leave unwritten (in 12
    /// a UTF8String, a NULL value and an OCTET STRING; a member read into a delay buffer). The
    /// bytes of the Seq-annot that went to the output before it stay written. A NaN or an infinite
    /// real number in `-outfmt 12` is not refused: NCBI's JSON stream throws there
    /// (`archive::write_streamed`, line RG X-evalue-nan, 2026-11-29).
    Unwritable(&'static str, i32),
    /// A form of a BLAST archive that a group of output formats (`format`: the tabular formats
    /// 6, 7, 10 and 20, the pairwise and query-anchored formats 0 to 4, or the archive formats of
    /// 11) refuses by name
    /// (decisions F3-13 and F3-19 of line RG, O9; the archive formats of `-outfmt 11`, PR 6b):
    /// translated programs in pairwise/query-anchored formats, queries given as locations (in
    /// the pairwise, query-anchored, tabular, structured XML and JSON, SAM and organism formats
    /// when neither the database nor the subjects hold one whose id is neither a local nor an
    /// SRA Seq-id, and in
    /// tabular and archive formats when their definition line is repaired or taxonomy lookups
    /// throw, or in the archive formats when a local or general id names a database sequence),
    /// Std-seg rows without query letters when no query field is asked, and sequences or rows whose
    /// ids NCBI's scope may find otherwise than LOSAT. What it is.
    NotCovered { format: FormatsName, what: String },
    /// A subject sequence of an archive of `-subject` sequences (`BL2SEQ_LEGACY` unset) whose
    /// letters NCBI's formatter reads in its search setup in a way that LOSAT does not reproduce
    /// (`archive::setup_subjects`): what it holds.
    SubjectSetup(String),
    /// `-outfmt 11` of an archive whose queries are a `seq-loc-list` with a location whose Seq-id,
    /// neither a local nor an SRA Seq-id, neither the archive's database nor its `-subject`
    /// sequences hold: NCBI's scope then asks NCBI's servers for it
    /// (`tabular::Located::Elsewhere`; the queries that they hold are written as NCBI writes
    /// them; such a local or SRA Seq-id is `Refusal::Undecided`).
    SeqLocQuery,
}

impl Refusal {
    /// The refusal's message (after `Error: `).
    pub(crate) fn reason(&self) -> String {
        match self {
            Refusal::Rid => crate::cli::run_refusal(super::PROGRAM, "rid"),
            Refusal::OutputFormat(number) => format!(
                "output format {number} is not supported by LOSAT's {} (it writes {})",
                super::PROGRAM,
                written_formats()
            ),
            Refusal::Database(name) => format!(
                "the database '{name}' of the BLAST archive cannot be opened here; NCBI BLAST+ \
                 then asks NCBI's servers for its sequences, which is not supported by LOSAT's {}",
                super::PROGRAM
            ),
            Refusal::NotInDatabase { database, id } => format!(
                "the Seq-id '{id}' of the BLAST archive is not in the database '{database}'; \
                 NCBI BLAST+ then asks NCBI's servers for its sequence, which is not supported by \
                 LOSAT's {}",
                super::PROGRAM
            ),
            Refusal::Undecided(what) => format!(
                "a BLAST archive on which NCBI BLAST+ has no defined result ({what}) is not \
                 supported by LOSAT's {}",
                super::PROGRAM
            ),
            Refusal::LostSequence(id) => format!(
                "the archive does not hold the sequence of {id} that was aligned (another sequence, \
                 or none, is stored under that id); run the search again with the wanted -outfmt"
            ),
            Refusal::HitsOutOfOrder => "the archive does not tell which query each hit or mask is of: \
                 queries have one Seq-id or like ones (such as gb|X| and gb|X.1|), or the hits are \
                 in another order than the queries; run the search again with the wanted -outfmt"
                .to_string(),
            Refusal::UnreadArchive(text) => format!(
                "a BLAST archive in a form that LOSAT does not read is not supported by LOSAT's \
                 {} ({text})",
                super::PROGRAM
            ),
            Refusal::FatalMessage => format!(
                "a BLAST archive with a stored message of severity Fatal, on which NCBI BLAST+ \
                 stops with exit status 255 and a stack trace of its own binary, is not supported \
                 by LOSAT's {}",
                super::PROGRAM
            ),
            Refusal::Prefetch(format) => format!(
                "PRE_FETCH_SEQS_LIMIT=2147483647, with which NCBI BLAST+ loads the subject \
                 sequences of output format {format} ahead (from NCBI's servers where the \
                 database lacks one), is not supported by LOSAT's {}",
                super::PROGRAM
            ),
            Refusal::Program(task) => format!(
                "a BLAST archive of {task} is not supported by LOSAT's {}",
                super::PROGRAM
            ),
            Refusal::Unwritable(what, format) => format!(
                "output format {format} of a BLAST archive with {what} in its {} is not \
                 supported by LOSAT's {}",
                if *format == 11 {
                    "request or its results"
                } else {
                    "results"
                },
                super::PROGRAM
            ),
            Refusal::SeqLocQuery => format!(
                "output format 11 of a BLAST archive whose queries are a list of sequence \
                 locations (seq-loc-list), when the id of a location is not in the local \
                 database or the subjects (NCBI BLAST+ then asks NCBI's servers for its \
                 sequence), is not supported by LOSAT's {}",
                super::PROGRAM
            ),
            Refusal::NotCovered { format, what } => format!(
                "the {} of a BLAST archive with {what} {} not supported by LOSAT's {}",
                format.words,
                if format.several { "are" } else { "is" },
                super::PROGRAM
            ),
            Refusal::SubjectSetup(what) => format!(
                "a BLAST archive with a -subject sequence with {what}, which NCBI BLAST+ reads \
                 when it sets up the subject sequences, is not supported by LOSAT's {}",
                super::PROGRAM
            ),
        }
    }

    /// Stops the run with the refusal, as LOSAT's refusals of NCBI's applications
    /// (`Diag::refuse`, exit status 1).
    pub(crate) fn refuse(&self, diag: &mut Diag) -> i32 {
        diag.refuse(&self.reason())
    }

    /// The words of the manual's section on blast_formatter (`docs/manual/src/refusals.md`) that
    /// name the refusal (the tests' check of the manual).
    #[cfg(test)]
    pub(crate) fn manual_words(&self) -> String {
        match self {
            Refusal::Rid => "`-rid`".to_string(),
            Refusal::OutputFormat(number) => format!("`{number}`"),
            Refusal::Database(_) => "cannot be opened".to_string(),
            Refusal::NotInDatabase { .. } => "does not hold".to_string(),
            Refusal::Undecided(_) => "no defined result".to_string(),
            Refusal::LostSequence(_) => "does not hold the sequence".to_string(),
            Refusal::HitsOutOfOrder => "in another order than the queries".to_string(),
            Refusal::UnreadArchive(_) => "form that LOSAT does not read".to_string(),
            Refusal::FatalMessage => "severity Fatal".to_string(),
            Refusal::Prefetch(_) => "`PRE_FETCH_SEQS_LIMIT=2147483647`".to_string(),
            Refusal::Program(_) => "mapper".to_string(),
            Refusal::Unwritable(_, 11) => "`-outfmt` `11` (request or results)".to_string(),
            Refusal::Unwritable(..) => "`12` (results)".to_string(),
            Refusal::SeqLocQuery => "seq-loc-list".to_string(),
            // The formats' name without their numbers (`tabular output formats`).
            Refusal::NotCovered { format, .. } => format
                .words
                .split(" (")
                .next()
                .unwrap_or(format.words)
                .to_string(),
            Refusal::SubjectSetup(_) => "sets up the subject sequences".to_string(),
        }
    }
}

impl std::fmt::Display for Refusal {
    /// The refusal's message (`Refusal::reason`): what `super::catch_all` writes after `Error: `.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.reason())
    }
}

impl std::error::Error for Refusal {}

/// The written formats as a list in words: `0, 1, 2, 3, 4, 6, ..., 12, 17, 18 and 20`.
fn written_formats() -> String {
    let names: Vec<String> = WRITTEN_FORMATS.iter().map(i32::to_string).collect();
    match names.split_last() {
        Some((last, [])) => last.clone(),
        Some((last, rest)) => format!("{} and {last}", rest.join(", ")),
        None => String::new(),
    }
}

/// The refusal of the output format `number`, which `extract_formatting` read: `None` for a
/// format that blast_formatter writes.
pub(crate) fn output_format(number: i32) -> Option<Refusal> {
    (!WRITTEN_FORMATS.contains(&number)).then_some(Refusal::OutputFormat(number))
}

/// One refusal of each kind, the output formats one by one: what the manual documents
/// (`cli::manual_refusals_tests`).
#[cfg(test)]
pub(crate) fn documented() -> Vec<Refusal> {
    let mut refusals = vec![Refusal::Rid];
    refusals.extend(NCBI_FORMATS.into_iter().filter_map(output_format));
    refusals.extend([
        Refusal::Database(String::new()),
        Refusal::NotInDatabase {
            database: String::new(),
            id: String::new(),
        },
        Refusal::Undecided(""),
        Refusal::LostSequence(String::new()),
        Refusal::HitsOutOfOrder,
        Refusal::UnreadArchive(String::new()),
        Refusal::FatalMessage,
        Refusal::Prefetch(0),
        Refusal::Program("mapr2g"),
        Refusal::Unwritable("", 11),
        Refusal::Unwritable("", 12),
        Refusal::SeqLocQuery,
        Refusal::NotCovered {
            format: TABULAR_FORMATS,
            what: String::new(),
        },
        Refusal::NotCovered {
            format: PAIRWISE_FORMATS,
            what: String::new(),
        },
        Refusal::NotCovered {
            format: STRUCTURED_FORMATS,
            what: String::new(),
        },
        Refusal::NotCovered {
            format: ARCHIVE_FORMATS,
            what: String::new(),
        },
        Refusal::NotCovered {
            format: SAM_FORMAT,
            what: String::new(),
        },
        Refusal::NotCovered {
            format: ORGANISM_FORMAT,
            what: String::new(),
        },
        Refusal::SubjectSetup(String::new()),
    ]);
    refusals
}

#[cfg(test)]
#[path = "refusals_tests.rs"]
mod refusals_tests;
