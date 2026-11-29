//! What LOSAT's blast_formatter refuses, by name: the one list of its refusals. Each refusal
//! stops the run with LOSAT's message instead of writing something else; the manual's "What
//! LOSAT refuses" names each one (`cli::manual_refusals_tests`). No NCBI counterpart: NCBI's
//! blast_formatter writes every output format from binary, text and XML archives, fetches the
//! results of `-rid` from NCBI's servers and asks them for the sequences of a database it does
//! not open (LOSAT's search programs refuse `-remote` alike, line RG DECISIONS 7 and F3-5), and
//! on some archives that its own programs do not write it reads memory the archive does not
//! decide or aborts; on a stored message of severity Fatal it stops with a stack trace of its own
//! binary.

use crate::ncbi_app::Diag;

/// The output formats that blast_formatter writes; it refuses the others by name
/// (`Refusal::OutputFormat`).
pub(crate) const WRITTEN_FORMATS: [i32; 18] =
    [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 20];

/// The tabular formats' name in `Refusal::NotCovered`.
pub(crate) const TABULAR_FORMATS: &str = "tabular output formats (6, 7, 10 and 20)";

/// The pairwise and query-anchored formats' name in `Refusal::NotCovered`.
pub(crate) const PAIRWISE_FORMATS: &str = "pairwise and query-anchored output formats (0 to 4)";

/// The structured XML / JSON formats' name in `Refusal::NotCovered`.
pub(crate) const STRUCTURED_FORMATS: &str =
    "structured XML and JSON output formats (5, 13, 14, 15 and 16)";

/// The archive formats' name in `Refusal::NotCovered`: `-outfmt 11` in each encoding of
/// `ARCHIVE_FORMAT`.
pub(crate) const ARCHIVE_FORMATS: &str = "archive output formats (11 in ASN.1 text, binary or XML)";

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
    /// archive's taxid list, or a Seq-align subject id (`missing`, in FASTA form) that the
    /// opened database does not hold and that NCBI's GenBank loader asks for
    /// (`tabular::database_sequence`; a local or `SRA` id that nothing holds is written, the
    /// unheld id of `tabular::Subjects::unheld`): NCBI's blast_formatter then asks NCBI's
    /// servers for its sequences.
    Database {
        name: String,
        missing: Option<String>,
    },
    /// An archive on which NCBI's code reads memory that the archive does not decide, follows a
    /// null pointer or aborts (`report::archive::read::Stop`, the format guess's undecided
    /// answer): what NCBI meets.
    Undecided(std::borrow::Cow<'static, str>),
    /// A form of a BLAST archive that LOSAT's reader does not read (its text).
    UnreadArchive(String),
    /// A stored message of the severity `Fatal`, whose post ends NCBI's program (`abort`).
    FatalMessage,
    /// `PRE_FETCH_SEQS_LIMIT=2147483647` with output format 8, 9 or 12: NCBI's blast_formatter
    /// then loads each subject of the results through its data loaders (its BLAST database
    /// loader, or NCBI's servers where the database or the subjects lack one), which may post
    /// their own texts (decision C3-1 of line RG), where it loads none without the variable
    /// (`s_IsPrefetchFormat`). In the other formats `INT_MAX` loads as no value does
    /// (`s_PreFetchSeqs`, blast_app_util.cpp:728-734; probe 5A2-1 F1).
    Prefetch,
    /// An archive of the mapper (its task, `mapr2g`), whose name NCBI's formatter maps back to
    /// the mapper; NCBI's programs write no such archive (PHI-BLAST's archives end with NCBI's
    /// engine error instead, `search_program::blast_type`).
    Program(&'static str),
    /// A value that LOSAT's encoder of the output format does not write yet
    /// (`report::serial::SerialError`), in an archive's results (`-outfmt 12`) or in its request
    /// or results (`-outfmt 11`, which writes the archive again), what it is and the format (a
    /// limit of LOSAT's writers, not of the input): a NaN or an infinite real
    /// number in `-outfmt 12`, at which NCBI stops with an error of its JSON stream (agent C6 of
    /// line RG item F3, 2026-11-23, `remaining-gaps-20261112/F/f3/tmp/c6/pd`; in 9 NCBI writes
    /// its one special octet, as LOSAT's ASN.1 binary encoder does), and the values the encoders
    /// leave unwritten (in 12 a UTF8String, a NULL value and an OCTET STRING; a member read into
    /// a delay buffer). The bytes of the Seq-annot that went to the output before it stay
    /// written.
    Unwritable(&'static str, i32),
    /// A form of a BLAST archive that a group of output formats (`format`: the tabular formats
    /// 6, 7, 10 and 20, the pairwise and query-anchored formats 0 to 4, or the archive formats of
    /// 11) refuses by name
    /// (decisions F3-13 and F3-19 of line RG, O9; the archive formats of `-outfmt 11`, PR 6b):
    /// translated programs in pairwise/query-anchored formats, queries given as locations (in
    /// pairwise formats, in tabular formats when neither the database nor the subjects hold them
    /// (a local id's rows, which NCBI writes without the query's sequence, among them), and in
    /// tabular and archive formats when their definition line is repaired or taxonomy lookups
    /// throw, or in the archive formats when a local or general id names a database sequence),
    /// Std-seg rows without query letters when no query field is asked, and sequences or rows whose
    /// ids NCBI's scope may find otherwise than LOSAT. What it is.
    NotCovered { format: &'static str, what: String },
    /// A subject sequence of an archive of `-subject` sequences (`BL2SEQ_LEGACY` unset) whose
    /// letters NCBI's formatter reads in its search setup in a way that LOSAT does not reproduce
    /// (`archive::setup_subjects`): what it holds.
    SubjectSetup(String),
    /// `-outfmt 11` of an archive whose queries are a `seq-loc-list` with a location whose Seq-id
    /// neither the archive's database nor its `-subject` sequences hold: NCBI's scope then asks
    /// NCBI's servers for it (`tabular::Located::Elsewhere`; the queries that they hold are
    /// written as NCBI writes them).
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
            Refusal::Database {
                name,
                missing: None,
            } => format!(
                "the database '{name}' of the BLAST archive cannot be opened here; NCBI BLAST+ \
                 then asks NCBI's servers for its sequences, which is not supported by LOSAT's {}",
                super::PROGRAM
            ),
            Refusal::Database {
                name,
                missing: Some(id),
            } => format!(
                "the subject {id} of the BLAST archive, which its database '{name}' does not \
                 hold (NCBI BLAST+ then asks NCBI's servers for its sequence), is not supported \
                 by LOSAT's {}",
                super::PROGRAM
            ),
            Refusal::Undecided(what) => format!(
                "a BLAST archive on which NCBI BLAST+ has no defined result ({what}) is not \
                 supported by LOSAT's {}",
                super::PROGRAM
            ),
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
            Refusal::Prefetch => format!(
                "PRE_FETCH_SEQS_LIMIT=2147483647, with which NCBI BLAST+ loads the subject \
                 sequences of output formats 8, 9 and 12 ahead (from NCBI's servers where the \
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
                "the {format} of a BLAST archive with {what} are not supported by LOSAT's {}",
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
            Refusal::Database { missing: None, .. } => "cannot be opened".to_string(),
            Refusal::Database {
                missing: Some(_), ..
            } => "does not hold".to_string(),
            Refusal::Undecided(_) => "no defined result".to_string(),
            Refusal::UnreadArchive(_) => "form that LOSAT does not read".to_string(),
            Refusal::FatalMessage => "severity Fatal".to_string(),
            Refusal::Prefetch => "`PRE_FETCH_SEQS_LIMIT=2147483647`".to_string(),
            Refusal::Program(_) => "mapper".to_string(),
            Refusal::Unwritable(_, 11) => "`-outfmt` `11` (request or results)".to_string(),
            Refusal::Unwritable(..) => "`12` (results)".to_string(),
            Refusal::SeqLocQuery => "seq-loc-list".to_string(),
            // The formats' name without their numbers (`tabular output formats`).
            Refusal::NotCovered { format, .. } => {
                format.split(" (").next().unwrap_or(format).to_string()
            }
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

/// The written formats as a list in words: `6, 7, 8, 9, 10, 11, 12 and 20`.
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
        Refusal::Database {
            name: String::new(),
            missing: None,
        },
        Refusal::Database {
            name: String::new(),
            missing: Some(String::new()),
        },
        Refusal::Undecided("".into()),
        Refusal::UnreadArchive(String::new()),
        Refusal::FatalMessage,
        Refusal::Prefetch,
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
        Refusal::SubjectSetup(String::new()),
    ]);
    refusals
}

#[cfg(test)]
#[path = "refusals_tests.rs"]
mod refusals_tests;
