//! The tabular reports with a field list (outfmt 6, 7, 10 and 20 with `-outfmt "<n> <fields>"`
//! or `delim=`): NCBI's `CBlastTabularInfo`, shared by the programs. A program's adapter hands
//! over, for each HSP of a query's final hit list in report order, the values of the HSP
//! (`TabularHsp`), its subject (`TabularSubject`) and its query (`TabularQuery`); this module
//! reads the field list, writes the comment lines of outfmt 7, the header line of outfmt 20 and
//! the rows.
//!
//! `TabularSpec::of_app` returns `None` for the default reports (outfmt 6 and 7 with the `std`
//! fields and a tab; for blastn, whose text also names no score, `InsertedScores`): BLASTX writes
//! them here too (`TabularSpec::std`), the other programs with their own writers.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:770-786

use std::io::{self, Write};

use crate::blastinput::app::{FormatChoice, ReportFormat};
use crate::common::GapEditOp;
use crate::config::ScoringMatrix;
use crate::report::outfmt6::{
    format_percent_identity_ncbi, write_bitscore_ncbi, write_evalue_ncbi_tabular_raw,
    write_outfmt7_query_line,
};
use crate::report::serial::seqalign::{has_any_end_gaps, ops_span_len, row_end_gaps, AlignRow};

/// NCBI's `ETabularField`: the fields of a tabular report.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum TabularField {
    QuerySeqId,
    QueryGi,
    QueryAccession,
    QueryAccessionVersion,
    QueryLength,
    SubjectSeqId,
    SubjectAllSeqIds,
    SubjectGi,
    SubjectAllGis,
    SubjectAccession,
    SubjectAccessionVersion,
    SubjectAllAccessions,
    SubjectLength,
    QueryStart,
    QueryEnd,
    SubjectStart,
    SubjectEnd,
    QuerySeq,
    SubjectSeq,
    Evalue,
    BitScore,
    Score,
    AlignmentLength,
    PercentIdentical,
    NumIdentical,
    Mismatches,
    Positives,
    GapOpenings,
    Gaps,
    PercentPositives,
    Frames,
    QueryFrame,
    SubjectFrame,
    Btop,
    SubjectTaxId,
    SubjectSciName,
    SubjectCommonName,
    SubjectBlastName,
    SubjectSuperKingdom,
    SubjectTaxIds,
    SubjectSciNames,
    SubjectCommonNames,
    SubjectBlastNames,
    SubjectSuperKingdoms,
    SubjectTitle,
    SubjectAllTitles,
    SubjectStrand,
    QueryCovSubject,
    QueryCovHsp,
    QueryCovUniqSubject,
}

use TabularField::*;

/// The field names of `-outfmt` (`sc_FormatSpecifiers`) and the names of outfmt 7's
/// `# Fields:` line (`PrintFieldNames`), by field.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/format_flags.cpp:44-198
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1111-1236
const FIELDS: [(&str, TabularField, &str); 50] = [
    ("qseqid", QuerySeqId, "query id"),
    ("qgi", QueryGi, "query gi"),
    ("qacc", QueryAccession, "query acc."),
    ("qaccver", QueryAccessionVersion, "query acc.ver"),
    ("qlen", QueryLength, "query length"),
    ("sseqid", SubjectSeqId, "subject id"),
    ("sallseqid", SubjectAllSeqIds, "subject ids"),
    ("sgi", SubjectGi, "subject gi"),
    ("sallgi", SubjectAllGis, "subject gis"),
    ("sacc", SubjectAccession, "subject acc."),
    ("saccver", SubjectAccessionVersion, "subject acc.ver"),
    ("sallacc", SubjectAllAccessions, "subject accs."),
    ("slen", SubjectLength, "subject length"),
    ("qstart", QueryStart, "q. start"),
    ("qend", QueryEnd, "q. end"),
    ("sstart", SubjectStart, "s. start"),
    ("send", SubjectEnd, "s. end"),
    ("qseq", QuerySeq, "query seq"),
    ("sseq", SubjectSeq, "subject seq"),
    ("evalue", Evalue, "evalue"),
    ("bitscore", BitScore, "bit score"),
    ("score", Score, "score"),
    ("length", AlignmentLength, "alignment length"),
    ("pident", PercentIdentical, "% identity"),
    ("nident", NumIdentical, "identical"),
    ("mismatch", Mismatches, "mismatches"),
    ("positive", Positives, "positives"),
    ("gapopen", GapOpenings, "gap opens"),
    ("gaps", Gaps, "gaps"),
    ("ppos", PercentPositives, "% positives"),
    ("frames", Frames, "query/sbjct frames"),
    ("qframe", QueryFrame, "query frame"),
    ("sframe", SubjectFrame, "sbjct frame"),
    ("btop", Btop, "BTOP"),
    ("staxid", SubjectTaxId, "subject tax id"),
    ("ssciname", SubjectSciName, "subject sci name"),
    ("scomname", SubjectCommonName, "subject com names"),
    ("sblastname", SubjectBlastName, "subject blast name"),
    ("sskingdom", SubjectSuperKingdom, "subject super kingdom"),
    ("staxids", SubjectTaxIds, "subject tax ids"),
    ("sscinames", SubjectSciNames, "subject sci names"),
    ("scomnames", SubjectCommonNames, "subject com names"),
    ("sblastnames", SubjectBlastNames, "subject blast names"),
    ("sskingdoms", SubjectSuperKingdoms, "subject super kingdoms"),
    ("stitle", SubjectTitle, "subject title"),
    ("salltitles", SubjectAllTitles, "subject titles"),
    ("sstrand", SubjectStrand, "subject strand"),
    ("qcovs", QueryCovSubject, "% query coverage per subject"),
    ("qcovhsp", QueryCovHsp, "% query coverage per hsp"),
    (
        "qcovus",
        QueryCovUniqSubject,
        "% query coverage per uniq subject",
    ),
];

/// Each field's `-outfmt` name and its name on outfmt 7's `# Fields:` line, in `FIELDS`' order
/// (NCBI's): the columns that LOSAT Web offers (its `describe`).
pub fn field_names() -> impl Iterator<Item = (&'static str, &'static str)> {
    FIELDS.iter().map(|&(name, _, header)| (name, header))
}

/// The fields of `std` and of a list without a known field.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/format_flags.cpp:38-43
pub const STD_FIELDS: [TabularField; 12] = [
    QueryAccessionVersion,
    SubjectAccessionVersion,
    PercentIdentical,
    AlignmentLength,
    Mismatches,
    GapOpenings,
    QueryStart,
    QueryEnd,
    SubjectStart,
    SubjectEnd,
    Evalue,
    BitScore,
];

impl TabularField {
    /// The field of an `-outfmt` field name.
    pub fn from_name(name: &str) -> Option<Self> {
        FIELDS
            .iter()
            .find(|(spec, _, _)| *spec == name)
            .map(|&(_, field, _)| field)
    }

    fn entry(self) -> &'static (&'static str, TabularField, &'static str) {
        &FIELDS[self as usize]
    }

    /// The field's bit in a set of fields (`TabularSpec::has_any`): every field is one of the
    /// `FIELDS`, by its index (`fields_follow_ncbis_rules`).
    #[inline]
    const fn bit(self) -> u64 {
        const _: () = assert!(FIELDS.len() <= u64::BITS as usize);
        1 << self as u32
    }

    /// The set of `fields` (`bit`), for a group of fields known when compiling.
    const fn set_of(fields: &[TabularField]) -> u64 {
        let mut set = 0;
        let mut index = 0;
        while index < fields.len() {
            set |= fields[index].bit();
            index += 1;
        }
        set
    }

    /// The `-outfmt` name (outfmt 20's header line).
    pub fn name(self) -> &'static str {
        self.entry().0
    }

    /// The name on outfmt 7's `# Fields:` line.
    pub fn header_name(self) -> &'static str {
        self.entry().2
    }
}

/// NCBI's field list of a custom specification (`x_SetFieldsToShow`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:70-99
pub fn parse_fields(spec: impl AsRef<[u8]>) -> Vec<TabularField> {
    let mut fields: Vec<TabularField> = Vec::new();
    let add = |fields: &mut Vec<TabularField>, field| {
        if !fields.contains(&field) {
            fields.push(field);
        }
    };
    for token in spec.as_ref().split(|&b| b == b' ') {
        let Ok(token) = std::str::from_utf8(token) else {
            continue;
        };
        if token == "std" {
            for field in STD_FIELDS {
                add(&mut fields, field);
            }
        } else if let Some(name) = token.strip_prefix('-') {
            if let Some(field) = TabularField::from_name(name) {
                fields.retain(|shown| *shown != field);
            }
        } else if let Some(field) = TabularField::from_name(token) {
            add(&mut fields, field);
        }
    }
    if fields.is_empty() {
        fields = STD_FIELDS.to_vec();
    }
    fields
}

/// NCBI's check that a custom delimiter is not the separator of a field's entries.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2753-2792
/// Returns NCBI's message; the field list (`spec`) is searched as text, as NCBI does.
pub fn custom_delimiter_conflict(
    spec: impl AsRef<[u8]>,
    delimiter: impl AsRef<[u8]>,
) -> Option<String> {
    let spec = crate::ncbi_str::truncate_spaces(spec.as_ref());
    if spec.is_empty() {
        return None;
    }
    let delimiter = delimiter.as_ref();
    let contains = |needle: &str| spec.windows(needle.len()).any(|w| w == needle.as_bytes());
    let (shown, field) = match delimiter {
        b";" => (
            ";",
            [
                "sallseqid",
                "staxids",
                "sscinames",
                "scomnames",
                "sblastnames",
                "sskingdoms",
            ]
            .into_iter()
            .find(|field| contains(field)),
        ),
        b"/" => ("/", Some("frames").filter(|field| contains(field))),
        b"<>" => ("<>", Some("salltitles").filter(|field| contains(field))),
        _ => return None,
    };
    let field = field?;
    Some(format!(
        "Your custom record separator ({shown}) is also used by the format specifier ({field}) to separate multiple entries. Please use a different record separator (delim keyword)."
    ))
}

/// Which of the tabular reports.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TabularKind {
    /// outfmt 6.
    Tabular,
    /// outfmt 7: comment lines before each query's rows and after the last query.
    Commented,
    /// outfmt 10.
    Csv,
    /// outfmt 20: outfmt 10 after a line of the field names.
    CsvWithHeader,
    /// outfmt 18, the organism report (`report::tax_report`): no fields; it reads the final hit
    /// lists as the tabular reports do (NCBI's `PrintOneResultSet` writes it after the same
    /// checks of the results, from the same Seq-align set), and each subject's Bioseq,
    /// definition lines and the names of their taxids.
    TaxReport,
}

/// A tabular report with its field list and delimiter.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TabularSpec {
    pub kind: TabularKind,
    pub fields: Vec<TabularField>,
    /// The field delimiter of the rows (and of outfmt 20's header line).
    pub delimiter: Vec<u8>,
    /// The scores that NCBI computes for the field list's text; blastn's writer reads them.
    pub scores: InsertedScores,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:815-825
/// The scores of a subject that NCBI computes before a query's rows (`InsertSubjectScores`): it
/// searches the text of the field list for `qcovs` and `qcovus`, so a token that names no field
/// (`xqcovs`) or takes one away (`-qcovs`) computes the score too, which no row then shows, and
/// a score that throws ends the run as if it were shown.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct InsertedScores {
    /// `GetMasterCoverage` (`eQueryCovPerSubj`).
    pub qcovs: bool,
    /// `GetUniqSeqCoverage` (`eQueryCovPerUniqSubj`), which NCBI computes for blastn alone.
    pub qcovus: bool,
}

impl InsertedScores {
    /// The scores of the field list `text` (after the format number, without the delimiter).
    pub fn of_text(text: &[u8]) -> Self {
        Self {
            qcovs: text.windows(5).any(|part| part == b"qcovs"),
            qcovus: text.windows(6).any(|part| part == b"qcovus"),
        }
    }

    /// Whether `InsertSubjectScores` runs.
    pub fn any(self) -> bool {
        self.qcovs || self.qcovus
    }
}

/// What a program's adapter must give the writer besides the values every row has.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct TabularNeeds {
    /// The alignment rows (`TabularHsp::rows`): `qseq`, `sseq`, `btop`, `positive`, `ppos`.
    pub rows: bool,
    /// `qcovs` (`TabularSubject::qcovs`).
    pub qcovs: bool,
    /// `qcovus` (`TabularSubject::qcovus`).
    pub qcovus: bool,
    /// Any of the taxonomy fields (`TabularSubject::taxonomy`).
    pub taxonomy: bool,
    /// The taxonomy names (singular or plural), which need the taxonomy database.
    pub taxonomy_names: bool,
    /// The fields of every definition line (`sallseqid`, `sallgi`, `sallacc`, `salltitles`).
    pub all_deflines: bool,
}

/// Whether `program`'s tabular report of the field list `spec` reads the sequence that NCBI's
/// formatter finds by a subject's Seq-align id ([`TabularSpec::reads_subject`]); `None` is the
/// default field list, whose `saccver` reads it.
pub fn reads_subject(spec: Option<&TabularSpec>, program: crate::blastinput::app::Program) -> bool {
    spec.is_none_or(|spec| spec.reads_subject(program))
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1006-1020
/// Whether a tabular report of `spec` (`None`: the default fields) prints identities (`nident`,
/// `pident`, `mismatch`) without its rows (none of the fields of `TabularNeeds::rows`), which
/// NCBI counts on the letters of the subject's Bioseq and TBLASTN's tables then on the search's
/// (`common::database::HolderTables::search_identities`, which `ShownHolders::shown` reads for a
/// holder of other letters); with the rows they count the rows' letters.
pub fn prints_identities(spec: Option<&TabularSpec>) -> bool {
    spec.is_none_or(|spec| {
        spec.has_any(&[
            TabularField::NumIdentical,
            TabularField::PercentIdentical,
            TabularField::Mismatches,
        ]) && !spec.needs().rows
    })
}

/// [`TabularSpec::writes_rows`] of a tabular report of `spec`, `None` for the default fields:
/// the one rule by which the programs make (and refuse) the tabular subject ids of a report.
pub fn writes_rows(spec: Option<&TabularSpec>) -> bool {
    spec.is_none_or(TabularSpec::writes_rows)
}

/// Which rows of a tabular report read the subject's Bioseq in NCBI's formatter
/// (`TabularSpec::subject_fetch`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SubjectFetch {
    /// No row.
    Never,
    /// Every row.
    Every,
    /// The rows whose HSP has identities by the engine's count (the Seq-align's `num_ident`):
    /// `nident` is the only field that enters NCBI's alignment block. This tells only where NCBI
    /// loads the subject (its messages and the ends of the run at a load that throws); the row
    /// prints its count either way ([`TabularSpec::shows_counts`]).
    WithIdentities,
}

impl SubjectFetch {
    /// Whether the row of an HSP with the engine's identities `num_ident` reads the subject.
    pub fn reads(self, num_ident: usize) -> bool {
        match self {
            Self::Never => false,
            Self::Every => true,
            Self::WithIdentities => num_ident > 0,
        }
    }

    /// The rows that this report or `other` reads, for both.
    pub fn or(self, other: Self) -> Self {
        match (self, other) {
            (one, other) if one == other => one,
            (Self::Never, rows) | (rows, Self::Never) => rows,
            _ => Self::Every,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:612-660
// (`CBlastFormatUtil::InsertSubjectScores`: after a group's first Seq-align it takes the following
// ones whose subject id `Match`es that first id, and stores the coverage of the whole group on the
// first; `CBlastTabularInfo::x_SetQueryCovSubject`, tabular.cpp:707-719, writes it on the later
// rows of the same FASTA id and `N/A` on the others).
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:808-811
/// The subject ids that a tabular report prints of those that NCBI's `GetSeqIdList` makes, in
/// which the first word of the subject Bioseq's generated title can replace an id
/// (`ParsedSubject::check_printed_word`): `sseqid`, `sacc` and `saccver` of the subject (the
/// default fields print `saccver`), `sallseqid` and `sallacc` of every definition line
/// (`sallgi` prints the GIs, `salltitles` the stored titles).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct PrintedIds {
    /// `sseqid`, `sacc`, `saccver`.
    pub subject: bool,
    /// `sallseqid`, `sallacc`.
    pub all: bool,
}

impl PrintedIds {
    /// The ids of the report of `spec`, `None` for the default fields; none of the organism
    /// report (`TabularSpec::writes_rows`).
    pub fn of(spec: Option<&TabularSpec>) -> Self {
        let Some(spec) = spec else {
            return Self {
                subject: true,
                all: false,
            };
        };
        if !spec.writes_rows() {
            return Self::default();
        }
        Self {
            subject: spec.has_any(&[
                TabularField::SubjectSeqId,
                TabularField::SubjectAccession,
                TabularField::SubjectAccessionVersion,
            ]),
            all: spec.has_any(&[
                TabularField::SubjectAllSeqIds,
                TabularField::SubjectAllAccessions,
            ]),
        }
    }

    /// The ids that either report prints.
    pub fn or(self, other: Self) -> Self {
        Self {
            subject: self.subject || other.subject,
            all: self.all || other.all,
        }
    }
}

impl TabularNeeds {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:812-824
    /// Whether the rows of `program`'s table count following subjects whose Seq-align ids match
    /// as one subject (`ParsedShown::joined`): with `qcovs`, and with `qcovus` in BLASTN's, the
    /// one program for which NCBI makes that coverage. The other programs' rows show `N/A` for
    /// it, whatever the subjects beside theirs are.
    pub fn joins_subjects(&self, program: crate::blastinput::app::Program) -> bool {
        self.qcovs || (self.qcovus && program == crate::blastinput::app::Program::Blastn)
    }
}

impl TabularSpec {
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:245-249
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:501-505
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:283-288
    // NCBI reference (598d8ae6): c++/src/app/blast/rpsblast_app.cpp:186-189
    // NCBI reference (598d8ae6): c++/src/app/blast/rpstblastn_app.cpp:183-186
    /// The tabular report of `format` with the custom specification of `choice` as the formatter
    /// of `app`'s application writes it, or `None` for a format that is not tabular and for the
    /// default outfmt 6 and 7 (the `std` fields and a tab), which BLASTX writes with `std`'s spec
    /// and the other programs with their own writers. For blastn a text that names a score
    /// (`std -qcovs`, `InsertedScores`) is not the default: the score can throw there, for an HSP
    /// that starts left of its record (`left_of_query.rs`), which the other programs never report.
    /// The applications of blastn, blastp, blastx, tblastn (PSI-TBLASTN too) and tblastx hand
    /// `-outfmt`'s custom delimiter to their formatter (`SetCustomDelimiter`, blastn_app.cpp:254,
    /// blastx_app.cpp:250, tblastn_app.cpp:266, tblastx_app.cpp:169); psiblast's, deltablast's,
    /// rpsblast's and rpstblastn's never do, so their reports keep the format's own delimiter, the
    /// tab or the comma (blast_format.cpp:783-785 above), and a `delim=` with the `std` fields
    /// leaves the default outfmt 6 and 7 (`None`). Their `delim=` is still checked against the
    /// fields (`custom_delimiter_conflict`). The one reading of a tabular `-outfmt` value, of the
    /// command line and the library, for every program: no other function makes a spec of a format
    /// choice.
    pub fn of_app(
        format: ReportFormat,
        choice: &FormatChoice,
        app: crate::report::archive::options::RequestKind,
    ) -> Option<Self> {
        use crate::report::archive::options::RequestKind;
        let delimiter: &[u8] = match app {
            RequestKind::Psiblast
            | RequestKind::Phiblastp
            | RequestKind::Deltablast
            | RequestKind::Rpsblast
            | RequestKind::Rpstblastn => b"",
            RequestKind::Blastn
            | RequestKind::Blastp
            | RequestKind::Blastx
            | RequestKind::Tblastn
            | RequestKind::PsiTblastn
            | RequestKind::Tblastx => &choice.delimiter,
        };
        Self::of_fields(
            format,
            &choice.spec,
            delimiter,
            matches!(app, RequestKind::Blastn),
        )
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:425
    /// The tabular report (outfmt 6, 7, 10, 20) of blast_formatter's `-outfmt` `choice`:
    /// blast_formatter hands its custom delimiter to its formatter for every program
    /// (`SetCustomDelimiter`), and the `std` fields with a tab are `std`'s spec. `None` for a
    /// format that is not tabular (outfmt 18 included).
    pub fn of_formatter(choice: &FormatChoice) -> Option<Self> {
        let format = ReportFormat::from_number(choice.number)?;
        if !matches!(
            format,
            ReportFormat::Tabular
                | ReportFormat::TabularWithComments
                | ReportFormat::CommaSeparatedValues
                | ReportFormat::CommaSeparatedValuesWithHeader
        ) {
            return None;
        }
        Some(
            Self::of_fields(format, &choice.spec, &choice.delimiter, false)
                .unwrap_or_else(|| Self::std(format == ReportFormat::TabularWithComments).clone()),
        )
    }

    /// [`TabularSpec::of_app`] with the delimiter `delimiter` (empty: the format's own).
    /// `scores_throw`: a text that names a score is not the default report.
    fn of_fields(
        format: ReportFormat,
        spec: &[u8],
        delimiter: &[u8],
        scores_throw: bool,
    ) -> Option<Self> {
        let (kind, default_delimiter): (_, &[u8]) = match format {
            ReportFormat::Tabular => (TabularKind::Tabular, b"\t"),
            ReportFormat::TabularWithComments => (TabularKind::Commented, b"\t"),
            ReportFormat::CommaSeparatedValues => (TabularKind::Csv, b","),
            ReportFormat::CommaSeparatedValuesWithHeader => (TabularKind::CsvWithHeader, b","),
            // NCBI's `ParseFormattingString` keeps no field list for outfmt 18.
            ReportFormat::TaxFormat => {
                return Some(TabularSpec {
                    kind: TabularKind::TaxReport,
                    fields: Vec::new(),
                    delimiter: Vec::new(),
                    scores: InsertedScores::default(),
                })
            }
            _ => return None,
        };
        let fields = parse_fields(spec);
        let scores = InsertedScores::of_text(spec);
        let delimiter = if delimiter.is_empty() {
            default_delimiter
        } else {
            delimiter
        }
        .to_vec();
        let default_report = matches!(kind, TabularKind::Tabular | TabularKind::Commented)
            && fields == STD_FIELDS
            && delimiter == b"\t"
            && !(scores_throw && scores.any());
        (!default_report).then_some(TabularSpec {
            kind,
            fields,
            delimiter,
            scores,
        })
    }

    /// The default report of outfmt 6 or 7 (`commented`): the `std` fields and a tab, for which
    /// `of_app` gives `None` (BLASTX writes it with this module as any field list,
    /// `algorithm::blastx::args::ResolvedOptions::tabular_report`). Made once per process.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:78-81
    pub fn std(commented: bool) -> &'static TabularSpec {
        static TABULAR: std::sync::OnceLock<&'static TabularSpec> = std::sync::OnceLock::new();
        static COMMENTED: std::sync::OnceLock<&'static TabularSpec> = std::sync::OnceLock::new();
        let (cell, kind) = if commented {
            (&COMMENTED, TabularKind::Commented)
        } else {
            (&TABULAR, TabularKind::Tabular)
        };
        cell.get_or_init(|| {
            TabularSpec {
                kind,
                fields: STD_FIELDS.to_vec(),
                delimiter: b"\t".to_vec(),
                scores: InsertedScores::default(),
            }
            .intern()
        })
    }

    /// The spec, kept for the rest of the process (one per distinct spec), so that the
    /// programs' `Copy` format values can hold it.
    pub fn intern(self) -> &'static TabularSpec {
        static SPECS: std::sync::Mutex<Vec<&'static TabularSpec>> =
            std::sync::Mutex::new(Vec::new());
        let mut specs = SPECS
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        if let Some(spec) = specs.iter().find(|spec| ***spec == self) {
            return spec;
        }
        let spec: &'static TabularSpec = Box::leak(Box::new(self));
        specs.push(spec);
        spec
    }

    pub fn has(&self, field: TabularField) -> bool {
        self.fields.contains(&field)
    }

    /// Whether any of `fields` is among the spec's fields: one pass over the spec's fields, each
    /// tested against the set of `fields` (`TabularField::bit`), instead of one pass for each of
    /// `fields` (no NCBI counterpart: code placement only).
    #[inline]
    pub(crate) fn has_any(&self, fields: &[TabularField]) -> bool {
        let set = fields.iter().fold(0, |set, field| set | field.bit());
        self.fields.iter().any(|field| set & field.bit() != 0)
    }

    /// Whether NCBI's formatter reads the query's Bioseq for a row, and with it the HSP's query
    /// coverage (`x_SetQueryCovSeqalign`, which reads the Seq-align's query range where the
    /// Seq-align has no `hsp_percent_coverage`): one of the query's id fields or `qcovhsp`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:778-800
    pub fn reads_query(&self) -> bool {
        self.has_any(&[
            QuerySeqId,
            QueryGi,
            QueryAccession,
            QueryAccessionVersion,
            QueryCovHsp,
        ])
    }

    /// Whether NCBI's formatter reads the subject's Bioseq for a row before its alignment block,
    /// which sets the subject's length (`slen`) there: one of the subject's id, taxonomy, title or
    /// strand fields. A row that leaves before the alignment block (`bioseqs_found` false) shows
    /// an `slen` of 0 without one of them.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:833-842
    pub fn reads_subject_bioseq(&self) -> bool {
        self.has_any(&[
            SubjectAllSeqIds,
            SubjectAllGis,
            SubjectAllAccessions,
            SubjectTaxId,
            SubjectSciName,
            SubjectCommonName,
            SubjectBlastName,
            SubjectSuperKingdom,
            SubjectTaxIds,
            SubjectSciNames,
            SubjectCommonNames,
            SubjectBlastNames,
            SubjectSuperKingdoms,
            SubjectTitle,
            SubjectAllTitles,
            SubjectStrand,
            SubjectSeqId,
            SubjectGi,
            SubjectAccession,
            SubjectAccessionVersion,
        ])
    }

    /// Whether NCBI's formatter reads the subject's definition line for each row
    /// (`CSeqDB::ExtractBlastDefline`; the formatter reads at
    /// `algorithm::common::database::check_reported_title`): one of the subject's `sall*` ids,
    /// taxonomy or title fields, once for the row whatever their number. Not the organism
    /// report's, which reads its own.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:809-842
    pub fn reads_defline(&self) -> bool {
        self.kind != TabularKind::TaxReport
            && self.has_any(&[
                SubjectAllSeqIds,
                SubjectAllGis,
                SubjectAllAccessions,
                SubjectTaxId,
                SubjectSciName,
                SubjectCommonName,
                SubjectBlastName,
                SubjectSuperKingdom,
                SubjectTaxIds,
                SubjectSciNames,
                SubjectCommonNames,
                SubjectBlastNames,
                SubjectSuperKingdoms,
                SubjectTitle,
                SubjectAllTitles,
            ])
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:891-898
    /// Whether a row writes `slen` without reading the subject's Bioseq (none of the fields of
    /// [`TabularSpec::reads_subject_bioseq`]): NCBI then asks the scope for the length by the
    /// Seq-align id (`sequence::GetLength`), apart from the Bioseq's lookup.
    pub fn light_length(&self) -> bool {
        self.has(SubjectLength) && !self.reads_subject_bioseq()
    }

    /// Whether NCBI's formatter opens its alignment block for a row whose Seq-align counts
    /// `num_ident` identities (the engine's count): one of its fields, or `nident` with
    /// identities. The block reads the sequences, so this tells which rows meet a load or a read
    /// that throws. LOSAT's row shows its counts whatever the engine's count is
    /// ([`TabularSpec::shows_counts`]), but those of another record's letters
    /// ([`TabularSpec::keeps_engine_count`]).
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-908
    /// Inline, and the count by reference so that it is read only where the condition reaches it:
    /// `TabularWriter::row` evaluates it for every row as the expression it replaced (no NCBI
    /// counterpart: code placement only).
    #[inline]
    pub fn opens_counts(&self, num_ident: &usize) -> bool {
        self.has_any(&[
            QueryStart,
            QueryEnd,
            SubjectStart,
            SubjectEnd,
            AlignmentLength,
            Gaps,
            GapOpenings,
            QuerySeq,
            SubjectSeq,
            Positives,
            Mismatches,
            PercentPositives,
            PercentIdentical,
            QueryFrame,
            Btop,
            SubjectStrand,
        ]) || (self.has(NumIdentical) && *num_ident > 0)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-908,1002-1007,1084-1085
    /// Whether the rows show their alignment's counts and frames (`SetCounts`): one of the
    /// fields of the alignment block, `nident` among them; without one `frames` and `sframe` keep
    /// the 0 of `x_ResetFields`. NCBI opens the block for `nident` alone only where the
    /// Seq-align's `num_ident` is above 0 ([`TabularSpec::opens_counts`]), and that count leaves
    /// out masked letters and is 0 for the HSPs that the engine did not count (PHI-BLAST's,
    /// RPS-BLAST's raw lists): it prints 0 for an HSP whose identities `pident` in the same table
    /// shows. LOSAT prints the count (`PD-LOSAT-NCBI-DEFECTS`, `nident`
    /// as the only column of the alignment), but not one of another record's letters
    /// ([`TabularSpec::keeps_engine_count`]).
    #[inline]
    pub fn shows_counts(&self) -> bool {
        self.opens_counts(&1)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-908
    /// Whether the row of an HSP with the engine's count `engine_ident` keeps that count and the
    /// frames 0, as NCBI prints them ([`TabularHsp::closed`]): `nident` alone with a count of 0,
    /// where the count that LOSAT would show is not the hit's own but another record's, which the
    /// reports show in its subject's place (`other_record`: a holder or a found query, where
    /// Seq-ids meet; the BLASTP family asks whether the count changed, the translated programs
    /// whose letters are read). Any other row shows its counts
    /// ([`TabularSpec::shows_counts`]).
    #[inline]
    pub(crate) fn keeps_engine_count(
        &self,
        engine_ident: usize,
        other_record: impl FnOnce() -> bool,
    ) -> bool {
        engine_ident == 0 && !self.opens_counts(&0) && self.shows_counts() && other_record()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:973-980
    /// Whether NCBI's formatter reads the query's and the subject's letters for a row of this field
    /// list (`CAlnVec::GetWholeAlnSeqString`) in psiblast, whose formatter fetches sequences
    /// (`kNoFetchSequence` is false): `qseq`, `sseq`, `positive`, `ppos`, `btop`, `nident`,
    /// `mismatch` and `pident`, and so the default fields.
    pub fn reads_sequences(&self) -> bool {
        self.has_any(&[
            QuerySeq,
            SubjectSeq,
            Positives,
            PercentPositives,
            Btop,
            NumIdentical,
            Mismatches,
            PercentIdentical,
        ])
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:833-837,973-980 and 973-980
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-908,915,1078-1082
    /// Which of `program`'s rows read the subject's Bioseq in NCBI's formatter, which loads its
    /// taxonomy where no prefetch loaded it before (`PRE_FETCH_SEQS_LIMIT`): every row for the
    /// subject's ids, taxonomy, titles and strand, and the alignment's letters, also for the
    /// identities unless the formatter does not fetch sequences (BLASTN's,
    /// blast_format.cpp:791-792); in BLASTX, TBLASTN and TBLASTX, whose alignments are Std-segs,
    /// also the subject's frame (`sframe`, `frames`) where a field that enters that block is asked
    /// for (a coordinate, `length`, `gaps`, `gapopen` or `qframe`; the block's other fields fetch
    /// on their own). `slen` is read without the Bioseq (`sequence::GetLength`). NCBI enters the
    /// block for `nident` alone only on a row whose HSP has identities (the Seq-align's
    /// `num_ident` above 0): where no other field enters it, only those rows read the subject,
    /// for the letters of `nident` and the frames ([`SubjectFetch::WithIdentities`]).
    pub fn subject_fetch(&self, program: crate::blastinput::app::Program) -> SubjectFetch {
        self.subject_fetch_rows(program, std_seg_rows(program))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:757,915,978-980
    /// [`TabularSpec::subject_fetch`] of `program`'s report for rows that are translated
    /// alignments (Std-segs, `kTranslated`) where `translated`, whatever the program: the report's
    /// program decides whether the formatter fetches the identities' letters (`GetNoFetch`), the
    /// row's form whether its frames read the subject (blast_formatter's rows of either form).
    pub fn subject_fetch_rows(
        &self,
        program: crate::blastinput::app::Program,
        translated: bool,
    ) -> SubjectFetch {
        use crate::blastinput::app::Program;
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:996-1000
        // The organism report reads the Bioseq of each HSP that it does not skip.
        if self.kind == TabularKind::TaxReport {
            return SubjectFetch::Every;
        }
        let no_fetch = program == Program::Blastn;
        // The fields that enter the block on every row, and whether the block reads the subject
        // through `nident` or the frames.
        let block = self.has_any(&[
            QueryStart,
            QueryEnd,
            SubjectStart,
            SubjectEnd,
            AlignmentLength,
            Gaps,
            GapOpenings,
            QuerySeq,
            SubjectSeq,
            Positives,
            Mismatches,
            PercentPositives,
            PercentIdentical,
            QueryFrame,
            Btop,
            SubjectStrand,
        ]);
        let block_reads = (!no_fetch && self.has(NumIdentical))
            || (translated && self.has_any(&[SubjectFrame, Frames]));
        let every = self.has_any(&[
            SubjectSeqId,
            SubjectGi,
            SubjectAccession,
            SubjectAccessionVersion,
            SubjectAllSeqIds,
            SubjectAllGis,
            SubjectAllAccessions,
            SubjectTaxId,
            SubjectSciName,
            SubjectCommonName,
            SubjectBlastName,
            SubjectSuperKingdom,
            SubjectTaxIds,
            SubjectSciNames,
            SubjectCommonNames,
            SubjectBlastNames,
            SubjectSuperKingdoms,
            SubjectTitle,
            SubjectAllTitles,
            SubjectStrand,
            QuerySeq,
            SubjectSeq,
            Positives,
            PercentPositives,
            Btop,
        ]) || (!no_fetch && self.has_any(&[Mismatches, PercentIdentical]))
            || (block && block_reads);
        if every {
            SubjectFetch::Every
        } else if block_reads && self.has(NumIdentical) {
            SubjectFetch::WithIdentities
        } else {
            SubjectFetch::Never
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:891-898
    /// Whether `program`'s rows read the sequence that NCBI's formatter finds by the subject's
    /// Seq-align id: its Bioseq or letters on some row ([`TabularSpec::subject_fetch`]), or its
    /// length (`slen`, which the scope looks up by that id without loading the Bioseq). A table
    /// of other fields (`6 qseqid evalue`, the coordinates, `length`, `gaps`, `qcovs`; in
    /// BLASTN also `pident`, `nident` and `mismatch`) writes nothing of that sequence, so it is
    /// the same whatever the lookup finds; only the batches' prefetch reads it
    /// (`common::database::ParsedShown::prefetched`).
    pub fn reads_subject(&self, program: crate::blastinput::app::Program) -> bool {
        self.subject_lookup(program) != SubjectFetch::Never
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:829-898
    /// Which of `program`'s rows look the subject up by its Seq-align id in NCBI's formatter:
    /// the rows of [`TabularSpec::subject_fetch`] and, with `slen`, every row (the scope answers
    /// `sequence::GetLength` by that id). Where no prefetch looked the subjects up, the first
    /// such row builds the OID list of a database whose constructor did not (blast_formatter's
    /// tabular report, `RowPlan::looks_up_subject`).
    pub fn subject_lookup(&self, program: crate::blastinput::app::Program) -> SubjectFetch {
        self.subject_lookup_rows(program, std_seg_rows(program))
    }

    /// [`TabularSpec::subject_lookup`] of rows that are Std-segs where `translated`, whatever
    /// `program` ([`TabularSpec::subject_fetch_rows`]).
    pub fn subject_lookup_rows(
        &self,
        program: crate::blastinput::app::Program,
        translated: bool,
    ) -> SubjectFetch {
        if self.has(SubjectLength) {
            SubjectFetch::Every
        } else {
            self.subject_fetch_rows(program, translated)
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:833-878
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-203 (the `CATCH_ALL` of
    // every application, cited at `cli::NativeError::exception`)
    // Where a batch's prefetch is off, the formatter loads each row's subject by its Seq-align id
    // and a lookup that throws on a file throws at each such load (probe of line DBID pfoff-2,
    // `R/pfoff/p2`; DECISIONS 62 (12)).
    /// What `program`'s row of an HSP with the engine's identities `num_ident` (the Seq-align's
    /// `num_ident`) does where its subject's lookup throws (`report::db_subject::AfterThrow`): a
    /// field of the subject block (`reads_subject_bioseq`) loads the subject inside its `try`,
    /// whose `catch` ends the row's fields, and the row is written (`WritesRow`,
    /// `TabularWriter::row`); a row that reads the subject only after that block (`slen` by
    /// `sequence::GetLength`, the letters and frames of `subject_fetch`) throws outside any
    /// `catch`, and the application's `CATCH_ALL` ends the run there (`EndsRun`); `None`: the row
    /// reads nothing of the subject. The one place that decides it per row.
    pub fn row_throw(
        &self,
        program: crate::blastinput::app::Program,
        num_ident: usize,
    ) -> Option<crate::report::db_subject::AfterThrow> {
        self.row_throw_for(program, num_ident, false)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:833-898
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
    /// [`TabularSpec::row_throw`] with `bioseq_only`: where only `GetBioseqNoData` throws while
    /// `sequence::GetLength` succeeds (`ParsedSubject::bioseq_load_throws`, line DBID pfoff-9),
    /// `slen` outside the subject block succeeds and only rows that load the Bioseq
    /// (`subject_fetch`) end the run.
    pub fn row_throw_for(
        &self,
        program: crate::blastinput::app::Program,
        num_ident: usize,
        bioseq_only: bool,
    ) -> Option<crate::report::db_subject::AfterThrow> {
        use crate::report::db_subject::AfterThrow;
        if self.reads_subject_bioseq() {
            Some(AfterThrow::WritesRow)
        } else if self.throw_rows_for(program, bioseq_only).reads(num_ident) {
            Some(AfterThrow::EndsRun)
        } else {
            None
        }
    }

    /// Which of `program`'s rows load the subject where its batch's prefetch is off, so that a
    /// lookup that throws throws there (`row_throw`): every row of a field of the subject block,
    /// of `slen` (`sequence::GetLength`, on every row) or of a field that reads the subject on
    /// every row (`subject_fetch`); for `nident` alone among the fields that read the subject, the
    /// rows of HSPs with identities (`SubjectFetch::WithIdentities`): a row of no identities reads
    /// nothing of it and prints the 0 of `x_ResetFields`.
    pub fn throw_rows(&self, program: crate::blastinput::app::Program) -> SubjectFetch {
        self.throw_rows_for(program, false)
    }

    /// [`TabularSpec::throw_rows`] with `bioseq_only`: where only the build of the subject's
    /// Bioseq throws (`ParsedSubject::bioseq_load_throws`), `slen` succeeds
    /// (`GetSequenceLength`, bdbloader.cpp:312-319) and only the rows of `subject_fetch` load the
    /// Bioseq. The one answer of both kinds (`row_throw_for`, `format_throw`).
    pub fn throw_rows_for(
        &self,
        program: crate::blastinput::app::Program,
        bioseq_only: bool,
    ) -> SubjectFetch {
        if self.reads_subject_bioseq() || (self.has(SubjectLength) && !bioseq_only) {
            SubjectFetch::Every
        } else {
            self.subject_fetch(program)
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:979-1034
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:1050-1055
    /// Whether `program`'s report of this field list writes what it writes with a readable
    /// taxonomy database where every load of a database sequence with a positive taxid and every
    /// taxid lookup throw (a file of that database does not open, `SeqDbError::TaxdbThrows`): a
    /// table whose rows load no subject's Bioseq ([`TabularSpec::subject_fetch`]; `slen` is read
    /// without it), and the organism report, whose `catch` leaves out each HSP whose load or lookup
    /// throws, as it leaves out one whose taxid is not found, as LOSAT does
    /// (`tax_report::TaxLookups`; such a lookup finds nothing, and every load that throws is of a
    /// subject with a positive taxid, whose lookup throws too).
    pub fn unchanged_by_load_throws(&self, program: crate::blastinput::app::Program) -> bool {
        self.kind == TabularKind::TaxReport || self.subject_fetch(program) == SubjectFetch::Never
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:995-1023 (cited at
    // `report::tax_report::organism_report`: the `catch` of each HSP's load, `continue`)
    /// What the report does with a subject whose lookup throws where its batch's prefetch is off
    /// (`report::db_subject::FormatThrow`, `row_throw` of its rows, at its `throw_rows`): a table
    /// (outfmt 6, 7, 10 and 20) as its fields say, a table that reads nothing of the subject never
    /// looks it up; the organism report (outfmt 18) leaves the HSPs of such a subject out and
    /// goes on (`WritesRow`: each HSP looks its own Seq-align id up).
    pub fn format_throw(
        &self,
        program: crate::blastinput::app::Program,
    ) -> crate::report::db_subject::FormatThrow {
        use crate::report::db_subject::{AfterThrow, FormatThrow, RunThrow};
        // The organism report's HSPs, and a table's rows with a field of the subject block, catch
        // the throw and go on.
        if self.kind == TabularKind::TaxReport || self.reads_subject_bioseq() {
            FormatThrow::Writes(RunThrow {
                first_row_ends: first_thrown_row_ends_run(Some(self)),
                ..RunThrow::every_row(AfterThrow::WritesRow)
            })
        } else if self.reads_subject(program) {
            FormatThrow::Writes(RunThrow {
                rows: self.throw_rows_for(program, false),
                bioseq_rows: self.throw_rows_for(program, true),
                ..RunThrow::every_row(AfterThrow::EndsRun)
            })
        } else {
            FormatThrow::Unread
        }
    }

    /// What the report's adapter must give the writer (`TabularNeeds`): one pass over the spec's
    /// fields into a set (`TabularField::bit`), each group then one mask of that set (no NCBI
    /// counterpart: code placement only; `needs_is_the_groups_of_the_fields` checks it against
    /// the groups tested one by one).
    pub fn needs(&self) -> TabularNeeds {
        // The organism report shows the names of each definition line's taxid.
        if self.kind == TabularKind::TaxReport {
            return TabularNeeds {
                taxonomy: true,
                taxonomy_names: true,
                ..TabularNeeds::default()
            };
        }
        const NAMES: u64 = TabularField::set_of(&[
            SubjectSciName,
            SubjectCommonName,
            SubjectBlastName,
            SubjectSuperKingdom,
            SubjectSciNames,
            SubjectCommonNames,
            SubjectBlastNames,
            SubjectSuperKingdoms,
        ]);
        const ROWS: u64 =
            TabularField::set_of(&[QuerySeq, SubjectSeq, Btop, Positives, PercentPositives]);
        const TAXIDS: u64 = TabularField::set_of(&[SubjectTaxId, SubjectTaxIds]);
        const ALL_DEFLINES: u64 = TabularField::set_of(&[
            SubjectAllSeqIds,
            SubjectAllGis,
            SubjectAllAccessions,
            SubjectAllTitles,
        ]);
        let set = self.fields.iter().fold(0, |set, field| set | field.bit());
        TabularNeeds {
            rows: set & ROWS != 0,
            qcovs: set & QueryCovSubject.bit() != 0,
            qcovus: set & QueryCovUniqSubject.bit() != 0,
            taxonomy: set & (NAMES | TAXIDS) != 0,
            taxonomy_names: set & NAMES != 0,
            all_deflines: set & ALL_DEFLINES != 0,
        }
    }

    /// Whether NCBI writes the taxonomy database's warning each time it builds the report's
    /// formatter (`x_CheckTaxDB`: only for the plural names) when `taxdb.bti` is not found.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:126-135
    pub fn checks_taxdb(&self) -> bool {
        self.has_any(&[
            SubjectSciNames,
            SubjectCommonNames,
            SubjectBlastNames,
            SubjectSuperKingdoms,
        ])
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:139-158
    /// The warning that the formatter NCBI makes for each query's report of this field list
    /// writes when it is made (`x_CheckTaxDB`: `checks_taxdb` and no `taxdb.bti` found,
    /// `taxdb_found`), as `program` (lower case) posts it: the one owner of that rule for every
    /// program's tabular report writer.
    pub fn formatter_warning(&self, taxdb_found: bool, program: &str) -> Option<String> {
        (self.checks_taxdb() && !taxdb_found).then(|| taxdb_warning_line(program))
    }

    /// Whether the report writes rows of fields: every tabular report but the organism report
    /// (outfmt 18), whose table shows the labels and titles of the subjects' definition lines
    /// (`report::tax_report`, taxFormat.cpp:935-976) and never a row's subject ids (`sseqid`,
    /// `saccver`: `GetSeqIdList` and `s_ReplaceLocalId`, tabular.cpp:522-532), so that the
    /// refusals of those ids (`PrintedIds`, the programs' tabular subject ids) do not apply to it.
    /// The Bioseq reads (`subject_fetch`) and the taxonomy (`needs`) apply to both.
    pub fn writes_rows(&self) -> bool {
        self.kind != TabularKind::TaxReport
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:808-811,828-851
    /// Where `SetFields` stops for a row of a subject with the lookup `lookup`: `None` where the
    /// lookup does not fail or no field of the list makes it (the organism report writes no rows).
    pub fn failed_stage(&self, lookup: SubjectLookup<'_>) -> Option<FailedStage> {
        match lookup {
            SubjectLookup::Found => None,
            SubjectLookup::Failed(failed) => self.failure_stage(failed.failure()),
            SubjectLookup::Throws(_) => self.failure_stage(LookupFailure::thrown()),
            SubjectLookup::MapLength(thrown) => self.failure_stage(thrown.failure()),
        }
    }

    /// `failed_stage` of a subject whose lookups fail as `failure` says. The load of the subject
    /// (`failure.bioseq`) comes before the other lookups, in the subject block.
    pub fn failure_stage(&self, failure: LookupFailure) -> Option<FailedStage> {
        if !self.writes_rows() {
            None
        } else if failure.bioseq {
            self.reads_subject_bioseq().then_some(FailedStage::Bioseq)
        } else if failure.subject_id
            && self.has_any(&[
                SubjectSeqId,
                SubjectGi,
                SubjectAccession,
                SubjectAccessionVersion,
            ])
        {
            Some(FailedStage::SubjectId)
        } else if failure.length {
            // The subject block stops at `GetBioseqLength`, before it sets the other members,
            // which stay as the rows before left them (as where the load throws).
            self.reads_subject_bioseq().then_some(FailedStage::Bioseq)
        } else if failure.map_length {
            self.reads_subject_bioseq().then_some(FailedStage::Length)
        } else if failure.all_ids
            && self.has_any(&[SubjectAllSeqIds, SubjectAllGis, SubjectAllAccessions])
        {
            Some(FailedStage::SubjectIds)
        } else {
            None
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:833-878,900-908,973-986
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:93-103
    /// Whether a row whose subject has an empty Bioseq handle (`LookupFailure::empty_handle`)
    /// throws `CAlnException::eInvalidSeqId` when reading the subject's sequence: when no field of
    /// the subject block (`reads_subject_bioseq`) is requested, `SetFields` skips the `try` at
    /// `tabular.cpp:833`; a row that did not end at the query block's `catch` (`left`,
    /// `TabularQuery::caught`) enters the counts' block where it opens (`opens_counts` of the
    /// row's `num_ident` identities: `nident` alone opens it only with identities), and
    /// `CAlnVec::GetWholeAlnSeqString` on the subject row throws on the fields that read the
    /// letters (`tabular_seqalign::reads_letters`, `no_fetch`: BLASTN's report). The one rule of
    /// `TabularWriter::row` and of blast_formatter's pre-pass of its rows.
    pub fn empty_handle_reads_letters(&self, no_fetch: bool, num_ident: usize, left: bool) -> bool {
        !left
            && self.writes_rows()
            && !self.reads_subject_bioseq()
            && self.opens_counts(&num_ident)
            && crate::report::tabular_seqalign::reads_letters(self, no_fetch)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:833-878,900-908,1071-1085
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1233-1245
    // NCBI reference (598d8ae6): c++/src/corelib/ncbiobj.cpp:1002-1014
    /// Whether a minus-strand subject row whose subject has an empty Bioseq handle
    /// (`LookupFailure::empty_handle`) throws `CCoreException::eNullPtr` inside
    /// `CAlignFormatUtil::GetFrame` (`handle.GetBioseqLength()`) where the row is `translated` (a
    /// Std-seg, `kTranslated`: TBLASTN's and TBLASTX's rows, `translated_subject`, and any
    /// Std-seg row that blast_formatter reads, whatever the archive's program): when no field of
    /// the subject block (`reads_subject_bioseq`) is requested, a row that did not end at the
    /// query block's `catch` (`left`) enters the counts' block where it opens (`opens_counts` of
    /// its `num_ident` identities) and calls `GetFrame` for `sframe` or `frames`. Plus-strand
    /// rows compute `(start % 3) + 1` without touching the handle. The row's form decides this,
    /// the report's program the letters (`empty_handle_reads_letters`).
    pub fn empty_handle_reads_minus_frame(
        &self,
        translated: bool,
        num_ident: usize,
        left: bool,
    ) -> bool {
        translated
            && !left
            && self.writes_rows()
            && !self.reads_subject_bioseq()
            && self.opens_counts(&num_ident)
            && self.has_any(&[SubjectFrame, Frames])
    }

    /// Where a row whose subject has an empty Bioseq handle (`LookupFailure::empty_handle`), with
    /// `num_ident` identities and ending at the query block's `catch` where `left`
    /// (`TabularQuery::caught`), stops inside `SetFields`'s counts' block in a report whose
    /// program is BLASTN where `no_fetch`: the alignment exception of the subject's letters
    /// (`empty_handle_reads_letters`, `RowStopKind::UnresolvedRow`), which `GetWholeAlnSeqString`
    /// meets before `GetFrame`, then, for a minus-strand subject row that is `translated` (a
    /// Std-seg, the row's form), the null pointer of its frame (`empty_handle_reads_minus_frame`,
    /// `RowRefusal::EmptyHandleFrame`); `None`: no stop (`TabularWriter::row`).
    pub fn empty_handle_stop(
        &self,
        no_fetch: bool,
        translated: bool,
        minus_subject_frame: bool,
        num_ident: usize,
        left: bool,
    ) -> Option<RowStopKind> {
        if self.empty_handle_reads_letters(no_fetch, num_ident, left) {
            Some(RowStopKind::UnresolvedRow)
        } else if minus_subject_frame
            && self.empty_handle_reads_minus_frame(translated, num_ident, left)
        {
            Some(RowStopKind::Refused(RowRefusal::EmptyHandleFrame))
        } else {
            None
        }
    }

    /// Whether the report looks every taxid of its subjects up in the taxonomy database, 0 too:
    /// the plural names (`x_SetTaxInfoAll`, `checks_taxdb`) and the organism report (outfmt 18,
    /// `CTaxFormat::x_InitBlastDBTaxInfo`); its rows write the texts of those lookups.
    pub fn looks_up_every_taxid(&self) -> bool {
        self.checks_taxdb() || self.kind == TabularKind::TaxReport
    }

    /// Whether a singular name is among the fields (`x_SetTaxInfo` looks `staxid` up).
    pub fn has_singular_names(&self) -> bool {
        self.has_any(&[
            SubjectSciName,
            SubjectCommonName,
            SubjectBlastName,
            SubjectSuperKingdom,
        ])
    }

    /// `x_IsCsv`: the names are quoted when the delimiter is a comma.
    fn is_csv(&self) -> bool {
        self.delimiter == b","
    }
}

/// Whether the rows of `program`'s search are translated alignments (Std-segs, `kTranslated`:
/// BLASTX's, TBLASTN's and TBLASTX's), a search's fact for `subject_fetch_rows`.
fn std_seg_rows(program: crate::blastinput::app::Program) -> bool {
    use crate::blastinput::app::Program;
    matches!(
        program,
        Program::Blastx | Program::Tblastn | Program::Tblastx
    )
}

/// Whether the rows of `program`'s search are translated alignments whose subject has a frame
/// (TBLASTN's and TBLASTX's Std-segs): a search's fact for `empty_handle_reads_minus_frame`.
fn translated_subject(program: crate::blastinput::app::Program) -> bool {
    use crate::blastinput::app::Program;
    matches!(program, Program::Tblastn | Program::Tblastx)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:174-185
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:266-273
/// Where NCBI has no result for a tabular report of `spec` (`None`: the default fields, whose
/// `saccver` is the first case) at a row whose subject lookups fail as `failure` says, the row
/// being the first of its result set when `first`: `sacc` and `saccver` of the empty
/// `m_SubjectId` (`SetSubjectId` threw) take the label of a null `FindBestChoice` (NCBI BLAST+
/// 2.17.0 stops with `CCoreException::eNullPtr`, exit 255, after the row's earlier fields), and
/// `staxid` of a first row prints `m_SubjectTaxId` before any row set it (an uninitialised `int`:
/// a different number in each run). `(null pointer, staxid)`: whether each applies.
fn failed_lookup_stops(
    spec: Option<&TabularSpec>,
    failure: LookupFailure,
    first: bool,
) -> (bool, bool) {
    let Some(spec) = spec else {
        return (failure.subject_id || (failure.bioseq && first), false);
    };
    let Some(stage) = spec.failure_stage(failure) else {
        return (false, false);
    };
    // A load that throws leaves `m_SubjectId` as the last row that found its subject set it: empty
    // only before such a row (the result set's first row; every row before a later one that
    // throws has thrown too, which this check meets first).
    let empty_id = match stage {
        FailedStage::SubjectId => true,
        FailedStage::Bioseq => first,
        FailedStage::SubjectIds | FailedStage::Length => false,
    };
    (empty_id, first)
}

/// Why NCBI has no result for a tabular report of `spec` at a row whose subject lookups fail as
/// `failure` says (`failed_lookup_stops`): the `sallacc` of a definition line without a Seq-id
/// (`failure.lineless`, `RowRefusal::LinelessAccession`), the null pointer of `sacc` or
/// `saccver`, or an uninitialised `staxid`; `None`: the report has a result
/// (`TabularWriter::row`, which also owns the stops of an empty Bioseq handle,
/// `TabularSpec::empty_handle_stop`).
pub fn failed_lookup_stop(
    spec: Option<&TabularSpec>,
    failure: LookupFailure,
    first: bool,
) -> Option<RowStopKind> {
    if let Some(spec) = spec {
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:257-264
        if failure.lineless
            && !failure.bioseq
            && spec.writes_rows()
            && spec.has(SubjectAllAccessions)
            && spec.failure_stage(failure).is_none()
        {
            return Some(RowStopKind::Refused(RowRefusal::LinelessAccession));
        }
    }
    let (null_pointer, taxid) = failed_lookup_stops(spec, failure, first);
    let reason = match spec {
        None => null_pointer.then_some(RowRefusal::NullPointerAccession),
        Some(spec)
            if null_pointer && spec.has_any(&[SubjectAccession, SubjectAccessionVersion]) =>
        {
            Some(RowRefusal::NullPointerAccession)
        }
        Some(spec) => (taxid && spec.has(SubjectTaxId)).then_some(RowRefusal::UnsetTaxId),
    };
    reason.map(RowStopKind::Refused)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1108
/// The field at which a row of a tabular report of `spec` (`None`: the default fields, whose
/// `saccver` is the second) stops where NCBI has no result (`failed_lookup_stops`): its first
/// `sacc` or `saccver` that reads the null `m_SubjectId`, or `staxid` of a first row, whichever
/// comes first in the field list, with what NCBI does there. `Print` writes each field after the
/// delimiter before it, so NCBI's bytes of the row are its fields before that one and the
/// delimiter before it.
fn row_stop_field(
    spec: Option<&TabularSpec>,
    failure: LookupFailure,
    first: bool,
) -> Option<(usize, RowRefusal)> {
    let (stop_acc, stop_taxid) = failed_lookup_stops(spec, failure, first);
    let Some(spec) = spec else {
        return stop_acc.then_some((1, RowRefusal::NullPointerAccession));
    };
    spec.fields
        .iter()
        .enumerate()
        .find_map(|(at, field)| match field {
            SubjectAccession | SubjectAccessionVersion if stop_acc => {
                Some((at, RowRefusal::NullPointerAccession))
            }
            SubjectTaxId if stop_taxid => Some((at, RowRefusal::UnsetTaxId)),
            _ => None,
        })
}

const FAILED_LOOKUP_NULL_POINTER: &str = "NCBI BLAST+ stops with a null pointer exception (exit 255) at the sacc or saccver of its row, which reads the accession of the subject's Bioseq that its load did not give (the default fields of outfmt 6, 7, 10 and 20 print saccver), and reports the addresses of its own binary";

const FAILED_LOOKUP_UNSET_TAXID: &str = "NCBI BLAST+ prints an uninitialised staxid in the row when it is the first row of a query's report (a different number in each run)";

/// LOSAT's refusal of `RowStopKind::UnresolvedRow` where the end of the run does not know the
/// subject's Seq-align id (`row_stop_end`; blast_formatter's database subject,
/// `row_stop_refusal`).
const FAILED_LOOKUP_EMPTY_HANDLE_SEQ: &str = "NCBI BLAST+ stops with an alignment exception (exit 255) when reading the subject's sequence in its row";

const EMPTY_HANDLE_REFERENCE_NULL_POINTER: &str = "NCBI BLAST+ stops with a null pointer exception (exit 255) at the @SQ line of the subject as a SAM reference (SR), which reads the length of the subject's Bioseq that its load did not give, and reports the addresses of its own binary";

const FAILED_LOOKUP_EMPTY_HANDLE_FRAME: &str = "NCBI BLAST+ stops with a null pointer exception (exit 255) when reading the minus-strand subject frame in its row";

/// The reason of `failed_lookup_stop` for the `sallacc` of a subject with a definition line
/// without a Seq-id (`LookupFailure::lineless`).
pub const LINELESS_ACCESSION_NULL_POINTER: &str = "NCBI BLAST+ stops with a null pointer exception (exit 255) at the sallacc of each row of such a sequence";

/// Whether NCBI's run of a tabular report of `spec` (`None`: the default fields) ends where the
/// first row of a query's report loads a subject whose load throws (`failed_lookup_stop` of
/// `LookupFailure::thrown`: the null pointer of `sacc` or `saccver`, exit 255), for
/// `report::db_subject::RunThrow::first_row_ends`.
pub fn first_thrown_row_ends_run(spec: Option<&TabularSpec>) -> bool {
    failed_lookup_stop(spec, LookupFailure::thrown(), true)
        == Some(RowStopKind::Refused(RowRefusal::NullPointerAccession))
}

/// What NCBI does at a row where it has no result (`RowStop::kind`, `failed_lookup_stop`,
/// `TabularSpec::empty_handle_stop`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RowStopKind {
    /// `CAlnVec::GetBioseqHandle`'s `CAlnException::eInvalidSeqId` at a subject whose Bioseq
    /// handle is empty, in a row that reads its letters without a field of the subject block
    /// (`TabularSpec::empty_handle_reads_letters`): the same bytes in every run and at every
    /// thread count, which LOSAT writes (`unresolved_row`, exit status 255;
    /// PD-LOSAT-NCBI-DEFECTS rule 2, line RG-KB item 12-exc).
    UnresolvedRow,
    /// A stop that no program can write (a stack trace with the run's addresses, an
    /// uninitialised number), which LOSAT refuses with what NCBI does there (rule 3).
    Refused(RowRefusal),
}

/// The stops that LOSAT refuses (`RowStopKind::Refused`), each with its refusal's words
/// (`RowRefusal::text`, `row_stop_refusal`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RowRefusal {
    /// The null pointer of `sacc` or `saccver` (`failed_lookup_stops`).
    NullPointerAccession,
    /// The uninitialised `staxid` of a query's first row.
    UnsetTaxId,
    /// The null pointer of a minus-strand subject's frame at an empty Bioseq handle
    /// (`TabularSpec::empty_handle_reads_minus_frame`).
    EmptyHandleFrame,
    /// The null pointer of `sallacc` at a definition line without a Seq-id
    /// (`LookupFailure::lineless`).
    LinelessAccession,
    /// The null pointer of the `@SQ` line of a SAM reference (`SR`) whose Bioseq handle is
    /// empty (`report::sam::EmptyHandle`).
    EmptyHandleReference,
}

impl RowRefusal {
    /// What NCBI does at the stop, in LOSAT's refusal.
    pub const fn text(self) -> &'static str {
        match self {
            Self::NullPointerAccession => FAILED_LOOKUP_NULL_POINTER,
            Self::UnsetTaxId => FAILED_LOOKUP_UNSET_TAXID,
            Self::EmptyHandleFrame => FAILED_LOOKUP_EMPTY_HANDLE_FRAME,
            Self::LinelessAccession => LINELESS_ACCESSION_NULL_POINTER,
            Self::EmptyHandleReference => EMPTY_HANDLE_REFERENCE_NULL_POINTER,
        }
    }
}

/// A row at which NCBI has no result (`failed_lookup_stop`, `TabularSpec::empty_handle_stop`: a
/// null pointer or alignment exception that ends its run, or an uninitialised number), which its
/// writer (`TabularWriter::row`, `TabularRows::default_stop`) wrote up to the field where NCBI
/// stops: the caller ends the run there (`row_stop_end`).
#[must_use]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RowStop {
    /// The row's subject (`TabularSubject::index`: its subject index or rank).
    pub subject: usize,
    /// What NCBI does at the field (`failed_lookup_stop`, `TabularSpec::empty_handle_stop`).
    pub kind: RowStopKind,
    /// Whether the stop is at the `sallacc` of a definition line without a Seq-id
    /// (`RowRefusal::LinelessAccession`, `failed_database_subject`).
    pub lineless: bool,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:160-163
/// The end of the run at a row where NCBI has no result (`RowStop`): the report's bytes before
/// the stop, `written` (the rows before it and the row's fields before its stop, NCBI's bytes),
/// are written to `writer` and flushed (`ncbi_flush` for NCBI's destructor flush on the report
/// stream, `flush` for a library writer), the reads end (`end_reads`, as `run_end`: NCBI loads
/// nothing after it), and the run's error follows. At NCBI's alignment exception
/// (`RowStopKind::UnresolvedRow`) of a subject whose Seq-align id `subject` holds, that is
/// NCBI's exception (`unresolved_row`, exit status 255), the same bytes in every run. Otherwise
/// it is LOSAT's refusal, which names the row's subject (`StoppedSubject`) and the program
/// (`row_stop_refusal`): NCBI's report of its null pointer prints a stack trace with the run's
/// memory addresses (and a first row's `staxid` is a different number in each run), so no
/// program can write those bytes (PD-LOSAT-NCBI-DEFECTS rule 3), and the output is NCBI's up to
/// them.
pub fn row_stop_end(
    writer: &mut dyn crate::report::ostream::ReportWrite,
    written: &[u8],
    stop: RowStop,
    subject: StoppedSubject,
    program: &str,
    end_reads: impl FnOnce(),
) -> anyhow::Error {
    if let Err(error) = writer
        .write_all(written)
        .and_then(|()| writer.ncbi_flush())
        .and_then(|()| writer.flush())
    {
        return error.into();
    }
    end_reads();
    match (stop.kind, subject.alignment_id) {
        (RowStopKind::UnresolvedRow, Some(id)) => {
            crate::cli::NativeError::exception(&unresolved_row(&id)).into()
        }
        _ => row_stop_refusal(stop, subject.describe, program),
    }
}

/// LOSAT's refusal at the row `stop` (`row_stop_end`), for a writer that wrote the bytes before
/// the stop itself (blast_formatter's report sink): it names the row's subject (`describe`) and
/// the program.
pub fn row_stop_refusal(stop: RowStop, describe: String, program: &str) -> anyhow::Error {
    let reason = match stop.kind {
        RowStopKind::UnresolvedRow => FAILED_LOOKUP_EMPTY_HANDLE_SEQ,
        RowStopKind::Refused(reason) => reason.text(),
    };
    FailedLookupRefusal(format!(
        "{describe}; {reason}, which is not supported by LOSAT's {program}"
    ))
    .into()
}

/// Where `CAlnVec::GetBioseqHandle` throws for a row whose Seq-id the scope does not resolve.
const UNRESOLVED_ROW_SITE: crate::ncbi_exception::ThrowSite = crate::ncbi_exception::ThrowSite {
    file: "src/objtools/alnmgr/alnvec.cpp",
    line: 102,
    kind: "CAlnException::eInvalidSeqId",
    function: None,
};

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:86-103
/// `CAlnVec::GetBioseqHandle`'s exception for the row of the Seq-id `id`, which the scope does
/// not resolve: its FASTA label in the message (`AsFastaString`). The one producer of it: the
/// search programs' row of a subject with an empty Bioseq handle (`row_stop_end`) and
/// blast_formatter's row of a query that the scope does not give.
pub fn unresolved_row(id: &crate::seqid::ParsedSeqId) -> crate::ncbi_exception::NcbiException {
    let mut message = b"CAlnVec::GetBioseqHandle(): Seq-id cannot be resolved: ".to_vec();
    crate::seqid::label::fasta(id, &mut message);
    crate::ncbi_exception::NcbiException::new(UNRESOLVED_ROW_SITE, message)
}

/// The subject of a row where NCBI has no result as the end of the run there names it
/// (`row_stop_end`): LOSAT's words of it for a refusal (`failed_record_title`,
/// `failed_database_subject`) and, for a database sequence with parsed Seq-ids, its Seq-align
/// id, whose FASTA label NCBI's alignment exception prints (`RowStopKind::UnresolvedRow`).
#[derive(Debug)]
pub struct StoppedSubject {
    describe: String,
    alignment_id: Option<crate::seqid::ParsedSeqId>,
}

impl StoppedSubject {
    /// The `-subject` record `s_idx` (0-based) shown as `shown_id` (`failed_record_title`).
    pub fn record(s_idx: usize, shown_id: &[u8]) -> Self {
        StoppedSubject {
            describe: failed_record_title(s_idx, shown_id),
            alignment_id: None,
        }
    }

    /// The database sequence `oid` (`failed_database_subject`), with the Seq-align id of its
    /// parsed Seq-ids `parsed`.
    pub fn database(
        oid: impl std::fmt::Display,
        thrown: Option<&crate::ncbi_exception::NcbiException>,
        parsed: Option<&crate::report::db_subject::ParsedSubject>,
        lineless: bool,
    ) -> Self {
        StoppedSubject {
            describe: failed_database_subject(oid, thrown, parsed, lineless),
            alignment_id: parsed.map(|subject| subject.alignment_id().clone()),
        }
    }
}

/// LOSAT's refusal at a row where NCBI has no result (`row_stop_end`; exit status 1 with its
/// message in every program; a type of its own, so that a program that reports its engine's
/// errors otherwise, BLASTX's `native::report_error`, passes it on as a refusal).
#[derive(Debug)]
pub struct FailedLookupRefusal(String);

impl std::fmt::Display for FailedLookupRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for FailedLookupRefusal {}

/// What LOSAT's refusal at a row where NCBI has no result (`row_stop_end`) says of the `-subject` record `s_idx` (0-based) shown as
/// `shown_id`, whose lookup fails (a `Subject_` first word of its title, or a parsed
/// `lcl|Subject_N` id).
pub fn failed_record_title(s_idx: usize, shown_id: &[u8]) -> String {
    format!(
        "subject record {} ({}) has a title whose non-UTF-8 bytes are in no encoding that NCBI BLAST+ recognises, from which NCBI BLAST+ makes the id of a 'Subject_' record",
        s_idx + 1,
        String::from_utf8_lossy(shown_id)
    )
}

/// What LOSAT's refusal at a row where NCBI has no result (`row_stop_end`) says of the database
/// sequence `oid` whose lookup fails: where its load throws `thrown` (a batch whose prefetch is
/// off, or fails at a lookup that throws on the id: `SubjectLookup::Throws`), that load; where
/// `lineless` (a definition line without a Seq-id at `sallacc`), that line; otherwise its title
/// (`failed_database_title`).
pub fn failed_database_subject(
    oid: impl std::fmt::Display,
    thrown: Option<&crate::ncbi_exception::NcbiException>,
    parsed: Option<&crate::report::db_subject::ParsedSubject>,
    lineless: bool,
) -> String {
    match (thrown, parsed) {
        (Some(exception), _) => format!(
            "database sequence {oid} has a Seq-align id whose {} throws '{}' where NCBI BLAST+ 2.17.0 reads the reported sequences one by one (a batch whose prefetch PRE_FETCH_SEQS_LIMIT or the format turns off, or whose prefetch fails at a Seq-align id whose lookup throws on the id itself, with its warning Error pre-fetching sequence data)",
            if parsed.is_some_and(crate::report::db_subject::ParsedSubject::bioseq_load_throws) {
                "Bioseq load"
            } else {
                "lookup"
            },
            crate::wording::quoted_ncbi_message(exception.get_msg())
        ),
        (None, Some(subject)) if subject.empty_handle() => format!(
            "database sequence {oid} has the Seq-align id {}, {}",
            String::from_utf8_lossy(&subject.alignment_fasta()),
            subject.empty_handle_cause()
        ),
        (None, _) if lineless => format!(
            "database sequence {oid} has a definition line without a Seq-id (a hand-edited database)"
        ),
        (None, _) => failed_database_title(oid),
    }
}

/// What `failed_database_subject` says of the database sequence `oid` whose title fails.
pub fn failed_database_title(oid: impl std::fmt::Display) -> String {
    format!(
        "database sequence {oid} has a title (or a name in the taxonomy database from which NCBI BLAST+ makes an empty one or the end of a protein title ending in ']') in no encoding that NCBI BLAST+ recognises"
    )
}

/// The warning of `x_CheckTaxDB` (`TabularSpec::checks_taxdb`), as NCBI's `ERR_POST` writes it
/// for `program` (lower case).
/// The post's header alone after NCBI's main-thread diagnostic stream failed
/// (`ncbi_exception::post_line`; line RG D3-1 `om/mute/` e09).
pub fn taxdb_warning_line(program: &str) -> String {
    taxdb_warning_line_of(Some(program))
}

/// `taxdb_warning_line` with the post's prefix `tag` (`[blastn] `), none where the application
/// sets none (blast_formatter: frozen set A of line RG item F3, `6 std qlen slen staxids
/// sscinames stitle qcovs`).
pub fn taxdb_warning_line_of(tag: Option<&str>) -> String {
    String::from_utf8(crate::ncbi_exception::post_line(
        crate::ncbi_exception::Severity::Warning,
        None,
        tag,
        b"Taxonomy name lookup from taxid requires installation of taxdb database with ftp://ftp.ncbi.nlm.nih.gov/blast/db/taxdb.tar.gz",
    ))
    .expect("ASCII")
}

/// A query of the report.
#[derive(Clone, Copy, Debug)]
pub struct TabularQuery<'a> {
    /// `qseqid`: a query with a local id shows the first word of the title
    /// (`FastaRecord::shown_id`) in `id`, `accession` and `accession_version`, and `gi` is 0; with
    /// `-parse_deflines` these are the record's ids (`TabularQuery::of_record`).
    pub id: &'a [u8],
    /// `qacc`.
    pub accession: &'a [u8],
    /// `qaccver`.
    pub accession_version: &'a [u8],
    /// `qgi`.
    pub gi: i64,
    /// `qlen`: the searched length (of the `-query_loc` interval).
    pub length: usize,
    /// Whether the row ends at the query block's `catch` (`bioseqs_found` false: `SetFields`
    /// returns -1 before the counts' block): blast_formatter's rows that leave there
    /// (`RowPlan::leaves`) and BLASTX's empty rows of that form (`TabularEmptyRow::Leaves`).
    /// Such a row reads no letters of its subject (`TabularSpec::empty_handle_stop`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:776-799,873-878
    pub caught: bool,
}

impl<'a> TabularQuery<'a> {
    /// The query with the shown id `id` (every id field) and the searched length `length`.
    pub fn local(id: &'a [u8], length: usize) -> Self {
        Self {
            id,
            accession: id,
            accession_version: id,
            gi: 0,
            length,
            caught: false,
        }
    }

    /// The query `query`, shown as `shown_id` when `-parse_deflines` did not read its ids.
    pub fn of_ids(
        believed: Option<&'a crate::blastinput::fasta_reader::believed::BelievedIds>,
        shown_id: &'a [u8],
        length: usize,
    ) -> Self {
        match believed {
            Some(ids) => Self {
                id: &ids.tabular[0],
                accession: &ids.tabular[1],
                accession_version: &ids.tabular[2],
                gi: ids.gi,
                length,
                caught: false,
            },
            None => Self::local(shown_id, length),
        }
    }
}

/// The ids of one definition line of a subject (`sallseqid`, `sallgi`, `sallacc`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct DeflineIds {
    pub id: Vec<u8>,
    pub gi: i64,
    pub accession: Vec<u8>,
    /// Whether the definition line has no Seq-id (`x_PrintSubjectAllAccessions` stops there).
    pub lineless: bool,
}

impl DeflineIds {
    /// The one list of `x_SetSubjectIds` of a `-subject` record (no definition lines): its local
    /// id after `s_ReplaceLocalId`, the first word of its title (an empty title: the local id;
    /// `FastaRecord::shown_id`), as `word`. `GetSeqIdList`, which makes `sseqid`, does not run
    /// there, so a title that `GenerateDefline` changes (`Subject_4.`) keeps its first word.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:557-565
    pub fn of_record(word: &[u8]) -> Vec<DeflineIds> {
        vec![DeflineIds {
            id: word.to_vec(),
            gi: 0,
            accession: word.to_vec(),
            lineless: false,
        }]
    }
}

/// The taxonomy of a subject (`x_SetTaxInfo`, `x_SetTaxInfoAll`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct TabularTaxonomy {
    /// `staxid`: the first non-zero taxid of the definition lines (0 for none: `N/A`).
    pub taxid: i32,
    /// `staxids`: the taxids of the definition lines, sorted, without repeats (a database
    /// sequence without a taxid has `{0}`; a FASTA subject none: `N/A`).
    pub taxids: Vec<i32>,
}

impl TabularTaxonomy {
    /// The taxonomy of a database sequence with the definition lines `deflines`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:590-603
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:647-655
    /// The fallbacks read the Bioseq's sources, which the BLAST database loader makes of the
    /// definition lines' positive `taxid` members only (`CSeqDBVol::x_GetTaxonomy`), so they add
    /// nothing that the definition lines did not give.
    pub fn of_deflines(deflines: &[crate::seqid::BlastDefline]) -> Self {
        let taxid = deflines
            .iter()
            .filter_map(|defline| defline.taxid)
            .find(|&taxid| taxid != 0)
            .unwrap_or(0);
        let mut taxids = std::collections::BTreeSet::new();
        for defline in deflines {
            taxids.extend(defline.tax_ids());
        }
        TabularTaxonomy {
            taxid,
            taxids: taxids.into_iter().collect(),
        }
    }
}

/// The names of the taxonomy database that a report's rows look up (`x_SetTaxInfoAll`, then
/// `x_SetTaxInfo`: `CSeqDB::GetTaxInfo` of each taxid of `staxids` for the plural names, of
/// `staxid` for the singular ones), asked once per taxid before the report's first byte, so that
/// a lookup the reader refuses comes before it, with the texts that NCBI writes to standard error
/// at each lookup. `None` in a report (`TabularSubject::names`) is a run without `taxdb.bti` on
/// the search path, or one that looks nothing up: every lookup fails, as NCBI's does without the
/// database.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:669-695
#[derive(Debug)]
pub struct TabularNames {
    /// The prefix of NCBI's messages: the program's name in lower case, `None` for
    /// blast_formatter (`algorithm::common::database::TaxdbRun::prefix`).
    program: Option<String>,
    /// The texts of opening the database, when the lookups of the report opened it (NCBI writes
    /// them at the first lookup of the process), and LOSAT's warning of a short `taxdb.btd`, when
    /// one of them gives it (`LazyTaxDb::warned`).
    open: Vec<String>,
    /// Whether a lookup wrote the texts of opening. Atomic so that a `&TabularNames` is `Sync`
    /// (a parallel writer shares it); a relaxed swap is enough: only the flag's own value is
    /// read, no other memory is published through it (`open` is fixed before the report).
    opened: std::sync::atomic::AtomicBool,
    /// What `GetTaxInfo` returned for each taxid (`None` when it threw).
    answers: std::collections::HashMap<i32, Option<crate::seqdb::taxdb::TaxNames>>,
    /// The organism report's (outfmt 18) database, which it asks itself (`for_report`).
    report: Option<crate::report::tax_report::TaxNamesDb>,
}

impl TabularNames {
    /// The lookups of the rows of the subjects `taxonomies` (in any order, repeats allowed) for
    /// the fields of `spec`, through `taxdb`; `program` names the messages' program. An open or a
    /// lookup that the reader refuses (`SeqDbError::Unsupported`) is the error, and so is a super
    /// kingdom that a field of `spec` writes and that NCBI reads past its mapping of `taxdb.btd`
    /// (`TaxNames::super_kingdom`).
    pub fn look_up<'t>(
        spec: &TabularSpec,
        taxdb: &crate::seqdb::taxdb::LazyTaxDb,
        taxonomies: impl IntoIterator<Item = &'t TabularTaxonomy>,
        program: Option<&str>,
    ) -> Result<Self, crate::seqdb::SeqDbError> {
        let mut names = TabularNames {
            program: program.map(str::to_ascii_lowercase),
            open: Vec::new(),
            opened: std::sync::atomic::AtomicBool::new(false),
            answers: Default::default(),
            report: None,
        };
        let (plural, singular) = (spec.checks_taxdb(), spec.has_singular_names());
        // Each lookup, and whether a field writes its super kingdom.
        let (plural_kingdom, singular_kingdom) = (
            spec.has(SubjectSuperKingdoms),
            spec.has(SubjectSuperKingdom),
        );
        let mut asked: Vec<(i32, bool)> = Vec::new();
        for taxonomy in taxonomies {
            if plural {
                asked.extend(taxonomy.taxids.iter().map(|&taxid| (taxid, plural_kingdom)));
            }
            if singular && taxonomy.taxid != 0 {
                asked.push((taxonomy.taxid, singular_kingdom));
            }
        }
        if asked.is_empty() {
            return Ok(names);
        }
        names.open = taxdb.open()?;
        for (taxid, kingdom) in asked {
            let found = match names.answers.entry(taxid) {
                std::collections::hash_map::Entry::Occupied(entry) => entry.into_mut(),
                std::collections::hash_map::Entry::Vacant(entry) => {
                    entry.insert(taxdb.names(taxid, &mut names.open)?)
                }
            };
            if let (true, Some(Err(past))) = (kingdom, found.as_ref().map(|f| &f.super_kingdom)) {
                return Err(past.error("super kingdom"));
            }
        }
        Ok(names)
    }

    /// Whether a row of the report looks a name up (a taxid was asked for): only then are the
    /// texts of opening written (`row_messages`).
    pub fn looks_up(&self) -> bool {
        !self.answers.is_empty()
    }

    /// These lookups with `texts`, the texts of an open of the database by the rows before them
    /// (an earlier query batch's), written before the texts of their own open.
    pub fn opened_before(mut self, mut texts: Vec<String>) -> Self {
        texts.append(&mut self.open);
        self.open = texts;
        self
    }

    /// What the lookup of `taxid` found (`None`: not found, or not looked up).
    fn get(&self, taxid: i32) -> Option<&crate::seqdb::taxdb::TaxNames> {
        self.answers.get(&taxid).and_then(Option::as_ref)
    }

    /// The names of the organism report (outfmt 18), which looks each taxid up itself where NCBI's
    /// report does (`report::tax_report::TaxLookups`) in the run's database `db`.
    pub fn for_report(db: crate::report::tax_report::TaxNamesDb, program: Option<&str>) -> Self {
        TabularNames {
            program: program.map(str::to_ascii_lowercase),
            open: Vec::new(),
            opened: std::sync::atomic::AtomicBool::new(false),
            answers: Default::default(),
            report: Some(db),
        }
    }

    /// The names of a test: what the lookup of each taxid of `answers` found (`None`: nothing)
    /// and the texts of opening `open`, in the messages of `program`
    /// (`look_up` asks them of a database). Each report needs its own: its first lookup writes
    /// the texts of opening (`lookup_messages`).
    #[cfg(test)]
    pub(crate) fn of_answers(
        program: Option<&str>,
        open: Vec<String>,
        answers: std::collections::HashMap<i32, Option<crate::seqdb::taxdb::TaxNames>>,
    ) -> Self {
        TabularNames {
            program: program.map(str::to_ascii_lowercase),
            open,
            opened: std::sync::atomic::AtomicBool::new(false),
            answers,
            report: None,
        }
    }

    /// The organism report's database (`for_report`).
    pub fn report_db(&self) -> Option<&crate::report::tax_report::TaxNamesDb> {
        self.report.as_ref()
    }

    /// The taxids that a row of a subject of `taxonomy` looks up for the fields of `spec`, in
    /// NCBI's order (the plural names' lookups, then the singular names'): none where the row
    /// asks the taxonomy database nothing.
    pub fn row_lookups(spec: &TabularSpec, taxonomy: &TabularTaxonomy) -> Vec<i32> {
        let mut lookups: Vec<i32> = Vec::new();
        if spec.checks_taxdb() {
            lookups.extend(&taxonomy.taxids);
        }
        if spec.has_singular_names() && taxonomy.taxid != 0 {
            lookups.push(taxonomy.taxid);
        }
        lookups
    }

    /// The standard-error lines of the lookups of one row of a subject of `taxonomy`, in NCBI's
    /// order (the plural names' lookups, then the singular names'), the texts of opening before
    /// the first lookup of the report that has them.
    pub fn row_messages(&self, spec: &TabularSpec, taxonomy: &TabularTaxonomy) -> Vec<u8> {
        self.lookup_messages(&Self::row_lookups(spec, taxonomy))
    }

    /// The standard-error lines of the lookups `lookups` of one row (`row_lookups`), in their
    /// order, the texts of opening before the first lookup of the report that has them.
    pub fn lookup_messages(&self, lookups: &[i32]) -> Vec<u8> {
        let mut text = Vec::new();
        if !lookups.is_empty() && !self.opened.swap(true, std::sync::atomic::Ordering::Relaxed) {
            for line in &self.open {
                text.extend_from_slice(
                    crate::seqdb::taxdb::err_post_line(self.program.as_deref(), line).as_bytes(),
                );
                text.push(b'\n');
            }
        }
        text
    }
}

/// `s_IsValidName`: a blast name or super kingdom of `-` or `unclassified` is not shown.
fn valid_name(name: &[u8]) -> bool {
    name != b"-" && name != b"unclassified"
}

/// A subject of the report.
#[derive(Clone, Copy, Debug)]
pub struct TabularSubject<'a> {
    /// `sseqid`, `sacc`, `saccver` and `sgi`.
    pub id: &'a [u8],
    pub accession: &'a [u8],
    pub accession_version: &'a [u8],
    pub gi: i64,
    /// The ids of each definition line; empty for a subject without definition lines (a FASTA
    /// subject or a database sequence without parsed ids), whose `sall*` are its own ids.
    pub all_ids: &'a [DeflineIds],
    /// `slen`.
    pub length: usize,
    /// The titles of the definition lines (`stitle` = the first, `salltitles` joined by `<>`,
    /// an empty one `N/A`); `None` for a subject without definition lines (a FASTA subject):
    /// `N/A`.
    pub titles: Option<&'a [&'a [u8]]>,
    pub taxonomy: &'a TabularTaxonomy,
    /// The names of the taxonomy database (`None`: every lookup fails).
    pub names: Option<&'a TabularNames>,
    /// Whether the subject is a nucleotide sequence (`sstrand` is `plus` / `minus`, else `N/A`).
    pub nucleotide: bool,
    /// `qcovs` and `qcovus` of the subject's HSPs; -1 for `N/A`.
    pub qcovs: i32,
    pub qcovus: i32,
    /// Whether NCBI's `GetSeqIdList` finds the subject's ids (`SubjectLookup`).
    pub lookup: SubjectLookup<'a>,
    /// The caller's index of the subject (its subject index or rank), which `TabularRows` keeps
    /// for the last row that found its subject (`TabularRows::last_found`).
    pub index: usize,
}

impl TabularSubject<'_> {
    /// Whether the subject's load throws (`SubjectLookup::Throws`): NCBI loads nothing for its
    /// rows, so no text of a load or of a taxonomy lookup comes with them.
    pub fn throws(&self) -> bool {
        matches!(self.lookup, SubjectLookup::Throws(_))
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:222-230
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:862-878
/// Whether NCBI's `GetSeqIdList` makes a subject's tabular ids, or throws: it puts the first word
/// of the subject Bioseq's generated title in the place of a `gnl|BL_ORD_ID` id or an id with
/// `lcl|Subject_`, and `GenerateDefline` throws for a title in no encoding that
/// `CUtf8::GuessEncoding` recognises (`report::defline::html_decode`). The catch of `SetFields`
/// then ends the row's fields (`FailedLookup`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SubjectLookup<'a> {
    #[default]
    Found,
    Failed(FailedLookup<'a>),
    /// The load of the subject throws (`ThrownLookup`), before `GetSeqIdList` runs.
    Throws(ThrownLookup<'a>),
    /// `GetBioseqLength` of the subject throws at its sequence map (`MapLengthLookup`), after
    /// `SetSubjectId`.
    MapLength(MapLengthLookup<'a>),
}

/// A subject whose ids `GetSeqIdList` cannot make (`SubjectLookup::Failed`): the subject's
/// Seq-align id, which the catch pushes onto `m_SubjectIds` (`sallseqid`, `sallgi`, `sallacc`),
/// and where the lookup throws.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FailedLookup<'a> {
    /// The Seq-align id as `sallseqid` prints it (`eFullId`: `Subject_1`, `gnl|BL_ORD_ID|0`)
    /// and as `sallacc` prints it (`eAccession`: `Subject_1`, `BL_ORD_ID:0`); `sallgi` prints 0.
    pub full: &'a [u8],
    pub accession: &'a [u8],
    /// Whether `SetSubjectId` throws: `GetSeqIdList` of the subject Bioseq's own ids replaces
    /// one (`gnl|BL_ORD_ID`, `lcl|Subject_`) with the first word of a title that
    /// `GenerateDefline` cannot make. A database sequence whose Seq-align id is on a definition
    /// line without such an id has its ids (`gb|X.1|` before `lcl|Subject_9`).
    pub subject_id: bool,
    /// Where `x_SetSubjectIds` throws: `None` where it does not (a `-subject` record has no
    /// definition lines, and its ids are only `s_ReplaceLocalId`'s, tabular.cpp:557-564), else
    /// after the ids of the definition lines before the first whose `GetSeqIdList` throws
    /// (tabular.cpp:546-556: each line's list is pushed as it is made).
    pub all_ids: Option<&'a [DeflineIds]>,
    /// Whether the scope's Bioseq handle of the subject is empty (a database sequence whose
    /// Bioseq NCBI's scope does not get, `report::db_subject::ParsedSubject::empty_handle`):
    /// `SetSubjectId` throws (`subject_id`), and `GetBioseqLength` where no field of it is asked
    /// (`LookupFailure::length`).
    pub empty_handle: bool,
}

impl FailedLookup<'_> {
    /// Which of NCBI's lookups throw.
    pub fn failure(&self) -> LookupFailure {
        LookupFailure {
            subject_id: self.subject_id,
            all_ids: self.all_ids.is_some(),
            bioseq: false,
            length: self.empty_handle,
            lineless: false,
            map_length: false,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:833-838, 862-875 (cited at
// `TabularSpec::row_throw`)
/// A subject whose load by its Seq-align id throws where the query's batch has its prefetch off
/// (`SubjectLookup::Throws`; `report::db_subject::HitLoad::Throws`): the Seq-align id that the
/// `catch` pushes onto `m_SubjectIds`, and the exception, which ends the run at a row that reads
/// the subject outside the subject block (`TabularWriter::ends_run`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ThrownLookup<'a> {
    /// The Seq-align id as `sallseqid`, `sallgi` and `sallacc` print it (`eFullId`, `eGi`,
    /// `eAccession`; `ParsedSubject::alignment_tabular_ids`, `alignment_gi`).
    pub full: &'a [u8],
    pub gi: i64,
    pub accession: &'a [u8],
    pub exception: &'a crate::ncbi_exception::NcbiException,
    /// Whether only `GetBioseqNoData` throws while `sequence::GetLength` succeeds
    /// (`ParsedSubject::bioseq_load_throws`, line DBID pfoff-9).
    pub bioseq_only: bool,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:836-871
// NCBI reference (598d8ae6): c++/src/objmgr/bioseq_info.cpp:676-685
/// A row of a subject whose `GetBioseqLength` throws in the subject block of `SetFields`: the
/// subject's sequence map exists (blast_formatter's prefetch with `BL2SEQ_LEGACY` makes it,
/// `LoadSequencesToScope`) and holds a segment of 4294967295 letters, whose length its
/// `GetLength` resolves (`Invalid sequence length`). `SetSubjectId` ran before it (the row's
/// `sseqid`, `sgi`, `sacc`, `saccver` are the subject's own); the catch pushes the row's
/// Seq-align id onto `m_SubjectIds`. A subject whose `SetSubjectId` throws too (`subject_id`)
/// stops there where one of those fields is asked (`FailedStage::SubjectId`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MapLengthLookup<'a> {
    /// The row's Seq-align id as `sallseqid`, `sallgi` and `sallacc` print it (`eFullId`, `eGi`,
    /// `eAccession` of the id alone).
    pub full: &'a [u8],
    pub gi: i64,
    pub accession: &'a [u8],
    /// Whether `SetSubjectId` throws first (`FailedLookup::subject_id`).
    pub subject_id: bool,
}

impl MapLengthLookup<'_> {
    /// Which of NCBI's lookups throw.
    pub fn failure(&self) -> LookupFailure {
        LookupFailure {
            subject_id: self.subject_id,
            map_length: true,
            ..LookupFailure::default()
        }
    }
}

/// Which of NCBI's lookups of a subject throw (`FailedLookup` without its ids): `SetSubjectId`
/// (`subject_id`) and `x_SetSubjectIds` (`all_ids`), the checks of a report's field list
/// (`failed_lookup_stop`) read only these.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct LookupFailure {
    pub subject_id: bool,
    pub all_ids: bool,
    /// Whether the load of the subject's Bioseq by its Seq-align id throws, before both
    /// (`SubjectLookup::Throws`: a lookup that fails on a file where the batch's prefetch is off).
    pub bioseq: bool,
    /// Whether `GetBioseqLength` throws, after `SetSubjectId` and before `x_SetSubjectIds`: the
    /// scope's Bioseq handle is empty (`FailedLookup::empty_handle`), on which `SetSubjectId`
    /// throws too (`subject_id`).
    pub length: bool,
    /// Whether a definition line of the subject has no Seq-id
    /// (`db_subject::ParsedSubject::has_lineless_line`): no lookup fails, but `sallacc` prints the
    /// label of that line's best id, which is null (`failed_lookup_stop`).
    pub lineless: bool,
    /// Whether `GetBioseqLength` throws at the subject's sequence map, after `SetSubjectId`
    /// (`MapLengthLookup`).
    pub map_length: bool,
}

impl LookupFailure {
    /// The failure of a subject whose load throws (`LookupFailure::bioseq`), whatever its other
    /// lookups would do (NCBI makes none of them).
    pub fn thrown() -> Self {
        Self {
            bioseq: true,
            ..Self::default()
        }
    }

    /// The failure of a subject whose Bioseq handle is empty (`FailedLookup::empty_handle`).
    pub fn empty_handle() -> Self {
        Self {
            subject_id: true,
            length: true,
            ..Self::default()
        }
    }
}

/// Where `SetFields` stops for a row whose subject lookup failed (`TabularSpec::failed_stage`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FailedStage {
    /// The load of the subject (`GetBioseqHandle`, a field of the subject block asked): every
    /// member that the block sets stays as the rows before left it (`m_SubjectId`, the taxonomy,
    /// the titles), `m_SubjectLength` 0, and the Seq-align id is added to `m_SubjectIds`.
    Bioseq,
    /// `SetSubjectId` (`sseqid`, `sgi`, `sacc`, `saccver` asked): `m_SubjectId` stays empty,
    /// `m_SubjectLength` 0, and the Seq-align id is added to the `m_SubjectIds` of the rows before.
    SubjectId,
    /// `x_SetSubjectIds` (`sallseqid`, `sallgi`, `sallacc` asked, none of the above): after
    /// `m_SubjectIds.clear()`, so the Seq-align id is its only list; the length is set.
    SubjectIds,
    /// `GetBioseqLength` at the subject's sequence map (`MapLengthLookup`), after `SetSubjectId`:
    /// `m_SubjectId` is the subject's own where a field of it is asked (only rows of database
    /// subjects print the kept one, `Bioseq`, and those maps are of `-subject` Bioseqs),
    /// `m_SubjectLength` 0, the other members as the rows before left them, and the Seq-align
    /// id is added to `m_SubjectIds`.
    Length,
}

/// The fields of a row that a row whose subject lookup failed leaves as the last row of the result
/// set that found its subject set them (`x_SetTaxInfoAll`, `x_SetTaxInfo` and `m_SubjectDefline`
/// come after the lookups; `x_ResetFields` does not reset them).
fn kept_by_failed_row(field: TabularField) -> bool {
    matches!(
        field,
        SubjectTaxId
            | SubjectSciName
            | SubjectCommonName
            | SubjectBlastName
            | SubjectSuperKingdom
            | SubjectTaxIds
            | SubjectSciNames
            | SubjectCommonNames
            | SubjectBlastNames
            | SubjectSuperKingdoms
            | SubjectTitle
            | SubjectAllTitles
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:780-786
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:101-114
/// What NCBI's formatter of one result set (a query's report, or a psiblast round's: one
/// `CBlastTabularInfo` each) keeps from row to row: the subject ids of `sall*` (`m_SubjectIds`,
/// to which a row whose lookup fails adds its Seq-align id) and the fields that such a row leaves
/// as the last row that found its subject set them (`kept_by_failed_row`). Made empty for each
/// result set. A row that finds its subject stores only its subject's index (`last_found`); a
/// row whose lookup fails is given that subject again (`TabularWriter::row`'s `kept`) and writes
/// the kept fields from it, so that the rows that find their subjects copy nothing.
#[derive(Debug, Default)]
pub struct TabularRows {
    /// `TabularSubject::index` of the subject of the last row that found its subject.
    last_found: Option<usize>,
    /// `sallseqid`, `sallgi`, `sallacc` as the rows whose lookup failed since the last row that
    /// found its subject printed them; `None`: that row's own (its subject's ids).
    failed_ids: Option<[Vec<u8>; 3]>,
    /// Whether a row since that one emptied `m_SubjectId` (`FailedStage::SubjectId`), which a
    /// row whose load throws (`FailedStage::Bioseq`) then prints as it is.
    subject_id_emptied: bool,
    /// Whether the result set has a row before the next: its first row is the one before which
    /// no row set `m_SubjectId` or `m_SubjectTaxId` (`failed_lookup_stop`).
    started: bool,
}

impl TabularRows {
    /// The index (`TabularSubject::index`) of the subject of the result set's last row that found
    /// its subject, which a row whose lookup fails is given as `kept` (`TabularWriter::row`).
    pub fn last_found(&self) -> Option<usize> {
        self.last_found
    }

    /// A row that finds its subject, of index `index`: it sets `m_SubjectId`, the titles, the
    /// taxonomy and `m_SubjectIds` anew, which the rows after it keep where their lookups fail.
    /// The one record of it for the custom fields (`TabularWriter::row`) and the default fields
    /// (the programs' writers of `write_thrown_default` rows).
    pub fn found(&mut self, index: usize) {
        self.last_found = Some(index);
        self.failed_ids = None;
        self.subject_id_emptied = false;
        self.started = true;
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1108 (cited at
    // `row_stop_field`)
    /// Where the next row of the default fields (outfmt 6 and 7 without a field list,
    /// `outfmt6::write_hit_fields_bytes`) of the query `query_id` stops where NCBI has no result:
    /// a row of subject `subject` whose lookups fail as `failure` says (`None`: they do not;
    /// `common::tabular::default_failure` for a `-subject` record's or database sequence's failed
    /// id or empty handle, or `LookupFailure::thrown` for a load that throws) reads the null
    /// `m_SubjectId` at `saccver`
    /// (`failed_lookup_stop`, `None` for the default fields): the bytes of the row before it,
    /// `qaccver` and a tab, and the stop (`row_stop_end`). `None`: the row is written. The one
    /// check of every program's default fields.
    pub fn default_stop(
        &self,
        query_id: &[u8],
        failure: Option<LookupFailure>,
        subject: usize,
    ) -> Option<(Vec<u8>, RowStop)> {
        let (at, reason) = row_stop_field(None, failure?, !self.started)?;
        debug_assert_eq!(at, 1);
        Some((
            [query_id, b"\t"].concat(),
            RowStop {
                subject,
                kind: RowStopKind::Refused(reason),
                lineless: false,
            },
        ))
    }

    /// The subject whose `m_SubjectId` a row whose load throws prints (`FailedStage::Bioseq`): the
    /// result set's last row that found its subject, `None` (empty: `sseqid` `Unknown`, `sgi` 0)
    /// before such a row or after a row that emptied it (`FailedStage::SubjectId`).
    pub fn kept_id(&self) -> Option<usize> {
        self.last_found.filter(|_| !self.subject_id_emptied)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:833-838, 862-875
    // (cited at `TabularSpec::row_throw`: the subject block's `catch`, `return -1`)
    /// Writes the default fields' row (outfmt 6 and 7 without a field list,
    /// `outfmt6::write_hit_fields_bytes`) of the query `query_id` whose subject's load throws where
    /// its batch's prefetch is off (`report::db_subject::HitLoad::Throws`): the catch of the
    /// subject block ends the fields after the scores (`e_value`, `bit_score`), so the counts and
    /// coordinates keep the 0 of `x_ResetFields` (`pident` 0.000 of an alignment length 0), and
    /// `saccver` prints `m_SubjectId` as the kept subject set it (`kept_id`, whose `saccver` the
    /// caller gives, `saccver(index)`); before such a row `m_SubjectId` is NCBI's null pointer,
    /// where the row stops (`default_stop`, which the caller asks first). The one writer of such
    /// rows of every program's default fields.
    pub fn write_thrown_default<W: Write + ?Sized, S: AsRef<[u8]>>(
        &mut self,
        writer: &mut W,
        query_id: &[u8],
        saccver: impl FnOnce(usize) -> S,
        e_value: f64,
        bit_score: f64,
    ) -> io::Result<()> {
        let kept = self.kept_id().map(saccver);
        self.started = true;
        crate::report::outfmt6::write_hit_fields_bytes(
            writer,
            query_id,
            kept.as_ref().map_or(&[][..], AsRef::as_ref),
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            e_value,
            bit_score,
        )
    }
}

/// What outfmt 7's header names after the query (`TabularWriter::header_of`).
#[derive(Clone, Copy, Debug)]
pub enum HeaderTarget<'a> {
    /// The database's name (or `-subject`'s `User specified sequence set (Input: ...)`).
    Database(&'a [u8]),
    /// The subject Bioseq's text before its spaces are cut.
    Subject(&'a [u8]),
}

/// An HSP of the report, with the values as NCBI's tabular report shows them.
#[derive(Clone, Copy, Debug)]
pub struct TabularHsp<'a> {
    /// `qstart`, `qend`, `sstart`, `send` (1-based; a minus strand or frame has start > end).
    pub q_start: i64,
    pub q_end: i64,
    pub s_start: i64,
    pub s_end: i64,
    pub evalue: f64,
    pub bit_score: f64,
    pub score: i32,
    /// `length`, `gapopen`, `gaps`: the alignment's columns, gap openings and gap letters.
    pub length: usize,
    pub gap_opens: usize,
    pub gaps: usize,
    /// The engine's identities (counted again from `rows` when they are given).
    pub num_ident: usize,
    /// The engine's count of the identities (the Seq-align's `num_ident`), by which NCBI reads the
    /// subject's sequence for `nident` alone (`TabularSpec::opens_counts`): no value of the row.
    pub engine_ident: usize,
    /// `qframe` and `sframe` as NCBI shows them.
    pub q_frame: i32,
    pub s_frame: i32,
    /// The query and subject rows of the alignment (`-` for a gap; translated rows in
    /// residues), when `TabularNeeds::rows`.
    pub rows: Option<(&'a [u8], &'a [u8])>,
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:279-297
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1100-1122
    /// The HSP's edit script (`gap_info`; the rows of `rows` are its columns), whose rows' aligned
    /// ranges NCBI's table reads (`serial::seqalign::row_end_gaps`): `length`, `gapopen` and
    /// `gaps` count the columns inside the query row's (`TabularHsp::within_query_range`, which
    /// the writer applies), and `qseq`, `sseq` and `btop` show a row's end gaps as NCBI's end
    /// character, a space (`push_alignment_row`), as in the Smith-Waterman alignments of
    /// `-use_sw_tback`. NCBI decides by where a `-` comes from: a gap segment outside the row's
    /// aligned segments is the end character; a `-` that is a residue (a PSSM query's gap residue,
    /// a database's stored gap character) or fills a segment that has a start is the row's
    /// letter. Empty for an ungapped HSP and for the rows whose `-` at an end fills a segment past
    /// the query's end: BLASTN's (whose X-drop and greedy alignments start and end with a
    /// substitution: `algorithm::blastn::tabular`, remaining-gaps X1b-p) and `-subject`'s mapped
    /// row of BLASTX (`blastx::empty_rows::MappedAlignment`).
    pub ops: &'a [GapEditOp],
    /// `qcovhsp` (the integer of NCBI's `hsp_percent_coverage`).
    pub qcovhsp: i32,
}

impl TabularHsp<'_> {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-908
    /// The row where NCBI's alignment block stays closed ([`TabularSpec::keeps_engine_count`]):
    /// the engine's count, the frames 0 of `x_ResetFields`, no rows read.
    pub(crate) fn closed(self) -> Self {
        Self {
            num_ident: self.engine_ident,
            q_frame: 0,
            s_frame: 0,
            rows: None,
            ..self
        }
    }
}

impl TabularHsp<'_> {
    /// The row with `length`, `gaps` and `gap_opens` as NCBI's tables count them
    /// (`serial::seqalign::AlignLengths::within_query_range` of `ops`, from the whole alignment's;
    /// `pident` and `ppos` then divide by the shorter length, `mismatch` stays). The writer reads
    /// every row so (`TabularWriter::row`).
    pub(crate) fn within_query_range(self) -> Self {
        let crate::report::serial::seqalign::AlignLengths {
            length,
            gaps,
            gap_opens,
        } = crate::report::serial::seqalign::AlignLengths {
            length: self.length,
            gaps: self.gaps,
            gap_opens: self.gap_opens,
        }
        .within_query_range(self.ops);
        Self {
            length,
            gaps,
            gap_opens,
            ..self
        }
    }
}

/// `NStr::Quote` with its default quote (`"`) and escape (`\`) characters.
fn write_quoted(out: &mut Vec<u8>, text: &[u8]) {
    if text.is_empty() {
        return;
    }
    out.push(b'"');
    for &byte in text {
        if byte == b'"' || byte == b'\\' {
            out.push(b'\\');
        }
        out.push(byte);
    }
    out.push(b'"');
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:57
/// What NCBI's tabular writes for a field without a value (`NA`); also the Query Cover of LOSAT
/// Web's description table where the query has no letters (`pairwise::query_cover_text`; the
/// tabular's own `qcovs` is that only without `-query_loc`).
pub(crate) const NA_TEXT: &str = "N/A";
const NA: &[u8] = NA_TEXT.as_bytes();

// NCBI reference (598d8ae6): c++/src/objmgr/seq_vector_ci.cpp:548
/// The exception that ends a tabular report at its first row when the query's Bioseq has the
/// molecule `other` (psiblast's `-in_msa` with `[molecule=other]`, or `-in_pssm` of such a PSSM):
/// the object manager reads the query's letters of the coding number `coding` (iupacaa 2, ncbieaa 8,
/// ncbistdaa 10) as the coding of a nucleotide sequence
/// (`Incompatible sequence codings: <coding> -> 1`, `CSeqVector_CI::x_FillCache`), where the rows' letters
/// are read ([`TabularSpec::reads_sequences`]). The report's text before the row stays; the run
/// ends with NCBI's exception (exit status 255).
pub fn query_sequence_exception(coding: i32) -> crate::ncbi_exception::NcbiException {
    crate::ncbi_exception::NcbiException::new(
        crate::ncbi_exception::ThrowSite {
            file: "src/objmgr/seq_vector_ci.cpp",
            line: 548,
            kind: "CSeqVectorException::eCodingError",
            function: Some("ncbi::objects::CSeqVector_CI::x_FillCache"),
        },
        format!("Incompatible sequence codings: {coding} -> 1"),
    )
}

/// The end of a report at a row that reads the letters of a query whose molecule is `other`
/// ([`query_sequence_exception`]): what the report holds so far is written (`buffered`), the
/// exception's unwinding flushes the stream (NCBI's flush, as at `run_end`), and the exception is
/// the run's error.
pub fn query_sequence_end(
    writer: &mut dyn crate::report::ostream::ReportWrite,
    buffered: &[u8],
    coding: i32,
) -> anyhow::Error {
    if let Err(error) = writer
        .write_all(buffered)
        .and_then(|()| writer.ncbi_flush())
    {
        return error.into();
    }
    crate::cli::NativeError::exception(&query_sequence_exception(coding)).into()
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:185-203 (the `CATCH_ALL` of
// every application, cited at `cli::NativeError::exception`)
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:160-163 (cited at
// `blastn::tabular::write_blastn_tabular`)
/// The end of the run at a row whose subject's load throws outside the subject block
/// (`TabularWriter::ends_run`): writes the report's rows before it, `buffered`, to `writer`, and
/// the exception's unwinding runs `~CBlastTabularInfo`, which flushes the stream (NCBI's flush,
/// the one of the query's end: a device that fails there ends the run as any tabular failure,
/// not at the exception), ends the reads (`end_reads`: `QueryWarnings::end_run`,
/// `ReadCursor::end_run`; NCBI loads nothing after it) and gives NCBI's exception as the run's
/// error (`blast_xml::writer::run_ending_exception`: `BLAST Database error: <message>`, exit
/// status 2).
pub fn run_end(
    writer: &mut dyn crate::report::ostream::ReportWrite,
    buffered: &[u8],
    exception: &crate::ncbi_exception::NcbiException,
    end_reads: impl FnOnce(),
) -> anyhow::Error {
    if let Err(error) = writer
        .write_all(buffered)
        .and_then(|()| writer.ncbi_flush())
    {
        return error.into();
    }
    end_reads();
    crate::report::blast_xml::writer::run_ending_exception(exception)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:348-358
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:160-163
/// Writes outfmt 20's line of the field names of `program`'s report `spec` on `sink`
/// (`PrintProlog`), then flushes the stream as the destructor of the formatter that wrote it does
/// (`ReportWrite::ncbi_flush`; LOSAT's own writers are flushed too); nothing for the other kinds.
/// The one place of the line in BLASTN, BLASTP, PSIBLAST, RPSBLAST, TBLASTN and TBLASTX: the step
/// that writes outfmt 0 to 4's prolog before the first query batch is read, so that the line
/// reaches its device before the first search strategy request, also where the request goes to
/// another stream object than the report (`-export_search_strategy -` with `-out`, or
/// `-export_search_strategy /dev/stdout`), and before LOSAT's refusals at a query batch or its
/// report, as NCBI's bytes before that point. BLASTX and RPSTBLASTN write it with their other
/// prologs before the search (`blastx::report::write_prolog`).
pub fn write_field_names(
    spec: &TabularSpec,
    program: crate::blastinput::app::Program,
    sink: &mut crate::api::local_blast::OutputSink<'_>,
) -> io::Result<()> {
    use crate::report::ostream::ReportWrite;
    if spec.kind != TabularKind::CsvWithHeader {
        return Ok(());
    }
    let mut writer = crate::cli::NcbiOstream::sink(sink)?;
    TabularWriter::new(spec, program, "", None).prolog(&mut writer)?;
    writer.ncbi_flush()?;
    writer.flush()
}

/// The writer of a tabular report (`TabularWriter::new`).
pub struct TabularWriter<'a> {
    spec: &'a TabularSpec,
    /// The program of the report, whose rules decide where an empty Bioseq handle's row reads
    /// letters (`TabularSpec::empty_handle_stop`, `empty_handle_reads_letters`).
    program: crate::blastinput::app::Program,
    /// Whether the rows are translated alignments (Std-segs), whose minus-strand subject frame
    /// reads the handle (`TabularSpec::empty_handle_stop`, `empty_handle_reads_minus_frame`): the search's
    /// (`translated_subject`) or, for blast_formatter's Std-seg rows, `translated_rows`.
    translated: bool,
    /// The `# BLASTN 2.17.0+` line's program and version.
    program_version: &'a str,
    /// The matrix that scores the rows' pairs of letters for the positives, where the report
    /// prints them (`new`).
    matrix: Option<ScoringMatrix>,
}

impl<'a> TabularWriter<'a> {
    /// The writer of `program`'s report `spec`, whose `# BLASTX 2.17.0+` line names
    /// `program_version`; `matrix` is the matrix of a protein search's positives (`None` for
    /// BLASTN and for a formatter without one: positives are identities): the formatter's
    /// `m_ScoringMatrix`, which `CBlastFormat` makes with `GetAsciiProteinMatrix` (outfmt 0's
    /// matrix, `utils::matrix::protein_display_score`), not the XML's `CBlastFormattingMatrix`.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:183
    /// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:828-830
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1017-1020
    /// NCBI reference (598d8ae6): c++/include/objtools/align_format/tabular.hpp:444-449
    /// The count of the positives is read only by `positive` and `ppos` (`x_PrintNumPositives`,
    /// `x_PrintPercentPositives`): the writer of a report without them keeps no matrix, so its
    /// rows score no pair of letters (the same bytes; decided once for the writer, not per row).
    pub fn new(
        spec: &'a TabularSpec,
        program: crate::blastinput::app::Program,
        program_version: &'a str,
        matrix: Option<ScoringMatrix>,
    ) -> Self {
        Self {
            spec,
            program,
            translated: translated_subject(program),
            program_version,
            matrix: matrix.filter(|_| spec.has_any(&[Positives, PercentPositives])),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:757,915,978-980,1071-1085
    /// The same report's writer for rows that are translated alignments (Std-segs, `kTranslated`)
    /// whatever its program: blast_formatter's Std-seg rows, whose letters follow the report's
    /// program (`GetNoFetch`, `empty_handle_reads_letters`) and whose minus-strand subject frame
    /// the row's form (`GetFrame`, `empty_handle_reads_minus_frame`).
    pub fn translated_rows(self) -> Self {
        Self {
            translated: true,
            ..self
        }
    }

    /// outfmt 20's line of the field names (`PrintProlog` → `PrintFieldSpecs`; the programs write
    /// it before the search, `write_field_names`).
    pub fn prolog(&self, out: &mut dyn Write) -> io::Result<()> {
        if self.spec.kind != TabularKind::CsvWithHeader {
            return Ok(());
        }
        let mut line = Vec::new();
        for (i, field) in self.spec.fields.iter().enumerate() {
            if i > 0 {
                line.extend_from_slice(&self.spec.delimiter);
            }
            line.extend_from_slice(field.name().as_bytes());
        }
        line.push(b'\n');
        out.write_all(&line)
    }

    /// outfmt 7's lines before a query's rows (`PrintHeader`): the program, the query's title,
    /// the database, and when `num_hits` is known the fields (if there are hits) and the count.
    pub fn query_header(
        &self,
        out: &mut dyn Write,
        query_title: &[u8],
        database: &[u8],
        num_hits: Option<usize>,
    ) -> io::Result<()> {
        self.round_query_header(out, None, query_title, database, num_hits)
    }

    /// `query_header` of a report of psiblast's round `iteration` (`Some`), whose lines carry the
    /// round after the program's.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1294-1298
    pub fn round_query_header(
        &self,
        out: &mut dyn Write,
        iteration: Option<u32>,
        query_title: &[u8],
        database: &[u8],
        num_hits: Option<usize>,
    ) -> io::Result<()> {
        self.header_of(
            out,
            iteration,
            query_title,
            HeaderTarget::Database(database),
            num_hits,
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1287-1320
    /// `round_query_header` with the line of `target` after the query's: `# Database:` and the
    /// database's name, or where the formatter has no database name (blast_formatter's `-subject`
    /// archives with `BL2SEQ_LEGACY`) `# Subject:` and the subject Bioseq's text
    /// (`AcknowledgeBlastSubject`: its spaces cut, as the query's).
    pub fn header_of(
        &self,
        out: &mut dyn Write,
        iteration: Option<u32>,
        query_title: &[u8],
        target: HeaderTarget<'_>,
        num_hits: Option<usize>,
    ) -> io::Result<()> {
        if self.spec.kind != TabularKind::Commented {
            return Ok(());
        }
        writeln!(out, "# {}", self.program_version)?;
        if let Some(iteration) = iteration {
            writeln!(out, "# Iteration: {iteration}")?;
        }
        write_outfmt7_query_line(out, query_title)?;
        match target {
            HeaderTarget::Database(database) => {
                out.write_all(b"# Database: ")?;
                out.write_all(database)?;
            }
            HeaderTarget::Subject(text) => {
                out.write_all(b"# Subject: ")?;
                out.write_all(crate::ncbi_str::truncate_spaces(text))?;
            }
        }
        out.write_all(b"\n")?;
        let Some(num_hits) = num_hits else {
            return Ok(());
        };
        if num_hits > 0 {
            let mut line = b"# Fields: ".to_vec();
            for (i, field) in self.spec.fields.iter().enumerate() {
                if i > 0 {
                    line.extend_from_slice(b", ");
                }
                line.extend_from_slice(field.header_name().as_bytes());
            }
            line.push(b'\n');
            out.write_all(&line)?;
        }
        writeln!(out, "# {num_hits} hits found")
    }

    /// outfmt 7's last line (`PrintNumProcessed`).
    pub fn epilog(&self, out: &mut dyn Write, num_queries: usize) -> io::Result<()> {
        if self.spec.kind != TabularKind::Commented {
            return Ok(());
        }
        writeln!(out, "# BLAST processed {num_queries} queries")
    }

    /// Whether the row of `subject` sets the subject's values, as a row whose lookup does not fail
    /// (`TabularSpec::failed_stage`): only then does NCBI look its taxids up
    /// (`TabularNames::row_messages`).
    pub fn sets_subject(&self, subject: &TabularSubject<'_>) -> bool {
        self.spec.failed_stage(subject.lookup).is_none()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:833-847
    /// Whether the row of `subject` reads the subject's definition line where its fields ask it
    /// (`TabularSpec::reads_defline`): unless the subject block stopped before
    /// `ExtractBlastDefline`, at the load of the subject or its id (`FailedStage::Bioseq`,
    /// `FailedStage::SubjectId`).
    pub fn reads_title(&self, subject: &TabularSubject<'_>) -> bool {
        !matches!(
            self.spec.failed_stage(subject.lookup),
            Some(FailedStage::Bioseq | FailedStage::SubjectId)
        )
    }

    /// Whether the row of `subject` posts NCBI's error messages of its read of the subject's
    /// definition line: a read of the title of the writer's key `key` posts (`titles`), the row's
    /// fields read the definition line (`TabularSpec::reads_defline`) and the subject block reaches
    /// `ExtractBlastDefline` (`reads_title`). The one gate of the rows of the five programs, which
    /// then write the posts (`QueryWarnings::title_read`, `TitleDecodes::write_read`).
    pub fn title_posts(
        &self,
        subject: &TabularSubject<'_>,
        titles: Option<&crate::report::query_warnings::TitleDecodes>,
        key: u32,
    ) -> bool {
        titles.is_some_and(|titles| titles.of(key).is_some())
            && self.spec.reads_defline()
            && self.reads_title(subject)
    }

    /// The exception that ends the run at `program`'s row of `subject` with the engine's
    /// identities `num_ident` (`TabularSpec::row_throw` is `EndsRun` for a subject whose load
    /// throws, `SubjectLookup::Throws`: its first row that reads it, the first row of HSPs with
    /// identities where `nident` alone reads it, as `report::db_subject::HitLoads::of_call` takes the
    /// run to end there): the row is not written, and the caller writes the rows before it and
    /// returns the exception (`run_end`); `None` for every other row (a row of such a subject that
    /// reads nothing of it is written as any other).
    pub fn ends_run<'s>(
        &self,
        subject: &TabularSubject<'s>,
        program: crate::blastinput::app::Program,
        num_ident: usize,
    ) -> Option<&'s crate::ncbi_exception::NcbiException> {
        let SubjectLookup::Throws(thrown) = subject.lookup else {
            return None;
        };
        (self
            .spec
            .row_throw_for(program, num_ident, thrown.bioseq_only)
            == Some(crate::report::db_subject::AfterThrow::EndsRun))
        .then_some(thrown.exception)
    }

    /// Whether a row of `subject` fails its lookups (`TabularSpec::failed_stage`), so that it is
    /// written with the subject of the result set's last row that found its subject
    /// (`TabularRows::last_found`, the `kept` of `row`).
    pub fn fails(&self, subject: &TabularSubject<'_>) -> bool {
        !self.sets_subject(subject)
    }

    /// Whether the row of `subject`, whose lookup fails, shows values that a row of `rows` before
    /// it set (`FailedStage`, `kept_by_failed_row`): the titles and the taxonomy of the last hit
    /// found, its id where `SetSubjectId` was not reached, and in `sall*` the ids of the rows
    /// before. No row of a list without those fields, and no first row, does.
    pub fn keeps_hit_before(&self, rows: &TabularRows, subject: &TabularSubject<'_>) -> bool {
        let Some(stage) = self.spec.failed_stage(subject.lookup) else {
            return false;
        };
        let (spec, found) = (self.spec, rows.last_found.is_some());
        let id_kept = stage == FailedStage::Bioseq && !rows.subject_id_emptied;
        (found && spec.fields.iter().any(|&field| kept_by_failed_row(field)))
            || (found
                && id_kept
                && spec.has_any(&[
                    SubjectSeqId,
                    SubjectGi,
                    SubjectAccession,
                    SubjectAccessionVersion,
                ]))
            || ((found || rows.failed_ids.is_some())
                && stage != FailedStage::SubjectIds
                && spec.has_any(&[SubjectAllSeqIds, SubjectAllGis, SubjectAllAccessions]))
    }

    /// One row (`SetFields` then `Print`) of the result set whose formatter state is `rows`,
    /// appended to `out`. A row whose subject lookup fails (`fails`) is given `kept`, the subject
    /// of `rows.last_found()` (`None` before a row that found its subject), whose titles,
    /// taxonomy and `sall*` it shows as NCBI's members keep them; other rows ignore it. `Some`: the
    /// row stops where NCBI has no result (`row_stop_field`), after the fields before it, and the
    /// caller ends the run with the bytes so far (`row_stop_end`).
    pub fn row(
        &self,
        out: &mut Vec<u8>,
        rows: &mut TabularRows,
        query: &TabularQuery<'_>,
        subject: &TabularSubject<'_>,
        kept: Option<&TabularSubject<'_>>,
        hsp: &TabularHsp<'_>,
    ) -> Option<RowStop> {
        // The counts inside the query row's aligned range (`TabularHsp::ops`).
        let hsp = &hsp.within_query_range();
        if let Some(stage) = self.spec.failed_stage(subject.lookup) {
            return self.failed_row(out, rows, query, subject, kept, hsp, stage);
        }
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:833-878,900-908,1071-1085
        // When no field of the subject block is requested, a row of an empty Bioseq handle that
        // did not end at the query block's `catch` enters the counts' block of `SetFields` where
        // its fields and identities open it, and throws there before `Print` writes any byte of
        // this row (only such rows read the row's identities and the query's `caught` here).
        if let SubjectLookup::Failed(failed) = subject.lookup {
            if failed.empty_handle {
                if let Some(kind) = self.spec.empty_handle_stop(
                    self.program == crate::blastinput::app::Program::Blastn,
                    self.translated,
                    hsp.s_frame < 0,
                    hsp.engine_ident,
                    query.caught,
                ) {
                    return Some(RowStop {
                        subject: subject.index,
                        kind,
                        lineless: false,
                    });
                }
            }
        }
        rows.found(subject.index);
        self.found_row(out, query, subject, hsp)
    }

    /// The row of a subject whose lookup fails at `stage`: the fields before the catch (the
    /// scores, the query's ids and `qcovhsp`, `qcovs`, `qcovus`), the values of `x_ResetFields`,
    /// and the kept members of the result set (`TabularRows`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:771-797
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:169-194
    /// `sseqid` of the empty `m_SubjectId` (`SetSubjectId` threw) is `Unknown` and `sgi` 0;
    /// `sacc` and `saccver` read a null `FindBestChoice`, where NCBI stops (`row_stop_field`):
    /// the row ends after the delimiter before that field, without its newline, and gives the
    /// stop (`RowStop`), as at a first row's `staxid`. Where only `x_SetSubjectIds` threw, the
    /// subject's own ids and length were set. Where the load threw (`FailedStage::Bioseq`), the
    /// subject ids are the kept subject's (the empty ones before a row that found its subject,
    /// or after a row that emptied them).
    #[allow(clippy::too_many_arguments)]
    #[cold]
    #[inline(never)]
    fn failed_row(
        &self,
        out: &mut Vec<u8>,
        rows: &mut TabularRows,
        query: &TabularQuery<'_>,
        subject: &TabularSubject<'_>,
        kept: Option<&TabularSubject<'_>>,
        hsp: &TabularHsp<'_>,
        stage: FailedStage,
    ) -> Option<RowStop> {
        let spec = self.spec;
        let stop = match subject.lookup {
            SubjectLookup::Failed(failed) => Some(failed.failure()),
            SubjectLookup::Throws(_) => Some(LookupFailure::thrown()),
            SubjectLookup::MapLength(thrown) => Some(thrown.failure()),
            SubjectLookup::Found => None,
        }
        .and_then(|failure| row_stop_field(Some(spec), failure, !rows.started));
        rows.started = true;
        // The Seq-align id that the catch pushes, and where `x_SetSubjectIds` threw, the lists
        // of the definition lines before the one that throws.
        let (pushed, pushed_gi, lines): ([&[u8]; 2], i64, _) = match subject.lookup {
            SubjectLookup::Failed(failed) => ([failed.full, failed.accession], 0, failed.all_ids),
            SubjectLookup::Throws(thrown) => ([thrown.full, thrown.accession], thrown.gi, None),
            SubjectLookup::MapLength(thrown) => ([thrown.full, thrown.accession], thrown.gi, None),
            SubjectLookup::Found => ([&[][..], &[][..]], 0, None),
        };
        if stage == FailedStage::SubjectId {
            rows.subject_id_emptied = true;
        }
        // `m_SubjectId` as the kept subject set it (a load that throws leaves it), or empty.
        let kept_id = kept.filter(|_| stage == FailedStage::Bioseq && !rows.subject_id_emptied);
        let all_ids = spec.has_any(&[SubjectAllSeqIds, SubjectAllGis, SubjectAllAccessions]);
        if all_ids {
            // `m_SubjectIds` as the last row left it: the kept subject's lists, or those of the
            // failed rows since.
            let lists = rows.failed_ids.get_or_insert_with(|| {
                let mut lists: [Vec<u8>; 3] = Default::default();
                if let Some(kept) = kept {
                    for (list, field) in lists.iter_mut().zip([
                        SubjectAllSeqIds,
                        SubjectAllGis,
                        SubjectAllAccessions,
                    ]) {
                        push_all_ids(list, field, kept);
                    }
                }
                lists
            });
            // `x_SetSubjectIds` clears the lists and pushes the lists of the definition lines
            // before the one that throws; `SetSubjectId` of `list` in the catch pushes the Seq-align id
            // (tabular.cpp:1374-1378).
            if stage == FailedStage::SubjectIds {
                lists.iter_mut().for_each(Vec::clear);
                for line in lines.unwrap_or_default() {
                    for (list, field) in lists.iter_mut().zip([
                        SubjectAllSeqIds,
                        SubjectAllGis,
                        SubjectAllAccessions,
                    ]) {
                        if !list.is_empty() {
                            list.push(b';');
                        }
                        push_defline_id(list, field, line);
                    }
                }
            }
            for (n, list) in lists.iter_mut().enumerate() {
                if !list.is_empty() {
                    list.push(b';');
                }
                match n {
                    0 => list.extend_from_slice(pushed[0]),
                    1 => push_num(list, pushed_gi),
                    _ => list.extend_from_slice(pushed[1]),
                }
            }
        }
        // The query's block of `SetFields` sets `m_QueryLength` and `qcovhsp`; `qlen`'s own
        // block comes after the catch's `return -1`.
        let query_block = spec.has_any(&[
            QuerySeqId,
            QueryGi,
            QueryAccession,
            QueryAccessionVersion,
            QueryCovHsp,
        ]);
        let names = kept.map(|kept| RowNames::of(spec, kept));
        let subject_set = stage == FailedStage::SubjectIds;
        // `SetSubjectId` set `m_SubjectId` before the throw (`SubjectIds`, `Length`).
        let own_id = subject_set || stage == FailedStage::Length;
        for (i, field) in spec.fields.iter().enumerate() {
            if i > 0 {
                out.extend_from_slice(&spec.delimiter);
            }
            if let Some((_, reason)) = stop.filter(|&(at, _)| at == i) {
                return Some(RowStop {
                    subject: subject.index,
                    kind: RowStopKind::Refused(reason),
                    lineless: false,
                });
            }
            if kept_by_failed_row(*field) {
                match (kept, &names) {
                    (Some(kept), Some(names)) => self.subject_field(out, *field, kept, names),
                    // Before a row that found its subject: the members as constructed (empty).
                    // `staxid` reads an uninitialised `m_SubjectTaxId` there in a first row
                    // (`row_stop_field`, which stopped above).
                    _ => {
                        let quoted = spec.is_csv()
                            && matches!(
                                field,
                                SubjectSciNames | SubjectCommonNames | SubjectBlastNames
                            );
                        if quoted {
                            write_quoted(out, NA);
                        } else {
                            out.extend_from_slice(NA);
                        }
                    }
                }
                continue;
            }
            if let Some(kept) = kept_id {
                match field {
                    SubjectSeqId => out.extend_from_slice(kept.id),
                    SubjectAccession => out.extend_from_slice(kept.accession),
                    SubjectAccessionVersion => out.extend_from_slice(kept.accession_version),
                    SubjectGi => push_num(out, kept.gi),
                    _ => {}
                }
                if matches!(
                    field,
                    SubjectSeqId | SubjectAccession | SubjectAccessionVersion | SubjectGi
                ) {
                    continue;
                }
            }
            let lists = rows.failed_ids.as_ref();
            let list = |n: usize| lists.map_or(&[][..], |lists| lists[n].as_slice());
            match field {
                QuerySeqId => out.extend_from_slice(query.id),
                QueryAccession => out.extend_from_slice(query.accession),
                QueryAccessionVersion => out.extend_from_slice(query.accession_version),
                QueryGi => push_num(out, query.gi as usize),
                QueryLength => push_num(out, if query_block { query.length } else { 0 }),
                SubjectSeqId if own_id => out.extend_from_slice(subject.id),
                SubjectAccession if own_id => out.extend_from_slice(subject.accession),
                SubjectAccessionVersion if own_id => {
                    out.extend_from_slice(subject.accession_version)
                }
                SubjectGi if own_id => push_num(out, subject.gi),
                SubjectSeqId => out.extend_from_slice(b"Unknown"),
                SubjectGi => push_num(out, 0),
                SubjectAccession | SubjectAccessionVersion => {}
                SubjectAllSeqIds => out.extend_from_slice(list(0)),
                SubjectAllGis => out.extend_from_slice(list(1)),
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:257-264
                // Where `x_SetSubjectIds` pushed a definition line without a Seq-id before the
                // line that threw, `x_PrintSubjectAllAccessions` stops there with the same null
                // pointer after the earlier lines' accessions and `;`.
                SubjectAllAccessions
                    if subject_set
                        && lines.unwrap_or_default().iter().any(|line| line.lineless) =>
                {
                    for (n, line) in lines.unwrap_or_default().iter().enumerate() {
                        if n > 0 {
                            out.push(b';');
                        }
                        if line.lineless {
                            return Some(RowStop {
                                subject: subject.index,
                                kind: RowStopKind::Refused(RowRefusal::LinelessAccession),
                                lineless: true,
                            });
                        }
                        out.extend_from_slice(&line.accession);
                    }
                }
                SubjectAllAccessions => out.extend_from_slice(list(2)),
                SubjectLength => push_num(out, if subject_set { subject.length } else { 0 }),
                Evalue => {
                    write_evalue_ncbi_tabular_raw(out, hsp.evalue).expect("a Vec takes every byte")
                }
                BitScore => {
                    write_bitscore_ncbi(out, hsp.bit_score).expect("a Vec takes every byte")
                }
                Score => push_num(out, hsp.score),
                PercentIdentical => out.extend_from_slice(b"0.000"),
                PercentPositives => out.extend_from_slice(b"0.00"),
                Frames => out.extend_from_slice(b"0/0"),
                QuerySeq | SubjectSeq | Btop => {}
                SubjectStrand => out.extend_from_slice(NA),
                QueryCovSubject => push_coverage(out, subject.qcovs),
                QueryCovUniqSubject => push_coverage(out, subject.qcovus),
                QueryCovHsp => push_coverage(out, hsp.qcovhsp),
                // The other counts and coordinates keep `x_ResetFields`' 0.
                _ => push_num(out, 0),
            }
        }
        out.push(b'\n');
        None
    }

    /// The row of a subject whose lookup does not fail. Inline in its one caller (`row`), so that
    /// such a row costs no call more than before the rows whose lookups fail (no NCBI
    /// counterpart: code placement only).
    #[inline(always)]
    fn found_row(
        &self,
        out: &mut Vec<u8>,
        query: &TabularQuery<'_>,
        subject: &TabularSubject<'_>,
        hsp: &TabularHsp<'_>,
    ) -> Option<RowStop> {
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:973-1027
        // (the identities and positives counted again from the rows, and the BTOP string). A pair
        // of letters is scored only by the matrix of a writer whose report prints the positives
        // (`new`).
        let (num_ident, positives) = match hsp.rows {
            Some((qrow, srow)) => row_counts(qrow, srow, hsp.ops, self.matrix),
            None => (hsp.num_ident, hsp.num_ident),
        };
        let spec = self.spec;
        // Only a field of NCBI's alignment block (`TabularSpec::shows_counts`) sets the frames
        // (`SetCounts`); without one `frames` and `sframe` keep the 0 of `x_ResetFields`.
        let counts_set = spec.shows_counts();
        let frames = |hsp: &TabularHsp<'_>| {
            if counts_set {
                (hsp.q_frame, hsp.s_frame)
            } else {
                (0, 0)
            }
        };
        let names = RowNames::of(spec, subject);
        for (i, field) in spec.fields.iter().enumerate() {
            if i > 0 {
                out.extend_from_slice(&spec.delimiter);
            }
            match field {
                QuerySeqId => out.extend_from_slice(query.id),
                QueryAccession => out.extend_from_slice(query.accession),
                QueryAccessionVersion => out.extend_from_slice(query.accession_version),
                QueryGi => push_num(out, query.gi as usize),
                QueryLength => push_num(out, query.length),
                SubjectSeqId => out.extend_from_slice(subject.id),
                SubjectAccession => out.extend_from_slice(subject.accession),
                SubjectAccessionVersion => out.extend_from_slice(subject.accession_version),
                SubjectGi => push_num(out, subject.gi),
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:257-264
                // `x_PrintSubjectAllAccessions`: writes `;` and each earlier line's accession
                // before `s_GetSeqIdListString` throws on a definition line without a Seq-id.
                SubjectAllAccessions if !subject.all_ids.is_empty() => {
                    for (n, ids) in subject.all_ids.iter().enumerate() {
                        if n > 0 {
                            out.push(b';');
                        }
                        if ids.lineless {
                            return Some(RowStop {
                                subject: subject.index,
                                kind: RowStopKind::Refused(RowRefusal::LinelessAccession),
                                lineless: true,
                            });
                        }
                        out.extend_from_slice(&ids.accession);
                    }
                }
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:224-231
                // `x_PrintSubjectAllGis` and `x_PrintSubjectAllAccessions` (tabular.cpp:238-264)
                // are the same loop with `eGi` and `eAccession`.
                SubjectAllSeqIds | SubjectAllGis | SubjectAllAccessions => {
                    push_all_ids(out, *field, subject)
                }
                SubjectLength => push_num(out, subject.length),
                QueryStart => push_num(out, hsp.q_start),
                QueryEnd => push_num(out, hsp.q_end),
                SubjectStart => push_num(out, hsp.s_start),
                SubjectEnd => push_num(out, hsp.s_end),
                QuerySeq => push_alignment_row(
                    out,
                    hsp.rows.map_or(&[][..], |rows| rows.0),
                    hsp.ops,
                    AlignRow::Query,
                ),
                SubjectSeq => push_alignment_row(
                    out,
                    hsp.rows.map_or(&[][..], |rows| rows.1),
                    hsp.ops,
                    AlignRow::Subject,
                ),
                Evalue => {
                    write_evalue_ncbi_tabular_raw(out, hsp.evalue).expect("a Vec takes every byte")
                }
                BitScore => {
                    write_bitscore_ncbi(out, hsp.bit_score).expect("a Vec takes every byte")
                }
                Score => push_num(out, hsp.score),
                AlignmentLength => push_num(out, hsp.length),
                PercentIdentical => out.extend_from_slice(
                    format_percent_identity_ncbi(num_ident, hsp.length, 3).as_bytes(),
                ),
                NumIdentical => push_num(out, num_ident),
                // NCBI reference (598d8ae6): c++/include/objtools/align_format/tabular.hpp:478
                Mismatches => push_num(out, hsp.length as i64 - num_ident as i64 - hsp.gaps as i64),
                Positives => push_num(out, positives),
                GapOpenings => push_num(out, hsp.gap_opens),
                Gaps => push_num(out, hsp.gaps),
                PercentPositives => out.extend_from_slice(
                    format_percent_identity_ncbi(positives, hsp.length, 2).as_bytes(),
                ),
                Frames => {
                    let (q_frame, s_frame) = frames(hsp);
                    push_num(out, q_frame);
                    out.push(b'/');
                    push_num(out, s_frame);
                }
                QueryFrame => push_num(out, hsp.q_frame),
                SubjectFrame => push_num(out, frames(hsp).1),
                Btop => {
                    if let Some((qrow, srow)) = hsp.rows {
                        write_btop(out, qrow, srow, hsp.ops);
                    }
                }
                SubjectTaxId | SubjectTaxIds | SubjectSciName | SubjectCommonName
                | SubjectBlastName | SubjectSuperKingdom | SubjectSciNames | SubjectCommonNames
                | SubjectBlastNames | SubjectSuperKingdoms | SubjectTitle | SubjectAllTitles => {
                    self.subject_field(out, *field, subject, &names)
                }
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1063-1070
                SubjectStrand => out.extend_from_slice(if !subject.nucleotide {
                    NA
                } else if hsp.s_start - hsp.s_end > 0 {
                    b"minus"
                } else {
                    b"plus"
                }),
                QueryCovSubject => push_coverage(out, subject.qcovs),
                QueryCovUniqSubject => push_coverage(out, subject.qcovus),
                QueryCovHsp => push_coverage(out, hsp.qcovhsp),
            }
        }
        out.push(b'\n');
        None
    }

    /// The bytes that the fields of `query`'s ids (`qseqid`, `qacc`, `qaccver`) write in a row
    /// (`found_row`). No NCBI counterpart: an estimate of a row's size for the cut of a parallel
    /// writer, never a byte of the report.
    pub fn query_bytes(&self, query: &TabularQuery<'_>) -> usize {
        self.spec
            .fields
            .iter()
            .map(|field| match field {
                QuerySeqId => query.id.len(),
                QueryAccession => query.accession.len(),
                QueryAccessionVersion => query.accession_version.len(),
                _ => 0,
            })
            .sum()
    }

    /// The bytes that the fields of `subject` alone write in a row of a subject whose lookups
    /// find what they ask (`found_row`): its ids and their lists, its length, its titles and its
    /// taxonomy, with the names the row's lookups find. No NCBI counterpart: an estimate of a
    /// row's size for the cut of a parallel writer, never a byte of the report.
    pub fn subject_bytes(&self, subject: &TabularSubject<'_>) -> usize {
        let names = RowNames::of(self.spec, subject);
        let mut out = Vec::new();
        for field in &self.spec.fields {
            match field {
                SubjectSeqId => out.extend_from_slice(subject.id),
                SubjectAccession => out.extend_from_slice(subject.accession),
                SubjectAccessionVersion => out.extend_from_slice(subject.accession_version),
                SubjectGi => push_num(&mut out, subject.gi),
                SubjectAllSeqIds | SubjectAllGis | SubjectAllAccessions => {
                    push_all_ids(&mut out, *field, subject)
                }
                SubjectLength => push_num(&mut out, subject.length),
                SubjectTaxId | SubjectTaxIds | SubjectSciName | SubjectCommonName
                | SubjectBlastName | SubjectSuperKingdom | SubjectSciNames | SubjectCommonNames
                | SubjectBlastNames | SubjectSuperKingdoms | SubjectTitle | SubjectAllTitles => {
                    self.subject_field(&mut out, *field, subject, &names)
                }
                _ => {}
            }
        }
        out.len()
    }

    /// A field of `subject` that a row whose lookup fails keeps from the last row that found its
    /// subject (`kept_by_failed_row`: the taxonomy and the titles), with the row's names `names`.
    #[inline(always)]
    fn subject_field(
        &self,
        out: &mut Vec<u8>,
        field: TabularField,
        subject: &TabularSubject<'_>,
        names: &RowNames<'_>,
    ) {
        let csv = self.spec.is_csv();
        match field {
            SubjectTaxId => match subject.taxonomy.taxid {
                0 => out.extend_from_slice(NA),
                taxid => push_num(out, taxid),
            },
            SubjectTaxIds => {
                if subject.taxonomy.taxids.is_empty() {
                    out.extend_from_slice(NA);
                }
                for (n, taxid) in subject.taxonomy.taxids.iter().enumerate() {
                    if n > 0 {
                        out.push(b';');
                    }
                    push_num(out, *taxid);
                }
            }
            // The names of `RowNames`: an empty singular name is `N/A`, an empty list of
            // plural names `N/A`; the scientific, common and blast names are quoted in a CSV
            // (`NStr::Quote`, so `N/A` too and an empty name not), the super kingdoms never.
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:337-359
            SubjectSciName | SubjectCommonName | SubjectBlastName | SubjectSuperKingdom => {
                let name = match field {
                    SubjectSciName => names.sci,
                    SubjectCommonName => names.common,
                    SubjectBlastName => names.blast,
                    _ => names.kingdom,
                };
                if name.is_empty() {
                    out.extend_from_slice(NA);
                } else if csv && field != SubjectSuperKingdom {
                    write_quoted(out, name);
                } else {
                    out.extend_from_slice(name);
                }
            }
            SubjectSciNames | SubjectCommonNames | SubjectBlastNames | SubjectSuperKingdoms => {
                let list = match field {
                    SubjectSciNames => &names.scis,
                    SubjectCommonNames => &names.commons,
                    SubjectBlastNames => &names.blasts,
                    _ => &names.kingdoms,
                };
                let joined = if list.is_empty() {
                    NA.to_vec()
                } else {
                    list.join(&b';')
                };
                if csv && field != SubjectSuperKingdoms {
                    write_quoted(out, &joined);
                } else {
                    out.extend_from_slice(&joined);
                }
            }
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:387-440
            // `x_PrintSubjectTitle` is the `stitle` arm below, `x_PrintSubjectAllTitles` the
            // `salltitles` arm after it. An absent title is empty in `titles`, so both read as
            // `N/A`.
            SubjectTitle => match subject.titles.and_then(|titles| titles.first()) {
                Some(title) if !title.is_empty() => out.extend_from_slice(title),
                _ => out.extend_from_slice(NA),
            },
            SubjectAllTitles => match subject.titles.filter(|titles| !titles.is_empty()) {
                Some(titles) => {
                    for (n, title) in titles.iter().enumerate() {
                        if n > 0 {
                            out.extend_from_slice(b"<>");
                        }
                        out.extend_from_slice(if title.is_empty() { NA } else { title });
                    }
                }
                None => out.extend_from_slice(NA),
            },
            _ => unreachable!("not a field that a failed row keeps"),
        }
    }
}

/// `sallseqid`, `sallgi` or `sallacc` (`field`) of `subject` as its row prints them: the ids of
/// its definition lines joined by `;`, or a subject's own ids where it has none.
#[inline(always)]
fn push_all_ids(out: &mut Vec<u8>, field: TabularField, subject: &TabularSubject<'_>) {
    if subject.all_ids.is_empty() {
        match field {
            SubjectAllSeqIds => out.extend_from_slice(subject.id),
            SubjectAllGis => push_num(out, subject.gi),
            _ => out.extend_from_slice(subject.accession),
        }
    }
    for (n, ids) in subject.all_ids.iter().enumerate() {
        if n > 0 {
            out.push(b';');
        }
        push_defline_id(out, field, ids);
    }
}

/// The id of one definition line that `sallseqid`, `sallgi` or `sallacc` (`field`) prints.
#[inline(always)]
fn push_defline_id(out: &mut Vec<u8>, field: TabularField, ids: &DeflineIds) {
    match field {
        SubjectAllSeqIds => out.extend_from_slice(&ids.id),
        SubjectAllGis => push_num(out, ids.gi),
        _ => out.extend_from_slice(&ids.accession),
    }
}

/// The taxonomy names of one row (`x_SetTaxInfoAll` and `x_SetTaxInfo`, after `x_ResetFields`):
/// empty unless a field shows them. A lookup that fails (no taxonomy database, a taxid it does not
/// know) leaves the names empty, except that with `staxids` among the fields NCBI fills the
/// scientific and common names with `N/A` so that their list matches the taxids.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:612-633
#[derive(Default)]
struct RowNames<'a> {
    sci: &'a [u8],
    common: &'a [u8],
    blast: &'a [u8],
    kingdom: &'a [u8],
    /// The plural names: by taxid of `staxids` (scientific, common), and the sorted sets of the
    /// blast names and super kingdoms (`set<string>`).
    scis: Vec<&'a [u8]>,
    commons: Vec<&'a [u8]>,
    blasts: Vec<&'a [u8]>,
    kingdoms: Vec<&'a [u8]>,
}

impl<'a> RowNames<'a> {
    #[inline(always)]
    fn of(spec: &TabularSpec, subject: &TabularSubject<'a>) -> Self {
        let mut names = RowNames::default();
        let lookup = |taxid: i32| subject.names.and_then(|names| names.get(taxid));
        let fillers = spec.has(SubjectTaxIds);
        if spec.checks_taxdb() {
            for &taxid in &subject.taxonomy.taxids {
                match lookup(taxid) {
                    Some(found) => {
                        names.scis.push(&found.scientific_name);
                        names.commons.push(&found.common_name);
                        if valid_name(&found.blast_name) {
                            names.blasts.push(&found.blast_name);
                        }
                        // A kingdom past NCBI's mapping of taxdb.btd is not written
                        // (`TabularNames::look_up` refuses a field that writes it).
                        if let Ok(kingdom) = found.super_kingdom.as_deref() {
                            if valid_name(kingdom) {
                                names.kingdoms.push(kingdom);
                            }
                        }
                    }
                    None if fillers => {
                        names.scis.push(NA);
                        names.commons.push(NA);
                    }
                    None => {}
                }
            }
            for set in [&mut names.blasts, &mut names.kingdoms] {
                set.sort_unstable();
                set.dedup();
            }
        }
        let taxid = subject.taxonomy.taxid;
        if spec.has_singular_names() && taxid != 0 {
            match lookup(taxid) {
                Some(found) => {
                    names.sci = &found.scientific_name;
                    names.common = &found.common_name;
                    if valid_name(&found.blast_name) {
                        names.blast = &found.blast_name;
                    }
                    if let Ok(kingdom) = found.super_kingdom.as_deref() {
                        if valid_name(kingdom) {
                            names.kingdom = kingdom;
                        }
                    }
                }
                None if fillers => {
                    names.sci = NA;
                    names.common = NA;
                }
                None => {}
            }
        }
        names
    }
}

fn push_num(out: &mut Vec<u8>, value: impl std::fmt::Display) {
    let _ = write!(out, "{value}");
}

fn push_coverage(out: &mut Vec<u8>, value: i32) {
    if value < 0 {
        out.extend_from_slice(NA);
    } else {
        push_num(out, value);
    }
}

/// The BTOP string of two rows, the columns of the edit script `ops` (`TabularHsp::ops`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1001-1027
/// The rows' end gaps are spaces (`push_alignment_row`), so an end-gap column is the pair of a
/// letter and a space. Rows without end gaps (every alignment but some Smith-Waterman redos', and
/// the rows of an empty script) take the columns as they are.
pub fn write_btop(out: &mut Vec<u8>, qrow: &[u8], srow: &[u8], ops: &[GapEditOp]) {
    let columns = qrow.iter().copied().zip(srow.iter().copied());
    if !has_any_end_gaps(ops) {
        write_btop_columns(out, columns);
        return;
    }
    let q_span = row_end_gaps(ops, AlignRow::Query).span(ops_span_len(ops, qrow.len()));
    let s_span = row_end_gaps(ops, AlignRow::Subject).span(ops_span_len(ops, srow.len()));
    if q_span == (0, qrow.len()) && s_span == (0, srow.len()) {
        write_btop_columns(out, columns);
    } else {
        write_btop_columns(
            out,
            columns
                .enumerate()
                .map(|(column, (q, s))| (end_char(q, column, q_span), end_char(s, column, s_span))),
        );
    }
}

/// `write_btop` of the column pairs `columns` (query letter, subject letter).
#[inline(always)]
fn write_btop_columns(out: &mut Vec<u8>, columns: impl Iterator<Item = (u8, u8)>) {
    let mut matches = 0usize;
    for (q, s) in columns {
        if q == s {
            matches += 1;
        } else {
            if matches > 0 {
                push_num(out, matches);
                matches = 0;
            }
            out.push(q);
            out.push(s);
        }
    }
    if matches > 0 {
        push_num(out, matches);
    }
}

/// The letter of column `column` of a row whose columns between its end gaps are `span`
/// (`serial::seqalign::RowEndGaps::span`): NCBI's end character, a space, outside them.
fn end_char(letter: u8, column: usize, span: (usize, usize)) -> u8 {
    if column < span.0 || column >= span.1 {
        b' '
    } else {
        letter
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:238
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3552-3556
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1017-1020
/// The matrix of the tables that rpsblast's and rpstblastn's formatter writes: none, as their
/// options carry no matrix name (the `.aux` matrix goes to the search's options only), so the
/// tables count the identities as the positives.
pub(crate) const RPS_FORMATTER_MATRIX: Option<ScoringMatrix> = None;

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:361-373
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1006-1020
/// The identities (`nident`) and the positives (`positive`) of the rendered rows `qrow` and `srow`
/// of the edit script `ops`, as a row of a field list counts them with the formatter's `matrix`.
/// Inline in the row's writer (no NCBI counterpart: code placement only).
#[inline(always)]
pub(crate) fn row_counts(
    qrow: &[u8],
    srow: &[u8],
    ops: &[GapEditOp],
    matrix: Option<ScoringMatrix>,
) -> (usize, usize) {
    if !has_any_end_gaps(ops) {
        count_row_ident_and_positives(qrow, srow, matrix)
    } else {
        count_row_ident_and_positives_end_gaps(qrow, srow, ops, matrix)
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:361-373
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1006-1020
/// Identities and positives of tabular rows without end gaps: the letters that are equal, and
/// those with a positive score in `matrix`. Its own function, not inline in `found_row` (which is
/// inline in `row`), so that the counters stay in registers whatever the caller's register
/// pressure, and the count without a matrix (positives are the identities) is one vectorizable
/// pass (no NCBI counterpart: code placement only).
#[inline(never)]
fn count_row_ident_and_positives(
    qrow: &[u8],
    srow: &[u8],
    matrix: Option<ScoringMatrix>,
) -> (usize, usize) {
    match matrix {
        None => {
            let ident = qrow.iter().zip(srow).filter(|&(&q, &s)| q == s).count();
            (ident, ident)
        }
        Some(matrix) => {
            let (mut ident, mut positive) = (0usize, 0usize);
            for (&q, &s) in qrow.iter().zip(srow) {
                if q == s {
                    ident += 1;
                    positive += 1;
                } else if crate::utils::matrix::protein_display_score(matrix, q, s) > 0 {
                    positive += 1;
                }
            }
            (ident, positive)
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:361-373
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1006-1020
/// Identities and positives of tabular rows that carry leading or trailing end gaps (rendered as
/// spaces rather than `-`).
#[cold]
#[inline(never)]
fn count_row_ident_and_positives_end_gaps(
    qrow: &[u8],
    srow: &[u8],
    ops: &[GapEditOp],
    matrix: Option<ScoringMatrix>,
) -> (usize, usize) {
    let q_span = row_end_gaps(ops, AlignRow::Query).span(ops_span_len(ops, qrow.len()));
    let s_span = row_end_gaps(ops, AlignRow::Subject).span(ops_span_len(ops, srow.len()));
    let (mut ident, mut positive) = (0usize, 0usize);
    for (col, (&q, &s)) in qrow.iter().zip(srow).enumerate() {
        let q = end_char(q, col, q_span);
        let s = end_char(s, col, s_span);
        if q == s {
            ident += 1;
            positive += 1;
        } else if matrix.is_some_and(|m| crate::utils::matrix::protein_display_score(m, q, s) > 0) {
            positive += 1;
        }
    }
    (ident, positive)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:982-986
/// `qseq` or `sseq`: the row `row` (`which`) of the edit script `ops` with `-` for its inner gaps
/// and a space (NCBI's end character, which the tabular writer does not set) for its end gaps
/// (`serial::seqalign::row_end_gaps`, `TabularHsp::ops`), where it has some.
fn push_alignment_row(out: &mut Vec<u8>, row: &[u8], ops: &[GapEditOp], which: AlignRow) {
    if !has_any_end_gaps(ops) {
        out.extend_from_slice(row);
        return;
    }
    let span = row_end_gaps(ops, which).span(ops_span_len(ops, row.len()));
    if span == (0, row.len()) {
        out.extend_from_slice(row);
        return;
    }
    out.extend(
        row.iter()
            .enumerate()
            .map(|(column, &letter)| end_char(letter, column, span)),
    );
}

/// `seq_percent_coverage` (`qcovs`) of one hit, a subject or the subjects that the report shows as
/// one (`SubjectCoverage::Group`), whose HSPs cover `covered` query letters
/// (`subject_covered_length`): those letters in percent of `query_length`, 0.5 added below 99,
/// cut to an integer; -1 (`N/A`) when nothing is covered.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:629-643
pub fn coverage_percent(covered: usize, query_length: usize) -> i32 {
    if covered == 0 || query_length == 0 {
        return -1;
    }
    let mut pct = 100.0 * covered as f64 / query_length as f64;
    if pct < 99.0 {
        pct += 0.5;
    }
    pct as i32
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:629-643
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:2969-2992
/// `GetMasterCoverage` (`qcovs`) of one hit of a search, a subject or the subjects that the report
/// shows as one (`SubjectCoverage::Group`), whose HSPs' query rows run over the 0-based positions
/// `ranges` (first and last, in the Seq-aligns' order): each row's
/// `CRange<TSeqPos>` (`hit_sort::master_range`) merged as `blast_formatter`'s `qcovs` and the
/// pairwise query cover merge them (`hit_sort::master_covered_length`, the one merge). `ranges`
/// holds those ranges after.
pub fn subject_covered_length(ranges: &mut [(u64, u64)]) -> usize {
    use crate::report::hit_sort::{master_covered_length, master_range};
    for range in ranges.iter_mut() {
        *range = master_range(*range);
    }
    master_covered_length(ranges) as usize
}

/// What the rows of one hit list of a query's tabular report show for `qcovs` and `qcovus`
/// (`subject_coverage`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SubjectCoverage {
    /// The coverage of the HSPs of the lists of this range, the first of which is this one.
    Group(std::ops::Range<usize>),
    /// The coverage of the group's first list.
    Kept,
    /// `N/A`.
    Unset,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:612-660
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:707-735
/// What the rows of each hit list `lists[i]` of a query's tabular report show for `qcovs` and
/// `qcovus` (`InsertSubjectScores`, then `x_SetQueryCovSubject` and `x_SetQueryCovUniqSubject` of
/// each row), `subject_of` giving the subject of a list (`None` for a list without HSPs) by its
/// index in `parsed` (the subjects with parsed Seq-ids, as the writer reads them): the lists that
/// follow each other and whose subjects the writer shows in one hit (`blast_xml::hit_ranges` with
/// `db_subject::rank_joins_in_hit`: their Seq-align ids match) are one group, whose coverage, of
/// the HSPs of all its lists, its first list's rows show; a later list's rows show that coverage
/// where its subject's Seq-align id has the FASTA string of the one before it, which the rows
/// compare (`ParsedSubject::alignment_fasta`: a holder's record in a subject's place keeps the
/// subject's Seq-align id, `ParsedSubject::shown_by`), whatever their definition lines, else
/// `N/A`, as do those of the group's lists after it (the rows forget the coverage). A list without
/// HSPs is `Unset`. The one reading of both rules for every program.
pub fn subject_coverage<T>(
    lists: &[T],
    subject_of: impl Fn(&T) -> Option<usize>,
    parsed: &[Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>],
) -> Vec<SubjectCoverage> {
    // The FASTA string of the Seq-align id of subject `index`; `None` for a subject without
    // parsed Seq-ids, which joins no other subject (`rank_joins_in_hit`).
    let fasta = |index: usize| {
        parsed
            .get(index)
            .and_then(Option::as_deref)
            .map(crate::report::db_subject::ParsedSubject::alignment_fasta)
    };
    let joins = |earlier: usize, later: usize| {
        crate::report::db_subject::rank_joins_in_hit(parsed, earlier, later)
    };
    let mut coverage = vec![SubjectCoverage::Unset; lists.len()];
    for range in super::blast_xml::hit_ranges(lists, &subject_of, joins) {
        let mut previous = subject_of(&lists[range.start]);
        let mut kept = true;
        for (index, list) in lists
            .iter()
            .enumerate()
            .take(range.end)
            .skip(range.start + 1)
        {
            let Some(s_idx) = subject_of(list) else {
                continue;
            };
            kept = kept
                && previous.is_some_and(|previous| {
                    previous == s_idx || fasta(previous).is_some_and(|id| fasta(s_idx) == Some(id))
                });
            if kept {
                coverage[index] = SubjectCoverage::Kept;
            }
            previous = Some(s_idx);
        }
        let start = range.start;
        coverage[start] = SubjectCoverage::Group(range);
    }
    coverage
}

/// The query coverage of the HSPs of one subject in percent cut to an integer (`qcovhsp`), the
/// one rule of every program: `x_SetQueryCovSeqalign` reads the `hsp_percent_coverage` of the
/// Seq-align that the formatter gets, which `Blast_HSPGetQueryCoverage` makes of the HSP's span,
/// its letters in its query context, and the context's length, the length that the program's
/// Seq-align builder gives it (the searched letters; a translated query's span is residues of its
/// frame). Where that Seq-align has no such score, it counts the Seq-align's own span of the
/// query (letters of the record: a translated query's nucleotides) against the tabular query
/// length (`m_QueryLength`: the `-query_loc` range as given, tabular.cpp:786-790).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1397-1447
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1308-1309,1382-1383
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3162-3205
/// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:518-533
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:737-747
/// A gapped search makes one Seq-align per HSP, with its scores. An ungapped search makes one
/// Seq-align of a subject's HSPs, each a Dense-diag (BLASTN, BLASTP) or a Std-seg (the
/// translated programs) with its scores. The formatter splits a Seq-align of several into one per
/// HSP that takes those scores, and keeps one of a single HSP as it is: its scores are on the
/// Dense-diag or Std-seg, and `x_GetNamedScore` reads only the Seq-align's own, so the span
/// counts against the tabular query length. In BLASTN, BLASTP and TBLASTN both spans are the
/// HSP's query letters, so the counts differ only where the range as given passes the record's
/// end.
///
/// Everything the choice reads belongs to the subject (`of_subject`), so a report makes it once
/// per subject and its rows only divide (`of_hsp`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct QueryCoveragePerHsp {
    /// The Seq-align's own span counts (a subject's single HSP of an ungapped search), not the
    /// HSP's span in its context.
    seqalign: bool,
    /// The length that the counted span divides.
    length: i32,
}

impl QueryCoveragePerHsp {
    /// The rule of a subject's `hsps` HSPs of a search that is `ungapped` or not: their spans
    /// in a query context of `context_length`, or the Seq-align's span against `query_length`.
    pub fn of_subject(ungapped: bool, hsps: usize, context_length: i32, query_length: i32) -> Self {
        if ungapped && hsps == 1 {
            Self {
                seqalign: true,
                length: query_length,
            }
        } else {
            Self {
                seqalign: false,
                length: context_length,
            }
        }
    }

    /// The `qcovhsp` of one of the subject's HSPs: `span` letters in its query context,
    /// `seqalign_span` in its Seq-align.
    #[inline]
    pub fn of_hsp(self, span: i32, seqalign_span: i32) -> i32 {
        let covered = if self.seqalign { seqalign_span } else { span };
        crate::report::serial::seqalign::query_coverage(0, covered, self.length) as i32
    }
}

#[cfg(test)]
#[path = "tabular_tests.rs"]
mod tests;
