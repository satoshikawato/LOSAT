//! NCBI's application layer shared by the BLASTP, TBLASTN and TBLASTX command lines
//! (`CBlastAppArgs::SetOptions` and the `CATCH_ALL` of the applications): the error
//! frames, the `-outfmt` string (read so by all five programs), the `-seg` and
//! `-comp_based_stats` strings that NCBI reads in its option handlers, after the input and
//! output files are opened.

use crate::wording::{ENGINE_ERROR, QUERY_ERROR, QUERY_OPTIONS_ERROR};
use std::path::Path;

use crate::blastinput::value_parsers::SegSpec;
use crate::cli::NativeError;
use crate::report::archive::options::RequestKind;

use crate::wording::USER_MANUAL_FOOTER;

/// An error that NCBI raises as `CInputException` (an option handler or `Validate`).
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:172-176
/// Exception (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES`, exception 12): directs users to
/// `USER_MANUAL_FOOTER` ("Please refer to the LOSAT user manual.").
pub fn options_error(message: &str) -> anyhow::Error {
    options_error_bytes(message.as_bytes())
}

/// [`options_error`] of a message's bytes (a matrix name that NCBI's buffer cuts inside a
/// character: `stats::protein_options::print_matrix_message`).
pub fn options_error_bytes(message: &[u8]) -> anyhow::Error {
    NativeError {
        exit: 1,
        message: [
            QUERY_OPTIONS_ERROR.as_bytes(),
            b" ",
            message,
            format!("\n{USER_MANUAL_FOOTER}\n").as_bytes(),
        ]
        .concat(),
    }
    .into()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1543-1548
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1824-1844
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1927-1947
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_local_priv.hpp:1320-1398
// NCBI reference (598d8ae6): c++/include/algo/blast/core/hspfilter_besthit.h:80-91
/// The HSP filtering check of NCBI's hit saving options (`BlastHSPFilteringOptionsValidate`,
/// after the hit list size, e-value and intron checks): the best hit filter's values, set by
/// `best_hit_overhang` or `best_hit_score_edge` (the other one at its default, 0.1), must lie
/// strictly between 0 and 0.5, and the best hit filter cannot run with culling (a
/// `culling_limit` above 0: a smaller one sets no culling) in the preliminary stage, where both
/// run. The command line's parser keeps every value inside (`-best_hit_*` above 0 and below
/// 0.5, and either option excludes `-culling_limit`), so only an imported search strategy meets
/// NCBI's error.
pub fn check_hsp_filtering(
    culling_limit: Option<i32>,
    best_hit_overhang: Option<f64>,
    best_hit_score_edge: Option<f64>,
) -> anyhow::Result<()> {
    match hsp_filtering_error(culling_limit, best_hit_overhang, best_hit_score_edge) {
        Some(message) => Err(options_error(message)),
        None => Ok(()),
    }
}

/// The message of [`check_hsp_filtering`]'s error, for a program that raises NCBI's option
/// errors itself (BLASTX's `SemanticOptionsError`).
pub(crate) fn hsp_filtering_error(
    culling_limit: Option<i32>,
    best_hit_overhang: Option<f64>,
    best_hit_score_edge: Option<f64>,
) -> Option<&'static str> {
    if best_hit_overhang.is_none() && best_hit_score_edge.is_none() {
        return None;
    }
    let outside = |value: Option<f64>| value.is_some_and(|value| value <= 0.0 || value >= 0.5);
    (outside(best_hit_overhang)
        || outside(best_hit_score_edge)
        || culling_limit.is_some_and(|limit| limit > 0))
    .then_some("HSP Filtering options invalid")
}

/// NCBI's engine error of a traceback that fails (`engine_error`): the traceback's own setup of a
/// split batch whose chunks found nothing (`blastn::query_split::UnmetChecks`), a failed
/// Smith-Waterman redo of a batch (`sw_batch_failed_error`). The one text of BLASTN's, BLASTP's,
/// BLASTX's, PSIBLAST's, DELTABLAST's and TBLASTN's error there.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/traceback_stage.cpp:251-252
pub const TRACEBACK_FAILED: &str = "Traceback failed";

/// An error that NCBI raises as a `CBlastException` that is neither an option nor a
/// memory error (exit 3); `message` is written as its bytes (a path in it as the system's).
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:225-227
pub fn engine_error(message: impl AsRef<[u8]>) -> anyhow::Error {
    engine_native_error(message.as_ref()).into()
}

/// `engine_error` as the `NativeError` itself.
pub(crate) fn engine_native_error(message: &[u8]) -> NativeError {
    NativeError {
        exit: 3,
        message: [ENGINE_ERROR.as_bytes(), b" ", message, b"\n"].concat(),
    }
}

/// An error of a reader of NCBI's objtools (`CObjReaderParseException`: the FASTA reader's, the
/// alignment reader's of psiblast's `-in_msa`), which the applications report with the reader's
/// message and exit 1. The one producer of that line.
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:181-184
pub fn query_error(message: &str) -> anyhow::Error {
    NativeError {
        exit: 1,
        message: format!("{QUERY_ERROR} {message}\n").into(),
    }
    .into()
}

// NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:275,289-291,300-302 (TBLASTX's
// loop is the same, tblastx_app.cpp:176-207; BLASTN's loop, blastn_app.cpp:295-318)
// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-276
/// An error of a query batch's search that comes after the reports of the batches before, for
/// every program: NCBI searches a batch and prints its reports before it reads the next one, so
/// when the search of a batch stops NCBI has printed the reports of the batches before, without
/// the epilog. The one type of that concept (line RG item X-short-bat-2, X4's Q2): the error held
/// is the run's error as it is, NCBI's own (`engine_error`, exit 3; a reader error of a header file
/// that the batch's hit lists reach, `common::database::stored_title`, rpsblast's profile
/// sequences read by a batch's traceback, a lookup that fails on a file in a batch's prefetch, a
/// `-use_sw_tback` redo whose batch's last redone match fails, `Traceback failed`) or LOSAT's
/// refusal of a step where NCBI crashes, does not finish or stops (exit 1: a fetch of a header
/// that cannot be read under a negative seqid list, a Smith-Waterman redo without end, a query
/// chunk split again or without a query, a
/// lookup of a batch's loads that reads a record of an empty `taxdb.btd`,
/// `common::database::batch_loads_error`).
/// The batch loop that meets it writes those reports (for the first batch, the prologs), then the
/// failing batch's reader messages and search strategy posts, then NCBI's warning of `utf8` where
/// the run has not posted it, and returns the error it holds, its message unchanged: TBLASTX's
/// (`tblastx::blast_engine::run_impl`; its X2c refusal's form is the Owner's decision of
/// 2026-11-16 on line RG's Q-X2c: "the results of the query batches before are written"; its
/// other refusals, and those of the programs below, take that form by drop-in survey
/// DECISIONS 44, the Owner's 2026-11-03 (b): no check before the search, extended to each
/// program, Owner-delegated), TBLASTN's
/// (`tblastn::tblastn_app::batch_failure`), BLASTX's (`blastx::native`), BLASTN's
/// (`blastn::blast_engine::run::run_in_pool`: its titles and prefetch, and its set-up failures
/// and database search errors, `context_statistics::setup_failure` and `database_search_error`),
/// and BLASTP's, psiblast's and rpsblast's (`blastp::blast_engine::search_after_formatter`, which
/// searches all batches together and then the batches before the failing one again alone, so it
/// needs `query`). Any other refusal of a batch's search comes before the run's first byte. A
/// tabular row at which NCBI stops (`report::tabular::FailedLookupRefusal`, or NCBI's alignment
/// exception, `report::tabular::RowStopKind::UnresolvedRow`) does not use this type: every
/// program's tabular writer meets the stop while writing that batch's report, after the reports
/// and posts of the batches before and that batch's posts and report bytes up to the stopping
/// field, and ends the run there (`report::tabular::row_stop_end`).
#[derive(Debug)]
pub(crate) struct ErrorAfterBatchReports {
    pub(crate) error: anyhow::Error,
    /// The first query of the failing batch (in the numbering of the search call that raised
    /// it), where the raising step knows it: a driver that searches all batches together
    /// (BLASTP's `search_after_formatter`) reads it; a loop that searches one batch at a time has
    /// the batch in hand (`None` there).
    pub(crate) query: Option<usize>,
    /// The first UTF8String that the batch's reads before the failure (in NCBI's order), or the
    /// failed read itself before its failure, took for a VisibleString
    /// (`common::database::HeaderReader::first_utf8`): NCBI posted its warning before the error
    /// (`common::database::Utf8Read::post`).
    pub(crate) utf8: Option<crate::algorithm::common::database::Utf8Read>,
    /// The ordinal ids of the subjects whose headers the batch's Seq-aligns read up to the
    /// failed one, which ends them (that one alone until the batch adds the reads before it,
    /// `after_seq_aligns`), whose titles NCBI posted before the error (`title_posts`); for a
    /// failure of the batch's prefetch, which comes after all of its Seq-aligns, all of their
    /// reads (`of_seq_aligns`); empty for a failure elsewhere (a fetch).
    pub(crate) title_reads: Vec<u32>,
    /// The posts of the failing batch's prefetch, where the failure comes after it (BLASTP's,
    /// psiblast's and deltablast's refusal of a sequence found by a generated id at the batch's
    /// reports, `run_call`; line RG item X7-1r), written after the posts of `title_reads`;
    /// empty elsewhere.
    pub(crate) prefetch_posts: crate::report::diag_log::Posts,
    /// deltablast's walk of `-db` that the failing call made before it failed, where it makes the
    /// report that a domain section formatted before the failure made
    /// (`blastp::MadeFirstWalk`, `with_made_first_walk`); `None` elsewhere.
    pub(crate) made_first_walk: Option<crate::algorithm::blastp::MadeFirstWalk>,
}

impl ErrorAfterBatchReports {
    /// `error` of the batch that a loop searching one batch at a time has in hand.
    #[cold]
    pub(crate) fn new(error: anyhow::Error) -> Self {
        Self {
            error,
            query: None,
            utf8: None,
            title_reads: Vec::new(),
            prefetch_posts: Default::default(),
            made_first_walk: None,
        }
    }

    /// `error` of the batch whose first query is `query`.
    #[cold]
    pub(crate) fn of_batch(query: usize, error: anyhow::Error) -> Self {
        Self {
            error,
            query: Some(query),
            utf8: None,
            title_reads: Vec::new(),
            prefetch_posts: Default::default(),
            made_first_walk: None,
        }
    }

    /// The failure of a search call whose first query is the run's query `start` (BLASTP's block
    /// search, `blastp::blast_engine::x_search_block_again`), in the run's numbering: the first
    /// query of the failing batch (`query`) and that of the batch of its UTF8String read (`utf8`),
    /// so that a step of the run asks both against the run's queries.
    #[cold]
    pub(crate) fn in_run_from(mut self, start: usize) -> Self {
        self.query = self.query.map(|query| start + query);
        if let Some(read) = self.utf8.as_mut() {
            read.query += start;
        }
        self
    }

    /// `error` of a batch whose Seq-aligns NCBI makes from the reads `reads` (as
    /// `common::database::batch_title_posts` takes them: the ordinal ids of the subjects of its
    /// final hit lists, query by query in the order of each list), where it
    /// is an `ErrorAfterBatchReports` of the read of one of them (`title_reads`): with the reads
    /// before the first of that one, which NCBI made before it failed.
    pub(crate) fn after_seq_aligns(
        error: anyhow::Error,
        reads: impl IntoIterator<Item = u32>,
    ) -> anyhow::Error {
        match error.downcast::<ErrorAfterBatchReports>() {
            Ok(mut failure) => {
                if let &[failed] = failure.title_reads.as_slice() {
                    failure.title_reads = reads
                        .into_iter()
                        .take_while(|&ordinal| ordinal != failed)
                        .chain([failed])
                        .collect();
                }
                anyhow::Error::new(failure)
            }
            Err(error) => error,
        }
    }

    /// `error` of a batch whose prefetch failed after NCBI made all of its Seq-aligns from the
    /// reads `reads` (as `after_seq_aligns` takes them), where it is an `ErrorAfterBatchReports`
    /// that names no read: NCBI posted the titles of all of them before the error (the
    /// prefetch's own loads before its stop post nothing, `common::database::prefetch_stop`; a
    /// refusal where NCBI crashes at a load is LOSAT's, which takes no loads' posts either).
    #[cold]
    #[inline(never)]
    pub(crate) fn of_seq_aligns(
        error: anyhow::Error,
        reads: impl IntoIterator<Item = u32>,
    ) -> anyhow::Error {
        match error.downcast::<ErrorAfterBatchReports>() {
            Ok(mut failure) => {
                if failure.title_reads.is_empty() {
                    failure.title_reads = reads.into_iter().collect();
                }
                anyhow::Error::new(failure)
            }
            Err(error) => error,
        }
    }

    /// NCBI's posts of the titles that the failed batch's Seq-aligns read before the error
    /// (`title_reads`), delegating to `common::database::failed_batch_title_posts`.
    #[cold]
    #[inline(never)]
    pub(crate) fn title_posts(
        &self,
        db: &crate::seqdb::SeqDb,
        utf8_posted: bool,
        program: &str,
    ) -> anyhow::Result<crate::report::diag_log::Posts> {
        crate::algorithm::common::database::failed_batch_title_posts(
            &self.title_reads,
            db,
            utf8_posted,
            program,
        )
    }

    /// `error` of a batch that fails after NCBI's reads of its Seq-aligns' headers (its
    /// prefetch), with `read`, the first of those reads that met a UTF8String (`first_utf8`),
    /// where it is the failure of a named batch (`query`) without one: NCBI posted its warning
    /// before the failure.
    pub(crate) fn after_reads(
        error: anyhow::Error,
        read: Option<&crate::algorithm::common::database::Utf8Read>,
    ) -> anyhow::Error {
        match error.downcast::<ErrorAfterBatchReports>() {
            Ok(mut failure) => {
                if failure.query.is_some() && failure.utf8.is_none() {
                    failure.utf8 = read.cloned();
                }
                anyhow::Error::new(failure)
            }
            Err(error) => error,
        }
    }

    /// `error` of a batch that fails after its prefetch, where it is the failure of a named batch
    /// (`query`): with that batch's prefetch posts, taken out of `posts` (each batch's, by its
    /// first query), which NCBI wrote before it.
    pub(crate) fn after_prefetch(
        error: anyhow::Error,
        posts: &mut Vec<(usize, crate::report::diag_log::Posts)>,
    ) -> anyhow::Error {
        match error.downcast::<ErrorAfterBatchReports>() {
            Ok(mut failure) => {
                if let Some(at) = failure
                    .query
                    .and_then(|query| posts.iter().position(|(first, _)| *first == query))
                {
                    failure.prefetch_posts = posts.remove(at).1;
                }
                anyhow::Error::new(failure)
            }
            Err(error) => error,
        }
    }

    /// `error` with deltablast's walk `walk` of `-db` that its call made before it failed
    /// (`made_first_walk`), where it is an `ErrorAfterBatchReports` and the call made one.
    #[cold]
    #[inline(never)]
    pub(crate) fn with_made_first_walk(
        error: anyhow::Error,
        walk: Option<crate::algorithm::blastp::MadeFirstWalk>,
    ) -> anyhow::Error {
        let Some(walk) = walk else {
            return error;
        };
        match error.downcast::<ErrorAfterBatchReports>() {
            Ok(mut failure) => {
                failure.made_first_walk = Some(walk);
                anyhow::Error::new(failure)
            }
            Err(error) => error,
        }
    }

    /// The error held, where `error` is an `ErrorAfterBatchReports`, else `error` as it is.
    pub(crate) fn held(error: anyhow::Error) -> anyhow::Error {
        error
            .downcast::<Self>()
            .map_or_else(|error| error, |failure| failure.error)
    }
}

impl std::fmt::Display for ErrorAfterBatchReports {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.error)
    }
}

impl std::error::Error for ErrorAfterBatchReports {}

/// NCBI's error for a search without `-subject` (and without `-db`), which the handler of
/// the database arguments raises before the query and the output are opened.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2558-2562
pub fn missing_subject_error() -> anyhow::Error {
    options_error("Either a BLAST database or subject sequence(s) must be specified")
}

/// NCBI's error for a subject file without records, raised when the subjects are read.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:375-380
pub fn empty_subjects_error() -> anyhow::Error {
    engine_error("Empty CBlastQueryVector")
}

/// NCBI's output format numbers (`CFormattingArgs::EOutputFormat`).
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/blastinput/blast_args.hpp:1023-1074
pub mod output_format {
    pub const PAIRWISE: i32 = 0;
    pub const QUERY_ANCHORED_IDENTITIES: i32 = 1;
    pub const QUERY_ANCHORED_NO_IDENTITIES: i32 = 2;
    pub const FLAT_QUERY_ANCHORED_IDENTITIES: i32 = 3;
    pub const FLAT_QUERY_ANCHORED_NO_IDENTITIES: i32 = 4;
    pub const XML: i32 = 5;
    pub const TABULAR: i32 = 6;
    pub const TABULAR_WITH_COMMENTS: i32 = 7;
    pub const ASN_TEXT: i32 = 8;
    pub const ASN_BINARY: i32 = 9;
    pub const COMMA_SEPARATED_VALUES: i32 = 10;
    pub const ARCHIVE_FORMAT: i32 = 11;
    pub const JSON_SEQALIGN: i32 = 12;
    pub const JSON: i32 = 13;
    pub const XML2: i32 = 14;
    pub const JSON_S: i32 = 15;
    pub const XML2_S: i32 = 16;
    pub const SAM: i32 = 17;
    pub const TAX_FORMAT: i32 = 18;
    pub const AIRR_REARRANGEMENT: i32 = 19;
    pub const COMMA_SEPARATED_VALUES_WITH_HEADER: i32 = 20;
    pub const FASTA: i32 = 21;
    pub const END_VALUE: i32 = 22;
}

use output_format::*;

/// A `-outfmt` value as NCBI's `ParseFormattingString` reads it: the format number and the
/// custom specification (fields and a delimiter) that remains for it (only the tabular,
/// comma-separated and SAM formats keep one).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FormatChoice {
    pub number: i32,
    /// The custom fields (`custom_fmt_spec`), without a `delim=` token.
    pub spec: Vec<u8>,
    /// The custom delimiter (`custom_delim`), empty when none is given.
    pub delimiter: Vec<u8>,
}

impl FormatChoice {
    /// Whether a custom specification (fields or a delimiter) remains.
    pub fn custom(&self) -> bool {
        !self.spec.is_empty() || !self.delimiter.is_empty()
    }

    /// The format as LOSAT's reports read it: the number and the custom fields.
    pub fn normalized(&self) -> Vec<u8> {
        let mut out = self.number.to_string().into_bytes();
        if !self.spec.is_empty() {
            out.push(b' ');
            out.extend_from_slice(&self.spec);
        }
        out
    }
}

/// A `-outfmt` value after the early reading that every program's `run` makes before its option
/// handlers (`early_format_choice`): the choice it read, or the value left to the formatting
/// handler. A deferred value has no format number and no custom specification, so the type has
/// nothing to read for it: a place that needs the choice takes it from `parsed`, `number` or
/// `at_formatting_handler`, and says what it does for a value not read yet.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum EarlyFormat {
    /// A value that NCBI's `ParseFormattingString` read.
    Parsed(FormatChoice),
    /// A value that does not parse, of a run that writes or reads a search strategy file: NCBI
    /// reads no `-outfmt` before its option handlers, and the program's formatting handler reads
    /// the value again and stops with its error (`at_formatting_handler`; for an imported strategy
    /// `report::archive::read::import::before_database`).
    Deferred,
}

impl EarlyFormat {
    /// The choice that was read, none for a deferred value.
    pub fn parsed(&self) -> Option<&FormatChoice> {
        match self {
            EarlyFormat::Parsed(choice) => Some(choice),
            EarlyFormat::Deferred => None,
        }
    }

    /// The format number that was read, none for a deferred value.
    pub fn number(&self) -> Option<i32> {
        self.parsed().map(|choice| choice.number)
    }

    /// The choice at the program's formatting handler, the last of its option handlers: a
    /// deferred value reads the value `outfmt` again, with NCBI's error (the one owner of where
    /// the value's error comes), any other is as read.
    pub fn at_formatting_handler(&self, outfmt: impl AsRef<[u8]>) -> anyhow::Result<FormatChoice> {
        match self {
            EarlyFormat::Parsed(choice) => Ok(choice.clone()),
            EarlyFormat::Deferred => parse_formatting_string(outfmt),
        }
    }

    /// `report_format` of the choice; a deferred value has no report (its error comes at the
    /// formatting handler).
    pub fn report_format(
        &self,
        program: Program,
        out: Option<&Path>,
    ) -> anyhow::Result<Option<ReportFormat>> {
        match self {
            EarlyFormat::Parsed(choice) => report_format(choice, program, out),
            EarlyFormat::Deferred => Ok(None),
        }
    }
}

/// The reports of NCBI's search programs: every `EOutputFormat` that blastn, blastp, blastx,
/// tblastn or tblastx writes (blast_args.hpp:1023-1074 above). The AIRR rearrangement (19)
/// and FASTA (21) formats are igblastn's and magicblast's (`formatting_handler_check`).
/// Which of them LOSAT writes is `Program::writes`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(i32)]
pub enum ReportFormat {
    Pairwise = PAIRWISE,
    QueryAnchoredIdentities = QUERY_ANCHORED_IDENTITIES,
    QueryAnchoredNoIdentities = QUERY_ANCHORED_NO_IDENTITIES,
    FlatQueryAnchoredIdentities = FLAT_QUERY_ANCHORED_IDENTITIES,
    FlatQueryAnchoredNoIdentities = FLAT_QUERY_ANCHORED_NO_IDENTITIES,
    Xml = XML,
    Tabular = TABULAR,
    TabularWithComments = TABULAR_WITH_COMMENTS,
    AsnText = ASN_TEXT,
    AsnBinary = ASN_BINARY,
    CommaSeparatedValues = COMMA_SEPARATED_VALUES,
    ArchiveFormat = ARCHIVE_FORMAT,
    JsonSeqalign = JSON_SEQALIGN,
    Json = JSON,
    Xml2 = XML2,
    JsonS = JSON_S,
    Xml2S = XML2_S,
    Sam = SAM,
    TaxFormat = TAX_FORMAT,
    CommaSeparatedValuesWithHeader = COMMA_SEPARATED_VALUES_WITH_HEADER,
}

impl ReportFormat {
    /// The report of NCBI's format number; `None` for 19 and 21 (the formats of other
    /// programs) and for a number outside `EOutputFormat`.
    pub fn from_number(number: i32) -> Option<Self> {
        use ReportFormat::*;
        Some(match number {
            PAIRWISE => Pairwise,
            QUERY_ANCHORED_IDENTITIES => QueryAnchoredIdentities,
            QUERY_ANCHORED_NO_IDENTITIES => QueryAnchoredNoIdentities,
            FLAT_QUERY_ANCHORED_IDENTITIES => FlatQueryAnchoredIdentities,
            FLAT_QUERY_ANCHORED_NO_IDENTITIES => FlatQueryAnchoredNoIdentities,
            XML => Xml,
            TABULAR => Tabular,
            TABULAR_WITH_COMMENTS => TabularWithComments,
            ASN_TEXT => AsnText,
            ASN_BINARY => AsnBinary,
            COMMA_SEPARATED_VALUES => CommaSeparatedValues,
            ARCHIVE_FORMAT => ArchiveFormat,
            JSON_SEQALIGN => JsonSeqalign,
            JSON => Json,
            XML2 => Xml2,
            JSON_S => JsonS,
            XML2_S => Xml2S,
            SAM => Sam,
            TAX_FORMAT => TaxFormat,
            COMMA_SEPARATED_VALUES_WITH_HEADER => CommaSeparatedValuesWithHeader,
            _ => return None,
        })
    }

    /// NCBI's number of the format (`-outfmt`).
    pub fn number(self) -> i32 {
        self as i32
    }

    /// Whether NCBI writes a query's result warnings (an invalid query, O replaced by X,
    /// ...) with the query's report: not for the structured formats, whose report returns
    /// before them. (The reader's warnings of a query batch are written when it is read,
    /// whatever the format.)
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1431-1452
    pub fn writes_query_warnings(self) -> bool {
        use ReportFormat::*;
        !matches!(
            self,
            AsnText
                | AsnBinary
                | Xml
                | Xml2
                | Json
                | Xml2S
                | JsonS
                | JsonSeqalign
                | Sam
                | ArchiveFormat
        )
    }

    /// Whether the report is the search's Seq-aligns as they are (outfmt 8, 9 and 12, the
    /// Seq-annot of each query, and 11, the archive): their `num_ident` is the traceback's count,
    /// which the other reports' formatters do not show (they count on the sequences they read).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:690-706
    /// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1067-1071
    pub fn writes_seqaligns(self) -> bool {
        use ReportFormat::*;
        matches!(self, AsnText | AsnBinary | JsonSeqalign | ArchiveFormat)
    }

    /// Whether the report's writer, as the first format, writes the texts of the subjects that a
    /// query's report reads one by one (where the batch's prefetch is off) where it reads each
    /// (`QueryWarnings::subject_read`): outfmt 0 (description lines and alignment headings), 1 to 4
    /// (description lines, and the subjects with alignments before the section, which NCBI's
    /// merge loads first, showalign.cpp:2003), 5 (`Hit`s), the tabular rows (6, 7, 10 and 20) and
    /// the organism report (18, at each Seq-align it does not skip, `report::tax_report`); the
    /// others write them before the query's report.
    ///
    /// Whether the report writes the description table with its `-html` id links, and with
    /// `-html` reads NCBI's formatter registries (`./.ncbirc`, InitConfig) while it writes: the
    /// pairwise report (0) and the query-anchored ones (1 to 4), which NCBI's apps give the same
    /// `eHtml` flag (blast_format.cpp `s_SetFlags`). The one rule of `formats_link_ids` and of the
    /// formats that get the posts of those reads (`report::query_warnings::report_posts`).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:617-640
    pub fn writes_html_links(self) -> bool {
        use ReportFormat::*;
        matches!(
            self,
            Pairwise
                | QueryAnchoredIdentities
                | QueryAnchoredNoIdentities
                | FlatQueryAnchoredIdentities
                | FlatQueryAnchoredNoIdentities
        )
    }

    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:837-838
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:997
    pub fn places_subject_reads(self) -> bool {
        use ReportFormat::*;
        matches!(
            self,
            Pairwise
                | QueryAnchoredIdentities
                | QueryAnchoredNoIdentities
                | FlatQueryAnchoredIdentities
                | FlatQueryAnchoredNoIdentities
                | Xml
                | Json
                | Xml2
                | JsonS
                | Xml2S
                | Tabular
                | TabularWithComments
                | CommaSeparatedValues
                | TaxFormat
                | CommaSeparatedValuesWithHeader
        )
    }

    /// Whether NCBI's report writer joins adjacent hits whose Seq-align ids match into one `Hit`
    /// (`Xml`, `Xml2`, `Json`, `Xml2S`, `JsonS`), reading only the first copy's subject Bioseq.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:478-487
    /// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:476-509
    pub fn joins_adjacent_copies(self) -> bool {
        use ReportFormat::*;
        matches!(self, Xml | Xml2 | Json | Xml2S | JsonS)
    }
}

/// LOSAT's search programs, for what depends on the program in the reading of `-outfmt`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastn_args.cpp:104
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastp_args.cpp:95 (c++/src/algo/blast/blastinput/blastx_args.cpp:113,
/// tblastn_args.cpp:110 and tblastx_args.cpp:104 are the same)
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Program {
    Blastn,
    Blastp,
    Blastx,
    Tblastn,
    Tblastx,
}

impl Program {
    /// The name in LOSAT's rejections ("... is not supported by LOSAT's BLASTN").
    pub fn name(self) -> &'static str {
        match self {
            Program::Blastn => "BLASTN",
            Program::Blastp => "BLASTP",
            Program::Blastx => "BLASTX",
            Program::Tblastn => "TBLASTN",
            Program::Tblastx => "TBLASTX",
        }
    }

    /// NCBI's name of the program, as its diagnostics prefix reads it (`Warning: [blastn] ...`).
    pub fn ncbi_name(self) -> &'static str {
        match self {
            Program::Blastn => "blastn",
            Program::Blastp => "blastp",
            Program::Blastx => "blastx",
            Program::Tblastn => "tblastn",
            Program::Tblastx => "tblastx",
        }
    }

    /// The query batch size that the program's application reads (`GetQueryBatchSize` of its
    /// arguments, with an imported strategy's task set on them) when `BATCH_SIZE` is not set:
    /// tblastx's and blastx's 10002 nucleotides (blastx's for any task of the application without
    /// its multi-threaded mode, a TBLASTX one too), tblastn's 20000 and blastp's 10000 residues.
    /// `None` for BLASTN's application, which asks without a default (its `CBatchSizeMixer`,
    /// `query_batch::LoopBatchSizes::of_blastn_app`). A run's batches are its running
    /// application's, also where it runs another program's options (`ImportRun::app`).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastn_args.cpp:131-135
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/tblastx_args.cpp:129-133
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastx_args.cpp:143-149
    /// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:69-141
    pub(crate) fn fixed_query_batch_size(self) -> Option<u32> {
        match self {
            Program::Blastn => None,
            Program::Tblastx | Program::Blastx => Some(10002),
            Program::Tblastn => Some(20000),
            Program::Blastp => Some(10000),
        }
    }

    /// Whether NCBI's formatting arguments of the program have `eIsSAM` (blastn only).
    pub fn is_sam(self) -> bool {
        self == Program::Blastn
    }

    /// NCBI's `-outfmt` numbers of the program, in order: every format of `ReportFormat`
    /// (`EOutputFormat` without igblastn's 19 and magicblast's 21), SAM (17) where `is_sam`. LOSAT
    /// Web offers them all (its `describe`): which ones the program writes is `writes`, and
    /// `blast_formatter` refuses the others in LOSAT's words.
    ///
    /// NCBI reference (598d8ae6): c++/include/algo/blast/blastinput/blast_args.hpp:1023-1074
    pub fn ncbi_formats(self) -> impl Iterator<Item = i32> {
        (0..END_VALUE).filter(move |&number| match ReportFormat::from_number(number) {
            Some(ReportFormat::Sam) => self.is_sam(),
            Some(_) => true,
            None => false,
        })
    }

    /// Whether LOSAT's program writes custom tabular field lists (BLASTN, BLASTP and BLASTX
    /// write them with `report::tabular`).
    pub fn custom_fields(self) -> bool {
        self.shared_tabular()
    }

    /// Whether the program writes its tabular reports with a field list or a delimiter, and
    /// outfmt 10 and 20, through the shared `report::tabular` (every field, `delim=`): BLASTN
    /// (line CLI C2, PR 1), TBLASTN and TBLASTX (PR 2), BLASTP, with psiblast, which runs
    /// BLASTP's engine, and BLASTX (PR 3).
    pub fn shared_tabular(self) -> bool {
        matches!(
            self,
            Program::Blastn
                | Program::Blastp
                | Program::Blastx
                | Program::Tblastn
                | Program::Tblastx
        )
    }

    /// Whether LOSAT's program writes the format: the one table of the formats of every
    /// program. One arm per format, grouped by the line OF track that adds it, so that a
    /// change for one format edits its own line. No NCBI counterpart: NCBI's programs write
    /// every format of `ReportFormat` (blastn alone writes SAM, `report_format`).
    pub fn writes(self, format: ReportFormat) -> bool {
        use ReportFormat::*;
        match format {
            // Written today by every program.
            Pairwise => true,
            Tabular => true,
            TabularWithComments => true,
            // Line RG T3 (the query-anchored formats 1 to 4, `report::query_anchored`): BLASTP
            // (T3a), BLASTN and TBLASTN (T3b), BLASTX and TBLASTX (T3c): every program.
            QueryAnchoredIdentities
            | QueryAnchoredNoIdentities
            | FlatQueryAnchoredIdentities
            | FlatQueryAnchoredNoIdentities => true,
            // 10 and 20 with the shared tabular writer (line CLI C2).
            CommaSeparatedValues => self.shared_tabular(),
            // Line RG T2: the organism report, which reads the hit lists as the shared tabular
            // writer does (`report::tax_report`).
            TaxFormat => self.shared_tabular(),
            CommaSeparatedValuesWithHeader => self.shared_tabular(),
            // Line OF track S (structured formats): 5 for BLASTP and BLASTN (OF4a), BLASTX
            // (OF4b part 1), TBLASTN (OF4b part 3) and TBLASTX (OF4b part 4): every program;
            // 15 and 16 (JSON_S, XML2_S) for every program: BLASTP (OF5a part 1), BLASTN (OF5a part 2),
            // BLASTX (OF5b part 1), TBLASTN (OF5b part 2) and TBLASTX (OF5b part 3).
            Xml => true,
            AsnText => true,
            AsnBinary => true,
            // OF8a: the BLAST archive for BLASTN (part 1) and BLASTP (part 2); OF8b: BLASTX
            // (part 1), TBLASTN (part 2) and TBLASTX (part 3): every program.
            ArchiveFormat => true,
            JsonSeqalign => true,
            // 13 and 14 (BLAST JSON and XML2 as side files and a master file): every program
            // (BLASTP and BLASTN: OF5c part 1; BLASTX, TBLASTN, TBLASTX: part 2).
            Json => true,
            Xml2 => true,
            JsonS => true,
            Xml2S => true,
            // Line OF track S: SAM for BLASTN alone (OF6).
            Sam => self == Program::Blastn,
        }
    }
}

/// NCBI's reading of a `-outfmt` value, which `SetOptions` does before every other handler
/// (`ArchiveFormatRequested`), with NCBI's errors.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2801-2851
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:260-263
/// `NStr::TruncateSpaces` (`eTrunc_Both`) is `ncbi_str::truncate_spaces_str`; `NStr::StringToInt`
/// is `ncbi_str::string_to_int` (its digits end at a NUL, as NCBI's do).
pub fn parse_formatting_string(spec: impl AsRef<[u8]>) -> anyhow::Result<FormatChoice> {
    use crate::ncbi_str::truncate_spaces;
    let choice = truncate_spaces(spec.as_ref());
    let (choice, custom_slice) = match choice.iter().position(|&b| b == b' ') {
        Some(pos) => (&choice[..pos], &choice[pos + 1..]),
        None => (choice, &[][..]),
    };
    let mut custom = custom_slice.to_vec();
    let mut delimiter = Vec::new();
    if custom.starts_with(b"delim") {
        let token_end = custom
            .iter()
            .position(|&b| b == b' ')
            .unwrap_or(custom.len());
        let token = custom[..token_end].to_vec();
        let Some(eq) = token.iter().position(|&b| b == b'=') else {
            return Err(options_error(
                "Delimiter format is invalid. Valid format is delim=<delimiter value>",
            ));
        };
        delimiter = token[eq + 1..].to_vec();
        let mut replaced = Vec::with_capacity(custom.len());
        let mut i = 0;
        while i < custom.len() {
            if !token.is_empty() && custom[i..].starts_with(&token) {
                i += token.len();
            } else {
                replaced.push(custom[i]);
                i += 1;
            }
        }
        custom = truncate_spaces(&replaced).to_vec();
    }
    let Ok(number) = crate::ncbi_str::string_to_int(choice, 0) else {
        return Err(options_error_bytes(
            &[b"'", choice, b"' is not a valid output format"].concat(),
        ));
    };
    if !(0..END_VALUE).contains(&number) {
        return Err(NativeError {
            exit: 255,
            message: "Error: Formatting choice is out of range\n".into(),
        }
        .into());
    }
    let keeps_spec = matches!(
        number,
        TABULAR
            | TABULAR_WITH_COMMENTS
            | COMMA_SEPARATED_VALUES
            | COMMA_SEPARATED_VALUES_WITH_HEADER
            | SAM
    );
    if !keeps_spec {
        custom.clear();
        delimiter.clear();
    }
    Ok(FormatChoice {
        number,
        spec: custom,
        delimiter,
    })
}

/// The report of a format choice. A format that NCBI runs and LOSAT's program does not
/// write (`Program::writes`) is rejected here, before the inputs are read; `None` is a
/// format that NCBI itself rejects later (`formatting_handler_check`, `xinclude_check`),
/// where the run then stops: SAM (17) in a program without `eIsSAM`, AIRR rearrangement (19),
/// FASTA (21), and the XInclude formats (13, 14) written to standard output. A custom
/// specification is rejected unless the program writes custom fields
/// (`Program::custom_fields`), and a custom delimiter unless it writes them with the shared
/// tabular writer (`Program::shared_tabular`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2874-2886
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:891-893
pub fn report_format(
    choice: &FormatChoice,
    program: Program,
    out: Option<&Path>,
) -> anyhow::Result<Option<ReportFormat>> {
    let to_standard_output = out.is_none_or(|path| path.as_os_str() == "-");
    let name = program.name();
    let format = match ReportFormat::from_number(choice.number) {
        Some(ReportFormat::Sam) if !program.is_sam() => return Ok(None),
        Some(ReportFormat::Json | ReportFormat::Xml2) if to_standard_output => return Ok(None),
        Some(format) if program.writes(format) => format,
        None if matches!(choice.number, AIRR_REARRANGEMENT | FASTA) => return Ok(None),
        _ => anyhow::bail!(
            "output format {} is not supported by LOSAT's {name}",
            choice.number
        ),
    };
    // SAM reads its own words and ignores a delimiter (`CBlast_SAM_Formatter::x_ProcessCustomSpec`).
    let is_sam = format == ReportFormat::Sam;
    if choice.custom() && !program.custom_fields() && !is_sam {
        anyhow::bail!(
            "a custom output format specification (fields or a delimiter) is not supported by LOSAT's {name}"
        );
    }
    if !choice.delimiter.is_empty() && !is_sam && !program.shared_tabular() {
        anyhow::bail!(
            "a custom delimiter (delim=) in the output format is not supported by LOSAT's {name}"
        );
    }
    Ok(Some(format))
}

/// NCBI's errors for the formats of other programs, which the formatting handler raises
/// after the input and output files are opened.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2874-2886
///
/// Then NCBI's check of a custom delimiter (`report::tabular::custom_delimiter_conflict`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2887
pub fn formatting_handler_check(choice: &FormatChoice, program: Program) -> anyhow::Result<()> {
    formatting_handler_check_with(choice, program.is_sam())
}

/// `formatting_handler_check` of formatting arguments made with `eIsSAM` (`is_sam`) or without:
/// the search programs' (`Program::is_sam`) and blast_formatter's, whose formatting arguments
/// are made for SAM and not for a query (blast_formatter.cpp:131, `blast_formatter::formatting`).
pub fn formatting_handler_check_with(choice: &FormatChoice, is_sam: bool) -> anyhow::Result<()> {
    match choice.number {
        SAM if !is_sam => Err(options_error("SAM format is only applicable to blastn")),
        AIRR_REARRANGEMENT => Err(options_error(
            "AIRR rearrangement format is only applicable to igblastn",
        )),
        FASTA => Err(options_error(
            "FASTA output format is only applicable to magicblast",
        )),
        _ => {
            match crate::report::tabular::custom_delimiter_conflict(&choice.spec, &choice.delimiter)
            {
                Some(message) => Err(options_error(&message)),
                None => Ok(()),
            }
        }
    }
}

/// `formatting_handler_check` of a search that the program `engine` runs for the running
/// application `app`: NCBI's checks read the running application's flags (`eIsSAM` of `app`), and
/// the search is the strategy's (`engine`'s: tblastx running a blastn strategy, blastn running a
/// tblastx one). A format that `app`'s handler accepts and LOSAT's `engine` does not write is
/// LOSAT's refusal (`report_format`'s words): SAM of a translated search, except TBLASTX's, which
/// BLASTN's application runs from a search strategy (`algorithm::tblastx::sam`). NCBI's SAM
/// formatter converts the Std-seg alignments of that search into Dense-segs, which fails where the
/// HSPs of one alignment change a row's strand (one exception post for each such alignment, no
/// record for it); LOSAT writes the report as NCBI's formatter does.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2875-2878
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:750-753
pub fn formatting_handler_check_of_run(
    choice: &FormatChoice,
    app: Program,
    engine: Program,
) -> anyhow::Result<()> {
    formatting_handler_check(choice, app)?;
    if choice.number == SAM && !engine.is_sam() && engine != Program::Tblastx {
        anyhow::bail!(
            "output format {} is not supported by LOSAT's {}",
            choice.number,
            engine.name()
        );
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:225,1453-1460,1535-1553
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:494
// NCBI reference (598d8ae6): c++/src/app/blast/rpsblast_app.cpp:119
// NCBI reference (598d8ae6): c++/src/app/blast/rpstblastn_app.cpp:119
/// The `-html` links of a run (`report::html_ids::HtmlLinks`), `None` without `-html` or when
/// none of the run's formats `formats` links ids: the `./.ncbirc` of the prolog's references and
/// of each query's description table and alignments (`FormatterNcbirc::read`) and NCBI's
/// formatter registry (`InitConfig::read`:
/// `FMTCFG`, `NCBI` and the file), read once per run where each program checks
/// its formats (`formatting_handler_check`), so that LOSAT's refusal of the file comes before
/// the first byte; `database` is the `-db` value as NCBI keeps it (`database_name()`, `None` for
/// `-subject`). One function for every search program: `app` is the running application whose
/// name carries registry posts (`RequestKind::application`) and refusals in upper case, and
/// `engine` is the program that runs the search (which gives the subjects' molecule,
/// `RequestKind::subject_is_nucleotide`, differing from `app` when blastn, blastx or tblastx runs
/// another program's strategy). The links go where the option went (`PairwiseConfig::html`). NCBI
/// calls `InitConfig` only from the id links of the report of formats 0 to 4, which share the
/// description table and its id links (`PrintOneResultSet` writes the table of the pairwise report
/// and of the query-anchored ones alike): the organism report (outfmt 18) takes the option alone
/// (`CBlastFormat::m_IsHTML`), so a run of it reads no file.
pub(crate) fn html_links(
    html: bool,
    app: RequestKind,
    engine: RequestKind,
    database: Option<&[u8]>,
    formats: &[i32],
) -> anyhow::Result<Option<std::sync::Arc<crate::report::html_ids::HtmlLinks>>> {
    html_links_of(
        html,
        Some(app.application()),
        engine.subject_is_nucleotide(),
        database,
        formats,
    )
}

/// [`html_links`] of the application named `application` (in lower case: the prefix of its
/// registry posts and, in upper case, the name in its refusals; `None`: blast_formatter, which
/// sets no prefix of its posts) whose subjects are nucleotides where `nucleotide`
/// (`RequestKind::subject_is_nucleotide` of the engine; blast_formatter's of the archive's
/// program).
pub(crate) fn html_links_of(
    html: bool,
    application: Option<&str>,
    nucleotide: bool,
    database: Option<&[u8]>,
    formats: &[i32],
) -> anyhow::Result<Option<std::sync::Arc<crate::report::html_ids::HtmlLinks>>> {
    html_links_named_with(
        html,
        application,
        nucleotide,
        database,
        formats,
        crate::report::formatter_registry::FormatterNcbirc::read,
        crate::report::formatter_registry::InitConfig::read,
    )
}

/// [`html_links`] with the `./.ncbirc` and `InitConfig` readers supplied by the caller.
#[cfg(test)]
fn html_links_with(
    html: bool,
    app: RequestKind,
    engine: RequestKind,
    database: Option<&[u8]>,
    formats: &[i32],
    read_ncbirc: impl FnOnce(
        Option<&str>,
    ) -> Result<crate::report::formatter_registry::FormatterNcbirc, String>,
    read_registry: impl FnOnce(
        Option<&str>,
    ) -> Result<crate::report::formatter_registry::InitConfig, String>,
) -> anyhow::Result<Option<std::sync::Arc<crate::report::html_ids::HtmlLinks>>> {
    html_links_named_with(
        html,
        Some(app.application()),
        engine.subject_is_nucleotide(),
        database,
        formats,
        read_ncbirc,
        read_registry,
    )
}

/// [`html_links_of`] with the `./.ncbirc` and `InitConfig` readers supplied by the caller.
fn html_links_named_with(
    html: bool,
    lower: Option<&str>,
    nucleotide: bool,
    database: Option<&[u8]>,
    formats: &[i32],
    read_ncbirc: impl FnOnce(
        Option<&str>,
    ) -> Result<crate::report::formatter_registry::FormatterNcbirc, String>,
    read_registry: impl FnOnce(
        Option<&str>,
    ) -> Result<crate::report::formatter_registry::InitConfig, String>,
) -> anyhow::Result<Option<std::sync::Arc<crate::report::html_ids::HtmlLinks>>> {
    if !html || !formats_link_ids(formats) {
        return Ok(None);
    }
    let upper = lower.unwrap_or("blast_formatter").to_ascii_uppercase();
    // The prolog's references read `./.ncbirc` before the first id link reads InitConfig's file.
    let ncbirc = read_ncbirc(lower).map_err(|what| anyhow::anyhow!("{what}'s {upper}"))?;
    let registry = read_registry(lower).map_err(|what| anyhow::anyhow!("{what}'s {upper}"))?;
    Ok(Some(std::sync::Arc::new(
        crate::report::html_ids::HtmlLinks {
            registry,
            ncbirc,
            db_name: database.unwrap_or_default().to_vec(),
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:225
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_program.c:53-54
            // `m_IsDbNa` (whether the subject database is nucleotide, `Blast_SubjectIsNucleotide`).
            nucleotide,
        },
    )))
}

/// Whether one of the formats `formats` writes the description table with its `-html` id links
/// (`html_links`, `ReportFormat::writes_html_links`): the pairwise report (0) and the
/// query-anchored ones (1 to 4).
fn formats_link_ids(formats: &[i32]) -> bool {
    formats.iter().any(|&number| {
        ReportFormat::from_number(number).is_some_and(ReportFormat::writes_html_links)
    })
}

/// NCBI's error for the XInclude formats (13 and 14) written to standard output, after
/// `Query is Empty!`.
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:888-899
pub fn xinclude_check(choice: &FormatChoice) -> anyhow::Result<()> {
    xinclude_check_for(choice, None)
}

/// `xinclude_check` for a run with `-out` `out`: the XInclude formats written to a file are
/// not an error (`UseXInclude` returns true and the formatter takes the file name as the base of
/// its side files).
pub fn xinclude_check_for(choice: &FormatChoice, out: Option<&Path>) -> anyhow::Result<()> {
    if out.is_some_and(|path| path.as_os_str() != "-") {
        return Ok(());
    }
    match choice.number {
        JSON => Err(options_error("Please provide a file name for outfmt 13.")),
        XML2 => Err(options_error("Please provide a file name for outfmt 14.")),
        _ => Ok(()),
    }
}

/// Whether a run of the format choice `choice`, with an `-out` that names a file
/// (`out_names_a_file`) or the standard output (`-`, its default), ends at NCBI's XInclude error
/// ([`xinclude_check`]) before its report reads a subject (no NCBI counterpart: line WQA D35, WQA
/// DECISIONS 186 and 187, the files of `-logfile` that the run reads, `seqdb::DbUse`).
pub(crate) fn ends_at_xinclude(choice: &FormatChoice, out_names_a_file: bool) -> bool {
    !out_names_a_file && xinclude_check(choice).is_err()
}

/// Whether NCBI refuses the format choice `choice` of a `program` run with `-out` `out` itself,
/// later than its parse: SAM, AIRR and FASTA outside their programs and a custom delimiter that
/// the field list uses (`formatting_handler_check`), and an XInclude format (13, 14) without a
/// file name (`xinclude_check_for`). LOSAT's refusals of the formats that psiblast, rpsblast and
/// rpstblastn do not write yet, which come at the parse, leave these to NCBI's own error at its
/// place (line RG F/d36 probes rps.conf20, rps.o14, ps.o13, ps.o14).
pub fn ncbi_refuses_format(choice: &FormatChoice, program: Program, out: Option<&Path>) -> bool {
    formatting_handler_check(choice, program).is_err() || xinclude_check_for(choice, out).is_err()
}

/// The early reading of the `-outfmt` value `outfmt` that every program's `run` makes before its
/// option handlers (NCBI's `ArchiveFormatRequested`), with NCBI's errors: the choice, or
/// `EarlyFormat::Deferred` where the value does not parse and the run writes a search strategy
/// file or imports one (`strategy`). NCBI then reads no `-outfmt` before its option handlers: with
/// `-export_search_strategy` the strategy file is created first and the early read is skipped (the
/// `||` of that reference), and `-import_search_strategy` leaves `SetOptions`, which holds that
/// read, for `SetOptionsForSavedStrategy`. So the value's error comes from the formatting handler.
/// Without an import that is the last of the handlers, after the arguments' own errors in their
/// order (`-subject` opened and `-subject_loc` read, `-query` opened, `-out` created, `-query_loc`
/// read; line RG F/d36 review 2c B1), and the program's own formatting handler reads the value
/// again and raises it there. With an import it comes before the database arguments and `-subject`
/// (`report::archive::read::import::before_database`, which reads the value again). Nothing before
/// the handler can use a deferred choice (`EarlyFormat` has no number for it).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3624-3627
pub fn early_format_choice(
    outfmt: impl AsRef<[u8]>,
    strategy: bool,
) -> anyhow::Result<EarlyFormat> {
    match parse_formatting_string(outfmt) {
        Ok(choice) => Ok(EarlyFormat::Parsed(choice)),
        Err(_) if strategy => Ok(EarlyFormat::Deferred),
        Err(error) => Err(error),
    }
}

/// A `-seg` value as NCBI's filtering handler reads it, with NCBI's errors. Every locut and
/// hicut that `NStr::StringToDouble` reads is taken, an infinity or NaN too: the query filter
/// keeps the default for one that is not above 0 (NaN included, `SegSpec::params`), SEG
/// compares an infinite one as NCBI does (`+inf` masks every window), and the filter string of
/// the reports prints it as glibc does (`report::blast_xml::filter`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:396-406
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:375-384
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:423-428
pub fn parse_seg_option(value: impl AsRef<[u8]>) -> anyhow::Result<SegSpec> {
    read_seg_option(value).map_err(options_error)
}

/// `parse_seg_option` with NCBI's error as its message (a `CInputException`), for a program that
/// reports it with its other deferred errors (BLASTX: `algorithm::blastx::args`).
pub fn read_seg_option(value: impl AsRef<[u8]>) -> Result<SegSpec, &'static str> {
    let value = value.as_ref();
    match value {
        b"no" => return Ok(SegSpec::No),
        b"yes" => return Ok(SegSpec::Yes),
        _ => {}
    }
    let tokens: Vec<&[u8]> = value.split(|&b| b == b' ').collect();
    if tokens.len() != 3 {
        return Err("Invalid number of arguments to filtering option");
    }
    let invalid = || "Invalid input for filtering parameters";
    // `NStr::StringToInt` of the first token, flags 0.
    let window = crate::ncbi_str::string_to_int(tokens[0], 0).map_err(|_| invalid())?;
    // NCBI reads the values with `NStr::StringToDouble` of the token (default flags,
    // `ncbi_str::string_to_double`: glibc's `strtod`, decimal or hexadecimal, which must end at
    // the end of the token).
    let mut cuts = [0.0; 2];
    for (cut, token) in cuts.iter_mut().zip(&tokens[1..]) {
        *cut = crate::ncbi_str::string_to_double(token).map_err(|_| invalid())?;
    }
    Ok(SegSpec::WindowLocutHicut {
        window,
        locut: cuts[0],
        hicut: cuts[1],
    })
}

/// NCBI's composition-based statistics modes (`ECompoAdjustModes`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CompositionMode {
    NoCompositionBasedStats = 0,
    CompositionBasedStats = 1,
    CompositionMatrixAdjust = 2,
    CompoForceFullMatrixAdjust = 3,
}

/// A `-comp_based_stats` value as NCBI reads it for BLASTP or TBLASTN (not RPS-BLAST or
/// DELTA-BLAST): the first character chooses the mode, any other first character (or an
/// empty value, whose first character is the terminating NUL) is mode 0, and for BLASTP a
/// `u` or `U` second character asks for unified P-values with an adjusting mode.
/// Returns the mode and whether unified P-values are asked for.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:834-892
pub fn parse_comp_based_stats(
    value: impl AsRef<[u8]>,
    blastp: bool,
    ungapped: bool,
) -> anyhow::Result<(CompositionMode, bool)> {
    let bytes = value.as_ref();
    let mode = match bytes.first() {
        Some(b'1') => CompositionMode::CompositionBasedStats,
        Some(b'D' | b'd' | b'2' | b'T' | b't') => CompositionMode::CompositionMatrixAdjust,
        Some(b'3') => CompositionMode::CompoForceFullMatrixAdjust,
        _ => CompositionMode::NoCompositionBasedStats,
    };
    if ungapped && mode != CompositionMode::NoCompositionBasedStats {
        return Err(options_error(
            "Composition-adjusted searched are not supported with an ungapped search, please add -comp_based_stats F or do a gapped search",
        ));
    }
    let unified_p = blastp
        && mode != CompositionMode::NoCompositionBasedStats
        && bytes.get(1).is_some_and(|c| c.eq_ignore_ascii_case(&b'u'));
    Ok((mode, unified_p))
}

/// The error of the query splitter that NCBI sets up for every query batch (`CQuerySplitter`, made
/// with the setup data at the start of `BlastSetupPreliminarySearchEx`), which reads `CHUNK_SIZE`
/// and then (where it can split) `OVERLAP_CHUNK_SIZE` but does not split an ungapped search. The
/// first query batch meets it after the reading of its records (their reader errors and `Empty
/// CBlastQueryVector` come first) and before its setup (a query without letters comes after): a
/// value that `NStr::StringToInt` cannot convert is its `CStringException`
/// ([`environment_int`]), and a chunk size that is not divisible by 3 is NCBI's engine error. Each
/// program returns it through the error frame of its first batch, after the outfmt 0 prolog.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_cxx.cpp:55-61
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.hpp:104-106
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:98-103
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_aux_priv.cpp:78-111
/// `SplitQuery_CalculateNumChunks` reads the overlap (`getenv` of `OVERLAP_CHUNK_SIZE` in
/// `SplitQuery_GetOverlapChunkSize`) only after `SplitQuery_ShouldSplit` is true, and that is
/// false for RPS-BLAST (`Blast_SubjectIsPssm`, "do not split RPS-BLAST"), so `rpsblast` reads
/// `CHUNK_SIZE` (the constructor above) but never `OVERLAP_CHUNK_SIZE`: `reads_overlap` is false
/// for it and an overlap that is not an integer does not stop the run. It is true for blastp,
/// psiblast, tblastn and tblastx (`blastn/query_split.rs` `SplitSizes`; the `int` becomes a
/// 64-bit `size_t`). The chunk size must be divisible by 3 only for a translated query
/// (`translated_query`, tblastx). Whether a blastp or tblastn query batch is split is
/// `blastp/protein_query_split.rs`.
pub fn check_query_split_environment(
    translated_query: bool,
    reads_overlap: bool,
) -> anyhow::Result<()> {
    if let Some(chunk_size) = read_query_split_variable("CHUNK_SIZE")? {
        if translated_query && !(i64::from(chunk_size) as u64).is_multiple_of(3) {
            return Err(engine_error(
                "Split query chunk size must be divisible by 3",
            ));
        }
    }
    if reads_overlap {
        read_query_split_variable("OVERLAP_CHUNK_SIZE")?;
    }
    Ok(())
}

/// `CHUNK_SIZE` or `OVERLAP_CHUNK_SIZE` as NCBI reads it (`None` when unset or blank); `Err` is
/// the `CStringException` of a value that it cannot convert ([`environment_int`]).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:58-61
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_aux_priv.cpp:54-57
pub(crate) fn read_query_split_variable(variable: &str) -> anyhow::Result<Option<i32>> {
    match std::env::var_os(variable) {
        Some(value) if !crate::ncbi_str::is_blank(value.as_encoded_bytes()) => {
            environment_int(&value).map(Some)
        }
        _ => Ok(None),
    }
}

/// An environment variable's value as NCBI's search converts it, `NStr::StringToInt` with
/// flags 0 (`ncbi_str::string_to_int`: an optional sign and decimal digits within the range of an
/// `int`, no spaces). A value that it cannot convert (an empty one too) throws its
/// `CStringException`, which ends the program through `CATCH_ALL` (`NativeError::exception`: `Error:
/// ` and the exception's report, exit status 255). The bytes are those of the value as the
/// process got it.
///
/// NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp:635-643 (cited at
/// `ncbi_str::string_to_int`)
pub(crate) fn environment_int(value: &std::ffi::OsStr) -> anyhow::Result<i32> {
    crate::ncbi_str::string_to_int(value.as_encoded_bytes(), 0)
        .map_err(|e| NativeError::exception(&e).into())
}

/// The environment that changes NCBI's search or report in a way that LOSAT does not
/// reproduce: `BL2SEQ_LEGACY` in a search of `-subject` sequences (`fasta_subjects`; NCBI
/// searches each subject on its own and writes another report, a `-db` search ignores it).
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:206-210
/// `BL2SEQ_LEGACY` (any value, also an empty one) turns off the scan of the subjects as a
/// database: `CLocalBlast` then searches each subject on its own (local_blast.cpp:189,289)
/// and `CBlastFormat` writes the legacy bl2seq report (when `m_IsBl2Seq` is set and `m_IsDbScan` is not).
///
/// LOSAT refuses before the search, so the refusal is wider than NCBI's: a `-subject` search
/// with `BL2SEQ_LEGACY` whose report would not change (no hits, or one subject record in outfmt
/// 5, 6 or 10: NCBI 2.17.0 writes the same bytes as without the variable there) is refused too.
pub fn check_search_environment(program: &str, fasta_subjects: bool) -> anyhow::Result<()> {
    if fasta_subjects && std::env::var_os("BL2SEQ_LEGACY").is_some() {
        anyhow::bail!(
            "the environment variable BL2SEQ_LEGACY, which makes NCBI BLAST+ search each subject on its own and write its legacy bl2seq report, is not supported by LOSAT's {program}"
        );
    }
    Ok(())
}

/// The error of the prefetch of the report's sequences before the reports of a query batch
/// (`BlastFormatter_PreFetchSequenceData`): `PRE_FETCH_SEQS_LIMIT` (any set value, an empty one
/// too) is converted by `NStr::StringToInt`, and a value that it cannot convert stops NCBI with its
/// `CStringException` ([`environment_int`]). The first batch meets it after its search (whose
/// errors come first) and before anything of its report (the query warnings included); each
/// program returns it through the error frame of that batch, after the outfmt 0 prolog and the
/// reader's messages of the batch's records. An integer only decides whether the sequences are
/// fetched ahead (`common::database::prefetch_off`).
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:732-737
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:756-765
/// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:283-288
/// The archive (`archive`: every requested format is outfmt 11, `ReportOutputs::only_archive`) is
/// written without the prefetch, so NCBI never converts the value there; blastp, tblastn,
/// tblastx, rpsblast and blastn write it so too (blastp_app.cpp:280-285, tblastn_app.cpp:294-299
/// and 330-335, tblastx_app.cpp:197-202, rpsblast_app.cpp:217-222, blastn_app.cpp:304-309), and
/// so do the nodes of a search split by queries (blastp_node.cpp:178-182, blastx_node.cpp:182-186,
/// tblastn_node.cpp:206-210 and 243-247, blastn_node.cpp:204-208). psiblast's iterations fetch
/// ahead before they choose the archive, so PSIBLAST passes `archive` false.
///
/// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:262-266
/// When NCBI splits a `-db` search by queries (blastp, blastx, tblastn, blastn: `-mt_mode 1`, or
/// the automatic choice at `-num_threads` 2 or more for a query file over the program's size and a
/// database under its length, `s_GetMT1Cutoffs`), its nodes catch the exception: NCBI writes
/// nothing to standard output and exits 0; LOSAT gives NCBI's `-num_threads 1` output at any thread
/// count (env-parity DECISIONS 11).
pub fn check_prefetch_environment(archive: bool) -> anyhow::Result<()> {
    if archive {
        return Ok(());
    }
    prefetch_seqs_limit().map(drop)
}

/// `PRE_FETCH_SEQS_LIMIT` as NCBI's prefetch converts it (`s_PreFetchSeqs`, cited at
/// `check_prefetch_environment`): `None` when it is not set; `Err` is the `CStringException` of a
/// value that `NStr::StringToInt` cannot convert ([`environment_int`]). The one reader of the
/// variable: the check of the first batch's prefetch, and the limit that decides whether a batch's
/// prefetch is on (`common::database::prefetch_off`).
pub(crate) fn prefetch_seqs_limit() -> anyhow::Result<Option<i32>> {
    std::env::var_os("PRE_FETCH_SEQS_LIMIT")
        .map(|value| environment_int(&value))
        .transpose()
}

/// The query batch size of blastp, tblastn or tblastx (`GetQueryBatchSize`, with the
/// program's `default`: tblastx 10002 nucleotides, tblastn 20000 and blastp 10000
/// residues), as the `TSeqPos` that `CBlastInput` compares with.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:117-119
/// A value that `NStr::StringToInt` cannot convert (an empty one too) stops NCBI there, before the
/// formatter and anything else is written, with its `CStringException` (`NativeError::exception`,
/// exit status 255; with outfmt 11 NCBI's error archive follows).
pub fn query_batch_size(default: u32) -> anyhow::Result<u32> {
    let value = std::env::var_os("BATCH_SIZE");
    match crate::blastinput::query_batch::get_query_batch_size(value.as_deref()) {
        Ok(_) if value.is_none() => Ok(default),
        // `CBlastInput` stores the `int` as a `TSeqPos` (blast_input.hpp:313,364).
        Ok(size) => Ok(size as u32),
        Err(e) => Err(NativeError::exception(&e).into()),
    }
}

/// Whether the environment variable `OLD_FSC` is set (to any value, the empty one too), with
/// which NCBI's protein programs compute without the Gumbel block (finite-size correction).
/// NCBI sets it itself for `-searchsp` (c++/src/algo/blast/blastinput/blast_args.cpp:303-307), so BLASTP, PSIBLAST, RPSBLAST, BLASTX
/// and TBLASTN read it as they read `-searchsp`: their `old_fsc`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:922-923
pub fn old_fsc_environment() -> bool {
    std::env::var_os("OLD_FSC").is_some()
}

/// LOSAT's refusal of a window without a diagonal table (`check_diag_table_window`), a type of its
/// own so that BLASTX tells it from an error of NCBI's engine (`blastx::native::search_error_as_is`).
#[derive(Debug)]
pub(crate) struct DiagTableRefusal(String);

impl std::fmt::Display for DiagTableRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for DiagTableRefusal {}

/// The window of the two-hit word finder where NCBI's diagonal table never gets a length.
///
/// NCBI doubles the length of the table from 1 while it is less than the query length plus
/// the window, in `Int4`. When the sum is over 2^30 the length reaches 2^31, wraps to
/// `INT_MIN` and then 0, and the loop never ends; when the sum itself passes 2^31 − 1 it
/// wraps negative, the table gets one cell, and the later `Int4` offsets wrap (NCBI reports
/// no hits). Neither has a use, and LOSAT rejects both (decisions D8 and D11 of
/// docs/evidence/losat_web_e2e/AUTHORITY.md). `query_length` is the length of the
/// concatenated query of the batch (`BLAST_SequenceBlk->length`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:52-57
pub fn check_diag_table_window(
    query_length: i32,
    window: i32,
    program: &str,
) -> anyhow::Result<()> {
    if i64::from(query_length) + i64::from(window) > 1 << 30 {
        return Err(DiagTableRefusal(format!(
            "a -window_size of {window} with a query of {query_length} letters (their sum is over 2^30, where NCBI BLAST+ never ends or wraps a 32-bit integer) is not supported by LOSAT's {program}"
        ))
        .into());
    }
    Ok(())
}

/// The largest window with which every position of a subject fits NCBI's diagonal table.
///
/// The table keeps the end of the last hit on a diagonal as window plus position, in a signed
/// field of 31 bits. From a sum of 2^30 on it comes back negative, so the next word on the
/// diagonal counts as out of the window, and NCBI BLAST+ loses each hit that needs two words,
/// without a message (run with 2.17.0: `blastn`, `blastp` and `tblastn` find a hit at position P
/// while window + P is below 2^30 and lose it from there on). A subject is searched in pieces of
/// at most `MAX_DBSEQ_LEN` letters, whose positions start at 0.
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:57-60,62-71
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:246-257
const MAX_POSITION_WINDOW: i32 = (1 << 30) - 1 - crate::core::subject_split::MAX_DBSEQ_LEN as i32;

/// Refuses a window over `MAX_POSITION_WINDOW`, after `check_diag_table_window`, in the programs
/// whose table holds 32-bit positions (BLASTN, TBLASTN): they would lose other hits than NCBI
/// does, where twice the window plus the position passes 2^31 - 1. BLASTP, BLASTX and TBLASTX
/// keep NCBI's 31-bit field and give its output.
pub(crate) fn check_diag_table_positions(window: i32, program: &str) -> anyhow::Result<()> {
    if window > MAX_POSITION_WINDOW {
        return Err(DiagTableRefusal(format!(
            "a -window_size of {window} (over {MAX_POSITION_WINDOW}, where NCBI BLAST+ loses hits without a message) is not supported by LOSAT's {program}"
        ))
        .into());
    }
    Ok(())
}

#[cfg(test)]
#[path = "app_tests.rs"]
mod tests;
