//! The reader of rpsbproc's input: ASN.1 text `Blast4-archive` objects, one after another
//! from one stream (rpsblast `-outfmt 11` writes one per query batch), read one object at a time
//! as NCBI's rpsbproc reads them.
//!
//! NCBI reference (RpsbProc 0.5.1, 2025-05-13): RpsbProc/src/rpsbproc_main.cpp:780-792
//!
//! An object is read whole before rpsbproc uses it, and any failure of NCBI's typed reader (a
//! member or variant that the module does not have, a member out of order or twice, a missing
//! mandatory member, a `,` before `}`, a value of the wrong form, the end of the text inside the
//! object, anything after the last object that is not an object) ends the input: the objects
//! before it are processed and the run ends normally. The grammar below follows the ASN.1
//! modules for every type that it descends into (names, order, OPTIONAL and DEFAULT members,
//! CHOICE variants, ENUMERATED values); the values that rpsbproc does not use are read by the
//! typed reader of the type table (`ArchiveStream::typed_member`: the request bodies other than
//! `queue-search`, the `Seqdesc` variants other than `title` and `user`, `Bioseq-set.annot` and
//! `Bioseq.annot` when a `title` descriptor is set—otherwise `ArchiveStream::bioseq_annot` reads
//! `Bioseq.annot` through the same typed reader to take `GetDescrTitleFromBioseq`'s feature
//! title—, `Int-fuzz`,
//! the `Seq-loc` variants that the grammar does not read, the `Seq-align` members `bounds` and
//! `ext`, the segments other than `denseg`, `std` and `packed`, the large `Blast4-value`
//! variants, the `phi-alignments`, `pssm` and `simple-results` of the results, the `Seq-ext`
//! variants other than `delta` and the `loc` items of a `delta`, `Seq-hist` and `gap` data, a
//! `Bioseq-set` inside the queries' `Bioseq-set`, and the `object`, `fields` and `objects` of a
//! descriptor's `User-field`), over the same lexical reader.
//!
//! The types that hold values of their own type (a `Bioseq-set` through `seq-set`, a
//! `User-object` and a `User-field` through `object`, `fields` and `objects`) are read by the
//! grammar at their first level only, and below it by the typed reader, which keeps the values
//! it has open on the heap (`TypedReader::read_value`): so the grammar nests a bounded number of
//! levels, and an archive whose values nest to any depth is read with LOSAT's stack as it is, as
//! NCBI's reader reads it with a stack large enough (PD-LOSAT-NCBI-DEFECTS exception 15). NCBI's
//! reader recurses for each value, and with its default stack of 8 MiB rpsbproc 0.5.1 crashes
//! (SIGSEGV) on such a nest some thousands of levels deep.
//!
//! A byte outside 0x20..0x7E in a VisibleString is read as `#`, with NCBI's post of it
//! (`Bad char`, 803.7, the stack trace of the string), as NCBI's reader does by default
//! (`eFNP_ReplaceAndWarn` of the parameter `[SERIAL] WRONG_CHARS_READ`, a registry entry, which
//! the application start rejects in a file and in `NCBI_CONFIG__SERIAL__WRONG_CHARS_READ`); a
//! UTF8String keeps its bytes. The grammar passes the frames of NCBI's object stack down to the
//! reader of each value (`asn_text_reader::Frame`: the member, variant or element that holds it),
//! which give the trace of its strings and the frames below which the typed reader reads. Each
//! post is written when it is made (`ArchiveStream::posts`), as NCBI writes it, so the posts of
//! an object come before rpsbproc uses it and none of them is held.
// NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1855-1897
// NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:291-308

use std::io::Read;

use crate::report::serial::asn_input::{Input, Names, TextInput, R};
use crate::report::serial::asn_text_reader::{
    AsnTextError, AsnTextErrorKind, Frame, List, Members, Reader, Result, StreamSource,
};
use crate::report::serial::asn_types::read::{
    Built, Classes, ObjectStream, PostSink, ReadError, TypedReader,
};
use crate::report::serial::asn_types::table::{member, named};
use crate::report::serial::asn_types::{self, Value};
use crate::report::serial::pssm::{SEQ_INST_MOL, SEQ_INST_REPR};
use crate::seqid::model::{ObjectId, ParsedSeqId};

/// One `Blast4-archive`, with what rpsbproc takes from it.
// NCBI reference (598d8ae6): c++/src/objects/blast/blast.asn:67-74
#[derive(Debug)]
pub(crate) struct Archive {
    /// `request.ident`.
    pub(crate) ident: Option<Vec<u8>>,
    /// `request.body`.
    pub(crate) body: RequestBody,
    pub(crate) results: Results,
}

/// `Blast4-request-body`: `queue-search`, or another variant.
#[derive(Debug)]
pub(crate) enum RequestBody {
    QueueSearch(QueueSearch),
    Other,
}

/// `Blast4-queue-search-request`.
#[derive(Debug)]
pub(crate) struct QueueSearch {
    pub(crate) program: Vec<u8>,
    pub(crate) queries: Queries,
    pub(crate) subject: Subject,
    /// Whether `algorithm-options` is set.
    pub(crate) has_algorithm_options: bool,
    /// The value of the first `algorithm-options` parameter named `MatrixName`
    /// (`CBlast4_parameters::GetParamByName`).
    pub(crate) matrix_name: Option<ParamValue>,
    /// The value of the first parameter named `EvalueThreshold`.
    pub(crate) evalue_threshold: Option<ParamValue>,
}

/// `Blast4-queries`: the query Bioseqs of a `bioseq-set`, or another variant.
#[derive(Debug)]
pub(crate) enum Queries {
    BioseqSet(Vec<SeqEntry>),
    Other,
}

/// `Blast4-subject`: a database name, or the name of another variant.
#[derive(Debug)]
pub(crate) enum Subject {
    Database(Vec<u8>),
    Other(&'static str),
}

/// The value of a `Blast4-parameter` as far as rpsbproc reads it.
#[derive(Debug)]
pub(crate) enum ParamValue {
    String(Vec<u8>),
    Cutoff(Cutoff),
    /// Another `Blast4-value` variant, by name.
    Other(&'static str),
    /// A `NULL` `Blast4-parameter` element reached in `algorithm-options` before this parameter
    /// was found (NCBI's `CBlast4_parameters::GetParamByName` dereferences it with a stack trace).
    NullElement,
}

/// `Blast4-cutoff`.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Cutoff {
    EValue(f64),
    RawScore,
}

/// A `Seq-entry` of the query set: a Bioseq, a nested `set`, or a `NULL` pointer element.
#[derive(Debug)]
pub(crate) enum SeqEntry {
    Seq(Query),
    Set,
    Null,
}

/// What `GetDescrTitleFromBioseq` finds in a title-less query Bioseq's `annot`.
#[derive(Debug, Default, PartialEq, Eq)]
pub(crate) enum AnnotTitle {
    /// No `annot`, a `title` descriptor was already seen, or no matching feature had a title.
    #[default]
    None,
    /// The first matching feature's title (`Gene-ref.desc` when `CBioseq::IsNa`, else the first
    /// `Prot-ref.name`).
    Title(Vec<u8>),
    /// A `NULL` `Seq-annot` or `Seq-feat` reached before any matching feature (NCBI's
    /// `CRef::operator->` throws `CCoreException::eNullPtr` with a stack trace of memory
    /// addresses).
    NullElement(&'static str),
}

/// The first failure that `ObtainUserDeflineFromBioseq` meets as it walks a query's descriptors
/// in order, and the `User-field`s of each `CFastaReader` `User-object` among them.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum DeflineError {
    /// A `DefLine` field whose `User-field.data` holds a non-string variant, by ASN.1 variant
    /// name (NCBI's `CUser_field::C_Data::GetStr()` throws `CInvalidChoiceSelection::eFail`).
    NonString(&'static str),
    /// A `NULL` `User-field` element (NCBI dereferences it with a stack trace).
    NullField,
    /// A `NULL` `Seqdesc` element of `Bioseq.descr` (NCBI dereferences it with a stack trace).
    NullSeqdesc,
}

/// A query `Bioseq`, with what `FillSequenceFromBioseq` takes from it.
#[derive(Debug, Default)]
pub(crate) struct Query {
    pub(crate) ids: Vec<ParsedSeqId>,
    /// The first `title` descriptor.
    pub(crate) title: Option<Vec<u8>>,
    /// The first failure, in document order, that `ObtainUserDeflineFromBioseq` meets when the
    /// query has a local id: a `NULL` `Seqdesc` in `Bioseq.descr`, or a `NULL` `User-field`
    /// element or a non-string `DefLine` field of a `CFastaReader` `User-object`.
    pub(crate) defline_error: Option<DeflineError>,
    /// What `GetDescrTitleFromBioseq` takes from `annot` when `title` is `None`.
    pub(crate) annot_title: AnnotTitle,
    /// `inst.mol`.
    pub(crate) mol: i32,
    /// `inst.length`.
    pub(crate) length: Option<u32>,
    /// `inst.seq-data`: its variant and its letters (or bytes).
    pub(crate) seq_data: Option<(&'static str, Vec<u8>)>,
    /// The `seq-data` of the literals of `inst.ext delta` before any `NULL` `Delta-seq`
    /// (`delta_null`), in order, `gap` data too (which `query::one_letter_residues` skips, as
    /// `Get1LetterSeqData` does); literals without data and `loc` items give no residues and are
    /// left out.
    pub(crate) delta_literals: Vec<(&'static str, Vec<u8>)>,
    /// A `NULL` `Seq-id` element in `Bioseq.id` (NCBI dereferences every one with a stack trace).
    pub(crate) null_element: Option<&'static str>,
    /// Whether `Bioseq.descr` holds a `NULL` `Seqdesc` (`Some`), and whether the first one comes
    /// before the first `title` or before the first `source` whose `org` gives a non-zero taxid
    /// (`true`): NCBI dereferences each descriptor up to the first title
    /// (`GetDescrTitleFromBioseq`) and up to that source (`CBioseq::GetTaxId`), so such a `NULL`
    /// is reached for any query. A `NULL` after both is reached only by
    /// `ObtainUserDeflineFromBioseq`, for a query with a local id, and only when no failure comes
    /// before it in document order (`defline_error`).
    pub(crate) descr_null: Option<bool>,
    /// A `NULL` `Delta-seq` element inside `inst.ext delta` (NCBI dereferences it in
    /// `Get1LetterSeqData` when `inst.seq-data` is absent).
    pub(crate) delta_null: bool,
}

/// `Blast4-get-search-results-reply`, with what rpsbproc reads.
#[derive(Debug, Default)]
pub(crate) struct Results {
    pub(crate) alignments: Option<Vec<Align>>,
    pub(crate) masks: Option<Vec<Mask>>,
}

/// A `Seq-align` of the results.
#[derive(Debug)]
pub(crate) struct Align {
    pub(crate) segs: Segs,
    /// `ParseAlignScores`: the values of the scores named `score`, `e_value`, `bit_score` and
    /// `num_ident` (the last one of each name).
    pub(crate) score: Option<i32>,
    pub(crate) e_value: Option<f64>,
    pub(crate) bit_score: Option<f64>,
    pub(crate) num_ident: Option<i32>,
    /// The first element of `Seq-align.score`, in list order, at which `ParseAlignScores` stops:
    /// a `NULL` `Score` or one of those scores whose value is not of the type rpsbproc asks for.
    pub(crate) score_problem: Option<ScoreProblem>,
}

/// Where `ParseAlignScores` stops in a score list.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ScoreProblem {
    /// A `NULL` `Score` element (NCBI dereferences it with a stack trace).
    Null,
    /// A `score`, `num_ident`, `e_value` or `bit_score`, by name, whose value is of the other
    /// variant (`CScore::C_Value::GetInt` or `GetReal` throws).
    OtherType(&'static str),
}

impl Align {
    fn scratch() -> Self {
        Align {
            segs: Segs::Other("dendiag"),
            score: None,
            e_value: None,
            bit_score: None,
            num_ident: None,
            score_problem: None,
        }
    }
}

/// `Seq-align.segs`: a `Dense-seg`, the `Std-seg`s of a translated search (rpstblastn), the name
/// of another variant, or a `NULL` `Seq-align` element in `results.alignments`.
#[derive(Debug)]
pub(crate) enum Segs {
    Denseg(DenseSeg),
    /// (Boxed: its two Seq-ids would make every `Segs` four times as large.)
    Std(Box<StdAlign>),
    Other(&'static str),
    NullElement(&'static str),
}

/// The `Std-seg`s of a Seq-align as far as rpsbproc reads them: the query row's id that
/// `CSeq_align::GetSeq_id` finds for index 0, the second id of the first segment
/// (`ParseAlignSegs`'s hit id) and the first two locations of each segment. The ids of the other
/// places are read and left (an archive of a genome holds hundreds of thousands of segments).
// NCBI reference (598d8ae6): c++/src/objects/seqalign/seqalign.asn:94-98
#[derive(Debug)]
pub(crate) struct StdAlign {
    pub(crate) query_id: QueryRowId,
    /// `ids[1]` of the first segment; `None` when it has fewer than 2 ids.
    pub(crate) hit_id: Option<ParsedSeqId>,
    /// Whether `ids[1]` of the first segment was `NULL` (NCBI dereferences it with a stack trace).
    pub(crate) null_hit_id: bool,
    pub(crate) segs: Vec<StdPair>,
}

/// What `CSeq_align::GetSeq_id` finds for index 0 in the segments, in order: the first id of the first
/// segment with ids, else the id of a first location of a single id (`null` has none and goes
/// on to the next segment).
#[derive(Debug)]
pub(crate) enum QueryRowId {
    Id(ParsedSeqId),
    /// A first location of another variant (`packed-int`, `mix`, ...), by name, whose id LOSAT
    /// does not look up.
    Location(&'static str),
    /// A `NULL` `Std-seg`, `Seq-id`, or `Seq-loc` reached while looking up row 0's id.
    NullElement(&'static str),
    /// No segment gives an id.
    Missing,
}

/// The first two locations of a `Std-seg` (the query's, the subject's).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct StdPair {
    pub(crate) query: StdLoc,
    pub(crate) hit: StdLoc,
}

/// A `Seq-loc` of a `Std-seg`, as far as `ParseAlignSegs` reads it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum StdLoc {
    /// The segment has no location at this place (fewer than 2).
    Missing,
    Null,
    Empty,
    Whole,
    /// A `Seq-interval`; `from` and `to` are `TSeqPos` (unsigned), `strand` the value of its
    /// `Na-strand` when it is set.
    Int {
        from: u32,
        to: u32,
        strand: Option<i32>,
    },
    /// A `Seq-point`.
    Pnt {
        point: u32,
        strand: Option<i32>,
    },
    /// Another variant (`packed-int`, `packed-pnt`, `mix`, `equiv`, `bond`, `feat`).
    Other,
    /// A `NULL` `Std-seg` or `Seq-loc` element (NCBI dereferences it with a stack trace).
    NullElement,
}

/// A `Seq-interval` as read.
struct Interval {
    from: u32,
    to: u32,
    strand: Option<i32>,
    id: ParsedSeqId,
}

/// `Dense-seg`.
#[derive(Debug)]
pub(crate) struct DenseSeg {
    pub(crate) ids: Vec<ParsedSeqId>,
    /// Index of the first `NULL` `Seq-id` in `ids` among indices 0 or 1 (NCBI dereferences it
    /// with a stack trace; `NULL` at index 2+ is never read).
    pub(crate) null_id: Option<usize>,
    pub(crate) starts: Vec<i32>,
    pub(crate) lens: Vec<u32>,
}

/// The first location of a `Blast4-mask` (the one `ConvertBlastMaskListToSeqLocInfoVector`
/// reads).
#[derive(Debug)]
pub(crate) enum MaskLocation {
    /// A `packed-int`: the ids of its intervals.
    PackedInt(Vec<ParsedSeqId>),
    /// Another `Seq-loc` variant, by name.
    Other(&'static str),
    /// A `NULL` `Blast4-mask`, `Seq-loc`, or `Seq-interval` element reached by `check_masks`.
    NullElement(&'static str),
}

/// A `Blast4-mask` with locations (a mask without any is not used).
#[derive(Debug)]
pub(crate) struct Mask {
    pub(crate) first: Option<MaskLocation>,
}

/// The objects of one input stream: the hand grammar below over the lexical reader of the typed
/// reader's input (`ObjectStream::input_mut`), which reads the values that the grammar does not
/// take (`typed_member`). What NCBI's reader posts while it reads an object goes to the typed
/// reader's posts (`P`, rpsbproc's report, which writes each) when it is posted: the hand
/// grammar's posts (`Reader::string`) and the typed reader's.
pub(crate) struct ArchiveStream<R: Read, P: PostSink> {
    objects: ObjectStream<TextInput<StreamSource<R>>, P, Built>,
    done: bool,
}

/// What reading one object gives (`ArchiveStream::next_archive`): the object, the end of the input
/// (`Ok(None)`) or LOSAT's refusal. The messages that NCBI's reader posts while it reads the
/// object went to the stream's posts (`ArchiveStream::posts`) as they were posted, before
/// rpsbproc uses it (also when the object then fails to read).
pub(crate) type ArchiveRead = std::result::Result<Option<Archive>, AsnTextError>;

/// The name of the root type (`SkipFileHeader`'s check, the first name of the stack traces).
fn blast4_archive() -> &'static str {
    asn_types::type_info(named::BLAST4_ARCHIVE).name()
}

/// The `Blast4-request-body` variants.
// NCBI reference (598d8ae6): c++/src/objects/blast/blast.asn:76-98
const REQUEST_BODY: [&str; 15] = [
    "finish-params",
    "get-databases",
    "get-matrices",
    "get-parameters",
    "get-paramsets",
    "get-programs",
    "get-search-results",
    "get-sequences",
    "queue-search",
    "get-request-info",
    "get-sequence-parts",
    "get-windowmasked-taxids",
    "get-protocol-info",
    "get-search-info",
    "get-databases-ex",
];

/// The `Blast4-value` variants.
// NCBI reference (598d8ae6): c++/src/objects/blast/blast.asn:512-551
const BLAST4_VALUE: [&str; 27] = [
    "big-integer",
    "bioseq",
    "boolean",
    "cutoff",
    "integer",
    "matrix",
    "real",
    "seq-align",
    "seq-id",
    "seq-loc",
    "strand-type",
    "string",
    "big-integer-list",
    "bioseq-list",
    "boolean-list",
    "cutoff-list",
    "integer-list",
    "matrix-list",
    "real-list",
    "seq-align-list",
    "seq-id-list",
    "seq-loc-list",
    "strand-type-list",
    "string-list",
    "bioseq-set",
    "seq-align-set",
    "query-mask",
];

// NCBI reference (598d8ae6): c++/src/objects/blast/blast.asn:493-497
const BLAST4_STRAND_TYPE: [(&str, i32); 3] = [
    ("forward-strand", 1),
    ("reverse-strand", 2),
    ("both-strands", 3),
];

// NCBI reference (598d8ae6): c++/src/objects/blast/blast.asn:423-431
const BLAST4_FRAME_TYPE: [(&str, i32); 7] = [
    ("notset", 0),
    ("plus1", 1),
    ("plus2", 2),
    ("plus3", 3),
    ("minus1", 4),
    ("minus2", 5),
    ("minus3", 6),
];

// NCBI reference (598d8ae6): c++/src/objects/seqloc/seqloc.asn:115-121
const NA_STRAND: [(&str, i32); 6] = [
    ("unknown", 0),
    ("plus", 1),
    ("minus", 2),
    ("both", 3),
    ("both-rev", 4),
    ("other", 255),
];

// NCBI reference (598d8ae6): c++/src/objects/seqset/seqset.asn:26-51
const BIOSEQ_SET_CLASS: [(&str, i32); 25] = [
    ("not-set", 0),
    ("nuc-prot", 1),
    ("segset", 2),
    ("conset", 3),
    ("parts", 4),
    ("gibb", 5),
    ("gi", 6),
    ("genbank", 7),
    ("pir", 8),
    ("pub-set", 9),
    ("equiv", 10),
    ("swissprot", 11),
    ("pdb-entry", 12),
    ("mut-set", 13),
    ("pop-set", 14),
    ("phy-set", 15),
    ("eco-set", 16),
    ("gen-prod-set", 17),
    ("wgs-set", 18),
    ("named-annot", 19),
    ("named-annot-prod", 20),
    ("read-set", 21),
    ("paired-end-reads", 22),
    ("small-genome-set", 23),
    ("other", 255),
];

// NCBI reference (598d8ae6): c++/src/objects/seq/seq.asn:283-294 (Seq-inst topology, strand)
const SEQ_INST_TOPOLOGY: [(&str, i32); 5] = [
    ("not-set", 0),
    ("linear", 1),
    ("circular", 2),
    ("tandem", 3),
    ("other", 255),
];
const SEQ_INST_STRAND: [(&str, i32); 5] = [
    ("not-set", 0),
    ("ss", 1),
    ("ds", 2),
    ("mixed", 3),
    ("other", 255),
];

// NCBI reference (598d8ae6): c++/src/objects/seq/seq.asn:47-73
const SEQDESC: [&str; 25] = [
    "mol-type",
    "modif",
    "method",
    "name",
    "title",
    "org",
    "comment",
    "num",
    "maploc",
    "pir",
    "genbank",
    "pub",
    "region",
    "user",
    "sp",
    "dbxref",
    "embl",
    "create-date",
    "update-date",
    "prf",
    "pdb",
    "het",
    "source",
    "molinfo",
    "modelev",
];

// NCBI reference (598d8ae6): c++/src/objects/seq/seq.asn:346-358
// The letter codes (`IUPACna`, `IUPACaa`, `NCBIeaa`) are `StringStore` and the others
// `OCTET STRING` (seq.asn:400-461).
const SEQ_DATA: [&str; 11] = [
    "iupacna",
    "iupacaa",
    "ncbi2na",
    "ncbi4na",
    "ncbi8na",
    "ncbipna",
    "ncbi8aa",
    "ncbieaa",
    "ncbipaa",
    "ncbistdaa",
    "gap",
];

// NCBI reference (598d8ae6): c++/src/objects/seqloc/seqloc.asn:79-90
const SEQ_LOC: [&str; 11] = [
    "null",
    "empty",
    "whole",
    "int",
    "packed-int",
    "pnt",
    "packed-pnt",
    "mix",
    "equiv",
    "bond",
    "feat",
];

// NCBI reference (598d8ae6): c++/src/objects/seqalign/seqalign.asn:32-40
const SEQ_ALIGN_SEGS: [&str; 7] = [
    "dendiag", "denseg", "std", "packed", "disc", "spliced", "sparse",
];

// NCBI reference (598d8ae6): c++/src/objects/blast/blast.asn:138-142,499-503
const BLAST4_QUERIES: [&str; 3] = ["pssm", "seq-loc-list", "bioseq-set"];
const BLAST4_SUBJECT: [&str; 3] = ["database", "sequences", "seq-loc-list"];

// NCBI reference (598d8ae6): c++/src/objects/blast/blast.asn:287-299
const BLAST4_GET_SEARCH_RESULTS_REPLY: [&str; 7] = [
    "alignments",
    "phi-alignments",
    "masks",
    "ka-blocks",
    "search-stats",
    "pssm",
    "simple-results",
];

// NCBI reference (598d8ae6): c++/src/objects/seqloc/seqloc.asn:93-107
const SEQ_INTERVAL: [&str; 6] = ["from", "to", "strand", "id", "fuzz-from", "fuzz-to"];
const SEQ_POINT: [&str; 4] = ["point", "strand", "id", "fuzz"];

// NCBI reference (598d8ae6): c++/src/objects/seqset/seqset.asn:22-60
const BIOSEQ_SET: [&str; 9] = [
    "id", "coll", "level", "class", "release", "date", "descr", "seq-set", "annot",
];

// NCBI reference (598d8ae6): c++/src/objects/seq/seq.asn:36-40,262-324
const BIOSEQ: [&str; 4] = ["id", "descr", "inst", "annot"];
const SEQ_INST: [&str; 9] = [
    "repr", "mol", "length", "fuzz", "topology", "strand", "seq-data", "ext", "hist",
];
const SEQ_EXT: [&str; 4] = ["seg", "ref", "map", "delta"];
const DELTA_SEQ: [&str; 2] = ["loc", "literal"];
const SEQ_LITERAL: [&str; 3] = ["length", "fuzz", "seq-data"];

// NCBI reference (598d8ae6): c++/src/objects/seqalign/seqalign.asn:22-51
const SEQ_ALIGN: [&str; 7] = ["type", "dim", "score", "segs", "bounds", "id", "ext"];

/// The type of `Seq-align.segs` (a CHOICE without a name of its own) in the type table.
fn seq_align_segs() -> u16 {
    member::seq_align::SEGS.ty
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/seqalign.asn:22-29
const SEQ_ALIGN_TYPE: [(&str, i32); 6] = [
    ("not-set", 0),
    ("global", 1),
    ("diags", 2),
    ("partial", 3),
    ("disc", 4),
    ("other", 255),
];

impl<R: Read, P: PostSink> ArchiveStream<R, P> {
    /// The objects of `input`, whose first bytes `first` were already taken from it (the bytes
    /// after the white space that rpsbproc skips to tell ASN.1 from XML), their posts given to
    /// `posts` as they are posted.
    pub(crate) fn new(input: R, first: &[u8], posts: P) -> Self {
        let mut objects = ObjectStream::text_posting(
            StreamSource::new(input, first),
            Names::ARCHIVE,
            posts,
            Built::starting(Names::ARCHIVE.start),
        );
        objects.input_mut().r.root = blast4_archive();
        ArchiveStream {
            objects,
            done: false,
        }
    }

    /// Where the posts go (rpsbproc's report, between the objects).
    pub(crate) fn posts(&mut self) -> &mut P {
        self.objects.posts()
    }

    /// The lexical reader.
    #[inline]
    fn r(&mut self) -> &mut Reader<StreamSource<R>> {
        &mut self.objects.input_mut().r
    }

    /// The bytes the stream keeps.
    #[cfg(test)]
    pub(crate) fn buffered(&self) -> usize {
        self.objects.input().r.src.buffered()
    }

    /// Reads one byte per fill from now on (`StreamSource::fill_one_byte_at_a_time`).
    #[cfg(test)]
    pub(crate) fn fill_one_byte_at_a_time(&mut self) {
        self.r().src.fill_one_byte_at_a_time();
    }

    /// The next object, its messages given to the posts as they were posted: `Ok(None)` when
    /// NCBI's reader fails at it (the end of the input), the object when it reads, or the refusal
    /// of what LOSAT does not read in it.
    pub(crate) fn next_archive(&mut self) -> ArchiveRead {
        if self.done {
            return Ok(None);
        }
        match self.archive_object() {
            Ok(archive) => Ok(Some(archive)),
            Err(error) => {
                self.done = true;
                match error.kind {
                    AsnTextErrorKind::Format | AsnTextErrorKind::Eof => Ok(None),
                    AsnTextErrorKind::Unsupported => Err(error),
                }
            }
        }
    }

    /// The value of the member or variant of the frame `at`, of the SEQUENCE or CHOICE `parent` of
    /// the type table, read by the typed reader below the frames of `at` as NCBI's reader reads
    /// it: rpsbproc does not use it, and NCBI's reader fails, posts and reads on in it as in any
    /// value of its object. Its failure ends the input (NCBI's rpsbproc stops at any exception of
    /// its reader), except LOSAT's refusal.
    // NCBI reference (RpsbProc 0.5.1, 2025-05-13): RpsbProc/src/rpsbproc_main.cpp:780-792
    #[cold]
    #[inline(never)]
    fn typed_member(&mut self, parent: u16, at: &Frame<'_>) -> Result<()> {
        let ty = Self::member_type(parent, at);
        self.hand_parts().2.ahead(ty);
        match self
            .objects
            .read_value(ty, named::BLAST4_ARCHIVE, at.steps())
        {
            Ok(()) => Ok(()),
            Err(error) => Err(self.typed_failure(error)),
        }
    }

    /// [`typed_member`](Self::typed_member) of a value that rpsbproc uses: kept and returned
    /// (`ObjectStream::read_kept_value`).
    #[cold]
    #[inline(never)]
    fn typed_kept_member(&mut self, parent: u16, at: &Frame<'_>) -> Result<Value> {
        let ty = Self::member_type(parent, at);
        self.hand_parts().2.ahead(ty);
        match self
            .objects
            .read_kept_value(ty, named::BLAST4_ARCHIVE, at.steps())
        {
            Ok(value) => Ok(value),
            Err(error) => Err(self.typed_failure(error)),
        }
    }

    /// The type of the member or variant of the frame `at` of the SEQUENCE or CHOICE `parent`.
    fn member_type(parent: u16, at: &Frame<'_>) -> u16 {
        let name = at.name().expect("a member or variant is being read");
        asn_types::members(parent)[asn_types::member_index(parent, name)].ty
    }

    /// The archive's error for a failure of the typed reader: LOSAT's refusal, or the end of the
    /// input for any other (`next_archive` ends it at a format error without a message, as
    /// NCBI's rpsbproc ends it at any exception of its reader, which it catches whatever its
    /// class, so this text is never shown).
    // NCBI reference (RpsbProc 0.5.1, 2025-05-13): RpsbProc/src/rpsbproc_main.cpp:780-792
    #[cold]
    #[inline(never)]
    fn typed_failure(&mut self, error: ReadError) -> AsnTextError {
        match error {
            ReadError::Unsupported(what) => self.r().not_supported(&format!(
                "an archive value that LOSAT's reader does not read ({what})"
            )),
            _ => self.r().error("the typed reader failed"),
        }
    }

    /// `ReadPointer` of the `CRef<>` to a value of the type `declared` (the table's index) that
    /// the member or element of the frame `at` holds, whose value `read` reads (given the stream):
    /// `None` for `NULL`, the value else. The value's reader notes its type first, as the pointer
    /// does (`Built::begin`), which NCBI's reader asks for where the member or element that holds
    /// it is read; its first byte tells the value itself from the pointer's other forms
    /// (`pointer_form`), so that a pointer costs its value nothing.
    #[inline(always)]
    fn pointer<T>(
        &mut self,
        declared: u16,
        at: &Frame<'_>,
        mut read: impl FnMut(&mut Self) -> Result<T>,
    ) -> Result<Option<T>> {
        match read(self) {
            Ok(value) => Ok(Some(value)),
            Err(error) => self.pointer_form(error, declared, at, read),
        }
    }

    /// [`pointer`](Self::pointer) whose value failed with `error`: where it failed at its first
    /// byte, `N`, `@` or `:` (`Reader::at_pointer_form`), the pointer is read there
    /// (`pointer_of`): `NULL`, or the value of `declared` as it is or after `:` and its name,
    /// which `read` reads again; `@n` and a value of another type are the typed reader's. The
    /// class of `declared` is noted already: `read` begins its value (`begin` of `declared`)
    /// before it reads the first byte.
    #[cold]
    #[inline(never)]
    fn pointer_form<T>(
        &mut self,
        error: AsnTextError,
        declared: u16,
        at: &Frame<'_>,
        mut read: impl FnMut(&mut Self) -> Result<T>,
    ) -> Result<Option<T>> {
        if !self.r().at_pointer_form(at) {
            return Err(error);
        }
        if self.pointer_of(declared, at)? {
            read(self).map(Some)
        } else {
            Ok(None)
        }
    }

    /// `ReadPointer` of the `CRef<>` to a value of the type `declared` that the member or element
    /// of the frame `at` holds, once noted: false for `NULL`, true for its value, which the caller
    /// reads. `@n` and a value of another type are the typed reader's (`ObjectStream::pointer`):
    /// the end of the input after what NCBI posts there, or LOSAT's refusal.
    #[inline]
    fn pointer_of(&mut self, declared: u16, at: &Frame<'_>) -> Result<bool> {
        match self
            .objects
            .pointer(declared, named::BLAST4_ARCHIVE, || at.steps())
        {
            Ok(value) => Ok(value),
            Err(error) => Err(self.typed_failure(error)),
        }
    }

    /// An OPTIONAL `CRef<>` member delegated to `typed_member`: its pointer first (`NULL` leaves
    /// the member unset).
    fn typed_optional_ref(&mut self, parent: u16, at: &Frame<'_>) -> Result<()> {
        let declared = Self::member_type(parent, at);
        self.hand_parts().2.ahead(declared);
        if self.pointer_of(declared, at)? {
            self.typed_member(parent, at)?;
        }
        Ok(())
    }

    fn real(&mut self) -> Result<f64> {
        self.r().real()
    }

    /// The reader, where its posts go and NCBI's registry of classes that the typed reader keeps
    /// (`Built`), for a value whose strings post as they are read or whose types NCBI's reader
    /// asks for.
    #[inline]
    fn hand_parts(&mut self) -> (&mut Reader<StreamSource<R>>, &mut P, &mut Built) {
        let (input, posts, built) = self.objects.hand_parts();
        (&mut input.r, posts, built)
    }

    /// The next member of `members` (`Reader::next_member`).
    #[inline]
    fn next_member(&mut self, members: &mut Members<'_>) -> Result<Option<usize>> {
        let (r, _, built) = self.hand_parts();
        r.next_member(members, built)
    }

    /// The start of the SEQUENCE `TY` of the members `names` held by `at`
    /// (`Reader::begin_members`).
    #[inline]
    fn begin_members<'a, const TY: u16>(
        &mut self,
        at: &'a Frame<'a>,
        names: &'static [&'static str],
    ) -> Result<Members<'a>> {
        let (r, _, built) = self.hand_parts();
        r.begin_members::<TY>(at, names, built)
    }

    /// The variant of the CHOICE `TY` of the variants `names` held by `at` (`Reader::choice`).
    #[inline]
    fn choice<'a, const TY: u16>(
        &mut self,
        at: &'a Frame<'a>,
        names: &'static [&'static str],
    ) -> Result<Frame<'a>> {
        let (r, _, built) = self.hand_parts();
        r.choice::<TY>(at, names, built)
    }

    /// The start of the list `TY` held by `at` (`Reader::begin_list`).
    #[inline]
    fn begin_list<'a, const TY: u16>(&mut self, at: &'a Frame<'a>) -> Result<List<'a>> {
        let (r, _, built) = self.hand_parts();
        r.begin_list::<TY>(at, built)
    }

    /// The elements of the list `TY` held by `at`, each read by `element` (`Reader::each`).
    fn each<const TY: u16>(
        &mut self,
        at: &Frame<'_>,
        element: impl FnMut(&mut Reader<StreamSource<R>>, &Frame<'_>) -> Result<()>,
    ) -> Result<()> {
        let (r, _, built) = self.hand_parts();
        r.each::<TY>(at, built, element)
    }

    fn string(&mut self, at: &Frame<'_>) -> Result<Vec<u8>> {
        let (r, posts, _) = self.hand_parts();
        r.string(at, posts)
    }

    fn seq_id(&mut self, at: &Frame<'_>) -> Result<ParsedSeqId> {
        let (r, posts, built) = self.hand_parts();
        let mut other = None;
        let id = r.seq_id(at, posts, built, &mut other);
        match other {
            None => id,
            Some(other) => {
                let error = self.objects.other_type(named::BLAST4_ARCHIVE, other);
                Err(self.typed_failure(error))
            }
        }
    }

    fn object_id(&mut self, at: &Frame<'_>) -> Result<ObjectId> {
        let (r, posts, built) = self.hand_parts();
        r.object_id(at, posts, built)
    }

    /// `ReadFileHeader` and the type check of the root reader, then the object. Each object is
    /// read by a new object stream of NCBI's (`ObjStreamIn`), whose line count starts again at the
    /// byte after the last one the object before it took (`ObjectStream`, `Input::new_object`).
    // NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:892-898
    // NCBI reference (RpsbProc 0.5.1, 2025-05-13): RpsbProc/src/common/objutils.hpp:75-83
    fn archive_object(&mut self) -> Result<Archive> {
        self.objects.input_mut().new_object();
        let root = Frame::root(named::BLAST4_ARCHIVE);
        let (r, _, built) = self.hand_parts();
        built.resolve(named::BLAST4_ARCHIVE);
        let id = r.file_header()?;
        if !id.is_empty() && r.bytes(id) != r.root.as_bytes() {
            return Err(r.error("incompatible type"));
        }
        let mut members = r.begin_members::<{ named::BLAST4_ARCHIVE }>(
            &root,
            &["request", "results", "messages"],
            built,
        )?;
        let (mut request, mut results) = (None, None);
        while let Some(index) = self.next_member(&mut members)? {
            match index {
                0 => request = Some(self.request(members.at())?),
                1 => results = Some(self.results(members.at())?),
                _ => self.messages(members.at())?,
            }
        }
        let (Some((ident, body)), Some(results)) = (request, results) else {
            return Err(self.r().error("a mandatory member is missing"));
        };
        self.hand_parts().2.check();
        Ok(Archive {
            ident,
            body,
            results,
        })
    }

    // NCBI reference (598d8ae6): c++/src/objects/blast/blast.asn:56-63
    fn request(&mut self, at: &Frame<'_>) -> Result<(Option<Vec<u8>>, RequestBody)> {
        let mut members =
            self.begin_members::<{ named::BLAST4_REQUEST }>(at, &["ident", "body"])?;
        let (mut ident, mut body) = (None, None);
        while let Some(index) = self.next_member(&mut members)? {
            match index {
                0 => ident = Some(self.string(members.at())?),
                _ => {
                    let variant =
                        self.choice::<{ named::BLAST4_REQUEST_BODY }>(members.at(), &REQUEST_BODY)?;
                    body = Some(if variant.index() == 8 {
                        RequestBody::QueueSearch(self.queue_search(&variant)?)
                    } else {
                        self.typed_member(named::BLAST4_REQUEST_BODY, &variant)?;
                        RequestBody::Other
                    });
                }
            }
        }
        let body = body.ok_or_else(|| self.r().error("member body missing"))?;
        Ok((ident, body))
    }

    // NCBI reference (598d8ae6): c++/src/objects/blast/blast.asn:156-166
    // NCBI reference (598d8ae6): c++/src/objects/blast/blast.asn:138-142
    // NCBI reference (598d8ae6): c++/src/objects/blast/blast.asn:499-503
    fn queue_search(&mut self, at: &Frame<'_>) -> Result<QueueSearch> {
        const NAMES: [&str; 8] = [
            "program",
            "service",
            "queries",
            "subject",
            "paramset",
            "algorithm-options",
            "program-options",
            "format-options",
        ];
        let mut members =
            self.begin_members::<{ named::BLAST4_QUEUE_SEARCH_REQUEST }>(at, &NAMES)?;
        let (mut program, mut service, mut queries, mut subject) = (None, None, None, None);
        let mut search = QueueSearch {
            program: Vec::new(),
            queries: Queries::Other,
            subject: Subject::Other("sequences"),
            has_algorithm_options: false,
            matrix_name: None,
            evalue_threshold: None,
        };
        while let Some(index) = self.next_member(&mut members)? {
            let at = members.at();
            match index {
                0 => program = Some(self.string(at)?),
                1 => service = Some(self.string(at)?),
                2 => {
                    let variant = self.choice::<{ named::BLAST4_QUERIES }>(at, &BLAST4_QUERIES)?;
                    queries = Some(if variant.index() == 2 {
                        Queries::BioseqSet(self.bioseq_set(&variant)?)
                    } else {
                        self.typed_member(named::BLAST4_QUERIES, &variant)?;
                        Queries::Other
                    });
                }
                3 => {
                    let variant = self.choice::<{ named::BLAST4_SUBJECT }>(at, &BLAST4_SUBJECT)?;
                    subject = Some(if variant.index() == 0 {
                        Subject::Database(self.string(&variant)?)
                    } else {
                        self.typed_member(named::BLAST4_SUBJECT, &variant)?;
                        Subject::Other(BLAST4_SUBJECT[variant.index()])
                    });
                }
                4 => {
                    self.string(at)?;
                }
                5 => {
                    let parameters = |s: &mut Self| s.parameters(at, true);
                    if let Some((matrix, evalue)) =
                        self.pointer(named::BLAST4_PARAMETERS, at, parameters)?
                    {
                        search.has_algorithm_options = true;
                        search.matrix_name = matrix;
                        search.evalue_threshold = evalue;
                    }
                }
                _ => {
                    self.pointer(named::BLAST4_PARAMETERS, at, |s| s.parameters(at, false))?;
                }
            }
        }
        let (Some(program), Some(_), Some(queries), Some(subject)) =
            (program, service, queries, subject)
        else {
            return Err(self.r().error("a mandatory member is missing"));
        };
        search.program = program;
        search.queries = queries;
        search.subject = subject;
        Ok(search)
    }

    /// `Blast4-parameters`: the values of the first parameters named `MatrixName` and
    /// `EvalueThreshold`.
    // NCBI reference (598d8ae6): c++/src/objects/blast/blast.asn:464-467,505
    // NCBI reference (598d8ae6): c++/src/objects/blast/Blast4_parameters.cpp:186-198
    fn parameters(
        &mut self,
        at: &Frame<'_>,
        track_null: bool,
    ) -> Result<(Option<ParamValue>, Option<ParamValue>)> {
        let (mut matrix, mut evalue) = (None, None);
        let mut items = self.begin_list::<{ named::BLAST4_PARAMETERS }>(at)?;
        while self.r().next_item(&mut items)? {
            let at = items.at();
            let members = |s: &mut Self| {
                s.begin_members::<{ named::BLAST4_PARAMETER }>(at, &["name", "value"])
            };
            let Some(mut members) = self.pointer(named::BLAST4_PARAMETER, at, members)? else {
                if track_null {
                    if matrix.is_none() {
                        matrix = Some(ParamValue::NullElement);
                    }
                    if evalue.is_none() {
                        evalue = Some(ParamValue::NullElement);
                    }
                }
                continue;
            };
            let (mut name, mut value) = (None, None);
            while let Some(index) = self.next_member(&mut members)? {
                match index {
                    0 => name = Some(self.string(members.at())?),
                    _ => value = Some(self.blast4_value(members.at())?),
                }
            }
            let (Some(name), Some(value)) = (name, value) else {
                return Err(self.r().error("a mandatory member is missing"));
            };
            if name == b"MatrixName" && matrix.is_none() {
                matrix = Some(value);
            } else if name == b"EvalueThreshold" && evalue.is_none() {
                evalue = Some(value);
            }
        }
        self.r().end_block()?;
        Ok((matrix, evalue))
    }

    /// A `Blast4-value` (the variants listed at `BLAST4_VALUE`).
    // NCBI reference (598d8ae6): c++/src/objects/blast/blast.asn:375-378
    fn blast4_value(&mut self, at: &Frame<'_>) -> Result<ParamValue> {
        let variant = self.choice::<{ named::BLAST4_VALUE }>(at, &BLAST4_VALUE)?;
        let name = BLAST4_VALUE[variant.index()];
        match name {
            "big-integer" => {
                self.r().int8()?;
            }
            "boolean" => {
                self.r().boolean()?;
            }
            "cutoff" => {
                return Ok(ParamValue::Cutoff(
                    if self
                        .choice::<{ named::BLAST4_CUTOFF }>(&variant, &["e-value", "raw-score"])?
                        .index()
                        == 0
                    {
                        Cutoff::EValue(self.real()?)
                    } else {
                        self.r().int4()?;
                        Cutoff::RawScore
                    },
                ));
            }
            "integer" => {
                self.r().int4()?;
            }
            "real" => {
                self.real()?;
            }
            "strand-type" => {
                self.r().enumerated(&BLAST4_STRAND_TYPE)?;
            }
            "string" => return Ok(ParamValue::String(self.string(&variant)?)),
            _ => self.typed_member(named::BLAST4_VALUE, &variant)?,
        }
        Ok(ParamValue::Other(name))
    }

    // NCBI reference (598d8ae6): c++/src/objects/blast/blast.asn:287-299
    // NCBI reference (598d8ae6): c++/src/objects/blast/blast.asn:433-438,454-457
    fn results(&mut self, at: &Frame<'_>) -> Result<Results> {
        let mut results = Results::default();
        let mut members = self.begin_members::<{ named::BLAST4_GET_SEARCH_RESULTS_REPLY }>(
            at,
            &BLAST4_GET_SEARCH_RESULTS_REPLY,
        )?;
        while let Some(index) = self.next_member(&mut members)? {
            let at = members.at();
            match index {
                0 => {
                    results.alignments =
                        self.pointer(named::SEQ_ALIGN_SET, at, |s| s.seq_align_set(at))?;
                }
                1 => self.typed_optional_ref(named::BLAST4_GET_SEARCH_RESULTS_REPLY, at)?,
                2 => {
                    let mut masks = Vec::new();
                    let mut items = self
                        .begin_list::<{ member::blast4_get_search_results_reply::MASKS.ty }>(at)?;
                    while self.r().next_item(&mut items)? {
                        let at = items.at();
                        if let Some(mask) =
                            self.pointer(named::BLAST4_MASK, at, |s| s.blast4_mask(at))?
                        {
                            masks.push(mask);
                        } else {
                            masks.push(Mask {
                                first: Some(MaskLocation::NullElement(
                                    "a NULL Blast4-mask in results.masks",
                                )),
                            });
                        }
                    }
                    self.r().end_block()?;
                    results.masks = Some(masks);
                }
                3 => {
                    let mut items = self.begin_list::<{
                        member::blast4_get_search_results_reply::KA_BLOCKS.ty
                    }>(at)?;
                    while self.r().next_item(&mut items)? {
                        let at = items.at();
                        let members = |s: &mut Self| {
                            s.begin_members::<{ named::BLAST4_KA_BLOCK }>(
                                at,
                                &["lambda", "k", "h", "gapped"],
                            )
                        };
                        let Some(mut members) =
                            self.pointer(named::BLAST4_KA_BLOCK, at, members)?
                        else {
                            continue;
                        };
                        let mut seen = 0;
                        while let Some(index) = self.next_member(&mut members)? {
                            seen += 1;
                            if index == 3 {
                                self.r().boolean()?;
                            } else {
                                self.real()?;
                            }
                        }
                        if seen != 4 {
                            return Err(self.r().error("a mandatory member is missing"));
                        }
                    }
                    self.r().end_block()?;
                }
                4 => {
                    let mut items = self.begin_list::<{
                        member::blast4_get_search_results_reply::SEARCH_STATS.ty
                    }>(at)?;
                    while self.r().next_item(&mut items)? {
                        self.string(items.at())?;
                    }
                    self.r().end_block()?;
                }
                _ => self.typed_optional_ref(named::BLAST4_GET_SEARCH_RESULTS_REPLY, at)?,
            }
        }
        Ok(results)
    }

    fn blast4_mask(&mut self, at: &Frame<'_>) -> Result<Mask> {
        let mut members =
            self.begin_members::<{ named::BLAST4_MASK }>(at, &["locations", "frame"])?;
        let (mut first, mut locations, mut frame) = (None, false, false);
        while let Some(index) = self.next_member(&mut members)? {
            if index == 0 {
                locations = true;
                let mut items =
                    self.begin_list::<{ member::blast4_mask::LOCATIONS.ty }>(members.at())?;
                while self.r().next_item(&mut items)? {
                    let at = items.at();
                    let location = self
                        .pointer(named::SEQ_LOC, at, |s| s.mask_location(at))?
                        .unwrap_or(MaskLocation::NullElement(
                            "a NULL Seq-loc in Blast4-mask.locations",
                        ));
                    if first.is_none() {
                        first = Some(location);
                    }
                }
                self.r().end_block()?;
            } else {
                frame = true;
                self.r().enumerated(&BLAST4_FRAME_TYPE)?;
            }
        }
        if !(locations && frame) {
            return Err(self.r().error("a mandatory member is missing"));
        }
        Ok(Mask { first })
    }

    /// A `Seq-loc` of a mask: the ids of a `packed-int`, the name of another variant.
    // NCBI reference (598d8ae6): c++/src/objects/seqloc/seqloc.asn:93-101
    // `from` and `to` are `TSeqPos` (unsigned) in NCBI's classes.
    fn mask_location(&mut self, at: &Frame<'_>) -> Result<MaskLocation> {
        let variant = self.choice::<{ named::SEQ_LOC }>(at, &SEQ_LOC)?;
        match SEQ_LOC[variant.index()] {
            "int" => {
                self.seq_interval(&variant)?;
                Ok(MaskLocation::Other("int"))
            }
            "packed-int" => {
                let mut ids = Vec::new();
                let mut saw_null = false;
                let mut items = self.begin_list::<{ named::PACKED_SEQINT }>(&variant)?;
                while self.r().next_item(&mut items)? {
                    let at = items.at();
                    if let Some(id) =
                        self.pointer(named::SEQ_INTERVAL, at, |s| s.seq_interval(at))?
                    {
                        ids.push(id);
                    } else {
                        saw_null = true;
                    }
                }
                self.r().end_block()?;
                if saw_null {
                    Ok(MaskLocation::NullElement(
                        "a NULL Seq-interval in Packed-seqint",
                    ))
                } else {
                    Ok(MaskLocation::PackedInt(ids))
                }
            }
            name => {
                self.typed_member(named::SEQ_LOC, &variant)?;
                Ok(MaskLocation::Other(name))
            }
        }
    }

    /// A `Seq-interval`: its id.
    fn seq_interval(&mut self, at: &Frame<'_>) -> Result<ParsedSeqId> {
        Ok(self.interval(at)?.id)
    }

    /// A `Seq-interval`.
    fn interval(&mut self, at: &Frame<'_>) -> Result<Interval> {
        let mut members = self.begin_members::<{ named::SEQ_INTERVAL }>(at, &SEQ_INTERVAL)?;
        let (mut from, mut to, mut strand, mut id) = (None, None, None, None);
        while let Some(index) = self.next_member(&mut members)? {
            match index {
                0 => from = Some(self.r().uint4()?),
                1 => to = Some(self.r().uint4()?),
                2 => strand = Some(self.r().enumerated(&NA_STRAND)?.1),
                3 => id = Some(self.seq_id(members.at())?),
                _ => self.typed_optional_ref(named::SEQ_INTERVAL, members.at())?,
            }
        }
        match (from, to, id) {
            (Some(from), Some(to), Some(id)) => Ok(Interval {
                from,
                to,
                strand,
                id,
            }),
            _ => Err(self.r().error("a mandatory member is missing")),
        }
    }

    /// A `Packed-seg`, read for its grammar (`CSeq_align::GetSeq_id` throws for it before
    /// rpsbproc reads more of it, `query::query_row_id`).
    // NCBI reference (598d8ae6): c++/src/objects/seqalign/seqalign.asn:83-92
    // `starts` and `lens` are `TSeqPos` (unsigned) in NCBI's class (seqalign.def:28-30).
    fn packed_seg(&mut self, at: &Frame<'_>) -> Result<()> {
        const NAMES: [&str; 8] = [
            "dim", "numseg", "ids", "starts", "present", "lens", "strands", "scores",
        ];
        let mut seen = [false; 8];
        let mut members = self.begin_members::<{ named::PACKED_SEG }>(at, &NAMES)?;
        while let Some(index) = self.next_member(&mut members)? {
            seen[index] = true;
            match index {
                0 | 1 => {
                    self.r().int4()?;
                }
                4 => {
                    self.r().octets()?;
                }
                _ => {
                    let at = members.at();
                    let mut items = match index {
                        2 => self.begin_list::<{ member::packed_seg::IDS.ty }>(at)?,
                        3 => self.begin_list::<{ member::packed_seg::STARTS.ty }>(at)?,
                        5 => self.begin_list::<{ member::packed_seg::LENS.ty }>(at)?,
                        6 => self.begin_list::<{ member::packed_seg::STRANDS.ty }>(at)?,
                        _ => self.begin_list::<{ member::packed_seg::SCORES.ty }>(at)?,
                    };
                    while self.r().next_item(&mut items)? {
                        match index {
                            2 => {
                                let at = items.at();
                                self.pointer(named::SEQ_ID, at, |s| s.seq_id(at))?;
                            }
                            3 | 5 => {
                                self.r().uint4()?;
                            }
                            6 => {
                                self.r().enumerated(&NA_STRAND)?;
                            }
                            _ => {
                                let at = items.at();
                                let mut scratch = Align::scratch();
                                self.pointer(named::SCORE, at, |s| {
                                    s.align_score(at, &mut scratch)
                                })?;
                            }
                        }
                    }
                    self.r().end_block()?;
                }
            }
        }
        if !(seen[1] && seen[2] && seen[3] && seen[4] && seen[5]) {
            return Err(self.r().error("a mandatory member is missing"));
        }
        Ok(())
    }

    /// The `std` segments of a Seq-align (SEQUENCE OF Std-seg).
    // NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:339-358
    // (`ids` comes before `loc` in the module's order, so a location's id is kept only for the
    // first location of a segment without ids while no id is found.)
    fn std_segs(&mut self, at: &Frame<'_>) -> Result<StdAlign> {
        const NAMES: [&str; 4] = ["dim", "ids", "loc", "scores"];
        let mut align = StdAlign {
            query_id: QueryRowId::Missing,
            hit_id: None,
            null_hit_id: false,
            segs: Vec::new(),
        };
        let mut items = self.begin_list::<{ member::seq_align::segs::STD.ty }>(at)?;
        while self.r().next_item(&mut items)? {
            let first = align.segs.is_empty();
            let at = items.at();
            let members = |s: &mut Self| s.begin_members::<{ named::STD_SEG }>(at, &NAMES);
            let Some(mut members) = self.pointer(named::STD_SEG, at, members)? else {
                if matches!(align.query_id, QueryRowId::Missing) {
                    align.query_id = QueryRowId::NullElement("a NULL Std-seg in Seq-align.segs");
                }
                if first {
                    align.null_hit_id = true;
                }
                align.segs.push(StdPair {
                    query: StdLoc::NullElement,
                    hit: StdLoc::NullElement,
                });
                continue;
            };
            let mut pair = StdPair {
                query: StdLoc::Missing,
                hit: StdLoc::Missing,
            };
            let mut ids_found = false;
            let mut loc = false;
            while let Some(index) = self.next_member(&mut members)? {
                match index {
                    0 => {
                        self.r().int4()?;
                    }
                    1 => {
                        let mut id_items =
                            self.begin_list::<{ member::std_seg::IDS.ty }>(members.at())?;
                        let mut count = 0usize;
                        while self.r().next_item(&mut id_items)? {
                            let at = id_items.at();
                            if let Some(id) = self.pointer(named::SEQ_ID, at, |s| s.seq_id(at))? {
                                if count == 0 && matches!(align.query_id, QueryRowId::Missing) {
                                    align.query_id = QueryRowId::Id(id);
                                } else if count == 1 && first {
                                    align.hit_id = Some(id);
                                }
                            } else if count == 0 && matches!(align.query_id, QueryRowId::Missing) {
                                align.query_id =
                                    QueryRowId::NullElement("a NULL Seq-id in Std-seg.ids");
                            } else if count == 1 && first {
                                align.null_hit_id = true;
                            }
                            count += 1;
                        }
                        ids_found = count > 0;
                        self.r().end_block()?;
                    }
                    2 => {
                        loc = true;
                        let mut loc_items =
                            self.begin_list::<{ member::std_seg::LOC.ty }>(members.at())?;
                        let mut count = 0usize;
                        while self.r().next_item(&mut loc_items)? {
                            let wanted = count == 0
                                && !ids_found
                                && matches!(align.query_id, QueryRowId::Missing);
                            let at = loc_items.at();
                            let Some((location, id, name)) =
                                self.pointer(named::SEQ_LOC, at, |s| s.std_loc(at, wanted))?
                            else {
                                if wanted {
                                    align.query_id =
                                        QueryRowId::NullElement("a NULL Seq-loc in Std-seg.loc");
                                }
                                match count {
                                    0 => pair.query = StdLoc::NullElement,
                                    1 => pair.hit = StdLoc::NullElement,
                                    _ => {}
                                }
                                count += 1;
                                continue;
                            };
                            if wanted {
                                align.query_id = match (location, id) {
                                    (_, Some(id)) => QueryRowId::Id(id),
                                    (StdLoc::Null, None) => QueryRowId::Missing,
                                    (_, None) => QueryRowId::Location(name),
                                };
                            }
                            match count {
                                0 => pair.query = location,
                                1 => pair.hit = location,
                                _ => {}
                            }
                            count += 1;
                        }
                        self.r().end_block()?;
                    }
                    _ => {
                        let mut scratch = Align::scratch();
                        let mut score_items =
                            self.begin_list::<{ member::std_seg::SCORES.ty }>(members.at())?;
                        while self.r().next_item(&mut score_items)? {
                            let at = score_items.at();
                            self.pointer(named::SCORE, at, |s| s.align_score(at, &mut scratch))?;
                        }
                        self.r().end_block()?;
                    }
                }
            }
            if !loc {
                return Err(self.r().error("a mandatory member is missing"));
            }
            align.segs.push(pair);
        }
        self.r().end_block()?;
        Ok(align)
    }

    /// A `Seq-loc` of a `Std-seg` and its variant's name: `null`, `empty`, `whole`, `int` and
    /// `pnt` read, the other variants read as values; with `keep_id`, the id of a location of a
    /// single id (`empty`, `whole`, `int`, `pnt`).
    // NCBI reference (598d8ae6): c++/src/objects/seqloc/seqloc.asn:103-107
    // `point` is `TSeqPos` (unsigned) in NCBI's class.
    fn std_loc(
        &mut self,
        at: &Frame<'_>,
        keep_id: bool,
    ) -> Result<(StdLoc, Option<ParsedSeqId>, &'static str)> {
        let variant = self.choice::<{ named::SEQ_LOC }>(at, &SEQ_LOC)?;
        let name = SEQ_LOC[variant.index()];
        let keep = |id: ParsedSeqId| keep_id.then_some(id);
        let (location, id) = match name {
            "null" => {
                self.r().null()?;
                (StdLoc::Null, None)
            }
            "empty" => (StdLoc::Empty, keep(self.seq_id(&variant)?)),
            "whole" => (StdLoc::Whole, keep(self.seq_id(&variant)?)),
            "int" => {
                let Interval {
                    from,
                    to,
                    strand,
                    id,
                } = self.interval(&variant)?;
                (StdLoc::Int { from, to, strand }, keep(id))
            }
            "pnt" => {
                let mut members =
                    self.begin_members::<{ named::SEQ_POINT }>(&variant, &SEQ_POINT)?;
                let (mut point, mut strand, mut id) = (None, None, None);
                while let Some(index) = self.next_member(&mut members)? {
                    match index {
                        0 => point = Some(self.r().uint4()?),
                        1 => strand = Some(self.r().enumerated(&NA_STRAND)?.1),
                        2 => id = Some(self.seq_id(members.at())?),
                        _ => self.typed_optional_ref(named::SEQ_POINT, members.at())?,
                    }
                }
                let (Some(point), Some(id)) = (point, id) else {
                    return Err(self.r().error("a mandatory member is missing"));
                };
                (StdLoc::Pnt { point, strand }, keep(id))
            }
            _ => {
                self.typed_member(named::SEQ_LOC, &variant)?;
                (StdLoc::Other, None)
            }
        };
        Ok((location, id, name))
    }

    // NCBI reference (598d8ae6): c++/src/objects/blast/blast.asn:332-337
    fn messages(&mut self, at: &Frame<'_>) -> Result<()> {
        let mut items = self.begin_list::<{ member::blast4_archive::MESSAGES.ty }>(at)?;
        while self.r().next_item(&mut items)? {
            let at = items.at();
            let members =
                |s: &mut Self| s.begin_members::<{ named::BLAST4_ERROR }>(at, &["code", "message"]);
            let Some(mut members) = self.pointer(named::BLAST4_ERROR, at, members)? else {
                continue;
            };
            let mut code = false;
            while let Some(index) = self.next_member(&mut members)? {
                if index == 0 {
                    self.r().int4()?;
                    code = true;
                } else {
                    self.string(members.at())?;
                }
            }
            if !code {
                return Err(self.r().error("member code missing"));
            }
        }
        self.r().end_block()
    }

    /// The queries' `Bioseq-set`: its `seq-set`. A `set` entry, at which rpsbproc fails after
    /// NCBI's reader read it whole (`query::process_blast_results`), is read by the typed reader,
    /// to any depth (the module's comment).
    // NCBI reference (598d8ae6): c++/src/objects/seqset/seqset.asn:22-60
    fn bioseq_set(&mut self, at: &Frame<'_>) -> Result<Vec<SeqEntry>> {
        let mut members = self.begin_members::<{ named::BIOSEQ_SET }>(at, &BIOSEQ_SET)?;
        let mut entries = None;
        while let Some(index) = self.next_member(&mut members)? {
            let at = members.at();
            match index {
                0 => {
                    self.pointer(named::OBJECT_ID, at, |s| s.object_id(at))?;
                }
                1 => {
                    self.pointer(named::DBTAG, at, |s| {
                        let (r, posts, built) = s.hand_parts();
                        r.dbtag(at, posts, built)
                    })?;
                }
                2 => {
                    self.r().int4()?;
                }
                3 => {
                    self.r().enumerated(&BIOSEQ_SET_CLASS)?;
                }
                4 => {
                    self.string(at)?;
                }
                5 => {
                    self.pointer(named::DATE, at, |s| {
                        let (r, posts, built) = s.hand_parts();
                        r.date(at, posts, built)
                    })?;
                }
                6 => {
                    let mut ignored = Query::default();
                    self.pointer(named::SEQ_DESCR, at, |s| {
                        s.seq_descr(at, &mut ignored, false)
                    })?;
                }
                7 => {
                    let mut list = Vec::new();
                    let mut items = self.begin_list::<{ member::bioseq_set::SEQ_SET.ty }>(at)?;
                    while self.r().next_item(&mut items)? {
                        let at = items.at();
                        let entry =
                            |s: &mut Self| s.choice::<{ named::SEQ_ENTRY }>(at, &["seq", "set"]);
                        let Some(entry) = self.pointer(named::SEQ_ENTRY, at, entry)? else {
                            list.push(SeqEntry::Null);
                            continue;
                        };
                        list.push(if entry.index() == 0 {
                            SeqEntry::Seq(self.bioseq(&entry)?)
                        } else {
                            self.typed_member(named::SEQ_ENTRY, &entry)?;
                            SeqEntry::Set
                        });
                    }
                    self.r().end_block()?;
                    entries = Some(list);
                }
                _ => self.typed_member(named::BIOSEQ_SET, at)?,
            }
        }
        entries.ok_or_else(|| self.r().error("member seq-set missing"))
    }

    // NCBI reference (598d8ae6): c++/src/objects/seq/seq.asn:36-40
    fn bioseq(&mut self, at: &Frame<'_>) -> Result<Query> {
        let mut query = Query::default();
        let mut members = self.begin_members::<{ named::BIOSEQ }>(at, &BIOSEQ)?;
        let (mut ids, mut inst) = (false, false);
        while let Some(index) = self.next_member(&mut members)? {
            let at = members.at();
            match index {
                0 => {
                    let mut items = self.begin_list::<{ member::bioseq::ID.ty }>(at)?;
                    while self.r().next_item(&mut items)? {
                        let at = items.at();
                        if let Some(id) = self.pointer(named::SEQ_ID, at, |s| s.seq_id(at))? {
                            query.ids.push(id);
                        } else {
                            query
                                .null_element
                                .get_or_insert("a NULL Seq-id in Bioseq.id");
                        }
                    }
                    self.r().end_block()?;
                    ids = true;
                }
                1 => {
                    self.pointer(named::SEQ_DESCR, at, |s| s.seq_descr(at, &mut query, true))?;
                }
                2 => {
                    self.seq_inst(at, &mut query)?;
                    inst = true;
                }
                _ => {
                    if query.title.is_none() {
                        query.annot_title =
                            self.bioseq_annot(at, super::query::is_na_mol(query.mol))?;
                    } else {
                        self.typed_member(named::BIOSEQ, at)?;
                    }
                }
            }
        }
        if !(ids && inst) {
            return Err(self.r().error("a mandatory member is missing"));
        }
        Ok(query)
    }

    /// `Bioseq.annot` when no `title` descriptor was seen: read by the typed reader below `at`
    /// (preserving all ASN.1 checks, hooks and 803.7 posts), while taking what
    /// `GetDescrTitleFromBioseq` takes from the first matching feature (`Gene-ref.desc` when
    /// `is_na`, else the first `Prot-ref.name`), or recording the first `NULL` `Seq-annot` or
    /// `Seq-feat` reached before a match.
    // NCBI reference (RpsbProc 0.5.1, 2025-05-13): RpsbProc/src/common/biodata_core.cpp:319-363
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq.asn:460-479
    // NCBI reference (598d8ae6): c++/src/objects/seqfeat/seqfeat.asn:41-70,1012-1022,1303-1315
    #[cold]
    #[inline(never)]
    fn bioseq_annot(&mut self, at: &Frame<'_>, is_na: bool) -> Result<AnnotTitle> {
        let annot_list_ty = member::bioseq::ANNOT.ty;
        self.hand_parts().2.ahead(annot_list_ty);
        let annot_data_idx = member::seq_annot::DATA.index();
        let ftable_idx = member::seq_annot::data::FTABLE.index();
        let mut found = AnnotTitle::None;
        let read = self
            .objects
            .read_typed_member(named::BLAST4_ARCHIVE, at.steps(), |r| {
                r.list(annot_list_ty, |r, elem| {
                    let Some(annot_ty) = elem else {
                        if matches!(found, AnnotTitle::None) {
                            found = AnnotTitle::NullElement("a NULL Seq-annot in Bioseq.annot");
                        }
                        return Ok(());
                    };
                    if !matches!(found, AnnotTitle::None) {
                        r.value(annot_ty)?;
                        return Ok(());
                    }
                    r.class(annot_ty, |r, idx, mty| {
                        if idx != annot_data_idx {
                            r.value(mty)?;
                            return Ok(());
                        }
                        r.choice(mty, |r, vidx, vty| {
                            if vidx != ftable_idx {
                                r.value(vty)?;
                                return Ok(());
                            }
                            read_ftable_title(r, vty, is_na, &mut found)
                        })
                    })
                })
            });
        match read {
            Ok(()) => Ok(found),
            Err(error) => Err(self.typed_failure(error)),
        }
    }

    /// A `Seq-descr`: its first title, and where its `NULL` elements and the failures of its
    /// `CFastaReader` `DefLine`s stand (`Query::descr_null`, `Query::defline_error`), noted in
    /// `query`. An empty one is NCBI's error.
    // NCBI reference (598d8ae6): c++/src/objects/seq/Seq_descr.cpp:62-68
    // (`OBJECTS_SEQ_DESCR_ALLOW_EMPTY` is false unless the environment sets it, which LOSAT's
    // rpsbproc rejects (`reader_variable`), or a registry file does, which
    // the application start rejects, `ApplicationStart::settings`.)
    fn seq_descr(&mut self, at: &Frame<'_>, query: &mut Query, track_null: bool) -> Result<()> {
        let mut count = 0usize;
        // The positions of the first `NULL`, the first title and the first source with a taxid.
        let (mut null, mut title_at, mut taxid_at) = (None, None, None);
        let mut items = self.begin_list::<{ named::SEQ_DESCR }>(at)?;
        while self.r().next_item(&mut items)? {
            let position = count;
            count += 1;
            let at = items.at();
            let variant = |s: &mut Self| s.choice::<{ named::SEQDESC }>(at, &SEQDESC);
            let Some(variant) = self.pointer(named::SEQDESC, at, variant)? else {
                if track_null {
                    null.get_or_insert(position);
                    query.defline_error.get_or_insert(DeflineError::NullSeqdesc);
                }
                continue;
            };
            match SEQDESC[variant.index()] {
                "title" => {
                    let title = self.string(&variant)?;
                    if query.title.is_none() {
                        query.title = Some(title);
                        title_at = Some(position);
                    }
                }
                "source" if track_null => {
                    let source = self.typed_kept_member(named::SEQDESC, &variant)?;
                    if taxid_at.is_none() && source_taxid(&source) != 0 {
                        taxid_at = Some(position);
                    }
                }
                "user" => {
                    if let Some(error) = self.user_object(&variant)? {
                        query.defline_error.get_or_insert(error);
                    }
                }
                _ => self.typed_member(named::SEQDESC, &variant)?,
            }
        }
        self.r().end_block()?;
        if count == 0 {
            return Err(self.r().error("empty Seq-descr is not allowed"));
        }
        query.descr_null = null.map(|null| {
            null < title_at.unwrap_or(usize::MAX) || null < taxid_at.unwrap_or(usize::MAX)
        });
        Ok(())
    }

    /// A descriptor's `User-object` (whose `CFastaReader` DefLine rpsbproc reads): returns the
    /// first `DeflineError` in a `CFastaReader` object (either a non-string `DefLine` field with
    /// its ASN.1 variant name or a `NULL` `User-field` element).
    // NCBI reference (598d8ae6): c++/src/objects/general/general.asn:128-148
    // NCBI reference (RpsbProc 0.5.1, 2025-05-13): RpsbProc/src/common/biodata_core.cpp:504-523
    // The fields are read as the module has them; a `str` or `strs` is a UTF8String, which NCBI
    // reads with any byte (`Reader::utf8_string`).
    fn user_object(&mut self, at: &Frame<'_>) -> Result<Option<DeflineError>> {
        let mut members =
            self.begin_members::<{ named::USER_OBJECT }>(at, &["class", "type", "data"])?;
        let (mut fasta_reader, mut type_seen, mut data_seen, mut error) =
            (false, false, false, None);
        while let Some(index) = self.next_member(&mut members)? {
            match index {
                0 => {
                    self.string(members.at())?;
                }
                1 => {
                    type_seen = true;
                    let id = self.object_id(members.at())?;
                    fasta_reader = matches!(id, ObjectId::Str(text) if text == b"CFastaReader");
                }
                _ => {
                    data_seen = true;
                    let mut items =
                        self.begin_list::<{ member::user_object::DATA.ty }>(members.at())?;
                    while self.r().next_item(&mut items)? {
                        let at = items.at();
                        let field = |s: &mut Self| s.user_field(at, fasta_reader);
                        let Some(non_string) = self.pointer(named::USER_FIELD, at, field)? else {
                            if fasta_reader {
                                error.get_or_insert(DeflineError::NullField);
                            }
                            continue;
                        };
                        if let Some(variant) = non_string {
                            error.get_or_insert(DeflineError::NonString(variant));
                        }
                    }
                    self.r().end_block()?;
                }
            }
        }
        if !(type_seen && data_seen) {
            return Err(self.r().error("a mandatory member is missing"));
        }
        Ok(error)
    }

    /// A `User-field` of a descriptor's `User-object` (above); `fasta_reader`: the object is a
    /// `CFastaReader` object. Returns the ASN.1 variant name of `User-field.data` when it is a
    /// `DefLine` field whose value is not a `str`.
    /// A value that holds User-objects or User-fields (`object`, `fields`, `objects`), which
    /// rpsbproc does not read, is read by the typed reader, to any depth (the module's comment).
    fn user_field(&mut self, at: &Frame<'_>, fasta_reader: bool) -> Result<Option<&'static str>> {
        const FIELD_DATA: [&str; 12] = [
            "str", "int", "real", "bool", "os", "object", "strs", "ints", "reals", "oss", "fields",
            "objects",
        ];
        let mut members =
            self.begin_members::<{ named::USER_FIELD }>(at, &["label", "num", "data"])?;
        let (mut defline, mut label, mut data, mut non_string) = (false, false, false, None);
        while let Some(index) = self.next_member(&mut members)? {
            match index {
                0 => {
                    label = true;
                    let id = self.object_id(members.at())?;
                    defline = matches!(id, ObjectId::Str(text) if text == b"DefLine");
                }
                1 => {
                    self.r().int4()?;
                }
                _ => {
                    data = true;
                    let variant =
                        self.choice::<{ member::user_field::DATA.ty }>(members.at(), &FIELD_DATA)?;
                    let variant_name = FIELD_DATA[variant.index()];
                    if fasta_reader && defline && variant.index() != 0 {
                        non_string = Some(variant_name);
                    }
                    match variant_name {
                        "str" => {
                            self.r().utf8_string()?;
                        }
                        "int" => {
                            self.r().int4()?;
                        }
                        "real" => {
                            self.real()?;
                        }
                        "bool" => {
                            self.r().boolean()?;
                        }
                        "os" => {
                            self.r().octets()?;
                        }
                        "strs" => self.each::<{ member::user_field::data::STRS.ty }>(
                            &variant,
                            |reader, _| reader.utf8_string().map(drop),
                        )?,
                        "ints" => self.each::<{ member::user_field::data::INTS.ty }>(
                            &variant,
                            |reader, _| reader.int4().map(drop),
                        )?,
                        "reals" => self.each::<{ member::user_field::data::REALS.ty }>(
                            &variant,
                            |reader, _| reader.real().map(drop),
                        )?,
                        "oss" => self.each::<{ member::user_field::data::OSS.ty }>(
                            &variant,
                            |reader, _| reader.octets().map(drop),
                        )?,
                        _ => self.typed_member(member::user_field::DATA.ty, &variant)?,
                    }
                }
            }
        }
        if !(label && data) {
            return Err(self.r().error("a mandatory member is missing"));
        }
        Ok(non_string)
    }

    // NCBI reference (598d8ae6): c++/src/objects/seq/seq.asn:262-297
    // `length` is `TSeqPos` (unsigned) in NCBI's class.
    fn seq_inst(&mut self, at: &Frame<'_>, query: &mut Query) -> Result<()> {
        let mut members = self.begin_members::<{ named::SEQ_INST }>(at, &SEQ_INST)?;
        let (mut repr, mut mol) = (false, false);
        while let Some(index) = self.next_member(&mut members)? {
            match index {
                0 => {
                    self.r().enumerated(&SEQ_INST_REPR)?;
                    repr = true;
                }
                1 => {
                    query.mol = self.r().enumerated(&SEQ_INST_MOL)?.1;
                    mol = true;
                }
                2 => query.length = Some(self.r().uint4()?),
                3 => self.typed_optional_ref(named::SEQ_INST, members.at())?,
                4 => {
                    self.r().enumerated(&SEQ_INST_TOPOLOGY)?;
                }
                5 => {
                    self.r().enumerated(&SEQ_INST_STRAND)?;
                }
                6 => {
                    let at = members.at();
                    query.seq_data = self.pointer(named::SEQ_DATA, at, |s| s.seq_data(at))?;
                }
                7 => {
                    let at = members.at();
                    self.pointer(named::SEQ_EXT, at, |s| s.seq_ext(at, query))?;
                }
                _ => self.typed_optional_ref(named::SEQ_INST, members.at())?,
            }
        }
        if !(repr && mol) {
            return Err(self.r().error("a mandatory member is missing"));
        }
        Ok(())
    }

    /// A `Seq-data`: its variant and its letters (or bytes).
    fn seq_data(&mut self, at: &Frame<'_>) -> Result<(&'static str, Vec<u8>)> {
        let variant = self.choice::<{ named::SEQ_DATA }>(at, &SEQ_DATA)?;
        let name = SEQ_DATA[variant.index()];
        let data = match name {
            "iupacna" | "iupacaa" | "ncbieaa" => self.string(&variant)?,
            "gap" => {
                self.typed_member(named::SEQ_DATA, &variant)?;
                Vec::new()
            }
            _ => self.r().octets()?,
        };
        Ok((name, data))
    }

    // NCBI reference (598d8ae6): c++/src/objects/seq/seq.asn:303-324
    // `Get1LetterSeqData` reads the literals' data of a `delta` (`query::one_letter_residues`,
    // which skips a literal of `gap` data: `SeqDataTo1LtrSeq` gives it no letters and -1, which
    // `Get1LetterSeqData` does not append); the other variants and the `loc` items give no
    // residues and are read as values. The `length` of a literal is `TSeqPos` (unsigned,
    // seq.def:13-14).
    // NCBI reference (RpsbProc 0.5.1, 2025-05-13): RpsbProc/src/common/biodata_core.cpp:151,193-194
    fn seq_ext(&mut self, at: &Frame<'_>, query: &mut Query) -> Result<()> {
        let variant = self.choice::<{ named::SEQ_EXT }>(at, &SEQ_EXT)?;
        if variant.index() != 3 {
            return self.typed_member(named::SEQ_EXT, &variant);
        }
        let mut items = self.begin_list::<{ named::DELTA_EXT }>(&variant)?;
        while self.r().next_item(&mut items)? {
            let at = items.at();
            let item = |s: &mut Self| s.choice::<{ named::DELTA_SEQ }>(at, &DELTA_SEQ);
            let Some(item) = self.pointer(named::DELTA_SEQ, at, item)? else {
                query.delta_null = true;
                continue;
            };
            if item.index() == 0 {
                self.typed_member(named::DELTA_SEQ, &item)?;
                continue;
            }
            let mut members = self.begin_members::<{ named::SEQ_LITERAL }>(&item, &SEQ_LITERAL)?;
            let mut length = false;
            while let Some(index) = self.next_member(&mut members)? {
                match index {
                    0 => {
                        self.r().uint4()?;
                        length = true;
                    }
                    1 => self.typed_optional_ref(named::SEQ_LITERAL, members.at())?,
                    _ => {
                        let at = members.at();
                        if let Some(data) = self.pointer(named::SEQ_DATA, at, |s| s.seq_data(at))? {
                            if !query.delta_null {
                                query.delta_literals.push(data);
                            }
                        }
                    }
                }
            }
            if !length {
                return Err(self.r().error("a mandatory member is missing"));
            }
        }
        self.r().end_block()
    }

    /// A `Seq-align-set` (SET OF Seq-align).
    fn seq_align_set(&mut self, at: &Frame<'_>) -> Result<Vec<Align>> {
        let mut aligns = Vec::new();
        let mut items = self.begin_list::<{ named::SEQ_ALIGN_SET }>(at)?;
        while self.r().next_item(&mut items)? {
            let at = items.at();
            if let Some(align) = self.pointer(named::SEQ_ALIGN, at, |s| s.seq_align(at))? {
                aligns.push(align);
            } else {
                let mut null_align = Align::scratch();
                null_align.segs = Segs::NullElement("a NULL Seq-align in results.alignments");
                aligns.push(null_align);
            }
        }
        self.r().end_block()?;
        Ok(aligns)
    }

    // NCBI reference (598d8ae6): c++/src/objects/seqalign/seqalign.asn:22-51
    fn seq_align(&mut self, at: &Frame<'_>) -> Result<Align> {
        let mut align = Align::scratch();
        let (mut kind, mut segs) = (false, false);
        let mut members = self.begin_members::<{ named::SEQ_ALIGN }>(at, &SEQ_ALIGN)?;
        while let Some(index) = self.next_member(&mut members)? {
            let at = members.at();
            match index {
                0 => {
                    self.r().enumerated(&SEQ_ALIGN_TYPE)?;
                    kind = true;
                }
                1 => {
                    self.r().int4()?;
                }
                2 => {
                    let mut items = self.begin_list::<{ member::seq_align::SCORE.ty }>(at)?;
                    while self.r().next_item(&mut items)? {
                        let at = items.at();
                        // `pointer` of each Score, its value read in place (no `Option` per
                        // Score): the pointer's other forms only where the value fails. A
                        // problem is kept only when it is the list's first (`get_or_insert`).
                        if let Err(error) = self.align_score(at, &mut align) {
                            let score = |s: &mut Self| s.align_score(at, &mut align);
                            if self.pointer_form(error, named::SCORE, at, score)?.is_none() {
                                align.score_problem.get_or_insert(ScoreProblem::Null);
                            }
                        }
                    }
                    self.r().end_block()?;
                }
                3 => {
                    segs = true;
                    let variant =
                        self.choice::<{ member::seq_align::SEGS.ty }>(at, &SEQ_ALIGN_SEGS)?;
                    align.segs = match variant.index() {
                        1 => Segs::Denseg(self.dense_seg(&variant)?),
                        2 => Segs::Std(Box::new(self.std_segs(&variant)?)),
                        3 => {
                            self.packed_seg(&variant)?;
                            Segs::Other("packed")
                        }
                        index => {
                            self.typed_member(seq_align_segs(), &variant)?;
                            Segs::Other(SEQ_ALIGN_SEGS[index])
                        }
                    };
                }
                5 => {
                    let mut items = self.begin_list::<{ member::seq_align::ID.ty }>(at)?;
                    while self.r().next_item(&mut items)? {
                        let at = items.at();
                        self.pointer(named::OBJECT_ID, at, |s| s.object_id(at))?;
                    }
                    self.r().end_block()?;
                }
                _ => self.typed_member(named::SEQ_ALIGN, at)?,
            }
        }
        if !(kind && segs) {
            return Err(self.r().error("a mandatory member is missing"));
        }
        Ok(align)
    }

    /// One `Score` of a Seq-align, into the fields `ParseAlignScores` reads.
    // NCBI reference (598d8ae6): c++/src/objects/seqalign/seqalign.asn:283-289
    // NCBI reference (RpsbProc 0.5.1, 2025-05-13): RpsbProc/src/common/biodata_blast.cpp:214-262
    fn align_score(&mut self, at: &Frame<'_>, align: &mut Align) -> Result<()> {
        let mut members = self.begin_members::<{ named::SCORE }>(at, &["id", "value"])?;
        let mut name: Option<&'static str> = None;
        let mut value_seen = false;
        while let Some(index) = self.next_member(&mut members)? {
            if index == 0 {
                let at = members.at();
                // `pointer` of the id, its value read in place as for each Score (`seq_align`).
                match self.object_id(at) {
                    Ok(id) => name = Self::score_name(&id),
                    Err(error) => {
                        let read = |s: &mut Self| s.object_id(at);
                        if let Some(id) = self.pointer_form(error, named::OBJECT_ID, at, read)? {
                            name = Self::score_name(&id);
                        }
                    }
                }
                continue;
            }
            value_seen = true;
            let is_real = self
                .choice::<{ member::score::VALUE.ty }>(members.at(), &["real", "int"])?
                .index()
                == 0;
            let wants_real = matches!(name, Some("e_value" | "bit_score"));
            match (name, is_real) {
                (None, true) => {
                    self.real()?;
                }
                (None, false) => {
                    self.r().int4()?;
                }
                (Some(name), true) if wants_real => {
                    let value = self.real()?;
                    if name == "e_value" {
                        align.e_value = Some(value);
                    } else {
                        align.bit_score = Some(value);
                    }
                }
                (Some(name), false) if !wants_real => {
                    let value = self.r().int4()?;
                    if name == "score" {
                        align.score = Some(value);
                    } else {
                        align.num_ident = Some(value);
                    }
                }
                (Some(name), is_real) => {
                    if is_real {
                        self.real()?;
                    } else {
                        self.r().int4()?;
                    }
                    align
                        .score_problem
                        .get_or_insert(ScoreProblem::OtherType(name));
                }
            }
        }
        if !value_seen {
            return Err(self.r().error("member value missing"));
        }
        Ok(())
    }

    /// The name of the fields `ParseAlignScores` reads that a Score's id gives, if any.
    fn score_name(id: &ObjectId) -> Option<&'static str> {
        match id {
            ObjectId::Str(text) => match text.as_slice() {
                b"score" => Some("score"),
                b"e_value" => Some("e_value"),
                b"bit_score" => Some("bit_score"),
                b"num_ident" => Some("num_ident"),
                _ => None,
            },
            ObjectId::Id(_) => None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objects/seqalign/seqalign.asn:74-81
    // `starts` are `TSignedSeqPos` and `lens` `TSeqPos` (unsigned) in NCBI's class.
    fn dense_seg(&mut self, at: &Frame<'_>) -> Result<DenseSeg> {
        const NAMES: [&str; 7] = [
            "dim", "numseg", "ids", "starts", "lens", "strands", "scores",
        ];
        let mut seg = DenseSeg {
            ids: Vec::new(),
            null_id: None,
            starts: Vec::new(),
            lens: Vec::new(),
        };
        let mut seen = [false; 7];
        let mut members = self.begin_members::<{ named::DENSE_SEG }>(at, &NAMES)?;
        while let Some(index) = self.next_member(&mut members)? {
            seen[index] = true;
            let at = members.at();
            match index {
                0 | 1 => {
                    self.r().int4()?;
                }
                2 => {
                    let mut items = self.begin_list::<{ member::dense_seg::IDS.ty }>(at)?;
                    let mut pos = 0usize;
                    while self.r().next_item(&mut items)? {
                        let at = items.at();
                        if let Some(id) = self.pointer(named::SEQ_ID, at, |s| s.seq_id(at))? {
                            seg.ids.push(id);
                        } else if pos < 2 && seg.null_id.is_none() {
                            seg.null_id = Some(pos);
                        }
                        pos += 1;
                    }
                    self.r().end_block()?;
                }
                3 => {
                    let mut items = self.begin_list::<{ member::dense_seg::STARTS.ty }>(at)?;
                    while self.r().next_item(&mut items)? {
                        seg.starts.push(self.r().int4()?);
                    }
                    self.r().end_block()?;
                }
                4 => {
                    let mut items = self.begin_list::<{ member::dense_seg::LENS.ty }>(at)?;
                    while self.r().next_item(&mut items)? {
                        seg.lens.push(self.r().uint4()?);
                    }
                    self.r().end_block()?;
                }
                5 => {
                    let mut items = self.begin_list::<{ member::dense_seg::STRANDS.ty }>(at)?;
                    while self.r().next_item(&mut items)? {
                        self.r().enumerated(&NA_STRAND)?;
                    }
                    self.r().end_block()?;
                }
                _ => {
                    let mut scratch = Align::scratch();
                    let mut items = self.begin_list::<{ member::dense_seg::SCORES.ty }>(at)?;
                    while self.r().next_item(&mut items)? {
                        let at = items.at();
                        self.pointer(named::SCORE, at, |s| s.align_score(at, &mut scratch))?;
                    }
                    self.r().end_block()?;
                }
            }
        }
        if !(seen[1] && seen[2] && seen[3] && seen[4]) {
            return Err(self.r().error("a mandatory member is missing"));
        }
        Ok(seg)
    }
}

/// `COrg_ref::GetTaxId` of the `org` of a `BioSource` value: the `id` of the first `Dbtag` of
/// `org.db` named `taxon` whose tag is an `id` (`NULL` elements passed over), else 0.
// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Org_ref.cpp:71-90
// NCBI reference (598d8ae6): c++/src/objects/seq/Bioseq.cpp:184-195
fn source_taxid(source: &Value) -> i64 {
    let Some(Value::List(tags)) = source
        .member(member::biosource::ORG.index())
        .and_then(|org| org.member(member::org_ref::DB.index()))
    else {
        return 0;
    };
    for tag in tags {
        if !matches!(tag.member(member::dbtag::DB.index()), Some(Value::Str(db)) if db == b"taxon")
        {
            continue;
        }
        if let Some(Value::Choice(variant, id)) = tag.member(member::dbtag::TAG.index()) {
            if let (true, Value::Int(id)) = (*variant == member::object_id::ID.at, &**id) {
                return *id;
            }
        }
    }
    0
}

/// Reads a `Seq-annot.data.ftable` (`SET OF Seq-feat`) under `TypedReader`, recording in `found`
/// the first matching feature title (`Gene-ref.desc` when `is_na`, else the first `Prot-ref.name`)
/// or the first `NULL` `Seq-feat` reached while `found` is `AnnotTitle::None`.
// NCBI reference (RpsbProc 0.5.1, 2025-05-13): RpsbProc/src/common/biodata_core.cpp:325-361
fn read_ftable_title<I: Input, P: PostSink, C: Classes>(
    r: &mut TypedReader<I, P, C>,
    ftable_ty: u16,
    is_na: bool,
    found: &mut AnnotTitle,
) -> R<()> {
    let feat_data_idx = member::seq_feat::DATA.index();
    let wanted_feat_idx = match is_na {
        true => member::seqfeatdata::GENE,
        false => member::seqfeatdata::PROT,
    }
    .index();
    let gene_desc_idx = member::gene_ref::DESC.index();
    let prot_name_idx = member::prot_ref::NAME.index();
    r.list(ftable_ty, |r, feat_elem| {
        let Some(feat_ty) = feat_elem else {
            if matches!(found, AnnotTitle::None) {
                *found = AnnotTitle::NullElement("a NULL Seq-feat in Seq-annot.data.ftable");
            }
            return Ok(());
        };
        if !matches!(found, AnnotTitle::None) {
            r.value(feat_ty)?;
            return Ok(());
        }
        r.class(feat_ty, |r, fidx, fmty| {
            if fidx != feat_data_idx {
                r.value(fmty)?;
                return Ok(());
            }
            r.choice(fmty, |r, fvidx, fvty| {
                if fvidx != wanted_feat_idx {
                    r.value(fvty)?;
                    return Ok(());
                }
                if is_na {
                    r.class(fvty, |r, gidx, gmty| {
                        if gidx == gene_desc_idx {
                            *found = AnnotTitle::Title(r.text_kept(gmty)?);
                        } else {
                            r.value(gmty)?;
                        }
                        Ok(())
                    })
                } else {
                    r.class(fvty, |r, pidx, pmty| {
                        if pidx != prot_name_idx {
                            r.value(pmty)?;
                            return Ok(());
                        }
                        r.list(pmty, |r, name_elem| {
                            let Some(nty) = name_elem else {
                                return Ok(());
                            };
                            if matches!(found, AnnotTitle::None) {
                                *found = AnnotTitle::Title(r.text_kept(nty)?);
                            } else {
                                r.value(nty)?;
                            }
                            Ok(())
                        })
                    })
                }
            })
        })
    })
}

#[cfg(test)]
#[path = "archive_tests.rs"]
mod tests;
