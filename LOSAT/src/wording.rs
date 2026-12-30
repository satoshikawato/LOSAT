//! LOSAT's own words where NCBI's programs write NCBI's: the version statement, the prefixes of
//! the error reports, and NCBI's messages that name NCBI's product or show the internals of NCBI's
//! C++ Toolkit (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exceptions 12 and 14; the Owner, 2026-11-20
//! and 2026-11-21).
//!
//! This module is the one producer of those words:
//! - LOSAT's version ([`LOSAT_VERSION`], `LOSAT 0.2.0`, from the crate's version) where NCBI's
//!   programs write `2.17.0+` alone (an archive's `ident`, SAM's `@PG VN:`), and
//!   [`REPORT_VERSION`] (`(LOSAT 0.2.0)`) where NCBI's follows the program's name: a report's
//!   header `BLASTP (LOSAT 0.2.0)` (outfmt 0 and 7, `BlastOutput_version`, the JSON and XML2
//!   `version`), NCBI's `BLASTP 2.17.0+`. The program's name stays first, so readers that take the
//!   first word as the program keep reading it.
//! - The first line of `-version` ([`VERSION_LINE_SUFFIX`]): NCBI's line, then
//!   ` compatible (LOSAT 0.2.0)` (`blastn: 2.17.0+ compatible (LOSAT 0.2.0)`, NCBI's
//!   `blastn: 2.17.0+`), so that tools that read BLAST's version from that line (ABRicate, Prokka)
//!   read NCBI's number; the Owner, 2026-12-10 「Q-VERLINE=A」.
//! - The prefixes of the error reports ([`ERROR_PREFIXES`]: `LOSAT engine error:` and the others,
//!   NCBI's `BLAST engine error:` ...).
//! - The user-manual footer of the query and options errors ([`USER_MANUAL_FOOTER`]) and the text
//!   of an NCBI exception report ([`losat_text`]: the message of each exception, without NCBI's
//!   `NCBI C++ Exception:` header, its thread, the source file of NCBI's build tree and the line,
//!   the class and error code, and NCBI's C++ function).
//! - NCBI's report of running out of memory ([`OUT_OF_MEMORY`]), whose text stays NCBI's: its one
//!   producer for every program.
//! - NCBI's message texts that name NCBI's C++ Toolkit (a class, a function, a member, an
//!   enumerator, a text of the C++ library: `[Error in x_Finalize()] Exception: `,
//!   `CSeq_align::GetSeqRange(): `, `CFastaReader: `, `Empty CBlastQueryVector`,
//!   `Frame type= eFrameClass, Object type= `, `basic_ios::clear: iostream error`, a database
//!   file check's `Validation failed: [start < end] at <NCBI's source file>`): LOSAT's words
//!   for each, one table (`INTERNAL_NAMES`; the Owner's 「Q-O3F-TAG：C」, 2026-11-30), and one
//!   rule for the getters of NCBI's serial objects (`serial_getter`). A writer of a message
//!   whose other words are LOSAT's already (an engine's error, a post of NCBI's text after
//!   LOSAT's prefix) applies that table and that rule alone ([`internal_names_text`]), on the
//!   command line and in the library alike.
//!
//! NCBI's diagnostic codes such as `(106.15)`, the message bodies (but for the texts of
//! `INTERNAL_NAMES` and `serial_getter`), the exit statuses and every
//! other byte of the search outputs stay NCBI's, and so do the bytes that a message quotes from
//! the input: the piece of a string that a byte's post quotes (`Bad char [0x<hex>] in string at
//! <position>`, then the piece that holds the byte, `ReplacedChar::message`) is copied as it is
//! (an archive's `ident "2.17.0+"` quoted from an input made by NCBI stays NCBI's version;
//! `quoted_piece`), and so is the gap modifier's value or name that a FASTA reader's warning
//! quotes from a gap line (`Unknown gap-type: `, `Unknown linkage-evidence: ` or `Unknown gap
//! modifier name(s): `, then the rest of the line; `quoted_modifier`).
//!
//! [`losat_text`] is also the one mapping from NCBI's frozen bytes to LOSAT's (AGENTS.md rule 8):
//! LOSAT's text is `losat_text` of NCBI's, so every comparison of LOSAT's output or messages with
//! a freeze of NCBI's applies it to the freeze (`losat_output_bytes`, `losat_bytes`; the Python
//! harnesses through `LOSAT/tests/losat_wording.py`, which reads the constants below from this
//! file and LOSAT's version from `LOSAT/Cargo.toml`; on the command line
//! `python3 -I LOSAT/tests/losat_wording.py map-output <file>`).
//!
//! The rules, each applied where it matches, left to right:
//! - An NCBI text of `INTERNAL_NAMES` becomes LOSAT's text for it.
//! - The message of one of NCBI's serial getters leaves the getter's name out (`serial_getter`:
//!   `CObject_id::GetId(): Invalid choice selection: NCBI-General::Object-id.str` becomes
//!   `Invalid choice selection: NCBI-General::Object-id.str (expected id)`).
//! - NCBI's version [`NCBI_VERSION`] (`2.17.0+`) as the VisibleString of a binary (BER) archive's
//!   `ident` (its tag and length byte before it) becomes [`LOSAT_VERSION`] with LOSAT's length byte.
//!   As the whole version of the first line of `-version` (`<program>: ` at the start of the line
//!   before it, white space or the text's end after it: the line's end, or the space that joins
//!   the lines of a collapsed message) it stays and [`VERSION_LINE_SUFFIX`] follows it
//!   (`blastn: 2.17.0+ compatible (LOSAT 0.2.0)`); followed by [`VERSION_LINE_SUFFIX`] already, it
//!   is LOSAT's and stays. Otherwise, after a start of line, a tab, `"`, `>`, `:` or a
//!   space it becomes [`REPORT_VERSION`] when a program's name in capitals (`BLASTP`, `PSITBLASTN`,
//!   `BLAST`) and a space come before it, and [`LOSAT_VERSION`] otherwise (`VN:2.17.0+`,
//!   `ident "2.17.0+"`, `version 2.17.0+`); rpsbproc's banner
//!   [`RPSBPROC_TITLE`]` v`[`NCBI_RPSBPROC_VERSION`] ends with ` `[`REPORT_VERSION`] instead.
//! - The version of `-xmlhelp`'s program (`<version>2.17.0</version>` after `<program type="...">`
//!   and its `<name>`; dustmasker's and segmasker's `1.0.0`, rpsbproc's `0.5.1`) becomes
//!   [`VERSION_NUMBER`], the number that `-version-full-xml` gives too.
//! - Each NCBI prefix of [`ERROR_PREFIXES`] becomes LOSAT's.
//! - [`NCBI_USER_MANUAL_FOOTER`] becomes [`USER_MANUAL_FOOTER`].
//! - `NCBI C++ Exception:`, the white space after it and the place of the first exception
//!   (`T0 "<file>", line <n>: <severity>: (<class>::<code>) ` and NCBI's function
//!   `<function>() - `, `{anonymous}` namespaces included, when the report names one, or its module alone, `<module>:: - `) are left
//!   out: the line keeps the message, or
//!   `<code>` when the message is empty.
//! - The place of each further exception of the chain (after a space: its indentation, or the
//!   space of a message whose white space is collapsed, as in an archive's message) is left out
//!   the same way, so each further message keeps its indentation.
//! - Any other `(<class>::<code>) ` (and the function after it) is left out after a colon or at
//!   the start of a line; elsewhere it becomes `: `. When the message after it is empty, `<code>`
//!   takes its place.
//! - `(m_Pos = <n>)` becomes `(position <n>)`.
//!
//! [`losat_output_bytes`], the mapping of a whole frozen output or standard error, also moves
//! each position of a binary archive's stream (a post of a replaced char, the stream's error post
//! and its exception, whose trace names `Blast4-archive...` or `Blast4-request...`) by the bytes
//! that LOSAT's `ident` adds ([`IDENT_GROWTH`]), since the `ident` comes before every other item of
//! an archive, and writes each VisibleString of a binary archive again with the length of its
//! mapped text. It moves the write fault of an ASN.1 text error archive written into a failed
//! report stream (`CObjectOStream: error at byte <n>: stack is empty: write fault`) to where the
//! archive of the same messages in LOSAT's words puts it (`error_archive_fault`): LOSAT's error
//! archive holds LOSAT's words, such as `output stream error` for NCBI's `basic_ios::clear:
//! iostream error`. These rules move numbers, so they are not [`losat_text`]'s, whose text of
//! LOSAT's maps to itself.
//!
//! Each rule keeps its text on its line and maps a collapsed space as it maps a line break with
//! an indentation, so the mapping of an archive's message (white space collapsed,
//! `report::archive::error_lines`) is the collapsed mapping of the message, but for the text after
//! a piece that a message quotes from the input (`quoted_piece`, `quoted_modifier`): that piece
//! runs to the end of its line, which in a collapsed message is the message's end, so the text
//! after it there stays as it is. (Each warning that quotes a gap modifier is a message of its
//! own, in an archive too.) The one text of `INTERNAL_NAMES` that runs over two lines, the C++
//! runtime's `terminate called after throwing an instance of 'std::__ios_failure'` with the
//! `  what():  ` of the line after it, is a standard error's alone, never an archive's message.
//! LOSAT's prefixes have the length of NCBI's, so an archive's message keeps NCBI's wraps; an
//! archive's message whose text of `INTERNAL_NAMES` changes length is written again with the
//! archive writer's wraps (`text_archive_words`).

use std::borrow::Cow;

// `losat_version!()`: LOSAT's version where NCBI's programs write theirs alone (`LOSAT 0.2.0`).
// A macro, so that `concat!` builds `&'static str` constants with it.
macro_rules! losat_version {
    () => {
        concat!("LOSAT ", env!("CARGO_PKG_VERSION"))
    };
}
// `report_version!()`: LOSAT's version after a program's name (`BLASTP (LOSAT 0.2.0)`).
macro_rules! report_version {
    () => {
        concat!("(", $crate::wording::losat_version!(), ")")
    };
}
pub(crate) use losat_version;
pub(crate) use report_version;

/// LOSAT's version where NCBI's programs write `2.17.0+` alone: an archive's or a search
/// strategy's `ident`, SAM's `@PG VN:`.
pub const LOSAT_VERSION: &str = losat_version!();

/// LOSAT's version after a program's name: a report's header `BLASTP (LOSAT 0.2.0)` (NCBI's
/// `BLASTP 2.17.0+`), which the writers join as `<PROGRAM> <version>`.
pub const REPORT_VERSION: &str = report_version!();

// No NCBI counterpart: LOSAT's words after NCBI's version on the first line of `-version` (the
// Owner, 2026-12-10 「Q-VERLINE=A」, docs/decisions/OWNER_DECISIONS.d/2043.md). Tools read BLAST's
// version from that line and stop when it holds none (ABRicate 1.4.0, Prokka 1.15.6), so the
// line keeps NCBI's version and names LOSAT after it; the Owner's 2026-11-21 「Q1=B」 had LOSAT's
// version alone there.
/// What follows NCBI's version on the first line of `-version` (` compatible (LOSAT 0.2.0)`):
/// `blastn: 2.17.0+ compatible (LOSAT 0.2.0)` where NCBI's is `blastn: 2.17.0+`, and
/// `dustmasker: 1.0.0 compatible (LOSAT 0.2.0)` where NCBI's states its own version
/// (`ncbi_version::print`, `Tool::ncbi_version`; `cleanup-blastdb-volumes.py 1.0 compatible
/// (LOSAT 0.2.0)`, NCBI's script's `%(prog)s 1.0`).
pub const VERSION_LINE_SUFFIX: &str = concat!(" compatible ", report_version!());

/// LOSAT's version number (`0.2.0`) where NCBI's `-xmlhelp` writes its program's
/// (`<version>2.17.0</version>`): the element holds a number, as `-version-full-xml`'s
/// `version_info` does.
pub const VERSION_NUMBER: &str = env!("CARGO_PKG_VERSION");

/// What NCBI's `CBlastVersion::Print()` writes (`2.17.0+`), which LOSAT's text replaces with
/// [`LOSAT_VERSION`] or [`REPORT_VERSION`].
pub const NCBI_VERSION: &str = crate::NCBI_BLAST_VERSION;

/// The bytes that LOSAT's `ident` ([`LOSAT_VERSION`]) adds to an archive, NCBI's being
/// [`NCBI_VERSION`]: the positions of the bytes after it in a binary archive move by as many.
pub const IDENT_GROWTH: usize = LOSAT_VERSION.len() - NCBI_VERSION.len();

/// The name of rpsbproc in its banner (NCBI's and LOSAT's), and NCBI's version of it (`VERDEF`):
/// NCBI's banner is `<title> v0.5.1`, LOSAT's `<title> (LOSAT 0.2.0)` ([`REPORT_VERSION`]).
pub const RPSBPROC_TITLE: &str = "Post-RPSBLAST Processing Utility";
pub const NCBI_RPSBPROC_VERSION: &str = "0.5.1";

/// LOSAT's prefixes of the error reports (NCBI's `blast_app_util.hpp` `CATCH_ALL` and the
/// readers' reports), each after NCBI's in [`ERROR_PREFIXES`].
pub const QUERY_OPTIONS_ERROR: &str = "LOSAT query/options error:";
pub const ENGINE_ERROR: &str = "LOSAT engine error:";
pub const DATABASE_ERROR: &str = "LOSAT database error:";
pub const DATABASE_CREATION_ERROR: &str = "LOSAT database creation error:";
pub const OPTIONS_ERROR: &str = "LOSAT options error:";
pub const QUERY_ERROR: &str = "LOSAT query error:";
pub const INDEXED_DATABASE_ERROR: &str = "LOSAT indexed database error:";
pub const NCBI_QUERY_OPTIONS_ERROR: &str = "BLAST query/options error:";
pub const NCBI_ENGINE_ERROR: &str = "BLAST engine error:";
pub const NCBI_DATABASE_ERROR: &str = "BLAST Database error:";
pub const NCBI_DATABASE_CREATION_ERROR: &str = "BLAST Database creation error:";
pub const NCBI_OPTIONS_ERROR: &str = "BLAST options error:";
pub const NCBI_QUERY_ERROR: &str = "BLAST query error:";
pub const NCBI_INDEXED_DATABASE_ERROR: &str = "Indexed BLAST database error:";

/// NCBI's prefixes and LOSAT's (`BLAST engine error:` -> `LOSAT engine error:`).
pub const ERROR_PREFIXES: [(&str, &str); 7] = [
    (NCBI_QUERY_OPTIONS_ERROR, QUERY_OPTIONS_ERROR),
    (NCBI_ENGINE_ERROR, ENGINE_ERROR),
    (NCBI_DATABASE_ERROR, DATABASE_ERROR),
    (NCBI_DATABASE_CREATION_ERROR, DATABASE_CREATION_ERROR),
    (NCBI_OPTIONS_ERROR, OPTIONS_ERROR),
    (NCBI_QUERY_ERROR, QUERY_ERROR),
    (NCBI_INDEXED_DATABASE_ERROR, INDEXED_DATABASE_ERROR),
];

/// The footer of LOSAT's `LOSAT query/options error:` messages (NCBI's [`NCBI_USER_MANUAL_FOOTER`]).
pub const USER_MANUAL_FOOTER: &str = "Please refer to the LOSAT user manual.";

/// NCBI's footer of its query and options errors, which LOSAT replaces with [`USER_MANUAL_FOOTER`].
pub const NCBI_USER_MANUAL_FOOTER: &str = "Please refer to the BLAST+ user manual.";

/// The header of NCBI's exception report (`CException::ReportAll`).
pub const NCBI_EXCEPTION_HEADER: &str = "NCBI C++ Exception:";

/// NCBI's text of a `CStringException`'s position (`ReportExtra`), and LOSAT's.
pub const NCBI_POSITION: &str = "(m_Pos = ";
pub const POSITION: &str = "(position ";

/// NCBI's report of a `std::bad_alloc` that leaves a program (`CATCH_ALL`'s, exit status 4, and
/// makeblastdb's): a message body, which stays NCBI's; its one producer, with NCBI's other words.
pub const OUT_OF_MEMORY: &str = "BLAST ran out of memory";

/// The classes of NCBI's serial exceptions whose names do not end with `Exception`.
pub const SERIAL_EXCEPTION_CLASSES: &[&str] = &["CInvalidChoiceSelection", "CUnassignedMember"];

// The table of internal names (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 12; the Owner's
// 「Q-O3F-TAG：C」, 2026-11-30): each NCBI text that names NCBI's C++ Toolkit and LOSAT's words for
// it. `LOSAT/tests/losat_wording.py` reads the sections below from this file: each holds string
// literals only, NCBI's text then LOSAT's, and no comment inside the brackets.

/// NCBI's texts that name NCBI's C++ Toolkit (a class, a function or method, a member, an
/// enumerator, a text of the C++ library, or a condition and file of NCBI's source) and LOSAT's
/// words for each: [`losat_bytes`] writes
/// LOSAT's text where NCBI's stands. LOSAT's text names the step or the data in words and keeps
/// NCBI's other words; the names that NCBI's ASN.1 specifications define (`Seq-inst.length`,
/// `Blast4-request`) are words of the data formats. The table is one-to-one: no LOSAT text holds
/// an NCBI text or another LOSAT text, so a harness that holds only the hash of NCBI's bytes
/// reads LOSAT's back (`LOSAT/tests/losat_wording.py` `ncbi_hash_form`). One section per family
/// of the texts.
const INTERNAL_NAMES: [&[(&str, &str)]; 8] = [
    EXCEPTION_TAGS,
    METHOD_PREFIXES,
    CLASS_PREFIXES,
    CLASS_NOUNS,
    XML_POSTS,
    OBJECT_FRAMES,
    LIBRARY_TEXTS,
    FILE_CHECKS,
];

/// The `[<function>] Exception: ` tags of NCBI's posts that name NCBI's function.
const EXCEPTION_TAGS: &[(&str, &str)] = &[
    (
        "[CCIGAR_Formatter::x_FormatAlignmentRows] Exception: ",
        "[Error while writing SAM alignment rows] Exception: ",
    ),
    (
        "[Error in x_Finalize()] Exception: ",
        "[Error while ending a taxonomy database query] Exception: ",
    ),
];

/// The `<Class>::<Method>(): ` (or `<Class>::<Method>: `, `<Class>::<Method> -- `) prefixes of
/// NCBI's messages and their sentences that name an internal (`fQuerySeqMergeOnly`, `Read()`):
/// the prefix becomes the data's ASN.1 type or the step in words, NCBI's other words stay. NCBI's
/// serial getters (`C<Type>::Get<Variant>(): `) are [`serial_getter`]'s.
const METHOD_PREFIXES: &[(&str, &str)] = &[
    (
        "CAlnMixMerger::x_Merge(): Internal error: Start iterator already exists for seq2.",
        "Alignment merge: Internal error: Start iterator already exists for seq2.",
    ),
    (
        "CAlnMixMerger::x_Merge(): Proper row not found for the match. Cannot use fQuerySeqMergeOnly?",
        "Alignment merge: Proper row not found for the match. Cannot merge on the query sequence only?",
    ),
    (
        "CAlnMixSegments::Build(): ",
        "Alignment segments: ",
    ),
    (
        "CAlnReader::GetSeqEntry(): Seq_entry is not available until after Read()",
        "Alignment input: no Seq-entry before the alignment is read",
    ),
    (
        "CAlnVec::GetBioseqHandle(): ",
        "Alignment sequence: ",
    ),
    (
        "CAlnVec::TranslateNAToAA(): ",
        "Alignment translation: ",
    ),
    (
        "CAlnVec::x_GetSeqLeftSeg(): ",
        "Alignment row start: ",
    ),
    (
        "CAlnVec::x_GetSeqRightSeg(): ",
        "Alignment row stop: ",
    ),
    (
        "CBlastDbBlob::ReadString: Unterminated string.",
        "Database column data: Unterminated string.",
    ),
    (
        "CBlastDbBlob::ReadVarInt: eof while reading integer.",
        "Database column data: eof while reading integer.",
    ),
    (
        "CBlastDbBlob::x_ReadRaw: hit end of data",
        "Database column data: hit end of data",
    ),
    (
        "CDense_seg::GetSeqStart(): ",
        "Dense-seg start: ",
    ),
    (
        "CDense_seg::GetSeqStop(): ",
        "Dense-seg stop: ",
    ),
    (
        "CDense_seg::GetSeq_id(): can not get seq-id for the row requested.",
        "Dense-seg: can not get seq-id for the row requested.",
    ),
    (
        "COStreamBuffer::Flush: failed",
        "Output buffer: flush failed",
    ),
    (
        "CSeqTable_multi_data::TryGetBool(): ",
        "SeqTable-multi-data as a boolean: ",
    ),
    (
        "CSeqTable_multi_data::TryGetInt4(): ",
        "SeqTable-multi-data as a 32-bit integer: ",
    ),
    (
        "CSeqTable_multi_data::TryGetInt8(): ",
        "SeqTable-multi-data as a 64-bit integer: ",
    ),
    (
        "CSeqTable_single_data::GetValue(Int8&): ",
        "SeqTable-single-data as a 64-bit integer: ",
    ),
    (
        "CSeqTable_single_data::GetValue(bool&): ",
        "SeqTable-single-data as a boolean: ",
    ),
    (
        "CSeqTable_single_data::GetValue(int&): ",
        "SeqTable-single-data as a 32-bit integer: ",
    ),
    (
        "CSeqVector_CI::GetSeqData: ",
        "Sequence data: ",
    ),
    (
        "CSeq_align::CreateTranslatedDensegFromNADenseg(): ",
        "Dense-seg translation: ",
    ),
    (
        "CSeq_align::GetSeqRange(): Invalid row number",
        "Seq-align range: Invalid row number",
    ),
    (
        "CSeq_align::GetSeqRange(): Row is empty",
        "Seq-align range: Row is empty",
    ),
    (
        "CSeq_align::GetSeqRange(): Row seqids not consistent. Cannot determine range.",
        "Seq-align range: Row seqids not consistent. Cannot determine range.",
    ),
    (
        "CSeq_align::GetSeqRange(): loc.size is inconsistent with dim",
        "Seq-align range: the number of Std-seg locations is inconsistent with dim",
    ),
    (
        "CSeq_align::GetSeq_id() currently does not handle this type of alignment.",
        "Seq-align: the seq-id of a row cannot be read for this type of alignment.",
    ),
    (
        "CSeq_align::GetSeq_id(): can not get seq-id for the row requested.",
        "Seq-align: can not get seq-id for the row requested.",
    ),
    (
        "CSeq_loc::GetReverseComplement -- ",
        "Seq-loc reverse complement: ",
    ),
    (
        "CSeq_loc::GetStop(): ",
        "Seq-loc stop: ",
    ),
    (
        "CSeq_loc::GetStrand(): ",
        "Seq-loc strand: ",
    ),
    (
        "CSparse_seg::GetSeq_id(): can not get seq-id for the row requested.",
        "Sparse-seg: can not get seq-id for the row requested.",
    ),
    (
        "CWinMaskConfig::CIdSet_TextMatch::insert(): bad id: ",
        "Id list: bad id: ",
    ),
    (
        "CWinMaskConfig::FillIdList(): can't understand id: ",
        "Id list: can't understand id: ",
    ),
    (
        "CreateDensegFromStdseg(): ",
        "Std-seg to Dense-seg: ",
    ),
    (
        "sequence::GetId(): exception: ",
        "Sequence id: exception: ",
    ),
    (
        "~COStreamBuffer: exception while closing ",
        "Output buffer: exception while closing ",
    ),
];

/// The `<Class>: ` prefixes of NCBI's messages: the class becomes the data or the step in words
/// (`FASTA input: `), NCBI's sentence after it stays; where NCBI's sentence says it all, the
/// class alone is left out (`Cannot memory map file '`).
const CLASS_PREFIXES: &[(&str, &str)] = &[
    ("CFastaReader: ", "FASTA input: "),
    ("CIndexedDb: ", "Database index: "),
    (
        "CMemoryFile: Cannot memory map file '",
        "Cannot memory map file '",
    ),
    (
        "CNcbiRegistry: Syntax error in system-wide configuration file: ",
        "Syntax error in system-wide configuration file: ",
    ),
    ("CObjectIStream: ", "Input stream: "),
    ("CObjectIStreamAsnBinary: ", "ASN.1 input: "),
    ("CObjectOStream: ", "Output stream: "),
    ("CSeqDBColumn: ", "Database column file: "),
    ("CSeqVector_CI: ", "Sequence letters: "),
    ("CSeq_loc_CI: ", "Seq-loc: "),
];

/// NCBI's sentences that name a class or an enumerator.
const CLASS_NOUNS: &[(&str, &str)] = &[
    (
        "CSeq_inst.ext.map with unset CSeq_inst.length",
        "Seq-inst.ext.map with unset Seq-inst.length",
    ),
    (
        "CSeq_inst.length of sequence without data should be 0",
        "Seq-inst.length of sequence without data should be 0",
    ),
    (
        "CSeq_inst.repr map with unset CSeq_inst.length",
        "Seq-inst.repr map with unset Seq-inst.length",
    ),
    (
        "CSeq_inst.repr of sequence without data should be not_set",
        "Seq-inst.repr of sequence without data should be not-set",
    ),
    ("Empty CBlastQueryVector", "Empty sequence list"),
    (
        "Empty reference for CSearchDatabase.",
        "Empty reference for the search database.",
    ),
    (
        "Encoding not handled in ncbi::blast::CBlastSeqVectorFromCSeq_data::CBlastSeqVectorFromCSeq_data(const ncbi::objects::CSeq_data&, ncbi::TSeqPos)",
        "Encoding not handled in the query's Seq-data, choice",
    ),
    (
        "Cannot find CBioseq or deflines.",
        "Cannot find the Bioseq or deflines.",
    ),
    ("No body in CBlast4_request", "No body in Blast4-request"),
    (
        "No database names were passed to CSeqDB::CSeqDB().",
        "No database names were passed to the database reader.",
    ),
    (
        "Only whole or int typed seq_loc is supported for CBlastQueryVector",
        "Only whole or int typed Seq-loc is supported for a query",
    ),
    (
        "Self-reference in CSeqMap",
        "Self-reference in the sequence's segments",
    ),
    ("' to CTime", "' to a time"),
    (
        "Wrong type of request data: CBlast4_queries::e_Bioseq_set expected",
        "Wrong type of request data: Blast4-queries.bioseq-set expected",
    ),
    (
        "Wrong type of request data: CBlast4_request_body::e_Queue_search expected",
        "Wrong type of request data: Blast4-request-body.queue-search expected",
    ),
    (
        "Wrong type of results data: CBlast4_get_search_results_reply::e_alignments expected",
        "Wrong type of results data: Blast4-get-search-results-reply.alignments expected",
    ),
];

/// The label of BLAST XML's post of a query that could not be written (`Q(0/1`, sic: NCBI's
/// label is not closed).
const XML_POSTS: &[(&str, &str)] = &[(
    "Failed s_BlastXMLAddIteration Q(0/1",
    "Cannot write a query to the XML report",
)];

/// The frames of NCBI's object stack that NCBI's serial exceptions name (` Frame type=
/// eFrame<K>`, then `, Object type= <type>` or `, Member name= <member>`,
/// `report::serial::object_frame::frame_info`): each frame in words, with its type or member
/// after it (` In object Search`, ` In member query-def`); a frame without one reads ` In an
/// object`. A frame's text that starts another one comes after it (the type's and the member's
/// first, the longer kinds' first).
const OBJECT_FRAMES: &[(&str, &str)] = &[
    ("Frame type= eFrameNamed, Object type= ", "In type "),
    ("Frame type= eFrameClassMember, Member name= ", "In member "),
    ("Frame type= eFrameClass, Object type= ", "In object "),
    (
        "Frame type= eFrameChoiceVariant, Member name= ",
        "In variant ",
    ),
    ("Frame type= eFrameChoice, Object type= ", "In choice "),
    (
        "Frame type= eFrameArrayElement, Object type= ",
        "In element ",
    ),
    ("Frame type= eFrameArray, Object type= ", "In list "),
    ("Frame type= eFrameClassMember", "In a member"),
    ("Frame type= eFrameClass", "In an object"),
    ("Frame type= eFrameChoiceVariant", "In a variant"),
    ("Frame type= eFrameChoice", "In a choice"),
    ("Frame type= eFrameArrayElement", "In an element"),
    ("Frame type= eFrameArray", "In a list"),
    ("Frame type= eFrameNamed", "In a type"),
];

/// The texts of the C++ library (`what()` of its exceptions, the runtime's text before it ends
/// a program on an exception that nothing caught): the step in words, the library's other
/// words (`(which is <n>)`) kept; a string's or a list's length past the library's maximum
/// (`std::length_error`) reads `length above the maximum`.
const LIBRARY_TEXTS: &[(&str, &str)] = &[
    ("basic_ios::clear: iostream error", "output stream error"),
    (
        "terminate called after throwing an instance of 'std::__ios_failure'\n  what():  ",
        "Stopped on an error that was not caught: ",
    ),
    (
        "basic_filebuf::xsgetn error reading the file: ",
        "error reading the file: ",
    ),
    ("std::bad_alloc", "Memory allocation failed"),
    (
        "basic_string::_M_create",
        "String allocation: length above the maximum",
    ),
    (
        "basic_string::_M_replace_aux",
        "String replace: length above the maximum",
    ),
    (
        "basic_string::append: __pos (which is ",
        "String append: position (which is ",
    ),
    (
        "basic_string::replace: __pos (which is ",
        "String replace: position (which is ",
    ),
    (
        "basic_string::substr: __pos (which is ",
        "Substring: position (which is ",
    ),
    (
        ") > this->size() (which is ",
        ") > the string's length (which is ",
    ),
    (
        "vector::reserve",
        "List allocation: length above the maximum",
    ),
    (
        "vector::_M_default_append",
        "List growth: length above the maximum",
    ),
];

/// The texts of the failed checks of a database file (`SEQDB_FILE_ASSERT`: `Validation failed: `,
/// the condition in C++ and the file and line of NCBI's source) that a frozen file of NCBI's holds:
/// `Validation failed: ` and the check in words. LOSAT writes its own words for the other checks
/// where it makes the text (`seqdb::SeqDbAssert::exception`).
const FILE_CHECKS: &[(&str, &str)] = &[(
    "Validation failed: [start < end] at /home/coremake/release_build/build/PrepareRelease_Linux64-Alma_JSID_01_170042_130.14.18.128_9008__PrepareRelease_Linux64-Alma_1751374548/c++/compilers/unix/../../include/objtools/blast/seqdb_reader/impl/seqdbfile.hpp:128",
    "Validation failed: a range of bytes read from a database file is empty",
)];

/// The pairs of first bytes that start an NCBI text of [`INTERNAL_NAMES`], as bits (bit
/// `first * 256 + second`): a text whose two bytes start none is no NCBI text of the table.
const INTERNAL_NAME_STARTS: [u64; 1024] = {
    let mut starts = [0u64; 1024];
    let mut s = 0;
    while s < INTERNAL_NAMES.len() {
        let mut k = 0;
        while k < INTERNAL_NAMES[s].len() {
            let ncbi = INTERNAL_NAMES[s][k].0.as_bytes();
            assert!(ncbi.len() >= 2, "an NCBI text of two bytes or more");
            let bit = ncbi[0] as usize * 256 + ncbi[1] as usize;
            starts[bit / 64] |= 1 << (bit % 64);
            k += 1;
        }
        s += 1;
    }
    starts
};

/// The number of entries of [`INTERNAL_NAMES`].
const INTERNAL_NAME_COUNT: usize = {
    let mut count = 0;
    let mut s = 0;
    while s < INTERNAL_NAMES.len() {
        count += INTERNAL_NAMES[s].len();
        s += 1;
    }
    count
};

/// The entries of [`INTERNAL_NAMES`] as (the first two bytes of the NCBI text, `first * 256 +
/// second` as in [`INTERNAL_NAME_STARTS`]; the section; the entry in the section), in the order of
/// those two bytes and, among the entries of one pair, in the table's order: the entries that can
/// start a text are those of its two bytes, one run of this list.
static INTERNAL_NAMES_BY_PAIR: [(u16, u16, u16); INTERNAL_NAME_COUNT] = {
    let mut by_pair = [(0u16, 0u16, 0u16); INTERNAL_NAME_COUNT];
    let mut placed = 0;
    let mut s = 0;
    while s < INTERNAL_NAMES.len() {
        let mut k = 0;
        while k < INTERNAL_NAMES[s].len() {
            let ncbi = INTERNAL_NAMES[s][k].0.as_bytes();
            let pair = u16::from_be_bytes([ncbi[0], ncbi[1]]);
            assert!(s <= u16::MAX as usize && k <= u16::MAX as usize);
            // Placed after every entry of a lower or the same pair: the table's order stays
            // within a pair.
            let mut at = placed;
            while at > 0 && by_pair[at - 1].0 > pair {
                by_pair[at] = by_pair[at - 1];
                at -= 1;
            }
            by_pair[at] = (pair, s as u16, k as u16);
            placed += 1;
            k += 1;
        }
        s += 1;
    }
    by_pair
};

/// The entry of [`INTERNAL_NAMES`] whose NCBI text starts `text`: the first in the table's order.
/// [`maps`] asks at each byte of a post's line, so the bit of the text's first two bytes is read
/// here and the entries are compared only for a pair that starts one
/// ([`internal_name_of_pair`]).
#[inline]
fn internal_name(text: &[u8]) -> Option<&'static (&'static str, &'static str)> {
    let [first, second, ..] = *text else {
        return None;
    };
    let pair = u16::from_be_bytes([first, second]);
    let bit = usize::from(pair);
    if INTERNAL_NAME_STARTS[bit / 64] & (1 << (bit % 64)) == 0 {
        return None;
    }
    internal_name_of_pair(text, pair)
}

/// [`internal_name`] of a text whose first two bytes are `pair`. Only an entry of those two bytes
/// can start the text (each NCBI text has two bytes or more, [`INTERNAL_NAME_STARTS`]), so the
/// entries of that pair are compared, in the table's order ([`INTERNAL_NAMES_BY_PAIR`]), and no
/// other.
#[inline(never)]
fn internal_name_of_pair(text: &[u8], pair: u16) -> Option<&'static (&'static str, &'static str)> {
    let from = INTERNAL_NAMES_BY_PAIR.partition_point(|&(other, ..)| other < pair);
    INTERNAL_NAMES_BY_PAIR[from..]
        .iter()
        .take_while(|&&(other, ..)| other == pair)
        .map(|&(_, s, k)| &INTERNAL_NAMES[usize::from(s)][usize::from(k)])
        .find(|(ncbi, _)| text.starts_with(ncbi.as_bytes()))
}

/// The length of the name of ASN.1 (`[A-Za-z0-9-]`) or of C++ (`[A-Za-z0-9_]`) at the start of
/// `text`.
fn name_len(text: &[u8], c_plus_plus: bool) -> usize {
    let joiner = if c_plus_plus { b'_' } else { b'-' };
    text.iter()
        .take_while(|&&b| b.is_ascii_alphanumeric() || b == joiner)
        .count()
}

/// `SPrintIdentifier`: NCBI's C++ spelling of an ASN.1 type or member name, which names the class
/// and the method of a serial getter. `-` is `_`, the first letter and the one after each `.` are
/// upper-cased, and each `.` is `::C_` (the class of a member's own type: `User-field.data` is
/// `User_field::C_Data`). A name that ends in `.E` after another `.` drops the `.E` and marks the
/// last `.` before it `::C_E_` (`Blast4-request.body.E` is `Blast4_request::C_E_Body`).
// NCBI reference (598d8ae6): c++/src/serial/exception.cpp:86-118
// (`toupper` of the C locale: ASCII letters only.)
pub(crate) fn serial_identifier(name: &str) -> String {
    let bytes = name.as_bytes();
    let e_pos = if bytes.len() > 2 && name.ends_with(".E") {
        bytes[..=bytes.len() - 3].iter().rposition(|&c| c == b'.')
    } else {
        None
    };
    let size = if e_pos.is_some() {
        bytes.len() - 2
    } else {
        bytes.len()
    };
    let mut out = String::new();
    let mut capitalize = true;
    for (i, &c) in bytes[..size].iter().enumerate() {
        if c == b'.' {
            out.push_str("::C_");
            if e_pos == Some(i) {
                out.push_str("E_");
            }
            capitalize = true;
            continue;
        }
        let c = if c == b'-' { b'_' } else { c };
        let c = if capitalize {
            c.to_ascii_uppercase()
        } else {
            c
        };
        out.push(char::from(c));
        capitalize = false;
    }
    out
}

/// Rule S of the internal names (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 12): the message of
/// one of NCBI's serial getters at the start of `text`, the length it takes and LOSAT's words for
/// it. NCBI's getter `C<Type>::Get<Variant>()` of the ASN.1 type `<Module>::<Type>` (the class and
/// the method are the type and the variant in NCBI's C++ spelling, [`serial_identifier`]:
/// `CBlast4_value::GetE_value` for `Blast4-value.e-value`) leaves its name out: `C<Type>::
/// Get<Variant>(): Invalid choice selection: <Module>::<Type>.<current>` becomes `Invalid choice
/// selection: <Module>::<Type>.<current> (expected <variant>)`, and `C<Type>::Get<Member>(): Attempt
/// to get unassigned member <Module>::<Type>.<member>` becomes the text after `(): `. The type of a
/// choice may be a member's own type, whose class is nested (`CUser_field::C_Data::GetStr():
/// Invalid choice selection: NCBI-General::User-field.data.int`): its type is the shortest
/// `<Type>(.<member>)*` whose C++ spelling is the class, and the current variant follows it. The
/// type of an unassigned member is a name without `.`, as the member that follows it ends at no
/// mark that LOSAT's text keeps. A getter whose class does not spell the type (or, for a member,
/// whose method does not spell the member) is not NCBI's and stays, so LOSAT's text names NCBI's
/// again one way only (`LOSAT/tests/losat_wording.py` `ncbi_hash_form`). NCBI's text of a choice
/// names the current variant, not the one the getter expects, so the method of a choice's getter
/// is not checked: it only gives `<variant>`.
fn serial_getter(text: &[u8]) -> Option<(usize, Vec<u8>)> {
    const CHOICE: &[u8] = b"Invalid choice selection: ";
    const UNASSIGNED: &[u8] = b"Attempt to get unassigned member ";
    let rest = text.strip_prefix(b"C")?;
    // The class, then `::C_<Name>` for each class nested in it.
    let mut class_len = name_len(rest, true);
    while let Some(nested) = rest[class_len..].strip_prefix(b"::C_") {
        class_len += b"::C_".len() + name_len(nested, true);
    }
    let class = &rest[..class_len];
    let rest = rest[class.len()..].strip_prefix(b"::Get")?;
    let getter = &rest[..name_len(rest, true)];
    if !getter.first()?.is_ascii_uppercase() {
        return None;
    }
    let rest = rest[getter.len()..].strip_prefix(b"(): ")?;
    let prefix = text.len() - rest.len();
    let (sentence, after) = match rest.strip_prefix(CHOICE) {
        Some(after) => (CHOICE, after),
        None => (UNASSIGNED, rest.strip_prefix(UNASSIGNED)?),
    };
    let module = name_len(after, false);
    let after_module = after[module..].strip_prefix(b"::")?;
    if module == 0 {
        return None;
    }
    // Whether `cxx` is the C++ spelling of the ASN.1 name `name` (`[A-Za-z0-9.-]`, ASCII).
    let spells = |cxx: &[u8], name: &[u8]| {
        std::str::from_utf8(name).is_ok_and(|name| serial_identifier(name).as_bytes() == cxx)
    };
    let member_len = |text: &[u8]| {
        text.iter()
            .take_while(|b| b.is_ascii_lowercase() || b.is_ascii_digit() || **b == b'-')
            .count()
    };
    if sentence == UNASSIGNED {
        let type_len = name_len(after_module, false);
        let after_type = after_module[type_len..].strip_prefix(b".")?;
        let member = member_len(after_type);
        return (member > 0
            && spells(class, &after_module[..type_len])
            && spells(getter, &after_type[..member]))
        .then(|| (prefix, Vec::new()));
    }
    // The choice's type: the shortest `<Type>(.<member>)*` that the class spells.
    let mut type_len = 0;
    let after_type = loop {
        type_len += name_len(&after_module[type_len..], false);
        let after_type = after_module[type_len..].strip_prefix(b".")?;
        if spells(class, &after_module[..type_len]) {
            break after_type;
        }
        type_len += 1;
    };
    let current = if after_type.starts_with(b"not set") {
        b"not set".len()
    } else {
        member_len(after_type)
    };
    let end = text.len() - after_type.len() + current;
    let mut losat = text[prefix..end].to_vec();
    losat.extend_from_slice(b" (expected ");
    losat.push(getter[0].to_ascii_lowercase());
    losat.extend(
        getter[1..]
            .iter()
            .map(|&b| if b == b'_' { b'-' } else { b }),
    );
    losat.push(b')');
    Some((end, losat))
}

/// The length of the piece at the start of `rest` that a message quotes from the input and that
/// stays as it is (`quoted_piece`, `quoted_modifier`), with `out` the bytes written before it.
fn kept_piece(out: &[u8], rest: &[u8]) -> Option<usize> {
    match rest.first() {
        Some(b'B') if matches!(out.last(), None | Some(b'\n' | b' ')) => quoted_piece(rest),
        Some(b'U') => quoted_modifier(rest),
        _ => None,
    }
}

/// `text` with LOSAT's words for the NCBI texts of the table `INTERNAL_NAMES` and no other
/// rule of the module: what every writer of a message whose other words are LOSAT's writes (an
/// engine's error `NativeError::text`, a post of a report stream, of rpsbproc, of a program's
/// diagnostics, the error of a database writer). A piece that a message quotes from the input
/// stays as it is.
pub fn internal_names_text(text: &str) -> Cow<'_, str> {
    match internal_names_bytes(text.as_bytes()) {
        Cow::Borrowed(_) => Cow::Borrowed(text),
        // The table's texts are ASCII, so UTF-8 stays UTF-8.
        Cow::Owned(bytes) => Cow::Owned(String::from_utf8(bytes).expect("UTF-8 in, UTF-8 out")),
    }
}

/// An NCBI message (an exception's `GetMsg()`, a post, an error's report) that LOSAT's own
/// refusal quotes, in LOSAT's words ([`internal_names_bytes`]), as text (`from_utf8_lossy`): the
/// writer of the refusal maps the quote where it takes it, so the quote is mapped once, and the
/// refusal's other pieces (LOSAT's words, the path, id or value it names) stay as they are.
pub(crate) fn quoted_ncbi_message(message: &[u8]) -> String {
    String::from_utf8_lossy(&internal_names_bytes(message)).into_owned()
}

/// [`internal_names_text`] of bytes.
pub fn internal_names_bytes(text: &[u8]) -> Cow<'_, [u8]> {
    // Whether the first bytes at `at` rule every rule out: an NCBI text of the table starts with
    // one of its pairs of bytes, a serial getter with `C`, a quoted piece with `B` or `U`.
    let plain = |at: usize| {
        !matches!(text[at], b'B' | b'C' | b'U')
            && text.get(at + 1).is_none_or(|&second| {
                let bit = usize::from(text[at]) * 256 + usize::from(second);
                INTERNAL_NAME_STARTS[bit / 64] & (1 << (bit % 64)) == 0
            })
    };
    let plain_run = |from: usize| (from..text.len()).take_while(|&at| plain(at)).count();
    let mut i = plain_run(0);
    if i == text.len() {
        return Cow::Borrowed(text);
    }
    let mut out = Vec::with_capacity(text.len());
    out.extend_from_slice(&text[..i]);
    let mut changed = false;
    while i < text.len() {
        let rest = &text[i..];
        if let Some(kept) = kept_piece(&out, rest) {
            out.extend_from_slice(&rest[..kept]);
            i += kept;
        } else if let Some((ncbi, losat)) = internal_name(rest) {
            out.extend_from_slice(losat.as_bytes());
            i += ncbi.len();
            changed = true;
        } else if let Some((ncbi, losat)) = serial_getter(rest) {
            out.extend_from_slice(&losat);
            i += ncbi;
            changed = true;
        } else {
            let run = 1 + plain_run(i + 1);
            out.extend_from_slice(&rest[..run]);
            i += run;
        }
    }
    if changed {
        Cow::Owned(out)
    } else {
        Cow::Borrowed(text)
    }
}

/// LOSAT's text of `text`, NCBI's (the module's rules).
pub fn losat_text(text: &str) -> Cow<'_, str> {
    match losat_bytes(text.as_bytes()) {
        Cow::Borrowed(_) => Cow::Borrowed(text),
        // The rules remove or replace ASCII runs only, so UTF-8 stays UTF-8.
        Cow::Owned(bytes) => Cow::Owned(String::from_utf8(bytes).expect("UTF-8 in, UTF-8 out")),
    }
}

/// [`losat_text`] of bytes.
pub fn losat_bytes(text: &[u8]) -> Cow<'_, [u8]> {
    let footer = NCBI_USER_MANUAL_FOOTER.as_bytes();
    let header = NCBI_EXCEPTION_HEADER.as_bytes();
    let position = NCBI_POSITION.as_bytes();
    let version = NCBI_VERSION.as_bytes();
    let title = RPSBPROC_TITLE.as_bytes();
    if !maps(text) {
        return Cow::Borrowed(text);
    }
    let mut out = Vec::with_capacity(text.len());
    let mut i = 0;
    let mut changed = false;
    while i < text.len() {
        let rest = &text[i..];
        if let Some(kept) = kept_piece(&out, rest) {
            out.extend_from_slice(&rest[..kept]);
            i += kept;
            continue;
        }
        if let Some((ncbi, losat)) = internal_name(rest) {
            out.extend_from_slice(losat.as_bytes());
            i += ncbi.len();
            changed = true;
            continue;
        }
        if let Some((ncbi, losat)) = serial_getter(rest) {
            out.extend_from_slice(&losat);
            i += ncbi;
            changed = true;
            continue;
        }
        // A binary (BER) archive's `ident`: a VisibleString (tag 26) of NCBI's length, whose length
        // byte becomes LOSAT's.
        if rest.starts_with(version) && out.ends_with(&[BER_VISIBLE_STRING, version.len() as u8]) {
            out.pop();
            out.push(LOSAT_VERSION.len() as u8);
            out.extend_from_slice(LOSAT_VERSION.as_bytes());
            i += version.len();
            changed = true;
            continue;
        }
        // The first line of `-version`: NCBI's version stays, LOSAT's words follow it; a line
        // that has them already is LOSAT's.
        if rest.starts_with(version) && version_line_head(&out) {
            let after = &rest[version.len()..];
            let suffix = VERSION_LINE_SUFFIX.as_bytes();
            if after.starts_with(suffix) {
                out.extend_from_slice(&rest[..version.len() + suffix.len()]);
                i += version.len() + suffix.len();
                continue;
            }
            if after.first().is_none_or(u8::is_ascii_whitespace) {
                out.extend_from_slice(version);
                out.extend_from_slice(suffix);
                i += version.len();
                changed = true;
                continue;
            }
        }
        if rest.starts_with(version)
            && matches!(
                out.last(),
                None | Some(b'\n' | b'\t' | b'"' | b'>' | b':' | b' ')
            )
        {
            let losat = if after_program_name(&out) {
                REPORT_VERSION
            } else {
                LOSAT_VERSION
            };
            out.extend_from_slice(losat.as_bytes());
            i += version.len();
            changed = true;
            continue;
        }
        if let Some((ncbi, losat)) = ERROR_PREFIXES
            .iter()
            .find(|(ncbi, _)| matches!(rest[0], b'B' | b'I') && rest.starts_with(ncbi.as_bytes()))
        {
            out.extend_from_slice(losat.as_bytes());
            i += ncbi.len();
            changed = true;
            continue;
        }
        if let Some(banner) = rpsbproc_banner(rest) {
            out.extend_from_slice(title);
            out.push(b' ');
            out.extend_from_slice(REPORT_VERSION.as_bytes());
            i += banner;
            changed = true;
            continue;
        }
        if rest[0] == b'<' {
            if let Some(number) = xmlhelp_version(&out, rest) {
                out.extend_from_slice(b"<version>");
                out.extend_from_slice(VERSION_NUMBER.as_bytes());
                out.extend_from_slice(b"</version>");
                changed |= &rest[9..number - 10] != VERSION_NUMBER.as_bytes();
                i += number;
                continue;
            }
        }
        if rest.starts_with(footer) {
            out.extend_from_slice(USER_MANUAL_FOOTER.as_bytes());
            i += footer.len();
            changed = true;
            continue;
        }
        if rest.starts_with(header) {
            let mut j = header.len();
            while matches!(rest.get(j), Some(b' ' | b'\n')) {
                j += 1;
            }
            if j > header.len() {
                if let Some((place_len, code)) = place(&rest[j..]) {
                    // A report glued to the text before it (`Object type= BlastOutput2NCBI C++
                    // Exception:`) is set off by `: `, as a tag inside a line is; after a space
                    // (`[blastn] NCBI C++ Exception:`) nothing stands for it.
                    if out
                        .last()
                        .is_some_and(|&b| !matches!(b, b' ' | b'\n' | b':'))
                    {
                        glue(&mut out);
                    }
                    let end = j + place_len;
                    let skip = keep_code_if_empty(&mut out, &rest[end..], code);
                    i += end + skip;
                    changed = true;
                    continue;
                }
            }
        }
        if rest[0] == b'T' && out.last() == Some(&b' ') {
            if let Some((place_len, code)) = place(rest) {
                let skip = keep_code_if_empty(&mut out, &rest[place_len..], code);
                i += place_len + skip;
                changed = true;
                continue;
            }
        }
        if rest[0] == b'(' {
            if let Some((tag_len, code)) = tag(rest) {
                glue(&mut out);
                let skip = keep_code_if_empty(&mut out, &rest[tag_len..], code);
                i += tag_len + skip;
                changed = true;
                continue;
            }
        }
        if rest.starts_with(position) {
            out.extend_from_slice(POSITION.as_bytes());
            i += position.len();
            changed = true;
            continue;
        }
        out.push(rest[0]);
        i += 1;
    }
    if changed {
        Cow::Owned(out)
    } else {
        Cow::Borrowed(text)
    }
}

/// The texts that [`losat_bytes`] maps or that its rules start from: a text that holds none of
/// them is LOSAT's as it is.
const MAPPED: [&[u8]; 8] = [
    NCBI_USER_MANUAL_FOOTER.as_bytes(),
    NCBI_EXCEPTION_HEADER.as_bytes(),
    NCBI_POSITION.as_bytes(),
    b"::",
    NCBI_VERSION.as_bytes(),
    b" error:",
    RPSBPROC_TITLE.as_bytes(),
    XMLHELP_PROGRAM,
];

/// The texts of [`MAPPED`] that each byte starts, as bits (bit `k`: `MAPPED[k]`).
const MAPPED_FIRST: [u8; 256] = {
    let mut first = [0u8; 256];
    let mut i = 0;
    while i < MAPPED.len() {
        first[MAPPED[i][0] as usize] |= 1 << i;
        i += 1;
    }
    first
};

/// Whether `text` holds a text of [`MAPPED`] or an NCBI text of [`INTERNAL_NAMES`]: one pass over
/// its bytes, where a byte starts texts only those are compared (a post of many quoted bytes is
/// read once, not once per text). A serial getter's message ([`serial_getter`]) holds `::`.
fn maps(text: &[u8]) -> bool {
    text.iter().enumerate().any(|(i, &b)| {
        let mut starts = MAPPED_FIRST[b as usize];
        while starts != 0 {
            let k = starts.trailing_zeros() as usize;
            if text[i..].starts_with(MAPPED[k]) {
                return true;
            }
            starts &= starts - 1;
        }
        internal_name(&text[i..]).is_some()
    })
}

/// The member of an ASN.1 text archive that holds a message (`Blast4-error.message`).
const ARCHIVE_MESSAGE: &[u8] = b"message \"";

/// [`losat_bytes`] of a whole output (standard output, an `-out` file, or both merged), after each
/// position of a binary archive's stream is moved by [`IDENT_GROWTH`] and each write fault of an
/// error archive to LOSAT's (`archive_positions`):
/// the messages of an ASN.1 text archive (`message "..."`, which the archive writer writes in
/// LOSAT's words) are read without the ends of line that wrap them, mapped, and written again as
/// the writer writes them (`report::serial::asn_text::visible_string_line`); the VisibleStrings
/// of a binary archive that starts the output are mapped one by one and written again with their
/// lengths (`ber_archive`); the rest is mapped as text.
pub fn losat_output_bytes(output: &[u8]) -> Cow<'_, [u8]> {
    output_mapping(output, true)
}

/// [`losat_output_bytes`] without the positions of the byte posts: the mapping of a frozen stream
/// whose bytes LOSAT's run keeps at NCBI's offsets (a test that balances the longer version with a
/// shorter title before the posts).
pub fn losat_output_words(output: &[u8]) -> Cow<'_, [u8]> {
    output_mapping(output, false)
}

/// [`losat_output_bytes`] (with the `positions`) or [`losat_output_words`] of `output`.
fn output_mapping(output: &[u8], positions: bool) -> Cow<'_, [u8]> {
    let Some((mut out, end)) = ber_archive(output, positions) else {
        return moved_words(output, positions, text_archive_words);
    };
    out.extend_from_slice(&moved_words(&output[end..], positions, text_archive_words));
    Cow::Owned(out)
}

/// `words` of `text`, its positions of a binary archive's stream moved first when `positions`
/// (NCBI's words name the stream, which the mapping of an exception's place leaves out).
fn moved_words<'a>(
    text: &'a [u8],
    positions: bool,
    words: fn(&[u8]) -> Cow<'_, [u8]>,
) -> Cow<'a, [u8]> {
    match positions.then(|| archive_positions(text)).flatten() {
        Some(moved) => Cow::Owned(words(&moved).into_owned()),
        None => words(text),
    }
}

/// [`losat_bytes`] of `output` with the messages of an archive read and written again as the
/// archive writer writes them: an ASN.1 text archive's (`message "..."`) as [`losat_output_bytes`]
/// says, an XML archive's (`<Blast4-error_message>...</Blast4-error_message>`) read without its
/// entities, mapped, and written again with the writer's entities ([`xml_escaped`]).
fn text_archive_words(output: &[u8]) -> Cow<'_, [u8]> {
    if !contains(output, ARCHIVE_MESSAGE) && !contains(output, XML_MESSAGE_START) {
        return losat_bytes(output);
    }
    let mut out = Vec::with_capacity(output.len());
    let mut done = 0;
    let mut search = 0;
    loop {
        let text = find(&output[search..], ARCHIVE_MESSAGE).map(|found| search + found);
        let xml = find(&output[search..], XML_MESSAGE_START).map(|found| search + found);
        let at = match (text, xml) {
            (Some(text), Some(xml)) if xml < text => Err(xml),
            (Some(text), _) => Ok(text),
            (None, Some(xml)) => Err(xml),
            (None, None) => break,
        };
        let at = match at {
            Ok(at) => at,
            Err(at) => {
                let value_at = at + XML_MESSAGE_START.len();
                search = value_at;
                let Some(length) = find(&output[value_at..], XML_MESSAGE_END) else {
                    continue;
                };
                let end = value_at + length;
                let Some(value) = xml_unescaped(&output[value_at..end]) else {
                    continue;
                };
                search = end;
                if let Cow::Owned(mapped) = losat_bytes(&value) {
                    out.extend_from_slice(&losat_bytes(&output[done..value_at]));
                    xml_escaped(&mut out, &mapped);
                    done = end;
                }
                continue;
            }
        };
        let line_start = output[..at]
            .iter()
            .rposition(|&b| b == b'\n')
            .map_or(0, |i| i + 1);
        let quote = at + ARCHIVE_MESSAGE.len() - 1;
        search = quote + 1;
        // The member starts its line (after the indentation).
        if !output[line_start..at].iter().all(|&b| b == b' ') {
            continue;
        }
        let Some((value, end)) = asn_string(output, quote) else {
            continue;
        };
        search = end;
        let mapped = losat_bytes(&value);
        if let Cow::Owned(mapped) = mapped {
            out.extend_from_slice(&losat_bytes(&output[done..line_start]));
            out.extend_from_slice(&crate::report::serial::asn_text::visible_string_line(
                &output[line_start..quote],
                &mapped,
            ));
            done = end;
        }
    }
    if done == 0 {
        return losat_bytes(output);
    }
    out.extend_from_slice(&losat_bytes(&output[done..]));
    Cow::Owned(out)
}

/// The tags around a message of an XML archive (`Blast4-error.message`).
const XML_MESSAGE_START: &[u8] = b"<Blast4-error_message>";
const XML_MESSAGE_END: &[u8] = b"</Blast4-error_message>";

/// The entities of the XML writer's strings, each with the byte it stands for
/// (`report::serial::xml`, `write_string`); `&#x<hex>;` stands for a tab, a line feed or a
/// carriage return.
const XML_ENTITIES: [(&[u8], u8); 5] = [
    (b"&amp;", b'&'),
    (b"&lt;", b'<'),
    (b"&gt;", b'>'),
    (b"&apos;", b'\''),
    (b"&quot;", b'"'),
];

/// The text of an XML string without its entities; `None` at a `&` that starts none of them.
fn xml_unescaped(text: &[u8]) -> Option<Vec<u8>> {
    let mut out = Vec::with_capacity(text.len());
    let mut i = 0;
    while i < text.len() {
        if text[i] != b'&' {
            out.push(text[i]);
            i += 1;
            continue;
        }
        let rest = &text[i..];
        if let Some((entity, byte)) = XML_ENTITIES.iter().find(|(e, _)| rest.starts_with(e)) {
            out.push(*byte);
            i += entity.len();
            continue;
        }
        let hex = literal(rest, b"&#x")?;
        let n = rest[hex..]
            .iter()
            .take_while(|b| b.is_ascii_hexdigit())
            .count();
        let end = hex + n + literal(&rest[hex + n..], b";")?;
        out.push(u8::from_str_radix(std::str::from_utf8(&rest[hex..hex + n]).ok()?, 16).ok()?);
        i += end;
    }
    Some(out)
}

/// `value` written with the XML writer's entities ([`XML_ENTITIES`], `&#x<hex>;` for a tab, a line
/// feed or a carriage return).
fn xml_escaped(out: &mut Vec<u8>, value: &[u8]) {
    for &byte in value {
        if let Some((entity, _)) = XML_ENTITIES.iter().find(|(_, b)| *b == byte) {
            out.extend_from_slice(entity);
        } else if matches!(byte, 0x09 | 0x0a | 0x0d) {
            out.extend_from_slice(b"&#x");
            out.push(b"0123456789abcdef"[usize::from(byte & 0xf)]);
            out.push(b';');
        } else {
            out.push(byte);
        }
    }
}

/// The tag of a SEQUENCE (universal 16, constructed) and the length byte of an item of
/// indefinite length, which start every binary (BER) archive (NCBI's binary stream writes each
/// SEQUENCE, SET and CHOICE with an indefinite length).
const BER_SEQUENCE: u8 = 0x30;
const BER_INDEFINITE_LENGTH: u8 = 0x80;

/// The binary (BER) archives that start `output`, one after another (each a SEQUENCE of
/// indefinite length; the last one may be cut where a throw stopped its writing, as NCBI's
/// archive before its error archive), each of their VisibleStrings mapped by [`moved_words`] with
/// [`losat_bytes`] and written again after its tag with its new length
/// (`report::serial::asn_ber::write_length`), and the end of the last one. Every other item is
/// copied. `None` when `output` does not start with a SEQUENCE of indefinite length, an item does
/// not parse, or no string changes.
fn ber_archive(output: &[u8], positions: bool) -> Option<(Vec<u8>, usize)> {
    let mut out = Vec::with_capacity(output.len());
    let mut changed = false;
    let mut depth = 0usize;
    let mut i = 0;
    while i < output.len()
        && (depth > 0 || output[i..].starts_with(&[BER_SEQUENCE, BER_INDEFINITE_LENGTH]))
    {
        // The end of contents of an item of indefinite length.
        if output.get(i..i + 2)? == [0, 0] {
            out.extend_from_slice(&[0, 0]);
            i += 2;
            depth = depth.checked_sub(1)?;
            continue;
        }
        let start = i;
        let first = *output.get(i)?;
        i += 1;
        // A tag number above 30: its further bytes, up to the first below 0x80.
        if first & 0x1f == 0x1f {
            i += output.get(i..)?.iter().position(|&b| b < 0x80)? + 1;
        }
        let tag_end = i;
        let length_byte = *output.get(i)?;
        i += 1;
        if length_byte == BER_INDEFINITE_LENGTH {
            out.extend_from_slice(&output[start..i]);
            depth += 1;
            continue;
        }
        let length = if length_byte < 0x80 {
            usize::from(length_byte)
        } else {
            let count = usize::from(length_byte & 0x7f);
            let bytes = output.get(i..i.checked_add(count)?)?;
            i += count;
            bytes.iter().try_fold(0usize, |length, &b| {
                length.checked_mul(256)?.checked_add(usize::from(b))
            })?
        };
        let end = i.checked_add(length)?;
        let content = output.get(i..end)?;
        if first == BER_VISIBLE_STRING {
            let mapped = moved_words(content, positions, losat_bytes);
            changed |= mapped.as_ref() != content;
            out.extend_from_slice(&output[start..tag_end]);
            crate::report::serial::asn_ber::write_length(&mut out, mapped.len());
            out.extend_from_slice(&mapped);
        } else {
            out.extend_from_slice(&output[start..end]);
        }
        i = end;
    }
    changed.then_some((out, i))
}

/// `output` with each position of a binary archive's stream ([`archive_stream_position`]) moved
/// by [`IDENT_GROWTH`] and each write fault of an error archive moved to LOSAT's
/// ([`error_archive_fault`]), or `None` when it holds no such position.
fn archive_positions(output: &[u8]) -> Option<Vec<u8>> {
    let mut out = Vec::new();
    let mut done = 0;
    let mut search = 0;
    while let Some(found) = find(&output[search..], BYTE_POSITION) {
        let at = search + found;
        let number_at = at + BYTE_POSITION.len();
        search = number_at;
        let Some(n) = digits(&output[number_at..]) else {
            continue;
        };
        let Some(number) = std::str::from_utf8(&output[number_at..number_at + n])
            .ok()
            .and_then(|text| text.parse::<u64>().ok())
        else {
            continue;
        };
        let (before, after) = (&output[..at], &output[number_at + n..]);
        let moved = if archive_stream_position(before, after) {
            number + IDENT_GROWTH as u64
        } else if let Some(moved) = error_archive_fault(before, after, number) {
            moved
        } else {
            continue;
        };
        out.extend_from_slice(&output[done..number_at]);
        out.extend_from_slice(moved.to_string().as_bytes());
        done = number_at + n;
    }
    if done == 0 {
        return None;
    }
    out.extend_from_slice(&output[done..]);
    Some(out)
}

/// The value of the ASN.1 text string whose opening quote is at `quote` (its doubled quotes
/// read as one, the ends of line of its wraps left out) and the end of its closing quote.
fn asn_string(text: &[u8], quote: usize) -> Option<(Vec<u8>, usize)> {
    let mut value = Vec::new();
    let mut i = quote + 1;
    loop {
        match *text.get(i)? {
            b'"' if text.get(i + 1) == Some(&b'"') => {
                value.push(b'"');
                i += 2;
            }
            b'"' => return Some((value, i + 1)),
            b'\n' => i += 1,
            byte => {
                value.push(byte);
                i += 1;
            }
        }
    }
}

/// The BER tag of a VisibleString (universal 26), before its length byte in a binary archive.
const BER_VISIBLE_STRING: u8 = 0x1a;

/// The word before a position in a binary stream's report (`byte <n>`).
const BYTE_POSITION: &[u8] = b"byte ";

/// Whether the position `byte <n>` between `before` and `after` is one of a binary archive's
/// stream, whose `ident` comes first: in a post of a replaced char (`<trace>` naming the archive,
/// then the line `Bad char [0x<hex>] in string at byte <n>`; `report::serial::encoder::ReplacedChar`),
/// in the stream's error post (`CObjectOStream: error at byte <n>: <trace>`) or in its exception
/// (`ncbi::CObjectOStreamAsnBinary::<function>() - byte <n>: <message>  ( at <trace>)` on one
/// line), the trace naming an archive ([`names_archive`]). These are NCBI's words: the mapping
/// of an exception's place leaves the stream's name out.
fn archive_stream_position(before: &[u8], after: &[u8]) -> bool {
    if let Some(post) = before.strip_suffix(b" in string at ") {
        return archive_byte_post(post);
    }
    let Some(rest) = after.strip_prefix(b": ") else {
        return false;
    };
    let line = &rest[..rest.iter().position(|&b| b == b'\n').unwrap_or(rest.len())];
    if before.ends_with(b"CObjectOStream: error at ") {
        return names_archive(line);
    }
    let Some(function) = before.strip_suffix(b"() - ") else {
        return false;
    };
    let name = function
        .iter()
        .rev()
        .take_while(|b| b.is_ascii_alphanumeric() || **b == b'_')
        .count();
    function[..function.len() - name].ends_with(b"CObjectOStreamAsnBinary::")
        && (contains(line, b" ( at Blast4-archive") || contains(line, b" ( at Blast4-request"))
}

/// The trace of a write fault outside every object, after `CObjectOStream: error at byte <n>`:
/// NCBI's post (802.5) where `Close` of an object on a failed report stream fails again
/// (`report::ostream`, `resolve_object`).
const EMPTY_STACK_FAULT: &[u8] = b": stack is empty: write fault";

/// The line of the error lines that ends a run whose output failed (`report::archive::error_lines`),
/// one message of the error archive.
const FAILED_WRITE: &[u8] = b"BLAST failed to write output";

/// LOSAT's position of the write fault `CObjectOStream: error at byte <n>: stack is empty: write
/// fault` (between `before` and `after`) of an ASN.1 text error archive written into a failed
/// report stream (`report::archive::writer::write_error_archive`), whose fault is at the bytes of
/// the archive that its buffer had put: NCBI's archive holds NCBI's words, LOSAT's the same
/// messages in LOSAT's words ([`losat_bytes`]), each written with the archive writer's wraps, so
/// a message whose words change length moves the fault. The messages are the last posts before
/// the fault's post ([`saved_posts`]): the run of them whose archive's fault is at `n`
/// (`report::archive::writer::error_archive_pieces`, as `report::ostream` posts it). `None` when
/// the post is another, or no run of the posts puts the fault at `n`.
fn error_archive_fault(before: &[u8], after: &[u8], n: u64) -> Option<u64> {
    if !before.ends_with(b"CObjectOStream: error at ") || !after.starts_with(EMPTY_STACK_FAULT) {
        return None;
    }
    let line_start = before
        .iter()
        .rposition(|&b| b == b'\n')
        .map_or(0, |i| i + 1);
    let posts = saved_posts(&before[..line_start]);
    // The fault of the error archive of `messages`: the bytes of its buffer's first write (the
    // whole archive but the separator of a small one), at most the archive.
    let fault = |messages: &[crate::report::diag_log::Message]| {
        let (pieces, object) = crate::report::archive::writer::error_archive_pieces(
            crate::report::archive::ArchiveEncoding::Text,
            messages,
        );
        let first = pieces.first()?;
        Some(((first.size + first.leave).min(object.len())) as u64)
    };
    for count in 1..=posts.len() {
        let run = &posts[posts.len() - count..];
        let at = fault(run)?;
        if at > n {
            return None;
        }
        if at == n {
            let losat: Vec<_> = run
                .iter()
                .map(|(code, text)| (*code, losat_bytes(text).into_owned()))
                .collect();
            return fault(&losat);
        }
    }
    None
}

/// The messages of the posts of standard error `text` (whole lines), in order, as NCBI's
/// diagnostics handler saves them (`report::diag_log`): each post is one message of the severity
/// of its header, its lines (the one with a severity's header and the lines after it without one)
/// joined and sanitized (`diag_log::sanitize`); [`FAILED_WRITE`] is a message of its own.
fn saved_posts(text: &[u8]) -> Vec<crate::report::diag_log::Message> {
    let mut posts: Vec<(i32, Vec<u8>)> = Vec::new();
    for line in text.split_inclusive(|&b| b == b'\n') {
        let bare = line.strip_suffix(b"\n").unwrap_or(line);
        let header = crate::report::diag_log::severity_header(bare);
        match posts.last_mut() {
            Some((_, post)) if header.is_none() && bare != FAILED_WRITE => {
                post.extend_from_slice(line);
            }
            _ => posts.push((
                header.unwrap_or(crate::report::diag_log::ERROR),
                line.to_vec(),
            )),
        }
    }
    posts
        .into_iter()
        .map(|(code, post)| (code, crate::report::diag_log::sanitize(&post)))
        .collect()
}

/// Whether a trace starts with an archive's type (`Blast4-archive...` or `Blast4-request...`).
fn names_archive(trace: &[u8]) -> bool {
    trace.starts_with(b"Blast4-archive") || trace.starts_with(b"Blast4-request")
}

/// Whether `out` ends with `Bad char [0x<hex>]` on the line after the trace of an archive
/// (`... Blast4-archive.request.body...` or `... Blast4-request...`), whose `ident` comes first.
fn archive_byte_post(out: &[u8]) -> bool {
    let Some(line_end) = out.iter().rposition(|&b| b == b'\n') else {
        return false;
    };
    if !out[line_end + 1..].starts_with(b"Bad char [0x") {
        return false;
    }
    let trace = &out[..line_end];
    let word = trace
        .iter()
        .rev()
        .take_while(|b| b.is_ascii_alphanumeric() || matches!(b, b'.' | b'-' | b'_'))
        .count();
    names_archive(&trace[trace.len() - word..])
}

/// Whether `out` ends with a program's name in capitals and a space (`BLASTP `, `# PSITBLASTN `,
/// `Specific BLAST `): the word before the space has a capital and no small letter.
fn after_program_name(out: &[u8]) -> bool {
    let Some(before) = out.strip_suffix(b" ") else {
        return false;
    };
    let word = before
        .iter()
        .rev()
        .take_while(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'-'))
        .count();
    let word = &before[before.len() - word..];
    word.iter().any(u8::is_ascii_uppercase) && !word.iter().any(u8::is_ascii_lowercase)
}

/// Whether `out` ends with the start of the first line of `-version`, `<program>: ` at the start
/// of a line (`CVersionAPI::Print`, `ncbi_version::print`): a program's name is lower case
/// letters, digits, `_`, `-` and `.`.
fn version_line_head(out: &[u8]) -> bool {
    let Some(before) = out.strip_suffix(b": ") else {
        return false;
    };
    let line = before.rsplit(|&b| b == b'\n').next().unwrap_or(before);
    !line.is_empty()
        && line.iter().all(|&b| {
            b.is_ascii_lowercase() || b.is_ascii_digit() || matches!(b, b'_' | b'-' | b'.')
        })
}

/// The start of the program's element in `-xmlhelp` (`ncbi_xmlhelp`).
const XMLHELP_PROGRAM: &[u8] = b"<program type=\"";

/// The length of `<version>V</version>` (V digits and dots) at the start of `text` when it is
/// the version of `-xmlhelp`'s program: `out` ends with the lines `<program type="...">` and
/// `<name>...</name>` (each line feed a space in a collapsed message).
fn xmlhelp_version(out: &[u8], text: &[u8]) -> Option<usize> {
    let line_end = |text: &[u8]| matches!(text.last(), Some(b'\n' | b' '));
    if !line_end(out) {
        return None;
    }
    let before = out[..out.len() - 1].strip_suffix(b"</name>")?;
    let name = rfind(before, b"<name>")?;
    if before[name..].contains(&b'\n')
        || before[name + 1..].contains(&b'<')
        || !line_end(&before[..name])
    {
        return None;
    }
    let before = before[..name - 1].strip_suffix(b">")?;
    let program = rfind(before, XMLHELP_PROGRAM)?;
    if (program > 0 && !line_end(&before[..program]))
        || before[program + XMLHELP_PROGRAM.len()..]
            .iter()
            .any(|b| matches!(b, b'\n' | b'<' | b'>'))
    {
        return None;
    }
    let mut i = literal(text, b"<version>")?;
    let number = text[i..]
        .iter()
        .take_while(|b| b.is_ascii_digit() || **b == b'.')
        .count();
    if number == 0 {
        return None;
    }
    i += number;
    Some(i + literal(&text[i..], b"</version>")?)
}

/// The length of a byte post's line and of the piece it quotes at the start of `text`, when the
/// line (`Bad char [0x<hex>] in string at line <n>` or `byte <n>`, one or two hex digits in upper
/// case, `ReplacedChar::message`) is followed by a line end or a space (a collapsed message) and
/// the piece, the text after it up to the next line end, holds that byte: the input's bytes, which
/// stay as they are. A skipped string's post quotes no piece, and the text after it is another's
/// (it does not hold the byte), mapped as any.
fn quoted_piece(text: &[u8]) -> Option<usize> {
    let hex = text.strip_prefix(b"Bad char [0x")?;
    let close = hex.iter().take(3).position(|&b| b == b']')?;
    let digits = &hex[..close];
    if digits.is_empty()
        || !digits
            .iter()
            .all(|&b| matches!(b, b'0'..=b'9' | b'A'..=b'F'))
    {
        return None;
    }
    let byte = u8::from_str_radix(std::str::from_utf8(digits).ok()?, 16).ok()?;
    let at = hex[close..].strip_prefix(b"] in string at ")?;
    let number = at
        .strip_prefix(b"line ")
        .or_else(|| at.strip_prefix(b"byte "))?;
    let n = number.iter().take_while(|b| b.is_ascii_digit()).count();
    if n == 0 || !matches!(number.get(n), Some(b'\n' | b' ')) {
        return None;
    }
    let start = text.len() - number.len() + n + 1;
    let piece = &text[start..];
    let piece = &piece[..piece
        .iter()
        .position(|&b| b == b'\n')
        .unwrap_or(piece.len())];
    piece.contains(&byte).then_some(start + piece.len())
}

/// The texts before the gap modifier's value or name that a FASTA reader's warning quotes from a
/// gap line (`[gap-type=<value>]`, `[linkage-evidence=<value>]`, `[<name>=...]`), each followed
/// by the input's bytes up to the end of the line.
///
/// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:1230-1235
/// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:1257-1262
/// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:1270-1275
const GAP_MODIFIER_POSTS: [&[u8]; 3] = [
    b"Unknown gap-type: ",
    b"Unknown linkage-evidence: ",
    b"Unknown gap modifier name(s): ",
];

/// The length of a FASTA reader's warning that quotes a gap modifier at the start of `text`
/// (`GAP_MODIFIER_POSTS`) up to the end of its line: the quoted value or name is the input's
/// bytes, which stay as they are (wherever the line is written: after another program's progress
/// text on the same line, as makembindex's `creating <file>...`, too).
fn quoted_modifier(text: &[u8]) -> Option<usize> {
    let post = GAP_MODIFIER_POSTS
        .iter()
        .find(|post| text.starts_with(post))?;
    let rest = &text[post.len()..];
    Some(post.len() + rest.iter().position(|&b| b == b'\n').unwrap_or(rest.len()))
}

/// The length of NCBI's rpsbproc banner `<title> v0.5.1` at the start of `text`.
fn rpsbproc_banner(text: &[u8]) -> Option<usize> {
    let mut i = literal(text, RPSBPROC_TITLE.as_bytes())?;
    i += literal(&text[i..], b" v")?;
    Some(i + literal(&text[i..], NCBI_RPSBPROC_VERSION.as_bytes())?)
}

fn find(text: &[u8], needle: &[u8]) -> Option<usize> {
    text.windows(needle.len())
        .position(|window| window == needle)
}

fn rfind(text: &[u8], needle: &[u8]) -> Option<usize> {
    text.windows(needle.len())
        .rposition(|window| window == needle)
}

fn contains(text: &[u8], needle: &[u8]) -> bool {
    text.windows(needle.len()).any(|window| window == needle)
}

/// What stands for a removed report or tag after the text before it: nothing at the start, after
/// a line feed or after `:` (spaces after it kept); otherwise `: ` in place of a space before it.
fn glue(out: &mut Vec<u8>) {
    let kept = out.iter().rposition(|&b| b != b' ');
    if kept.is_some_and(|k| !matches!(out[k], b':' | b'\n')) {
        if out.last() == Some(&b' ') {
            out.pop();
        }
        out.extend_from_slice(b": ");
    }
}

/// When the message body `after` a removed tag or place is empty on its line (end of input,
/// end of line after any spaces, or the place of a further exception in a collapsed chain),
/// writes `code` to `out` (with a trailing space before a collapsed next place) and returns the
/// number of spaces in `after` to skip. Returns 0 without writing when the message is non-empty.
fn keep_code_if_empty(out: &mut Vec<u8>, after: &[u8], code: &[u8]) -> usize {
    let spaces = after.iter().take_while(|&&b| b == b' ').count();
    let trimmed = &after[spaces..];
    let next_place = trimmed.starts_with(b"T") && place(trimmed).is_some();
    if trimmed.is_empty() || trimmed[0] == b'\n' || next_place {
        if !code.is_empty() {
            out.extend_from_slice(code);
            if next_place {
                out.push(b' ');
            }
        }
        return spaces;
    }
    0
}

/// The length of the place of an exception at the start of `text`:
/// `T<thread> "<file>", line <n>: <severity>: ` and its [`tag`], with the tag's `<code>`.
fn place(text: &[u8]) -> Option<(usize, &[u8])> {
    let mut i = literal(text, b"T")?;
    i += digits(&text[i..])?;
    i += literal(&text[i..], b" \"")?;
    i += text[i..].iter().position(|&b| b == b'"' || b == b'\n')?;
    i += literal(&text[i..], b"\", line ")?;
    i += digits(&text[i..])?;
    i += literal(&text[i..], b": ")?;
    let word = text[i..]
        .iter()
        .take_while(|b| b.is_ascii_alphabetic())
        .count();
    if word == 0 {
        return None;
    }
    i += word;
    i += literal(&text[i..], b": ")?;
    let (tag_len, code) = tag(&text[i..])?;
    Some((i + tag_len, code))
}

/// The length of `(<class>::<code>) ` at the start of `text` and of the function after it
/// (`<function>() - `, or `<module>:: - ` without a function), where `<class>` is a class of
/// NCBI's exceptions, and the `<code>` slice between `::` and `)`. At the end of a line or of
/// `text` (a collapsed message with an empty body) the trailing space after `)` or `-` may be
/// absent.
fn tag(text: &[u8]) -> Option<(usize, &[u8])> {
    let mut i = literal(text, b"(")?;
    let class = text[i..]
        .iter()
        .take_while(|b| b.is_ascii_alphanumeric() || **b == b'_')
        .count();
    let name = &text[i..i + class];
    if !(name.ends_with(b"Exception")
        || SERIAL_EXCEPTION_CLASSES
            .iter()
            .any(|serial| serial.as_bytes() == name))
    {
        return None;
    }
    i += class;
    i += literal(&text[i..], b"::")?;
    let code_start = i;
    let code_len = text[i..].iter().position(|&b| b == b')' || b == b'\n')?;
    let code = &text[code_start..code_start + code_len];
    i += code_len;
    i += literal(&text[i..], b")")?;
    match text.get(i) {
        Some(b' ') => i += 1,
        None | Some(b'\n') => return Some((i, code)),
        Some(_) => return None,
    }
    let function = text[i..]
        .iter()
        .take_while(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b':' | b'~' | b'{' | b'}'))
        .count();
    if function > 0 {
        let mut f = i + function;
        if text[i..f].ends_with(b"::operator") && text[f..].starts_with(b"()") {
            f += 2;
        }
        let sep = literal(&text[f..], b"() - ").or_else(|| {
            text[i..f]
                .ends_with(b"::")
                .then(|| literal(&text[f..], b" - "))
                .flatten()
        });
        if let Some(end) = sep {
            i = f + end;
        } else if let Some(end) = literal(&text[f..], b"() -") {
            if matches!(text.get(f + end), None | Some(b'\n')) {
                i = f + end;
            }
        }
    }
    Some((i, code))
}

fn digits(text: &[u8]) -> Option<usize> {
    let count = text.iter().take_while(|b| b.is_ascii_digit()).count();
    (count > 0).then_some(count)
}

fn literal(text: &[u8], expected: &[u8]) -> Option<usize> {
    text.starts_with(expected).then_some(expected.len())
}

#[cfg(test)]
#[path = "wording_tests.rs"]
pub(crate) mod tests;
