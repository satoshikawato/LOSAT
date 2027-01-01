//! The queries of a search strategy as the FASTA text that NCBI writes and reads back: the
//! `bioseq-set` of `s_ImportQueries` written entry by entry with `CFastaOstream`, so that the
//! program reads the queries with its own FASTA reader and the command line's query options, as
//! NCBI's does (survey decision D3).
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:425-438
//! NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:3365-3371
//! NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:2727-2754
//! NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:2713-2720
//! The stream's flags are the constructor's (gaps instantiated, parts assembled, GIs enabled),
//! with a width of 70; `eAssembleParts` is a flag already set. Each entry is
//! added to a scope of its own, and its Bioseqs are written in the order of `CBioseq_CI`: depth
//! first through nested sets (probe `n_nested`, `n_nested_deep`).
//!
//! What NCBI 2.17.0 writes was read from its temporary file (`strace` of the import, probe
//! `F/f2/tools/qprobe.py` of 2026-11-20, 103 crafted query sets; the cases are the unit tests).
//! Where NCBI fails, it throws before the search and its report ends the run: the exception is
//! returned ([`RenderError::Exception`]); the file written so far is not used. What LOSAT does not
//! reproduce is refused ([`RenderError::Unsupported`]).

use std::borrow::Cow;
use std::collections::{HashMap, HashSet};
use std::convert::Infallible;
use std::io::{Seek, Write};

use crate::ncbi_exception::{NcbiException, ThrowSite};
use crate::report::defline::{bioseq_facts, generate_bioseq_defline};
use crate::report::serial::asn_types::view::V;
use crate::report::serial::asn_types::Value;
use crate::seqid::label::{bioseq_fasta, fasta};
use crate::seqid::mask_handle::{handle_fasta_is_own, handle_tree, mask_handle_key};
use crate::seqid::model::{ObjectId, ParsedSeqId};
use crate::sequence::FastaLines;

use super::request::{self, Bioseq, Walked};
use crate::objmgr::annot_index::{bioseq_set_id, SetIds};
use crate::report::serial::asn_types::table::member;
use crate::writedb::asn_defline::{
    make_asn_bioseq_title, BioseqDescrs, RefChainEnd, TitleBioseq, TitleFlags, TseFeatureIndex,
};
use crate::writedb::asn_source::{BioseqReads, QueryEntryRule};

/// Why the queries are not written.
#[derive(Debug)]
pub enum RenderError {
    /// An exception that NCBI throws while it writes the queries; NCBI's application reports it
    /// and the run ends before any search.
    Exception(NcbiException),
    /// What LOSAT does not reproduce: the part of the queries, for a message
    /// `"<part> is not supported by LOSAT's <program>"`.
    Unsupported(String),
    /// The text could not be written to its file ([`Text::file`]).
    Write(std::io::Error),
}

/// Where the FASTA text goes as it is written: held whole, for a caller that reads records from
/// the bytes (the library API and LOSAT Web), or written on to a file a block at a time (the
/// command line's temporary file), so that the import holds no copy of the sequences beside the
/// file, as the command line's `-query` holds none beside its own.
pub struct Text {
    /// The bytes not written to the file yet: all of them when there is none.
    bytes: Vec<u8>,
    file: Option<std::fs::File>,
}

/// The FASTA text written ([`Text::finish`]).
#[derive(Debug)]
pub enum Rendered {
    /// The text held whole.
    Bytes(Vec<u8>),
    /// The file of [`Text::file`], positioned at its start.
    File(std::fs::File),
}

/// The bytes that a text written to a file holds before it writes them on: with the letters
/// written [`LETTER_BLOCK`] at a time, its buffer stays below glibc's least threshold for a
/// mapping of its own (128 KiB), so that the import frees no block that would raise the
/// threshold and keep the search's later blocks on the heap.
const FILE_BLOCK: usize = 32 * 1024;

/// The letters converted or copied at a time.
const LETTER_BLOCK: usize = 16 * 1024;

impl Text {
    /// A text held whole.
    pub fn held() -> Self {
        Self {
            bytes: Vec::new(),
            file: None,
        }
    }

    /// A text written on to `file`, an empty file, a block at a time.
    pub fn file(file: std::fs::File) -> Self {
        Self {
            bytes: Vec::with_capacity(
                FILE_BLOCK + LETTER_BLOCK + LETTER_BLOCK / WIDTH as usize + 2,
            ),
            file: Some(file),
        }
    }

    fn extend(&mut self, bytes: &[u8]) -> Result<(), RenderError> {
        self.bytes.extend_from_slice(bytes);
        self.spill()
    }

    /// Room for `additional` bytes in a text held whole.
    fn reserve(&mut self, additional: usize) {
        if self.file.is_none() {
            self.bytes.reserve(additional);
        }
    }

    /// The bytes written on to the file once they fill a block.
    fn spill(&mut self) -> Result<(), RenderError> {
        if let Some(file) = &mut self.file {
            if self.bytes.len() >= FILE_BLOCK {
                file.write_all(&self.bytes).map_err(RenderError::Write)?;
                self.bytes.clear();
            }
        }
        Ok(())
    }

    /// The text written: the bytes held, or the file with the rest written to it.
    fn finish(self) -> Result<Rendered, RenderError> {
        match self.file {
            None => Ok(Rendered::Bytes(self.bytes)),
            Some(mut file) => {
                file.write_all(&self.bytes)
                    .and_then(|()| file.seek(std::io::SeekFrom::Start(0)))
                    .map_err(RenderError::Write)?;
                Ok(Rendered::File(file))
            }
        }
    }
}

/// `s_ImportQueries` of a `bioseq-set` (`set`, of type `Bioseq-set`): the FASTA text NCBI writes,
/// each entry of the set in turn, into `text`.
pub fn render_queries(set: V<'_>, mut text: Text) -> Result<Rendered, RenderError> {
    let mut stream = FastaOstream::new("query");
    for entry in set.field(member::bioseq_set::SEQ_SET).items() {
        stream.write_entry(entry, &mut text)?;
    }
    text.finish()
}

/// The width of the sequence lines (70, which `CFastaOstream`'s constructor gives `SetWidth`).
const WIDTH: u32 = 70;

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:354-367
/// The subject Bioseqs of a strategy (`s_ImportSubjects`: each Bioseq searched whole under its
/// own ids and title) as the FASTA text from which the program's `-subject` reader makes the same
/// records, its ids always read (`ReaderConfig::with_strategy_subjects`): the definition line is
/// `>`, the Bioseq's ids (`subject_ids_text`), and after a space the text of the line that NCBI's
/// reader made the Bioseq from (`own_line`) whose title is the Bioseq's, else its title as
/// `CFastaOstream` writes it; no title for a Bioseq without one, which the reports title as NCBI's.
/// A local id `Subject_N`, which NCBI's reader gives a subject in place of the defline's ids, is an
/// id like the others here; the reports know it (`BelievedIds::subject_local`). The archive of the
/// run writes the Bioseqs themselves, as the strategy holds them
/// (`archive::ArchiveRequest::subjects`), not the records read from this text. NCBI searches the
/// Bioseqs' own letters, as the program reads a subject's (`protein`): the errors of that read are
/// NCBI's (`check_setup_letters`), and letters that the reader of this text would read in another
/// way are refused (`check_subject_letters`), as are ids that it would
/// (`subject_ids_text`) and the id of one of the run's queries (`generated_query`; `queries`: see
/// there). The text goes into `text`.
pub fn render_subjects(
    bioseqs: &[V<'_>],
    protein: bool,
    queries: GeneratedQueries,
    mut text: Text,
) -> Result<Rendered, RenderError> {
    for value in bioseqs {
        let mut stream = FastaOstream::new("subject");
        let bioseq = Bioseq::of(*value);
        let inst = InstReads::of(bioseq);
        let role = stream.role;
        // What the walk of the descriptors for the title read, from which the subject's own line
        // is read below (`own_line`).
        let mut descriptors = TitleDescriptors::default();
        let sequence = stream.write_title(bioseq, inst, |ids| {
            let (title, read) = subject_title(bioseq, ids, inst.inst, role)?;
            descriptors = read;
            Ok(title)
        })?;
        // The letters' errors come before the refusals of the ids, as when the ids were read from
        // the whole record.
        check_setup_letters(bioseq, bioseq, protein)?;
        check_subject_letters(
            &sequence_map(sequence.inst, sequence.length)?,
            sequence.length,
            protein,
        )?;
        let ids: Vec<ParsedSeqId> = bioseq.ids().cloned().collect();
        text.extend(b">")?;
        text.extend(&subject_ids_text(&ids, protein)?)?;
        if let Some(id) = ids.iter().find(|id| queries.have(id)) {
            return Err(RenderError::Unsupported(format!(
                "a subject Bioseq of the Seq-id {}, which NCBI BLAST+ gives a query of the run,",
                fasta_string(id)
            )));
        }
        let own = descriptors
            .fasta_reader
            .and_then(request::fasta_reader_defline)
            .and_then(|stored| own_line(stored, descriptors.title));
        let title = match &own {
            Some(own) => own.text(),
            None if descriptors.title.is_none() => b"",
            None => stream.title(),
        };
        if !title.is_empty() {
            text.extend(b" ")?;
            text.extend(title)?;
        }
        text.extend(b"\n")?;
        sequence.write(&mut text)?;
    }
    text.finish()
}

/// The queries of a run whose ids NCBI's reader generates (`lcl|Query_N`, N from 1: a run without
/// `-parse_deflines`), which its scope holds beside the subject Bioseqs of a strategy.
#[derive(Clone, Copy, Debug)]
pub enum GeneratedQueries {
    /// None: `-parse_deflines` reads the queries' own ids, which the `-subject` reader's scope
    /// compares with the subjects' (`seqid::id_scope::IdScope`).
    None,
    /// The strategy's queries, this many.
    Count(usize),
    /// Queries that the import does not read (`-query` of the command line).
    Unknown,
}

impl GeneratedQueries {
    /// Whether the id of one of the queries is `id`, as Seq-id handles compare local ids (without
    /// case). NCBI BLAST+ 2.17.0 then shows the query's title for the subject.
    fn have(self, id: &ParsedSeqId) -> bool {
        let count = match self {
            GeneratedQueries::None => return false,
            GeneratedQueries::Count(count) => count,
            GeneratedQueries::Unknown => usize::MAX,
        };
        let ParsedSeqId::Local(ObjectId::Str(name)) = id else {
            return false;
        };
        let Some((prefix, number)) = name.split_at_checked(b"Query_".len()) else {
            return false;
        };
        prefix.eq_ignore_ascii_case(b"Query_")
            && !number.starts_with(b"0")
            && number.iter().all(u8::is_ascii_digit)
            && std::str::from_utf8(number)
                .ok()
                .and_then(|number| number.parse::<usize>().ok())
                .is_some_and(|number| (1..=count).contains(&number))
    }
}

/// The ids `ids` of a subject Bioseq as the first word of its definition line (each as
/// `CSeq_id::AsFastaString`, with a `|` between), from which the program's `-subject` reader,
/// of proteins (`protein`) or nucleotides, makes the same ids (`parse_believed_defline`, which reads
/// them here). Ids that it would read in another way are refused: a local id with a space, a `|` or
/// the form of a range, a local string id of digits (read as a number), an id with an empty part.
/// NCBI's reader makes none of them, so no file that NCBI BLAST+ or LOSAT wrote holds one.
fn subject_ids_text(ids: &[ParsedSeqId], protein: bool) -> Result<Vec<u8>, RenderError> {
    use crate::blastinput::fasta_reader::believed::parse_believed_defline;
    let mut line = vec![b'>'];
    for (at, id) in ids.iter().enumerate() {
        if at > 0 && line.last() != Some(&b'|') {
            line.push(b'|');
        }
        fasta(id, &mut line);
    }
    let same = parse_believed_defline(&line, protein, "", 0, &mut |_| {}).is_ok_and(|read| {
        read.range.is_none() && read.ids == ids && read.title_search == line.len()
    });
    line.remove(0);
    if same {
        Ok(line)
    } else {
        Err(RenderError::Unsupported(format!(
            "a subject Bioseq of the Seq-id {}, which a FASTA definition line gives as another id,",
            String::from_utf8_lossy(&line)
        )))
    }
}

/// The FASTA text of `id` (`CSeq_id::AsFastaString`).
fn fasta_string(id: &ParsedSeqId) -> String {
    let mut text = Vec::new();
    fasta(id, &mut text);
    String::from_utf8_lossy(&text).into_owned()
}

/// The number of Bioseqs of a `bioseq-set` of queries (`set`): NCBI's reader generates the ids
/// `Query_1` to `Query_<number>` for them.
pub fn query_count(set: V<'_>) -> usize {
    bioseq_count(set.field(member::bioseq_set::SEQ_SET).items())
}

/// The number of Bioseqs of `entries`.
fn bioseq_count<'a>(entries: impl Iterator<Item = V<'a>>) -> usize {
    let mut count = 0usize;
    let Ok(()) = request::walk_entries(entries, |entry, _| {
        count += usize::from(matches!(entry, Walked::Seq(_)));
        Ok::<(), Infallible>(())
    });
    count
}

/// The line that NCBI's FASTA reader made a Bioseq from (`own_line`), and where in it the text
/// whose title is the Bioseq's starts: after the `>` (a reader without the ids, `fNoParseID`), or
/// after the first word (a reader of the ids, `-parse_deflines`).
struct OwnLine<'a> {
    line: Cow<'a, [u8]>,
    title_at: usize,
}

impl OwnLine<'_> {
    /// The line from where the text whose title is the Bioseq's starts.
    fn text(&self) -> &[u8] {
        &self.line[self.title_at..]
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:597-603
// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta_reader_utils.cpp:175-216
/// The definition line that NCBI's FASTA reader made a Bioseq from: its `DefLine` (`stored`, of its
/// first `CFastaReader` user object, `request::fasta_reader_defline`), which the reader keeps as
/// `NStr::PrintableString` writes it, read back with `NStr::ParseEscapes` (borrowed where it holds
/// no escape, `ncbi_str::parse_escapes_borrowed`), where that gives the stored text again and the
/// line's title is the Bioseq's (`title`, its first `title` descriptor), as a reader reads it
/// without the ids (`reader::plain_title`) or with them, after the first word
/// (`reader::title_from`), trimmed as the record's title is. `None` for a line that LOSAT's reader
/// would not read as one definition line (not `>` first, `>?` first, or a line end or NUL in it).
/// `PrintableString` escapes every byte outside 0x20..=0x7e, so a line that it leaves as it is
/// holds no line end or NUL: only a line that it changes is searched for one (LOSAT's speed
/// only).
fn own_line<'a>(stored: &'a [u8], title: Option<&[u8]>) -> Option<OwnLine<'a>> {
    use crate::blastinput::fasta_reader::{believed::first_word, reader};
    use crate::utils::byte_search::find_first;
    let line = crate::ncbi_str::parse_escapes_borrowed(stored).ok()?;
    if line.first() != Some(&b'>') || line.starts_with(b">?") {
        return None;
    }
    let printable = crate::ncbi_str::printable_string(&line);
    // An OR of equalities, which the search takes a block at a time in a line of 48 bytes or more
    // (rustc 1.92; a line of 16 is tested byte by byte, about 12 instructions a byte: callgrind of
    // the import of a subject whose DefLine holds a tab); `matches!` of the three bytes is a bit
    // test, taken a byte at a time below 64 bytes.
    let line_end = |byte: u8| (byte == b'\n') | (byte == b'\r') | (byte == 0);
    if *printable != *stored
        || (matches!(printable, Cow::Owned(_)) && find_first(&line, line_end).is_some())
    {
        return None;
    }
    fn trimmed(text: Option<&[u8]>) -> &[u8] {
        text.map_or(&[][..], crate::ncbi_str::truncate_spaces)
    }
    let title = title.unwrap_or_default();
    let title_at = if trimmed(reader::plain_title(&line)) == title {
        1
    } else {
        let (_, end) = first_word(&line)?;
        (trimmed(reader::title_from(&line, end)) == title).then_some(end)?
    };
    Some(OwnLine { line, title_at })
}

/// `CFastaOstream` with the constructor's flags: the definition line being written, and
/// `m_PreviousWholeIds`, the handles of the ids written so far; with the part of the strategy
/// whose Bioseqs it writes, which LOSAT's refusals of a Bioseq name.
struct FastaOstream {
    /// The definition line of the Bioseq being written ([`FastaOstream::write_title`]).
    line: Vec<u8>,
    /// Where the title starts in `line`, with the space before it ([`FastaOstream::title`]).
    title_at: usize,
    /// The keys of the `CSeq_id_Handle`s of the ids written ([`mask_handle_key`]).
    previous_whole_ids: HashSet<Vec<u8>>,
    /// `query` (the query set, [`render_queries`]) or `subject` (the subject Bioseqs,
    /// [`render_subjects`]).
    role: &'static str,
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:2933-2944
/// The throw of a Seq-id written twice (`n_dup`: `Duplicate Seq-id lcl|Query_1 in FASTA output`).
const DUPLICATE_SEQ_ID: ThrowSite = ThrowSite {
    file: "src/objmgr/util/sequence.cpp",
    line: 2939,
    kind: "CObjmgrUtilException::eBadLocation",
    function: Some("ncbi::objects::CFastaOstream::x_WriteSeqIds"),
};

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:732
/// `CSeq_inst::GetLength()` of a Bioseq without `length` (`CSerialObject::ThrowUnassigned`; the
/// report names no function): the title's `GetInst_Length` reads it before
/// the sequence is written (`n_len_none`, `n_virtual0`).
const UNASSIGNED_LENGTH: ThrowSite = ThrowSite {
    file: "src/serial/serialobject.cpp",
    line: 306,
    kind: "CUnassignedMember::eGet",
    function: None,
};

// NCBI reference (598d8ae6): c++/src/objmgr/seq_vector_ci.cpp:543-549
/// The throw of a Seq-data that `CSeqVector` does not convert to the letters of FASTA (`n_8na`:
/// `Incompatible sequence codings: 5 -> 1`).
const INCOMPATIBLE_CODINGS: ThrowSite = ThrowSite {
    file: "src/objmgr/seq_vector_ci.cpp",
    line: 548,
    kind: "CSeqVectorException::eCodingError",
    function: Some("ncbi::objects::CSeqVector_CI::x_FillCache"),
};

// NCBI reference (598d8ae6): c++/src/objmgr/seq_vector_ci.cpp:58-61
/// The throw of a read past the end of a Seq-data (`n_len_long`: `reference out of range of
/// Seq-inst data: 6`).
const OUT_OF_RANGE: ThrowSite = ThrowSite {
    file: "src/objmgr/seq_vector_ci.cpp",
    line: 60,
    kind: "CSeqVectorException::eOutOfRange",
    function: Some("ncbi::objects::ThrowOutOfRangeSeq_inst"),
};

impl FastaOstream {
    /// A stream of no ids written yet, of the Bioseqs of `role`.
    fn new(role: &'static str) -> Self {
        Self {
            line: Vec::new(),
            title_at: 0,
            previous_whole_ids: HashSet::new(),
            role,
        }
    }

    /// `Write(entry)`: the entry's Bioseqs in the order of `CBioseq_CI`, from the one walk of the
    /// entry (`entry_bioseqs`: the attach of the entry to its scope, the Bioseqs, what their titles
    /// read of them and whether the entry takes makeblastdb's feature index).
    fn write_entry(&mut self, entry: V<'_>, text: &mut Text) -> Result<(), RenderError> {
        let (queries, rule) = entry_bioseqs(entry, self.role)?;
        let index = rule.index(entry.value).map_err(|_| {
            RenderError::Unsupported("a query entry that LOSAT's makeblastdb refuses".into())
        })?;
        for (at, query) in queries.iter().enumerate() {
            let inst = InstReads::of_reads(&query.reads);
            let sequence = self.write_title(query.bioseq, inst, |ids| {
                query_title(&queries, at, index.as_deref(), ids)
            })?;
            text.extend(&self.line)?;
            sequence.write(text)?;
        }
        Ok(())
    }

    /// `Write(handle)` up to `WriteSequence`: `WriteTitle` (the ids, the title that `title` makes
    /// of the ids) of the Bioseq `bioseq`, whose `inst` is read as `inst` says, as the
    /// definition line (`line`), and the sequence to write after it.
    fn write_title<'a>(
        &mut self,
        bioseq: Bioseq<'a>,
        inst: InstReads<'a>,
        title: impl FnOnce(&[ParsedSeqId]) -> Result<Vec<u8>, RenderError>,
    ) -> Result<Sequence<'a>, RenderError> {
        self.line.clear();
        let ids: Vec<ParsedSeqId> = bioseq.ids().cloned().collect();
        let InstReads {
            inst,
            protein,
            length,
        } = inst;
        self.write_seq_ids(bioseq, &ids, protein)?;
        let Some(length) = length else {
            return Err(RenderError::Exception(NcbiException::new(
                UNASSIGNED_LENGTH,
                "CSeq_inst::GetLength(): Attempt to get unassigned member NCBI-Sequence::Seq-inst.length",
            )));
        };
        // The reader reads a `TSeqPos` without a sign.
        let length = u32::try_from(length).expect("a Seq-inst length of 32 bits");
        let title = title(&ids)?;
        self.write_seq_title(title);
        Ok(Sequence {
            inst,
            length,
            protein,
        })
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:2946-2957
    /// `x_WriteSeqIds` without a location: the check for ids written before, `>`, then the
    /// original id of a Bioseq of local ids (`lcl|<id>`), else its ids as `x_WriteAsFasta` writes
    /// them with `fEnableGI` (`bioseq_fasta`: the GI, then the best id for FASTA, which is the
    /// same text whether or not the stream hides a prefix, as `fEnableGI` keeps them all).
    fn write_seq_ids(
        &mut self,
        bioseq: Bioseq<'_>,
        ids: &[ParsedSeqId],
        protein: bool,
    ) -> Result<(), RenderError> {
        for id in ids {
            let key = handle_key(id, self.role)?;
            if let Some(key) = key {
                if !self.previous_whole_ids.insert(key) {
                    let mut text = Vec::new();
                    fasta(id, &mut text);
                    return Err(RenderError::Exception(NcbiException::new(
                        DUPLICATE_SEQ_ID,
                        format!(
                            "Duplicate Seq-id {} in FASTA output",
                            String::from_utf8_lossy(&text)
                        ),
                    )));
                }
            }
        }
        self.line.push(b'>');
        match original_id(bioseq, ids) {
            Some(id) => {
                self.line.extend_from_slice(b"lcl|");
                self.line.extend_from_slice(id);
            }
            None => bioseq_fasta(ids, protein, &mut self.line),
        }
        self.title_at = self.line.len();
        Ok(())
    }

    /// The title of the definition line written, without the space before it and the line end.
    fn title(&self) -> &[u8] {
        let title = &self.line[self.title_at..];
        let title = title.strip_prefix(b" ").unwrap_or(title);
        title.strip_suffix(b"\n").unwrap_or(title)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:3000-3019
    /// `x_WriteSeqTitle` of the generated title ([`query_title`]): each `>` written as `_`,
    /// after a space unless it starts with one; then the line end.
    fn write_seq_title(&mut self, mut safe_title: Vec<u8>) {
        for byte in &mut safe_title {
            if *byte == b'>' {
                *byte = b'_';
            }
        }
        if let Some(&first) = safe_title.first() {
            if first != b' ' {
                self.line.push(b' ');
            }
            self.line.extend_from_slice(&safe_title);
        }
        self.line.push(b'\n');
    }
}

/// What [`FastaOstream::write_title`] reads of a Bioseq's `inst`: the `inst`, whether its molecule
/// is `aa` ([`MOL_AA`]) and its length, when set.
#[derive(Clone, Copy)]
struct InstReads<'a> {
    inst: V<'a>,
    protein: bool,
    length: Option<i64>,
}

impl<'a> InstReads<'a> {
    /// Read of the Bioseq `bioseq` (a subject's, [`render_subjects`]).
    fn of(bioseq: Bioseq<'a>) -> Self {
        InstReads {
            inst: bioseq.value().field(member::bioseq::INST),
            protein: bioseq.molecule() == MOL_AA,
            length: bioseq.length(),
        }
    }

    /// Taken from what the titles read of a query Bioseq in the walk of its entry
    /// (`QueryBioseq::reads`): its molecule is `aa` where its shape is a protein's.
    fn of_reads(reads: &BioseqReads<'a>) -> Self {
        InstReads {
            inst: V::new(member::bioseq::INST.ty, reads.inst),
            protein: reads.shape.is_aa,
            length: reads.length,
        }
    }
}

/// `Seq-inst.mol` `aa` (`CSeqVector::IsProtein`, `CDeflineGenerator`'s `m_IsAA`, `x_GetBestId`'s
/// choice of `FastaAARank`); every other molecule, `not-set` and `other` included, is written as a
/// nucleotide (probes `n_mol_*`).
pub(crate) const MOL_AA: i64 = 3;

/// The key of the `CSeq_id_Handle` of `id` (`None`: a handle of its own, equal to no other), or
/// the refusal of a `giim` id of a `role` Bioseq, whose handle depends on the ids made before it.
fn handle_key(id: &ParsedSeqId, role: &str) -> Result<Option<Vec<u8>>, RenderError> {
    mask_handle_key(id).map_err(|_| RenderError::Unsupported(format!("a giim Seq-id of a {role}")))
}

/// A query Bioseq of an entry, what its title and definition line read of it (`reads`: its
/// descriptors, `inst`, shape and length) and the descriptors of the sets above it in the entry,
/// innermost first: the parents through which `CSeqdesc_CI` reads descriptors after the Bioseq's
/// own.
struct QueryBioseq<'a> {
    bioseq: Bioseq<'a>,
    reads: BioseqReads<'a>,
    parents: Vec<&'a [Value]>,
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:431-433
// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:3365-3370
// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:1410
// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:1977
// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:2055
/// The Bioseqs of an entry in the order of `CBioseq_CI` (`request::walk_entries`, the request's
/// model's walk: `n_nested`, `n_nested_deep`), each with what its title reads of it and its
/// parents, and whether the entry takes makeblastdb's feature index (`QueryEntryRule`), all read in
/// one walk of the entry, after a walk that only counts its Bioseqs. The walk is the order in which
/// `AddTopLevelSeqEntry` attaches the entry (a set's id before its entries): NCBI's exception of a
/// Bioseq-set id that a set before it has (`annot_index::SetIds`; `D58.sid__*` rows) or of a
/// Seq-id that a Bioseq before it has ([`check_entry_ids`]), whichever comes first. Each element
/// of the queries set is added as a top-level entry of its own, so the queries set is no parent
/// (its descriptors reach no title: the `d58t_*` rows; its id is attached nowhere), and every set
/// of the entry is (`d58_*`, `x_two_levels`). Annotations, of a set or a Bioseq, are refused: the
/// generator names a Bioseq without a title from the features of its entry (a BioSource or
/// Prot-ref feature, the CDS of a protein), which the import does not model. The refusals of
/// [`check_entry_ids`] name the `role` of the stream that writes the entry (`FastaOstream::role`).
fn entry_bioseqs<'a>(
    entry: V<'a>,
    role: &str,
) -> Result<(Vec<QueryBioseq<'a>>, QueryEntryRule), RenderError> {
    // The Bioseqs are held in one block of their number: none grown and copied as they are read,
    // none larger than they need.
    let mut queries = Vec::with_capacity(bioseq_count(std::iter::once(entry)));
    let mut rule = QueryEntryRule::default();
    let mut set_ids = SetIds::default();
    // The descriptors of the sets above the entry walked, outermost first.
    let mut parents: Vec<&[Value]> = Vec::new();
    request::walk_entries(std::iter::once(entry), |entry, depth| {
        parents.truncate(depth);
        match entry {
            Walked::Seq(bioseq) => {
                if bioseq.get(member::bioseq::ANNOT).is_some() {
                    return Err(RenderError::Unsupported(
                        "a query Bioseq with annotations".into(),
                    ));
                }
                queries.push(QueryBioseq {
                    bioseq: Bioseq::of(bioseq),
                    reads: rule.bioseq(bioseq.value, depth),
                    parents: parents.iter().rev().copied().collect(),
                });
            }
            Walked::Set(set) => {
                if set.get(member::bioseq_set::ANNOT).is_some() {
                    return Err(RenderError::Unsupported(
                        "a nested Bioseq-set with annotations in the queries".into(),
                    ));
                }
                if let Some(id) = bioseq_set_id(set) {
                    if let Err(repeated) = set_ids.attach(id) {
                        // The Bioseqs attached before the set.
                        check_entry_ids(queries.iter().map(|query| query.bioseq), role)?;
                        return Err(RenderError::Exception(repeated));
                    }
                }
                rule.set(set.value, depth);
                parents.push(descriptors(set.get(member::bioseq_set::DESCR)));
            }
        }
        Ok(())
    })?;
    check_entry_ids(queries.iter().map(|query| query.bioseq), role)?;
    Ok((queries, rule))
}

/// The descriptors of a `descr` as read (none without one).
fn descriptors(descr: Option<V<'_>>) -> &[Value] {
    match descr.map(|descr| descr.value) {
        Some(Value::List(values)) => values,
        _ => &[],
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/tse_info.cpp:891-904
// NCBI reference (598d8ae6): c++/src/objmgr/bioseq_info.cpp:1221-1230
/// The throw of an id that two Bioseqs of one entry carry, or one twice (`n_dup_in_one`,
/// `d_set_dup`).
const DUPLICATE_BIOSEQ_ID: ThrowSite = ThrowSite {
    file: "src/objmgr/tse_info.cpp",
    line: 901,
    kind: "CObjMgrException::eAddDataError",
    function: Some("ncbi::objects::CTSE_Info::x_SetBioseqIds"),
};

/// `AddTopLevelSeqEntry` of the entry's Bioseqs `bioseqs` (all of them, or those attached before a
/// Bioseq-set id that throws, [`entry_bioseqs`]): their ids are indexed in order by their handles,
/// and an id already indexed throws, its message spelling each id as its handle's `AsString()`. That is
/// the id's own FASTA text where [`handle_fasta_is_own`] says so (`d_set_dup`: `lcl|query_2` after
/// `lcl|Query_2`); elsewhere it can come from an id of another entry: refused. The ids are read
/// from the entry's Bioseqs as they are checked. The refusals name the `role` of the Bioseqs.
fn check_entry_ids<'a>(
    bioseqs: impl Iterator<Item = Bioseq<'a>> + Clone,
    role: &str,
) -> Result<(), RenderError> {
    let mut seen: HashMap<Vec<u8>, usize> = HashMap::new();
    for (index, bioseq) in bioseqs.clone().enumerate() {
        for id in bioseq.ids() {
            let Some(key) = handle_key(id, role)? else {
                continue;
            };
            let Some(&first) = seen.get(&key) else {
                seen.insert(key, index);
                continue;
            };
            let first = (bioseqs.clone().nth(first)).expect("a Bioseq read before");
            if !first.ids().chain(bioseq.ids()).all(handle_fasta_is_own) {
                return Err(RenderError::Unsupported(
                    "the same Seq-id twice in one entry of the queries, spelled by another entry's id"
                        .into(),
                ));
            }
            let mut text = Vec::new();
            fasta(id, &mut text);
            return Err(RenderError::Exception(NcbiException::new(
                DUPLICATE_BIOSEQ_ID,
                format!(
                    "duplicate Bioseq id {} present in\n  seq1: {}\n  seq2: {}",
                    String::from_utf8_lossy(&text),
                    id_string(first.ids()),
                    id_string(bioseq.ids())
                ),
            )));
        }
    }
    Ok(())
}

/// [`check_entry_ids`] of a Bioseq that is an entry of its own (a `role` Bioseq of an archive's
/// request): NCBI's exception where two of its ids have one handle. A `giim` id, whose handle
/// depends on the ids made before it, leaves it unchecked.
pub(crate) fn check_bioseq_ids(bioseq: Bioseq<'_>, role: &str) -> Result<(), RenderError> {
    // Ids of different trees never have one handle.
    let mut trees = 0u32;
    let tree_repeats = bioseq.ids().any(|id| {
        let tree = 1 << handle_tree(id);
        let held = trees & tree != 0;
        trees |= tree;
        held
    });
    if !tree_repeats || !bioseq.ids().all(|id| mask_handle_key(id).is_ok()) {
        return Ok(());
    }
    check_entry_ids(std::iter::once(bioseq), role)
}

/// `CBioseq_Info::IdString` of ids whose handles spell them as they are.
fn id_string<'a>(ids: impl Iterator<Item = &'a ParsedSeqId>) -> String {
    let mut text = Vec::new();
    for (n, id) in ids.enumerate() {
        if n > 0 {
            text.extend_from_slice(b" | ");
        }
        fasta(id, &mut text);
    }
    String::from_utf8_lossy(&text).into_owned()
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:2757-2810
/// The original id that `x_WriteSeqIds` writes as `lcl|<id>`: that of the first `OriginalID` (or
/// `OrginalID`) user object with a `LocalId` string field, for a Bioseq whose ids are all local or
/// of the general databases TMSMART, BankIt and NCBIFILE (probes `n_orig_*`); none when it is
/// blank (`NStr::IsBlank`: white space only).
fn original_id<'a>(bioseq: Bioseq<'a>, ids: &[ParsedSeqId]) -> Option<&'a [u8]> {
    let should_use = ids.iter().all(|id| match id {
        ParsedSeqId::Local(_) => true,
        ParsedSeqId::General(dbtag) => [&b"TMSMART"[..], b"BankIt", b"NCBIFILE"]
            .iter()
            .any(|db| dbtag.db.eq_ignore_ascii_case(db)),
        _ => false,
    });
    if !should_use {
        return None;
    }
    let found = bioseq
        .descriptors()
        .filter_map(|(variant, user)| (variant == "user").then_some(user))
        .filter(|user| {
            matches!(user.field(member::user_object::TYPE).choice(), ("str", kind)
                if is_original_id_type(kind.str()))
        })
        .find_map(|user| {
            user.field(member::user_object::DATA)
                .items()
                .find_map(|field| {
                    match (
                        field.field(member::user_field::LABEL).choice(),
                        field.field(member::user_field::DATA).choice(),
                    ) {
                        (("str", label), ("str", text))
                            if label.str().eq_ignore_ascii_case(b"LocalId") =>
                        {
                            Some(text.str())
                        }
                        _ => None,
                    }
                })
        })?;
    // `NStr::IsBlank`: `isspace` of every byte, in the C locale.
    (!found
        .iter()
        .all(|&byte| matches!(byte, b' ' | b'\t' | b'\n' | 0x0B | 0x0C | b'\r')))
    .then_some(found)
}

/// Whether a user object's type is that of an original id (`OrginalID`, `OriginalID`, any case).
fn is_original_id_type(kind: &[u8]) -> bool {
    kind.eq_ignore_ascii_case(b"OriginalID") || kind.eq_ignore_ascii_case(b"OrginalID")
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:2975-2997
// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:612-1434
// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3928-4107
/// `GenerateDefline` with `fFastaFormat` (`x_GetTitleFlags`) of query `at` of an entry's
/// `queries` (`entry_bioseqs`: its descriptors, `inst` and shape as its entry's walk read them),
/// its ids `ids`: makeblastdb's title of the Bioseq in its entry (`make_asn_bioseq_title`),
/// with the TSE feature index that makeblastdb builds for the entry (`index`,
/// `QueryEntryRule::index`: the gaps of a delta query's map for the HTGS and UNORDERED suffixes,
/// the `ref` chain) and the descriptors of the Bioseq, of its parents and of the Bioseqs of its
/// entry that its reference chain reaches
/// (`TseFeatureIndex::ref_chain`), without features (`entry_bioseqs` refuses annotations).
/// Refused, as not modelled without features: the title that `CAutoDef` makes, where the
/// generator runs it (`MadeAsnTitle::autodef`: a nucleotide query with an `AutodefOptions` user
/// object and no title that is neither TLS nor NZ; where the entry has no index, every query has
/// a title or no Bioseq or set of the entry has such an object, `QueryEntryRule`), and the
/// titles the generator makes for segmented and map Bioseqs without one
/// (`x_SetTitleFromSegSeq`, `x_SetTitleFromMap`); a reference chain that comes back to a Bioseq
/// (NCBI's descriptor iterator never ends). The generator's reading past
/// the end of a title of punctuation is approved exception 2 of PD-LOSAT-NCBI-DEFECTS
/// (`report::defline`).
fn query_title(
    queries: &[QueryBioseq<'_>],
    at: usize,
    index: Option<&TseFeatureIndex>,
    ids: &[ParsedSeqId],
) -> Result<Vec<u8>, RenderError> {
    let query = &queries[at];
    if let Some(Err(RefChainEnd::Cycle)) = index.map(|index| index.ref_chain(at)) {
        // NCBI reference (598d8ae6): c++/src/objmgr/seqdesc_ci.cpp:258-283
        return Err(RenderError::Unsupported(
            "a query Bioseq whose chain of references comes back to a Bioseq".into(),
        ));
    }
    // The index's Bioseqs are the entry's queries, in the same order (`QueryEntryRule::index`).
    let refs = |next: usize| BioseqDescrs {
        own: queries[next].reads.descr,
        sets: queries[next].parents.clone(),
    };
    // The import does not write the accession guide's warnings (`posts`).
    let mut quiet = |_: &[u8]| {};
    let made = make_asn_bioseq_title(
        at,
        &TitleBioseq {
            ids,
            bio_descr: query.reads.descr,
            ancestors: &query.parents,
            inst: query.reads.inst,
            shape: query.reads.shape,
            refs: &refs,
            flags: TitleFlags {
                leave_prefix_suffix: false,
                fasta_format: true,
            },
        },
        index,
        &mut quiet,
    )
    .map_err(|_| {
        RenderError::Unsupported("a query title that LOSAT's makeblastdb does not make".into())
    })?;
    if made.autodef {
        // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3974-3991
        return Err(RenderError::Unsupported(
            "a query title made from an AutodefOptions user object".into(),
        ));
    }
    if !made.titled && matches!(i64::from(query.reads.shape.repr), REPR_SEG | REPR_MAP) {
        // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:4022-4028
        return Err(RenderError::Unsupported(
            "a segmented or map query Bioseq without a title".into(),
        ));
    }
    if !made.alternatives.is_empty() {
        return Err(RenderError::Unsupported(
            "a query title that changes with the order of Seq-id handles in memory".into(),
        ));
    }
    made.defline
        .map(|(text, _)| text)
        // A title is a VisibleString (the reader keeps 0x20 to 0x7E), whose encoding
        // `NStr::HtmlDecode` always tells.
        .map_err(|()| {
            RenderError::Unsupported("a query title whose encoding NCBI cannot tell".into())
        })
}

/// The title of a subject Bioseq in its FASTA text ([`render_subjects`]): `GenerateDefline` of
/// its first title (a title generated where there is none) and its Seq-ids, after the refusal of
/// the descriptors that `title_descriptor` refuses and of a segmented or map Bioseq without a
/// title. NCBI adds the subjects to a scope without writing them (`s_ImportSubjects`); the
/// queries' rule is [`query_title`]. The refusals name the `role` of the stream that writes the
/// Bioseq (`FastaOstream::role`, `subject`). The generator's reading past the end of a title of
/// punctuation is approved exception 2 of PD-LOSAT-NCBI-DEFECTS (`report::defline`). With the
/// title, what the walk of the descriptors read ([`TitleDescriptors`]), from which
/// [`render_subjects`] reads the subject's own line.
fn subject_title<'a>(
    bioseq: Bioseq<'a>,
    ids: &[ParsedSeqId],
    inst: V<'_>,
    role: &str,
) -> Result<(Vec<u8>, TitleDescriptors<'a>), RenderError> {
    let descriptors = title_descriptor(bioseq, role)?;
    let title = descriptors.title;
    if title.is_none()
        && matches!(
            inst.field(member::seq_inst::REPR).int(),
            REPR_SEG | REPR_MAP
        )
    {
        // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:4022-4028
        // The generator's titles of segmented and map Bioseqs (`x_SetTitleFromSegSeq`,
        // `x_SetTitleFromMap`) are not modelled.
        return Err(RenderError::Unsupported(format!(
            "a segmented or map {role} Bioseq without a title"
        )));
    }
    generate_bioseq_defline(
        title.unwrap_or_default(),
        bioseq.molecule() == MOL_AA,
        false,
        &bioseq_facts(ids),
    )
    .map(|generated| (generated.text, descriptors))
    // A title is a VisibleString (the reader keeps 0x20 to 0x7E), whose encoding
    // `NStr::HtmlDecode` always tells.
    .map_err(|_| {
        RenderError::Unsupported(format!("a {role} title whose encoding NCBI cannot tell"))
    })
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:840-1135
/// The first `title` descriptor, which the title generator takes (`n_title_two`), after the
/// refusal of the descriptors that would change the generated title in ways `report::defline`
/// does not model: the generator reads `molinfo` (tech prefixes and suffixes: `n_molinfo_tsa`
/// gives `TSA: tsa title, mRNA sequence`), `source`, `genbank` and `embl` (keywords), `comment`,
/// `pdb`, and the `Unverified`, `Unreviewed` and `AutodefOptions` user objects. A user object whose type is a string other than `CFastaReader`
/// (the reader's own, which NCBI's exports carry) or an original id is refused with them; one
/// typed by a number is read by neither. The other descriptors are read by neither. The refusals
/// name the `role` of the Bioseq (`FastaOstream::role`). The same walk of the descriptors finds the
/// first `CFastaReader` user object ([`TitleDescriptors`]).
fn title_descriptor<'a>(
    bioseq: Bioseq<'a>,
    role: &str,
) -> Result<TitleDescriptors<'a>, RenderError> {
    let mut found = TitleDescriptors::default();
    for (variant, desc) in bioseq.descriptors() {
        match variant {
            "title" => {
                found.title.get_or_insert(desc.str());
            }
            "user" => {
                if let ("str", kind) = desc.field(member::user_object::TYPE).choice() {
                    let kind = kind.str();
                    if kind == b"CFastaReader" {
                        found.fasta_reader.get_or_insert(desc);
                    } else if !is_original_id_type(kind) {
                        return Err(RenderError::Unsupported(format!(
                            "a {role}'s user object of type {}",
                            String::from_utf8_lossy(kind)
                        )));
                    }
                }
            }
            "molinfo" | "source" | "genbank" | "embl" | "comment" | "pdb" => {
                return Err(RenderError::Unsupported(format!(
                    "a {role}'s {variant} descriptor"
                )));
            }
            _ => {}
        }
    }
    Ok(found)
}

/// What [`title_descriptor`] reads of a Bioseq's descriptors: the first `title` descriptor
/// (`title`, as stored: `Bioseq::title`), and the first user object of type `CFastaReader`
/// (`fasta_reader`), whose `DefLine` the import of a subject reads (`own_line`).
#[derive(Clone, Copy, Default)]
struct TitleDescriptors<'a> {
    title: Option<&'a [u8]>,
    fasta_reader: Option<V<'a>>,
}

/// What `WriteSequence` writes of a Bioseq: the letters of its `inst` up to its length.
struct Sequence<'a> {
    inst: V<'a>,
    length: u32,
    protein: bool,
}

impl Sequence<'_> {
    /// The letters in lines of [`WIDTH`] into `text`, a block at a time.
    fn write(&self, text: &mut Text) -> Result<(), RenderError> {
        let mut lines = Lines {
            text,
            lines: FastaLines::new(WIDTH),
        };
        append_letters(self.inst, self.length, self.protein, &mut lines)?;
        lines.lines.end(&mut lines.text.bytes);
        lines.text.spill()
    }
}

/// The letters of a sequence going into a text in lines.
struct Lines<'t> {
    text: &'t mut Text,
    lines: FastaLines,
}

/// Where the letters of a Bioseq go (`append_letters`): a FASTA text in lines (`Lines`), or
/// nowhere (`Checks`, `check_setup_letters`).
trait LetterSink {
    /// Room for `letters` more letters (`append_letters`, once the sequence map is read).
    fn reserve(&mut self, letters: usize);
    /// The next letters, at most [`LETTER_BLOCK`] of them.
    fn write(&mut self, letters: &[u8]) -> Result<(), RenderError>;
    /// Whether the sink takes no letters: the read stops at each segment's checks.
    fn checks_only(&self) -> bool {
        false
    }
}

/// The sink of a read that checks the letters without making them (`check_setup_letters`).
struct Checks;

impl LetterSink for Checks {
    fn reserve(&mut self, _: usize) {}

    fn write(&mut self, _: &[u8]) -> Result<(), RenderError> {
        Ok(())
    }

    fn checks_only(&self) -> bool {
        true
    }
}

impl LetterSink for Lines<'_> {
    fn reserve(&mut self, letters: usize) {
        self.text
            .reserve(letters + letters.div_ceil(WIDTH as usize));
    }

    fn write(&mut self, letters: &[u8]) -> Result<(), RenderError> {
        self.lines.write(letters, &mut self.text.bytes);
        self.text.spill()
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:732-797
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:867-916
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:502-521
// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:1162-1207
/// The read of a subject Bioseq by the search setup of NCBI's formatter in its scan mode
/// (`SetupSubjects_OMF`: `GetBlastSequence` of the location of the subject `asker`, as many
/// letters as it declares, in the Bioseq `found` that its scope finds for the location's Seq-id:
/// `asker` itself, or an earlier one of the same Seq-id; the letters from the first, in NCBI4na
/// for a search of nucleotide subjects, in NCBIstdaa for one of proteins, `protein`): the throws
/// of the found one's sequence map (`seq_vector::SeqMap`), a location of 0 letters
/// (`SubjectSetup::Empty`, the setup's warning; the found one's map is not made for it unless it
/// has 0 letters too), the exceptions of the read of the location's letters (`letters_in`: where
/// the found one ends before them, `cannot locate segment at <its length>`; its fills, from the
/// first letter, are the setup's: `of6_slen_short` of agent E3, 2026-11-27, `reference out of
/// range of Seq-inst data: 1024`; a coding that does not convert, `of6_c_*`: `Incompatible
/// sequence codings: 8 -> 4`), then for a protein the residues past NCBIstdaa's 28 codes
/// (`invalid_residues`, `of6_s_*`).
pub(crate) fn check_setup_letters(
    asker: Bioseq<'_>,
    found: Bioseq<'_>,
    protein: bool,
) -> Result<SubjectSetup, RenderError> {
    let asked = asker.length();
    if asked == Some(0) && found.length() != asked {
        return Ok(SubjectSetup::Empty);
    }
    let map = seq_vector::SeqMap::of(found)?;
    // A location of `kInvalidSeqPos` letters is as long as the Bioseq that it is read from.
    let length = match asked.map(seq_length).transpose()? {
        Some(length) if length != INVALID_SEQ_POS => length,
        _ => map.length()?,
    };
    if length == 0 {
        return Ok(SubjectSetup::Empty);
    }
    letters_in(
        map.pieces(),
        length,
        if protein { NCBISTDAA } else { NCBI4NA },
        &mut Checks,
    )?;
    if protein {
        invalid_residues(map.pieces(), length)?;
    }
    Ok(SubjectSetup::Read)
}

/// What the setup of NCBI's formatter does with a subject's location that it reads
/// (`check_setup_letters`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum SubjectSetup {
    /// Its letters, for the search.
    Read,
    /// None: a location of 0 letters (`size() == 0`, `CBlastException::eInvalidArgument`), which
    /// the setup skips with its warning `Subject sequence contains no data`.
    Empty,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:870-916
/// The throw of `GetSequenceProtein` (`kMaxResiduesToWarnAbout`).
const INVALID_RESIDUES: ThrowSite = ThrowSite {
    file: "src/algo/blast/api/blast_setup_cxx.cpp",
    line: 916,
    kind: "CBlastException::eInvalid",
    function: Some("BLAST::ncbi::blast::GetSequenceProtein"),
};

/// `GetSequenceProtein`'s check of the letters of a protein's map `pieces` up to `length` (which
/// read in NCBIstdaa, `check_setup_letters`): a letter whose code is past NCBIstdaa's 28 (an ncbieaa
/// letter other than `A`-`Z`, `-` and `*`, an IUPACaa letter other than `A`-`Z`, an NCBIstdaa
/// code past 27; probes `of6_s_*` of agent E3, 2026-11-27) throws `Invalid residues found at
/// positions` with the first 20 positions (`,... (only first 20 shown)` past them). Gaps read as
/// code 0 (`-`), a residue.
fn invalid_residues(pieces: &[Piece<'_>], length: u32) -> Result<(), RenderError> {
    const SHOWN: usize = 20;
    let mut positions: Vec<u64> = Vec::new();
    let mut more = false;
    let mut position = 0u64;
    for piece in pieces {
        if position >= u64::from(length) {
            break;
        }
        let needed = (position + u64::from(piece.length())).min(u64::from(length)) - position;
        if let Piece::Data(data, _) = *piece {
            let (bytes, _) = data_bytes(data);
            let source = coding(data);
            let valid = |code: u8| match source {
                NCBIEAA => code.is_ascii_uppercase() || code == b'-' || code == b'*',
                IUPACAA => code.is_ascii_uppercase(),
                _ => code < 28,
            };
            for (i, &code) in bytes[..needed as usize].iter().enumerate() {
                if !valid(code) {
                    if positions.len() < SHOWN {
                        positions.push(position + i as u64);
                    } else {
                        more = true;
                    }
                }
            }
        }
        position += u64::from(piece.length());
    }
    let Some((first, rest)) = positions.split_first() else {
        return Ok(());
    };
    let mut message = format!("Invalid residues found at positions {first}");
    for position in rest {
        message.push_str(&format!(", {position}"));
    }
    if more {
        message.push_str(&format!(",... (only first {SHOWN} shown)"));
    }
    Err(RenderError::Exception(NcbiException::new(
        INVALID_RESIDUES,
        message,
    )))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:36-55
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:502-521
/// Refuses the letters of a subject's map `pieces` up to `length` (which `check_setup_letters` has
/// read) that the FASTA reader leaves out or reads as another letter than NCBI's search of the
/// Bioseq: a protein's gaps (`-`, NCBIstdaa 0, a piece without data, which the text has as `X`), a
/// nucleotide's NCBI4na 0 (which the text has as `N`, as a piece without data, which NCBI reads as
/// `N` too), and an IUPACna byte other than the 15 letters (`U`, lower case and the others, which
/// NCBI reads as `N`; every printable one compared with NCBI BLAST+ 2.17.0, 2027-01-01).
fn check_subject_letters(
    pieces: &[Piece<'_>],
    length: u32,
    protein: bool,
) -> Result<(), RenderError> {
    let mut left = length;
    for piece in pieces {
        let needed = piece.length().min(left);
        left -= needed;
        let gap = match *piece {
            _ if needed == 0 => false,
            Piece::Gap(_) => protein,
            Piece::Data(data, _) => {
                let (bytes, per_byte) = data_bytes(data);
                let bytes = &bytes[..u64::from(needed).div_ceil(per_byte) as usize];
                match coding(data) {
                    NCBIEAA => bytes.contains(&b'-'),
                    NCBISTDAA => bytes.contains(&0),
                    NCBI4NA => (0..needed as usize)
                        .any(|i| bytes[i / 2] & if i % 2 == 0 { 0xf0 } else { 0x0f } == 0),
                    IUPACNA => {
                        let read = |byte: &u8| {
                            matches!(byte, b'A'..=b'D' | b'G' | b'H' | b'K' | b'M' | b'N')
                                || matches!(byte, b'R'..=b'T' | b'V' | b'W' | b'Y')
                        };
                        if let Some(&letter) = bytes.iter().find(|byte| !read(byte)) {
                            return Err(RenderError::Unsupported(format!(
                                "a subject with the letter `{}`",
                                letter.escape_ascii()
                            )));
                        }
                        false
                    }
                    _ => false,
                }
            }
        };
        if gap {
            return Err(RenderError::Unsupported(
                "a subject with a gap letter".into(),
            ));
        }
    }
    Ok(())
}

/// The letters that `append_letters` writes of the sequence map `pieces` up to `length` where
/// they read (each gap's, a Seq-data's up to the letters it holds, `data_bytes`, none from a
/// segment of `kInvalidSeqPos` on): the room it reserves. Not the Bioseq's length, which an
/// archive can declare past the letters it holds (4294967294 with 120): LOSAT gives NCBI's error
/// of the read then (`data_letters`, `INVALID_LENGTH`), not an allocation of 4 GiB (or a
/// capacity overflow on wasm32).
fn written_letters(pieces: &[Piece<'_>], length: u32) -> usize {
    let length = u64::from(length);
    let mut position = 0u64;
    let mut letters = 0u64;
    for piece in pieces {
        if position >= length || piece.length() == INVALID_SEQ_POS {
            break;
        }
        let needed = (position + u64::from(piece.length())).min(length) - position;
        letters += match piece {
            Piece::Gap(_) => needed,
            Piece::Data(data, _) => {
                let (bytes, per_byte) = data_bytes(*data);
                needed.min(bytes.len() as u64 * per_byte)
            }
        };
        position += u64::from(piece.length());
    }
    usize::try_from(letters).unwrap_or(usize::MAX)
}

/// `kInvalidSeqPos`, the `TSeqPos` that NCBI's sequence map reads as a length not yet known.
const INVALID_SEQ_POS: u32 = u32::MAX;

// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:343-372
/// The throw of a segment whose length is `kInvalidSeqPos` (a Bioseq that declares 4294967295
/// letters, or a delta literal of that length), when the read reaches it
/// (`x_ResolveSegmentLength`: `Invalid sequence length`; probe `of6_qlen_huge` of agent E3,
/// 2026-11-27). NCBI's kind is `eSeqDataError`, the text of `eDataError`.
const INVALID_LENGTH: ThrowSite = ThrowSite {
    file: "src/objmgr/seq_map.cpp",
    line: 367,
    kind: "CSeqMapException::eSeqDataError",
    function: None,
};

/// A segment of the sequence map: a Seq-data and its length, or a gap.
enum Piece<'a> {
    Data(V<'a>, u32),
    Gap(u32),
}

impl Piece<'_> {
    fn length(&self) -> u32 {
        match *self {
            Piece::Data(_, length) | Piece::Gap(length) => length,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/seq_vector_ci.cpp:708-714
/// The throw of a map whose segments end before the Bioseq's length (`dl_sum_long`: `cannot
/// locate segment at 9`). NCBI's kind is `eSeqDataError`, the text of `eDataError`.
const NO_SEGMENT: ThrowSite = ThrowSite {
    file: "src/objmgr/seq_vector_ci.cpp",
    line: 713,
    kind: "CSeqVectorException::eSeqDataError",
    function: Some("ncbi::objects::CSeqVector_CI::x_UpdateSeg"),
};

// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:3322-3361
/// `WriteSequence` without a location: the letters of the Bioseq's `CSeqVector` in
/// `eCoding_Iupac`, `Ncbieaa` for a protein, read through
/// `CSeqVector_CI` up to the Bioseq's length, which is the vector's size (`GetBioseqLength`); gaps
/// instantiated as `N` (`X` for a protein: `n_raw_nodata`, `p_virtual`, `p_delta_gap`). A segment
/// that passes the length is read up to it, as if it ended there (`dl_sum_short`, `dl_cut_*`);
/// segments that end before it throw where they end (`dl_sum_long`, `dl_sum_long_gap`,
/// `dl_empty`).
fn append_letters(
    inst: V<'_>,
    length: u32,
    protein: bool,
    out: &mut impl LetterSink,
) -> Result<(), RenderError> {
    letters_in(
        &sequence_map(inst, length)?,
        length,
        if protein { NCBIEAA } else { IUPACNA },
        out,
    )
}

/// [`append_letters`] of the sequence map `pieces` in the coding `target`: ncbieaa or NCBIstdaa
/// for a protein (whose letters are written as ncbieaa), IUPACna or NCBI4na for a nucleotide
/// (written as IUPACna); the coding sets the number of the throw of a coding that does not convert.
fn letters_in(
    pieces: &[Piece<'_>],
    length: u32,
    target: u32,
    out: &mut impl LetterSink,
) -> Result<(), RenderError> {
    let protein = matches!(target, NCBIEAA | NCBISTDAA);
    out.reserve(written_letters(pieces, length));
    let mut position = 0u32;
    for piece in pieces {
        if position >= length {
            break;
        }
        if piece.length() == INVALID_SEQ_POS {
            return Err(RenderError::Exception(NcbiException::new(
                INVALID_LENGTH,
                "Invalid sequence length",
            )));
        }
        let Some(end) = position.checked_add(piece.length()) else {
            return Err(RenderError::Unsupported(
                "a delta Bioseq whose segments pass 2^32 letters".into(),
            ));
        };
        let needed = end.min(length) - position;
        match *piece {
            Piece::Gap(_) if out.checks_only() => {}
            Piece::Gap(_) => {
                let gap =
                    vec![if protein { b'X' } else { b'N' }; LETTER_BLOCK.min(needed as usize)];
                let mut left = needed as usize;
                while left > 0 {
                    let part = left.min(gap.len());
                    out.write(&gap[..part])?;
                    left -= part;
                }
            }
            Piece::Data(data, _) => data_letters(data, needed, target, out)?,
        }
        position = end;
    }
    if position < length {
        return Err(RenderError::Exception(NcbiException::new(
            NO_SEGMENT,
            format!("CSeqVector_CI: cannot locate segment at {position}"),
        )));
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:219-291
/// The Bioseq's sequence map (the `CSeqMap` constructor of a `CSeq_inst`) for a Bioseq whose length is set: its
/// Seq-data over the length, whatever its representation (`r_*`); else its extension (a delta's
/// literals in order, a literal without Seq-data or with `gap` data being a gap; a map's gap over
/// the length); else a gap over the length (`virtual`, `map`, or another representation of a
/// length other than 0: `n_raw_nodata`); else nothing, or the map's throw. Segments of other
/// Bioseqs (`seg`, `ref`, a delta's locations) are refused: NCBI fails to find those Bioseqs
/// (`n_seg`, `n_delta_loc`: `Cannot resolve lcl|Other: unknown`), in a message LOSAT does not
/// reproduce.
fn sequence_map(inst: V<'_>, length: u32) -> Result<Vec<Piece<'_>>, RenderError> {
    if let Some(data) = inst.get(member::seq_inst::SEQ_DATA) {
        return Ok(vec![data_piece(data, length)]);
    }
    if let Some(ext) = inst.get(member::seq_inst::EXT) {
        return match ext.choice() {
            ("delta", delta) => delta
                .items()
                .map(|item| match item.choice() {
                    ("literal", literal) => {
                        let length = seq_length(literal.field(member::seq_literal::LENGTH).int())?;
                        Ok(match literal.get(member::seq_literal::SEQ_DATA) {
                            Some(data) => data_piece(data, length),
                            None => Piece::Gap(length),
                        })
                    }
                    _ => Err(far_pointer()),
                })
                .collect(),
            ("map", _) => Ok(vec![Piece::Gap(length)]),
            _ => Err(far_pointer()),
        };
    }
    match inst.field(member::seq_inst::REPR).int() {
        REPR_VIRTUAL | REPR_MAP => Ok(vec![Piece::Gap(length)]),
        REPR_NOT_SET if length == 0 => Ok(vec![Piece::Gap(0)]),
        REPR_NOT_SET => Err(seq_map_error(
            "CSeq_inst.length of sequence without data should be 0",
        )),
        _ if length != 0 => Ok(vec![Piece::Gap(length)]),
        _ => Err(seq_map_error(
            "CSeq_inst.repr of sequence without data should be not_set",
        )),
    }
}

/// The throw of the `CSeqMap` constructor of a `CSeq_inst` for a Bioseq without data whose representation or
/// length says it has some (`m_raw_len0_nodata`, `m_notset_len4_nodata`). NCBI's kind is
/// `eSeqDataError`, the text of `eDataError`.
fn seq_map_error(message: &str) -> RenderError {
    let line = if message.ends_with("not_set") {
        281
    } else {
        286
    };
    RenderError::Exception(NcbiException::new(
        ThrowSite {
            file: "src/objmgr/seq_map.cpp",
            line,
            kind: "CSeqMapException::eSeqDataError",
            function: Some("ncbi::objects::CSeqMap::CSeqMap"),
        },
        message,
    ))
}

/// The refusal of a segment of another Bioseq.
fn far_pointer() -> RenderError {
    RenderError::Unsupported(
        "a Bioseq made of other Bioseqs (seg, ref or a delta's location)".into(),
    )
}

/// `Seq-inst.repr` values.
const REPR_NOT_SET: i64 = 0;
pub(super) const REPR_VIRTUAL: i64 = 1;
const REPR_SEG: i64 = 3;
const REPR_MAP: i64 = 7;

/// A literal's length (`TSeqPos`).
fn seq_length(length: i64) -> Result<u32, RenderError> {
    u32::try_from(length)
        .map_err(|_| RenderError::Unsupported("a delta literal length outside TSeqPos".into()))
}

/// A Seq-data of `length` letters: a gap when it is `gap` data.
fn data_piece(data: V<'_>, length: u32) -> Piece<'_> {
    if data.choice_index().0 == member::seq_data::GAP.at {
        Piece::Gap(length)
    } else {
        Piece::Data(data, length)
    }
}

/// `CSeq_data::E_Choice` of the codings: the numbers of NCBI's messages.
const IUPACNA: u32 = e_choice(member::seq_data::IUPACNA.at);
const IUPACAA: u32 = e_choice(member::seq_data::IUPACAA.at);
const NCBI2NA: u32 = e_choice(member::seq_data::NCBI2NA.at);
const NCBI4NA: u32 = e_choice(member::seq_data::NCBI4NA.at);
const NCBIEAA: u32 = e_choice(member::seq_data::NCBIEAA.at);
const NCBISTDAA: u32 = e_choice(member::seq_data::NCBISTDAA.at);

/// The `E_Choice` number of the variant at `index` of its CHOICE: 0 is `e_not_set`, then the
/// variants in the schema's order.
const fn e_choice(index: u16) -> u32 {
    index as u32 + 1
}

/// The coding of the Seq-data `data` (`CSeq_data::Which`), which is not `gap` data
/// (`data_piece`): the one reader of it.
fn coding(data: V<'_>) -> u32 {
    let (index, _) = data.choice_index();
    assert_ne!(index, member::seq_data::GAP.at, "a gap has no coding");
    e_choice(index)
}

/// NCBI4na to IUPACna as `CSeqVector` converts (code 0, a gap, is `N`: `n_4na_codes`).
const NA4_TO_IUPACNA: &[u8; 16] = b"NACMGRSVTWYHKDBN";
/// NCBI2na to IUPACna, high bits first.
const NA2_TO_IUPACNA: &[u8; 4] = b"ACGT";

// NCBI reference (598d8ae6): c++/src/objmgr/seq_vector_ci.cpp:484-494
// NCBI reference (598d8ae6): c++/include/objmgr/impl/seq_vector_cvt.hpp:47-131
/// The letters of a segment of a Seq-data up to `length` letters (the segment's, cut at the
/// Bioseq's length: `dl_cut_short` writes `ACGTA` where its second literal holds 2 of its 5
/// letters), filled as `CSeqVector_CI` fills its cache: from the start of the segment, 1024
/// letters at a time (`kCacheSize`). The fill converts the coding or throws (`Incompatible
/// sequence codings`: a coding of the other molecule, NCBI8na, NCBIpna, NCBI8aa, NCBIpaa; probes
/// `n_8na`, `n_pna`, `p_8aa`, `p_paa`, `n_mol_*`, `p_mol_*`); each fill checks its end against the
/// data (`copy_8bit_any`, `copy_4bit_any`, `copy_2bit_any`: the end `e` of the fill throws when
/// `e`, `e / 2` or `e / 4` passes the data's bytes). A packed coding's fill that ends inside the
/// byte past the data reads memory the input does not decide: refused.
fn data_letters(
    data: V<'_>,
    length: u32,
    target: u32,
    out: &mut impl LetterSink,
) -> Result<(), RenderError> {
    if length == 0 {
        return Ok(());
    }
    let source = coding(data);
    if !seq_vector::convertible(source, target) {
        return Err(RenderError::Exception(NcbiException::new(
            INCOMPATIBLE_CODINGS,
            format!("Incompatible sequence codings: {source} -> {target}"),
        )));
    }
    let (bytes, per_byte) = data_bytes(data);
    let held = bytes.len() as u64 * per_byte;
    if u64::from(length) > held {
        // The fill that holds the first letter past the data: it throws, or reads past the data's
        // end.
        let end = (held / KCACHE_SIZE * KCACHE_SIZE + KCACHE_SIZE).min(u64::from(length));
        if end / per_byte > bytes.len() as u64 {
            return Err(RenderError::Exception(NcbiException::new(
                OUT_OF_RANGE,
                format!("reference out of range of Seq-inst data: {end}"),
            )));
        }
        return Err(RenderError::Unsupported(
            "a packed Seq-data that ends inside its last byte before the Bioseq's length (NCBI reads past the data)"
                .into(),
        ));
    }
    if out.checks_only() {
        return Ok(());
    }
    let length = length as usize;
    let mut block = Vec::new();
    for start in (0..length).step_by(LETTER_BLOCK) {
        let end = (start + LETTER_BLOCK).min(length);
        let letters = match source {
            IUPACNA | IUPACAA | NCBIEAA => &bytes[start..end],
            _ => {
                block.clear();
                seq_vector::data_range_letters(data, start, end, &mut block);
                &block[..]
            }
        };
        out.write(letters)?;
    }
    Ok(())
}

/// The bytes of the Seq-data `data` (not `gap` data) and the letters that each byte holds.
fn data_bytes(data: V<'_>) -> (&[u8], u64) {
    let (_, value) = data.choice_index();
    match coding(data) {
        IUPACNA | IUPACAA | NCBIEAA => (value.str(), 1),
        NCBI2NA => (value.octets(), 4),
        NCBI4NA => (value.octets(), 2),
        _ => (value.octets(), 1),
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/seq_vector_ci.cpp:56
/// `kCacheSize` of `CSeqVector_CI`.
const KCACHE_SIZE: u64 = 1024;

#[path = "seq_vector.rs"]
pub(crate) mod seq_vector;

#[cfg(test)]
#[path = "queries_tests.rs"]
mod tests;
