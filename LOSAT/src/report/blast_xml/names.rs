//! The names outfmt 5 writes: the query and subject definition lines, the `Iteration_message`,
//! and the refusal of what NCBI crashes on (DESIGN_OF4 1.5, 2.2, 2.3). NCBI's XML stream writes
//! every other text itself, a byte >= 0x80 or a control byte included (`report::serial::xml`).

use crate::report::defline::{first_word, generate_bioseq_defline, generate_defline, BioseqTitles};

/// NCBI's `-outfmt 5` crashes making the text; LOSAT refuses the search.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Refusal {
    /// `x_CleanAndCompress` reads past the end of the title (NCBI crashes there).
    ReadsPastEnd,
    /// The title of a whole query Bioseq that LOSAT does not make
    /// (`report::query_bioseq::QuerySource::titles` `Err`; the runs refuse such a query before
    /// the XML and JSON reports, `pssm_search::in_pssm::refuse_unmade_pssm_title`).
    BioseqTitles,
}

impl Refusal {
    /// The refusal as LOSAT's error: "`<what>` with `<reason>` is not supported by LOSAT's `<PROGRAM>`".
    pub fn error(self, program: &str, what: &str) -> anyhow::Error {
        anyhow::anyhow!(
            "{what} with {} is not supported by LOSAT's {program}",
            self.describe()
        )
    }

    /// The reason, as the end of "a query title with ..." in a message.
    pub fn describe(self) -> &'static str {
        match self {
            Refusal::ReadsPastEnd => {
                "punctuation that NCBI BLAST+ 2.17.0 crashes on when it makes the definition line"
            }
            Refusal::BioseqTitles => {
                "parts of its Bioseq from which LOSAT does not make the title (nor does LOSAT's \
                 makeblastdb)"
            }
        }
    }
}

/// `GenerateDefline` of a `CDeflineGenerator` for a record with the FASTA title `title` (no
/// flags): the definition line, or `None` where it throws (`NStr::HtmlDecode` cannot guess the
/// title's encoding, `report::defline::UnknownEncoding`), which NCBI's XML writers catch
/// (`QueryText::id`, `SubjectNames::of_unknown`).
fn generated(title: &[u8], protein: bool) -> Result<Option<Vec<u8>>, Refusal> {
    generated_of(generate_defline(title, protein, false))
}

/// `generated` of a Bioseq whose `GenerateDefline` (no flags) gave `defline`: the one producer
/// of the XML family's generated titles (a record's title, a whole Bioseq's
/// `report::defline::BioseqTitles`, a query's Bioseq with its Seq-ids, `query_title`).
pub(crate) fn generated_of(
    defline: Result<crate::report::defline::Defline, crate::report::defline::UnknownEncoding>,
) -> Result<Option<Vec<u8>>, Refusal> {
    let Ok(defline) = defline else {
        return Ok(None);
    };
    if defline.reads_past_end {
        return Err(Refusal::ReadsPastEnd);
    }
    Ok(Some(defline.text))
}

/// What outfmt 5 writes for an empty query or subject title (blastxml_format.cpp:557-565);
/// XML2 omits the query title and writes an empty subject title.
pub const NO_DEFINITION_LINE: &[u8] = b"No definition line";

/// The definition line of a query as generated (`GenerateDefline`, blastxml_format.cpp:
/// 557-565; blastxml2_format.cpp:590-592): empty for an empty nucleotide title, which
/// `Iteration_query-def` replaces by `No definition line` and `Search_query-title` omits; `None`
/// where `GenerateDefline` throws.
pub fn xml_query_title(title: &[u8], protein: bool) -> Result<Option<Vec<u8>>, Refusal> {
    generated(title, protein)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:590-592
/// `xml_query_title` of a query as the Bioseq that NCBI's scope holds for it: the title that
/// `GenerateDefline` makes of the whole Bioseq where it holds more than its title (`titles`: a
/// PSSM's query of `-in_pssm`, `report::query_bioseq::QuerySource::titles_of`), else of its title
/// with the parts that come from the Seq-ids that `-parse_deflines` read (`believed`,
/// `report::defline::BioseqFacts`).
fn query_title(
    title: &[u8],
    protein: bool,
    believed: Option<&crate::blastinput::fasta_reader::believed::BelievedIds>,
    titles: Option<&BioseqTitles>,
) -> Result<Option<Vec<u8>>, Refusal> {
    if let Some(titles) = titles {
        return generated_of(titles.get(false));
    }
    match believed {
        Some(believed) => generated_of(generate_bioseq_defline(
            title,
            protein,
            false,
            &crate::report::defline::bioseq_facts(&believed.ids),
        )),
        None => xml_query_title(title, protein),
    }
}

/// `kSeqId.AsFastaString()` of a query or `-subject` record: `lcl|` and the local id, or the
/// FASTA form of the best id that `-parse_deflines` read; what NCBI's XML writers name a record
/// whose `GenerateDefline` threw.
pub fn fasta_id(
    local_id: &[u8],
    believed: Option<&crate::blastinput::fasta_reader::believed::BelievedIds>,
) -> Vec<u8> {
    let mut out = Vec::new();
    match believed {
        Some(ids) => crate::seqid::label::fasta(&ids.best, &mut out),
        None => {
            out.extend_from_slice(b"lcl|");
            out.extend_from_slice(local_id);
        }
    }
    out
}

/// The `Hit_id` and the title of a `-subject` record: the first word of the generated
/// definition line (`CShowBlastDefline::GetSeqIdList`, showdefline.cpp:218-242), or the local
/// ID `Subject_N` when that is empty; the definition line as generated (empty for an empty
/// nucleotide title).
pub fn xml_subject_names(
    local_id: &[u8],
    title: &[u8],
    protein: bool,
) -> Result<Option<(Vec<u8>, Vec<u8>)>, Refusal> {
    xml_subject_names_of(local_id, generate_defline(title, protein, false))
}

/// `xml_subject_names` of a Bioseq whose `GenerateDefline` (no flags) gave `defline` (a Bioseq
/// of a blast_formatter request: `report::defline::BioseqTitles`).
pub fn xml_subject_names_of(
    local_id: &[u8],
    defline: Result<crate::report::defline::Defline, crate::report::defline::UnknownEncoding>,
) -> Result<Option<(Vec<u8>, Vec<u8>)>, Refusal> {
    let Some(text) = generated_of(defline)? else {
        return Ok(None);
    };
    let word = first_word(&text);
    let id = if word.is_empty() {
        local_id.to_vec()
    } else {
        word.to_vec()
    };
    Ok(Some((id, text)))
}

/// The `Iteration_message` of a query (data4xmlformat.cpp:156-169), or `None` when empty.
/// `query_id` is the id that NCBI's warnings carry (`report::query_warnings::warning_query_id`),
/// `warnings` the query's warning messages (in any order, but those of a query read past its
/// earlier record's end in NCBI's: `sorted_query_messages`) and `has_hits` whether the query has
/// Seq-aligns.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/data4xmlformat.cpp:156-169
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:258-293
/// (`GetErrorStrings` is the id and `: ` alone when the query has messages, all warnings in
/// LOSAT.) The one producer of the message of BLAST XML, XML2 and JSON (outfmt 5, 13, 14, 15 and
/// 16); its warnings are in LOSAT's words (`wording::internal_names_bytes`).
pub fn xml_message(query_id: &[u8], warnings: &[String], has_hits: bool) -> Option<Vec<u8>> {
    let mut message: Vec<u8> = Vec::new();
    if !warnings.is_empty() {
        // GetErrorStrings(): the id and ": "
        message.extend_from_slice(query_id);
        message.extend_from_slice(b": ");
        // " " and GetWarningStrings()
        message.push(b' ');
        message.extend_from_slice(query_id);
        message.extend_from_slice(b": ");
        for warning in crate::report::query_warnings::sorted_query_messages(warnings) {
            // In LOSAT's words, as the stderr post of the same warning (the id stays as the
            // input has it).
            message.extend_from_slice(&crate::wording::internal_names_bytes(warning.as_bytes()));
            message.push(b' ');
        }
    }
    if !has_hits {
        if !message.is_empty() {
            message.push(b' ');
        }
        message.extend_from_slice(b"No hits found");
    }
    (!message.is_empty()).then_some(message)
}

/// The title and message of a query, made before the document is written.
pub struct QueryText {
    /// The generated title (`xml_query_title`; empty where `GenerateDefline` threw).
    pub title: Vec<u8>,
    pub message: Option<Vec<u8>>,
    /// Where `GenerateDefline` threw: the query's id that NCBI's catch writes in place of the
    /// record's (`kSeqId.AsFastaString()`, `fasta_id`), with no title (outfmt 5: `No
    /// definition line`).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:552-565
    /// (The header, blastxml_format.cpp:700-711, and XML2's `Search`, blastxml2_format.cpp:
    /// 585-595, catch it the same way.)
    pub id: Option<Vec<u8>>,
}

impl QueryText {
    /// The query's id in the document: `record_id`, or the one NCBI's catch writes (`id`).
    pub fn query_id<'a>(&'a self, record_id: &'a [u8]) -> &'a [u8] {
        self.id.as_deref().unwrap_or(record_id)
    }
}

/// The `QueryText` of one query (`program` names the program in a refusal): its record's
/// `local_id`, `warning_id` (`FastaRecord::warning_id`: `Query_N` without `-parse_deflines`) and
/// FASTA `title`, the query's warning messages and whether it has Seq-aligns. The title is
/// generated from `believed` (the ids of the Bioseq that NCBI's scope finds); the catch names the
/// query by the id of its Seq-loc (`seq_loc`, `FastaRecord::seq_loc_believed`).
#[allow(clippy::too_many_arguments)]
pub fn query_text(
    program: &str,
    local_id: &[u8],
    warning_id: &[u8],
    believed: Option<&crate::blastinput::fasta_reader::believed::BelievedIds>,
    seq_loc: Option<&crate::blastinput::fasta_reader::believed::BelievedIds>,
    title: &[u8],
    protein: bool,
    warnings: &[String],
    has_hits: bool,
) -> anyhow::Result<QueryText> {
    query_text_with_titles(
        program, local_id, warning_id, believed, seq_loc, title, protein, None, warnings, has_hits,
    )
}

/// [`query_text`] of a query whose Bioseq holds more than its title (a PSSM's query of
/// `-in_pssm`), whose generated title is that of its whole Bioseq, `titles`
/// (`report::query_bioseq::QuerySource::titles_of`, `query_title`); `None` for a query read
/// from FASTA.
#[allow(clippy::too_many_arguments)]
pub fn query_text_with_titles(
    program: &str,
    local_id: &[u8],
    warning_id: &[u8],
    believed: Option<&crate::blastinput::fasta_reader::believed::BelievedIds>,
    seq_loc: Option<&crate::blastinput::fasta_reader::believed::BelievedIds>,
    title: &[u8],
    protein: bool,
    titles: Option<&BioseqTitles>,
    warnings: &[String],
    has_hits: bool,
) -> anyhow::Result<QueryText> {
    let generated = query_title(title, protein, believed, titles)
        .map_err(|refusal| refusal.error(program, "a query title"))?;
    let message = own_message(warning_id, title, warnings, has_hits);
    Ok(match generated {
        Some(title) => QueryText {
            title,
            message,
            id: None,
        },
        None => QueryText {
            title: Vec::new(),
            message,
            id: Some(fasta_id(local_id, seq_loc)),
        },
    })
}

/// The message of a query's result (`xml_message`), which names the query's own record.
fn own_message(
    warning_id: &[u8],
    title: &[u8],
    warnings: &[String],
    has_hits: bool,
) -> Option<Vec<u8>> {
    let message_id = crate::report::query_warnings::warning_query_id(warning_id, title);
    xml_message(&message_id, warnings, has_hits)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:584-595
/// The `QueryText` of a query that NCBI's formatter has dropped from its scope when it makes the
/// query's XML2 or JSON report (`blast_xml2::Xml2Run::query_dropped`): the handle of its Seq-loc's
/// id is not found, so the catch names it by that id (`fasta_id`, the record's `local_id` or the
/// best of the ids that `-parse_deflines` read of its own record,
/// `FastaRecord::seq_loc_believed`) with no title; its message is its result's
/// (`own_message`), which names the query with `warning_title`: the record's title, or that of
/// the PSSM's Bioseq that the search read ([`query_texts_with_warning_title`]). NCBI generates no
/// title of the record, so none is refused (`Refusal`).
pub fn dropped_query_text(
    record: &crate::blastinput::fasta_reader::FastaRecord,
    warning_title: &[u8],
    warnings: &[String],
    has_hits: bool,
) -> QueryText {
    QueryText {
        title: Vec::new(),
        message: own_message(record.warning_id(), warning_title, warnings, has_hits),
        id: Some(fasta_id(
            record.local_id.as_bytes(),
            record.seq_loc_believed(),
        )),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:708-719
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2362-2413
/// The `QueryText` of a query whose result NCBI's XML family formats show with the id, title and
/// length of an earlier query (`query_batch::XmlShow::label`; the document reads that query's
/// `QueryText` for them) and whose own no written result shows (`query_batch::names_unshown_in`):
/// its message alone (`query_text`'s, from its record's `warning_id` and FASTA `title`). NCBI's
/// formatter generates no title of the record, so none is refused (`Refusal`).
pub fn labelled_query_text(
    warning_id: &[u8],
    title: &[u8],
    warnings: &[String],
    has_hits: bool,
) -> QueryText {
    QueryText {
        title: Vec::new(),
        message: own_message(warning_id, title, warnings, has_hits),
        id: None,
    }
}

/// Whether NCBI's XML stream throws in the outfmt 5 `Iteration` of a query before its first `Hit`
/// (the query's record as `query_text` takes it): at its `Iteration_query-ID` or
/// `Iteration_query-def` (`report::serial::xml::us_ascii_stream_throws`), the strings it writes
/// before the hits. NCBI then makes none of the loads of the report's reads, whose texts go to its
/// next loads that make the same asks (`report::query_warnings::ReadCursor::cut`). A title that
/// LOSAT refuses (`Refusal`) is not written, so it cuts nothing. `titles` as
/// [`query_text_with_titles`]'s: the title is the one that the `Iteration` writes.
pub fn iteration_cut_before_hits(
    local_id: &[u8],
    warning_id: &[u8],
    believed: Option<&crate::blastinput::fasta_reader::believed::BelievedIds>,
    seq_loc: Option<&crate::blastinput::fasta_reader::believed::BelievedIds>,
    title: &[u8],
    protein: bool,
    titles: Option<&BioseqTitles>,
) -> bool {
    use crate::report::serial::xml::us_ascii_stream_throws;
    query_text_with_titles(
        "",
        local_id,
        warning_id,
        believed,
        seq_loc,
        title,
        protein,
        titles,
        &[],
        true,
    )
    .is_ok_and(|text| {
        let shown_id = crate::blastinput::fasta_reader::query_id_of(local_id, believed);
        us_ascii_stream_throws(text.query_id(&shown_id)) || us_ascii_stream_throws(&text.title)
    })
}

/// The `QueryText` of every query of `records` (`program` names the program in a refusal):
/// `warnings[q]` are the query's warning messages, `has_hits(q)` whether it has Seq-aligns and
/// `labelled(q)` whether no result shows its names (`labelled_query_text`).
pub fn query_texts(
    program: &str,
    records: &[crate::blastinput::fasta_reader::FastaRecord],
    protein: bool,
    warnings: &[Vec<String>],
    has_hits: impl Fn(usize) -> bool,
    labelled: impl Fn(usize) -> bool,
) -> anyhow::Result<Vec<QueryText>> {
    query_texts_with_warning_title(
        program, records, protein, warnings, None, None, has_hits, labelled,
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:150-165
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:258-293
/// [`query_texts`] with an optional `warning_title` override for `Iteration_message`'s query label
/// (when a PSSM search's query Bioseq has a different title than the FASTA record, e.g.
/// deltablast's CDD PSSM whose query Bioseq carries no title, `PsiSearch::warning_title`), and
/// the `titles` of the whole PSSM's query Bioseq of `-in_pssm` where it holds more than its
/// title ([`query_text_with_titles`]; `None` for queries read from FASTA).
#[allow(clippy::too_many_arguments)]
pub fn query_texts_with_warning_title(
    program: &str,
    records: &[crate::blastinput::fasta_reader::FastaRecord],
    protein: bool,
    warnings: &[Vec<String>],
    warning_title: Option<&[u8]>,
    titles: Option<&BioseqTitles>,
    has_hits: impl Fn(usize) -> bool,
    labelled: impl Fn(usize) -> bool,
) -> anyhow::Result<Vec<QueryText>> {
    let texts = RecordTexts {
        program,
        records,
        protein,
        warnings,
        warning_title,
        titles,
        has_hits,
        labelled,
    };
    (0..records.len()).map(|q_idx| texts.of(q_idx)).collect()
}

/// The `QueryText` of query `q_idx` of `records` alone ([`query_texts`]): for a document that
/// makes each report's texts where it makes the report (BLASTN's XML2 and JSON reports,
/// `blast_xml::write_blastn_xml`). No NCBI counterpart: NCBI makes each report's texts from its
/// own query, which this gives one query at a time.
pub fn query_text_at(
    program: &str,
    records: &[crate::blastinput::fasta_reader::FastaRecord],
    protein: bool,
    warnings: &[Vec<String>],
    q_idx: usize,
    has_hits: impl Fn(usize) -> bool,
    labelled: impl Fn(usize) -> bool,
) -> anyhow::Result<QueryText> {
    RecordTexts {
        program,
        records,
        protein,
        warnings,
        warning_title: None,
        titles: None,
        has_hits,
        labelled,
    }
    .of(q_idx)
}

/// What every query's `QueryText` of `records` is made from ([`query_texts_with_warning_title`],
/// [`query_text_at`]).
struct RecordTexts<'a, H, L> {
    program: &'a str,
    records: &'a [crate::blastinput::fasta_reader::FastaRecord],
    protein: bool,
    warnings: &'a [Vec<String>],
    warning_title: Option<&'a [u8]>,
    titles: Option<&'a BioseqTitles>,
    has_hits: H,
    labelled: L,
}

impl<H: Fn(usize) -> bool, L: Fn(usize) -> bool> RecordTexts<'_, H, L> {
    /// The `QueryText` of query `q_idx`.
    fn of(&self, q_idx: usize) -> anyhow::Result<QueryText> {
        let Self {
            program,
            records,
            protein,
            warnings,
            warning_title,
            titles,
            ref has_hits,
            ref labelled,
        } = *self;
        let record = &records[q_idx];
        let msg_title = warning_title.unwrap_or(&record.title);
        if labelled(q_idx) {
            return Ok(labelled_query_text(
                record.warning_id(),
                msg_title,
                &warnings[q_idx],
                has_hits(q_idx),
            ));
        }
        let mut text = query_text_with_titles(
            program,
            record.local_id.as_bytes(),
            record.warning_id(),
            record.believed(),
            record.seq_loc_believed(),
            &record.title,
            protein,
            titles,
            &warnings[q_idx],
            has_hits(q_idx),
        )?;
        if warning_title.is_some() {
            text.message = own_message(
                record.warning_id(),
                msg_title,
                &warnings[q_idx],
                has_hits(q_idx),
            );
        }
        Ok(text)
    }
}

#[cfg(test)]
#[path = "names_tests.rs"]
mod tests;
