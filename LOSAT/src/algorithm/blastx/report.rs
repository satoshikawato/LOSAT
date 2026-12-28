//! BLASTX formatting from real final native runtime results.
use super::{
    args::ResolvedOptions, database::ReportedSubjects, input::FastaRecord, results::Hsp,
    runtime::BatchResults,
};
use crate::algorithm::tblastx::report::display_codon;
use crate::common::GapEditOp;
use crate::report::query_warnings::{messages_of, QueryRead};
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3563-3581
use super::empty_rows::SubjectLoc;
use super::PROTEIN_SUBJECTS;
use crate::blastinput::seq_range::RecordPlacement;
use crate::report::query_anchored::MaskSeek;
use crate::utils::matrix::protein_display_score;
use anyhow::{ensure, Result};
use std::{io::Write, path::Path};
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:973-987
#[derive(Debug)]
pub(crate) struct DisplayAlignment {
    pub qseq: String,
    pub sseq: String,
    pub gaps: usize,
    pub gap_opens: usize,
    pub qstart: i32,
    pub qend: i32,
    pub sstart: i32,
    pub send: i32,
    pub frame: i8,
    /// The columns (0-based) whose subject letter is a stored gap character (`-`): residues of
    /// the subject that the rows show as the letter of a gap (`PairwiseHit::subject_stored_gaps`).
    pub subject_stored_gaps: crate::report::row_letters::ColumnRuns,
}

/// The identities and positives of a display alignment's rows (`counted_alignment`): outfmt 0's hits
/// (`pairwise_hits`) count them; the tabular writer counts its rows' own
/// (`report::tabular::TabularWriter::row`), so its `alignment` makes none.
#[derive(Clone, Copy, Debug)]
pub(crate) struct RowCounts {
    pub identity: usize,
    pub positive: usize,
}

impl RowCounts {
    // NCBI reference (598d8ae6): c++/include/objtools/align_format/tabular.hpp:476-480
    /// The mismatches of `a` as NCBI prints them: fewer than none when stored gap characters of
    /// the subject face gaps of the query (equal letters, so identities, and gaps).
    pub(crate) fn mismatches(self, a: &DisplayAlignment) -> i64 {
        a.qseq.len() as i64 - self.identity as i64 - a.gaps as i64
    }
}
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1348-1361
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1034-1043
pub(crate) fn query_endpoints(length: usize, frame: i8, start: i32, end: i32) -> (i32, i32) {
    let f = i32::from(frame);
    if f > 0 {
        (3 * start + f, 3 * end + f - 1)
    } else {
        (
            length as i32 - 3 * start + f + 1,
            length as i32 - 3 * end + f + 2,
        )
    }
}
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:672-674
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1484-1490
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1606-1626
// This is Seq-align construction, after runtime search/pruning and e-value
pub(super) fn has_seqalign(hsp: &Hsp, gapped: bool) -> bool {
    !gapped || hsp.hsp.score != 0
}

/// Whether the hit list `list` has an HSP that the reports show (`has_seqalign`), so that
/// they read its subject's title.
pub(super) fn reported(list: &super::results::HspList, gapped: bool) -> bool {
    list.hsps.iter().any(|hsp| has_seqalign(hsp, gapped))
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-904 (cited at
// `report::tabular::TabularSpec::subject_fetch`)
/// Whether a report whose batch's prefetch is off reads the subject of the hit list `list`: one
/// of the HSPs that it shows (`has_seqalign`) has a row that reads it (`rows`, by the engine's
/// identities, the Seq-align's `num_ident`); for `SubjectFetch::Every`, `reported`.
pub(super) fn reads_list(
    list: &super::results::HspList,
    gapped: bool,
    rows: crate::report::tabular::SubjectFetch,
) -> bool {
    list.hsps
        .iter()
        .any(|hsp| has_seqalign(hsp, gapped) && rows.reads(hsp.identity))
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:162-176
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:903-918

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:116-125
// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Genetic_code_table.cpp:125-133
pub(super) fn display_query_residue(
    sequence: &[u8],
    frame: i8,
    offset: usize,
    code: &crate::utils::genetic_code::GeneticCode,
) -> u8 {
    let first = 3 * offset + frame.unsigned_abs() as usize - 1;
    let masks = std::array::from_fn(|i| {
        let position = if frame > 0 {
            first + i
        } else {
            sequence.len() - first - i - 1
        };
        let mask = b"-ACMGRSVTWYHKDBN"
            .iter()
            .position(|&c| c == sequence[position])
            .expect("validated IUPAC query residue") as u8;
        if frame > 0 {
            mask
        } else {
            ((mask & 1) << 3) | ((mask & 2) << 1) | ((mask & 4) >> 1) | ((mask & 8) >> 3)
        }
    });
    display_codon(masks, code)
}
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:200-244
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:996-1028
/// `query_place` is the query's place in its Bioseq (`FastaRecord::bioseq_placement`), found
/// once per query by the caller.
pub(crate) fn alignment(
    hsp: &Hsp,
    subject: &FastaRecord,
    query_record: &FastaRecord,
    query_place: RecordPlacement,
    code: &crate::utils::genetic_code::GeneticCode,
) -> Result<DisplayAlignment> {
    Ok(display_alignment(
        hsp,
        (subject, &subject.sequence),
        query_record,
        query_place,
        code,
        None,
    )?
    .0)
}

/// `alignment` and the counts of its rows (`RowCounts`), the positives by `matrix` (the
/// formatter's matrix of the search): outfmt 0's hits (`pairwise_hits`). The subject row reads
/// the letters `subject.1`: the subject's (`subject.0`), or those of the query that NCBI's scope
/// finds in its place.
pub(crate) fn counted_alignment(
    hsp: &Hsp,
    subject: (&FastaRecord, &[u8]),
    query_record: &FastaRecord,
    query_place: RecordPlacement,
    code: &crate::utils::genetic_code::GeneticCode,
    matrix: crate::config::ScoringMatrix,
) -> Result<(DisplayAlignment, RowCounts)> {
    display_alignment(hsp, subject, query_record, query_place, code, Some(matrix))
}

/// The display alignment of `alignment`, with the counts of its rows where `counts` gives the
/// matrix (`counted_alignment`; none, zeros that `alignment` drops, otherwise). One function out
/// of line for both, as before the counts were split off (no NCBI counterpart: code placement
/// only).
#[inline(never)]
fn display_alignment(
    hsp: &Hsp,
    (subject, subject_letters): (&FastaRecord, &[u8]),
    query_record: &FastaRecord,
    query_place: RecordPlacement,
    code: &crate::utils::genetic_code::GeneticCode,
    counts: Option<crate::config::ScoringMatrix>,
) -> Result<(DisplayAlignment, RowCounts)> {
    let raw = &hsp.hsp;
    let (q_end, s_end) = hsp.seqalign_ends();
    let query_length = query_record.sequence.len();
    let mut qi = usize::try_from(raw.q_start)?;
    let mut si = usize::try_from(raw.s_start)?;
    let mut qseq = Vec::new();
    let mut sseq = Vec::new();
    let mut gap_opens = 0;
    // The gaps of the Dense-seg (`GetAlignLengths`): the columns of a gap op, not the `-` letters
    // of the rows (a stored gap character of the subject is one).
    let mut gaps = 0;
    let mut subject_stored_gaps = crate::report::row_letters::ColumnRuns::new();
    for op in display_script(hsp)? {
        let (count, consume_q, consume_s) = match op {
            GapEditOp::Sub(n) => (n, true, true),
            GapEditOp::Ins(n) => (n, true, false),
            GapEditOp::Del(n) => (n, false, true),
        };
        if !consume_q || !consume_s {
            gap_opens += 1;
            gaps += count as usize;
        }
        for _ in 0..count {
            // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:162-176
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:982-986
            let qc = if consume_q {
                display_query_residue(&query_record.sequence, raw.frame, qi, code)
            } else {
                b'-'
            };
            // A holder shorter than the aligned range shows the gap residue past its end
            // (`row_letters::shown_subject_letter`), a stored `-` of the row; so do the letters
            // of a found query (`pairwise_hits`).
            let sc = if consume_s {
                crate::report::row_letters::shown_subject_letter(subject_letters, si, b'-')
            } else {
                b'-'
            };
            if consume_s && sc == b'-' {
                subject_stored_gaps.push(u32::try_from(sseq.len())?);
            }
            qseq.push(qc);
            sseq.push(sc);
            qi += usize::from(consume_q);
            si += usize::from(consume_s);
        }
    }
    ensure!(
        qi == q_end as usize && si == s_end as usize,
        "BLASTX edit script does not reach final endpoints"
    );
    let (qstart, qend) = query_endpoints(query_length, raw.frame, raw.q_start, q_end);
    // A record cut to `-query_loc`: the reports read the frame from the record
    // (NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:411-422,
    // `seq_range::record_frame`).
    // A query whose ids repeat an earlier record's: in the length of that record, whose Bioseq
    // NCBI's scope finds (`FastaRecord::bioseq_placement`).
    let frame = if query_place.offset == 0 && query_place.length == query_length {
        raw.frame
    } else {
        crate::blastinput::seq_range::record_frame(
            raw.frame > 0,
            (qstart - 1) as usize + query_place.offset,
            query_place.length,
        ) as i8
    };
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3563-3581
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1003-1022 (its
    // positives cited at `report::tabular::TabularWriter::new`): the tabular writer counts its
    // rows' identities and positives itself, so only outfmt 0's hits ask for them (`counts`).
    let mut row_counts = RowCounts {
        identity: 0,
        positive: 0,
    };
    if let Some(matrix) = counts {
        for (&qc, &sc) in qseq.iter().zip(&sseq) {
            if qc == sc {
                row_counts.identity += 1;
                row_counts.positive += 1;
            } else if qc != b'-' && sc != b'-' && protein_display_score(matrix, qc, sc) > 0 {
                row_counts.positive += 1;
            }
        }
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1520-1534
    // The coordinates of records cut to `-query_loc` / `-subject_loc` move into the records by the
    // starts of their intervals (the subject's alike, `s_RemapToSubjectLoc`).
    let query_offset = query_place.offset as i32;
    let subject_offset = subject.placement().offset as i32;
    Ok((
        DisplayAlignment {
            qseq: String::from_utf8(qseq)?,
            sseq: String::from_utf8(sseq)?,
            gaps,
            gap_opens,
            qstart: qstart + query_offset,
            qend: qend + query_offset,
            sstart: raw.s_start + 1 + subject_offset,
            send: s_end + subject_offset,
            frame,
            subject_stored_gaps,
        },
        row_counts,
    ))
}

/// The operations of the display alignment of `hsp` (`alignment`, a column for each letter of an
/// operation): its edit script, or one substitution of its query span without one.
fn display_script(hsp: &Hsp) -> Result<Vec<GapEditOp>> {
    let raw = &hsp.hsp;
    Ok(if hsp.edit_script.is_empty() {
        vec![GapEditOp::Sub(u32::try_from(raw.q_end - raw.q_start)?)]
    } else {
        hsp.edit_script.clone()
    })
}

/// The values of the outfmt 0 row of `hsp`, of a query of `query_length` letters
/// (`pairwise_hits`), that the report's sorts read (`HspScores::of`), without making the row, for
/// the model of the reads (`ReportedSubjects::fetch_by_query`): the row's columns (those of
/// `display_script`, `alignment`'s rows), `alignment`'s coordinates (`query_endpoints` and the
/// subject's), the engine's identities (the row's `seqalign_num_ident`). The records' offsets of
/// a ranged query move every HSP of the query alike (a database subject has none), which no sort
/// reads, and are left out.
pub(crate) fn hsp_scores(
    hsp: &Hsp,
    query_length: usize,
) -> Result<crate::report::hit_sort::HspScores> {
    let raw = &hsp.hsp;
    let (q_end, s_end) = hsp.seqalign_ends();
    let length = display_script(hsp)?
        .iter()
        .map(|op| op.num() as usize)
        .sum();
    let (qstart, qend) = query_endpoints(query_length, raw.frame, raw.q_start, q_end);
    Ok(crate::report::hit_sort::HspScores::of_values(
        hsp.bit_score,
        hsp.evalue,
        hsp.identity as i64,
        length,
        (usize::try_from(qstart)?, usize::try_from(qend)?),
        (usize::try_from(raw.s_start + 1)?, usize::try_from(s_end)?),
    ))
}

/// What the reports show of the subjects: `-subject`'s path (`User specified sequence
/// set`), or `-db`'s name, its `Database:` lines and the reported sequences of the query
/// batch, by rank (`database::ReportedSubjects`: ids, stored titles).
#[derive(Clone, Copy)]
pub(crate) enum ShownSubjects<'a> {
    Fasta {
        path: &'a Path,
        /// The records whose ids `-parse_deflines` read (empty without the option).
        parsed: &'a RecordsParsed,
        /// The query Bioseqs that NCBI's scope finds for the records reported in the query batch
        /// (`native::check_subject_finds`, line RG-XT item X7-6), by the reader batch's query and
        /// the record's index; the default asks nothing.
        seen: crate::report::query_bioseq::FoundFrom<'a>,
        /// NCBI's warnings of the titles that the batch's reports make, by the reader batch's
        /// query, for the first format's writer (`RecordsParsed::made_title_finds`).
        titles: Option<&'a crate::report::made_titles::TitleTexts>,
    },
    Database {
        name: &'a [u8],
        pairwise: &'a crate::report::pairwise::PairwiseDatabase,
        reported: &'a ReportedSubjects,
    },
}

impl<'a> ShownSubjects<'a> {
    /// The `-subject` records `parsed` of the file `path`, before any batch (each batch's finds:
    /// `native::check_subject_finds`, `with_seen`; its titles: `with_titles`).
    pub(crate) fn of_records(path: &'a Path, parsed: &'a RecordsParsed) -> Self {
        Self::Fasta {
            path,
            parsed,
            seen: Default::default(),
            titles: None,
        }
    }

    /// The `-subject` records of the query batch whose finds are `seen` (`ShownSubjects::Fasta`);
    /// a database's subjects as they are.
    pub(crate) fn with_seen(self, seen: crate::report::query_bioseq::FoundFrom<'a>) -> Self {
        match self {
            Self::Fasta {
                path,
                parsed,
                titles,
                ..
            } => Self::Fasta {
                path,
                parsed,
                seen,
                titles,
            },
            database => database,
        }
    }

    /// The `-subject` records of the query batch whose reports write the warnings `titles` of the
    /// titles that they make; a database's subjects as they are.
    pub(crate) fn with_titles(
        mut self,
        warnings: Option<&'a crate::report::made_titles::TitleTexts>,
    ) -> Self {
        if let Self::Fasta { titles, .. } = &mut self {
            *titles = warnings;
        }
        self
    }

    /// NCBI's warnings of the title that the report of the query `ordinal` makes of the query
    /// itself (`TitleTexts::queries`); empty for a database.
    pub(super) fn query_titles(&self, ordinal: usize) -> &[u8] {
        let ShownSubjects::Fasta {
            titles: Some(titles),
            ..
        } = self
        else {
            return &[];
        };
        let mut lines = titles.queries.iter();
        lines
            .find(|(query, _)| *query == ordinal)
            .map_or(&[][..], |(_, lines)| &lines[..])
    }

    /// NCBI's warnings of the titles of the held report that it makes where the result of the query
    /// `ordinal` arrives (`TitleTexts::held`); `None` for a database.
    pub(super) fn held_arrival(
        &self,
        ordinal: usize,
    ) -> Option<&'a crate::report::blast_xml2::HeldArrival> {
        match *self {
            ShownSubjects::Fasta { titles, .. } => {
                titles?.held.iter().find(|held| held.at == ordinal)
            }
            ShownSubjects::Database { .. } => None,
        }
    }

    /// The archive's listing of the run's `-subject` records (`RecordsParsed::with_listing`);
    /// each its own for a database.
    pub(crate) fn archive_listing(&self) -> &'a crate::report::db_subject::ArchiveListing {
        match self {
            ShownSubjects::Fasta { parsed, .. } => &parsed.listing,
            ShownSubjects::Database { .. } => crate::report::db_subject::ArchiveListing::own(),
        }
    }

    /// The Seq-align id of subject `index` (`subjects`, the records of the report's subjects): a
    /// `-subject` record's (`FastaRecord::seq_id`), a reported database sequence's
    /// (`query_anchored::database_seq_id`).
    pub(crate) fn seq_id<'r>(
        &self,
        index: usize,
        subjects: &'r [FastaRecord],
    ) -> crate::report::seqid::SeqId<'r>
    where
        'a: 'r,
    {
        self.seqalign_subjects().seq_id(index, subjects)
    }

    /// The subjects as the Seq-aligns name them (`seqalign::SeqalignSubjects`).
    pub(crate) fn seqalign_subjects(&self) -> super::seqalign::SeqalignSubjects<'a> {
        match *self {
            ShownSubjects::Fasta { .. } => super::seqalign::SeqalignSubjects::Records,
            ShownSubjects::Database {
                pairwise, reported, ..
            } => super::seqalign::SeqalignSubjects::database(reported, &pairwise.definition),
        }
    }

    /// The reported database sequences with parsed Seq-ids by rank, or the records whose ids
    /// `-parse_deflines` read by index (empty without them).
    pub(crate) fn parsed_subjects(
        &self,
    ) -> &'a [Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>] {
        match *self {
            ShownSubjects::Fasta { parsed, .. } => &parsed.subjects,
            ShownSubjects::Database { reported, .. } => reported.parsed(),
        }
    }

    /// The records that NCBI's scope finds in the places of the reported subjects, by the reader
    /// batch's query and the subject's rank or index (`report::pairwise::ReportedFinds`): a
    /// database's (`ReportedSubjects::reported_finds`) or a `-subject` record's (its query,
    /// `native::check_subject_finds`, or the record whose title was made,
    /// `RecordsParsed::made_title_finds`).
    pub(crate) fn reported_finds(&self) -> crate::report::pairwise::ReportedFinds<'_> {
        match self {
            ShownSubjects::Database { reported, .. } => reported.reported_finds(),
            ShownSubjects::Fasta { parsed, seen, .. } => {
                crate::report::pairwise::ReportedFinds::new(*seen, None, &parsed.subjects)
            }
        }
    }

    /// The taxonomy database's messages of the query `ordinal`'s own fetches, which follow its
    /// warnings where `PRE_FETCH_SEQS_LIMIT` turned its batch's prefetch off
    /// (`ReportedSubjects::fetch_by_query`); empty otherwise.
    pub(crate) fn query_fetches(&self, ordinal: usize) -> &[u8] {
        match self {
            ShownSubjects::Database { reported, .. } => reported.query_fetches(ordinal),
            ShownSubjects::Fasta { .. } => self.query_titles(ordinal),
        }
    }

    /// NCBI's posts of each read of a reported sequence's definition line by a custom table's
    /// rows or the pairwise report, by rank (`ReportedSubjects::title_decodes`); `None` for a
    /// subject set or when no read posts.
    pub(crate) fn title_decodes(&self) -> Option<&crate::report::query_warnings::TitleDecodes> {
        match self {
            ShownSubjects::Database { reported, .. } => {
                let titles = reported.title_decodes();
                (!titles.is_empty()).then_some(titles)
            }
            ShownSubjects::Fasta { .. } => None,
        }
    }

    /// The texts of the subjects that the query `ordinal`'s report reads one by one, which its
    /// writer places where it reads each (`ReportedSubjects::query_reads`); empty otherwise.
    pub(crate) fn query_reads(&self, ordinal: usize) -> &crate::report::query_warnings::QueryReads {
        static NONE: crate::report::query_warnings::QueryReads = Vec::new();
        match self {
            ShownSubjects::Database { reported, .. } => reported.query_reads(ordinal),
            ShownSubjects::Fasta { titles, .. } => titles
                .and_then(|titles| titles.reads.queries().get(ordinal))
                .unwrap_or(&NONE),
        }
    }
}

/// LOSAT's refusal of the records `subjects` that the archive of the format `options` (outfmt
/// 11, `db_subject::RecordLookups::Archive`) lists as the earlier record that NCBI's scope finds
/// by one's ids (`db_subject::refuse_weak_records`), made where `RecordsParsed::of` reads them; the
/// other formats' refusals come with each batch's reports (`RecordsParsed::refuse_weak_records`).
pub(crate) fn refuse_archived_records(
    listing: &crate::report::db_subject::ArchiveListing,
    options: &ResolvedOptions,
) -> Result<()> {
    if i32::from(options.outfmt) != crate::blastinput::app::output_format::ARCHIVE_FORMAT {
        return Ok(());
    }
    listing.check(options.app.name())
}

/// The records of a subject set whose ids `-parse_deflines` read, by subject index: as subjects
/// (`db_subject::parsed_records`), with what the tabular rows show of each (`None`: shown as a
/// record without the option).
#[derive(Default)]
pub(crate) struct RecordsParsed {
    pub(crate) subjects: Vec<Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>>,
    pub(crate) tabular: Vec<Option<RecordTabularIds>>,
    /// The records with hits in the batches written so far, by format (`LocalReport::report`;
    /// each format's reports are those of its command line's run, `render_queries_with`), for
    /// LOSAT's refusal of the records that NCBI's scope takes for one
    /// (`db_subject::refuse_weak_batches`).
    hits: std::cell::RefCell<crate::report::db_subject::FormatRecordHits>,
    /// The archive's listing of the run's `-subject` records (`db_subject::archive_listed`),
    /// made once by the run before its search (`with_listing`).
    listing: crate::report::db_subject::ArchiveListing,
}

/// `sseqid`, `sacc` and `saccver` (`None` where the lookup throws, `ParsedSubject::tabular_ids`),
/// and the `sall*` of a subject in `RecordsParsed`.
pub(crate) struct RecordTabularIds {
    /// `None` where the lookup throws (`ParsedSubject::tabular_ids`).
    pub(crate) ids: Option<[String; 3]>,
    pub(crate) all_ids: Vec<crate::report::tabular::DeflineIds>,
}

/// The queries of the results `batches` in order, each with its batch's results.
fn queries_of(batches: &[BatchResults]) -> Vec<(&BatchResults, usize)> {
    let queries = |batch: &'_ BatchResults| 0..batch.queries.len();
    batches
        .iter()
        .flat_map(|batch| queries(batch).map(move |query| (batch, query)))
        .collect()
}

/// The subjects with HSPs of the queries `queries` (`queries_of`), in the order of their lists.
fn hits_of<'q>(queries: &'q [(&BatchResults, usize)]) -> impl Iterator<Item = usize> + 'q {
    queries
        .iter()
        .flat_map(|&(batch, query)| batch.queries[query].iter())
        .filter(|list| !list.hsps.is_empty())
        .map(|list| list.oid)
}

impl RecordsParsed {
    /// The archive's listing of the run's `-subject` records (`with_listing`).
    pub(crate) fn archive_listing(&self) -> &crate::report::db_subject::ArchiveListing {
        &self.listing
    }

    /// The records with the run's archive listing `listing` (`ArchiveListing::of_run`).
    pub(crate) fn with_listing(
        mut self,
        listing: crate::report::db_subject::ArchiveListing,
    ) -> Self {
        self.listing = listing;
        self
    }

    /// LOSAT's refusal of the records `subjects` that NCBI's scope takes for one where it looks
    /// them up one by one, in the reports of the format `options` (the run's report `report`,
    /// `LocalReport::report`) of the query batch `batches` (one call of `render_queries_with`),
    /// whose prefetch is `prefetch` (`native::batch_prefetch`): where its reports read the records
    /// one by one (`native::BatchPrefetch::loads_one_by_one`), of the records with hits in this
    /// batch, against those of the format's earlier batches (`RecordsParsed::hits`, to which this
    /// batch's are added; `db_subject::refuse_weak_batches`; the format's prefetch as its command
    /// line's, `ResolvedOptions::prefetch_format`), read in the order of the reports' reads
    /// (`db_subject::SeqAlignReads::of_batch`): a pairwise report that sorts its hits, in the
    /// sorted order of the lists that it shows (`BatchResults::shown_lists`, by the model of the
    /// `-db` reports' loads, `database::pairwise_read_order`), the others in the Seq-aligns'.
    pub(super) fn refuse_weak_records(
        &self,
        subjects: &[FastaRecord],
        options: &ResolvedOptions,
        batches: &[BatchResults],
        prefetch: &super::native::BatchPrefetch,
        report: usize,
    ) -> Result<()> {
        let Some(lookups) = crate::report::db_subject::RecordLookups::of(
            crate::blastinput::app::ReportFormat::from_number(i32::from(options.outfmt)),
            options.tabular_report(),
            crate::blastinput::app::Program::Blastx,
        ) else {
            return Ok(());
        };
        let believed: Vec<_> = subjects.iter().map(FastaRecord::believed).collect();
        // The lists in the reports' order (`BatchResults::put_in_report_order`): the reads in
        // NCBI's order (`db_subject::SeqAlignReads`).
        debug_assert!(batches.iter().all(|batch| batch.in_report_order));
        let queries = queries_of(batches);
        let one_by_one = prefetch.loads_one_by_one();
        let reads = crate::report::db_subject::SeqAlignReads::of_batch(
            options.pairwise_reading(),
            one_by_one,
            0..queries.len(),
            hits_of(&queries),
            |at, reading| self.read_order(queries[at], options, reading),
        );
        let mut hits = self.hits.borrow_mut();
        let hits = hits.format(report);
        crate::report::db_subject::refuse_weak_batches(
            &believed,
            lookups,
            &self.listing,
            hits,
            [(one_by_one, reads)],
            options.app.name(),
        )?;
        hits.add(hits_of(&queries));
        Ok(())
    }

    /// The records that outfmt 0 to 4 of the format `options` read for the query `query` of
    /// `batch`, in NCBI's order (`database::pairwise_read_order`, as the pairwise report of the run
    /// reads them, `reading`).
    fn read_order(
        &self,
        (batch, query): (&BatchResults, usize),
        options: &ResolvedOptions,
        reading: crate::report::pairwise::PairwiseReading,
    ) -> Result<crate::report::db_subject::PairwiseReads> {
        super::database::pairwise_read_order(
            batch.shown_lists(query, options),
            batch.prepared.original_lengths[query],
            options.gapped,
            |oid| self.subjects.get(oid as usize).and_then(Option::as_deref),
            reading,
        )
    }

    /// The finds `seen` of a reader batch (`native::check_subject_finds`) with the `-subject`
    /// records in whose place NCBI's scope gives the record whose title an earlier batch's report
    /// made (`made_titles::RunTitles::call_finds`, `FoundShown::note_made_titles`), as BLASTP's
    /// `made_title_finds`: of the batch's queries `queries`, the first of them the run's query
    /// `first`, whose results `batches` are in the reports' order (`sort_lists`), for each of the
    /// run's formats `formats`. Nothing without `-parse_deflines`. Returns NCBI's warnings of the
    /// titles that the first of the formats that writes a report makes. `run_queries`: the run's
    /// queries; where they are read batch by batch, whether the reports make the title of one
    /// (`Err`, `QueryScan::makes_titles`).
    pub(super) fn made_title_finds(
        &self,
        seen: &mut crate::report::query_bioseq::FoundShown,
        (queries, first, subjects): (&[FastaRecord], usize, &[FastaRecord]),
        batches: &[BatchResults],
        formats: &[ResolvedOptions],
        refusals: &mut (impl crate::report::query_bioseq::FormatRefusals + ?Sized),
        run_queries: std::result::Result<&[crate::blastinput::fasta_reader::FastaRecord], bool>,
    ) -> Result<crate::report::made_titles::TitleTexts> {
        use crate::report::made_titles::{
            ids_and_title, FormatFinds, MadeTitles, TitleTexts, TitledBy,
        };
        if self.subjects.is_empty() {
            return Ok(TitleTexts::default());
        }
        let start = || {
            let query_titles = formats.iter().any(|options| {
                TitledBy::of(i32::from(options.outfmt)).is_some_and(TitledBy::titles_queries)
            });
            let subjects = subjects.iter().map(FastaRecord::ids_and_title);
            match run_queries {
                Ok(run) => MadeTitles::of_run(
                    subjects,
                    (run.iter().map(ids_and_title), query_titles),
                    true,
                ),
                Err(later_titles) => {
                    let queries = queries.iter().map(FastaRecord::ids_and_title);
                    MadeTitles::of_open_run(subjects, (queries, query_titles, later_titles), true)
                }
            }
        };
        debug_assert!(batches.iter().all(|batch| batch.in_report_order));
        let read = queries_of(batches);
        let mut finds = Vec::with_capacity(formats.len());
        for (index, options) in formats.iter().enumerate() {
            if refusals.refused(index) {
                finds.push(FormatFinds::default());
                continue;
            }
            finds.push(self.hits.borrow_mut().format(index).titles.call_finds(
                (0, options.outfmt.to_string()),
                start,
                (std::iter::once(0..queries.len()), |at: usize| {
                    queries[at].ids_and_title()
                }),
                |queries| hits_of(&read[queries]),
                |at| {
                    let reading = options.pairwise_reading();
                    let reading = reading.expect("a pairwise report has its reading");
                    self.read_order(read[at], options, reading)
                },
                (true, options.app.name()),
            )?);
        }
        let mut warnings: Vec<_> = finds
            .iter_mut()
            .map(|format| std::mem::take(&mut format.warnings))
            .collect();
        let mut texts_of = |live: Option<usize>| {
            let warnings = live.map(|index| std::mem::take(&mut warnings[index]));
            TitleTexts::of(warnings.unwrap_or_default(), |subject| {
                u32::try_from(subject).ok()
            })
        };
        if finds.iter().all(|format| format.finds.is_empty()) {
            let live = (0..formats.len()).find(|&index| !refusals.refused(index));
            return Ok(texts_of(live));
        }
        let reported = |queries: std::ops::Range<usize>, subject: usize| {
            let with_subject = read[queries.clone()].iter().zip(queries);
            with_subject
                .filter(|(query, _)| hits_of(std::slice::from_ref(query)).any(|oid| oid == subject))
                .filter_map(|(_, query)| Some((first + query, u32::try_from(subject).ok()?)))
                .collect()
        };
        let record = |subject: usize| {
            let record = subjects.get(subject)?;
            let letters = record.archive_letters();
            Some(crate::report::query_bioseq::QueryRecordRef {
                believed: record.believed(),
                local_id: &record.internal_id,
                title: &record.title,
                length: letters.len(),
                letters,
                source: None,
            })
        };
        seen.note_made_titles(finds, &mut *refusals, reported, record, true)?;
        let live = (0..formats.len()).find(|&index| !refusals.refused(index));
        Ok(texts_of(live))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2203-2216
    /// NCBI makes the report that the format `index` of the run still holds (`document`, outfmt 13
    /// to 16) at the epilog: its warnings of the titles (`made_titles::RunTitles::epilog`).
    pub(super) fn arrive_at_epilog(
        &self,
        index: usize,
        program: &str,
        document: Option<&mut super::blast_xml::RunXml2>,
    ) {
        use crate::report::blast_xml::StructuredXml;
        let Some(document) = document.filter(|_| !self.subjects.is_empty()) else {
            return;
        };
        let mut hits = self.hits.borrow_mut();
        let warnings = hits.format(index).titles.epilog(0, 0, program);
        let texts = crate::report::made_titles::TitleTexts::of(warnings, |_| None);
        if let Some(arrival) = texts.held.first() {
            document.arrive(Some(arrival));
        }
    }

    /// The subject of record `index` as outfmt 0 shows it, `None` for one shown as a record read
    /// without `-parse_deflines` (`ParsedSubject::shown_as_record`).
    pub(crate) fn shown(&self, index: usize) -> Option<&crate::report::db_subject::ParsedSubject> {
        self.subjects
            .get(index)
            .and_then(Option::as_deref)
            .filter(|subject| !subject.shown_as_record())
    }

    /// The records of `records`. `pairwise` gets the parsed subjects first, for LOSAT's refusals of
    /// their titles in outfmt 0 to 4 (`db_subject::check_pairwise_records`, each such format's;
    /// their description lines are refused where a report prints them, `write_pairwise`), then
    /// come the refusals of their tabular ids, which name `program` (the running application's,
    /// `BlastxArgs::app`).
    pub(crate) fn of(
        records: &[FastaRecord],
        show_gis: bool,
        program: &str,
        pairwise: impl FnOnce(
            &[Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>],
        ) -> Result<()>,
    ) -> Result<Self> {
        let subjects = crate::report::db_subject::parsed_records(
            records
                .iter()
                .map(|record| (record.believed(), record.title.as_slice())),
            show_gis,
        );
        pairwise(&subjects)?;
        let refused = |subject: &crate::report::db_subject::ParsedSubject, problem: &str| {
            anyhow::anyhow!(
                "the subject record {} has {problem}, which is not supported by LOSAT's {program}",
                String::from_utf8_lossy(&subject.alignment_fasta())
            )
        };
        let tabular = subjects
            .iter()
            .map(|subject| {
                let Some(subject) = subject else {
                    return Ok(None);
                };
                let text = |bytes: Vec<u8>| String::from_utf8_lossy(&bytes).into_owned();
                let ids = subject
                    .tabular_ids(PROTEIN_SUBJECTS)
                    .map_err(|problem| refused(subject, problem))?;
                // A record's definition line is not looked up (`AllTabularIds::failed` is false).
                Ok(Some(RecordTabularIds {
                    ids: ids.map(|ids| ids.map(text)),
                    all_ids: subject
                        .all_tabular_ids(PROTEIN_SUBJECTS)
                        .map_err(|problem| refused(subject, problem))?
                        .ids,
                }))
            })
            .collect::<Result<_>>()?;
        Ok(Self {
            subjects,
            tabular,
            hits: std::cell::RefCell::default(),
            listing: crate::report::db_subject::ArchiveListing::default(),
        })
    }
}

impl ShownSubjects<'_> {
    /// The `-db` database's `Database:` lines.
    fn pairwise_database(&self) -> Option<&crate::report::pairwise::PairwiseDatabase> {
        match self {
            ShownSubjects::Fasta { .. } => None,
            ShownSubjects::Database { pairwise, .. } => Some(pairwise),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:289-290
// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:297-297
/// The reports of one query batch, the `queries_before` queries of the batches before it written
/// already. `stops`: the run stops after this batch (a later batch fails before its search), so
/// a document that holds each report back never writes the last query's
/// (`blast_xml::written_queries`). `xml_matrix`: where the run's XML formats fail for a matrix
/// name NCBI's XML does not know (`blast_xml::xml_matrix_failure`, decided once for the run, at the
/// run's query of `QueryScopes::xml_failing_query`). `query_scopes`: under `-parse_deflines`, the
/// run's scopes of the batch's queries, how NCBI's XML family formats show each query's result
/// (`QueryScopesFrom::xml_show`).
/// `pool`: the run's pool where no search runs on it while the batch is written
/// (`native::BatchRender`), whose threads format the pairwise reports (`x_pairwise_par::write`).
pub(crate) fn render_queries(
    writer: &mut crate::cli::NcbiOstream<'_>,
    stderr: &mut dyn Write,
    options: &ResolvedOptions,
    queries: &[FastaRecord],
    subjects: &[FastaRecord],
    shown: &ShownSubjects<'_>,
    batches: &mut [BatchResults],
    queries_before: usize,
    stops: bool,
    xml2: Option<&mut super::blast_xml::RunXml2>,
    xml_matrix: Option<crate::blastinput::query_batch::XmlFailingQuery>,
    query_scopes: Option<crate::blastinput::query_batch::QueryScopesFrom<'_>>,
    pool: Option<&crate::utils::threading::SearchPool<'_>>,
) -> Result<()> {
    sort_lists(batches, SubjectLoc::of(shown));
    render_queries_with(
        writer,
        stderr,
        options,
        queries,
        subjects,
        shown,
        batches,
        queries_before,
        stops,
        xml2,
        xml_matrix,
        query_scopes,
        pool,
        None,
    )
}

/// What LOSAT Web's `run_local` (`local.rs`) adds to the reports of one batch in one format.
pub(super) struct LocalReport<'a, 'p> {
    /// The format's observer (`api::local_blast::FormatProbe`).
    pub probe: Option<&'a mut crate::api::local_blast::FormatProbe<'p>>,
    /// The index of the batch's first reported HSP in the run's hit list.
    pub first_hsp: crate::api::local_blast::HspIndex,
    /// The batch's hits (`pairwise_hits`), when they are made already.
    pub hits: Option<&'a [crate::report::pairwise::PairwiseHit]>,
    /// What a refusal of the format's checks does (`FormatRefusal::check`); without a local
    /// report it fails the call.
    pub refusal: &'a mut crate::api::local_blast::FormatRefusal,
    /// The format's place among the search's formats (`QueryWarnings::for_report`); 0 without a
    /// local report (the command line's one format).
    pub report: usize,
    /// Where the format's `-html` posts go apart from its standard error
    /// (`QueryWarnings::with_html_posts`: the diagnostics of a later format, the call's receiver
    /// of a later search's, `local::write_run`).
    pub html_posts: Option<&'a mut dyn Write>,
}

/// Puts each batch of `batches`, whose subjects are `loc`'s, in the order of every report
/// (`BatchResults::put_in_report_order`: sorted by e-value, `-subject`'s HSPs mapped, once).
/// Each batch's report calls it before any format reads the lists (`render_queries`, the
/// archive's `native::ArchiveBatch::write`, `run_local`'s batch).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1574-1577
pub(super) fn sort_lists(batches: &mut [BatchResults], loc: SubjectLoc) {
    for batch in batches.iter_mut() {
        batch.put_in_report_order(loc);
    }
}

/// The reports of the formats `formats` of a database search (the command line's one, every
/// format of a library call) as line RG item X7 sorts them (`report::query_bioseq::FoundWriters`;
/// RPSTBLASTN's driver is BLASTX's).
pub(super) fn found_writers(
    formats: &[FoundFormat],
) -> crate::report::query_bioseq::FoundWriters<'static> {
    found_writers_of(formats, false)
}

/// What line RG item X7 reads of one format of a run to sort its report (`found_writers_of`):
/// copied out of the format's options, so that a run's later changes to them (the database's
/// masking, RPSTBLASTN's search) find no borrow.
#[derive(Clone, Copy)]
pub(super) struct FoundFormat {
    outfmt: u8,
    tabular: Option<&'static crate::report::tabular::TabularSpec>,
    rpstblastn: bool,
}

impl FoundFormat {
    /// The format of `options`.
    pub(super) fn of(options: &ResolvedOptions) -> Self {
        Self {
            outfmt: options.outfmt,
            tabular: options.tabular,
            rpstblastn: options.rpstblastn.is_some(),
        }
    }
}

/// The reports of every format `formats` of a run as line RG item X7 sorts them
/// (`report::query_bioseq::FoundWriters`); `subject_records`: a `-subject` run's, whose archive
/// (outfmt 11) writes every subject record's Bioseq (`FoundWriter::SubjectArchive`, line RG-XT
/// item X7-6).
fn found_writers_of(
    formats: &[FoundFormat],
    subject_records: bool,
) -> crate::report::query_bioseq::FoundWriters<'static> {
    use crate::report::query_bioseq::FoundWriter;
    crate::report::query_bioseq::FoundWriters {
        program: crate::blastinput::app::Program::Blastx,
        writers: formats
            .iter()
            .map(|format| match format.outfmt {
                11 if subject_records => FoundWriter::SubjectArchive,
                0 => FoundWriter::Pairwise,
                1..=4 => FoundWriter::Anchored,
                8 | 9 | 11 | 12 => FoundWriter::Annots,
                18 => FoundWriter::TaxReport,
                6 | 7 | 10 | 20 => FoundWriter::Table(format.tabular),
                17 => FoundWriter::Sam {
                    target_letters: false,
                },
                5 => FoundWriter::Xml,
                _ => FoundWriter::Structured,
            })
            .collect(),
        search_reads: crate::report::query_bioseq::SearchReads::None,
        // RPSTBLASTN keeps LOSAT's refusal of a find by an own or weak id, but in the pairwise
        // report (outfmt 0) and the query-anchored formats (outfmt 1 to 4), which write the found
        // query's Bioseq as BLASTX's (line RG item X7-3 PR-D: probe rg.rpstblastn.pd, the
        // profile's id `gnl|CDD|101` on a query); a call with another format would keep it for
        // all (the rule is the call's, `FoundWriters::view`), which no call reaches: RPSTBLASTN
        // runs only from the command line, with one `-outfmt` (`blastx::native`), and neither the
        // library nor the Web runs it (review rvM70 N3, Decision A).
        finds: if formats
            .iter()
            .any(|format| format.rpstblastn && !matches!(format.outfmt, 0..=4))
        {
            crate::report::query_bioseq::WrittenFinds::GeneratedOnly
        } else {
            crate::report::query_bioseq::WrittenFinds::All
        },
        alone: false,
        split: false,
    }
}

/// `found_writers` of a `-subject` run of the formats `formats`: every format of the run (the
/// command line's one, every format of a library call), as each writes a find, its archive
/// (outfmt 11) every subject record's Bioseq (`FoundWriter::SubjectArchive`, line RG-XT item
/// X7-6).
pub(super) fn subject_found_writers(
    formats: &[FoundFormat],
) -> crate::report::query_bioseq::FoundWriters<'static> {
    found_writers_of(formats, true)
}

/// The number of HSPs that the reports of `batches` show (`has_seqalign`).
pub(super) fn reported_hsps(batches: &[BatchResults], gapped: bool) -> usize {
    batches
        .iter()
        .flat_map(|batch| batch.queries.iter().flatten())
        .map(|list| list.hsps.iter().filter(|h| has_seqalign(h, gapped)).count())
        .sum()
}

/// How the end of the run at a tabular row where NCBI has no result (`report::tabular::RowStop`)
/// names its subject `oid` (`report::tabular::StoppedSubject`): a database sequence
/// (`failed_database_subject`) or a `-subject` record (`failed_record_title`).
pub(super) fn stopped_subject(
    shown: &ShownSubjects<'_>,
    subjects: &[FastaRecord],
    oid: usize,
    lineless: bool,
) -> crate::report::tabular::StoppedSubject {
    match shown {
        ShownSubjects::Database { reported, .. } => {
            crate::report::tabular::StoppedSubject::database(
                reported.oid(oid),
                reported.loads().thrown(oid),
                reported.parsed_subject(oid),
                lineless,
            )
        }
        ShownSubjects::Fasta { .. } => {
            crate::report::tabular::StoppedSubject::record(oid, subjects[oid].shown_id())
        }
    }
}

/// `render_queries`, with what `run_local` adds (`local`), of `batches` whose lists are in the
/// order of the reports (`sort_lists`).
#[allow(clippy::too_many_arguments)]
pub(super) fn render_queries_with(
    writer: &mut crate::cli::NcbiOstream<'_>,
    stderr: &mut dyn Write,
    options: &ResolvedOptions,
    queries: &[FastaRecord],
    subjects: &[FastaRecord],
    shown: &ShownSubjects<'_>,
    batches: &mut [BatchResults],
    queries_before: usize,
    stops: bool,
    xml2: Option<&mut super::blast_xml::RunXml2>,
    xml_matrix: Option<crate::blastinput::query_batch::XmlFailingQuery>,
    query_scopes: Option<crate::blastinput::query_batch::QueryScopesFrom<'_>>,
    pool: Option<&crate::utils::threading::SearchPool<'_>>,
    local: Option<LocalReport<'_, '_>>,
) -> Result<()> {
    let (probe, first_hsp, made_hits, mut refusal, html_posts) = match local {
        Some(local) => (
            local.probe,
            local.first_hsp,
            local.hits,
            Some(local.refusal),
            (local.report, local.html_posts),
        ),
        None => (None, 0, None, None, (0, None)),
    };
    // A check of the format's report before its rows: `false` where the format fails alone
    // (`FormatRefusal::check`), and writes nothing of the batch.
    let mut writes = |checked: Result<()>| match refusal.as_deref_mut() {
        Some(refusal) => refusal.check(checked),
        None => checked.map(|()| true),
    };
    if !options.gapped && options.outfmt != 18 && SubjectLoc::of(shown) == SubjectLoc::Interval {
        // The tabular reports (`ResolvedOptions::tabular_report`) write a subject's only HSP of
        // length 0 as NCBI's formatter reads its mapped alignment.
        let tabular = options
            .tabular_report()
            .is_some()
            .then_some(super::empty_rows::MappedTables { queries, subjects });
        if !writes(super::empty_rows::refuse_mapped_without_scores(
            batches,
            options.gapped,
            tabular,
            options.app.name(),
        ))? {
            return Ok(());
        }
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:286-287 (cited at
    // `native::reported_batch`)
    // `-subject`'s prefetch before the batch's reports, as `-db`'s (`native::batch_prefetch`): a
    // subject's Seq-align whose empty rows or remaining leading subject gap the mapper leaves
    // makes it write its warning (below).
    let prefetch = (SubjectLoc::of(shown) == SubjectLoc::Interval)
        .then(|| super::native::batch_prefetch(batches, options, SubjectLoc::Interval));
    // LOSAT's refusal of the `-subject` records that NCBI's scope takes for one where it looks
    // them up one by one (`db_subject::refuse_weak_batches`; the archive's in
    // `RecordsParsed::of`'s check, `native::run_inner` and `local::run_local`), of the hits of
    // this batch where its reports read them one by one, against those of the earlier batches.
    if let (ShownSubjects::Fasta { parsed, .. }, Some(prefetch)) = (shown, &prefetch) {
        if !parsed.subjects.is_empty()
            && !writes(parsed.refuse_weak_records(
                subjects,
                options,
                batches,
                prefetch,
                html_posts.0,
            ))?
        {
            return Ok(());
        }
    }
    if prefetch.as_ref().is_some_and(|prefetch| prefetch.fails) {
        stderr.write_all(&crate::algorithm::common::database::prefetch_warning(
            options.app_name(),
        ))?;
    }
    if options.pairwise_view().is_some() {
        return write_pairwise(
            writer,
            stderr,
            options,
            queries,
            subjects,
            shown,
            batches,
            query_scopes,
            made_hits,
            probe,
            first_hsp,
            pool,
            html_posts,
        );
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1444
    // BLAST XML (outfmt 5): the Iterations of the batch's queries; the header comes with the
    // first query of the run and the end of the document with the epilog. The XML2 and JSON
    // documents (outfmt 15 and 16) are the reports of the batch's queries through the run's
    // writer, whose start comes with the prolog and whose end with the epilog.
    if options.outfmt == 5 {
        return super::blast_xml::write_blastx_xml(
            writer,
            stderr,
            &mut crate::report::blast_xml::BlastXmlWriter::new(queries_before),
            options,
            queries,
            subjects,
            shown,
            batches,
            queries_before,
            stops,
            xml_matrix,
            query_scopes,
        );
    }
    if let Some(xml2) = xml2 {
        return super::blast_xml::write_blastx_xml(
            writer,
            stderr,
            xml2,
            options,
            queries,
            subjects,
            shown,
            batches,
            queries_before,
            stops,
            xml_matrix,
            query_scopes,
        );
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:690-698
    // The Seq-annot of each query with alignments (outfmt 8, 9 and 12), of the lists that
    // `PruneSeqalign` keeps (`BatchResults::shown_lists`); the structured report returns before
    // the query's warnings (blast_format.cpp:1431-1452, `ReportFormat::writes_query_warnings`).
    if let Some(serial) =
        crate::blastinput::app::ReportFormat::from_number(i32::from(options.outfmt))
            .and_then(crate::report::serial::SerialFormat::of)
    {
        let names = shown.seqalign_subjects();
        return super::seqalign::write_blastx_seqalign(
            serial, writer, stderr, options, queries, subjects, &names, batches,
        );
    }
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:78-81 (cited at
    // `report::tabular::TabularSpec::std`)
    // The tabular reports: the default outfmt 6 and 7 are the `std` fields and a tab of the
    // formatter (`CBlastTabularInfo`) that writes any field list, so one writer writes them all
    // (`tabular::write_blastx_tabular`, the shared rows of `report::tabular`) with the run's report
    // (`ResolvedOptions::tabular_report`); every other format returned above.
    let spec = options.tabular_report().ok_or_else(|| {
        anyhow::anyhow!(
            "internal error: outfmt {} has no tabular report",
            options.outfmt
        )
    })?;
    super::tabular::write_blastx_tabular(
        writer,
        stderr,
        options,
        spec,
        queries,
        subjects,
        shown,
        batches,
        query_scopes,
        probe,
        first_hsp,
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411-1420
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1569-1578
#[allow(clippy::too_many_arguments)]
fn write_pairwise(
    writer: &mut impl crate::report::ostream::ReportWrite,
    stderr: &mut dyn Write,
    options: &ResolvedOptions,
    queries: &[FastaRecord],
    subjects: &[FastaRecord],
    shown: &ShownSubjects<'_>,
    batches: &[BatchResults],
    query_scopes: Option<crate::blastinput::query_batch::QueryScopesFrom<'_>>,
    made_hits: Option<&[crate::report::pairwise::PairwiseHit]>,
    probe: Option<&mut crate::api::local_blast::FormatProbe<'_>>,
    first_hsp: crate::api::local_blast::HspIndex,
    pool: Option<&crate::utils::threading::SearchPool<'_>>,
    (report_index, html_posts): (usize, Option<&mut dyn Write>),
) -> Result<()> {
    use crate::report::pairwise::{
        write_blastx_pairwise_report, BlastpPairwiseQuery, BlastxPairwiseOptions, PairwiseConfig,
    };
    let mut qinfo = Vec::new();
    // The posts before each query's report (`QueryWarnings`: after the report written so far).
    let mut warnings = Vec::new();
    // The texts of the subjects that each query's report reads one by one, which the writer
    // places where it reads each (`ShownSubjects::query_reads`).
    let mut reads = Vec::new();
    let repeats = crate::blastinput::query_batch::repeat_slice_from(query_scopes);
    for batch in batches {
        for qidx in 0..batch.queries.len() {
            let absolute = batch.query_ordinal + qidx;
            let query = &queries[absolute];
            let first = (qidx * 6..qidx * 6 + 6).find(|&c| batch.parameters[c].valid);
            let stat = first.map(|c| &batch.parameters[c]);
            let query_length = if repeats.is_empty() {
                query.placement().length
            } else {
                query.bioseq_length()
            };
            qinfo.push(BlastpPairwiseQuery {
                // The footer's Karlin blocks (`write_translated_query_footer`).
                valid: first.is_some(),
                batch_skipped: batch.search_skipped,
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:630-637
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:732-743
                query_name: query.query_line().into_owned(),
                // The query record's length, also with `-query_loc`; of the earlier record whose
                // Bioseq the scope finds for a query read past it.
                query_length,
                ungapped_karlin: stat.map_or(batch.parameters[qidx * 6].ungapped, |p| p.ungapped),
                effective_search_space: stat.map_or(0, |p| p.search_space),
            });
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1450-1452
            let mut query_warnings =
                if query_may_warn(options, query, batch.search_skipped, !repeats.is_empty()) {
                    query_warning_cold(options, query, batch.search_skipped, repeats.get(absolute))
                } else {
                    Vec::new()
                };
            query_warnings.extend_from_slice(shown.query_fetches(batch.query_ordinal + qidx));
            warnings.push(crate::report::diag_log::Posts::of_lines(query_warnings));
            reads.push(shown.query_reads(batch.query_ordinal + qidx).clone());
        }
    }
    // Under `-html` the rows' masks of each hit (`HtmlRowMasks`, the spans of outfmt 0), made with
    // the rows: the hits made for the caller (`made_hits`, the same rows) are made again with them.
    let mut html_masks = options.html.is_some().then(Vec::new);
    let made;
    let hits = match made_hits {
        Some(hits) if html_masks.is_none() => hits,
        _ => {
            made = pairwise_hits(
                options,
                queries,
                subjects,
                shown,
                batches,
                html_masks.as_mut(),
            )?;
            &made
        }
    };
    let report = pairwise_metadata(options, subjects, shown);
    // The description line of each subject with hits: the title that `GenerateDefline` makes
    // (`Unknown` where it throws), or a sequence's with parsed Seq-ids
    // (`database_description_label`), as the other programs' (D2 of line RG T7: no longer the
    // record's first word and rest); the others are not shown.
    let ids: Vec<crate::report::pairwise::DescriptionLabel> = match shown {
        ShownSubjects::Fasta { parsed, .. } => {
            let mut reported = vec![false; subjects.len()];
            for hit in hits {
                if let Some(seen) = reported.get_mut(hit.hit.s_idx as usize) {
                    *seen = true;
                }
            }
            subjects
                .iter()
                .enumerate()
                .map(|(index, s)| {
                    if !reported[index] {
                        return Default::default();
                    }
                    crate::report::pairwise::database_description_label(
                        &s.title,
                        &crate::report::defline::UNNAMED_SOURCE,
                        parsed.shown(index),
                        PROTEIN_SUBJECTS,
                        false,
                    )
                })
                .collect()
        }
        ShownSubjects::Database { reported, .. } => reported.descriptions(),
    };
    // The titles of a subject set's records, whose alignment headings `GenerateDefline` makes.
    let record_titles: Vec<&[u8]> = match shown {
        ShownSubjects::Fasta { .. } => subjects.iter().map(|s| s.title.as_slice()).collect(),
        ShownSubjects::Database { .. } => Vec::new(),
    };
    let database = match shown {
        ShownSubjects::Fasta { .. } => None,
        ShownSubjects::Database {
            pairwise, reported, ..
        } => Some((
            *pairwise,
            reported.stored_titles(),
            reported.parsed(),
            reported.sources(),
            // The search skips no HSP (`BlastxDatabaseSubjects`).
            None,
        )),
    };
    let records_parsed = match shown {
        ShownSubjects::Fasta { parsed, .. } => parsed.subjects.as_slice(),
        ShownSubjects::Database { .. } => &[],
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:247-249
    let view = options
        .pairwise_view()
        .expect("a pairwise report is outfmt 0 to 4");
    // The records that the pairwise report (outfmt 0) and the query-anchored formats (outfmt 1
    // to 4) write in the places of the reported sequences whose Bioseq NCBI's scope finds as a
    // query (line RG item X7-3, `found_records`).
    let found_list = found_records(shown, hits, options.show_gis);
    let found = crate::report::pairwise::FoundRecords::new(&found_list);
    // Before any byte of the batch's report (the prolog and the earlier batches, which come
    // before, are NCBI's own prefix), the refusals of what the description lines show
    // (`common::database::refuse_described_lines`, line RG-KB item 12 review 1; of the `-subject`
    // records whose ids `-parse_deflines` read, `refuse_described_records`, review 2) and those of
    // the description lines of outfmt 0 to 4 (line RG T3c, item X7-1): a reported database
    // sequence whose display id NCBI's scope finds as a query of its batch
    // (`common::database::refuse_display_ids_of_queries`, as BLASTN's and TBLASTN's): NCBI
    // shows the query's title there. The Seq-align ids are checked per batch
    // (`report::query_bioseq::check`, `native::reported_batch`).
    if !records_parsed.is_empty() {
        crate::algorithm::common::database::refuse_described_records(
            queries.len(),
            |q_idx| {
                hits.iter()
                    .filter(|hit| hit.hit.q_idx as usize == q_idx)
                    .map(|hit| hit.hit.s_idx)
                    .collect()
            },
            |q_idx| {
                Ok(crate::report::pairwise::blastp_described_subjects(
                    (view.report_sort(options.report_sort()), false),
                    None,
                    options.num_descriptions as usize,
                    q_idx,
                    hits,
                    crate::report::db_subject::rank_search_joins(records_parsed),
                ))
            },
            records_parsed,
            PROTEIN_SUBJECTS,
            options.program().refusal,
        )?;
    }
    if let ShownSubjects::Database { reported, .. } = shown {
        let (parsed, finds) = (reported.parsed(), reported.reported_finds());
        let described = |q_idx: usize| {
            Ok(crate::report::pairwise::blastp_described_subjects(
                (view.report_sort(options.report_sort()), false),
                None,
                options.num_descriptions as usize,
                q_idx,
                hits,
                crate::report::db_subject::rank_search_joins(parsed),
            ))
        };
        // Asked only where a sequence has a description line that LOSAT refuses.
        crate::algorithm::common::database::refuse_described_lines(
            queries.len(),
            |q_idx| {
                hits.iter()
                    .filter(|hit| hit.hit.q_idx as usize == q_idx)
                    .map(|hit| hit.hit.s_idx)
                    .collect()
            },
            described,
            parsed,
            |rank| reported.loads().load(rank as usize),
            |rank| reported.oid(rank as usize),
            PROTEIN_SUBJECTS,
            options.program().refusal,
        )?;
        let mut reported_ranks: Vec<Vec<u32>> = vec![Vec::new(); queries.len()];
        for hit in hits {
            let ranks = &mut reported_ranks[hit.hit.q_idx as usize];
            if !ranks.contains(&hit.hit.s_idx) {
                ranks.push(hit.hit.s_idx);
            }
        }
        let ids: Vec<&str> = queries
            .iter()
            .map(|query| query.internal_id.as_str())
            .collect();
        let scopes = crate::blastinput::query_batch::AnchoredBatchScopes::of_local_ids(
            &ids,
            batches
                .iter()
                .map(|batch| batch.query_ordinal..batch.query_ordinal + batch.queries.len())
                .collect(),
        );
        crate::algorithm::common::database::refuse_display_ids_in_run_scopes(
            0..queries.len(),
            |q_idx| std::mem::take(&mut reported_ranks[q_idx]),
            |q_idx| {
                // The pairwise report writes the found query's record or title in a subject's
                // place (`found`, line RG item X7-3), checked here as a shown title
                // (`check_shown_parsed_subject`, as BLASTP's): no taxid of its own is fetched
                // (a query's record, or the subject's, whose heading `check_pairwise_parsed`
                // checked with the database's taxonomy); a sequence whose record is a holder's
                // stays refused (`ReportedFinds::holds_other`, line DBID hr2dl D-6, as every
                // program's).
                crate::algorithm::common::database::pairwise_unshown_ranks(
                    described(q_idx)?,
                    |rank| finds.holds_other(rank as usize),
                    |rank| found.record(q_idx, rank).map(|record| &**record),
                    (PROTEIN_SUBJECTS, false),
                    |rank| reported.oid(rank as usize),
                    options.program().refusal,
                )
            },
            parsed,
            |rank| reported.oid(rank as usize),
            (query_scopes, &scopes),
            options.program().refusal,
        )?;
    }
    let config = PairwiseConfig {
        program: "blastx".into(),
        protein_matrix: options.scoring,
        line_length: options.formatting.line_length(),
        // `-sorthits` for every view, `-sorthsps` for outfmt 0 only (NCBI's warning for the others,
        // `PairwiseView::report_sort`).
        sort: view.report_sort(options.report_sort()),
        view,
        html: options.html.as_ref().map(|links| {
            let oids: &[crate::seqdb::Oid] = match shown {
                ShownSubjects::Database { reported, .. } => reported.oids(),
                ShownSubjects::Fasta { .. } => &[],
            };
            crate::report::html_ids::HtmlReport::new(links, oids.iter().copied())
        }),
        ..PairwiseConfig::default()
    };
    // The sequences of the query-anchored sections of outfmt 1 to 4 (line RG T3c), made once;
    // a reported sequence whose Bioseq NCBI's scope finds as a query reads that query's
    // (`found`, `ReportedFinds`, line RG item X7-3).
    let finds = shown.reported_finds();
    let anchored = (view != crate::report::pairwise::PairwiseView::Pairwise).then(|| {
        super::anchored::AnchoredSequences {
            queries,
            subjects,
            names: shown.seqalign_subjects(),
            show_gis: options.show_gis,
            query_masks: super::anchored::AnchoredSequences::query_masks(queries, batches),
            subject_masks: match db_subject_masks(shown, hits) {
                Some(masks) => masks,
                None if subjects.iter().any(FastaRecord::has_lowercase_runs) => {
                    super::x_soft_subject::x_subject_masks(hits, subjects)
                }
                None => Default::default(),
            },
            code: crate::algorithm::tblastx::report::DisplayCode::new(
                &crate::utils::genetic_code::GeneticCode::from_id(options.query_gencode),
            ),
            found: crate::report::pairwise::AnchoredFinds::new(queries.len(), found, finds, true),
        }
    });
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2061-2072
    // Before the report's first byte, a query whose own Bioseq NCBI's scope finds for a reported
    // sequence that its section aligns (line RG item X7-3): its merge keeps that sequence's rows
    // on the query's (`fPreserveRows`) and NCBI BLAST+ aborts on some
    // (`pairwise::anchored_section_stop`, blast_formatter's too; one that throws first is written
    // by the section, NCBI's prefix and then its exception). Asked only where the scope finds a
    // reported sequence (`found`), so an ordinary run asks nothing.
    if let (Some(sequences), ShownSubjects::Database { reported, .. }) = (anchored.as_ref(), shown)
    {
        sequences.found.refuse_aborts(
            view,
            options.report_sort(),
            options.num_alignments as usize,
            |_| crate::report::pairwise::SectionRows::Blastx,
            (
                hits,
                reported.stored_titles(),
                reported.parsed(),
                Some(reported.loads()),
            ),
            |q_idx| queries[q_idx].seq_loc_believed(),
            options.app.name(),
        )?;
    }
    // The queries' gapped K where a batch gives its own (`BatchResults::gapped_k`), in the
    // reports' order of the queries; the table's K elsewhere.
    let query_gapped_k: Option<Vec<f64>> = batches
        .iter()
        .any(|batch| batch.gapped_k.is_some())
        .then(|| {
            batches
                .iter()
                .flat_map(|batch| match &batch.gapped_k {
                    Some(gapped_k) => gapped_k.clone(),
                    None => vec![report.gapped_karlin.k; batch.queries.len()],
                })
                .collect()
        });
    // The warnings of each query and the texts of its subjects' reads, at the shared writer's places
    // (`QueryWarnings::before_query`, `subject_read`), and NCBI's posts of each read of a reported
    // sequence's definition line (`title_read`).
    let mut warnings =
        crate::report::query_warnings::QueryWarnings::of_posts(&warnings, None, stderr)
            .with_subject_reads(&reads)
            .for_report(report_index)
            .with_html_posts(html_posts.map(|posts| posts as &mut dyn Write))
            .with_title_decodes(shown.title_decodes());
    // A subject set's subjects are all loaded.
    let every_loaded = crate::report::db_subject::HitLoads::default();
    write_blastx_pairwise_report(
        hits,
        writer,
        Some(&mut warnings),
        &config,
        &qinfo,
        &ids,
        &report,
        &BlastxPairwiseOptions {
            word_threshold: options.threshold,
            gapped: options.gapped,
            sum_stats: options.sum_stats,
            num_descriptions: options.num_descriptions as usize,
            num_alignments: options.num_alignments as usize,
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1542
            // `-subject`'s Seq-loc mapper rewrites the engine's Seq-aligns (`s_RemapToSubjectLoc`).
            subject_mapper: database.is_none(),
        },
        database,
        records_parsed,
        &record_titles,
        found,
        query_gapped_k.as_deref(),
        probe,
        first_hsp,
        anchored
            .as_ref()
            .map(|sequences| sequences as &dyn crate::report::query_anchored::ReportSequences),
        pool.and_then(crate::report::x_pairwise_par::pool),
        html_masks.as_deref(),
        match shown {
            ShownSubjects::Fasta { .. } => &every_loaded,
            ShownSubjects::Database { reported, .. } => reported.loads(),
        },
    )
    .map_err(|error| crate::report::pairwise::empty_rows_stop(error, options.app.name()))?;
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2279-2331
/// The records that the pairwise report (outfmt 0) writes in the places of the reported database
/// sequences of `hits` (`report::pairwise::FoundRecords`, line RG item X7-3), by (query, subject
/// index), ascending: those of the one owner, `report::pairwise::ReportedFinds::records`, of the
/// pairs of `hits` (each by its Bioseq's molecule). Empty where the scope finds and describes none,
/// which costs one test.
fn found_records(
    shown: &ShownSubjects<'_>,
    hits: &[crate::report::pairwise::PairwiseHit],
    show_gis: bool,
) -> Vec<crate::report::pairwise::FoundRecord> {
    shown.reported_finds().records(
        hits.iter().map(|hit| (hit.hit.q_idx, hit.hit.s_idx)),
        show_gis,
    )
}

/// The hits of the HSPs that the reports of `batches` show (`has_seqalign`), in the order of the
/// reports (the lists sorted by e-value, `sort_lists`); `q_idx` is the query's index in `queries`.
/// Outfmt 0 writes them (`write_pairwise`), and LOSAT Web's `run_local` hands them to its caller.
/// Under `-html` (`html_masks`) each hit's rows' masks are added to `html_masks` in the same order
/// (`report::pairwise::HtmlRowMasks`).
pub(super) fn pairwise_hits(
    options: &ResolvedOptions,
    queries: &[FastaRecord],
    subjects: &[FastaRecord],
    shown: &ShownSubjects<'_>,
    batches: &[BatchResults],
    mut html_masks: Option<&mut Vec<crate::report::query_anchored::HspMasks>>,
) -> Result<Vec<crate::report::pairwise::PairwiseHit>> {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:982-986
    let code = crate::utils::genetic_code::GeneticCode::from_id(options.query_gencode);
    use crate::common::Hit;
    use crate::report::pairwise::{PairwiseHit, SumN};
    let mut hits = Vec::new();
    let finds = shown.reported_finds();
    // The rows' masks, kept from row to row (`query_row_masks`).
    let mut row_masks = crate::report::query_anchored::HspMasks::default();
    for batch in batches {
        for (qidx, lists) in batch.queries.iter().enumerate() {
            let absolute = batch.query_ordinal + qidx;
            let query = &queries[absolute];
            // The query's place in its Bioseq, once per query (`FastaRecord::bioseq_placement`).
            let query_place = query.bioseq_placement();
            // The query's masks (as the query-anchored reports read them), by frame.
            let query_masks = if lists.is_empty() {
                Vec::new()
            } else {
                masks_by_frame(&super::anchored::query_record_masks(batch, qidx, query))
            };
            for list in lists {
                let subject = &subjects[list.oid];
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2279-2331
                // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:162-176
                // A database sequence whose Bioseq NCBI's scope finds as a query of the batch by
                // its Seq-align id (`ReportedSubjects::seen_of`, line RG item X7-3): its rows read
                // that query's letters, nucleotides as they are in the protein row's place (`-`
                // past their end), whose identities and positives the counts recount, and
                // `Length=` that query's length (probe ix73 d3, `m.blastx.*.f0`). A `-subject`
                // record in whose place the scope gives another reads that one's, whole where
                // `-subject_loc` cut both: the HSPs' offsets count from the interval's start.
                let found = finds.of(absolute, list.oid);
                let (subject_letters, subject_length) = match found {
                    Some(found) => (
                        found.letters_from(subject.placement().offset),
                        found.length(),
                    ),
                    None => (&subject.sequence[..], subject.placement().length),
                };
                // Whether the rows' Seq-ids match (`seqid::relation::row_matches`): a query mask
                // that misses the query's row then goes through the subject's (`query_row_masks`).
                let pair = !query_masks.is_empty()
                    && crate::seqid::relation::row_matches(
                        query.seq_id(),
                        shown.seq_id(list.oid, subjects),
                    );
                for hsp in &list.hsps {
                    if !has_seqalign(hsp, options.gapped) {
                        continue;
                    }
                    let (a, counts) = counted_alignment(
                        hsp,
                        (subject, subject_letters),
                        query,
                        query_place,
                        &code,
                        options.scoring,
                    )?;
                    let raw = &hsp.hsp;
                    // The report's hit is the HSP's Seq-align, so its offsets end where the
                    // Seq-align does (`Hsp::seqalign_ends`); their one reader here is
                    // `PairwiseHit::rows_empty`, NCBI's `CSeq_align::GetSeqRange` on these rows.
                    let (q_end, s_end) = hsp.seqalign_ends();
                    let len = a.qseq.len();
                    let hit = Hit {
                        identity: 100.0 * counts.identity as f64 / len as f64,
                        length: len,
                        mismatch: counts.mismatches(&a),
                        gapopen: a.gap_opens,
                        q_start: usize::try_from(a.qstart)?,
                        q_end: usize::try_from(a.qend)?,
                        s_start: usize::try_from(a.sstart)?,
                        s_end: usize::try_from(a.send)?,
                        e_value: hsp.evalue,
                        bit_score: hsp.bit_score,
                        num_ident: counts.identity,
                        query_frame: i32::from(a.frame),
                        // The Bioseq's, which the frame is read in.
                        query_length: query_place.length,
                        q_idx: u32::try_from(absolute)?,
                        s_idx: u32::try_from(list.oid)?,
                        raw_score: raw.score,
                        sort_query_offset: usize::try_from(raw.q_start)?,
                        sort_query_end: usize::try_from(q_end)?,
                        sort_subject_offset: usize::try_from(raw.s_start)?,
                        sort_subject_end: usize::try_from(s_end)?,
                        has_sort_offsets: true,
                        gap_info: Some(hsp.edit_script.clone()),
                        num_positives: counts.positive,
                    };
                    hits.push(PairwiseHit {
                        hit,
                        query_seq: Some(a.qseq),
                        subject_seq: Some(a.sseq),
                        query_frame: Some(a.frame),
                        subject_frame: None,
                        positives: Some(counts.positive),
                        gaps: Some(a.gaps),
                        subject_length: Some(subject_length),
                        // A database sequence's description line is made from its stored
                        // title alone (`ReportedSubjects::descriptions`).
                        subject_title: match shown {
                            ShownSubjects::Fasta { parsed, .. }
                                if parsed.shown(list.oid).is_some() =>
                            {
                                None
                            }
                            // The library's `Hit::subject_title` (no report reads it),
                            // `protein product` of an empty title.
                            ShownSubjects::Fasta { .. } if subject.title.is_empty() => {
                                Some("protein product".to_owned())
                            }
                            ShownSubjects::Fasta { .. } => {
                                crate::blastinput::fasta_reader::hit_subject_title(&subject.title)
                            }
                            ShownSubjects::Database { .. } => None,
                        },
                        comp_adjust_method: Some(u8::try_from(hsp.composition_method)?),
                        sum_n: Some(SumN::Linked(hsp.num)),
                        subject_stored_gaps: a.subject_stored_gaps,
                        query_stored_gaps: crate::report::row_letters::ColumnRuns::new(),
                        query_case: Default::default(),
                        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:530-531
                        // The Seq-align's `num_ident` (`seqalign::query_records`): the engine's
                        // identities on the unmasked query frame (`statistics::identity_and_positive`),
                        // not those of the rows (`a.identity`), which the display's translation
                        // and the subject's stored gap characters make.
                        seqalign_num_ident: hsp.identity as i64,
                        edge: crate::report::pairwise::PairwiseEdge::Normal,
                    });
                    lower_row_masks(
                        hits.last_mut().expect("pushed hit"),
                        &query_masks,
                        pair,
                        &mut row_masks,
                        html_masks.as_deref_mut(),
                    );
                    // The model of the reads sorts by `hsp_scores` of the batch's query length
                    // without the rows (`ReportedSubjects::fetch_by_query`): the row's values
                    // where the records' offsets move nothing.
                    debug_assert!(
                        query.placement().offset != 0
                            || subject.placement().offset != 0
                            || hsp_scores(hsp, batch.prepared.original_lengths[qidx]).ok()
                                == hits.last().map(crate::report::hit_sort::HspScores::of),
                        "BLASTX hsp_scores differs from its row"
                    );
                }
            }
        }
    }
    // `-lcase_masking`: the subject rows show their records' lower case too (x_soft_subject.rs), in
    // outfmt 0 and in the hits that LOSAT Web's `run_local` hands out, as the query rows do.
    // A `-subject_loc` subject can show runs of its record outside the interval
    // (`FastaRecord::archive_lowercase_runs`). `-db_soft_mask` and `-db_hard_mask`: the stored
    // masks by NCBI's Seq-id (`ReportedSubjects::shown_db_masks`).
    // A subject's mask goes through the query's row where their Seq-ids match (`RowPairs`).
    let pairs = |hits: &[PairwiseHit]| {
        crate::seqid::relation::RowPairs::of(
            hits.iter().map(|hit| (hit.hit.q_idx, hit.hit.s_idx)),
            |q_idx| queries[q_idx as usize].seq_id(),
            |s_idx| shown.seq_id(s_idx as usize, subjects),
        )
    };
    if let Some(masks) = db_subject_masks(shown, &hits) {
        let pairs = pairs(&hits);
        super::x_soft_subject::x_set_subject_row_masks(&mut hits, &masks, &pairs, html_masks);
    } else if subjects.iter().any(FastaRecord::has_lowercase_runs) {
        let kept = super::x_soft_subject::x_subject_masks(&hits, subjects);
        let pairs = pairs(&hits);
        super::x_soft_subject::x_set_subject_row_masks(&mut hits, &kept, &pairs, html_masks);
    }
    Ok(hits)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:936-951
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2500-2503
// The masks a row shows are those labelled with the row's frame in the record; a mask keeps
// the frame of the context it was found in, which counts from the ends of the searched letters.
// With `-query_loc` the two can differ, and NCBI then shows the masks of another frame's context
// on the row (the TBLASTX display, `tblastx::report::shown_query_masks`).
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:593-595
// A position's column in its segment is its distance from the segment's first position divided
// by the row's width (three nucleotides a residue here), counted from the segment's end on the
// minus strand.
/// The outfmt 0 query row `row` of a display alignment (`DisplayAlignment::qseq`, of the 1-based
/// record positions `ends`, `qstart` and `qend`, shown on the frame `frame`) with its masks in
/// lower case, which it sets as row 0 of `masks` (`HspMasks`, the rows' builder's, which keeps
/// its buffers from row to row): the query's masks of the row's shown frame (`query_masks`,
/// `masks_by_frame`; record positions) at the row's columns of `x_FillLocList`
/// (`query_anchored::fill_row_loc_list`: the row's nucleotides from its first to its last, three
/// a residue, on the strand of its ends, `LocRow::of_ends`), in the masks' order, which
/// `x_OutputSeq` puts in lower case. The shown frame is the row's but on a minus row past the end
/// of blast_formatter's query record read now shorter than the one searched
/// (`report::pairwise::shown_frame`), whose masks are those of that frame. A mask of another
/// frame never shows on the row (`x_OutputSeq` passes over it), so the row does not hold it. The
/// row comes back so, as the hit records that the library API and LOSAT Web hand out show it. An
/// HSP without query letters (an ungapped HSP of length 0, `-window_size 0`) has no mask. A `-`
/// at a column of `stored` (`PairwiseHit::query_stored_gaps`: a column where the row has letters
/// that its Bioseq does not give, as blast_formatter's protein Bioseq of a query row past its
/// end) is a residue of the row. `subject` is the subject's row where the rows' Seq-ids match: a
/// mask that misses the query's row and meets the subject's range goes to its columns
/// (`x_FillLocList` takes the first row whose id matches, line RG-KB item 12d).
fn query_row_masks<R: Fn(usize) -> bool>(
    row: String,
    ends: (usize, usize),
    (frame, stored): (i8, &crate::report::row_letters::ColumnRuns),
    query_masks: &[(i8, MaskSeek<u32>)],
    subject: Option<crate::report::query_anchored::LocRow<'_, R>>,
    masks: &mut crate::report::query_anchored::HspMasks,
) -> String {
    let Some((_, seek)) = query_masks
        .iter()
        .find(|(masks_frame, _)| *masks_frame == frame)
    else {
        return row;
    };
    if row.is_empty() {
        return row;
    }
    let letters = row.as_bytes();
    // The row's range and strand are those of its ends (`LocRow::of_ends`): the search
    // (`query_endpoints`) and blast_formatter (`hsp_core`) write a minus frame's ends down from
    // the high end, so their direction is the frame's sign, also on a minus row past the end of
    // blast_formatter's record, where the shown frame `frame` (-1, 0 or +1) picks only the masks. An
    // archive's row of no strand (frame 0, which NCBI's programs do not write) is a plus-strand
    // row, as `IsPositiveStrand` reads it. A stored `-` is a residue of the query (in order).
    let query_row = crate::report::query_anchored::LocRow::of_ends(
        letters,
        crate::report::query_anchored::shown_residue(letters, stored),
        ends,
        3,
    );
    // The query's positions are `int`s (`u32` here).
    let range = (query_row.seq_range.0 as u32, query_row.seq_range.1 as u32);
    // The query's masks lie at a query's positions (`u32`): a subject's row past them meets
    // none, and one that ends past them meets those that it meets up to there.
    let also = subject.as_ref().and_then(|subject| {
        Some((
            u32::try_from(subject.seq_range.0).ok()?,
            u32::try_from(subject.seq_range.1).unwrap_or(u32::MAX),
        ))
    });
    masks.add_meeting(seek, range.0, range.1, also, |from, to| (from, to, frame));
    masks.set_row_met(0, frame, query_row, subject);
    if masks.row(0).is_none() {
        return row;
    }
    let mut row = row.into_bytes();
    masks.lower_row(0, &mut row);
    String::from_utf8(row).expect("ASCII alignment row")
}

/// One row's step of the pairwise rows' masks, as BLASTX's search (`pairwise_hits`) and
/// blast_formatter take it: the hit's query row of its record positions (`q_start`, `q_end`) and
/// frame with the masks of its shown frame in its record of `query_length` nucleotides
/// (`PairwiseHit::shown_query_frame`; the search's row lies inside its record, where it is the
/// row's frame) in lower case (`query_row_masks`, through the subject's row where `pair` says the
/// rows' Seq-ids match); the rows' one `HspMasks` (`row_masks`) is cleared at each row
/// under `-html`, where the row's masks then go to `html_masks` (the rows' order). The lists are
/// otherwise left to the next row (`query_anchored::output_seq`).
#[inline]
pub(crate) fn lower_row_masks(
    hit: &mut crate::report::pairwise::PairwiseHit,
    query_masks: &[(i8, MaskSeek<u32>)],
    pair: bool,
    row_masks: &mut crate::report::query_anchored::HspMasks,
    html_masks: Option<&mut Vec<crate::report::query_anchored::HspMasks>>,
) {
    if html_masks.is_some() {
        row_masks.clear();
    }
    let stored = &hit.subject_stored_gaps;
    let subject_row = hit
        .subject_seq
        .as_deref()
        .map(str::as_bytes)
        .filter(|sseq| pair && !sseq.is_empty())
        .map(|sseq| {
            crate::report::query_anchored::LocRow::of_ends(
                sseq,
                // A stored `-` is a residue of the subject (in order).
                crate::report::query_anchored::shown_residue(sseq, stored),
                (hit.hit.s_start, hit.hit.s_end),
                1,
            )
        });
    if let Some(shown) = hit.shown_query_frame(hit.hit.query_length) {
        if let Some(row) = hit.query_seq.take() {
            hit.query_seq = Some(query_row_masks(
                row,
                (hit.hit.q_start, hit.hit.q_end),
                (shown, &hit.query_stored_gaps),
                query_masks,
                subject_row,
                row_masks,
            ));
        }
    }
    if let Some(table) = html_masks {
        table.push(row_masks.copy_rows());
    }
}

/// The masks `masks` of a query (every frame's, `anchored::query_record_masks`) by frame, each
/// frame's in their order, arranged for the scans of the rows (`MaskSeek`): a row reads only its
/// frame's masks (`query_row_masks`).
#[inline]
pub(crate) fn masks_by_frame(
    masks: &[crate::report::query_anchored::Mask],
) -> Vec<(i8, MaskSeek<u32>)> {
    if masks.is_empty() {
        return Vec::new();
    }
    let mut frames = [0i8; 8];
    let mut n = 0usize;
    for &(_, _, frame) in masks {
        if !frames[..n].contains(&frame) && n < frames.len() {
            frames[n] = frame;
            n += 1;
        }
    }
    frames[..n]
        .iter()
        .map(|&frame| {
            let of_frame = masks
                .iter()
                .filter(|mask| mask.2 == frame)
                .map(|&(from, to, _)| (from, to));
            (frame, MaskSeek::new(of_frame))
        })
        .collect()
}

/// The subject masks of a search with `-db_soft_mask` or `-db_hard_mask` that the rows `hits`
/// show (`ReportedSubjects::shown_db_masks`); `None` for any other search.
fn db_subject_masks(
    shown: &ShownSubjects<'_>,
    hits: &[crate::report::pairwise::PairwiseHit],
) -> Option<std::collections::HashMap<(u32, u32), Vec<(i32, i32)>>> {
    match shown {
        ShownSubjects::Database { reported, .. } => reported.shown_db_masks(hits),
        ShownSubjects::Fasta { .. } => None,
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:226-244
fn pairwise_metadata(
    options: &ResolvedOptions,
    subjects: &[FastaRecord],
    shown: &ShownSubjects<'_>,
) -> crate::report::pairwise::BlastpPairwiseReport {
    use crate::{
        config::ProteinScoringSpec,
        report::pairwise::BlastpPairwiseReport,
        stats::{spouge::lookup_protein_gumbel_params, tables::lookup_protein_params},
    };
    let scoring = ProteinScoringSpec {
        matrix: options.scoring,
        gap_open: options.gap_open,
        gap_extend: options.gap_extend,
    };
    // A database's lines come from `ShownSubjects::pairwise_database`; these fields serve
    // `-subject` (the Gumbel block's printed numbers do not depend on the length).
    let (database_name, num_sequences, total) = match shown {
        // NCBI's `Int8` counts (`PairwiseDatabase`); a FASTA set's records are held in memory.
        ShownSubjects::Fasta { path, .. } => (
            crate::report::pairwise::subject_set_definition(path),
            subjects.len() as i64,
            subjects.iter().map(|s| s.sequence.len() as i64).sum(),
        ),
        ShownSubjects::Database { name, pairwise, .. } => (
            name.to_vec(),
            pairwise.num_sequences,
            pairwise.total_letters,
        ),
    };
    BlastpPairwiseReport {
        version: crate::wording::REPORT_VERSION.into(),
        database_name,
        database_num_sequences: num_sequences,
        database_total_letters: total,
        matrix_name: Some(options.matrix.clone()),
        gap_open: options.gap_open,
        gap_extend: options.gap_extend,
        word_threshold: 0.0,
        window_size: options.window_size,
        // An ungapped search's gap costs need not be in the matrix's table (`args.rs`): it has no
        // gapped block (the report prints the ungapped one only).
        gapped_karlin: if options.gapped {
            lookup_protein_params(&scoring)
        } else {
            Default::default()
        },
        gumbel: options.has_gumbel_block().then(|| {
            lookup_protein_gumbel_params(&scoring, total)
                .expect("the gap costs are in the matrix's table (`args.rs`)")
        }),
        gapped: options.gapped,
        show_linked_set_size: !options.gapped && options.sum_stats,
        // BLASTX's sections read the counts of `BlastxPairwiseOptions` (`write_blastx_pairwise_report`).
        num_descriptions: usize::MAX,
        num_alignments: usize::MAX,
        ancillary: None,
    }
}
// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:254-254
/// The prolog of a format (`options`), whose warnings go to `diagnostics` and the posts of its
/// `-html` references where `query_warnings::html_posts_sink` sends them: `html_posts`, else
/// `diagnostics`.
pub(crate) fn write_prolog(
    writer: &mut impl crate::report::ostream::ReportWrite,
    diagnostics: &mut dyn Write,
    html_posts: Option<&mut dyn Write>,
    options: &ResolvedOptions,
    subjects: &[FastaRecord],
    shown: &ShownSubjects<'_>,
) -> Result<()> {
    if options.pairwise_view().is_some() {
        crate::report::pairwise::write_blastx_prolog(
            writer,
            options.program().upper,
            &pairwise_metadata(options, subjects, shown),
            shown.pairwise_database(),
            options.html.as_deref().map(|links| {
                let posts = crate::report::query_warnings::html_posts_sink(
                    html_posts.map(|posts| posts as &mut dyn Write),
                    &mut *diagnostics,
                );
                (links, posts)
            }),
        )?;
    }
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:160-163
    // Outfmt 20's line of the field names, after its formatter's warning
    // (`tabular::write_prolog`), flushed as the formatter's destructor flushes NCBI's stream: the
    // line reaches its device before the first search strategy request, also one written to
    // another stream object (`-export_search_strategy /dev/stdout`, or `-` with `-out`).
    if let Some(spec) = options
        .tabular
        .filter(|spec| spec.kind == crate::report::tabular::TabularKind::CsvWithHeader)
    {
        super::tabular::write_prolog(
            options.program(),
            spec,
            options.taxdb_found,
            &mut *writer,
            diagnostics,
        )?;
        writer.ncbi_flush()?;
    }
    Ok(())
}
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2223-2245
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2264-2288
pub(crate) fn write_epilog(
    writer: &mut impl crate::report::ostream::ReportWrite,
    diagnostics: &mut dyn Write,
    options: &ResolvedOptions,
    subjects: &[FastaRecord],
    shown: &ShownSubjects<'_>,
    queries: usize,
    xml2: Option<&mut super::blast_xml::RunXml2>,
    xml_matrix: Option<crate::blastinput::query_batch::XmlFailingQuery>,
) -> Result<()> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2204-2212 (cited at
    // `blast_xml::matrix::XmlMatrixFailure`)
    // A run of one query whose XML2 or JSON report is held makes its report data in
    // `PrintEpilog`: a matrix name that NCBI's XML does not know fails there, before the epilog
    // (`xml_matrix`, the run's `blast_xml::xml_matrix_failure`; the XML formats of the run).
    if matches!(options.outfmt, 5 | 13..=16)
        && xml_matrix.is_some_and(|failure| failure.fails_at_end(queries))
    {
        return Err(crate::report::blast_xml::matrix::unsupported_score_matrix());
    }
    if options.pairwise_view().is_some() {
        let mut report = pairwise_metadata(options, subjects, shown);
        // NCBI reference (598d8ae6): c++/src/app/blast/rpstblastn_app.cpp:191-223
        // RPSTBLASTN's options name a matrix once a query batch's search has set it up
        // (`CreateRpsStructures`; every batch holds a query): a run without a query batch has a
        // null matrix name (`pairwise::write_matrix_line`).
        if options.rpstblastn.is_some() && queries == 0 {
            report.matrix_name = None;
        }
        crate::report::pairwise::write_blastx_epilog(
            writer,
            &report,
            &crate::report::pairwise::BlastxPairwiseOptions {
                word_threshold: options.threshold,
                gapped: options.gapped,
                sum_stats: options.sum_stats,
                num_descriptions: options.num_descriptions as usize,
                num_alignments: options.num_alignments as usize,
                subject_mapper: shown.pairwise_database().is_none(),
            },
            shown.pairwise_database(),
            options.html.is_some(),
        )?;
    } else if options.outfmt == 5 {
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2242-2243
        super::blast_xml::write_xml_epilog(writer, diagnostics, options.app_name(), queries, None)?;
    } else if xml2.is_some() {
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2203-2219 and
        // :2419-2423, :2440-2445: the report a `-subject` run holds back, then the end of the
        // document.
        super::blast_xml::write_xml_epilog(writer, diagnostics, options.app_name(), queries, xml2)?;
    } else if options.outfmt == 7 {
        // The warning of the epilog's formatter, for a field list that shows a plural name of
        // the taxonomy database without `taxdb.bti` (`tabular::write_epilog_warning`).
        if let Some(spec) = options.tabular {
            super::tabular::write_epilog_warning(
                options.program(),
                spec,
                options.taxdb_found,
                &mut *writer,
                diagnostics,
            )?;
        }
        writeln!(writer, "# BLAST processed {queries} queries")?;
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2233-2236
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:160-163
        writer.ncbi_flush()?;
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:534-543
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:282-292
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_message.c:37-40
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2815-2822
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:94-101
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:634-639
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1042-1052
// NCBI reference (598d8ae6): c++/include/algo/blast/api/blast_types.hpp:294-303
// Global errorId0 "Could..." precedes per-query "Sequence..." after Combine.
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:154-156
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:246-247
// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:196-221
/// `past_first`: a query whose set-up read passes its earlier record's end
/// (`query_batch::RepeatQuery`), whose message takes the place of `Sequence contains no data`.
/// A batch NCBI did not search posts the Karlin-Altschul message (id `kBlastMessageNoContext`)
/// for every query, this one too, and it stays first: its id is below the query's, and the last
/// sort of the query's messages, where the batch's search is skipped, meets it after the query's
/// own message (`TSearchMessages::Combine`; `CSearchMessage::operator<` orders by any field).
#[cold]
#[inline(never)]
pub(super) fn query_warning_cold(
    options: &ResolvedOptions,
    query: &FastaRecord,
    search_skipped: bool,
    past_first: Option<crate::blastinput::query_batch::RepeatQuery>,
) -> Vec<u8> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:173
    // RPSTBLASTN's results of a database of several volumes are merged, which keeps the
    // messages of error severity only (`ResolvedOptions::merged_volumes`).
    if options.merged_volumes() {
        return Vec::new();
    }
    let messages = query_messages(query, past_first, search_skipped, options.filtered_empty);
    if messages.is_empty() {
        return Vec::new();
    }
    // The id and the title, cut as every program's query warning (`RecordNames::warning_query_id`).
    let id = query.names().warning_query_id();
    let mut bytes = format!("Warning: [{}] ", options.app_name()).into_bytes();
    bytes.extend_from_slice(&id);
    bytes.extend_from_slice(b": ");
    // Each message in LOSAT's words (`crate::wording::internal_names_bytes`: a read past an
    // earlier record's end; `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12), in this order.
    for message in &messages {
        bytes.extend_from_slice(&crate::wording::internal_names_bytes(message.as_bytes()));
        bytes.push(b' ');
    }
    bytes.push(b'\n');
    bytes
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:615-640
/// The messages of a query's result in the order of its warning (`query_warning_cold`; BLAST
/// XML's `Iteration_message`), `report::query_warnings::messages_of`'s: the Karlin-Altschul
/// message of a batch NCBI did not search, the message of the query's set-up (a read past its
/// earlier record's end (`past_first`) or a record without letters), and a database that a list
/// left empty, in a searched batch.
#[cold]
#[inline(never)]
pub(super) fn query_messages(
    query: &FastaRecord,
    past_first: Option<crate::blastinput::query_batch::RepeatQuery>,
    search_skipped: bool,
    filtered_empty: bool,
) -> Vec<String> {
    messages_of(
        &query.sequence,
        QueryRead::Translated,
        past_first,
        !search_skipped,
        None,
        filtered_empty && !search_skipped,
    )
}

/// Whether a query can have a warning (`query_warning_cold`): a batch NCBI did not search, a list
/// that left the database empty, a record without letters, or a read past an earlier record's end
/// (`repeat`). The writers test it before they call `query_warning_cold`, with `repeat` true when
/// the call has any query that repeats an earlier record's ids (`RepeatSlice::is_empty`), so a
/// run without these tests no query further; `query_warning_cold` writes nothing for a query
/// without messages (`query_messages`). A condition of a new warning goes here, so that every
/// writer meets it.
#[inline(always)]
pub(super) fn query_may_warn(
    options: &ResolvedOptions,
    query: &FastaRecord,
    search_skipped: bool,
    repeat: bool,
) -> bool {
    repeat || search_skipped || options.filtered_empty || query.sequence.is_empty()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:123-135
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1036-1042
#[cfg(test)]
#[path = "report_tests.rs"]
mod tests;
