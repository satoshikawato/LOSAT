//! The letters of a protein subject set (`-subject` of blastp, psiblast and deltablast), held once:
//! the residues that the search reads, with what they lose of the letters read beside them.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_query_factory.cpp:101-102
//! NCBI makes one sequence block of each subject for the search and reads the Bioseqs for the
//! reports; the residues and the runs beside them give the letters of both.

use std::borrow::Cow;
use std::sync::{Arc, OnceLock};

use super::fasta_reader::{read_subjects_held, FastaInputSource, FastaRecord};
use super::seq_range::{cut_subject_in_place, Placements, SequenceRange};
use crate::algorithm::blastp::encoding::{
    encode_protein_marked, ncbistdaa_to_ascii, EncodedProtein,
};
use crate::algorithm::common::masks::lowercase_runs;
use crate::report::db_subject::ParsedSubject;
use crate::utils::matrix::aa_char_to_ncbistdaa;

/// The letters `from..to` of a subject whose residue does not give the letter back: a pyrrolysine
/// (O, which the search reads as X), or a byte of a caller's record that is no protein letter.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct OtherRun {
    subject: u32,
    from: u32,
    to: u32,
    /// The letter in upper case.
    letter: u8,
}

/// The coded letters of a subject set, by subject index.
#[derive(Debug, Default)]
pub(crate) struct CodedSubjects {
    encoded: Vec<EncodedProtein>,
    /// Sorted by subject and place; empty for nearly every set.
    others: Vec<OtherRun>,
    /// The lower-case runs `[from, to]` of the searched letters, with `-lcase_masking` only.
    lowercase: Vec<(u32, (i32, i32))>,
}

/// The runs of the letters `letters` of the subject `subject` that their residues do not give back.
#[cold]
#[inline(never)]
fn other_runs(subject: u32, letters: &[u8], runs: &mut Vec<OtherRun>) {
    let first = runs.len();
    for (at, letter) in letters.iter().map(u8::to_ascii_uppercase).enumerate() {
        if letter != b'O'
            && ncbistdaa_to_ascii(aa_char_to_ncbistdaa(letter)) as u32 == letter.into()
        {
            continue;
        }
        let at = at as u32;
        match runs[first..].last_mut() {
            Some(run) if run.to == at && run.letter == letter => run.to += 1,
            _ => runs.push(OtherRun {
                subject,
                from: at,
                to: at + 1,
                letter,
            }),
        }
    }
}

impl CodedSubjects {
    /// Adds the letters of the next subject (its lower-case runs with `keep_case`).
    pub(crate) fn push(&mut self, letters: &[u8], keep_case: bool) {
        let subject = self.encoded.len() as u32;
        let (encoded, others) = encode_protein_marked(letters);
        self.encoded.push(encoded);
        if others {
            other_runs(subject, letters, &mut self.others);
        }
        if keep_case {
            self.lowercase.extend(
                lowercase_runs(letters)
                    .into_iter()
                    .map(|run| (subject, run)),
            );
        }
    }

    /// The coded letters of `records`, one after the other.
    fn of_records(records: &[FastaRecord], keep_case: bool) -> Self {
        let mut coded = Self {
            encoded: Vec::with_capacity(records.len()),
            ..Self::default()
        };
        for record in records {
            coded.push(record.seq(), keep_case);
        }
        coded
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1411-1426
    /// `of_records` on the threads of `pool`.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn of_records_on(
        records: &[FastaRecord],
        keep_case: bool,
        pool: &crate::utils::threading::SearchPool<'_>,
    ) -> Self {
        use rayon::prelude::*;
        let runs = std::sync::Mutex::new((Vec::new(), Vec::new()));
        let encoded = pool.install(|| {
            records
                .par_iter()
                .enumerate()
                .map(|(subject, record)| {
                    let (encoded, others) = encode_protein_marked(record.seq());
                    if others || keep_case {
                        let mut runs = runs.lock().expect("the runs of the subjects");
                        if others {
                            other_runs(subject as u32, record.seq(), &mut runs.0);
                        }
                        if keep_case {
                            let lowercase = lowercase_runs(record.seq()).into_iter();
                            runs.1.extend(lowercase.map(|run| (subject as u32, run)));
                        }
                    }
                    encoded
                })
                .collect()
        });
        let (mut others, mut lowercase) = runs.into_inner().expect("the runs of the subjects");
        others.sort_unstable();
        lowercase.sort_unstable();
        Self {
            encoded,
            others,
            lowercase,
        }
    }

    fn letters(&self, subject: usize) -> Option<CodedLetters<'_>> {
        let encoded = self.encoded.get(subject)?;
        Some(CodedLetters {
            residues: &encoded.aa_seq[1..=encoded.aa_len],
            others: runs_of(&self.others, subject, |run| run.subject),
            base: 0,
        })
    }
}

/// The runs of `subject` in `runs`, which are sorted by their subject (`subject_of`).
fn runs_of<T>(runs: &[T], subject: usize, subject_of: impl Fn(&T) -> u32) -> &[T] {
    if runs.is_empty() {
        return &[];
    }
    let from = runs.partition_point(|run| (subject_of(run) as usize) < subject);
    let to = runs.partition_point(|run| subject_of(run) as usize <= subject);
    &runs[from..to]
}

/// Letters of one subject (all, or a part: `within`) as its residues and the runs beside them give
/// them, in upper case.
#[derive(Clone, Copy, Debug)]
pub struct CodedLetters<'a> {
    residues: &'a [u8],
    others: &'a [OtherRun],
    /// Where `residues` starts in the subject, the coordinates of `others`.
    base: usize,
}

impl<'a> CodedLetters<'a> {
    pub(crate) fn len(self) -> usize {
        self.residues.len()
    }

    /// The letters at the positions `start..end`, those of them that these letters hold.
    pub(crate) fn within(self, start: usize, end: usize) -> Self {
        let end = end.min(self.residues.len());
        let start = start.min(end);
        Self {
            residues: &self.residues[start..end],
            others: self.others,
            base: self.base + start,
        }
    }

    /// The parts of the runs that lie in these letters, at their positions here.
    fn other_letters(self) -> impl Iterator<Item = (std::ops::Range<usize>, u8)> + 'a {
        let (start, end) = (self.base, self.base + self.residues.len());
        self.others.iter().filter_map(move |run| {
            let from = (run.from as usize).max(start);
            let to = (run.to as usize).min(end);
            (from < to).then(|| (from - start..to - start, run.letter))
        })
    }

    /// Whether a letter is a pyrrolysine (O).
    pub(crate) fn has_o(self) -> bool {
        self.other_letters().any(|(_, letter)| letter == b'O')
    }

    /// Whether a letter is a gap character (`-`).
    pub(crate) fn has_gap(self) -> bool {
        const GAP: u8 = aa_char_to_ncbistdaa(b'-');
        if self.others.is_empty() {
            return self.residues.contains(&GAP);
        }
        (0..self.residues.len()).any(|at| self.get(at) == Some(b'-'))
    }

    /// The letter at `index`.
    pub(crate) fn get(self, index: usize) -> Option<u8> {
        let residue = *self.residues.get(index)?;
        let at = (self.base + index) as u32;
        let run = self.others.partition_point(|run| run.to <= at);
        match self.others.get(run) {
            Some(run) if run.from <= at => Some(run.letter),
            _ => Some(ncbistdaa_to_ascii(residue) as u8),
        }
    }

    /// The letters.
    pub(crate) fn to_ascii(self) -> Vec<u8> {
        let mut letters: Vec<u8> = (self.residues.iter())
            .map(|&residue| ncbistdaa_to_ascii(residue) as u8)
            .collect();
        for (at, letter) in self.other_letters() {
            letters[at].fill(letter);
        }
        letters
    }

    /// The letters in NCBIstdaa, where O has its own code.
    pub(crate) fn to_ncbistdaa(self) -> Cow<'a, [u8]> {
        if !self.has_o() {
            return Cow::Borrowed(self.residues);
        }
        let mut residues = self.residues.to_vec();
        for (at, letter) in self.other_letters() {
            residues[at].fill(aa_char_to_ncbistdaa(letter));
        }
        Cow::Owned(residues)
    }
}

/// The coded letters of a subject set where they are made once: as the command line reads the
/// records (`read_coded_subjects`), or from a library caller's records at their first use
/// (`FastaSubjects::code_on`).
#[derive(Debug, Default)]
pub(crate) struct CodedOnce {
    coded: OnceLock<CodedSubjects>,
    /// Whether the lower-case runs are kept (`-lcase_masking`).
    keep_case: bool,
    /// The tabular ids of the records, made at the first use (`FastaSubjects::tabular_ids`).
    ids: OnceLock<Vec<crate::algorithm::common::tabular::SubjectId>>,
    /// The records as `-parse_deflines` reads them, by `-show_gis` (`FastaSubjects::parsed`).
    parsed: [ParsedOnce; 2],
    /// Those records in a program that shows every hit as its own sequence, by `-show_gis`
    /// (`FastaSubjects::own_parsed`).
    own_parsed: [OnceLock<Vec<Option<Arc<ParsedSubject>>>>; 2],
}

/// The records of a set parsed as `-parse_deflines` reads them (`db_subject::parsed_records`), and
/// the tabular ids of the parsed records, each made once at its first use.
#[derive(Debug, Default)]
struct ParsedOnce {
    records: OnceLock<Vec<Option<Arc<ParsedSubject>>>>,
    ids: OnceLock<ParsedIds>,
}

/// The tabular ids of a set's parsed records (`FastaSubjects::parsed_ids`), by subject index:
/// `sseqid` where the record has one, `sacc` and `saccver` where it has parsed Seq-ids.
#[derive(Debug, Default)]
pub(crate) struct ParsedIds {
    pub(crate) ids: Vec<crate::algorithm::common::tabular::SubjectId>,
    pub(crate) accessions: Vec<Option<[Arc<[u8]>; 2]>>,
    /// The records whose ids LOSAT refuses (`ParsedSubject::tabular_ids`) with the reason, by
    /// index: a call that has one refuses (`ParsedIdsOf::problem`).
    pub(crate) problems: Vec<(usize, &'static str)>,
}

/// The `ParsedIds` of the subjects of one `FastaSubjects`: its slice of the set's table.
#[derive(Clone, Copy, Debug)]
pub(crate) struct ParsedIdsOf<'a> {
    pub(crate) ids: &'a [crate::algorithm::common::tabular::SubjectId],
    pub(crate) accessions: &'a [Option<[Arc<[u8]>; 2]>],
    /// The first of the subjects whose ids LOSAT refuses: its index among them, and the reason.
    pub(crate) problem: Option<(usize, &'static str)>,
}

impl CodedOnce {
    /// The letters to be made of the records, which keep theirs.
    pub(crate) fn of_records(keep_case: bool) -> Self {
        Self {
            coded: OnceLock::new(),
            keep_case,
            ids: OnceLock::new(),
            parsed: Default::default(),
            own_parsed: Default::default(),
        }
    }

    /// The letters `coded` of records that keep none; their lower-case runs with `keep_case`.
    fn of_coded(coded: CodedSubjects, keep_case: bool) -> Self {
        Self {
            coded: OnceLock::from(coded),
            keep_case,
            ids: OnceLock::new(),
            parsed: Default::default(),
            own_parsed: Default::default(),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:198-219
/// The protein subjects of `source`, read as `fasta_reader::read_subjects` reads them: each record
/// is cut to `range` (`-subject_loc`) and its letters are coded as soon as it has been read, from
/// the reader's buffer. The records keep their names and no letters (`FastaSubjects` gives them),
/// so the letters of the set are not held beside their codes. With `keep_case` (`-lcase_masking`)
/// the codes keep the lower-case runs. The records' placements are empty without a range; with one,
/// a record keeps its whole letters in its source where a report reads them: the outfmt 0 rows with
/// `keep_case`, the archive and the search strategy (`archived`).
pub(crate) fn read_coded_subjects<R: std::io::Read>(
    source: &mut FastaInputSource<R>,
    range: Option<&SequenceRange>,
    keep_case: bool,
    archived: bool,
    warn: &mut dyn FnMut(&[u8]) -> std::io::Result<()>,
) -> anyhow::Result<(Vec<FastaRecord>, CodedOnce, Placements)> {
    let mut coded = CodedSubjects::default();
    let mut placements = Vec::new();
    let records = read_subjects_held(source, range, warn, |mut record, letters| {
        if let Some(range) = range {
            record.sequence = letters.to_vec();
            if keep_case {
                // The outfmt 0 rows show the lower-case runs of the whole record, whose letters
                // the cut then keeps in the record's source.
                record.source.get_or_insert_with(Default::default);
            }
            placements.push(cut_subject_in_place(&mut record, range)?);
            if let Some(source) = record.source.as_mut().filter(|_| !keep_case && !archived) {
                source.uncut = None;
            }
            coded.push(&std::mem::take(&mut record.sequence), keep_case);
        } else {
            coded.push(letters, keep_case);
        }
        Ok(record)
    })?;
    let coded = CodedOnce::of_coded(coded, keep_case);
    Ok((records, coded, Placements(placements)))
}

/// The subjects of a set (or one of them, `one`): their records, and their letters coded once. The
/// names, ids and titles are the records'; every reader of a letter or of a length reads it here.
#[derive(Clone, Copy, Debug)]
pub(crate) struct FastaSubjects<'a> {
    set: &'a [FastaRecord],
    coded: &'a CodedOnce,
    first: usize,
    count: usize,
}

impl<'a> FastaSubjects<'a> {
    pub(crate) fn new(set: &'a [FastaRecord], coded: &'a CodedOnce) -> Self {
        Self {
            set,
            coded,
            first: 0,
            count: set.len(),
        }
    }

    /// The subject `subject` alone.
    pub(crate) fn one(self, subject: usize) -> Self {
        assert!(subject < self.count);
        Self {
            first: self.first + subject,
            count: 1,
            ..self
        }
    }

    pub(crate) fn records(self) -> &'a [FastaRecord] {
        &self.set[self.first..self.first + self.count]
    }

    /// Codes the set on the threads of `pool` where nothing has coded it yet.
    pub(crate) fn code_on(self, pool: &crate::utils::threading::SearchPool<'_>) {
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        if self.coded.coded.get().is_none() {
            let parallel = pool.threads() > 1 && self.set.len() > 1;
            crate::utils::threading::report_stage(
                "blastp",
                "subject-prep",
                self.set.len(),
                parallel,
            );
            if parallel {
                self.coded.coded.get_or_init(|| {
                    CodedSubjects::of_records_on(self.set, self.coded.keep_case, pool)
                });
                return;
            }
        }
        let _ = pool;
        self.coded();
    }

    fn coded(self) -> &'a CodedSubjects {
        (self.coded.coded).get_or_init(|| CodedSubjects::of_records(self.set, self.coded.keep_case))
    }

    /// The tabular ids of the subjects (`make` of the whole set's records, made once for all that
    /// read them: an id is a function of its record only).
    pub(crate) fn tabular_ids(
        self,
        make: impl FnOnce(&'a [FastaRecord]) -> Vec<crate::algorithm::common::tabular::SubjectId>,
    ) -> &'a [crate::algorithm::common::tabular::SubjectId] {
        let ids = self.coded.ids.get_or_init(|| make(self.set));
        &ids[self.first..self.first + self.count]
    }

    /// The subjects' records as `-parse_deflines` reads them (`db_subject::parsed_records`), made
    /// for the whole set once for all that read them: a parsed record is a function of its record
    /// and of `show_gis` only.
    pub(crate) fn parsed(self, show_gis: bool) -> &'a [Option<Arc<ParsedSubject>>] {
        let all = self.parsed_set(show_gis);
        &all[self.first..self.first + self.count]
    }

    /// [`FastaSubjects::parsed`] for a program that shows every hit as its own sequence
    /// (`db_subject::own_records`).
    pub(crate) fn own_parsed(self, show_gis: bool) -> &'a [Option<Arc<ParsedSubject>>] {
        let all = self.coded.own_parsed[usize::from(show_gis)].get_or_init(|| {
            crate::report::db_subject::own_records(crate::report::db_subject::parsed_records(
                self.set
                    .iter()
                    .map(|record| (record.believed(), record.title.as_slice())),
                show_gis,
            ))
        });
        &all[self.first..self.first + self.count]
    }

    fn parsed_set(self, show_gis: bool) -> &'a [Option<Arc<ParsedSubject>>] {
        self.coded.parsed[usize::from(show_gis)]
            .records
            .get_or_init(|| {
                crate::report::db_subject::parsed_records(
                    self.set
                        .iter()
                        .map(|record| (record.believed(), record.title.as_slice())),
                    show_gis,
                )
            })
    }

    /// The tabular ids of the `parsed` subjects (`make` of the whole set's records and parsed
    /// records, made once for all that read them: an id is a function of its record only, and
    /// a refusal is noted for its record, whose call refuses).
    pub(crate) fn parsed_ids(
        self,
        show_gis: bool,
        make: impl FnOnce(&'a [FastaRecord], &'a [Option<Arc<ParsedSubject>>]) -> ParsedIds,
    ) -> ParsedIdsOf<'a> {
        let table = self.coded.parsed[usize::from(show_gis)]
            .ids
            .get_or_init(|| make(self.set, self.parsed_set(show_gis)));
        let range = self.first..self.first + self.count;
        ParsedIdsOf {
            ids: &table.ids[range.clone()],
            accessions: &table.accessions[range.clone()],
            problem: table
                .problems
                .iter()
                .find(|(subject, _)| range.contains(subject))
                .map(|&(subject, problem)| (subject - self.first, problem)),
        }
    }

    /// The residues that the search reads, by subject index.
    pub(crate) fn encoded(self) -> &'a [EncodedProtein] {
        &self.coded().encoded[self.first..self.first + self.count]
    }

    /// The letters of the subject `subject`.
    pub(crate) fn letters(self, subject: usize) -> Option<CodedLetters<'a>> {
        (subject < self.count)
            .then(|| self.coded().letters(self.first + subject))
            .flatten()
    }

    /// The number of letters of the subject `subject`, which codes no set.
    pub(crate) fn length(self, subject: usize) -> usize {
        let at = self.first + subject;
        match self.coded.coded.get() {
            Some(coded) => coded.encoded[at].aa_len,
            None => self.set[at].seq().len(),
        }
    }

    /// `length` of each subject.
    pub(crate) fn lengths(self) -> impl Iterator<Item = usize> + 'a {
        (0..self.count).map(move |subject| self.length(subject))
    }

    /// The lower-case runs `[from, to]` of the searched letters of the subject `subject`
    /// (`-lcase_masking`).
    pub(crate) fn lowercase(self, subject: usize) -> impl Iterator<Item = (i32, i32)> + 'a {
        debug_assert!(self.coded.keep_case);
        runs_of(&self.coded().lowercase, self.first + subject, |run| run.0)
            .iter()
            .map(|&(_, run)| run)
    }
}

#[cfg(test)]
#[path = "coded_subjects_tests.rs"]
mod tests;
