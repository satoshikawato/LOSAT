//! The `-matrix` of an ungapped search that NCBI's tables do not have, one owner for TBLASTX and the
//! `-ungapped` searches of BLASTP, BLASTX and TBLASTN: what the score block makes of the name
//! (`ungapped_matrix`), the matrix file that NCBI reads for it (`BlockScores::read`), and the one
//! rule of a query batch (`batch_error`): NCBI's error, LOSAT's refusal, or neither.

use std::path::Path;

use crate::blastinput::protein_options_check::compressed_lookup_refusal;
use crate::config::ScoringMatrix;
use crate::ncbi_str::scan_double;
use crate::stats::karlin_calc::{
    blast_score_chk, compute_aa_composition, compute_karlin_params_ungapped,
    compute_score_freq_profile_of, compute_std_aa_composition,
};
use crate::utils::matrix::{
    aa_char_to_ncbistdaa, ncbistdaa, protein_score, BLASTAA_SIZE, BLAST_SCORE_MIN,
};

/// NCBI's `BLAST_SCORE_MAX`.
const BLAST_SCORE_MAX: i32 = i16::MAX as i32;

/// The status of NCBI's score block for a name without a table and without a file that it can
/// open.
const NOT_FOUND: i32 = -1;
/// The status of NCBI's score block for a file that its reader does not take.
const NOT_A_MATRIX: i32 = 2;

/// What NCBI's score block makes of the `-matrix` name of an ungapped search.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UngappedMatrix {
    /// A matrix of NCBI's tables.
    Table(ScoringMatrix),
    /// A name that NCBI's matrix loader and tables do not know: NCBI looks for a file of the name.
    Unknown,
    /// A name that NCBI's matrix loader reads as IDENTITY but its tables do not know.
    IdentityNamed,
}

impl UngappedMatrix {
    /// The matrix of the tables; `None` for a name whose batches never have a hit (`batch_error`).
    pub(crate) fn table(self) -> Option<ScoringMatrix> {
        match self {
            UngappedMatrix::Table(matrix) => Some(matrix),
            UngappedMatrix::Unknown | UngappedMatrix::IdentityNamed => None,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/util/tables/raw_scoremat.c:157-161
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:3103-3105,3136
/// What NCBI's score block makes of the `-matrix` name `name` of an ungapped search: a matrix of the
/// tables, a name that the matrix loader reads as IDENTITY (its first eight letters, in any case)
/// without a table, or a name that it does not know (looked for as a file).
pub(crate) fn ungapped_matrix(name: impl AsRef<[u8]>) -> UngappedMatrix {
    let name = name.as_ref();
    if let Some(matrix) = std::str::from_utf8(name)
        .ok()
        .and_then(|name| name.parse::<ScoringMatrix>().ok())
    {
        return UngappedMatrix::Table(matrix);
    }
    let identity = name
        .get(..8)
        .is_some_and(|start| start.eq_ignore_ascii_case(b"identity"));
    if identity {
        UngappedMatrix::IdentityNamed
    } else {
        UngappedMatrix::Unknown
    }
}

/// The `-matrix` of a search as `batch_error` takes it.
#[derive(Clone, Copy)]
pub(crate) struct NamedMatrix<'a> {
    /// The name as typed.
    pub(crate) name: &'a [u8],
    /// The file that NCBI finds for an `Unknown` name (`MatrixSearch::file`, looked up at the
    /// search's start); `None` without one.
    pub(crate) file: Option<&'a Path>,
    /// The word size of a search with the compressed lookup table (`-word_size` 5 to 7), `None`
    /// with another table.
    pub(crate) compressed_word: Option<i32>,
    /// The running program's name in capitals.
    pub(crate) program: &'a str,
}

impl NamedMatrix<'_> {
    /// Whether the score block finds neither a table nor a file, which fails a query batch whatever
    /// its letters.
    pub(crate) fn is_not_found(self) -> bool {
        self.file.is_none() && ungapped_matrix(self.name) == UngappedMatrix::Unknown
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:498-501 (the score block's
// status fails the batch, whatever its contexts), :515-523 (then each context's Karlin block)
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:3103-3105,3136 (the length
// adjustment of a valid context: a name without a statistics table leaves its arrays unset)
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:177-229 (then the lookup
// table, also without a valid context)
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1308-1312 and
// c++/src/algo/blast/core/blast_stat.c:4888-4898 (the compressed table reads the matrix's
// frequency ratios)
/// The error of a query batch at its score block for the matrix `matrix`, the one rule of the four
/// programs. `None`: the batch goes on, with a matrix of the tables as ever; with another matrix it
/// has no valid context, so it is not searched, its queries are reported without hits with NCBI's
/// warning, and the XML and JSON formats fail for the name.
///
/// - A name without a table or a file, and a file that is not a matrix: NCBI's error, one message
///   for each query, with the messages `messages` that each query has besides it.
/// - A name read as IDENTITY, and a matrix file: LOSAT's refusal where the batch has a valid
///   context, on which NCBI BLAST+ 2.17.0 crashes. `has_valid_context` answers it with
///   `BlockScores::is_valid_context` for the contexts as the batch's search would have them
///   (masked, of the searched strands); it is called for these matrices alone. Its own error is
///   the batch's. With the compressed lookup table NCBI crashes on the batch without a valid
///   context too: it makes the table from the matrix's frequency ratios, which these have not.
///
/// One case is LOSAT's refusal where NCBI has an error of its own: a valid context and subjects
/// without a letter (`The average subject length is too short`), a subject file made by hand.
///
/// A program calls it for each batch where NCBI makes the score block: after the errors of a batch
/// without a query and of one without letters, after the batch's reader messages, document start
/// and search strategy request, and before its checks of the subjects. The caller writes the
/// reports of the batches before, then the error.
pub(crate) fn batch_error(
    matrix: NamedMatrix<'_>,
    has_valid_context: impl FnOnce(&BlockScores) -> anyhow::Result<bool>,
    messages: impl IntoIterator<Item = Vec<String>>,
) -> Option<anyhow::Error> {
    let NamedMatrix {
        name,
        file,
        compressed_word,
        program,
    } = matrix;
    let scores = match (ungapped_matrix(name), file) {
        (UngappedMatrix::Table(_), _) => return None,
        (UngappedMatrix::IdentityNamed, _) => Ok(BlockScores::identity()),
        (UngappedMatrix::Unknown, Some(file)) => match std::fs::read(file) {
            Ok(text) => BlockScores::read(&text),
            Err(_) => Err(NOT_FOUND),
        },
        (UngappedMatrix::Unknown, None) => Err(NOT_FOUND),
    };
    let scores = match scores {
        Ok(scores) => scores,
        Err(status) => {
            return Some(crate::blastinput::app::engine_error(score_block_message(
                status, messages,
            )))
        }
    };
    match has_valid_context(&scores) {
        Ok(false) => compressed_word.map(|word| {
            compressed_lookup_refusal(name, word, &program.to_ascii_lowercase(), program)
        }),
        Ok(true) => Some(match file {
            Some(file) => anyhow::anyhow!(matrix_file_refusal(name, file, program)),
            None => identity_named_matrix_refusal(name, program),
        }),
        Err(error) => Some(error),
    }
}

/// `batch_error` for a program whose batch loop takes the error from the batch's set-up: it comes
/// after the reports of the batches before, as it is (`ErrorAfterBatchReports`).
pub(crate) fn batch_error_after_reports(
    matrix: NamedMatrix<'_>,
    has_valid_context: impl FnOnce(&BlockScores) -> anyhow::Result<bool>,
    messages: impl IntoIterator<Item = Vec<String>>,
) -> Option<anyhow::Error> {
    batch_error(matrix, has_valid_context, messages)
        .map(|error| crate::blastinput::app::ErrorAfterBatchReports::new(error).into())
}

/// LOSAT's refusal of a query batch with a valid context whose `-matrix` name `name` the matrix
/// loader reads as IDENTITY without IDENTITY's statistics table (`UngappedMatrix::IdentityNamed`);
/// `program` is the program's name in capitals.
pub(crate) fn identity_named_matrix_refusal(
    name: impl AsRef<[u8]>,
    program: &str,
) -> anyhow::Error {
    anyhow::anyhow!(
        "-matrix {} is read as IDENTITY without IDENTITY's statistics table (NCBI BLAST+ 2.17.0 crashes on a query batch with a valid context); this is not supported by LOSAT's {program}",
        String::from_utf8_lossy(name.as_ref())
    )
}

/// LOSAT's refusal of a query batch with a valid context whose `-matrix` name `name` NCBI BLAST+
/// reads from `file` (`ApplicationSettings::matrix_file`).
pub(crate) fn matrix_file_refusal(name: impl AsRef<[u8]>, file: &Path, program: &str) -> String {
    format!(
        "-matrix {} is not a matrix of NCBI BLAST+'s tables, and NCBI BLAST+ reads it from the file {} without a statistics table (2.17.0 crashes on a query batch with a valid context); this is not supported by LOSAT's {program}",
        String::from_utf8_lossy(name.as_ref()),
        file.display()
    )
}

/// The scores of NCBI's score block (`sbp->matrix`) for a matrix that its tables do not have, by
/// the NCBISTDAA letters of the query and of the subject.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct BlockScores([[i32; BLASTAA_SIZE]; BLASTAA_SIZE]);

impl BlockScores {
    /// The scores of a name that the matrix loader reads as IDENTITY.
    fn identity() -> Self {
        Self(std::array::from_fn(|a| {
            std::array::from_fn(|b| protein_score(ScoringMatrix::Identity, a as u8, b as u8))
        }))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:1351-1489
    // (`BlastScoreBlkProteinMatrixRead`)
    /// The scores of the matrix file `text`, or NCBI's status for a file that is not a matrix: a
    /// line of letters, then a line for each letter with a score, or `na`, for the letters of the
    /// first line in their order (a line may end early); `#` starts a comment, a blank line is
    /// skipped, and every line has at most 513 bytes and its newline.
    ///
    /// NCBI's undefined behavior is not reproduced: a first line of more letters than the alphabet,
    /// and a score of a letter that is not ASCII, which NCBI writes out of its arrays' bounds, are
    /// not a matrix here; a score that rounds to `BLAST_SCORE_MAX`, which NCBI leaves out of the
    /// highest score and then counts past its array's end, has no frequency (`is_valid_context`).
    fn read(text: &[u8]) -> Result<Self, i32> {
        /// NCBI's line buffer without the NUL at its end.
        const LINE: usize = 514;
        let mut rest = text;
        // The words of the next line that is not blank; `None` at the file's end.
        let mut next_line = || -> Result<Option<Vec<&[u8]>>, i32> {
            while !rest.is_empty() {
                let end = rest
                    .iter()
                    .take(LINE)
                    .position(|&byte| byte == b'\n')
                    .ok_or(NOT_A_MATRIX)?;
                let line = &rest[..end];
                rest = &rest[end + 1..];
                // A NUL ends NCBI's string before its newline.
                if line.contains(&0) {
                    return Err(NOT_A_MATRIX);
                }
                let line = line.split(|&byte| byte == b'#').next().unwrap_or(line);
                let words: Vec<&[u8]> = line
                    .split(|byte| b" \t\r".contains(byte))
                    .filter(|word| !word.is_empty())
                    .collect();
                if !words.is_empty() {
                    return Ok(Some(words));
                }
            }
            Ok(None)
        };
        let letter = |word: &[u8]| {
            word[0]
                .is_ascii()
                .then(|| usize::from(aa_char_to_ncbistdaa(word[0].to_ascii_uppercase())))
        };
        let columns: Vec<Option<usize>> = next_line()?
            .unwrap_or_default()
            .into_iter()
            .map(letter)
            .collect();
        if columns.len() <= 1 || columns.len() > BLASTAA_SIZE {
            return Err(NOT_A_MATRIX);
        }
        let mut scores = [[BLAST_SCORE_MIN; BLASTAA_SIZE]; BLASTAA_SIZE];
        let mut rows = 0;
        while let Some(words) = next_line()? {
            if words.len() < 2 || rows == BLASTAA_SIZE || words.len() - 1 > columns.len() {
                return Err(NOT_A_MATRIX);
            }
            rows += 1;
            let row = letter(words[0]);
            for (word, &column) in words[1..].iter().zip(&columns) {
                let score = Self::score_of(word)?;
                let (Some(row), Some(column)) = (row, column) else {
                    return Err(NOT_A_MATRIX);
                };
                scores[row][column] = score;
            }
        }
        if rows <= 1 {
            return Err(NOT_A_MATRIX);
        }
        // NCBI gives U the scores of C, and O those of X, in this order.
        let (u, c) = (usize::from(ncbistdaa::U), usize::from(ncbistdaa::C));
        let (o, x) = (usize::from(ncbistdaa::O), usize::from(ncbistdaa::X));
        for i in 0..BLASTAA_SIZE {
            scores[u][i] = scores[c][i];
            scores[i][u] = scores[i][c];
            scores[o][i] = scores[x][i];
            scores[i][o] = scores[i][x];
        }
        Ok(Self(scores))
    }

    /// The score of the word `word` of a matrix file.
    fn score_of(word: &[u8]) -> Result<i32, i32> {
        if word.eq_ignore_ascii_case(b"na") {
            return Ok(BLAST_SCORE_MIN);
        }
        let score = scan_double(word).ok_or(NOT_A_MATRIX)?;
        if score > f64::from(BLAST_SCORE_MAX) || score < f64::from(BLAST_SCORE_MIN) {
            return Err(NOT_A_MATRIX);
        }
        // `nan` passes NCBI's range check, and x86-64 converts it to the lowest `Int4`.
        if score.is_nan() {
            return Ok(i32::MIN);
        }
        Ok((score + if score >= 0.0 { 0.5 } else { -0.5 }) as i32)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:1498-1533 (the lowest and
    // highest score), :2110-2136 and :2147-2210 (the score frequencies), :2768-2812 (the context)
    /// Whether NCBI gives the context of the `length` letters of `sequence` (NCBISTDAA, as masked,
    /// with a byte before the first letter and one after the last, as `QueryFrame::aa_seq`) an
    /// ungapped Karlin block of these scores, so that it stays valid. A context without letters is
    /// not valid.
    pub(crate) fn is_valid_context(&self, sequence: &[u8], length: usize) -> bool {
        let (mut low, mut high) = (BLAST_SCORE_MAX, BLAST_SCORE_MIN);
        for &score in self.0.iter().flatten() {
            if score > BLAST_SCORE_MIN && score < BLAST_SCORE_MAX {
                low = low.min(score);
                high = high.max(score);
            }
        }
        if blast_score_chk(low, high).is_err() {
            return false;
        }
        let profile = compute_score_freq_profile_of(
            &compute_aa_composition(sequence, length),
            &compute_std_aa_composition(),
            low,
            high,
            |a, b| self.0[usize::from(a)][usize::from(b)],
        );
        compute_karlin_params_ungapped(&profile).is_ok()
    }
}

/// NCBI's error of a query batch whose score block cannot load the `-matrix` of an ungapped search
/// (BLASTX's `blastx::query_setup::unknown_matrix_message`, BLASTP's `unknown_matrix_message`), for
/// queries given by the messages that each has besides the error (BLASTP's queries hold the O
/// warning of a protein reader as well as `Sequence contains no data`, and its records are
/// another type): each query's error, then its messages as warnings,
/// sorted and without repeats as NCBI keeps them (`TSearchMessages::RemoveDuplicates`,
/// `report::query_warnings::sorted_query_messages`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:158-182 (cited at
/// `blastx::query_setup::unknown_matrix_message`: the text is `search_messages.ToString()`, every
/// message of each query)
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:919-926
pub(crate) fn unknown_matrix_message_of(messages: impl IntoIterator<Item = Vec<String>>) -> String {
    score_block_message(NOT_FOUND, messages)
}

/// `unknown_matrix_message_of` for the status `status` of the score block: `NOT_FOUND`, or
/// `NOT_A_MATRIX` for a file that NCBI's reader does not take.
fn score_block_message(status: i32, messages: impl IntoIterator<Item = Vec<String>>) -> String {
    use crate::ncbi_exception::Severity;
    use crate::report::query_warnings::push_search_message;
    let error = format!("Unknown error code {status}");
    let mut message = Vec::new();
    for query in messages {
        push_search_message(&mut message, Severity::Error, error.as_bytes());
        for warning in crate::report::query_warnings::sorted_query_messages(&query) {
            push_search_message(&mut message, Severity::Warning, warning.as_bytes());
        }
    }
    String::from_utf8(message).expect("messages of text are text")
}

#[cfg(test)]
#[path = "unknown_matrix_tests.rs"]
mod tests;
