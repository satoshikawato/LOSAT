use std::io::{self, Write};

use crate::ncbi_str::truncate_spaces;

// =============================================================================
// NCBI Output Format Types
// =============================================================================

/// Output format enum matching NCBI BLAST -outfmt options
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum OutputFormat {
    /// 0 = Pairwise alignment view (traditional BLAST output)
    Pairwise = 0,
    /// 6 = Tabular output (tab-separated values)
    #[default]
    Tabular = 6,
    /// 7 = Tabular output with comment lines (headers)
    TabularWithComments = 7,
}

impl OutputFormat {
    /// The number of a format value and the custom field specifications after it, if any (the
    /// value trimmed, cut at its first whitespace).
    pub fn split_fields(s: &str) -> (&str, Option<&str>) {
        let s = s.trim();
        match s.find(char::is_whitespace) {
            Some(idx) => {
                let (f, rest) = s.split_at(idx);
                (f.trim(), Some(rest.trim()))
            }
            None => (s, None),
        }
    }
}

/// Output format configuration
#[derive(Debug, Clone)]
pub struct OutputConfig {
    /// Whether to use NCBI-compatible E-value formatting
    pub ncbi_evalue_format: bool,
    /// Delimiter between fields (default: tab)
    pub delimiter: char,
    /// Number of decimal places for identity
    pub identity_decimals: usize,
    /// Number of decimal places for bit score
    pub bit_score_decimals: usize,
}

impl Default for OutputConfig {
    fn default() -> Self {
        Self {
            ncbi_evalue_format: false,
            delimiter: '\t',
            identity_decimals: 3,
            bit_score_decimals: 1,
        }
    }
}

impl OutputConfig {
    /// Configuration for NCBI BLAST compatible output
    pub fn ncbi_compat() -> Self {
        Self {
            ncbi_evalue_format: true,
            delimiter: '\t',
            identity_decimals: 3,
            bit_score_decimals: 1,
        }
    }
}

/// Context for report generation
#[derive(Debug, Clone)]
pub struct ReportContext {
    /// Subject/database file name or description
    pub subject_name: Option<Vec<u8>>,
    /// Fully formatted database label for pairwise formatting
    pub database_name: Option<Vec<u8>>,
    /// Program name (blastn, tblastx, etc.)
    pub program: String,
}

impl Default for ReportContext {
    fn default() -> Self {
        Self {
            subject_name: None,
            database_name: None,
            program: "blast".to_string(),
        }
    }
}

/// Format scientific notation with NCBI-style exponent padding.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:965-988
/// NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp:2389-2402
fn format_scientific_ncbi(value: f64, precision: usize) -> String {
    let mut raw = format!("{:.*e}", precision, value);
    let exp_pos = match raw.find('e').or_else(|| raw.find('E')) {
        Some(pos) => pos,
        None => return raw,
    };

    // Force lowercase exponent marker to match NCBI output.
    if raw.as_bytes()[exp_pos] == b'E' {
        raw.replace_range(exp_pos..=exp_pos, "e");
    }

    let exp_start = exp_pos + 1;
    if exp_start >= raw.len() {
        return raw;
    }

    let has_sign = matches!(raw.as_bytes()[exp_start], b'+' | b'-');
    if !has_sign {
        raw.insert(exp_start, '+');
    }
    // The exponent's digits start after its sign, whether inserted or already there.
    let digits_start = exp_start + 1;

    let digits_len = raw.len().saturating_sub(digits_start);
    if digits_len < 2 {
        raw.insert(digits_start, '0');
    }

    raw
}

/// Write scientific notation with NCBI-style exponent padding.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:965-988
fn write_scientific_ncbi<W: Write + ?Sized>(
    writer: &mut W,
    value: f64,
    precision: usize,
) -> io::Result<()> {
    let formatted = format_scientific_ncbi(value, precision);
    writer.write_all(formatted.as_bytes())
}

/// A number as the `write_*` function `write` writes it, as a `String`: the one form of NCBI's
/// `GetScoreString` texts (`write_evalue_ncbi_base`, `write_evalue_ncbi_tabular`,
/// `write_bitscore_ncbi`), which the writers of tabular rows write in place.
fn formatted(write: impl FnOnce(&mut Vec<u8>) -> io::Result<()>) -> String {
    let mut out = Vec::with_capacity(16);
    write(&mut out).expect("a Vec takes every byte");
    String::from_utf8(out).expect("ASCII")
}

/// Format E-value exactly as NCBI BLAST does (base GetScoreString logic). The value is the
/// one that NCBI's readers of the Seq-align take: -1 for the E-value that it lacks, a NaN
/// (`seqalign_evalue_read`), which prints as 0.0.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:965-983
pub fn format_evalue_ncbi(e_value: f64) -> String {
    formatted(|out| write_evalue_ncbi_base(out, e_value))
}

/// Format E-value exactly as NCBI BLAST does for tabular output (the readers' value, as
/// `format_evalue_ncbi`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1332-1337
pub fn format_evalue_ncbi_tabular(e_value: f64) -> String {
    formatted(|out| write_evalue_ncbi_tabular(out, e_value))
}

/// Format bit score exactly as NCBI BLAST does: `write_bitscore_ncbi`.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:986-994
pub fn format_bitscore_ncbi(bit_score: f64) -> String {
    formatted(|out| write_bitscore_ncbi(out, bit_score))
}

/// The total bit score of a description table row (`total_bit_string`), which `GetScoreString`
/// formats as the bit score but with `%2.1lf` below 99.9.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:994-1003
pub fn format_total_bitscore_ncbi(total_bit_score: f64) -> String {
    if total_bit_score > 99.9 {
        format_bitscore_ncbi(total_bit_score)
    } else {
        format!("{:2.1}", total_bit_score)
    }
}

/// Format percent identity exactly as NCBI tabular output does.
///
/// NCBI reference (598d8ae6): c++/include/objtools/align_format/tabular.hpp:437-441
/// NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp:2388-2401
pub fn format_percent_identity_ncbi(
    num_ident: usize,
    alignment_length: usize,
    precision: usize,
) -> String {
    let perc_ident = percent_identity_ncbi(num_ident, alignment_length);
    format!("{:.prec$}", perc_ident, prec = precision)
}

/// The value that `format_percent_identity_ncbi` prints, not rounded: the expression of
/// `x_PrintPercentIdentical` (c++/include/objtools/align_format/tabular.hpp:437-442, above).
pub fn percent_identity_ncbi(num_ident: usize, alignment_length: usize) -> f64 {
    if alignment_length > 0 {
        (num_ident as f64 / alignment_length as f64) * 100.0
    } else {
        0.0
    }
}

/// Write E-value exactly as NCBI BLAST does (base `GetScoreString` logic) for a `GetAlnScores`
/// double as it is: a NaN (such as `NOT-A-NUMBER` in an archive), which no comparison takes, gets
/// the last form (`%2.0lf`: glibc's `-nan` or `nan`, `write_nan`); the finite values take the
/// comparisons they always took.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:965-983
#[inline]
pub(crate) fn write_evalue_ncbi_base_raw<W: Write + ?Sized>(
    writer: &mut W,
    e_value: f64,
) -> io::Result<()> {
    if e_value == 0.0 || e_value < 1.0e-180 {
        write!(writer, "0.0")
    } else if e_value < 0.0009 {
        // NCBI's `%2.0le` (below 1.0e-99) and `%3.0le` (below 0.0009) print the same bytes: the
        // `%.0le` text (`de-XX`, at least 5 characters) is wider than either width.
        write_scientific_ncbi(writer, e_value, 0)
    } else if e_value < 0.1 {
        write!(writer, "{:.3}", e_value)
    } else if e_value < 1.0 {
        write!(writer, "{:.2}", e_value)
    } else if e_value < 10.0 {
        write!(writer, "{:.1}", e_value)
    } else if e_value >= 10.0 {
        write!(writer, "{:.0}", e_value)
    } else {
        write_nan(writer, e_value, 2)
    }
}

/// Write E-value exactly as NCBI BLAST does (base GetScoreString logic), the search readers' value
/// (`seqalign_evalue_read`, turning an absent NaN into -1 so it prints `0.0`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:965-983
#[inline]
pub(crate) fn write_evalue_ncbi_base<W: Write + ?Sized>(
    writer: &mut W,
    e_value: f64,
) -> io::Result<()> {
    write_evalue_ncbi_base_raw(
        writer,
        crate::report::serial::seqalign::seqalign_evalue_read(e_value),
    )
}

/// Write E-value exactly as NCBI BLAST does for tabular output for a `GetAlnScores` double as it
/// is (`write_evalue_ncbi_base_raw`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1332-1337
#[inline]
pub(crate) fn write_evalue_ncbi_tabular_raw<W: Write + ?Sized>(
    writer: &mut W,
    e_value: f64,
) -> io::Result<()> {
    if e_value == 0.0 || e_value < 1.0e-180 {
        write!(writer, "0.0")
    } else if e_value < 0.0009 {
        write_scientific_ncbi(writer, e_value, 2)
    } else {
        write_evalue_ncbi_base_raw(writer, e_value)
    }
}

/// Write E-value exactly as NCBI BLAST does for tabular output, the search readers' value
/// (`seqalign_evalue_read`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1332-1337
pub(crate) fn write_evalue_ncbi_tabular<W: Write + ?Sized>(
    writer: &mut W,
    e_value: f64,
) -> io::Result<()> {
    write_evalue_ncbi_tabular_raw(
        writer,
        crate::report::serial::seqalign::seqalign_evalue_read(e_value),
    )
}

/// Write bit score exactly as NCBI BLAST does: `%5.3le` above 99999, `%3.0ld` of the `long` above
/// 99.9, `%4.1lf` otherwise. The comparisons are NCBI's turned around (`<= 99.9` first, the most
/// common), so that what no comparison takes is the NaN, which `%4.1lf` writes as glibc's `-nan`
/// or ` nan` (`write_nan`); plus infinity takes `%5.3le`, `  inf`.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:986-993
pub(crate) fn write_bitscore_ncbi<W: Write + ?Sized>(
    writer: &mut W,
    bit_score: f64,
) -> io::Result<()> {
    if bit_score <= 99.9 {
        write!(writer, "{:4.1}", bit_score)
    } else if bit_score <= 99999.0 {
        // NCBI: "%3.0ld" with `bit_score` cast to `long` truncates toward zero before formatting,
        // in a field of 3 (a score in (99.9, 100) is " 99").
        write!(writer, "{:3}", bit_score as i64)
    } else if bit_score < f64::INFINITY {
        write_scientific_ncbi(writer, bit_score, 3)
    } else if bit_score > 99999.0 {
        writer.write_all(b"  inf")
    } else {
        write_nan(writer, bit_score, 4)
    }
}

/// glibc's `printf` of a NaN (`%f` and `%e`) in a field of `width`: `-nan` where its sign bit is
/// set (the NaN of NCBI's reader of `NOT-A-NUMBER` in an archive, blast_formatter), else `nan`,
/// right-aligned.
fn write_nan<W: Write + ?Sized>(writer: &mut W, value: f64, width: usize) -> io::Result<()> {
    let text = if value.is_sign_negative() {
        "-nan"
    } else {
        "nan"
    };
    write!(writer, "{text:>width$}")
}

/// The most writes that a row of `write_hit_fields_bytes` with `OutputConfig::ncbi_compat` makes,
/// the bytes that the report pools reserve a row for the ends of their writes, one byte for a write
/// of fewer than 128 bytes (`CutBuffer::of_writes`): blastn's pieces (`blastn/x_tab_par.rs`,
/// `Piece::default_ends`) and tblastx's chunks (`tblastx/x_rpt_par.rs`, `format_chunk`). 1 for
/// each of the two ids and 1 for the delimiter between them; 2 for each of the eight
/// `write!("{}{}", delim, x)` of the identity, the length, the mismatches, the gap opens and the
/// four coordinates (the delimiter, and the number in one write whatever its digits: the identity's
/// text, the others never negative: `usize`, and the mismatches an `i64` that both pools make of a
/// `usize`, blastn's count and tblastx's length less its identities; a sign would be one more
/// write); 1 for the delimiter before the E-value; at most 3 for the E-value
/// (`write_evalue_ncbi_tabular`: `0.0`, the scientific forms and `{:.0}` 1; `{:.3}` (`0.052`) the
/// parts `0.`, its zeros and its digits, 3; `{:.2}` 2, or 3 where it rounds to `1.00`; `{:.1}` its
/// integer digits, `.` and its decimal, 3); 1 for the delimiter before the bit score; at most 4 for
/// the bit score (`write_bitscore_ncbi`: `{:4.1}` of a score from 0.95 to 9.95 its fill character
/// and three parts, ` 9.5`, of a negative one its sign and three parts, of the others 3; `{:3}` 1,
/// or 2 with its fill character, ` 99`; the scientific form and `  inf` 1); and 1 for the newline:
/// 3 + 16 + 1 + 3 + 1 + 4 + 1 = 29, and at least 24. `std::fmt` writes each part of a float, each
/// fill character and each sign as a write of its own and skips the empty pieces of a format
/// (`a_default_rows_writes_are_in_its_reservation` in `blastn/x_tab_par_tests.rs`). A write of 128
/// bytes or more (an id that long, a number of 128 digits or more) takes one more byte for each 7
/// bits, or part of them, of its length beyond the first 7, which this does not count (the buffer
/// of the ends then grows as any `Vec`).
pub(crate) const DEFAULT_ROW_WRITES: usize = 29;

/// The twelve fields of a default tabular row (`qaccver saccver pident length mismatch gapopen
/// qstart qend sstart send evalue bitscore`) with the query and subject IDs as bytes, written as
/// they are (NCBI writes the IDs that it takes from the titles without converting them).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:214-217
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:252-255
#[allow(clippy::too_many_arguments)]
pub fn write_hit_fields_bytes<W: Write + ?Sized>(
    writer: &mut W,
    query_id: &[u8],
    subject_id: &[u8],
    identity: f64,
    num_ident: usize,
    length: usize,
    mismatch: i64,
    gapopen: usize,
    q_start: usize,
    q_end: usize,
    s_start: usize,
    s_end: usize,
    e_value: f64,
    bit_score: f64,
    config: &OutputConfig,
) -> io::Result<()> {
    let delim = config.delimiter;
    writer.write_all(query_id)?;
    write!(writer, "{}", delim)?;
    writer.write_all(subject_id)?;
    // NCBI reference (598d8ae6): c++/include/objtools/align_format/tabular.hpp:437-441
    let identity_fmt = if config.ncbi_evalue_format {
        format_percent_identity_ncbi(num_ident, length, config.identity_decimals)
    } else {
        format!("{:.prec$}", identity, prec = config.identity_decimals)
    };
    write!(writer, "{}{}", delim, identity_fmt)?;
    write!(writer, "{}{}", delim, length)?;
    write!(writer, "{}{}", delim, mismatch)?;
    write!(writer, "{}{}", delim, gapopen)?;
    write!(writer, "{}{}", delim, q_start)?;
    write!(writer, "{}{}", delim, q_end)?;
    write!(writer, "{}{}", delim, s_start)?;
    write!(writer, "{}{}", delim, s_end)?;
    write!(writer, "{}", delim)?;
    if config.ncbi_evalue_format {
        write_evalue_ncbi_tabular(writer, e_value)?;
    } else if e_value == 0.0 {
        write!(writer, "0.0")?;
    } else if e_value < 0.001 {
        write!(writer, "{:.2e}", e_value)?;
    } else {
        write!(writer, "{:.6}", e_value)?;
    }
    write!(writer, "{}", delim)?;
    if config.ncbi_evalue_format {
        write_bitscore_ncbi(writer, bit_score)?;
    } else {
        write!(
            writer,
            "{:.prec$}",
            bit_score,
            prec = config.bit_score_decimals
        )?;
    }
    writeln!(writer)
}

/// Writes the default tabular row of `fields`: whole, as one write, where an observer's probe marks
/// it as the row of its HSP (`FormatProbe::whole_row`: the calls with an observer, `run_collect`,
/// `run_batches` and LOSAT Web's), and piece by piece, up to `DEFAULT_ROW_WRITES` writes, where none
/// does (the command line's stream and the report pools' buffers, where each piece is an insertion
/// of NCBI's; the caller's writer of `api::run`). The one test of the probe comes before the fields
/// are read, so that a row without a probe costs what `write_hit_fields_bytes` costs.
#[inline(always)]
pub(crate) fn write_hit_row<'a, W: Write + ?Sized>(
    writer: &mut W,
    probe: Option<(
        &mut crate::api::local_blast::FormatProbe<'_>,
        crate::api::local_blast::HspIndex,
    )>,
    config: &OutputConfig,
    fields: impl FnOnce() -> HitFields<'a>,
) -> io::Result<()> {
    match probe {
        Some((probe, hsp)) => probe.whole_row(writer, hsp, |row| fields().write(row, config)),
        None => fields().write(writer, config),
    }
}

/// The values of a default tabular row (`write_hit_row`).
pub(crate) struct HitFields<'a> {
    pub query_id: &'a [u8],
    pub subject_id: &'a [u8],
    pub identity: f64,
    pub num_ident: usize,
    pub length: usize,
    pub mismatch: i64,
    pub gapopen: usize,
    pub q_start: usize,
    pub q_end: usize,
    pub s_start: usize,
    pub s_end: usize,
    pub e_value: f64,
    pub bit_score: f64,
}

impl HitFields<'_> {
    #[inline(always)]
    fn write<W: Write + ?Sized>(&self, writer: &mut W, config: &OutputConfig) -> io::Result<()> {
        write_hit_fields_bytes(
            writer,
            self.query_id,
            self.subject_id,
            self.identity,
            self.num_ident,
            self.length,
            self.mismatch,
            self.gapopen,
            self.q_start,
            self.q_end,
            self.s_start,
            self.s_end,
            self.e_value,
            self.bit_score,
            config,
        )
    }
}

/// The `# Query: ` line of the outfmt 7 header of a query with the title `query_title`
/// (the bytes as they are; the ID of a local query is not shown).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1305-1308
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:725-743
/// The line ends with the `\n` that `x_PrintQueryAndDbNames` writes before `# Database:`
/// (tabular.cpp:1310-1311).
pub fn write_outfmt7_query_line<W: Write + ?Sized>(
    writer: &mut W,
    query_title: &[u8],
) -> io::Result<()> {
    writer.write_all(b"# Query: ")?;
    writer.write_all(truncate_spaces(query_title))?;
    writer.write_all(b"\n")
}

// =============================================================================
// outfmt 7: Tabular with comment lines (NCBI BLAST compatible)
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:PrintHeader()
// =============================================================================

#[cfg(test)]
#[path = "outfmt6_tests.rs"]
mod tests;
