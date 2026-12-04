use std::io::{self, Write};

use crate::ncbi_str::truncate_spaces;
use crate::report::ostream::ReportWrite;
use crate::report::tabular::{HeaderTarget, TabularField};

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

// NCBI reference (598d8ae6): c++/include/objtools/align_format/tabular.hpp:417-441
/// One insertion of NCBI's (`ReportWrite::insertion`) of the text that `write` formats, however
/// many writes it makes: NCBI formats a number (`num_put`) or a score string (`GetScoreString`,
/// `NStr::DoubleToString`) whole before it inserts it, where Rust's formatting writes a float or a
/// negative integer in pieces.
#[inline]
pub(crate) fn insert_written<W: ReportWrite + ?Sized>(
    writer: &mut W,
    write: impl Fn(&mut dyn Write) -> io::Result<()>,
) -> io::Result<()> {
    let mut text = [0u8; 64];
    let mut cursor = io::Cursor::new(&mut text[..]);
    if write(&mut cursor).is_ok() {
        let len = cursor.position() as usize;
        return writer.insertion(&text[..len]);
    }
    // Longer than the stack's text (an E-value of `%.0f` above 1e63).
    let mut text = Vec::new();
    write(&mut text)?;
    writer.insertion(&text)
}

/// The twelve fields of a default tabular row (`qaccver saccver pident length mismatch gapopen
/// qstart qend sstart send evalue bitscore`) with the query and subject IDs as bytes, written as
/// they are (NCBI writes the IDs that it takes from the titles without converting them). Each
/// field, each delimiter and the closing `"\n"` is one insertion of NCBI's (`Print`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:214-217
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:252-255
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1108
#[allow(clippy::too_many_arguments)]
pub fn write_hit_fields_bytes<W: ReportWrite + ?Sized>(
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
    let mut delim = [0u8; 4];
    let delim = config.delimiter.encode_utf8(&mut delim).as_bytes();
    writer.insertion(query_id)?;
    writer.insertion(delim)?;
    writer.insertion(subject_id)?;
    writer.insertion(delim)?;
    // NCBI reference (598d8ae6): c++/include/objtools/align_format/tabular.hpp:437-441
    let identity = if config.ncbi_evalue_format {
        percent_identity_ncbi(num_ident, length)
    } else {
        identity
    };
    insert_written(writer, |w| {
        write!(w, "{:.prec$}", identity, prec = config.identity_decimals)
    })?;
    let mut digits = [0u8; 21];
    for value in [length as i64, mismatch, gapopen as i64] {
        writer.insertion(delim)?;
        writer.insertion(crate::utils::decimal::decimal_digits(
            value.unsigned_abs(),
            value < 0,
            &mut digits,
        ))?;
    }
    for value in [q_start, q_end, s_start, s_end] {
        writer.insertion(delim)?;
        writer.insertion(crate::utils::decimal::decimal_digits(
            value as u64,
            false,
            &mut digits,
        ))?;
    }
    writer.insertion(delim)?;
    insert_written(writer, |w| {
        if config.ncbi_evalue_format {
            write_evalue_ncbi_tabular(w, e_value)
        } else if e_value == 0.0 {
            write!(w, "0.0")
        } else if e_value < 0.001 {
            write!(w, "{:.2e}", e_value)
        } else {
            write!(w, "{:.6}", e_value)
        }
    })?;
    writer.insertion(delim)?;
    insert_written(writer, |w| {
        if config.ncbi_evalue_format {
            write_bitscore_ncbi(w, bit_score)
        } else {
            write!(w, "{:.prec$}", bit_score, prec = config.bit_score_decimals)
        }
    })?;
    writer.insertion(b"\n")
}

/// outfmt 7's lines before a query's rows (`PrintHeader`), each operand of NCBI's one insertion:
/// `# ` and the program and version (`program_version`, one string), psiblast's round
/// (`iteration`), the query's title (`AcknowledgeBlastQuery`: its bytes as they are, the ID of a
/// local query not shown, the spaces at its ends cut), then the database's name or `-subject`'s
/// text (`target`; `None`: only the query line's newline, as blastp's report without either), and
/// where the alignment set is known (`num_hits`) the names of `fields` (if there are hits) and the
/// count.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1264-1320
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:714-743
pub fn write_outfmt7_header<W: ReportWrite + ?Sized>(
    writer: &mut W,
    program_version: &dyn std::fmt::Display,
    iteration: Option<u32>,
    query_title: &[u8],
    target: Option<HeaderTarget<'_>>,
    fields: &[TabularField],
    num_hits: Option<usize>,
) -> io::Result<()> {
    writer.insertion(b"# ")?;
    insert_written(writer, |w| write!(w, "{program_version}"))?;
    writer.insertion(b"\n")?;
    if let Some(iteration) = iteration {
        writer.insertion(b"# Iteration: ")?;
        insert_written(writer, |w| write!(w, "{iteration}"))?;
        writer.insertion(b"\n")?;
    }
    write_outfmt7_query_line(writer, query_title)?;
    match target {
        Some(HeaderTarget::Database(database)) => {
            writer.insertion(b"\n# Database: ")?;
            writer.insertion(database)?;
            writer.insertion(b"\n")?;
        }
        Some(HeaderTarget::Subject(text)) => {
            writer.insertion(b"\n")?;
            writer.insertion(b"# ")?;
            writer.insertion(b"Subject")?;
            writer.insertion(b": ")?;
            writer.insertion(truncate_spaces(text))?;
            writer.insertion(b"\n")?;
        }
        None => writer.insertion(b"\n")?,
    }
    let Some(num_hits) = num_hits else {
        return Ok(());
    };
    if num_hits > 0 {
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1111-1238
        writer.insertion(b"# Fields: ")?;
        for (i, field) in fields.iter().enumerate() {
            if i > 0 {
                writer.insertion(b", ")?;
            }
            writer.insertion(field.header_name().as_bytes())?;
        }
        writer.insertion(b"\n")?;
    }
    writer.insertion(b"# ")?;
    insert_written(writer, |w| write!(w, "{num_hits}"))?;
    writer.insertion(b" hits found")?;
    writer.insertion(b"\n")
}

/// The `# Query: ` line of the outfmt 7 header of a query with the title `query_title`
/// (the bytes as they are; the ID of a local query is not shown): `# `, `Query`, `: ` and the
/// title, each one insertion, without the newline, which starts the next line's insertion.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1305-1308
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:725-743
pub fn write_outfmt7_query_line<W: ReportWrite + ?Sized>(
    writer: &mut W,
    query_title: &[u8],
) -> io::Result<()> {
    writer.insertion(b"# ")?;
    writer.insertion(b"Query")?;
    writer.insertion(b": ")?;
    writer.insertion(truncate_spaces(query_title))
}

/// outfmt 7's last line (`PrintNumProcessed`): three insertions.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1322-1325
pub fn write_outfmt7_epilog<W: ReportWrite + ?Sized>(
    writer: &mut W,
    num_queries: usize,
) -> io::Result<()> {
    writer.insertion(b"# BLAST processed ")?;
    insert_written(writer, |w| write!(w, "{num_queries}"))?;
    writer.insertion(b" queries\n")
}

// =============================================================================
// outfmt 7: Tabular with comment lines (NCBI BLAST compatible)
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:PrintHeader()
// =============================================================================

#[cfg(test)]
#[path = "outfmt6_tests.rs"]
mod tests;
