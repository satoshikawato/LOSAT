//! The HSPs of a search as one Arrow struct array.
//!
//! The columns, names and types of pylosat's `HspTable` without `columns=` (python/src/table.rs,
//! `TABLE` and `IDENTITY`). The trial holds a copy of that list; before this crate ships, the list
//! moves to one place that both bindings read (capi/DESIGN.md of the trial).

use std::sync::Arc;

use arrow_array::ffi::{to_ffi, FFI_ArrowArray, FFI_ArrowSchema};
use arrow_array::{
    Array, ArrayRef, Float64Array, Int64Array, LargeStringArray, RecordBatch, StructArray,
};
use arrow_schema::ArrowError;
use engine::api::{HspRecord, Strand};

fn ints(hsps: &[HspRecord], value: impl Fn(&HspRecord) -> usize) -> ArrayRef {
    Arc::new(Int64Array::from_iter_values(
        hsps.iter().map(|hsp| value(hsp) as i64),
    ))
}

fn optional_ints(hsps: &[HspRecord], value: impl Fn(&HspRecord) -> Option<i64>) -> ArrayRef {
    Arc::new(hsps.iter().map(value).collect::<Int64Array>())
}

fn floats(hsps: &[HspRecord], value: impl Fn(&HspRecord) -> f64) -> ArrayRef {
    Arc::new(Float64Array::from_iter_values(hsps.iter().map(value)))
}

fn texts<'a, T: AsRef<str>>(
    hsps: &'a [HspRecord],
    value: impl Fn(&'a HspRecord) -> Option<T>,
) -> ArrayRef {
    Arc::new(hsps.iter().map(value).collect::<LargeStringArray>())
}

fn strand_name(strand: Option<Strand>) -> Option<&'static str> {
    strand.map(|strand| match strand {
        Strand::Plus => "plus",
        Strand::Minus => "minus",
    })
}

/// The table of `hsps`: a struct array of one row per HSP, in the order of the final hit list, and
/// its type. Both own their memory.
pub fn of_records(hsps: &[HspRecord]) -> Result<(FFI_ArrowArray, FFI_ArrowSchema), ArrowError> {
    // (name, values, nullable)
    let columns: Vec<(&str, ArrayRef, bool)> = vec![
        // The columns of `-outfmt 6`, in its order.
        (
            "qaccver",
            texts(hsps, |hsp| Some(hsp.query_id.to_string_lossy())),
            false,
        ),
        (
            "saccver",
            texts(hsps, |hsp| Some(hsp.subject_id.to_string_lossy())),
            false,
        ),
        ("pident", floats(hsps, HspRecord::percent_identity), false),
        ("length", ints(hsps, |hsp| hsp.length), false),
        (
            "mismatch",
            optional_ints(hsps, |hsp| Some(hsp.mismatch)),
            false,
        ),
        ("gapopen", ints(hsps, |hsp| hsp.gap_open), false),
        ("qstart", ints(hsps, |hsp| hsp.q_start), false),
        ("qend", ints(hsps, |hsp| hsp.q_end), false),
        ("sstart", ints(hsps, |hsp| hsp.s_start), false),
        ("send", ints(hsps, |hsp| hsp.s_end), false),
        ("evalue", floats(hsps, |hsp| hsp.e_value), false),
        ("bitscore", floats(hsps, |hsp| hsp.bit_score), false),
        // Other columns of `-outfmt`.
        (
            "score",
            optional_ints(hsps, |hsp| Some(i64::from(hsp.raw_score))),
            false,
        ),
        ("nident", ints(hsps, |hsp| hsp.num_ident), false),
        ("positive", ints(hsps, |hsp| hsp.num_positives), false),
        ("gaps", ints(hsps, |hsp| hsp.gaps), false),
        ("qlen", ints(hsps, |hsp| hsp.query_length), false),
        ("slen", ints(hsps, |hsp| hsp.subject_length), false),
        (
            "qframe",
            optional_ints(hsps, |hsp| hsp.query_frame.map(i64::from)),
            true,
        ),
        (
            "sframe",
            optional_ints(hsps, |hsp| hsp.subject_frame.map(i64::from)),
            true,
        ),
        (
            "sstrand",
            texts(hsps, |hsp| strand_name(hsp.subject_strand)),
            true,
        ),
        (
            "qseq",
            texts(hsps, |hsp| hsp.query_aligned.as_deref()),
            true,
        ),
        (
            "sseq",
            texts(hsps, |hsp| hsp.subject_aligned.as_deref()),
            true,
        ),
        // The fields of `HspRecord` without a column.
        (
            "query_strand",
            texts(hsps, |hsp| strand_name(hsp.query_strand)),
            true,
        ),
        (
            "sum_n",
            optional_ints(hsps, |hsp| hsp.sum_n.map(i64::from)),
            true,
        ),
        (
            "comp_adjust_method",
            optional_ints(hsps, |hsp| hsp.comp_adjust_method.map(i64::from)),
            true,
        ),
        // Which HSP a row is.
        ("index", ints(hsps, |hsp| hsp.index), false),
        ("q_idx", ints(hsps, |hsp| hsp.q_idx), false),
        ("s_idx", ints(hsps, |hsp| hsp.s_idx), false),
        ("rank", ints(hsps, |hsp| hsp.rank), false),
        ("round", ints(hsps, |hsp| hsp.round as usize), false),
        (
            "occurrence",
            optional_ints(hsps, |hsp| hsp.occurrence.map(i64::from)),
            true,
        ),
    ];
    let table = RecordBatch::try_from_iter_with_nullable(columns)?;
    to_ffi(&StructArray::from(table).to_data())
}
