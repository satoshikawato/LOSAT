//! NCBI Seq-ids of database sequences: the one place where LOSAT models, decodes, chooses
//! and prints the ids that a BLAST database built with `-parse_seqids` stores (NCBI's
//! `CSeq_id`, `CBlast_def_line_set` and the formatters' id helpers).
//!
//! - `accguide`: NCBI's accession guide and `IdentifyAccession` (the type of a bare
//!   accession), for `makeblastdb -parse_seqids`.
//! - `parse`: `CSeq_id`'s text parsers (`ParseIDs`, the bare-id constructor, the typed
//!   `Set`).
//! - `model`: the Seq-id value of every alternative (`ParsedSeqId`) and its serial writer
//!   (outfmt 8, 9, 11, 12, through `report::seqid::SeqId::Db`).
//! - `asn_text`: the reader of a Seq-id of NCBI's ASN.1 text (rpsbproc's archive, the PSSMs of
//!   `-in_pssm`).
//! - `ber`: the BER decoding of a header record (`decode_full_set`), whose reader
//!   `seqdb::header` shares for the ordinal ids of a database without parsed Seq-ids.
//! - `label`: the printings (`fasta`, `content`, `format_label`, `bare`,
//!   `seqid_list_string`, `first_gi`).
//! - `mask_handle`: when two Seq-ids are one `CSeq_id_Handle` (what `makeblastdb -mask_data`
//!   matches a mask to a sequence by, and the annotation index of a PSSM query keys its ranges
//!   by), and the order of handles.
//! - `rank`: `text_score` (Score, WorstRank), `best_rank_score` and `find_best`.
//! - `defline_set`: the definition lines of one sequence, the Seq-align id, the definition
//!   line of the subject Bioseq and of the shown id, and the joins of the formats that show
//!   every definition line.
//! - `family`: the record of a GenBank/EMBL/DDBJ family that handles hold, whose first type the
//!   search programs print for the ids of the family.
//! - `id_scope`: the ids of the queries and subjects of one search under `-parse_deflines`.
//! - `relation`: how two Seq-ids relate (`CSeq_id::Match`, an alignment row's id and a mask's, the
//!   scope's finding by an id itself or weakly): the one owner of those questions.
//!
//! A format chooses and prints a database sequence's ids only through these functions; it
//! keeps only its own joins and escaping. The search programs (psiblast too) take the ids of a
//! database with parsed Seq-ids from `seqdb::SeqDb::defline_set`.

pub mod accguide;
pub(crate) mod asn_text;
pub mod ber;
pub mod defline_set;
pub(crate) mod family;
pub mod id_scope;
pub mod label;
pub(crate) mod mask_handle;
pub mod model;
pub mod parse;
pub mod rank;
pub(crate) mod relation;

#[cfg(test)]
mod tests;

pub use defline_set::{BlastDefline, DeflineSet};
pub use model::ParsedSeqId;
