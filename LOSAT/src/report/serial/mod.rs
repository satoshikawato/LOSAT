//! NCBI serial-library output (the object streams behind outfmt 5, 8, 9, 11, 12 and 13-16).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:694-705
//!
//! `real` holds the real-number digits of every object stream; `encoder` the object-stream
//! calls that the type writers make, with one implementation per format (`asn_text`,
//! `json`, `asn_ber`); `seqalign` the Seq-annot of Seq-aligns of outfmt 8, 9 and 12 (`write_query`; the per-query
//! step `write_query_to` and the hit-list loop `write_hit_list_seqaligns` that the programs share);
//! `pssm` the `PssmWithParameters` of psiblast's `-out_pssm`; `bioseq` the Bioseq of an
//! archive's FASTA record and of a database sequence (blastdbcmd `%b`); `blastdb` the definition
//! lines of a database sequence (`Blast-def-line-set`, blastdbcmd `%d`); `asn_text_reader` the lexical layer of
//! NCBI's ASN.1 text object stream, which LOSAT's readers of ASN.1 text share; `asn_input` the
//! primitives of the ASN.1 text and binary (`asn_ber_reader`) object input streams that the
//! object stacks of the table reader and the mask reader call; `xml_reader` NCBI's
//! XML object stream for the types of an ASN.1 module (rpsbproc's BlastOutput input).

pub mod asn_ber;
pub(crate) mod asn_ber_reader;
pub(crate) mod asn_input;
pub mod asn_text;
pub(crate) mod asn_text_reader;
pub(crate) mod asn_types;
pub(crate) mod bioseq;
pub(crate) mod blastdb;
pub mod encoder;
pub mod json;
pub(crate) mod object_frame;
pub(crate) mod out_buffer;
pub mod pssm;
pub mod real;
pub mod seqalign;
pub(crate) mod seqalign_read;
pub mod xml;
pub(crate) mod xml_reader;

#[cfg(test)]
pub use seqalign::write_query;
pub use seqalign::SerialFormat;
pub(crate) use seqalign::{write_hit_list_seqaligns, write_query_to};

#[cfg(test)]
mod asn_ber_tests;
#[cfg(test)]
mod asn_text_octets_tests;
#[cfg(test)]
mod asn_text_string_tests;
#[cfg(test)]
mod real_tests;
#[cfg(test)]
mod seqalign_tests;
#[cfg(test)]
mod xml_archive_tests;
#[cfg(test)]
mod xml_reader_tests;
