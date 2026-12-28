//! `CSeq_id::EAccessionInfo`: the parts of its values that LOSAT reads (the other ones and the names of
//! the values are in `acc_info_tests.rs`: only `make_accguide.py` and the tests read them).
//!
//! NCBI reference (598d8ae6): c++/include/objects/seqloc/Seq_id.hpp:246-260,262-303,305-318

// NCBI reference (598d8ae6): datatool's include/objects/seqloc/Seq_id_.hpp (generated from
// seqloc.asn:24-45): `E_Choice` = 0 for `e_not_set`, then 1 + the position of the
// alternative (`e_Local` 1 ... `e_Named_annot_track` 20); `eSeqId_<type>` = `e_<Type>`
// (Seq_id.hpp:221-244, `eSeqId_refseq` = `eSeqId_other`).
pub const SEQID_NOT_SET: u32 = 0;
pub const SEQID_LOCAL: u32 = 1;
pub const SEQID_GIBBSQ: u32 = 2;
pub const SEQID_GIBBMT: u32 = 3;
pub const SEQID_GIIM: u32 = 4;
pub const SEQID_GENBANK: u32 = 5;
pub const SEQID_EMBL: u32 = 6;
pub const SEQID_PIR: u32 = 7;
pub const SEQID_SWISSPROT: u32 = 8;
pub const SEQID_PATENT: u32 = 9;
pub const SEQID_OTHER: u32 = 10;
pub const SEQID_REFSEQ: u32 = SEQID_OTHER;
pub const SEQID_GENERAL: u32 = 11;
pub const SEQID_GI: u32 = 12;
pub const SEQID_DDBJ: u32 = 13;
pub const SEQID_PRF: u32 = 14;
pub const SEQID_PDB: u32 = 15;
pub const SEQID_TPG: u32 = 16;
pub const SEQID_TPE: u32 = 17;
pub const SEQID_TPD: u32 = 18;
pub const SEQID_GPIPE: u32 = 19;
pub const SEQID_NAMED_ANNOT_TRACK: u32 = 20;

pub const TYPE_MASK: u32 = 0xff;
pub const F_NUC: u32 = 0x8000_0000;
pub const F_PROT: u32 = 0x4000_0000;
pub const F_SEQ: u32 = 0;
pub const F_PREDICTED: u32 = 0x2000_0000;
pub const F_SPECIALS: u32 = 0x1000_0000;
pub const F_MASTER: u32 = 0x0800_0000;
pub const FLAG_MASK: u32 = 0xff00_0000;

pub const OTHER: u32 = 0 << 8;
pub const MRNA: u32 = 4 << 8;
pub const NCRNA: u32 = 5 << 8;
pub const TSA: u32 = 9 << 8;
pub const UNIQUE: u32 = 12 << 8;
pub const CON: u32 = 130 << 8;
pub const WGS: u32 = 131 << 8;
pub const CHROMOSOME: u32 = 133 << 8;
pub const WGS_INTERMED: u32 = 135 << 8;
pub const TARGETED: u32 = 139 << 8;
pub const DIVISION_MASK: u32 = 0xff00;

pub(super) const NUC: u32 = F_NUC;
pub(super) const PROT: u32 = F_PROT;
pub(super) const SEQ: u32 = F_SEQ;

/// `NCBI_ACC` of the type, the division and the molecule.
pub(super) const fn acc(seq_id: u32, division: u32, mol: u32) -> u32 {
    seq_id | division | mol
}

/// `eAcc_unknown`.
pub const UNKNOWN: u32 = acc(SEQID_NOT_SET, OTHER, SEQ);
/// `eAcc_local`.
pub const LOCAL: u32 = acc(SEQID_LOCAL, OTHER, SEQ);
/// `eAcc_general`, `eAcc_general_nuc`.
pub const GENERAL: u32 = acc(SEQID_GENERAL, OTHER, SEQ);
pub const GENERAL_NUC: u32 = acc(SEQID_GENERAL, OTHER, NUC);
/// `eAcc_gi`.
pub const GI: u32 = acc(SEQID_GI, OTHER, SEQ);

#[cfg(test)]
#[path = "acc_info_tests.rs"]
pub(super) mod names;
