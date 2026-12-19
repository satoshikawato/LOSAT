import type { SequenceKind } from 'losat/domain';
// The application's estimate of whether a record is a nucleotide or a protein sequence
// (plan §5.4). It is a warning only: the program and its inputs never change because of it
// (design §3.1), and whether the engine can read a record is the engine's decision (the
// input check). The estimate counts the letters of the index scan's `residue_counts`; the data
// layer makes it once per record and keeps it as the record's `kind` (DataService.indexSource).

/** Nucleotide letters, A C G T U and N (upper case), as the share of all letters that marks a nucleotide sequence. */
const NUCLEOTIDE_LETTERS = new Set(['A', 'C', 'G', 'T', 'U', 'N'].map((letter) => letter.charCodeAt(0)));
const NUCLEOTIDE_SHARE = 0.9;
/** The bit that tells a lower-case ASCII letter from its upper case. */
const LOWER_CASE_BIT = 0x20;

/** The estimated kind, or undefined for a record without letters (the keys A-Z and a-z). */
export function estimateKind(residueCounts: Readonly<Record<string, number>>): SequenceKind | undefined {
  let letters = 0;
  let nucleotides = 0;
  for (const key of Object.keys(residueCounts)) {
    if (key.length !== 1) continue;
    // A-Z and a-z, as upper case; no other code comes into that range by clearing the bit.
    const upper = key.charCodeAt(0) & ~LOWER_CASE_BIT;
    if (upper < 0x41 || upper > 0x5a) continue;
    const count = residueCounts[key]!;
    letters += count;
    if (NUCLEOTIDE_LETTERS.has(upper)) nucleotides += count;
  }
  if (letters === 0) return undefined;
  return nucleotides >= NUCLEOTIDE_SHARE * letters ? 'nucleotide' : 'protein';
}

/** Whether the estimated kind of a record (`DatasetRecord.kind`) differs from the kind the program reads. */
export function looksLikeOtherKind(kind: SequenceKind | undefined, expected: SequenceKind): boolean {
  return kind !== undefined && kind !== expected;
}
