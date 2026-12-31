import type { SequenceKind } from 'losat/domain';
// The application's estimate of whether a record is a nucleotide or a protein sequence
// (plan §5.4). It is a warning only: the program and its inputs never change because of it
// (design §3.1), and whether the engine can read a record is the engine's decision (the
// input check). The estimate counts the letters of the index scan's letter counts (`RecordColumns`); the data
// layer makes it once per record and keeps it as the record's `kind` (DataService.indexSource).

/** Nucleotide letters, A C G T U and N (upper case), as the share of all letters that marks a nucleotide sequence. */
const NUCLEOTIDE_LETTERS = new Set(['A', 'C', 'G', 'T', 'U', 'N'].map((letter) => letter.charCodeAt(0)));
const NUCLEOTIDE_SHARE = 0.9;
/** The bit that tells a lower-case ASCII letter from its upper case. */
const LOWER_CASE_BIT = 0x20;

/**
 * The estimated kind of a record from its letter counts: `counts[at]` of the byte `letters[at]`, for `at` from `start` to `end`
 * (a record's range of the scan's `countLetters` and `countValues`). Every byte follows one rule: A-Z and a-z count as upper
 * case, other bytes not. Undefined for a record without letters.
 */
export function estimateKind(letters: ArrayLike<number>, counts: ArrayLike<number>, start = 0, end = letters.length): SequenceKind | undefined {
  let all = 0;
  let nucleotides = 0;
  for (let at = start; at < end; at++) {
    // A-Z and a-z, as upper case; no other byte comes into that range by clearing the bit.
    const upper = letters[at]! & ~LOWER_CASE_BIT;
    if (upper < 0x41 || upper > 0x5a) continue;
    const count = counts[at]!;
    all += count;
    if (NUCLEOTIDE_LETTERS.has(upper)) nucleotides += count;
  }
  if (all === 0) return undefined;
  return nucleotides >= NUCLEOTIDE_SHARE * all ? 'nucleotide' : 'protein';
}

/** Whether the estimated kind of a record (`DatasetRecord.kind`) differs from the kind the program reads. */
export function looksLikeOtherKind(kind: SequenceKind | undefined, expected: SequenceKind): boolean {
  return kind !== undefined && kind !== expected;
}
