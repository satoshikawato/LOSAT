// Nucleotides as the tests' own references read them: the other strand, the translation by NCBI's genetic codes, and coding
// sequences placed in a frame. Written for the tests, apart from the application and the engine that they judge.

/** NCBI's genetic codes by their number (`-query_gencode`, `-db_gencode`): the amino acids of the codons, bases in the order TCAG. */
const CODES: Readonly<Record<number, string>> = {
  1: 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
  2: 'FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG',
  4: 'FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
};
const BASES = 'TCAG';
/** The bases of each IUPAC letter. */
const IUPAC: Readonly<Record<string, string>> = {
  ...{ A: 'A', C: 'C', G: 'G', T: 'T', R: 'AG', Y: 'CT', K: 'GT', M: 'AC', S: 'CG', W: 'AT' },
  ...{ B: 'CGT', V: 'ACG', D: 'AGT', H: 'ACT', N: 'ACGT' },
};
const letterOf = (bases: ReadonlySet<string>): string => Object.entries(IUPAC).find(([, of]) => of.length === bases.size && [...of].every((base) => bases.has(base)))![0];
const COMPLEMENT = Object.fromEntries(
  Object.entries(IUPAC).map(([letter, of]) => [letter, letterOf(new Set([...of].map((base) => 'TGCA'['ACGT'.indexOf(base)]!)))]),
);

export const reverseComplement = (letters: string): string => [...letters].reverse().map((letter) => COMPLEMENT[letter]!).join('');

/** The letters of proteins that stand for two amino acids. */
const EITHER: ReadonlyArray<readonly [letter: string, of: string]> = [['B', 'DN'], ['Z', 'EQ'], ['J', 'IL']];

/**
 * The amino acid of a codon: that of all its readings, the letter that stands for the two amino acids of its readings, or X.
 * NCBI BLAST+ 2.17.0 shows the same letter in qseq and sseq for each of the 3,311 codons with a letter for several bases.
 */
function aminoAcid(codon: string, code: string): string {
  const [first, second, third] = [...codon].map((letter) => [...IUPAC[letter]!]);
  const read = new Set(first!.flatMap((a) => second!.flatMap((b) => third!.map((c) => code[BASES.indexOf(a) * 16 + BASES.indexOf(b) * 4 + BASES.indexOf(c)]!))));
  return read.size === 1 ? [...read][0]! : (EITHER.find(([, of]) => [...read].every((letter) => of.includes(letter)))?.[0] ?? 'X');
}

export function translate(nucleotides: string, code = 1): string {
  if (nucleotides.length % 3 !== 0) throw new Error(`${nucleotides.length} nucleotides are not whole codons`);
  return (nucleotides.match(/.../g) ?? []).map((codon) => aminoAcid(codon, CODES[code]!)).join('');
}

/** A coding sequence of a protein, each codon one of its amino acid's by chance. */
export function coding(random: () => number, protein: string, code = 1): string {
  const table = CODES[code]!;
  const codons = Array.from({ length: 64 }, (_, i) => BASES[i >> 4]! + BASES[(i >> 2) & 3]! + BASES[i & 3]!);
  return [...protein]
    .map((letter) => {
      const choices = codons.filter((_, i) => table[i] === letter);
      if (choices.length === 0) throw new Error(`no codon of ${letter}`);
      return choices[Math.floor(random() * choices.length)]!;
    })
    .join('');
}

/** The six reading frames. */
export const FRAMES = [1, 2, 3, -1, -2, -3] as const;
export type Frame = (typeof FRAMES)[number];

/** `nucleotides` with `codons` written over it from the first position at or after `at` (0-based) that puts them in `frame`. */
export function placed(nucleotides: string, at: number, codons: string, frame: Frame): string {
  const frameAt = (start: number) => (frame > 0 ? start : nucleotides.length - start - codons.length) % 3;
  let start = at;
  while (frameAt(start) !== Math.abs(frame) - 1) start++;
  if (start + codons.length > nucleotides.length) throw new Error(`no room for ${codons.length} nucleotides at ${start}`);
  return nucleotides.slice(0, start) + (frame > 0 ? codons : reverseComplement(codons)) + nucleotides.slice(start + codons.length);
}
