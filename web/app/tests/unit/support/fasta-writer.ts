// Writes FASTA text for the extraction tests and keeps, for each record it writes, its letters and where it starts and
// ends: the test's own reference for what a reading of the record must give, made as the bytes are written, not read
// back from them. Every byte is ASCII, so a string's length is its length in bytes.

/** The letters that the reader stores: nucleotides (1) or amino acids (2), as `FastaParserKind`. */
export type ReaderKind = 1 | 2;

/** A seeded random source (mulberry32), so that a failing case can be run again. */
export function seeded(seed: number): () => number {
  let state = seed >>> 0;
  return () => {
    state = (state + 0x6d2b79f5) >>> 0;
    let t = state;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

export const pick = <T>(random: () => number, items: readonly T[]): T => items[Math.floor(random() * items.length)]!;
export const between = (random: () => number, low: number, high: number): number => low + Math.floor(random() * (high - low + 1));

/** Random letters from `alphabet`, each in lower case with probability `lower`. */
export function randomLetters(random: () => number, length: number, alphabet: string, lower = 0): string {
  let out = '';
  for (let i = 0; i < length; i++) {
    const letter = alphabet[Math.floor(random() * alphabet.length)]!;
    out += random() < lower ? letter.toLowerCase() : letter;
  }
  return out;
}

export type LineEnd = '\n' | '\r\n' | '\r';

/** How a record's letters are laid out in lines of `minWidth` to `maxWidth` letters (`width`: all of that width), each ended by `eol`. */
export interface Lines {
  readonly width: number | readonly [minWidth: number, maxWidth: number];
  readonly eol: LineEnd;
  /**
   * White space at line starts and ends, bytes between letters that the reader skips (digits, `-`, `.`, `?`, `_`, `!`,
   * `#`, and letters that the kind does not store), `;` comments at line ends, and comment and blank lines between them.
   * The first line of letters has only the white space: the reader checks that line (NCBI's `CheckDataLine`), and a short
   * one with other bytes ends the reading with its error.
   */
  readonly noise?: boolean;
}

export interface WrittenRecord {
  readonly id: string;
  /** The letters as the reader gives them: upper case, `U` of a nucleotide record as `T`. */
  readonly letters: string;
  /** The bytes [start, end) of the record in the text; `end` is set when the next record starts or the text is taken. */
  readonly start: number;
  end: number;
}

const NOT_STORED: Readonly<Record<ReaderKind, string>> = { 1: 'EFIJLOPQXZefijlopqxz*', 2: '' };
const SKIPPED = '0123456789-.?_!#';

export class FastaWriter {
  private text = '';
  readonly records: WrittenRecord[] = [];

  constructor(
    private readonly random: () => number,
    private readonly kind: ReaderKind,
  ) {}

  /** Text that is not part of a record's letters (before the first record: comments, blank lines). */
  raw(text: string): this {
    this.text += text;
    return this;
  }

  /**
   * Writes a record. With `title` null it has no defline: only the input's first record can (its bytes start the
   * input, with any text written before it).
   */
  record(title: string | null, letters: string, lines: Lines): WrittenRecord {
    this.close();
    if (title === null && this.records.length > 0) throw new Error('only the first record can be written without a defline');
    const start = title === null ? 0 : this.text.length;
    if (title !== null) this.text += `>${title}${lines.eol}`;
    const [low, high] = typeof lines.width === 'number' ? [lines.width, lines.width] : lines.width;
    const noise = lines.noise === true;
    const maybe = (chance: number, text: () => string) => {
      if (noise && this.random() < chance) this.text += text();
    };
    for (let i = 0; i < letters.length; ) {
      const width = low === high ? low : between(this.random, low, high);
      const first = i === 0;
      if (noise) this.betweenLines(lines.eol);
      maybe(0.3, () => pick(this.random, [' ', '\t', '\v', '\f', '  ']));
      for (const letter of letters.slice(i, i + width)) {
        this.text += letter;
        if (!first) maybe(0.05, () => pick(this.random, [...SKIPPED, ...NOT_STORED[this.kind]]));
      }
      i += width;
      maybe(0.2, () => pick(this.random, [' ', '  ', '\t']));
      if (!first) maybe(0.1, () => `;${randomLetters(this.random, 5, 'ACGTMK')} note`);
      this.text += lines.eol;
    }
    const upper = letters.toUpperCase();
    const record: WrittenRecord = { id: title === null ? '' : title.split(' ')[0]!, letters: this.kind === 1 ? upper.replaceAll('U', 'T') : upper, start, end: -1 };
    this.records.push(record);
    return record;
  }

  /** The text without its last line end, where it has one: a file whose last line is not ended. */
  unended(): string {
    this.text = this.toString().replace(/(?:\r\n|\r|\n)$/, '');
    const last = this.records[this.records.length - 1];
    if (last !== undefined) last.end = this.text.length;
    return this.text;
  }

  toString(): string {
    this.close();
    return this.text;
  }

  /** A comment line, a blank line or nothing, before a line of letters. */
  private betweenLines(eol: string): void {
    const roll = this.random();
    if (roll < 0.04) this.text += eol;
    else if (roll < 0.06) this.text += ` \t${eol}`;
    else if (roll < 0.1) this.text += `${pick(this.random, ['', ' ', '\t'])}${pick(this.random, [';', '!', '#'])} ACGT ${randomLetters(this.random, 4, 'ACDEFGHIKLMNPQRSTVWY')}${eol}`;
  }

  private close(): void {
    const last = this.records[this.records.length - 1];
    if (last !== undefined && last.end < 0) last.end = this.text.length;
  }
}
