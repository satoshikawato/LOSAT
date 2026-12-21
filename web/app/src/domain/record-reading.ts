// Which bytes of a run's input give the letters of one of its records. The two interfaces and the function are those of
// the package's `losat/domain` record-reading.ts (ABI version 20), which replaces this file when it is on this branch.

/** One record of a run's input: its index among the input's records and its bytes [start, end) in the input. */
export interface RecordPlace {
  readonly index: number;
  readonly start: number;
  readonly end: number;
}

/** The bytes [start, end) of the input to give the reader, and which record of them to read, from 0. */
export interface RecordReading {
  readonly start: number;
  readonly end: number;
  readonly record: number;
}

const LF = 0x0a;
const CR = 0x0d;

/** `mixesLineEnds` of the inputs asked for: an input's bytes do not change, and an extraction asks once per record. */
const mixed = new WeakMap<Uint8Array, boolean>();

/** Whether the input has both a CR without its LF and an LF. */
function mixesLineEnds(input: Uint8Array): boolean {
  let known = mixed.get(input);
  if (known === undefined) {
    known = false;
    if (input.includes(LF)) {
      for (let at = input.indexOf(CR); at >= 0 && !known; at = input.indexOf(CR, at + 1)) known = input[at + 1] !== LF;
    }
    mixed.set(input, known);
  }
  return known;
}

/**
 * The record's own bytes and record 0; for an input that mixes a lone CR with LF, the whole input and the record's index:
 * NCBI's line reader joins lines there by what it has read before, so a record's own bytes may give other letters.
 */
export function recordReading(input: Uint8Array, place: RecordPlace): RecordReading {
  return mixesLineEnds(input) ? { start: 0, end: input.length, record: place.index } : { start: place.start, end: place.end, record: 0 };
}
