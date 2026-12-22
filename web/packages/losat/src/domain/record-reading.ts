// Which bytes of a run's input give the letters of its records (docs/web/abi_v2.md §4, `losat_web2_letters_begin`,
// ABI version 21). web/adapter/tests/scan_ncbi_properties.rs holds this rule against the engine's reader.

/** One record of a run's input: its index among the input's records and its bytes [start, end) in the input. */
export interface RecordPlace {
  readonly index: number;
  readonly start: number;
  readonly end: number;
}

/** The bytes [start, end) of the input to give the reader, and which records of them to read: their numbers from 0, rising. */
export interface RecordReading {
  readonly start: number;
  readonly end: number;
  readonly records: readonly number[];
}

const LF = 0x0a;
const CR = 0x0d;

/** `mixesLineEnds` of the inputs asked for: an input's bytes do not change, and an extraction asks more than once. */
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
 * The readings that give the letters of `places`: their records, one reading after another, are the places in their order.
 * Each record has a reading of its own bytes, as record 0; but NCBI's line reader joins lines by what it has read before in an
 * input that mixes a lone CR with LF, where a record's own bytes may give other letters. There one reading goes over the
 * whole input for all the places whose indexes rise, and each step back starts another: give the places by rising index.
 */
export function recordReadings(input: Uint8Array, places: readonly RecordPlace[]): RecordReading[] {
  if (!mixesLineEnds(input)) return places.map(({ start, end }) => ({ start, end, records: [0] }));
  const readings: { start: number; end: number; records: number[] }[] = [];
  let last = Infinity;
  for (const { index } of places) {
    if (index > last) readings.at(-1)!.records.push(index);
    else readings.push({ start: 0, end: input.length, records: [index] });
    last = index;
  }
  return readings;
}
