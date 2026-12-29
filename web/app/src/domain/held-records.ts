// What the inputs of runs hold of a FASTA text (line WPUB, S15B): a text that a run has read can be had from that run again
// ("Edit Search"), whatever the form has done with it since.

const GT = 0x3e;
/** The bytes of a record's first line that it is looked up by. */
const KEY_BYTES = 64;

const isNewline = (byte: number | undefined): boolean => byte === 0x0a || byte === 0x0d;

/** A number for the first line of the record at `at` (FNV-1a of its first bytes); the same line gives the same number. */
function firstLineKey(bytes: Uint8Array, at: number): number {
  let key = 0x811c9dc5;
  for (let i = at; i < Math.min(bytes.length, at + KEY_BYTES) && !isNewline(bytes[i]); i++) key = Math.imul(key ^ bytes[i]!, 0x01000193);
  return key;
}

/** The start of the next record at or after `from`: a ">" that starts a line; the end of `bytes` where there is none. */
function nextRecord(bytes: Uint8Array, from: number): number {
  let at = bytes.indexOf(GT, from);
  while (at > 0 && !isNewline(bytes[at - 1])) at = bytes.indexOf(GT, at + 1);
  return at < 0 ? bytes.length : at;
}

/** Whether `text` is at `at`, and a record or the input ends where it ends. */
function isAt(bytes: Uint8Array, at: number, text: Uint8Array): boolean {
  let end = at + text.length;
  if (end > bytes.length) return false;
  for (let i = 0; i < text.length; i++) if (bytes[at + i] !== text[i]) return false;
  if (end < bytes.length && !isNewline(bytes[end])) return false;
  while (isNewline(bytes[end])) end++;
  return end === bytes.length || bytes[end] === GT;
}

/**
 * Which of `texts` (each one or more whole FASTA records) `bytes`, the input of a run, has as they are: from the start of a
 * record to the end of one. The line ends after a text do not count, as an input joined from several has its own there, and a
 * text of line ends only is in every input. One pass over `bytes`, however many texts there are.
 */
export function recordsWithin(bytes: Uint8Array, texts: readonly Uint8Array[]): readonly boolean[] {
  const wanted = new Map<number, Array<{ readonly index: number; readonly text: Uint8Array }>>();
  const held = texts.map((given, index) => {
    let end = given.length;
    while (end > 0 && isNewline(given[end - 1])) end--;
    const text = given.subarray(0, end);
    if (end === 0) return true;
    const key = firstLineKey(text, 0);
    const alike = wanted.get(key);
    if (alike === undefined) wanted.set(key, [{ index, text }]);
    else alike.push({ index, text });
    return false;
  });
  if (wanted.size === 0) return held;
  for (let at = 0; at < bytes.length; at = nextRecord(bytes, at + 1)) {
    for (const { index, text } of wanted.get(firstLineKey(bytes, at)) ?? []) held[index] ||= isAt(bytes, at, text);
  }
  return held;
}

/** Whether `row` is in `numbers`, its numbers one after the other (Knuth, Morris and Pratt: equal lengths of reads cost no more). */
export function hasRow(numbers: ArrayLike<number>, row: ArrayLike<number>): boolean {
  if (row.length === 0) return true;
  /** How much of the start of `row` its first i + 1 numbers end with. */
  const again = [0];
  for (let i = 1, k = 0; i < row.length; i++) {
    while (k > 0 && row[i] !== row[k]) k = again[k - 1]!;
    if (row[i] === row[k]) k++;
    again.push(k);
  }
  let k = 0;
  for (let i = 0; i < numbers.length; i++) {
    const number = numbers[i];
    while (k > 0 && number !== row[k]) k = again[k - 1]!;
    if (number === row[k]) k++;
    if (k === row.length) return true;
  }
  return false;
}
