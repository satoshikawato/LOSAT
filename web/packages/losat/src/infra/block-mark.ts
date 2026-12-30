// The mark by which a block of a file is told from another reading of it (`FileBlocks`): MurmurHash3 (x86, 128 bits,
// seed 0; Austin Appleby, public domain). It is no SHA-256: nobody makes a file to meet it, and it costs little beside the
// reading, where the browser's SHA-256 holds the thread that reads the file (Chromium), or needs a copy of the bytes for
// another one: 0.9 to 3 s for 800 MB.

/** The 128 bits of `bytes`, as text. Bytes of one length that differ within 16 bytes from a multiple of 16 on always differ in it. */
export function blockMark(bytes: Uint8Array): string {
  const whole = bytes.length >>> 4;
  // Not `slice`, which is no copy of the bytes of a Node Buffer.
  const aligned = bytes.byteOffset % 4 === 0 ? bytes : new Uint8Array(bytes);
  const words = new Int32Array(aligned.buffer, aligned.byteOffset, whole * 4);
  let a = 0;
  let b = 0;
  let c = 0;
  let d = 0;
  for (let i = 0; i < words.length; i += 4) {
    a = (rotate(a ^ scramble(words[i]!, A, 15, B), 19) + b) | 0;
    a = (Math.imul(a, 5) + 0x561ccd1b) | 0;
    b = (rotate(b ^ scramble(words[i + 1]!, B, 16, C), 17) + c) | 0;
    b = (Math.imul(b, 5) + 0x0bcaa747) | 0;
    c = (rotate(c ^ scramble(words[i + 2]!, C, 17, D), 15) + d) | 0;
    c = (Math.imul(c, 5) + 0x96cd1c35) | 0;
    d = (rotate(d ^ scramble(words[i + 3]!, D, 18, A), 13) + a) | 0;
    d = (Math.imul(d, 5) + 0x32ac3b17) | 0;
  }
  // The bytes after the last 16, filled up with zeros.
  const rest = new Uint8Array(16);
  rest.set(bytes.subarray(whole * 16));
  const last = new Int32Array(rest.buffer);
  a ^= scramble(last[0]!, A, 15, B) ^ bytes.length;
  b ^= scramble(last[1]!, B, 16, C) ^ bytes.length;
  c ^= scramble(last[2]!, C, 17, D) ^ bytes.length;
  d ^= scramble(last[3]!, D, 18, A) ^ bytes.length;
  return joined(joined([a, b, c, d]).map(finished))
    .map((part) => (part >>> 0).toString(16).padStart(8, '0'))
    .join('');
}

const A = 0x239b961b;
const B = 0xab0e9789;
const C = 0x38b34ae5;
const D = 0xa1e38b93;

function rotate(word: number, by: number): number {
  return (word << by) | (word >>> (32 - by));
}

function scramble(word: number, first: number, by: number, second: number): number {
  return Math.imul(rotate(Math.imul(word, first), by), second);
}

/** The first number with the others added, and each of the others with that. */
function joined([a, b, c, d]: readonly number[]): number[] {
  const sum = (a! + b! + c! + d!) | 0;
  return [sum, (b! + sum) | 0, (c! + sum) | 0, (d! + sum) | 0];
}

function finished(word: number): number {
  let h = word;
  h = Math.imul(h ^ (h >>> 16), 0x85ebca6b);
  h = Math.imul(h ^ (h >>> 13), 0xc2b2ae35);
  return h ^ (h >>> 16);
}
