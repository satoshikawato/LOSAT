// The mark by which a block of a chosen file is told from another reading of it (source-file.ts). It is no SHA-256: nobody makes
// a file to meet it, and it costs next to nothing beside the reading (0.14 s for 800 MB in V8, 2026-12-29), where the browser's
// SHA-256 holds the thread that reads the file (Chromium), or needs a copy of the bytes for another one: 0.9 to 3 s.

/**
 * 128 bits of `bytes`, as text. Each step takes 16 bytes into a state of four numbers so that other bytes give another state, and
 * another state before it another one after it: blocks of one length that differ within one step always differ in the mark, and
 * others but for a chance of about one in 2^128.
 */
export function blockMark(bytes: Uint8Array): string {
  const aligned = bytes.byteOffset % 4 === 0 ? bytes : bytes.slice();
  const words = new Int32Array(aligned.buffer, aligned.byteOffset, (bytes.length >>> 4) * 4);
  let a = 0x9e3779b1;
  let b = 0x85ebca77;
  let c = 0xc2b2ae3d;
  let d = bytes.length | 0;
  // Each line can be undone, given the words: the factors are odd, and each XOR is with a part of another number.
  for (let i = 0; i < words.length; i += 4) {
    a = Math.imul(a ^ words[i]!, 0x9e3779b1);
    b = Math.imul(b ^ words[i + 1]!, 0x85ebca77);
    c = Math.imul(c ^ words[i + 2]!, 0xc2b2ae3d);
    d = Math.imul(d ^ words[i + 3]!, 0x27d4eb2f);
    a ^= b >>> 15;
    b ^= c >>> 15;
    c ^= d >>> 15;
    d ^= a >>> 15;
  }
  for (let i = words.length * 4; i < bytes.length; i++) {
    a = Math.imul(a ^ bytes[i]!, 0x9e3779b1);
    b ^= a >>> 15;
    c = Math.imul(c ^ b, 0xc2b2ae3d);
    d ^= c >>> 13;
    a ^= d;
  }
  return [a, b, c, d].map((part) => (part >>> 0).toString(16).padStart(8, '0')).join('');
}
