// The digests of bytes, as lower-case hex: SHA-256 with the browser's Web Crypto (also in Node), and the digest of a block of a
// file, which is made at once.

export async function sha256Hex(bytes: Uint8Array): Promise<string> {
  const digest = await crypto.subtle.digest('SHA-256', bytes as BufferSource);
  return Array.from(new Uint8Array(digest), (b) => b.toString(16).padStart(2, '0')).join('');
}

const rotl = (x: number, bits: number): number => (x << bits) | (x >>> (32 - bits));

/**
 * The digest of a block of a file (`FileBlocks`): MurmurHash3_x86_128 (Austin Appleby, public domain; seed 0) as 32 hex digits. It
 * tells two states of a file apart, and is no proof against someone who looks for two blocks of one digest. The engine reads a
 * file in the middle of its run, where its worker cannot wait for Web Crypto's answer (run-directory.ts); this digest is made
 * at once (0.2 to 0.5 s for 1 GB in the three browsers, no slower than SHA-256 there).
 */
export function blockDigest(bytes: Uint8Array): string {
  const whole = bytes.length & ~15;
  // The bytes as words of 32 bits, the low byte first (as every machine that runs a browser has them). `slice` is no copy of a
  // Node Buffer's bytes.
  const aligned = bytes.byteOffset % 4 === 0 ? bytes : new Uint8Array(bytes);
  const words = new Uint32Array(aligned.buffer, aligned.byteOffset, whole >>> 2);
  const mul = Math.imul;
  let h1 = 0;
  let h2 = 0;
  let h3 = 0;
  let h4 = 0;
  for (let i = 0; i < words.length; i += 4) {
    h1 ^= mul(rotl(mul(words[i]!, 0x239b961b), 15), 0xab0e9789);
    h1 = (mul((rotl(h1, 19) + h2) | 0, 5) + 0x561ccd1b) | 0;
    h2 ^= mul(rotl(mul(words[i + 1]!, 0xab0e9789), 16), 0x38b34ae5);
    h2 = (mul((rotl(h2, 17) + h3) | 0, 5) + 0x0bcaa747) | 0;
    h3 ^= mul(rotl(mul(words[i + 2]!, 0x38b34ae5), 17), 0xa1e38b93);
    h3 = (mul((rotl(h3, 15) + h4) | 0, 5) + 0x96cd1c35) | 0;
    h4 ^= mul(rotl(mul(words[i + 3]!, 0xa1e38b93), 18), 0x239b961b);
    h4 = (mul((rotl(h4, 13) + h1) | 0, 5) + 0x32ac3b17) | 0;
  }
  const rest = new Uint8Array(16);
  rest.set(bytes.subarray(whole));
  const last = new Uint32Array(rest.buffer);
  h1 ^= mul(rotl(mul(last[0]!, 0x239b961b), 15), 0xab0e9789);
  h2 ^= mul(rotl(mul(last[1]!, 0xab0e9789), 16), 0x38b34ae5);
  h3 ^= mul(rotl(mul(last[2]!, 0x38b34ae5), 17), 0xa1e38b93);
  h4 ^= mul(rotl(mul(last[3]!, 0xa1e38b93), 18), 0x239b961b);
  const size = bytes.length;
  const parts = sums(...sums(h1 ^ size, h2 ^ size, h3 ^ size, h4 ^ size).map(spread) as Words);
  return parts.map((word) => (word >>> 0).toString(16).padStart(8, '0')).join('');
}

type Words = [number, number, number, number];

/** The end of the digest, with `spread`: every bit of the four words has a part in each of them. */
function sums(a: number, b: number, c: number, d: number): Words {
  const sum = (a + b + c + d) | 0;
  return [sum, (b + sum) | 0, (c + sum) | 0, (d + sum) | 0];
}

function spread(word: number): number {
  let h = Math.imul(word ^ (word >>> 16), 0x85ebca6b);
  h = Math.imul(h ^ (h >>> 13), 0xc2b2ae35);
  return h ^ (h >>> 16);
}
