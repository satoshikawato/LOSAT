// SHA-256 (FIPS 180-4) of bytes that come in parts, as lower-case hex: the digest of a file that is downloaded or saved part
// by part, taken while its bytes pass through (Web Crypto has no digest that takes its bytes in parts). Its state can be
// written down and taken up again, so that a download that stopped and continues later still gives the digest of the whole
// file without reading the saved part again.

const K = new Int32Array([
  0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5, 0xd807aa98, 0x12835b01,
  0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc,
  0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147,
  0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
  0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116, 0x1e376c08,
  0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3, 0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208,
  0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
]);

const INITIAL = [0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19];

/**
 * The bytes that one call of `blocks` takes at most (1,024 blocks). Chromium's engine compiles a function at full speed only
 * after it has been called a number of times: a part of 8 MiB in one call left a new worker's hash at a third of its speed
 * for the first eight parts, about 0.4 s more for each download of 800 MB (S15B32). Firefox is the same either way.
 */
const SLICE = 64 * 1024;

/** The SHA-256 of the bytes given to `update`, in their order. */
export class Sha256 {
  private readonly h = new Int32Array(INITIAL);
  private readonly w = new Int32Array(64);
  /** The bytes of an unfinished block. */
  private readonly rest = new Uint8Array(64);
  private restLength = 0;
  private given = 0;

  /** Takes up a state that `state()` wrote; undefined when `text` is not one. */
  static from(text: string): Sha256 | undefined {
    const match = /^([0-9a-f]{64}):(\d+):((?:[0-9a-f]{2}){0,63})$/.exec(text);
    if (match === null) return undefined;
    const given = Number(match[2]);
    const rest = match[3]!;
    if (!Number.isSafeInteger(given) || given % 64 !== rest.length / 2) return undefined;
    const hash = new Sha256();
    for (let i = 0; i < 8; i++) hash.h[i] = parseInt(match[1]!.slice(i * 8, i * 8 + 8), 16) | 0;
    for (let i = 0; i < rest.length / 2; i++) hash.rest[i] = parseInt(rest.slice(i * 2, i * 2 + 2), 16);
    hash.restLength = rest.length / 2;
    hash.given = given;
    return hash;
  }

  /** Bytes given so far. */
  get length(): number {
    return this.given;
  }

  /** The state after the bytes given so far, as text: `from` takes it up again. */
  state(): string {
    return `${hex(this.h)}:${this.given}:${Array.from(this.rest.subarray(0, this.restLength), byteHex).join('')}`;
  }

  update(bytes: Uint8Array): this {
    let at = 0;
    this.given += bytes.length;
    if (this.restLength > 0) {
      at = Math.min(64 - this.restLength, bytes.length);
      this.rest.set(bytes.subarray(0, at), this.restLength);
      this.restLength += at;
      if (this.restLength < 64) return this;
      this.blocks(this.rest, 0, 64);
      this.restLength = 0;
    }
    const whole = at + ((bytes.length - at) & ~63);
    for (let from = at; from < whole; from += SLICE) this.blocks(bytes, from, Math.min(from + SLICE, whole));
    this.rest.set(bytes.subarray(whole), 0);
    this.restLength = bytes.length - whole;
    return this;
  }

  /** The digest of the bytes given so far, as lower-case hex. The hash itself is left as it was. */
  digest(): string {
    const end = new Sha256();
    end.h.set(this.h);
    end.rest.set(this.rest);
    end.restLength = this.restLength;
    const bits = this.given * 8;
    const pad = new Uint8Array((this.restLength < 56 ? 64 : 128) - this.restLength);
    pad[0] = 0x80;
    const view = new DataView(pad.buffer);
    view.setUint32(pad.length - 8, Math.floor(bits / 0x100000000));
    view.setUint32(pad.length - 4, bits >>> 0);
    end.update(pad);
    return hex(end.h);
  }

  /**
   * The 64-byte blocks of `bytes` from `from` to `to`. The rounds go eight at a time, each round with the working words named in
   * the order that the round before left them, so that no round moves them (in Chromium and Firefox about 1.2 times as fast as
   * a loop that moves them, S15B30).
   */
  private blocks(bytes: Uint8Array, from: number, to: number): void {
    const { h, w } = this;
    const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
    let h0 = h[0]!, h1 = h[1]!, h2 = h[2]!, h3 = h[3]!, h4 = h[4]!, h5 = h[5]!, h6 = h[6]!, h7 = h[7]!;
    for (let p = from; p < to; p += 64) {
      for (let i = 0; i < 16; i++) w[i] = view.getInt32(p + i * 4);
      for (let i = 16; i < 64; i++) {
        const x = w[i - 15]!;
        const y = w[i - 2]!;
        const s0 = ((x >>> 7) | (x << 25)) ^ ((x >>> 18) | (x << 14)) ^ (x >>> 3);
        const s1 = ((y >>> 17) | (y << 15)) ^ ((y >>> 19) | (y << 13)) ^ (y >>> 10);
        w[i] = (w[i - 16]! + s0 + w[i - 7]! + s1) | 0;
      }
      let a = h0, b = h1, c = h2, d = h3, e = h4, f = h5, g = h6, k = h7, t = 0;
      for (let i = 0; i < 64; i += 8) {
        t = (k + (((e >>> 6) | (e << 26)) ^ ((e >>> 11) | (e << 21)) ^ ((e >>> 25) | (e << 7))) + (g ^ (e & (f ^ g))) + K[i]! + w[i]!) | 0;
        d = (d + t) | 0;
        k = (t + (((a >>> 2) | (a << 30)) ^ ((a >>> 13) | (a << 19)) ^ ((a >>> 22) | (a << 10))) + ((a & b) | (c & (a | b)))) | 0;
        t = (g + (((d >>> 6) | (d << 26)) ^ ((d >>> 11) | (d << 21)) ^ ((d >>> 25) | (d << 7))) + (f ^ (d & (e ^ f))) + K[i + 1]! + w[i + 1]!) | 0;
        c = (c + t) | 0;
        g = (t + (((k >>> 2) | (k << 30)) ^ ((k >>> 13) | (k << 19)) ^ ((k >>> 22) | (k << 10))) + ((k & a) | (b & (k | a)))) | 0;
        t = (f + (((c >>> 6) | (c << 26)) ^ ((c >>> 11) | (c << 21)) ^ ((c >>> 25) | (c << 7))) + (e ^ (c & (d ^ e))) + K[i + 2]! + w[i + 2]!) | 0;
        b = (b + t) | 0;
        f = (t + (((g >>> 2) | (g << 30)) ^ ((g >>> 13) | (g << 19)) ^ ((g >>> 22) | (g << 10))) + ((g & k) | (a & (g | k)))) | 0;
        t = (e + (((b >>> 6) | (b << 26)) ^ ((b >>> 11) | (b << 21)) ^ ((b >>> 25) | (b << 7))) + (d ^ (b & (c ^ d))) + K[i + 3]! + w[i + 3]!) | 0;
        a = (a + t) | 0;
        e = (t + (((f >>> 2) | (f << 30)) ^ ((f >>> 13) | (f << 19)) ^ ((f >>> 22) | (f << 10))) + ((f & g) | (k & (f | g)))) | 0;
        t = (d + (((a >>> 6) | (a << 26)) ^ ((a >>> 11) | (a << 21)) ^ ((a >>> 25) | (a << 7))) + (c ^ (a & (b ^ c))) + K[i + 4]! + w[i + 4]!) | 0;
        k = (k + t) | 0;
        d = (t + (((e >>> 2) | (e << 30)) ^ ((e >>> 13) | (e << 19)) ^ ((e >>> 22) | (e << 10))) + ((e & f) | (g & (e | f)))) | 0;
        t = (c + (((k >>> 6) | (k << 26)) ^ ((k >>> 11) | (k << 21)) ^ ((k >>> 25) | (k << 7))) + (b ^ (k & (a ^ b))) + K[i + 5]! + w[i + 5]!) | 0;
        g = (g + t) | 0;
        c = (t + (((d >>> 2) | (d << 30)) ^ ((d >>> 13) | (d << 19)) ^ ((d >>> 22) | (d << 10))) + ((d & e) | (f & (d | e)))) | 0;
        t = (b + (((g >>> 6) | (g << 26)) ^ ((g >>> 11) | (g << 21)) ^ ((g >>> 25) | (g << 7))) + (a ^ (g & (k ^ a))) + K[i + 6]! + w[i + 6]!) | 0;
        f = (f + t) | 0;
        b = (t + (((c >>> 2) | (c << 30)) ^ ((c >>> 13) | (c << 19)) ^ ((c >>> 22) | (c << 10))) + ((c & d) | (e & (c | d)))) | 0;
        t = (a + (((f >>> 6) | (f << 26)) ^ ((f >>> 11) | (f << 21)) ^ ((f >>> 25) | (f << 7))) + (k ^ (f & (g ^ k))) + K[i + 7]! + w[i + 7]!) | 0;
        e = (e + t) | 0;
        a = (t + (((b >>> 2) | (b << 30)) ^ ((b >>> 13) | (b << 19)) ^ ((b >>> 22) | (b << 10))) + ((b & c) | (d & (b | c)))) | 0;
      }
      h0 = (h0 + a) | 0;
      h1 = (h1 + b) | 0;
      h2 = (h2 + c) | 0;
      h3 = (h3 + d) | 0;
      h4 = (h4 + e) | 0;
      h5 = (h5 + f) | 0;
      h6 = (h6 + g) | 0;
      h7 = (h7 + k) | 0;
    }
    h[0] = h0; h[1] = h1; h[2] = h2; h[3] = h3; h[4] = h4; h[5] = h5; h[6] = h6; h[7] = h7;
  }
}

const byteHex = (byte: number): string => byte.toString(16).padStart(2, '0');

function hex(words: Int32Array): string {
  return Array.from(words, (word) => (word >>> 0).toString(16).padStart(8, '0')).join('');
}
