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
    this.blocks(bytes, at, whole);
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

  /** The 64-byte blocks of `bytes` from `from` to `to`. */
  private blocks(bytes: Uint8Array, from: number, to: number): void {
    const { h, w } = this;
    let h0 = h[0]!, h1 = h[1]!, h2 = h[2]!, h3 = h[3]!, h4 = h[4]!, h5 = h[5]!, h6 = h[6]!, h7 = h[7]!;
    for (let p = from; p < to; p += 64) {
      for (let i = 0; i < 16; i++) {
        const q = p + i * 4;
        w[i] = (bytes[q]! << 24) | (bytes[q + 1]! << 16) | (bytes[q + 2]! << 8) | bytes[q + 3]!;
      }
      for (let i = 16; i < 64; i++) {
        const x = w[i - 15]!;
        const y = w[i - 2]!;
        const s0 = ((x >>> 7) | (x << 25)) ^ ((x >>> 18) | (x << 14)) ^ (x >>> 3);
        const s1 = ((y >>> 17) | (y << 15)) ^ ((y >>> 19) | (y << 13)) ^ (y >>> 10);
        w[i] = (w[i - 16]! + s0 + w[i - 7]! + s1) | 0;
      }
      let a = h0, b = h1, c = h2, d = h3, e = h4, f = h5, g = h6, k = h7;
      for (let i = 0; i < 64; i++) {
        const S1 = ((e >>> 6) | (e << 26)) ^ ((e >>> 11) | (e << 21)) ^ ((e >>> 25) | (e << 7));
        const t1 = (k + S1 + ((e & f) ^ (~e & g)) + K[i]! + w[i]!) | 0;
        const S0 = ((a >>> 2) | (a << 30)) ^ ((a >>> 13) | (a << 19)) ^ ((a >>> 22) | (a << 10));
        const t2 = (S0 + ((a & b) ^ (a & c) ^ (b & c))) | 0;
        k = g;
        g = f;
        f = e;
        e = (d + t1) | 0;
        d = c;
        c = b;
        b = a;
        a = (t1 + t2) | 0;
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
