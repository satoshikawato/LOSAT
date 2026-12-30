// The SHA-256 that a download or a save of WindowMasker counts takes while the bytes pass through (src/domain/sha256.ts),
// against node:crypto's.
import { createHash } from 'node:crypto';
import { describe, expect, it } from 'vitest';
import { Sha256 } from '../../src/domain/sha256';

const bytesOf = (length: number, seed = 1): Uint8Array => {
  const bytes = new Uint8Array(length);
  let x = seed;
  for (let i = 0; i < length; i++) {
    x = (Math.imul(x, 1103515245) + 12345) | 0;
    bytes[i] = x >>> 24;
  }
  return bytes;
};
const expected = (bytes: Uint8Array): string => createHash('sha256').update(bytes).digest('hex');
/** Part lengths of 0 to `largest` bytes that cover `length`, from a fixed seed. */
const partsOf = (length: number, largest: number, seed: number): number[] => {
  const parts: number[] = [];
  let x = seed;
  for (let at = 0; at < length; ) {
    x = (Math.imul(x, 1664525) + 1013904223) | 0;
    const part = Math.min(length - at, (x >>> 0) % (largest + 1));
    parts.push(part);
    at += part;
  }
  return parts;
};

describe('Sha256', () => {
  // Around the 64-byte block and the 56 bytes after which the length no longer fits in the last block.
  it.each([0, 1, 3, 55, 56, 57, 63, 64, 65, 111, 119, 120, 127, 128, 129, 1000, 4096, 100_003])(
    'gives the SHA-256 of %i bytes',
    (length) => {
      const bytes = bytesOf(length, length + 1);
      const hash = new Sha256().update(bytes);
      expect(hash.digest()).toBe(expected(bytes));
      expect(hash.length).toBe(length);
    },
  );

  // A part longer than one call of the rounds takes (64 KiB), after bytes that left a block unfinished.
  it('gives the SHA-256 of a part of several 64 KiB slices that comes after an unfinished block', () => {
    const bytes = bytesOf(37 + 3 * 65_536 + 1_000, 21);
    const hash = new Sha256().update(bytes.subarray(0, 37)).update(bytes.subarray(37));
    expect(hash.digest()).toBe(expected(bytes));
  });

  it('gives the same digest however the bytes are split into parts, empty parts too', () => {
    const bytes = bytesOf(100_003, 5);
    for (const [largest, seed] of [[1, 1], [63, 2], [65, 3], [1000, 4], [70_000, 5]] as const) {
      const hash = new Sha256();
      let at = 0;
      for (const part of partsOf(bytes.length, largest, seed)) {
        hash.update(bytes.subarray(at, at + part));
        at += part;
      }
      expect(hash.digest(), `parts of up to ${largest} bytes`).toBe(expected(bytes));
    }
  });

  it('leaves the hash as it was when it gives a digest, so the bytes after still count', () => {
    const bytes = bytesOf(3000, 9);
    const hash = new Sha256().update(bytes.subarray(0, 1001));
    expect(hash.digest()).toBe(expected(bytes.subarray(0, 1001)));
    expect(hash.digest()).toBe(expected(bytes.subarray(0, 1001)));
    hash.update(bytes.subarray(1001));
    expect(hash.digest()).toBe(expected(bytes));
  });

  it('is taken up from its state at any point, and goes on to the digest of the whole', () => {
    const bytes = bytesOf(2000, 13);
    for (const cut of [0, 1, 55, 63, 64, 65, 127, 128, 1000, 1999, 2000]) {
      const state = new Sha256().update(bytes.subarray(0, cut)).state();
      const taken = Sha256.from(state);
      expect(taken, `state after ${cut} bytes`).toBeDefined();
      expect(taken!.length).toBe(cut);
      expect(taken!.state()).toBe(state);
      expect(taken!.update(bytes.subarray(cut)).digest(), `state after ${cut} bytes`).toBe(expected(bytes));
    }
  });

  it('refuses a text that is not a state', () => {
    const words = new Sha256().update(bytesOf(70, 2)).state().split(':')[0]!;
    // The control: the state after 70 bytes, whose last 6 bytes wait for their block.
    expect(Sha256.from(`${words}:70:${'ab'.repeat(6)}`)).toBeDefined();
    for (const text of [
      '',
      'x',
      `${words}:70:${'ab'.repeat(5)}`, // fewer waiting bytes than the length says
      `${words}:70:${'ab'.repeat(7)}`, // more
      `${words}:64:${'ab'.repeat(64)}`, // a whole block that waits
      `${words.slice(1)}:70:${'ab'.repeat(6)}`, // 63 hex digits
      `${words.toUpperCase()}:70:${'AB'.repeat(6)}`, // upper case
      `${words}:-70:${'ab'.repeat(6)}`,
      `${words}:7e1:${'ab'.repeat(6)}`,
      `${words}:9007199254740992:`, // more bytes than a number counts exactly (2^53)
      `${words}:70:${'ab'.repeat(6)}\n`,
      `${words}:70`,
    ]) {
      expect(Sha256.from(text), JSON.stringify(text)).toBeUndefined();
    }
  });
});
