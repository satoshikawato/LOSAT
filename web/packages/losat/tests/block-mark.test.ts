// The mark that tells a block of a file from another reading of it (src/infra/block-mark.ts).
import { describe, expect, it } from 'vitest';
import { blockMark } from '../src/index.ts';

const LETTERS = new TextEncoder().encode('ACGT');
/** Letters without a short period. */
const sequence = (length: number) => {
  let state = 1;
  return Uint8Array.from({ length }, () => LETTERS[(state = (Math.imul(state, 1103515245) + 12345) >>> 0) >>> 30]!);
};

describe('the mark of a block', () => {
  // Values of the reference implementation (MurmurHash3_x86_128, seed 0).
  it.each([
    [new TextEncoder().encode('The quick brown fox jumps over the lazy dog'), '2f1583c3ecee2c675d7bf66ce5e91d2c'],
    // Bytes of every size, and 15 after the last 16.
    [Uint8Array.from({ length: 47 }, (_, i) => (i * 37 + 200) & 255), 'de8cf4e1a6bb740ea110339f3ebb8c66'],
  ])('is MurmurHash3 of 128 bits (%#)', (bytes, mark) => expect(blockMark(bytes)).toBe(mark));

  it('is the same for the same bytes, wherever they lie in their buffer', () => {
    const bytes = sequence(1003);
    for (let at = 0; at < 5; at++) {
      const buffer = new Uint8Array(at + bytes.length);
      buffer.set(bytes, at);
      expect(blockMark(buffer.subarray(at))).toBe(blockMark(bytes));
      expect(blockMark(Buffer.from(buffer).subarray(at))).toBe(blockMark(bytes));
    }
  });

  it('differs for one other letter at each place, for each two letters exchanged and for each length', () => {
    const bytes = sequence(261);
    const marks = new Set([blockMark(bytes)]);
    let others = 0;
    const other = (change: (copy: Uint8Array) => void) => {
      const copy = bytes.slice();
      change(copy);
      if (copy.every((letter, i) => letter === bytes[i])) return;
      others++;
      marks.add(blockMark(copy));
    };
    for (let i = 0; i < bytes.length; i++) {
      for (const letter of LETTERS) other((copy) => void (copy[i] = letter));
      for (let j = i + 1; j < bytes.length; j++) other((copy) => void ([copy[i], copy[j]] = [copy[j]!, copy[i]!]));
    }
    expect(others).toBeGreaterThan(20_000);
    for (let length = 0; length < bytes.length; length++) marks.add(blockMark(bytes.subarray(0, length)));
    for (let length = 1; length < 100; length++) marks.add(blockMark(new Uint8Array(length)));
    expect(marks.size).toBe(1 + others + bytes.length + 99);
  });
});
