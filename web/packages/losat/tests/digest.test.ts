// The digest of a block of a file (src/infra/digest.ts, `blockDigest`), by which the page's reading of a file and the run's are
// compared (`DirectoryFile.blocks`). The digests expected here are those of a second implementation of MurmurHash3_x86_128 (in
// Python, a byte at a time), which gives SMHasher's published verification value for that function (0xB3ECE62A).
import { describe, expect, it } from 'vitest';
import { blockDigest, sha256Hex } from '../src/index.ts';

const text = (value: string) => new TextEncoder().encode(value);
const EVERY_BYTE = Uint8Array.from({ length: 256 }, (_, i) => i);

describe('the digest of a block of a file', () => {
  it.each([
    ['no bytes', new Uint8Array(0), '00000000000000000000000000000000'],
    ['one byte', text('a'), 'a794933c5556b01b5556b01b5556b01b'],
    ['a FASTA record', text('>q\nACGTACGTACGTACGTACGT\n'), '1753b3859da06308c349b4a9069ed7a6'],
    ['every byte', EVERY_BYTE, '2c56c88fdb4503dfd352b21a494ca2c0'],
  ])('is MurmurHash3_x86_128: %s', (_, bytes, digest) => {
    expect(blockDigest(bytes)).toBe(digest);
  });

  it('is that of its bytes at every length, whatever the last 16 of them hold', async () => {
    const digests = Array.from({ length: 65 }, (_, length) => blockDigest(EVERY_BYTE.subarray(0, length)));
    expect(new Set(digests).size).toBe(65);
    expect(await sha256Hex(text(digests.join('')))).toBe('46a3d5ada4d2bc90e1232bb0b36843aeacb8a6d943282333826912982557ffba');
  });

  it('is that of the bytes wherever they stand in their buffer, also as a Buffer of Node, and leaves them as they are', () => {
    // Offset 1: the words of 32 bits do not begin where the buffer's do.
    const digest = 'f1d64835ff83547f90ba312b6884b3b8';
    expect(blockDigest(EVERY_BYTE.slice(1, 200))).toBe(digest);
    expect(blockDigest(EVERY_BYTE.subarray(1, 200))).toBe(digest);
    expect(blockDigest(Buffer.from(EVERY_BYTE).subarray(1, 200))).toBe(digest);
    expect([...EVERY_BYTE]).toEqual(Array.from({ length: 256 }, (_, i) => i));
  });
});
