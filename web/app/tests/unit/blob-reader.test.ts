import { describe, expect, it } from 'vitest';
import { fileReaderSync } from 'losat';
import { failRead } from './support/blob-reader';

describe('the synchronous read of a Blob in unit tests', () => {
  it('gives the bytes of a slice at once, and the error of a part that cannot be read', async () => {
    const read = fileReaderSync()!;
    const blob = new File(['ab', 'cde', 'f'], 'x');
    for (let i = 0; i < 100; i++) expect(Buffer.from(read(blob, 1, 5)).toString()).toBe('bcde');
    expect(read(blob, 6, 6)).toHaveLength(0);
    const gone = new Error('gone');
    const other = new Error('other words');
    const part = failRead(blob.slice(0, 2), gone, other);
    part.slice = () => part;
    await expect(part.arrayBuffer()).rejects.toBe(gone);
    expect(() => read(part, 0, 2)).toThrow(other);
  });
});
