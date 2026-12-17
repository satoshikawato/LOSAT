// The ZIP archive of the files of -outfmt 13 and 14 (ABI v2 §5: the adapter gives the files that the CLI writes under
// `-out results` as one ZIP of stored entries), read as a ZIP reader reads it, and the entries that the CLI's files of the
// same command give (the search's own 13 and 14, results.spec.ts; blast_formatter's, made-formats.spec.ts).
import { existsSync, readFileSync } from 'node:fs';
import { join } from 'node:path';
import { expect } from '@playwright/test';

/** The CRC-32 of ZIP (ISO-HDLC). */
function crc32(bytes: Uint8Array): number {
  let crc = ~0;
  for (const byte of bytes) {
    crc ^= byte;
    for (let k = 0; k < 8; k++) crc = crc & 1 ? 0xedb88320 ^ (crc >>> 1) : crc >>> 1;
  }
  return ~crc >>> 0;
}

/**
 * The entries of a ZIP archive of stored files (the adapter's archive of outfmt 13 and 14), as name and bytes in the order
 * of its central directory, read as a ZIP reader reads them: the end record, each central header, its local header with
 * the same CRC-32 and size, and the bytes, whose CRC-32 is checked.
 */
export function storedZipEntries(archive: Buffer): Array<readonly [string, Buffer]> {
  const end = archive.length - 22;
  expect(archive.readUInt32LE(end), 'the end of central directory record').toBe(0x06054b50);
  const count = archive.readUInt16LE(end + 10);
  let at = archive.readUInt32LE(end + 16);
  const entries: Array<readonly [string, Buffer]> = [];
  for (let i = 0; i < count; i++) {
    expect(archive.readUInt32LE(at), 'a central header').toBe(0x02014b50);
    expect(archive.readUInt16LE(at + 10), 'stored').toBe(0);
    const crc = archive.readUInt32LE(at + 16);
    const size = archive.readUInt32LE(at + 24);
    const nameLength = archive.readUInt16LE(at + 28);
    const name = archive.subarray(at + 46, at + 46 + nameLength).toString('utf8');
    const local = archive.readUInt32LE(at + 42);
    expect(archive.readUInt32LE(local), name).toBe(0x04034b50);
    expect([archive.readUInt32LE(local + 14), archive.readUInt32LE(local + 22)], name).toEqual([crc, size]);
    const data = local + 30 + archive.readUInt16LE(local + 26) + archive.readUInt16LE(local + 28);
    const bytes = archive.subarray(data, data + size);
    expect(crc32(bytes), name).toBe(crc);
    entries.push([name, bytes]);
    at += 46 + nameLength + archive.readUInt16LE(at + 30);
  }
  return entries;
}

/**
 * The entries that the ZIP of -outfmt `outfmt` (13 or 14) holds for the files that the CLI wrote in `directory` with
 * `-out results`: `results_<n>.json` (or `.xml`), one per query, then the file `results` as `results.json` (`.xml`).
 */
export function resultsFiles(directory: string, outfmt: string): Array<readonly [string, Buffer]> {
  const extension = outfmt === '13' ? 'json' : 'xml';
  const files: Array<readonly [string, Buffer]> = [];
  for (let n = 1; existsSync(join(directory, `results_${n}.${extension}`)); n++) {
    files.push([`results_${n}.${extension}`, readFileSync(join(directory, `results_${n}.${extension}`))]);
  }
  files.push([`results.${extension}`, readFileSync(join(directory, 'results'))]);
  return files;
}
