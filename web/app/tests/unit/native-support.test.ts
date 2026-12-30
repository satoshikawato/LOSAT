// What the e2e comparisons with a native LOSAT on Windows and macOS stand on: the reading of an LMDB file
// (tests/e2e/support/lmdb.ts) and the names that Windows cannot hold (tests/e2e/support/native.ts).
import { readdirSync, readFileSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { gunzipSync } from 'node:zlib';
import { describe, expect, it } from 'vitest';
import { isLmdb, lmdbEntries } from '../e2e/support/lmdb';
import { readableName, withName } from '../e2e/support/native';

const LMDB = resolve(import.meta.dirname, '../../../../LOSAT/tests/seqdb/lmdb');

/**
 * The lookup files of the database `tx` of that folder from a system whose memory pages have 16 KiB, as those of Apple
 * silicon (gzip): `makeblastdb -in tx.fa -dbtype prot -parse_seqids -taxid_map tx.map -out tx` of NCBI BLAST+ 2.17.0 on
 * Linux, with a `sysconf` that answers 16384 for the page size. The same command without it writes the folder's files.
 */
const PAGES_OF_16_KIB: Readonly<Record<string, string>> = {
  'tx.pdb': [
    'H4sIAAAAAAAC/+3cvWskZRzA8Wdfkt3L5UTCYWFhYaM2IZMTq8w8eX/1D7CwuHAmEEh2QSRYBguL+wuusPAPsLCwOBsJFhYWlhYWx2EtGA4LO91NZvYe',
    'd1ZNo6D5fCA7md98n8kQNumeDaHSvXx9cv7zV42QeO3LNy6Py4Ni+fmVPzTJeWfitN63yuPU2LpmAAAAAAAAAAAAAAAAAAAAgJvn+b786+z///v7/VYa',
    'v/v4/v/m2LH9Jx0AAAAAAAAAAAAAAAAAAADcBM3ku7vhLJ7Hs+i3AgAAAAAAAAAAAAAAAAAAwE2zEIY77zvhtH/c2z85GI66oTG63BjLq/PWhPVHvcP+',
    'dde3w/iNBneZC8/iM7v/AQAAAAAAAAAAAAAAAAAA4F/QvHy9+gCADz5sJ/O5cBEv7P8HAAAAAAAAAAAAAAAAAACAf1w7eX1h8DU1utIML4XluBzP45nP',
    'AAAAAAAAAAAAAAAAAAAAAOA/ZiEMd853wv6DB4v9o/eGo7uhMbrcGMtfL4/T4+tP+8e9/ZOD4aj7F+ur89aE9Ue9w/5117fD+IMM7nI/PF76KX4fv46f',
    'xUfxo9iL78T1OB9fju14UfxQfFN8XnxSfFy8X7xbbBeLxStFt/glf5J/m3+Rf5o/zE/z+/nb+Vv5q/ls/uvSj0vfLT1e8g4BAAAAAAAAAAAAAAAAAID/',
    'v6sNzDNhb29vYSCbz+6Mpt3R9E5S7u7uluVsUlbT2aTc2dkZzu7NZ7eTsprerpeLE8vFCWU2sczScnt7uyxnkrKaziTl1tZW+dNvJWU1vVUvs4lllpab',
    'm5tl2U3KatpNyo2NjbLsJGU17STl+vp6+ZzTSVlNp+tlNrHM0nJtba2851RSVtOpeplNLLO0XF1dLe/ZTspq2q6X2cQyS8uVlZXh7M35rJWU1bRVLwfv',
    'uma9vNesl4PnbNTLxUa9HDxnqJeXs87oL6oZ5sLT+DSeRf9dAAAAAAAAAAAAAAAAAAAAuGkWwnDnfSec9o97+ycHw1E3NEaXG2N5dd6asP6od9ivrX8x',
    'XI2aYzeozn8HjqYA+AAAAgA=',
  ].join(''),
  'tx.ptf': [
    'H4sIAAAAAAAC/+3cIU4DURAG4HktIRU1ECRHqCBc4FVwBCSGpDRBIajgCJUcAMcFOEBDEAiOgCLBk2DwsLvZwvICAQSq3ydmdv/M203Wz0YsDZr6cPN8',
    'naLj8nGj6eNqYhw/em3FLy3nUwAAAAAAAAAAAAAAAAAAAMDq+ti7/4/9//TFez7f99re/2YOAAAAAAAAAAAAAAAAAAAAVkGvc7UZi7zIvgkAAAAAAAAA',
    'AAAAAAAAAAD8xU7UW/vDmB2eHU92T6bT06NZnW9Fep9JxZn1tveLXj9pO+b5KV/l+3yRb/PcnwAAAAAAAAAAAAAAAAAAAABYOYOmrsVLijgosvMq2y+y',
    'UZXtFdldVUdFNqnqsMi63gBmyFGuAAABAA==',
  ].join(''),
};

/** The entries in a listing of the folder's reference reader (`DB` name size depth entries, then `K` key values), as `lmdbEntries` writes them. */
function listed(listing: string): string[] {
  let database = '';
  return listing.split('\n').flatMap((line) => {
    const [kind, name, values] = line.split(' ');
    if (kind === 'DB') database = name!;
    return kind === 'K' ? values!.split(',').map((value) => `${database}: ${name} ${value}`) : [];
  });
}

describe('lmdbEntries', () => {
  const listings = readdirSync(join(LMDB, 'expected')).filter((name) => /\.[np](db|tf)\.txt$/.test(name));

  it.each(listings)('reads what the reference reader listed in %s', (listing) => {
    const entries = lmdbEntries(readFileSync(join(LMDB, listing.replace(/\.txt$/, ''))));
    expect(entries.length).toBeGreaterThan(0);
    expect(entries.sort()).toEqual(listed(readFileSync(join(LMDB, 'expected', listing), 'utf8')).sort());
  });

  it.each(Object.keys(PAGES_OF_16_KIB))('reads the same entries in pages of 4 KiB and of 16 KiB: %s', (name) => {
    const small = readFileSync(join(LMDB, name));
    const large = gunzipSync(Buffer.from(PAGES_OF_16_KIB[name]!, 'base64'));
    expect(large.equals(small)).toBe(false);
    expect(lmdbEntries(large)).toEqual(lmdbEntries(small));
  });

  it('refuses a file that is not LMDB, and one that lost an entry', () => {
    const index = readFileSync(join(LMDB, 'tx.pin'));
    expect(isLmdb(index)).toBe(false);
    expect(() => lmdbEntries(index)).toThrow('not an LMDB file');
    const file = readFileSync(join(LMDB, 'tx.ptf'));
    // The number of entries of taxid2offset is 32 bytes into its record, which follows its name in the main database's page.
    const count = file.lastIndexOf('taxid2offset') + 'taxid2offset'.length + 32;
    expect(file.readBigUInt64LE(count)).toBe(6n);
    file.writeBigUInt64LE(7n, count);
    expect(() => lmdbEntries(file)).toThrow('6 entries read of 7');
  });
});

describe('readableName', () => {
  it('keeps every name where the system can hold it', () => {
    for (const system of ['linux', 'darwin'] as const) expect(readableName('<a b="c">.fa ', system)).toBe('<a b="c">.fa ');
  });

  it('writes an underscore for each character that a name of Windows cannot hold, and for the spaces and dots at its end', () => {
    expect(readableName('<svg onload="x|y?">.fa', 'win32')).toBe('_svg onload=_x_y___.fa');
    expect(readableName('a:b/c\\d*e', 'win32')).toBe('a_b_c_d_e');
    expect(readableName('two genes.fa . ', 'win32')).toBe('two genes.fa___');
    expect(readableName(' two genes.fna', 'win32')).toBe(' two genes.fna');
  });
});

describe('withName', () => {
  const name = '<svg on="1"> \u00e9.fa';
  const readable = readableName(name, 'win32');

  it('puts the name back everywhere, also where a line breaks at one of its spaces', () => {
    const output = Buffer.from(`Query= ${readable}\n\nDatabase: ${readable.replace(' ', '\n')}\nend`, 'utf8');
    expect(withName(output, name, readable).toString('utf8')).toBe(`Query= ${name}\n\nDatabase: ${name.replace(' ', '\n')}\nend`);
  });

  it('leaves the other bytes, and an output that the name was read in', () => {
    const bytes = Buffer.from([0xff, 0x00, 0x0a, 0x5f, 0x73]);
    expect(withName(bytes, name, readable).equals(bytes)).toBe(true);
    expect(withName(bytes, 'q.fa', 'q.fa')).toBe(bytes);
  });
});
