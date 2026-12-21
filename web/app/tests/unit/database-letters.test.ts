// blastdbcmd's words, its entries and the lines of its standard output, for the letters of a database's sequences
// (domain/database-letters.ts), and which bytes of an input a record is read from (domain/record-reading.ts).
import { describe, expect, it } from 'vitest';
import { databaseLettersArgv, databaseLettersSize, DatabaseLetters, entryBatch, entryBatchName, type DatabaseRead } from '../../src/domain/database-letters';
import { recordReading } from '../../src/domain/record-reading';
import { between, randomLetters, seeded } from './support/fasta-writer';

const bytes = (text: string) => new TextEncoder().encode(text);
const text = (parts: Iterable<Uint8Array>) => [...parts].map((part) => new TextDecoder().decode(part)).join('');

describe('blastdbcmd for the letters of a database', () => {
  it('names the database as -db reads it, and its molecule type', () => {
    expect(databaseLettersArgv({ name: 'mydb/nt', kind: 'nucleotide' }, 'entries.txt')).toEqual([
      'blastdbcmd', '-db', 'mydb/nt', '-dbtype', 'nucl', '-entry_batch', 'entries.txt', '-outfmt', '%l %s',
    ]);
    const words = databaseLettersArgv({ name: 'my dbs/nr', kind: 'protein' }, 'entries.txt');
    expect(words[2]).toBe('"my dbs/nr"');
    expect(words[4]).toBe('prot');
  });

  it('gives the entries a name that no file of the run has', () => {
    expect(entryBatchName([{ name: 'db/nt.nin' }])).toBe('entries.txt');
    expect(entryBatchName([{ name: 'entries.txt' }, { name: 'entries2.txt' }])).toBe('entries3.txt');
  });

  it('writes a line for each interval, by OID', () => {
    const reads: DatabaseRead[] = [
      { oid: 7, length: 100, intervals: [{ from: 1, to: 10 }, { from: 20, to: 20 }] },
      { oid: 0, length: 5, intervals: [{ from: 1, to: 5 }] },
    ];
    expect(entryBatch(reads)).toBe('gnl|BL_ORD_ID|7 1-10\ngnl|BL_ORD_ID|7 20-20\ngnl|BL_ORD_ID|0 1-5\n');
    expect(databaseLettersSize(reads)).toBe(bytes('100 ACGTACGTAC\n100 A\n5 ACGTA\n').length);
  });

  it('cuts the letters out of the lines, wherever the output is divided', () => {
    const random = seeded(14);
    for (let round = 0; round < 200; round++) {
      let output = '';
      let letters = '';
      const reads = Array.from({ length: between(random, 1, 6) }, (_, oid): DatabaseRead => {
        const length = between(random, 1, 1200);
        const intervals = Array.from({ length: between(random, 1, 3) }, () => {
          const from = between(random, 1, length);
          const to = between(random, from, length);
          const cut = randomLetters(random, to - from + 1, 'ACGT');
          output += `${length} ${cut}\n`;
          letters += cut;
          return { from, to };
        });
        return { oid, length, intervals };
      });
      const stored = bytes(output);
      expect(databaseLettersSize(reads)).toBe(stored.length);
      const lines = new DatabaseLetters(reads);
      let got = '';
      for (let at = 0; at < stored.length; ) {
        const to = Math.min(stored.length, at + between(random, 1, 400));
        got += text(lines.cut(stored.subarray(at, to)));
        at = to;
      }
      expect(got).toBe(letters);
    }
  });

  it('refuses a line of another length, and more than was asked for', () => {
    const reads: DatabaseRead[] = [{ oid: 0, length: 500, intervals: [{ from: 1, to: 4 }] }];
    const cut = (output: string) => () => text(new DatabaseLetters(reads).cut(bytes(output)));
    expect(cut('500 ACGT\n')()).toBe('ACGT');
    expect(cut('501 ACGT\n')).toThrow('the database is not the one that was searched');
    expect(cut('500 ACGTA\n')).toThrow('the database is not the one that was searched');
    expect(cut('500 ACGT\n5')).toThrow('more than the letters asked for');
  });
});

describe('recordReading', () => {
  const place = { index: 1, start: 6, end: 12 };
  it.each([
    ['LF', '>a\nAC\n>b\nGT\n'],
    ['CRLF', '>a\r\nAC\r\n>b\r\nGT\r\n'],
    ['CR alone', '>a\rAC\r>b\rGT\r'],
    ['no line end', '>a'],
  ])('reads a record from its own bytes: %s', (_, input) => {
    expect(recordReading(bytes(input), place)).toEqual({ start: 6, end: 12, record: 0 });
  });

  it.each([
    ['a CR inside a file of LF', '>a\nA\rC\n>b\nGT\n'],
    ['an LF inside a file of CR', '>a\rAC\r>b\nGT\r'],
    ['a CR that ends the file', '>a\nAC\n>b\nGT\r'],
    ['a CR before a CRLF', '>a\r\nAC\r\r\n>b\r\nGT\r\n'],
  ])('reads a record from the whole input: %s', (_, input) => {
    const whole = bytes(input);
    expect(recordReading(whole, place)).toEqual({ start: 0, end: whole.length, record: 1 });
  });
});
