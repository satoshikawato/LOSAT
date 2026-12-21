// blastdbcmd's runs, their alias files and words, and the FASTA of its standard output, for the letters and titles of a database's
// sequences (domain/database-letters.ts).
import { describe, expect, it } from 'vitest';
import {
  databaseAliases,
  databaseAliasPrefix,
  databaseArgv,
  databaseLengths,
  databaseOutputLimit,
  databaseRuns,
  databaseSequences,
  type DatabaseRead,
  type DatabaseRun,
} from '../../src/domain/database-letters';
import { between, randomLetters, seeded } from './support/fasta-writer';

const bytes = (text: string) => new TextEncoder().encode(text);

/** The letters that `databaseSequences` gives of an output, those of each of `wanted`, which follow one another. */
function reading(run: DatabaseRun, output: string): readonly string[] {
  const { letters } = databaseSequences(run, bytes(output));
  let at = 0;
  const cut = run.wanted.map(({ interval }) => new TextDecoder().decode(letters.subarray(at, (at += interval.to - interval.from + 1))));
  expect(at).toBe(letters.length);
  return cut;
}
/** The titles that it gives, by OID. */
const titles = (run: DatabaseRun, output: string) =>
  Object.fromEntries([...databaseSequences(run, bytes(output)).titles].map(([oid, title]) => [oid, new TextDecoder().decode(title)]));

describe('the runs of blastdbcmd for the letters of a database', () => {
  it('reads the sequences that fit whole, several together, each run by ascending OID', () => {
    const reads: DatabaseRead[] = [
      { oid: 7, length: 6, id: 'a', intervals: [{ from: 1, to: 2 }, { from: 5, to: 5 }] },
      { oid: 0, length: 4, id: 'b', intervals: [{ from: 4, to: 4 }] },
      { oid: 11, length: 1, id: 'c', intervals: [{ from: 1, to: 1 }] },
    ];
    // 6 + 4 letters fill a run of 10; the next letter begins another.
    expect(databaseRuns(reads, 10, 5)).toEqual([
      {
        sequences: [{ oid: 0, length: 4, id: 'b' }, { oid: 7, length: 6, id: 'a' }],
        wanted: [{ oid: 7, interval: { from: 1, to: 2 } }, { oid: 7, interval: { from: 5, to: 5 } }, { oid: 0, interval: { from: 4, to: 4 } }],
      },
      { sequences: [{ oid: 11, length: 1, id: 'c' }], wanted: [{ oid: 11, interval: { from: 1, to: 1 } }] },
    ]);
    const oids = (max: number) => databaseRuns(reads, 100, max).map(({ sequences }) => sequences.map(({ oid }) => oid));
    expect(oids(3)).toEqual([[0, 7, 11]]);
    expect(oids(2)).toEqual([[0, 7], [11]]);
    expect(databaseRuns([])).toEqual([]);
  });

  it('gives a sequence once in a run, also where it is asked for again', () => {
    const read: DatabaseRead = { oid: 3, length: 5, id: 'a', intervals: [{ from: 1, to: 5 }] };
    expect(databaseRuns([read, { ...read, oid: 4 }, read]).map(({ sequences }) => sequences.map(({ oid }) => oid))).toEqual([[3, 4], [3]]);
  });

  it('reads a longer sequence alone, in ranges of at most as many letters, near intervals in one', () => {
    const short: DatabaseRead = { oid: 1, length: 10, id: 'a', intervals: [{ from: 1, to: 10 }] };
    const long: DatabaseRead = { oid: 0, length: 100, id: 'b', intervals: [{ from: 3, to: 4 }, { from: 11, to: 12 }, { from: 13, to: 13 }, { from: 40, to: 64 }, { from: 65, to: 69 }] };
    const only = { sequences: [{ oid: 0, length: 100, id: 'b' }] };
    const part = (from: number, to: number) => ({ oid: 0, interval: { from, to } });
    expect(databaseRuns([short, long, { ...short, oid: 2 }], 10)).toEqual([
      { sequences: [{ oid: 1, length: 10, id: 'a' }], wanted: [{ oid: 1, interval: { from: 1, to: 10 } }] },
      // 3 to 12 are 10 letters; 13 would be the 11th.
      { ...only, range: { from: 3, to: 12 }, wanted: [part(3, 4), part(11, 12)] },
      { ...only, range: { from: 13, to: 13 }, wanted: [part(13, 13)] },
      // 25 letters: 10, 10 and 5, and the 5 letters after them.
      { ...only, range: { from: 40, to: 49 }, wanted: [part(40, 49)] },
      { ...only, range: { from: 50, to: 59 }, wanted: [part(50, 59)] },
      { ...only, range: { from: 60, to: 69 }, wanted: [part(60, 64), part(65, 69)] },
      { sequences: [{ oid: 2, length: 10, id: 'a' }], wanted: [{ oid: 2, interval: { from: 1, to: 10 } }] },
    ]);
  });

  it('asks for no letter outside a sequence: blastdbcmd would give the whole of it', () => {
    const runs = (from: number, to: number) => () => databaseRuns([{ oid: 2, length: 7, id: 'a', intervals: [{ from, to }] }]);
    expect(runs(7, 7)()).toHaveLength(1);
    for (const [from, to] of [[8, 9], [7, 8], [0, 3], [4, 3]] as const) expect(runs(from, to)).toThrow(`${from}-${to} is not within the sequence of OID 2 (7 letters)`);
  });

  const several: DatabaseRun = { sequences: [{ oid: 0, length: 4, id: 'a' }, { oid: 11, length: 90, id: 'b' }, { oid: 12, length: 9, id: 'c' }], wanted: [] };

  it('writes an alias file for each sequence, whose OIDs count from 1, beside the files of the run', () => {
    expect(databaseAliases({ name: 'mydb/nt', kind: 'nucleotide' }, several, 'sequence_').slice(0, 2)).toEqual([
      { name: 'sequence_0.nal', text: 'TITLE sequence_0\nDBLIST mydb/nt\nFIRST_OID 1\nLAST_OID 1\n' },
      { name: 'sequence_11.nal', text: 'TITLE sequence_11\nDBLIST mydb/nt\nFIRST_OID 12\nLAST_OID 12\n' },
    ]);
    const [protein] = databaseAliases({ name: 'my dbs/nr', kind: 'protein' }, several, 'sequence2_');
    expect(protein).toEqual({ name: 'sequence2_0.pal', text: 'TITLE sequence2_0\nDBLIST "my dbs/nr"\nFIRST_OID 1\nLAST_OID 1\n' });
    expect(databaseAliasPrefix([{ name: 'db/sequence_1.nin' }])).toBe('sequence_');
    expect(databaseAliasPrefix([{ name: 'sequence_nt.nin' }, { name: 'sequence2_7.nal' }])).toBe('sequence3_');
  });

  it('names the alias files, the molecule type and the range, and asks for the letters of the longest sequence, or of the range, on one line', () => {
    const range: DatabaseRun = { sequences: [{ oid: 5, length: 90, id: 'a' }], range: { from: 11, to: 20 }, wanted: [] };
    expect(databaseArgv({ kind: 'nucleotide' }, several, 'sequence_', 'fasta')).toEqual([
      'blastdbcmd', '-db', 'sequence_0 sequence_11 sequence_12', '-dbtype', 'nucl', '-entry', 'all', '-outfmt', '%f', '-ctrl_a', '-line_length', '90',
    ]);
    expect(databaseArgv({ kind: 'protein' }, range, 's', 'fasta')).toEqual([
      'blastdbcmd', '-db', 's5', '-dbtype', 'prot', '-entry', 'all', '-range', '11-20', '-outfmt', '%f', '-ctrl_a', '-line_length', '10',
    ]);
    // The length is that of the whole sequence.
    expect(databaseArgv({ kind: 'protein' }, range, 's', 'length')).toEqual(['blastdbcmd', '-db', 's5', '-dbtype', 'prot', '-entry', 'all', '-outfmt', '%o %l']);
    expect(databaseLengths(range)).toBe('5 90\n');
  });
});

describe('the FASTA of blastdbcmd', () => {
  const whole: DatabaseRun = {
    sequences: [{ oid: 0, length: 4, id: 'a' }, { oid: 7, length: 6, id: 'c' }],
    wanted: [{ oid: 7, interval: { from: 1, to: 2 } }, { oid: 7, interval: { from: 6, to: 6 } }, { oid: 0, interval: { from: 2, to: 4 } }],
  };
  const range: DatabaseRun = {
    sequences: [{ oid: 3, length: 1000, id: 'a' }],
    range: { from: 101, to: 106 },
    wanted: [{ oid: 3, interval: { from: 101, to: 101 } }, { oid: 3, interval: { from: 104, to: 106 } }],
  };

  it('has the letters that are wanted, cut in their order by the positions in the sequence, with a protein\'s stops and gaps', () => {
    expect(reading(whole, '>a one > two\nACGT\n>c\nTTGCAN\n')).toEqual(['TT', 'N', 'CGT']);
    expect(reading(whole, '>a\nM*-K\n>c\n*KLVAX\n')).toEqual(['*K', 'X', '*-K']);
    expect(reading(range, '>a:101-106 one\nACGTTG\n')).toEqual(['A', 'TTG']);
    expect(databaseSequences({ sequences: [], wanted: [] }, new Uint8Array())).toEqual({ letters: new Uint8Array(), titles: new Map() });
  });

  it.each([
    ['nothing', whole, '', 'did not give the sequence of OID 0'],
    ['no FASTA', whole, 'ACGT\nTTGCAN\n', 'did not give the sequence of OID 0'],
    ['a definition line alone', whole, '>a one', 'did not give the sequence of OID 0'],
    ['fewer sequences', whole, '>a\nACGT\n', 'did not give the sequence of OID 7'],
    ['more sequences', whole, '>a\nACGT\n>c\nTTGCAN\n>d\nA\n', 'gave more than the sequences asked for'],
    ['a line after the last sequence', whole, '>a\nACGT\n>c\nTTGCAN\n\n', 'gave more than the sequences asked for'],
    ['the sequences in another order', whole, '>c\nTTGCAN\n>a\nACGT\n', 'gave 6 letters, not the 4 asked for, of the sequence of OID 0'],
    ['fewer letters', whole, '>a\nACG\n>c\nTTGCANN\n', 'gave 3 letters, not the 4 asked for, of the sequence of OID 0'],
    ['more letters', whole, '>a\nACGT\n>c\nTTGCANN\n', 'gave 7 letters, not the 6 asked for, of the sequence of OID 7'],
    ['the letters on two lines', whole, '>a\nAC\nGT\n>c\nTTGCAN\n', 'gave 2 letters, not the 4 asked for, of the sequence of OID 0'],
    ['a line without its end', whole, '>a\nACGT\n>c\nTTGCAN', 'gave no whole line, not the 6 asked for, of the sequence of OID 7'],
    // A range that starts after the end of a sequence of 7 letters: the whole of it.
    ['a shorter sequence whole', range, '>a:101-106\nACGTTGA\n', 'gave 7 letters, not the 6 asked for, of the sequence of OID 3'],
    ['a range that the end cut', range, '>a:101-106\nACGTT\n', 'gave 5 letters, not the 6 asked for, of the sequence of OID 3'],
  ])('gives nothing for %s', (_, run, output, words) => {
    expect(() => reading(run, output)).toThrow(`blastdbcmd ${words}`);
    expect(() => reading(run, output)).toThrow('the database is not the one that was searched');
  });

  // The definition lines of these tests are as NCBI BLAST+ 2.17.0 writes them, with -ctrl_a.
  const of = (oid: number, id: string) => ({ oid, length: 2, id });
  const all = (...sequences: DatabaseRun['sequences']): DatabaseRun => ({ sequences, wanted: [] });

  it('has the title of the definition line whose ID the results show, else that of the first one', () => {
    const output = '>P12345.2 first  of three >x y\x01pir||A12345 second\x011ABC_A chain\nMK\n>mydb:xx1 only one\nKL\n';
    expect(titles(all(of(3, '1ABC_A'), of(40, 'mydb:xx1')), output)).toEqual({ 3: 'chain', 40: 'only one' });
    // A PIR one has another form in the results.
    expect(titles(all(of(3, 'A12345'), of(40, 'mydb:xx1')), output)).toEqual({ 3: 'second', 40: 'only one' });
    expect(titles(all(of(3, 'P12345.2'), of(40, '')), output)).toEqual({ 3: 'first  of three >x y', 40: 'only one' });
    expect(titles(all(of(3, '345.2'), of(40, 'xx1')), output)).toEqual({ 3: 'first  of three >x y', 40: 'only one' });
    // The title of the ID shown is taken where it is empty, too.
    expect(titles(all(of(3, 'B1.1')), '>A1.1 first\x01B1.1 \x01C1.1 third\nMK\n')).toEqual({ 3: '' });
  });

  it('has no title for a definition line that is only an ID, and one without its first word where the database has no IDs', () => {
    const output = '>NP_000001.1 \nMK\n>\nMK\n>chr1\nMK\n>chr10 long arm\nMK\n>  chr2   lead\nMK\n>c c c\nMK\n';
    expect(titles(all(of(0, 'NP_000001.1'), of(1, ''), of(2, 'chr1'), of(3, 'chr10'), of(4, 'chr2'), of(5, 'c')), output)).toEqual({ 0: '', 1: '', 2: '', 3: 'long arm', 4: 'lead', 5: 'c c' });
  });

  it.each([
    ['after the ID', '>P1.1:101-106 GENE X\x01P2.1 second', 'P1.1', 'GENE X'],
    ['of the first definition line alone', '>P1.1:101-106 GENE X\x01P2.1 second', 'P2.1', 'second'],
    ['after an ID that ends like it', '>x:101-106:101-106 title', 'x:101-106', 'title'],
    ['after the ID alone', '>P1.1:101-106 ', 'P1.1', ''],
    ['before the definition line in a database without IDs', '>:101-106   chr1  long arm', 'chr1', 'long arm'],
    ['before one that begins with the same word', '>:101-106 :101-106 title', ':101-106', 'title'],
    ['before one that is empty', '>:101-106 ', '', ''],
  ])('tells the range %s, which is no part of the title', (_, definitions, id, title) => {
    expect(titles({ ...range, sequences: [{ oid: 3, length: 1000, id }] }, `${definitions}\nACGTTG\n`)).toEqual({ 3: title });
  });

  it('keeps the bytes of a title, whatever their encoding, and not those of the output', () => {
    const output = Uint8Array.from([...bytes('>AAB1.1 M'), 0xfc, ...bytes('ller\nMK\n')]);
    const { titles: given } = databaseSequences(all(of(0, 'AAB1.1')), output);
    output.fill(0);
    expect(given).toEqual(new Map([[0, Uint8Array.from([0x4d, 0xfc, ...bytes('ller')])]]));
  });

  it('gives the letters of random reads as their sequences have them, in no more bytes than are read', () => {
    const random = seeded(14);
    let ranged = 0;
    for (let round = 0; round < 300; round++) {
      const sequences = Array.from({ length: 12 }, () => randomLetters(random, between(random, 1, 60), 'ACGTN'));
      const reads = Array.from({ length: between(random, 1, 8) }, (): DatabaseRead => {
        const oid = between(random, 0, 11);
        const { length } = sequences[oid]!;
        const intervals = Array.from({ length: between(random, 1, 4) }, () => {
          const from = between(random, 1, length);
          return { from, to: between(random, from, length) };
        });
        return { oid, length, id: `s${oid}`, intervals };
      });
      const maxLetters = between(random, 1, 80);
      const maxSequences = between(random, 1, 4);
      let got = '';
      for (const run of databaseRuns(reads, maxLetters, maxSequences)) {
        const { range } = run;
        if (range !== undefined) ranged++;
        const oids = run.sequences.map(({ oid }) => oid);
        expect(oids).toEqual([...new Set(oids)].sort((a, b) => a - b));
        expect(oids.length).toBeLessThanOrEqual(range === undefined ? maxSequences : 1);
        const lines = oids.map((oid) => sequences[oid]!.slice((range?.from ?? 1) - 1, range?.to));
        expect(lines.join('').length).toBeLessThanOrEqual(maxLetters);
        const output = oids.map((oid, i) => `>s${oid}${range === undefined ? '' : `:${range.from}-${range.to}`} title ${oid}\n${lines[i]}\n`).join('');
        expect(databaseOutputLimit(run)).toBeGreaterThan(output.length);
        expect(titles(run, output)).toEqual(Object.fromEntries(oids.map((oid) => [oid, `title ${oid}`])));
        got += reading(run, output).join('');
      }
      expect(got).toBe(reads.flatMap(({ oid, intervals }) => intervals.map(({ from, to }) => sequences[oid]!.slice(from - 1, to))).join(''));
    }
    expect(ranged).toBeGreaterThan(100);
  });
});
