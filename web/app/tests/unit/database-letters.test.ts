// blastdbcmd's runs, their alias files and words, and the forms of its standard output, for the letters and titles of a database's
// sequences (domain/database-letters.ts).
import { describe, expect, it } from 'vitest';
import {
  databaseAliases,
  databaseAliasPrefix,
  databaseArgv,
  databaseFasta,
  databaseLengths,
  databaseLines,
  databaseOutputLimit,
  databaseRuns,
  databaseTitles,
  hasStopOrGap,
  onlyTitle,
  wantedLetters,
  type ByOid,
  type DatabaseRead,
  type DatabaseRun,
} from '../../src/domain/database-letters';
import { between, randomLetters, seeded } from './support/fasta-writer';

const bytes = (text: string) => new TextEncoder().encode(text);

/** The letters of each of a run's `wanted`, which follow one another, from those that its sequences have. */
function wanted(run: DatabaseRun, given: ByOid): readonly string[] {
  const letters = wantedLetters(run, given);
  let at = 0;
  const cut = run.wanted.map(({ interval }) => new TextDecoder().decode(letters.subarray(at, (at += interval.to - interval.from + 1))));
  expect(at).toBe(letters.length);
  return cut;
}
/** Those that a FASTA has. */
const reading = (run: DatabaseRun, output: string) => wanted(run, databaseFasta(run, bytes(output))!.letters);
const texts = (given: ByOid) => Object.fromEntries([...given].map(([oid, each]) => [oid, new TextDecoder().decode(each)]));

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
    expect(databaseArgv({ kind: 'protein' }, range, 's', 'longIds')).toEqual([
      'blastdbcmd', '-db', 's5', '-dbtype', 'prot', '-entry', 'all', '-range', '11-20', '-outfmt', '%f', '-long_seqids', '-line_length', '10',
    ]);
    // The length is that of the whole sequence, and its titles are not cut; a line has the letters of the range.
    const fields = (form: 'length' | 'lines' | 'titles' | 'bareTitles') => databaseArgv({ kind: 'protein' }, range, 's', form);
    const start = ['blastdbcmd', '-db', 's5', '-dbtype', 'prot', '-entry', 'all'];
    expect(fields('length')).toEqual([...start, '-outfmt', '%o %l']);
    expect(fields('lines')).toEqual([...start, '-range', '11-20', '-outfmt', '%o %l %s']);
    expect(fields('titles')).toEqual([...start, '-outfmt', '%o %a %t']);
    expect(fields('bareTitles')).toEqual([...start, '-outfmt', '%o %t']);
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
    expect(databaseFasta({ sequences: [], wanted: [] }, new Uint8Array())).toEqual({ letters: new Map(), definitions: new Map() });
  });

  it('has the line before the letters of each sequence, without its `>`', () => {
    expect(texts(databaseFasta(whole, bytes('>a one > two\x01b three\nACGT\n>\nTTGCAN\n'))!.definitions)).toEqual({ 0: 'a one > two\x01b three', 7: '' });
  });

  // blastdbcmd writes the letters alone of a sequence whose first definition line has no ID.
  it.each([
    ['nothing', ''],
    ['letters without a definition line', 'ACGT\n>c\nTTGCAN\n'],
    ['letters without one after others', '>a\nACGT\nTTGCAN\n'],
    ['a definition line alone', '>a one'],
    ['fewer sequences', '>a\nACGT\n'],
  ])('is none for %s', (_, output) => {
    expect(databaseFasta(whole, bytes(output))).toBeUndefined();
  });

  it.each([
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
        const { definitions } = databaseFasta(run, bytes(output))!;
        expect(oids.map((oid) => new TextDecoder().decode(onlyTitle(definitions.get(oid)!, range)))).toEqual(oids.map((oid) => `title ${oid}`));
        const letters = reading(run, output);
        expect(wanted(run, databaseLines(run, bytes(oids.map((oid, i) => `${oid} ${sequences[oid]!.length} ${lines[i]}\n`).join(''))))).toEqual(letters);
        got += letters.join('');
      }
      expect(got).toBe(reads.flatMap(({ oid, intervals }) => intervals.map(({ from, to }) => sequences[oid]!.slice(from - 1, to))).join(''));
    }
    expect(ranged).toBeGreaterThan(100);
  });
});

// The outputs of these tests are as NCBI BLAST+ 2.17.0 writes them.
describe('the title in a definition line of blastdbcmd', () => {
  const title = (definition: string, range?: DatabaseRun['range']) => {
    const given = onlyTitle(bytes(definition), range);
    return given === undefined ? undefined : new TextDecoder().decode(given);
  };

  it('is what follows its first word, and none where there is only an ID', () => {
    for (const [definition, expected] of [
      ['mydb:xx1 only one', 'only one'], ['NP_000001.1 ', ''], ['', ''], ['chr1', ''], ['chr10 long arm', 'long arm'], ['  chr2   lead', 'lead'], ['c c c', 'c c'],
      ['a >', undefined], ['a x>y > z', undefined], ['a x>y->z', 'x>y->z'], ['>a b', 'b'],
    ] as const) expect(title(definition), definition).toBe(expected);
  });

  it.each([
    ['of another definition line, after a title', 'P1.1 first\x01P2.1 second'],
    ['of another definition line, after a local ID', 'locH human loc >lcl|locM mouse loc'],
    ['of another definition line, after a first one without a title', 'P1.1 >gb|P2.1| second'],
    ['of the title, before a word like an ID', 'P1.1 x\x01BAD y'],
    ['of the title, before another word', 'P1.1 grown >100 h'],
  ])('is not told where a ^A or a ` >` can be %s', (_, definition) => {
    expect(title(definition)).toBeUndefined();
    expect(title(definition.replace(/ /, ':101-106 '), { from: 101, to: 106 })).toBeUndefined();
  });

  it.each([
    ['after the ID', 'P1.1:101-106 GENE X', 'GENE X'],
    ['after an ID that ends like it', 'x:101-106:101-106 title', 'title'],
    ['after the ID alone', 'P1.1:101-106 ', ''],
    ['before the definition line in a database without IDs', ':101-106   chr1  long arm', 'long arm'],
    ['before one that begins with the same word', ':101-106 :101-106 title', 'title'],
    ['before one that is empty', ':101-106 ', ''],
  ])('is without the range %s', (_, definition, expected) => {
    expect(title(definition, { from: 101, to: 106 })).toBe(expected);
  });

  it('keeps its bytes, whatever their encoding, and not those of the output', () => {
    const definition = Uint8Array.from([...bytes('AAB1.1 M'), 0xfc, ...bytes('ller')]);
    const given = onlyTitle(definition, undefined);
    definition.fill(0);
    expect(given).toEqual(Uint8Array.from([0x4d, 0xfc, ...bytes('ller')]));
  });
});

describe('the lines of blastdbcmd with the letters', () => {
  const run: DatabaseRun = {
    sequences: [{ oid: 0, length: 4, id: 'a' }, { oid: 7, length: 6, id: 'c' }],
    wanted: [{ oid: 7, interval: { from: 1, to: 2 } }, { oid: 0, interval: { from: 2, to: 4 } }],
  };

  it('have those of each sequence, whole or in a range, with one byte for a stop and a gap', () => {
    expect(wanted(run, databaseLines(run, bytes('0 4 ACGT\n7 6 TTGCAN\n')))).toEqual(['TT', 'CGT']);
    const range: DatabaseRun = { sequences: [{ oid: 3, length: 1000, id: 'a' }], range: { from: 101, to: 103 }, wanted: [] };
    expect(texts(databaseLines(range, bytes('3 1000 MKV\n')))).toEqual({ 3: 'MKV' });
    const protein = databaseLines(run, Uint8Array.from([...bytes('0 4 MK'), 0xff, ...bytes('V\n7 6 TTGCAN\n')]));
    expect([0, 7].map((oid) => hasStopOrGap(protein.get(oid)!))).toEqual([true, false]);
  });

  it.each([
    ['nothing', '', 'did not give the sequence of OID 0 with its 4 letters'],
    ['fewer sequences', '0 4 ACGT\n', 'did not give the sequence of OID 7 with its 6 letters'],
    ['the sequences in another order', '7 6 TTGCAN\n0 4 ACGT\n', 'did not give the sequence of OID 0 with its 4 letters'],
    ['a sequence of another length', '0 4 ACGT\n7 60 TTGCAN\n', 'did not give the sequence of OID 7 with its 6 letters'],
    ['fewer letters', '0 4 ACG\n7 6 TTGCAN\n', 'gave 3 letters, not the 4 asked for, of the sequence of OID 0'],
    ['a line without its end', '0 4 ACGT\n7 6 TTGCAN', 'gave no whole line, not the 6 asked for, of the sequence of OID 7'],
    ['more sequences', '0 4 ACGT\n7 6 TTGCAN\n8 1 A\n', 'gave more than the sequences asked for'],
  ])('are refused for %s', (_, output, words) => {
    expect(() => databaseLines(run, bytes(output))).toThrow(`blastdbcmd ${words}: the database is not the one that was searched`);
  });
});

describe('the titles of blastdbcmd by accession', () => {
  const of = (oid: number, id: string) => ({ oid, length: 2, id });
  const titles = (sequences: DatabaseRun['sequences'], output: string, form: 'titles' | 'bareTitles' = 'titles', definitions?: Readonly<Record<number, string>>) =>
    texts(databaseTitles(sequences, bytes(output), form, definitions === undefined ? undefined : new Map(Object.entries(definitions).map(([oid, line]) => [Number(oid), bytes(line)]))));

  it('are those of the ID that the results show, else of the first definition line', () => {
    const output = '3 P12345.2 first  of three >x y\n3 pir||A12345 second\n3 1ABC_A chain\n40 mydb:xx1 only one\n';
    expect(titles([of(3, '1ABC_A'), of(40, 'mydb:xx1')], output)).toEqual({ 3: 'chain', 40: 'only one' });
    // A PIR one has another form in the results.
    expect(titles([of(3, 'A12345'), of(40, 'mydb:xx1')], output)).toEqual({ 3: 'second', 40: 'only one' });
    expect(titles([of(3, 'P12345.2'), of(40, '')], output)).toEqual({ 3: 'first  of three >x y', 40: 'only one' });
    expect(titles([of(3, '345.2'), of(40, 'xx1')], output)).toEqual({ 3: 'first  of three >x y', 40: 'only one' });
    // The first one with that ID.
    expect(titles([of(3, 'A.1')], '3 B.1 one\n3 A.1 two\n3 A.1 three\n')).toEqual({ 3: 'two' });
  });

  it('are none where the definition line has only an ID, also that of the ID shown', () => {
    expect(titles([of(3, 'B1.1')], '3 A1.1 first\n3 B1.1 N/A\n3 C1.1 third\n')).toEqual({ 3: '' });
    expect(titles([of(3, 'A1.1')], '3 A1.1 N/A\n3 B1.1 second\n')).toEqual({ 3: '' });
  });

  it('are "N/A" where the FASTA has that title, which blastdbcmd gives for a line without a title too', () => {
    // What LOSAT's blastdbcmd (as NCBI's) writes with -ctrl_a for two lines that have the title "N/A", none, or one of each.
    const two = '3 A1.1 N/A\n3 B1.1 N/A\n';
    const fasta = { both: 'A1.1 N/A\u0001B1.1 N/A', none: 'A1.1 >gb|B1.1|', first: 'A1.1 N/A\u0001B1.1', second: 'A1.1 >gb|B1.1| N/A' };
    const shown = (definition: string) => ['A1.1', 'B1.1'].map((id) => titles([of(3, id)], two, 'titles', { 3: definition })[3]);
    expect(shown(fasta.both)).toEqual(['N/A', 'N/A']);
    expect(shown(fasta.none)).toEqual(['', '']);
    expect(shown(fasta.first)).toEqual(['N/A', '']);
    expect(shown(fasta.second)).toEqual(['', 'N/A']);
    // The range after the ID, and a ` >` within a title before: one that the FASTA keeps, and one that it writes as a line.
    expect(titles([of(3, 'A1.1')], two, 'titles', { 3: 'A1.1:2-9 N/A\u0001B1.1' })).toEqual({ 3: 'N/A' });
    const within = '3 A1.1 x >y z >gb|C1.1| w\n3 B1.1 N/A\n';
    expect(titles([of(3, 'B1.1')], within, 'titles', { 3: 'A1.1 x >y z\u0001C1.1 w\u0001B1.1 N/A' })).toEqual({ 3: 'N/A' });
    expect(titles([of(3, 'B1.1')], within, 'titles', { 3: 'A1.1 x >y z\u0001C1.1 w\u0001B1.1' })).toEqual({ 3: '' });
    // Their first ones, where they come without accessions.
    expect(titles([of(3, 'B1.1')], '3 N/A\n3 N/A\n', 'bareTitles', { 3: fasta.first })).toEqual({ 3: 'N/A' });
    // None where the FASTA does not tell: it is not there, or has another number of parts; and in a database without IDs.
    expect(titles([of(3, 'B1.1')], two)).toEqual({ 3: '' });
    expect(titles([of(3, 'B1.1')], two, 'titles', { 3: 'A1.1 N/A\u0001B1.1 N/A\u0001C1.1 N/A' })).toEqual({ 3: '' });
    expect(titles([of(0, 'c1')], '0 BL_ORD_ID:0 N/A\n', 'titles', { 0: 'N/A' })).toEqual({ 0: '' });
  });

  it('are without their first word, the ID, in a database without IDs', () => {
    expect(titles([of(0, 'c1'), of(12, 'c2')], '0 BL_ORD_ID:0 c1 long >gb|A| arm\n12 BL_ORD_ID:12 c2\n')).toEqual({ 0: 'long >gb|A| arm', 12: '' });
  });

  it('are the first ones where they come without accessions', () => {
    expect(titles([of(1, 'B1.1'), of(12, 'C1.1')], '1 first one\n1 second\n12 N/A\n', 'bareTitles')).toEqual({ 1: 'first one', 12: '' });
  });

  it.each([
    ['nothing', ''],
    ['another sequence', '30 A1.1 first\n'],
    ['a line without its end', '3 A1.1 first'],
    ['a line without a title', '3 A1.1\n'],
  ])('are refused for %s', (_, output) => {
    expect(() => titles([of(3, 'A1.1')], output)).toThrow('blastdbcmd did not give the title of the sequence of OID 3: the database is not the one that was searched');
  });

  it('are refused for more sequences', () => {
    expect(() => titles([of(3, 'A1.1')], '3 A1.1 first\n4 B1.1 second\n')).toThrow('blastdbcmd gave more than the sequences asked for');
  });
});
