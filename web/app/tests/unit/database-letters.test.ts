// blastdbcmd's runs, their alias files and words, and the forms of its standard output, for the letters and titles of a database's
// sequences (domain/database-letters.ts).
import { describe, expect, it } from 'vitest';
import {
  databaseAliasPrefix,
  databaseArgv,
  databaseFasta,
  databaseFiles,
  databaseLengths,
  databaseLines,
  databaseLinesTitles,
  databaseOutputLimit,
  databaseRuns,
  databaseTitle,
  databaseTitleLines,
  databaseTitles,
  hasStopOrGap,
  infoArgv,
  infoVolumes,
  NOT_THE_DATABASE,
  oidList,
  titleNeedsDefinition,
  volumeStartArgv,
  volumeStartFiles,
  volumeStarts,
  wantedLetters,
  type ByOid,
  type DatabaseForm,
  type MadeFile,
  type DatabaseRead,
  type DatabaseRun,
  type TitleForm,
} from '../../src/domain/database-letters';
import { EXTRACTION_READ_RECORDS, type RecordTitle } from '../../src/domain/extraction';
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
/** A title as text: what follows the ID, or `{ alone }`, the definition line of a sequence without an ID of its own. */
const titleText = (title: RecordTitle) => (title instanceof Uint8Array ? new TextDecoder().decode(title) : { alone: new TextDecoder().decode(title.alone) });
const titleTexts = (given: ReadonlyMap<number, RecordTitle>) => Object.fromEntries([...given].map(([oid, each]) => [oid, titleText(each)]));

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

  it('plans as many short sequences as one reading asks for at most in one run, in a time that grows with their number, not with its square', () => {
    const reads = Array.from({ length: EXTRACTION_READ_RECORDS }, (_, k): DatabaseRead => ({ oid: 3 * k, length: 40, id: `s${k}`, intervals: [{ from: 1, to: 40 }] }));
    const start = performance.now();
    const runs = databaseRuns(reads);
    const ms = performance.now() - start;
    expect(runs.map(({ sequences }) => sequences.length)).toEqual([EXTRACTION_READ_RECORDS]);
    expect(databaseArgv({ name: 'db', kind: 'protein' }, runs[0]!, 'sequence_', 'fasta', [0])).toContain('40');
    expect(oidList(runs[0]!.sequences.map(({ oid }) => oid)).length).toBe(4 + Math.ceil((3 * (EXTRACTION_READ_RECORDS - 1) + 1) / 32) * 4);
    // Comparing each sequence with those before it in its run took 22-29 s for these (Node 26, load 60-77); one look-up each takes some milliseconds.
    expect(ms).toBeLessThan(2_000);
  });

  it('reads a longer sequence alone, in ranges of at most as many letters, near intervals in one', () => {
    const short: DatabaseRead = { oid: 1, length: 10, id: 'a', intervals: [{ from: 1, to: 10 }] };
    const long: DatabaseRead = { oid: 0, length: 100, id: 'b', intervals: [{ from: 3, to: 4 }, { from: 11, to: 12 }, { from: 13, to: 13 }, { from: 40, to: 64 }, { from: 65, to: 69 }] };
    const only = { sequences: [{ oid: 0, length: 100, id: 'b' }] };
    const part = (from: number, to: number) => ({ oid: 0, interval: { from, to } });
    expect(databaseRuns([short, long, { ...short, oid: 2 }], 10)).toEqual([
      { sequences: [{ oid: 1, length: 10, id: 'a' }], wanted: [{ oid: 1, interval: { from: 1, to: 10 } }] },
      // 3 to 12 are 10 letters; 13 would be the 11th. The ranges after the first are later ones, whose titles the first gives.
      { ...only, range: { from: 3, to: 12 }, wanted: [part(3, 4), part(11, 12)] },
      { ...only, range: { from: 13, to: 13 }, wanted: [part(13, 13)], laterRange: true },
      // 25 letters: 10, 10 and 5, and the 5 letters after them.
      { ...only, range: { from: 40, to: 49 }, wanted: [part(40, 49)], laterRange: true },
      { ...only, range: { from: 50, to: 59 }, wanted: [part(50, 59)], laterRange: true },
      { ...only, range: { from: 60, to: 69 }, wanted: [part(60, 64), part(65, 69)], laterRange: true },
      { sequences: [{ oid: 2, length: 10, id: 'a' }], wanted: [{ oid: 2, interval: { from: 1, to: 10 } }] },
    ]);
  });

  it('asks for no letter outside a sequence: blastdbcmd would give the whole of it', () => {
    const runs = (from: number, to: number) => () => databaseRuns([{ oid: 2, length: 7, id: 'a', intervals: [{ from, to }] }]);
    expect(runs(7, 7)()).toHaveLength(1);
    for (const [from, to] of [[8, 9], [7, 8], [0, 3], [4, 3]] as const) expect(runs(from, to)).toThrow(`${from}-${to} is not within the sequence of OID 2 (7 letters)`);
  });

  const nt = { name: 'mydb/nt', kind: 'nucleotide' } as const;
  const several: DatabaseRun = { sequences: [{ oid: 0, length: 4, id: 'a' }, { oid: 11, length: 90, id: 'b' }, { oid: 12, length: 9, id: 'c' }], wanted: [] };

  it('gives blastdbcmd an alias file and an OID list for each volume that holds sequences of the run, however many they are', () => {
    // A run of 150 sequences of one volume: two files, not one for each sequence.
    const many: DatabaseRun = { sequences: Array.from({ length: 150 }, (_, k) => ({ oid: 3 * k, length: 10, id: `s${k}` })), wanted: [] };
    const names = (form: DatabaseForm, starts: readonly number[]) => databaseFiles(nt, many, 'sequence_', form, starts).map(({ name }) => name);
    expect(names('fasta', [0])).toEqual(['sequence_0.nal', 'sequence_0.msk']);
    expect(names('shownTitle', [0])).toEqual(['sequence_0.nal', 'sequence_0.msk', 'sequence_shown.txt']);
    // Volumes from OIDs 200, 300 and 600: the last holds none of them.
    expect(names('fasta', [0, 200, 300, 600])).toEqual(['sequence_0.nal', 'sequence_0.msk', 'sequence_1.nal', 'sequence_1.msk', 'sequence_2.nal', 'sequence_2.msk']);
    expect(databaseArgv(nt, many, 'sequence_', 'length', [0, 200, 300, 600]).slice(0, 3)).toEqual(['blastdbcmd', '-db', 'sequence_0 sequence_1 sequence_2']);
  });

  it('keeps the OIDs of a volume with its OID list, counted from its first OID, within their range in the alias file, counted from 1', () => {
    const text = (file: MadeFile | undefined) => new TextDecoder().decode(file!.bytes);
    const [alias0, mask0, alias1, mask1] = databaseFiles(nt, several, 'sequence_', 'fasta', [0, 11]);
    expect([alias0!.name, text(alias0)]).toEqual(['sequence_0.nal', 'TITLE sequence_0\nDBLIST mydb/nt\nOIDLIST sequence_0.msk\nFIRST_OID 1\nLAST_OID 1\n']);
    // The big-endian index of the last OID, then a bit for each OID, the first in the most significant, in whole 32-bit words.
    expect([mask0!.name, [...mask0!.bytes]]).toEqual(['sequence_0.msk', [0, 0, 0, 0, 0x80, 0, 0, 0]]);
    expect([alias1!.name, text(alias1)]).toEqual(['sequence_1.nal', 'TITLE sequence_1\nDBLIST mydb/nt\nOIDLIST sequence_1.msk\nFIRST_OID 12\nLAST_OID 13\n']);
    expect([...mask1!.bytes]).toEqual([0, 0, 0, 1, 0xc0, 0, 0, 0]);
    expect([...oidList([0, 40])]).toEqual([0, 0, 0, 40, 0x80, 0, 0, 0, 0, 0x80, 0, 0]);
    const [protein] = databaseFiles({ name: 'my dbs/nr', kind: 'protein' }, several, 'sequence2_', 'fasta', [0]);
    expect([protein!.name, text(protein)]).toEqual(['sequence2_0.pal', 'TITLE sequence2_0\nDBLIST "my dbs/nr"\nOIDLIST sequence2_0.msk\nFIRST_OID 1\nLAST_OID 13\n']);
    // The title of the line of the ID shown: the file of the IDs too, one a line, in the run's order; alone for the titles of
    // all the sequences by their IDs, from the database itself.
    expect(text(databaseFiles(nt, several, 'sequence_', 'shownTitle', [0]).at(-1))).toBe('a\nb\nc\n');
    expect(databaseFiles(nt, several, 'sequence_', 'titlesByIds', [0]).map(({ name }) => name)).toEqual(['sequence_shown.txt']);
    expect(databaseAliasPrefix([{ name: 'db/sequence_1.nin' }])).toBe('sequence_');
    expect(databaseAliasPrefix([{ name: 'sequence_nt.nin' }, { name: 'sequence2_7.nal' }])).toBe('sequence3_');
  });

  it('asks for the volumes of the database, then for the first OID of each with an alias file that names them too, which no list of the database restricts', () => {
    const nr = { name: 'my dbs/nr', kind: 'protein' } as const;
    expect(infoArgv(nr, [nr.name])).toEqual(['blastdbcmd', '-db', '"my dbs/nr"', '-dbtype', 'prot', '-info']);
    expect(infoArgv(nr, ['/w/a', '/w/my dbs/b'])).toEqual(['blastdbcmd', '-db', '/w/a "/w/my dbs/b"', '-dbtype', 'prot', '-info']);
    // NCBI BLAST+ 2.17.0's -info of an alias file over a volume and an alias file over two volumes (2026-12-23): the whole
    // paths, the alias file's with its extension; its volumes come from another -info.
    const info = (paths: readonly string[], title = 'nest') =>
      new TextEncoder().encode(`Database: ${title}\n\t45 sequences; 65,729 total residues\n\nDate: Dec 23, 2026  6:39 AM\tLongest sequence: 1,569 residues\n\nBLASTDB Version: 5\n\nVolumes:\n${paths.map((path) => `\t${path}\n`).join('')}`);
    expect(infoVolumes(info(['/w/my dbs/nr.00', '/w/sub/mv.pal', '/w/x.nal']), nr)).toEqual({ volumes: ['/w/my dbs/nr.00', '/w/x.nal'], aliases: ['/w/sub/mv'] });
    expect(infoVolumes(info(['/w/sub/mv.nal']), { kind: 'nucleotide' })).toEqual({ volumes: [], aliases: ['/w/sub/mv'] });
    expect(infoVolumes(info(['/w/nr'], 'Volumes:'), nr)).toEqual({ volumes: ['/w/nr'], aliases: [] });
    for (const bad of [info([]), info(['']), new TextEncoder().encode('Volumes:\n\t/w/nr\n'), new TextEncoder().encode('{')]) expect(() => infoVolumes(bad, nr)).toThrow(NOT_THE_DATABASE);
    const [alias, mask] = volumeStartFiles(nr, ['/w/my dbs/nr.00', '/w/my dbs/nr.01'], 's_');
    expect([alias!.name, new TextDecoder().decode(alias!.bytes)]).toEqual(['s_volumes.pal', 'TITLE s_volumes\nDBLIST "my dbs/nr" "/w/my dbs/nr.00" "/w/my dbs/nr.01"\nOIDLIST s_volumes.msk\n']);
    expect([mask!.name, [...mask!.bytes]]).toEqual(['s_volumes.msk', [0, 0, 0, 0, 0x80, 0, 0, 0]]);
    expect(volumeStartArgv(nr, 's_')).toEqual(['blastdbcmd', '-db', 's_volumes', '-dbtype', 'prot', '-entry', 'all', '-outfmt', '%o']);
    expect(volumeStarts(new TextEncoder().encode('0\n21\n40\n'), 3)).toEqual([0, 21, 40]);
    // One for each volume: a volume that is named twice, or one more, would be numbered among them.
    for (const [bad, volumes] of [['', 1], ['3\n', 1], ['0\n0\n', 2], ['0\nx\n', 2], ['0\n21\n', 3], ['0\n21\n40\n', 2]] as const) {
      expect(() => volumeStarts(new TextEncoder().encode(bad), volumes)).toThrow(NOT_THE_DATABASE);
    }
  });

  it('names the alias file, the molecule type and the range, and asks for the letters of the longest sequence, or of the range, on one line', () => {
    const range: DatabaseRun = { sequences: [{ oid: 5, length: 90, id: 'a' }], range: { from: 11, to: 20 }, wanted: [] };
    expect(databaseArgv({ name: 'mydb/nt', kind: 'nucleotide' }, several, 'sequence_', 'fasta', [0])).toEqual([
      'blastdbcmd', '-db', 'sequence_0', '-dbtype', 'nucl', '-entry', 'all', '-outfmt', '%f', '-ctrl_a', '-line_length', '90',
    ]);
    expect(databaseArgv({ name: 'my dbs/nr', kind: 'protein' }, range, 's', 'fasta', [0])).toEqual([
      'blastdbcmd', '-db', 's0', '-dbtype', 'prot', '-entry', 'all', '-range', '11-20', '-outfmt', '%f', '-ctrl_a', '-line_length', '10',
    ]);
    expect(databaseArgv({ name: 'my dbs/nr', kind: 'protein' }, range, 's', 'longIds', [0])).toEqual([
      'blastdbcmd', '-db', 's0', '-dbtype', 'prot', '-entry', 'all', '-range', '11-20', '-outfmt', '%f', '-long_seqids', '-line_length', '10',
    ]);
    // The length is that of the whole sequence, and its titles are not cut; a line has the letters of the range.
    const fields = (form: 'length' | 'lines' | TitleForm) => databaseArgv({ name: 'my dbs/nr', kind: 'protein' }, range, 's', form, [0]);
    const start = ['blastdbcmd', '-db', 's0', '-dbtype', 'prot', '-entry', 'all'];
    expect(fields('length')).toEqual([...start, '-outfmt', '%o %l']);
    expect(fields('lines')).toEqual([...start, '-range', '11-20', '-outfmt', '%o %l %s']);
    expect(fields('titles')).toEqual([...start, '-outfmt', '%o %a %t']);
    expect(fields('bareTitles')).toEqual([...start, '-outfmt', '%o %t']);
    // The line of the ID that the results show, from the file of the IDs (-entry would split an ID at a comma).
    expect(fields('shownTitle')).toEqual(['blastdbcmd', '-db', 's0', '-dbtype', 'prot', '-entry_batch', 'sshown.txt', '-target_only', '-outfmt', '%o %t']);
    // Every definition line of the sequences of the IDs, from the database itself, which no alias file names.
    expect(fields('titlesByIds')).toEqual(['blastdbcmd', '-db', '"my dbs/nr"', '-dbtype', 'prot', '-entry_batch', 'sshown.txt', '-outfmt', '%o %a %t']);
    // The letters of the range and the titles of every line, in one run.
    expect(databaseArgv({ name: 'my dbs/nr', kind: 'protein' }, range, 's', 'linesTitles', [0])).toEqual([...start, '-range', '11-20', '-outfmt', '%o %l %a %t %s']);
    expect(databaseLengths(range)).toBe('5 90\n');
    // The titles alone have no letters.
    expect(databaseOutputLimit(several, 'titlesByIds')).toBe(databaseOutputLimit({ sequences: [], wanted: [] }));
    expect(databaseOutputLimit(several, 'linesTitles')).toBe(databaseOutputLimit(several));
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
        expect(oids.map((oid) => new TextDecoder().decode(definitions.get(oid)!))).toEqual(oids.map((oid) => `s${oid}${range === undefined ? '' : `:${range.from}-${range.to}`} title ${oid}`));
        const letters = reading(run, output);
        expect(wanted(run, databaseLines(run, bytes(oids.map((oid, i) => `${oid} ${sequences[oid]!.length} ${lines[i]}\n`).join(''))))).toEqual(letters);
        got += letters.join('');
      }
      expect(got).toBe(reads.flatMap(({ oid, intervals }) => intervals.map(({ from, to }) => sequences[oid]!.slice(from - 1, to))).join(''));
    }
    expect(ranged).toBeGreaterThan(100);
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

// What follows the ID that the results show on the line of blastdbcmd's FASTA: a space and the title, also where there is none.
describe('the titles of blastdbcmd by accession', () => {
  const of = (oid: number, id: string) => ({ oid, length: 2, id });
  const titles = (sequences: DatabaseRun['sequences'], output: string, form: TitleForm = 'titles', definitions?: Readonly<Record<number, string>>) =>
    titleTexts(databaseTitles(sequences, bytes(output), form, definitions === undefined ? undefined : new Map(Object.entries(definitions).map(([oid, line]) => [Number(oid), bytes(line)]))));

  it('are those of the ID that the results show, else of the first definition line', () => {
    const output = '3 P12345.2 first  of three >x y\n3 pir||A12345 second\n3 1ABC_A chain\n40 mydb:xx1 only one\n';
    expect(titles([of(3, '1ABC_A'), of(40, 'mydb:xx1')], output)).toEqual({ 3: ' chain', 40: ' only one' });
    // A PIR one has another form in the results.
    expect(titles([of(3, 'A12345'), of(40, 'mydb:xx1')], output)).toEqual({ 3: ' second', 40: ' only one' });
    expect(titles([of(3, 'P12345.2'), of(40, '')], output)).toEqual({ 3: ' first  of three >x y', 40: ' only one' });
    expect(titles([of(3, '345.2'), of(40, 'xx1')], output)).toEqual({ 3: ' first  of three >x y', 40: ' only one' });
    // The first one with that ID.
    expect(titles([of(3, 'A.1')], '3 B.1 one\n3 A.1 two\n3 A.1 three\n')).toEqual({ 3: ' two' });
  });

  it('are none where the definition line has only an ID, also that of the ID shown', () => {
    expect(titles([of(3, 'B1.1')], '3 A1.1 first\n3 B1.1 N/A\n3 C1.1 third\n')).toEqual({ 3: ' ' });
    expect(titles([of(3, 'A1.1')], '3 A1.1 N/A\n3 B1.1 second\n')).toEqual({ 3: ' ' });
  });

  it('are "N/A" where the FASTA has that title, which blastdbcmd gives for a line without a title too', () => {
    // What LOSAT's blastdbcmd (as NCBI's) writes with -ctrl_a for two lines that have the title "N/A", none, or one of each.
    const two = '3 A1.1 N/A\n3 B1.1 N/A\n';
    const fasta = { both: 'A1.1 N/A\u0001B1.1 N/A', none: 'A1.1 >gb|B1.1|', first: 'A1.1 N/A\u0001B1.1', second: 'A1.1 >gb|B1.1| N/A' };
    const shown = (definition: string) => ['A1.1', 'B1.1'].map((id) => titles([of(3, id)], two, 'titles', { 3: definition })[3]);
    expect(shown(fasta.both)).toEqual([' N/A', ' N/A']);
    expect(shown(fasta.none)).toEqual([' ', ' ']);
    expect(shown(fasta.first)).toEqual([' N/A', ' ']);
    expect(shown(fasta.second)).toEqual([' ', ' N/A']);
    // The range after the ID, and a ` >` within a title before: one that the FASTA keeps, and one that it writes as a line.
    expect(titles([of(3, 'A1.1')], two, 'titles', { 3: 'A1.1:2-9 N/A\u0001B1.1' })).toEqual({ 3: ' N/A' });
    const within = '3 A1.1 x >y z >gb|C1.1| w\n3 B1.1 N/A\n';
    expect(titles([of(3, 'B1.1')], within, 'titles', { 3: 'A1.1 x >y z\u0001C1.1 w\u0001B1.1 N/A' })).toEqual({ 3: ' N/A' });
    expect(titles([of(3, 'B1.1')], within, 'titles', { 3: 'A1.1 x >y z\u0001C1.1 w\u0001B1.1' })).toEqual({ 3: ' ' });
    // Their first ones, where they come without accessions.
    expect(titles([of(3, 'B1.1')], '3 N/A\n3 N/A\n', 'bareTitles', { 3: fasta.first })).toEqual({ 3: ' N/A' });
    // None where the FASTA does not tell: it is not there, or has another number of parts.
    expect(titles([of(3, 'B1.1')], two)).toEqual({ 3: ' ' });
    expect(titles([of(3, 'B1.1')], two, 'titles', { 3: 'A1.1 N/A\u0001B1.1 N/A\u0001C1.1 N/A' })).toEqual({ 3: ' ' });
  });

  it('are the definition line as the database keeps it, in a database without IDs, whose line blastdbcmd writes alone', () => {
    // BLAST+ 2.17.0 makeblastdb without -parse_seqids, blastdbcmd -entry all (2026-12-23): `>c1 long >gb|A| arm`, `>c2`,
    // `>c3  two spaces `, `>c4 N/A`; whatever ID the results show (`c1`), no ID is put before the line or taken from it.
    expect(titles([of(0, 'c1'), of(12, 'c2')], '0 BL_ORD_ID:0 c1 long >gb|A| arm\n12 BL_ORD_ID:12 c2\n')).toEqual({ 0: { alone: 'c1 long >gb|A| arm' }, 12: { alone: 'c2' } });
    expect(titles([of(3, 'c3')], '3 BL_ORD_ID:3 c3  two spaces \n')).toEqual({ 3: { alone: 'c3  two spaces ' } });
    expect(titles([of(4, 'c4')], '4 BL_ORD_ID:4 c4 N/A\n')).toEqual({ 4: { alone: 'c4 N/A' } });
    // "N/A" is a title there: blastdbcmd's %t gives an empty title as none (data/db-search.titles.*, step DB6).
    expect(titles([of(0, 'N/A')], '0 BL_ORD_ID:0 N/A\n', 'titles', { 0: 'N/A' })).toEqual({ 0: { alone: 'N/A' } });
    // A line that begins with a space, which the results show as `s1`, and an empty one, which BLASTN shows as `BL_ORD_ID:1`
    // and BLASTP as `unnamed` (blastdbcmd -entry all: `> s1 first subject`, `>`).
    const lead = '0 BL_ORD_ID:0  s1 first subject\n1 BL_ORD_ID:1 \n';
    expect(titles([of(0, 's1'), of(1, 'BL_ORD_ID:1')], lead)).toEqual({ 0: { alone: ' s1 first subject' }, 1: { alone: '' } });
    expect(titles([of(0, 's1'), of(1, 'unnamed')], lead)).toEqual({ 0: { alone: ' s1 first subject' }, 1: { alone: '' } });
    // A line that does not begin with the ID that the results show, `TPA: a third party` shown as `a`, and one of spaces
    // shown as `gnl|BL_ORD_ID|1` (BLASTN and BLASTP, -outfmt "6 sseqid stitle"; blastdbcmd -entry all: `>TPA: a third party`,
    // `>   `; step DB6's probe T/scratch/DB6/ncbi/tpa.*).
    const other = '0 BL_ORD_ID:0 TPA: a third party\n1 BL_ORD_ID:1    \n';
    expect(titles([of(0, 'a'), of(1, 'gnl|BL_ORD_ID|1')], other)).toEqual({ 0: { alone: 'TPA: a third party' }, 1: { alone: '   ' } });
  });

  it('are the first ones where they come without accessions', () => {
    expect(titles([of(1, 'B1.1'), of(12, 'C1.1')], '1 first one\n1 second\n12 N/A\n', 'bareTitles')).toEqual({ 1: ' first one', 12: ' ' });
  });

  it('are those of the lines of the IDs shown where blastdbcmd gives them alone, and none for "N/A"', () => {
    // -target_only gives one line a sequence; which of its lines that is, the FASTA does not tell, so it does not tell "N/A" either.
    // A title keeps the spaces that the database keeps in it, as blastdbcmd's FASTA writes it.
    const definitions = { 1: 'B1.1  second ', 12: 'C1.1 N/A' };
    expect(titles([of(1, 'B1.1'), of(12, 'C1.1')], '1  second \n12 N/A\n', 'shownTitle', definitions)).toEqual({ 1: '  second ', 12: ' ' });
    expect(() => titles([of(1, 'B1.1')], '2 second\n', 'shownTitle')).toThrow('blastdbcmd did not give the title of the sequence of OID 1');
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

describe('the lines of blastdbcmd with the letters and the titles', () => {
  const run: DatabaseRun = {
    sequences: [{ oid: 0, length: 4, id: 'A1.1' }, { oid: 7, length: 6, id: 'C1.1' }],
    wanted: [{ oid: 7, interval: { from: 1, to: 2 } }, { oid: 0, interval: { from: 2, to: 4 } }],
  };
  const lines = (given: ReadonlyMap<number, readonly { own: string; text: Uint8Array }[]>) =>
    Object.fromEntries([...given].map(([oid, each]) => [oid, each.map(({ own, text }) => `${own}|${new TextDecoder().decode(text)}`)]));

  it('have the letters of each sequence once, whole or in a range, and each of its definition lines', () => {
    const output = '0 4 A1.1 a title with  spaces  ACGT\n0 4 B1.1 N/A ACGT\n7 6 C1.1 x >y TTGCAN\n';
    const given = databaseLinesTitles(run, bytes(output));
    expect(wanted(run, given.letters)).toEqual(['TT', 'CGT']);
    expect(lines(given.lines)).toEqual({ 0: ['A1.1|a title with  spaces ', 'B1.1|N/A'], 7: ['C1.1|x >y'] });
    const range: DatabaseRun = { sequences: [{ oid: 3, length: 1000, id: 'a' }], range: { from: 101, to: 103 }, wanted: [] };
    expect(texts(databaseLinesTitles(range, bytes('3 1000 BL_ORD_ID:3 a b MKV\n')).letters)).toEqual({ 3: 'MKV' });
    const protein = databaseLinesTitles(run, Uint8Array.from([...bytes('0 4 A1.1 t MK'), 0xff, ...bytes('V\n7 6 C1.1 u TTGCAN\n')]));
    expect([0, 7].map((oid) => hasStopOrGap(protein.letters.get(oid)!))).toEqual([true, false]);
  });

  it('give the titles that the lines of `titles` give, with the same rule', () => {
    // The cases of the titles by accession, each line with a length and letters after it.
    // `needs`: the FASTA is asked for, where the title is "N/A" of a line with an ID of its own.
    const cases: ReadonlyArray<readonly [id: string, output: string, needs: boolean, definition?: string]> = [
      ['P12345.2', '3 P12345.2 first  of three >x y\n3 pir||A12345 second\n3 1ABC_A chain\n', false],
      ['A12345', '3 P12345.2 first  of three >x y\n3 pir||A12345 second\n3 1ABC_A chain\n', false],
      ['xx1', '3 P12345.2 first\n3 1ABC_A chain\n', false],
      ['B1.1', '3 A1.1 first\n3 B1.1 N/A\n3 C1.1 third\n', true],
      ['A1.1', '3 A1.1 N/A\n3 B1.1 N/A\n', true, 'A1.1 N/A\u0001B1.1'],
      ['B1.1', '3 A1.1 N/A\n3 B1.1 N/A\n', true, 'A1.1 N/A\u0001B1.1'],
      ['B1.1', '3 A1.1 N/A\n3 B1.1 N/A\n', true, 'A1.1 >gb|B1.1| N/A'],
      ['c1', '3 BL_ORD_ID:3 c1 long >gb|A| arm\n', false],
      ['N/A', '3 BL_ORD_ID:3 N/A\n', false, 'N/A'],
      ['s1', '3 BL_ORD_ID:3  s1 first subject\n', false],
      ['BL_ORD_ID:3', '3 BL_ORD_ID:3 \n', false],
      ['unnamed', '3 BL_ORD_ID:3 \n', false],
    ];
    for (const [id, output, needs, line] of cases) {
      const sequences = [{ oid: 3, length: 2, id }];
      const definition = line === undefined ? undefined : bytes(line);
      const expected = titleTexts(databaseTitles(sequences, bytes(output), 'titles', definition === undefined ? undefined : new Map([[3, definition]])));
      const withLetters = output.replace(/^3 /gm, '3 2 ').replace(/\n/g, ' MK\n');
      const given = databaseLinesTitles({ sequences, wanted: [] }, bytes(withLetters)).lines.get(3)!;
      expect(databaseTitleLines(sequences, bytes(output), 'titlesByIds').get(3)!.map(({ own }) => own)).toEqual(given.map(({ own }) => own));
      expect({ [3]: titleText(databaseTitle(given, id, 'linesTitles', definition)) }).toEqual(expected);
      expect(titleNeedsDefinition(given, id)).toBe(needs);
    }
  });

  it.each([
    ['nothing', '', 'did not give the sequence of OID 0 with its 4 letters'],
    ['fewer sequences', '0 4 A1.1 t ACGT\n', 'did not give the sequence of OID 7 with its 6 letters'],
    ['a sequence of another length', '0 4 A1.1 t ACGT\n7 60 C1.1 u TTGCAN\n', 'did not give the sequence of OID 7 with its 6 letters'],
    ['fewer letters', '0 4 A1.1 t ACG\n7 6 C1.1 u TTGCAN\n', 'did not give 4 letters of the sequence of OID 0'],
    ['more letters', '0 4 A1.1 t ACGTA\n7 6 C1.1 u TTGCAN\n', 'did not give 4 letters of the sequence of OID 0'],
    ['fewer letters on a later line', '0 4 A1.1 t ACGT\n0 4 B1.1 t ACG\n7 6 C1.1 u TTGCAN\n', 'did not give 4 letters of the sequence of OID 0'],
    ['a line without a title', '0 4 A1.1 ACGT\n7 6 C1.1 u TTGCAN\n', 'did not give 4 letters of the sequence of OID 0'],
    ['a line without its end', '0 4 A1.1 t ACGT\n7 6 C1.1 u TTGCAN', 'did not give 6 letters of the sequence of OID 7'],
    ['more sequences', '0 4 A1.1 t ACGT\n7 6 C1.1 u TTGCAN\n8 1 D1.1 v A\n', 'gave more than the sequences asked for'],
  ])('are refused for %s', (_, output, words) => {
    expect(() => databaseLinesTitles(run, bytes(output))).toThrow(`blastdbcmd ${words}: the database is not the one that was searched`);
  });
});
