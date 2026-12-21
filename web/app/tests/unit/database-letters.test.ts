// blastdbcmd's runs, their alias files and words, and the lines of its standard output, for the letters of a database's sequences
// (domain/database-letters.ts).
import { describe, expect, it } from 'vitest';
import {
  databaseAliases,
  databaseAliasPrefix,
  databaseLetters,
  databaseLettersArgv,
  databaseOutputSize,
  databaseRuns,
  databaseTitles,
  hasStopOrGap,
  titleRuns,
  withStopsAndGaps,
  type DatabaseRead,
  type DatabaseRun,
  type TitledSequence,
} from '../../src/domain/database-letters';
import { between, randomLetters, seeded } from './support/fasta-writer';

const bytes = (text: string) => new TextEncoder().encode(text);

/** What `databaseLetters` gives of an output, as text. */
const reading = (run: DatabaseRun, output: string) => parts(run, databaseLetters(run, bytes(output))).map((part) => new TextDecoder().decode(part));
/** The letters of each of `wanted`, which follow one another. */
function parts(run: DatabaseRun, letters: Uint8Array): readonly Uint8Array[] {
  let at = 0;
  const cut = run.wanted.map(({ interval }) => letters.subarray(at, (at += interval.to - interval.from + 1)));
  expect(at).toBe(letters.length);
  return cut;
}

describe('the runs of blastdbcmd for the letters of a database', () => {
  it('reads the sequences that fit whole, several together, each run by ascending OID', () => {
    const reads: DatabaseRead[] = [
      { oid: 7, length: 6, intervals: [{ from: 1, to: 2 }, { from: 5, to: 5 }] },
      { oid: 0, length: 4, intervals: [{ from: 4, to: 4 }] },
      { oid: 11, length: 1, intervals: [{ from: 1, to: 1 }] },
    ];
    // 6 + 4 letters fill a run of 10; the next letter begins another.
    expect(databaseRuns(reads, 10, 5)).toEqual([
      {
        sequences: [{ oid: 0, length: 4 }, { oid: 7, length: 6 }],
        wanted: [{ oid: 7, interval: { from: 1, to: 2 } }, { oid: 7, interval: { from: 5, to: 5 } }, { oid: 0, interval: { from: 4, to: 4 } }],
      },
      { sequences: [{ oid: 11, length: 1 }], wanted: [{ oid: 11, interval: { from: 1, to: 1 } }] },
    ]);
    const oids = (max: number) => databaseRuns(reads, 100, max).map(({ sequences }) => sequences.map(({ oid }) => oid));
    expect(oids(3)).toEqual([[0, 7, 11]]);
    expect(oids(2)).toEqual([[0, 7], [11]]);
    expect(databaseRuns([])).toEqual([]);
  });

  it('gives a sequence once in a run, also where it is asked for again', () => {
    const read: DatabaseRead = { oid: 3, length: 5, intervals: [{ from: 1, to: 5 }] };
    expect(databaseRuns([read, { ...read, oid: 4 }, read]).map(({ sequences }) => sequences.map(({ oid }) => oid))).toEqual([[3, 4], [3]]);
  });

  it('reads a longer sequence alone, in ranges of at most as many letters, near intervals in one', () => {
    const short: DatabaseRead = { oid: 1, length: 10, intervals: [{ from: 1, to: 10 }] };
    const long: DatabaseRead = { oid: 0, length: 100, intervals: [{ from: 3, to: 4 }, { from: 11, to: 12 }, { from: 13, to: 13 }, { from: 40, to: 64 }, { from: 65, to: 69 }] };
    const only = { sequences: [{ oid: 0, length: 100 }] };
    const part = (from: number, to: number) => ({ oid: 0, interval: { from, to } });
    expect(databaseRuns([short, long, { ...short, oid: 2 }], 10)).toEqual([
      { sequences: [{ oid: 1, length: 10 }], wanted: [{ oid: 1, interval: { from: 1, to: 10 } }] },
      // 3 to 12 are 10 letters; 13 would be the 11th.
      { ...only, range: { from: 3, to: 12 }, wanted: [part(3, 4), part(11, 12)] },
      { ...only, range: { from: 13, to: 13 }, wanted: [part(13, 13)] },
      // 25 letters: 10, 10 and 5, and the 5 letters after them.
      { ...only, range: { from: 40, to: 49 }, wanted: [part(40, 49)] },
      { ...only, range: { from: 50, to: 59 }, wanted: [part(50, 59)] },
      { ...only, range: { from: 60, to: 69 }, wanted: [part(60, 64), part(65, 69)] },
      { sequences: [{ oid: 2, length: 10 }], wanted: [{ oid: 2, interval: { from: 1, to: 10 } }] },
    ]);
  });

  it('asks for no letter outside a sequence: blastdbcmd would give the whole of it', () => {
    const runs = (from: number, to: number) => () => databaseRuns([{ oid: 2, length: 7, intervals: [{ from, to }] }]);
    expect(runs(7, 7)()).toHaveLength(1);
    for (const [from, to] of [[8, 9], [7, 8], [0, 3], [4, 3]] as const) expect(runs(from, to)).toThrow(`${from}-${to} is not within the sequence of OID 2 (7 letters)`);
  });

  it('writes an alias file for each sequence, whose OIDs count from 1, beside the files of the run', () => {
    const run: DatabaseRun = { sequences: [{ oid: 0, length: 4 }, { oid: 11, length: 9 }], wanted: [] };
    expect(databaseAliases({ name: 'mydb/nt', kind: 'nucleotide' }, run, 'sequence_')).toEqual([
      { name: 'sequence_0.nal', text: 'TITLE sequence_0\nDBLIST mydb/nt\nFIRST_OID 1\nLAST_OID 1\n' },
      { name: 'sequence_11.nal', text: 'TITLE sequence_11\nDBLIST mydb/nt\nFIRST_OID 12\nLAST_OID 12\n' },
    ]);
    const [protein] = databaseAliases({ name: 'my dbs/nr', kind: 'protein' }, run, 'sequence2_');
    expect(protein).toEqual({ name: 'sequence2_0.pal', text: 'TITLE sequence2_0\nDBLIST "my dbs/nr"\nFIRST_OID 1\nLAST_OID 1\n' });
    expect(databaseAliasPrefix([{ name: 'db/sequence_1.nin' }])).toBe('sequence_');
    expect(databaseAliasPrefix([{ name: 'sequence_nt.nin' }, { name: 'sequence2_7.nal' }])).toBe('sequence3_');
  });

  it('names the alias files, the molecule type and the range', () => {
    const run: DatabaseRun = { sequences: [{ oid: 0, length: 4 }, { oid: 11, length: 9 }], wanted: [] };
    expect(databaseLettersArgv({ kind: 'nucleotide' }, run, 'sequence_')).toEqual([
      'blastdbcmd', '-db', 'sequence_0 sequence_11', '-dbtype', 'nucl', '-entry', 'all', '-outfmt', '%o %l %s',
    ]);
    expect(databaseLettersArgv({ kind: 'protein' }, { sequences: [{ oid: 5, length: 90 }], range: { from: 11, to: 20 }, wanted: [] }, 's')).toEqual([
      'blastdbcmd', '-db', 's5', '-dbtype', 'prot', '-entry', 'all', '-range', '11-20', '-outfmt', '%o %l %s',
    ]);
  });

  it('asks for the FASTA with the letters of its longest sequence, or of the range, on one line', () => {
    expect(databaseLettersArgv({ kind: 'protein' }, { sequences: [{ oid: 0, length: 4 }, { oid: 3, length: 90 }, { oid: 11, length: 9 }], wanted: [] }, 's', 'fasta')).toEqual([
      'blastdbcmd', '-db', 's0 s3 s11', '-dbtype', 'prot', '-entry', 'all', '-outfmt', '%f', '-line_length', '90',
    ]);
    expect(databaseLettersArgv({ kind: 'protein' }, { sequences: [{ oid: 5, length: 90 }], range: { from: 11, to: 20 }, wanted: [] }, 's', 'fasta')).toEqual([
      'blastdbcmd', '-db', 's5', '-dbtype', 'prot', '-entry', 'all', '-range', '11-20', '-outfmt', '%f', '-line_length', '10',
    ]);
  });
});

describe('the letters in the output of blastdbcmd', () => {
  const whole: DatabaseRun = {
    sequences: [{ oid: 0, length: 4 }, { oid: 7, length: 6 }],
    wanted: [{ oid: 7, interval: { from: 1, to: 2 } }, { oid: 7, interval: { from: 6, to: 6 } }, { oid: 0, interval: { from: 2, to: 4 } }],
  };
  const range: DatabaseRun = {
    sequences: [{ oid: 3, length: 1000 }],
    range: { from: 101, to: 106 },
    wanted: [{ oid: 3, interval: { from: 101, to: 101 } }, { oid: 3, interval: { from: 104, to: 106 } }],
  };

  it('cuts what is wanted in its order, by the positions in the sequence', () => {
    expect(reading(whole, '0 4 ACGT\n7 6 TTGCAN\n')).toEqual(['TT', 'N', 'CGT']);
    expect(databaseOutputSize(whole)).toBe(9 + 11);
    expect(reading(range, '3 1000 ACGTTG\n')).toEqual(['A', 'TTG']);
    expect(databaseOutputSize(range)).toBe(14);
  });

  it.each([
    ['another OID', whole, '1 4 ACGT\n7 6 TTGCAN\n', 'did not give the sequence of OID 0 with its 4 letters'],
    ['another OID in a later line', whole, '0 4 ACGT\n8 6 TTGCAN\n', 'did not give the sequence of OID 7 with its 6 letters'],
    ['another length', whole, '0 4 ACGT\n7 5 TTGCA\n', 'did not give the sequence of OID 7 with its 6 letters'],
    ['the lines in another order', whole, '7 6 TTGCAN\n0 4 ACGT\n', 'did not give the sequence of OID 0'],
    ['fewer lines', whole, '0 4 ACGT\n', 'did not give the sequence of OID 7'],
    ['more lines', whole, '0 4 ACGT\n7 6 TTGCAN\n8 1 A\n', 'gave more than the sequences asked for'],
    ['fewer letters than it says', whole, '0 4 ACG\n7 6 TTGCANN\n', 'gave 3 letters, not the 4 asked for, of the sequence of OID 0'],
    ['a line without its end', whole, '0 4 ACGT\n7 6 TTGCAN', 'gave no whole line, not the 6 asked for, of the sequence of OID 7'],
    ['nothing', whole, '', 'did not give the sequence of OID 0'],
    // A range that starts after the end of a sequence of 7 letters: the whole of it.
    ['a shorter sequence whole', range, '3 7 ACGTTGA\n', 'did not give the sequence of OID 3 with its 1000 letters'],
    ['a range that the end cut', range, '3 1000 ACGTT\n', 'gave 5 letters, not the 6 asked for, of the sequence of OID 3'],
  ])('gives no letters for %s', (_, run, output, words) => {
    expect(() => reading(run, output)).toThrow(`blastdbcmd ${words}`);
    expect(() => reading(run, output)).toThrow('the database is not the one that was searched');
  });

  // As NCBI BLAST+ 2.17.0 writes them: the byte 255 in a line for a stop and for a gap, `*` and `-` in the FASTA.
  const latin1 = (text: string) => Uint8Array.from(text, (letter) => letter.charCodeAt(0));
  const LINES = '0 4 M\xff\xffK\n7 6 \xffKLVAX\n';

  it('takes a protein\'s stops and gaps from the FASTA of the same run', () => {
    expect(parts(whole, databaseLetters(whole, latin1(LINES))).map(hasStopOrGap)).toEqual([true, false, true]);
    const given = withStopsAndGaps(whole, latin1(LINES), bytes('>a one >b two\nM*-K\n>c\n*KLVAX\n'));
    expect(parts(whole, databaseLetters(whole, given)).map((part) => new TextDecoder().decode(part))).toEqual(['*K', 'X', '*-K']);
    const lines = latin1('3 1000 AC\xffTTG\n');
    expect(new TextDecoder().decode(withStopsAndGaps(range, lines, bytes('>:101-106 d\nAC-TTG\n')))).toBe('3 1000 AC-TTG\n');
  });

  it.each([
    ['another letter', '>a\nM*-R\n>c\n*KLVAX\n', 'other letters in the FASTA of the sequence of OID 0'],
    ['a letter for a stop', '>a\nM*-K\n>c\nXKLVAX\n', 'other letters in the FASTA of the sequence of OID 7'],
    ['fewer letters', '>a\nM*-\n>c\n*KLVAX\n', 'other letters in the FASTA of the sequence of OID 0'],
    ['the letters on two lines', '>a\nM*\n-K\n>c\n*KLVAX\n', 'other letters in the FASTA of the sequence of OID 0'],
    ['a line without its end', '>a\nM*-K\n>c\n*KLVAX', 'other letters in the FASTA of the sequence of OID 7'],
    ['fewer sequences', '>a\nM*-K\n', 'other letters in the FASTA of the sequence of OID 7'],
    ['more sequences', '>a\nM*-K\n>c\n*KLVAX\n>d\nK\n', 'more than the sequences asked for'],
  ])('gives no letters for %s in the FASTA', (_, fasta, words) => {
    expect(() => withStopsAndGaps(whole, latin1(LINES), bytes(fasta))).toThrow(`blastdbcmd gave ${words}: the database is not the one that was searched`);
  });

  it('gives the letters of random reads as their sequences have them', () => {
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
        return { oid, length, intervals };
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
        const output = oids.map((oid, i) => `${oid} ${sequences[oid]!.length} ${lines[i]}\n`).join('');
        expect(databaseOutputSize(run)).toBe(output.length);
        got += reading(run, output).join('');
      }
      expect(got).toBe(reads.flatMap(({ oid, intervals }) => intervals.map(({ from, to }) => sequences[oid]!.slice(from - 1, to))).join(''));
    }
    expect(ranged).toBeGreaterThan(100);
  });
});

describe('the titles in the output of blastdbcmd', () => {
  const titled = (oid: number, id: string): TitledSequence => ({ oid, length: 10, id });
  const titles = (sequences: readonly TitledSequence[], output: string) => databaseTitles(sequences, bytes(output)).map((title) => new TextDecoder().decode(title));

  it('are asked for by up to 200 sequences together, in a line for each definition line, without letters', () => {
    const sequences = Array.from({ length: 401 }, (_, oid) => titled(oid, `s${oid}`));
    const runs = titleRuns(sequences);
    expect(runs.map(({ run }) => [run.sequences.length, run.sequences[0], run.wanted, run.range])).toEqual([[200, { oid: 0, length: 10 }, [], undefined], [200, { oid: 200, length: 10 }, [], undefined], [1, { oid: 400, length: 10 }, [], undefined]]);
    expect(runs.flatMap((each) => each.sequences)).toEqual(sequences);
    expect(titleRuns([])).toEqual([]);
    expect(databaseLettersArgv({ kind: 'nucleotide' }, titleRuns(sequences.slice(3, 5))[0]!.run, 'sequence_', 'titles')).toEqual(
      ['blastdbcmd', '-db', 'sequence_3 sequence_4', '-dbtype', 'nucl', '-entry', 'all', '-outfmt', '%o %a %t'],
    );
  });

  it('are those of the definition line whose ID the results show, else of the first one', () => {
    const output = '3 AAB1.1 first  of three\n3 pir||A12345 second\n3 1ABC_A third\n40 CAA2.1 only one\n';
    expect(titles([titled(3, '1ABC_A'), titled(40, 'CAA2.1')], output)).toEqual(['third', 'only one']);
    // A PIR one has another form in the results.
    expect(titles([titled(3, 'A12345'), titled(40, 'CAA2.1')], output)).toEqual(['second', 'only one']);
    expect(titles([titled(3, 'B1.1'), titled(40, '')], output)).toEqual(['first  of three', 'only one']);
  });

  it('have no ID of a database without IDs, and nothing for a definition line without a title', () => {
    const output = '0 BL_ORD_ID:0 chr1 Homo sapiens\n1 BL_ORD_ID:1 chr1\n2 BL_ORD_ID:2 chr10 long arm\n3 AAB1.1 N/A\n4 AAB2.1 AAB2.1 repeated\n';
    expect(titles([titled(0, 'chr1'), titled(1, 'chr1'), titled(2, 'chr1'), titled(3, 'AAB1.1'), titled(4, 'AAB2.1')], output)).toEqual(['Homo sapiens', '', 'chr10 long arm', '', 'AAB2.1 repeated']);
  });

  it('keep the bytes of the database, whatever their encoding', () => {
    const output = Uint8Array.from([...bytes('0 AAB1.1 M'), 0xfc, ...bytes('ller\n')]);
    expect(databaseTitles([titled(0, 'AAB1.1')], output)).toEqual([Uint8Array.from([0x4d, 0xfc, ...bytes('ller')])]);
  });

  it.each([
    ['of another sequence', '1 AAB1.1 a title\n', 'OID 0'],
    ['of a longer OID', '01 AAB1.1 a title\n', 'OID 0'],
    ['of the first sequence only', '0 AAB1.1 a title\n', 'OID 7'],
    ['none', '', 'OID 0'],
    ['without its end', '0 AAB1.1 a title\n7 AAB2.1 b', 'OID 7'],
    ['without a title', '0 AAB1.1\n7 AAB2.1 b\n', 'OID 0'],
  ])('are refused where a line is not of the sequence asked for: %s', (_, output, named) => {
    expect(() => titles([titled(0, 'AAB1.1'), titled(7, 'AAB2.1')], output)).toThrow(`blastdbcmd did not give the title of the sequence of ${named}: the database is not the one that was searched`);
  });

  it('are refused where there are more lines than sequences', () => {
    expect(() => titles([titled(0, 'AAB1.1')], '0 AAB1.1 a\n8 AAB3.1 c\n')).toThrow('blastdbcmd gave more than the sequences asked for: the database is not the one that was searched');
  });
});
