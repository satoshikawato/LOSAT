// What is asked of blastdbcmd for one run of a database's sequences, and what is made of its answers and refusals
// (application/database-reading.ts).
import { describe, expect, it } from 'vitest';
import { BlastdbcmdRefusal, readDatabaseRun, type DatabaseOutput } from '../../src/application/database-reading';
import { databaseRuns, type DatabaseForm, type DatabaseRun } from '../../src/domain/database-letters';

/** A sequence of a database: its letters, and its definition lines, `[accession, title]`. */
interface Entry {
  readonly letters: string;
  readonly lines: ReadonlyArray<readonly [string, string]>;
  /** The line before its letters in `%f -ctrl_a`, where another one than that of its definition lines with `^A` between them; null for no line. */
  readonly definition?: string | null;
}
type Database = Readonly<Record<number, Entry>>;

/** A stand-in for blastdbcmd on `database`: `refuses` says which forms it refuses for which sequences. Its answers are latin1. */
function standIn(database: Database, refuses: (form: DatabaseForm, oids: readonly number[]) => string | undefined = () => undefined) {
  const asked: string[] = [];
  const output: DatabaseOutput = async (run, form) => {
    const oids = run.sequences.map(({ oid }) => oid);
    const { range } = run;
    asked.push(`${form} ${oids.join(' ')}`);
    const words = refuses(form, oids);
    if (words !== undefined) throw new BlastdbcmdRefusal(words);
    const text = run.sequences.map(({ oid, id }) => {
      const { letters, lines, definition } = database[oid]!;
      const cut = range === undefined ? letters : letters.slice(range.from - 1, range.to);
      const written = definition === undefined ? lines.map(([id, title]) => `${id} ${title}`).join('\x01') : definition;
      switch (form) {
        case 'length': return `${oid} ${letters.length}\n`;
        case 'lines': return `${oid} ${letters.length} ${cut.replace(/[*-]/g, '\xff')}\n`;
        case 'fasta': return `${written === null ? '' : `>${written}\n`}${cut}\n`;
        case 'longIds': return `>gb|${lines[0]![0]}| other title\n${cut}\n`;
        case 'titles': return lines.map(([id, title]) => `${oid} ${id} ${title === '' ? 'N/A' : title}\n`).join('');
        case 'bareTitles': return lines.map(([, title]) => `${oid} ${title === '' ? 'N/A' : title}\n`).join('');
        case 'shownTitle': {
          const title = lines.find(([own]) => own === id)![1];
          return `${oid} ${title === '' ? 'N/A' : title}\n`;
        }
      }
    }).join('');
    return Uint8Array.from(text, (letter) => letter.charCodeAt(0));
  };
  return { asked, output };
}

/** A run of the whole of some sequences, each with the ID of one of its definition lines (`shown`, the first). */
const whole = (database: Database, oids = Object.keys(database).map(Number), shown: Readonly<Record<number, number>> = {}): DatabaseRun => ({
  sequences: oids.map((oid) => ({ oid, length: database[oid]!.letters.length, id: database[oid]!.lines[shown[oid] ?? 0]![0] })),
  wanted: oids.map((oid) => ({ oid, interval: { from: 1, to: database[oid]!.letters.length } })),
});

/** `listed`: the search's list restricted the database (`RunRecord.databaseListApplied`). */
async function read(run: DatabaseRun, output: DatabaseOutput, checkOpen = (): void => undefined, listed = false) {
  const { letters, titles } = await readDatabaseRun(run, output, checkOpen, listed);
  const text = (bytes: Uint8Array): string => new TextDecoder('latin1').decode(bytes);
  return { letters: text(letters), titles: Object.fromEntries([...titles].map(([oid, title]) => [oid, text(title)])) };
}

const plain = (oid: number): Entry => ({ letters: `MKV${'ACDEFGHIKL'[oid % 10]}`, lines: [[`P${oid}.1`, `title ${oid}`]] });
const many = (count: number): Database => Object.fromEntries(Array.from({ length: count }, (_, oid) => [oid, plain(oid)]));

describe('the reading of a run of a database\'s sequences', () => {
  it('asks for the FASTA, then for the titles', async () => {
    const database = many(3);
    const { asked, output } = standIn(database);
    expect(await read(whole(database), output)).toEqual({ letters: 'MKVAMKVCMKVD', titles: { 0: 'title 0', 1: 'title 1', 2: 'title 2' } });
    expect(asked).toEqual(['fasta 0 1 2', 'titles 0 1 2']);
  });

  it('takes each title from the definition line with the ID that the results show', async () => {
    const database: Database = {
      0: plain(0),
      1: { letters: 'M*', lines: [['A1.1', 'one'], ['B1.1', 'two']] },
      2: { letters: 'M-', lines: [['locH', 'human'], ['locM', 'mouse']], definition: 'locH human >lcl|locM mouse' },
      3: plain(3),
      4: { letters: 'MM', lines: [['C1.1', 'x >sp|bad y']], definition: 'C1.1 x\x01BAD y' },
      5: { letters: 'MC', lines: [['D1.1', ''], ['E1.1', 'ten']], definition: 'D1.1 >gb|E1.1| ten' },
    };
    const { asked, output } = standIn(database);
    const letters = 'MKVAM*M-MKVEMMMC';
    expect(await read(whole(database), output)).toEqual({ letters, titles: { 0: 'title 0', 1: 'one', 2: 'human', 3: 'title 3', 4: 'x >sp|bad y', 5: '' } });
    expect(asked.splice(0)).toEqual(['fasta 0 1 2 3 4 5', 'titles 0 1 2 3 4 5']);
    expect((await read(whole(database, undefined, { 1: 1, 2: 1, 5: 1 }), output)).titles).toEqual({ 0: 'title 0', 1: 'two', 2: 'mouse', 3: 'title 3', 4: 'x >sp|bad y', 5: 'ten' });
  });

  it('asks for the length first where it reads a range', async () => {
    const database: Database = { 7: { letters: 'MKVLAA*-', lines: [['A1.1', 'one'], ['B1.1', 'two']], definition: 'A1.1:3-8 one\x01B1.1 two' } };
    const run: DatabaseRun = { ...whole(database), range: { from: 3, to: 8 }, wanted: [{ oid: 7, interval: { from: 3, to: 4 } }, { oid: 7, interval: { from: 7, to: 8 } }] };
    const { asked, output } = standIn(database);
    expect(await read(run, output)).toEqual({ letters: 'VL*-', titles: { 7: 'one' } });
    expect(asked.splice(0)).toEqual(['length 7', 'fasta 7', 'titles 7']);
    await expect(read({ ...run, sequences: [{ oid: 7, length: 9, id: 'A1.1' }] }, output)).rejects.toThrow('blastdbcmd gave another length of the sequence: the database is not the one that was searched');
    expect(asked.splice(0)).toEqual(['length 7']);
    // Refused, the range is read from the other forms.
    const refusing = standIn(database, (form) => (form === 'fasta' ? 'no' : undefined));
    expect(await read(run, refusing.output)).toEqual({ letters: 'VL*-', titles: { 7: 'one' } });
    expect(refusing.asked).toEqual(['length 7', 'fasta 7', 'lines 7', 'longIds 7', 'titles 7']);
  });

  it('asks for the titles of a sequence read by ranges with its first range only, also where the FASTA is refused', async () => {
    const database: Database = { 7: { letters: 'MKVLAA*-', lines: [['A1.1', 'one'], ['B1.1', 'two']] } };
    const runs = databaseRuns([{ oid: 7, length: 8, id: 'B1.1', intervals: [{ from: 1, to: 8 }] }], 3);
    expect(runs.map(({ range }) => range)).toEqual([{ from: 1, to: 3 }, { from: 4, to: 6 }, { from: 7, to: 8 }]);
    for (const refuses of [() => undefined, (form: DatabaseForm) => (form === 'fasta' ? 'no' : undefined)]) {
      const { asked, output } = standIn(database, refuses);
      const given = [];
      for (const run of runs) given.push(await read(run, output));
      // One %t for the 3 ranges, not one for each.
      expect(asked.filter((each) => each.startsWith('titles'))).toEqual(['titles 7']);
      expect(given).toEqual([{ letters: 'MKV', titles: { 7: 'two' } }, { letters: 'LAA', titles: {} }, { letters: '*-', titles: {} }]);
    }
  });

  it('gives the letters and the titles of every sequence where the FASTA is refused for one of them', async () => {
    const database: Database = { ...many(3), 3: { letters: 'M*K-', lines: [['A1.1', 'x >gb|A|B|C|D y']] }, 4: plain(4) };
    const { asked, output } = standIn(database, (form, oids) => (form === 'fasta' && oids.includes(3) ? 'Error: a Seq-id in a title' : undefined));
    expect(await read(whole(database), output)).toEqual({ letters: 'MKVAMKVCMKVDM*K-MKVF', titles: { 0: 'title 0', 1: 'title 1', 2: 'title 2', 3: 'x >gb|A|B|C|D y', 4: 'title 4' } });
    // Only a sequence with a stop or a gap needs its FASTA.
    expect(asked).toEqual(['fasta 0 1 2 3 4', 'lines 0 1 2 3 4', 'longIds 3', 'titles 0 1 2 3 4']);
  });

  it('gives those of a sequence whose first definition line has no ID, and whose accessions are refused', async () => {
    const database: Database = { ...many(5), 5: { letters: 'MA', lines: [['', 'no ID'], ['B1.1', 'second']], definition: null } };
    const { asked, output } = standIn(database, (form, oids) => (form === 'titles' && oids.includes(5) ? 'NULL pointer' : undefined));
    const run = whole(database, undefined, { 5: 1 });
    expect(await read(run, output)).toEqual({ letters: 'MKVAMKVCMKVDMKVEMKVFMA', titles: { 0: 'title 0', 1: 'title 1', 2: 'title 2', 3: 'title 3', 4: 'title 4', 5: 'no ID' } });
    expect(asked).toEqual(['fasta 0 1 2 3 4 5', 'lines 0 1 2 3 4 5', 'titles 0 1 2 3 4 5', 'titles 0 1 2', 'titles 3 4 5', 'titles 3', 'titles 4 5', 'titles 4', 'titles 5', 'bareTitles 5']);
    // Where the search's list restricted the database, NCBI shows the title of the line with the ID that the results show, the
    // first line that the list keeps (a line without an ID is never kept).
    const listed = standIn(database, (form, oids) => (form === 'titles' && oids.includes(5) ? 'NULL pointer' : undefined));
    expect((await read(run, listed.output, undefined, true)).titles[5]).toBe('second');
    expect(listed.asked.slice(-2)).toEqual(['titles 5', 'shownTitle 5']);
  });

  it('gives the title of the line with the ID, not the FASTA\'s, which joins to it a later line without an ID', async () => {
    // blastdbcmd's FASTA writes the second line, which has no ID, after the first one's title, and refuses the accessions of
    // the sequence; NCBI shows the first line's title with or without a list.
    const database: Database = { ...many(2), 7: { letters: 'MA', lines: [['A7.1', 't0'], ['', 't1']], definition: 'A7.1 t0 t1' } };
    for (const listed of [false, true]) {
      const { asked, output } = standIn(database, (form, oids) => (form === 'titles' && oids.includes(7) ? 'NULL pointer' : undefined));
      expect(await read(whole(database), output, undefined, listed)).toEqual({ letters: 'MKVAMKVCMA', titles: { 0: 'title 0', 1: 'title 1', 7: 't0' } });
      expect(asked).toEqual(['fasta 0 1 7', 'titles 0 1 7', 'titles 0', 'titles 1 7', 'titles 1', 'titles 7', `${listed ? 'shownTitle' : 'bareTitles'} 7`]);
    }
  });

  it('reads two sequences with one whole ID apart, which blastdbcmd refuses together', async () => {
    const database: Database = Object.fromEntries([1, 2, 3].map((oid) => [oid, { letters: `M*${oid}-`, lines: [['A1.1', `title ${oid}`]] }]));
    const { asked, output } = standIn(database, (form, oids) => (form === 'fasta' || (form === 'longIds' && oids.length > 1) ? `no ${form}` : undefined));
    expect(await read(whole(database), output)).toEqual({ letters: 'M*1-M*2-M*3-', titles: { 1: 'title 1', 2: 'title 2', 3: 'title 3' } });
    expect(asked).toEqual(['fasta 1 2 3', 'lines 1 2 3', 'longIds 1 2 3', 'longIds 1', 'longIds 2 3', 'longIds 2', 'longIds 3', 'titles 1 2 3']);
  });

  it('ends with the words of blastdbcmd where it refuses the letters, or a sequence alone', async () => {
    const database: Database = { ...many(2), 2: { letters: 'M*', lines: [['A1.1', 'one']] } };
    const of = (...refused: readonly DatabaseForm[]) => read(whole(database), standIn(database, (form) => (refused.includes(form) ? `no ${form}` : undefined)).output);
    await expect(of('fasta', 'lines')).rejects.toThrow('no lines');
    await expect(of('fasta', 'longIds')).rejects.toThrow('no longIds');
    await expect(of('fasta', 'titles', 'bareTitles')).rejects.toThrow('no bareTitles');
    const listed = standIn(database, (form) => (form === 'titles' || form === 'shownTitle' ? `no ${form}` : undefined));
    await expect(read(whole(database), listed.output, undefined, true)).rejects.toThrow('no shownTitle');
  });

  it('asks nothing more after another error than a refusal', async () => {
    const database: Database = { 0: { letters: 'M*', lines: [['A1.1', 'one'], ['B1.1', 'two']] }, 1: plain(1) };
    for (const [ends, refused, steps] of [['fasta', '', 1], ['lines', 'fasta', 2], ['longIds', 'fasta', 3], ['titles', '', 2]] as const) {
      const { asked, output } = standIn(database, (form) => (form === refused ? 'no' : undefined));
      const failing: DatabaseOutput = async (run, form) => {
        const given = await output(run, form);
        if (form === ends) throw new Error(`the worker ended in ${form}`);
        return given;
      };
      await expect(read(whole(database), failing)).rejects.toThrow(`the worker ended in ${ends}`);
      expect(asked).toHaveLength(steps);
    }
  });

  it('begins no other blastdbcmd once its turn has ended', async () => {
    const database: Database = { 0: { letters: 'M*', lines: [['A1.1', 'one'], ['B1.1', 'two']] }, 1: { letters: 'M-', lines: [['C1.1', 'three']] } };
    // Every form is asked for in this order: the refused ones for both sequences, then for each.
    const refuses = (form: DatabaseForm, oids: readonly number[]) => (form === 'fasta' || ((form === 'longIds' || form === 'titles') && oids.length > 1) || (form === 'titles' && oids[0] === 1) ? 'no' : undefined);
    const all = ['fasta 0 1', 'lines 0 1', 'longIds 0 1', 'longIds 0', 'longIds 1', 'titles 0 1', 'titles 0', 'titles 1', 'bareTitles 1'];
    for (let steps = 0; steps <= all.length; steps++) {
      const { asked, output } = standIn(database, refuses);
      const reading = read(whole(database), output, () => {
        if (asked.length === steps) throw new Error('not wanted');
      });
      if (steps < all.length) await expect(reading).rejects.toThrow('not wanted');
      else expect(await reading).toEqual({ letters: 'M*M-', titles: { 0: 'one', 1: 'three' } });
      expect(asked).toEqual(all.slice(0, steps));
    }
  });
});
