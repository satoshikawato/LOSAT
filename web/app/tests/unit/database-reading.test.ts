// What is asked of blastdbcmd for one run of a database's sequences, and what is made of its answers and refusals
// (application/database-reading.ts).
import { describe, expect, it } from 'vitest';
import { BlastdbcmdRefusal, BlastdbcmdTooLarge, readDatabaseRun, readDatabaseRuns, type DatabaseOutput } from '../../src/application/database-reading';
import { databaseRuns, type DatabaseForm, type DatabaseRun } from '../../src/domain/database-letters';
import type { RecordTitle } from '../../src/domain/extraction';

/** A sequence of a database: its letters, and its definition lines, `[accession, title]`. */
interface Entry {
  readonly letters: string;
  readonly lines: ReadonlyArray<readonly [string, string]>;
  /** The line before its letters in `%f -ctrl_a`, where another one than that of its definition lines with `^A` between them; null for no line. */
  readonly definition?: string | null;
}
type Database = Readonly<Record<number, Entry>>;

/** Whether a sequence's results show it as `shown` (saccver) for its line's ID `own`: a PIR one as `A12345` for `pir||A12345`. */
const isShownAs = (own: string, shown: string): boolean => own !== '' && (own === shown || own.endsWith(`|${shown}`));

/**
 * A stand-in for blastdbcmd on `database`: `refuses` says which forms it refuses for which sequences. As LOSAT's, it refuses
 * the accessions of a sequence with a definition line without an ID (`titles`, `titlesByIds`, `linesTitles`), and the IDs
 * of a database without IDs of its own (`BL_ORD_ID:`), or one that it does not find (`titlesByIds`). Its answers are latin1.
 */
function standIn(database: Database, refuses: (form: DatabaseForm, oids: readonly number[]) => string | undefined = () => undefined) {
  const asked: string[] = [];
  const output: DatabaseOutput = async (run, form) => {
    const oids = run.sequences.map(({ oid }) => oid);
    const { range } = run;
    asked.push(`${form} ${oids.join(' ')}`);
    const words = refuses(form, oids);
    if (words !== undefined) throw new BlastdbcmdRefusal(words);
    if (form === 'titlesByIds') {
      if (Object.values(database).some(({ lines }) => lines.some(([own]) => own.startsWith('BL_ORD_ID:')))) throw new BlastdbcmdRefusal('Error: [blastdbcmd] DB contains no accession info.');
      // Each sequence with a line of the ID, by ascending OID, for each ID in turn.
      const found = run.sequences.map(({ id }) => Object.keys(database).map(Number).filter((oid) => database[oid]!.lines.some(([own]) => isShownAs(own, id))));
      const missing = run.sequences.find((_, k) => found[k]!.length === 0);
      if (missing !== undefined) throw new BlastdbcmdRefusal(`Error: [blastdbcmd] Skipped ${missing.id}`);
      if (found.flat().some((oid) => database[oid]!.lines.some(([own]) => own === ''))) throw new BlastdbcmdRefusal('NULL pointer');
      const text = found.flat().map((oid) => database[oid]!.lines.map(([own, title]) => `${oid} ${own} ${title === '' ? 'N/A' : title}\n`).join('')).join('');
      return Uint8Array.from(text, (letter) => letter.charCodeAt(0));
    }
    if ((form === 'titles' || form === 'linesTitles') && oids.some((oid) => database[oid]!.lines.some(([own]) => own === ''))) throw new BlastdbcmdRefusal('NULL pointer');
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
        case 'linesTitles': return lines.map(([id, title]) => `${oid} ${letters.length} ${id} ${title === '' ? 'N/A' : title} ${cut.replace(/[*-]/g, '\xff')}\n`).join('');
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
  return { letters: text(letters), titles: Object.fromEntries([...titles].map(([oid, title]) => [oid, titleText(title)])) };
}

/** A title as text: what follows the ID, or `{ alone }`, the definition line of a sequence of a database without IDs of its own. */
function titleText(title: RecordTitle): string | { readonly alone: string } {
  const text = (bytes: Uint8Array): string => new TextDecoder('latin1').decode(bytes);
  return title instanceof Uint8Array ? text(title) : { alone: text(title.alone) };
}

const plain = (oid: number): Entry => ({ letters: `MKV${'ACDEFGHIKL'[oid % 10]}`, lines: [[`P${oid}.1`, `title ${oid}`]] });
const many = (count: number): Database => Object.fromEntries(Array.from({ length: count }, (_, oid) => [oid, plain(oid)]));

describe('the reading of a run of a database\'s sequences', () => {
  it('asks for the FASTA, then for the titles', async () => {
    const database = many(3);
    const { asked, output } = standIn(database);
    expect(await read(whole(database), output)).toEqual({ letters: 'MKVAMKVCMKVD', titles: { 0: ' title 0', 1: ' title 1', 2: ' title 2' } });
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
    expect(await read(whole(database), output)).toEqual({ letters, titles: { 0: ' title 0', 1: ' one', 2: ' human', 3: ' title 3', 4: ' x >sp|bad y', 5: ' ' } });
    expect(asked.splice(0)).toEqual(['fasta 0 1 2 3 4 5', 'titles 0 1 2 3 4 5']);
    expect((await read(whole(database, undefined, { 1: 1, 2: 1, 5: 1 }), output)).titles).toEqual({ 0: ' title 0', 1: ' two', 2: ' mouse', 3: ' title 3', 4: ' x >sp|bad y', 5: ' ten' });
  });

  it('asks for the length first where it reads a range', async () => {
    const database: Database = { 7: { letters: 'MKVLAA*-', lines: [['A1.1', 'one'], ['B1.1', 'two']], definition: 'A1.1:3-8 one\x01B1.1 two' } };
    const run: DatabaseRun = { ...whole(database), range: { from: 3, to: 8 }, wanted: [{ oid: 7, interval: { from: 3, to: 4 } }, { oid: 7, interval: { from: 7, to: 8 } }] };
    const { asked, output } = standIn(database);
    expect(await read(run, output)).toEqual({ letters: 'VL*-', titles: { 7: ' one' } });
    expect(asked.splice(0)).toEqual(['length 7', 'fasta 7', 'titles 7']);
    await expect(read({ ...run, sequences: [{ oid: 7, length: 9, id: 'A1.1' }] }, output)).rejects.toThrow('blastdbcmd gave another length of the sequence: the database is not the one that was searched');
    expect(asked.splice(0)).toEqual(['length 7']);
    // Refused, the range is read from the other forms.
    const refusing = standIn(database, (form) => (form === 'fasta' ? 'no' : undefined));
    expect(await read(run, refusing.output)).toEqual({ letters: 'VL*-', titles: { 7: ' one' } });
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
      expect(given).toEqual([{ letters: 'MKV', titles: { 7: ' two' } }, { letters: 'LAA', titles: {} }, { letters: '*-', titles: {} }]);
    }
  });

  it('gives the letters and the titles of every sequence where the FASTA is refused for one of them', async () => {
    const database: Database = { ...many(3), 3: { letters: 'M*K-', lines: [['A1.1', 'x >gb|A|B|C|D y']] }, 4: plain(4) };
    const { asked, output } = standIn(database, (form, oids) => (form === 'fasta' && oids.includes(3) ? 'Error: a Seq-id in a title' : undefined));
    expect(await read(whole(database), output)).toEqual({ letters: 'MKVAMKVCMKVDM*K-MKVF', titles: { 0: ' title 0', 1: ' title 1', 2: ' title 2', 3: ' x >gb|A|B|C|D y', 4: ' title 4' } });
    // Only a sequence with a stop or a gap needs its FASTA.
    expect(asked).toEqual(['fasta 0 1 2 3 4', 'lines 0 1 2 3 4', 'longIds 3', 'titles 0 1 2 3 4']);
  });

  it('gives those of a sequence whose first definition line has no ID, and whose accessions are refused', async () => {
    const database: Database = { ...many(5), 5: { letters: 'MA', lines: [['', 'no ID'], ['B1.1', 'second']], definition: null } };
    const { asked, output } = standIn(database, (form, oids) => (form === 'titles' && oids.includes(5) ? 'NULL pointer' : undefined));
    const run = whole(database, undefined, { 5: 1 });
    expect(await read(run, output)).toEqual({ letters: 'MKVAMKVCMKVDMKVEMKVFMA', titles: { 0: ' title 0', 1: ' title 1', 2: ' title 2', 3: ' title 3', 4: ' title 4', 5: ' no ID' } });
    expect(asked).toEqual(['fasta 0 1 2 3 4 5', 'lines 0 1 2 3 4 5', 'titles 0 1 2 3 4 5', 'titles 0 1 2', 'titles 3 4 5', 'titles 3', 'titles 4 5', 'titles 4', 'titles 5', 'bareTitles 5']);
    // Where the search's list restricted the database, NCBI shows the title of the line with the ID that the results show, the
    // first line that the list keeps (a line without an ID is never kept).
    const listed = standIn(database, (form, oids) => (form === 'titles' && oids.includes(5) ? 'NULL pointer' : undefined));
    expect((await read(run, listed.output, undefined, true)).titles[5]).toBe(' second');
    expect(listed.asked.slice(-2)).toEqual(['titles 5', 'shownTitle 5']);
  });

  it('gives the title of the line with the ID, not the FASTA\'s, which joins to it a later line without an ID', async () => {
    // blastdbcmd's FASTA writes the second line, which has no ID, after the first one's title, and refuses the accessions of
    // the sequence; NCBI shows the first line's title with or without a list.
    const database: Database = { ...many(2), 7: { letters: 'MA', lines: [['A7.1', 't0'], ['', 't1']], definition: 'A7.1 t0 t1' } };
    for (const listed of [false, true]) {
      const { asked, output } = standIn(database, (form, oids) => (form === 'titles' && oids.includes(7) ? 'NULL pointer' : undefined));
      expect(await read(whole(database), output, undefined, listed)).toEqual({ letters: 'MKVAMKVCMA', titles: { 0: ' title 0', 1: ' title 1', 7: ' t0' } });
      expect(asked).toEqual(['fasta 0 1 7', 'titles 0 1 7', 'titles 0', 'titles 1 7', 'titles 1', 'titles 7', `${listed ? 'shownTitle' : 'bareTitles'} 7`]);
    }
  });

  it('reads two sequences with one whole ID apart, which blastdbcmd refuses together', async () => {
    const database: Database = Object.fromEntries([1, 2, 3].map((oid) => [oid, { letters: `M*${oid}-`, lines: [['A1.1', `title ${oid}`]] }]));
    const { asked, output } = standIn(database, (form, oids) => (form === 'fasta' || (form === 'longIds' && oids.length > 1) ? `no ${form}` : undefined));
    expect(await read(whole(database), output)).toEqual({ letters: 'M*1-M*2-M*3-', titles: { 1: ' title 1', 2: ' title 2', 3: ' title 3' } });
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
      else expect(await reading).toEqual({ letters: 'M*M-', titles: { 0: ' one', 1: ' three' } });
      expect(asked).toEqual(all.slice(0, steps));
    }
  });
});

/** The runs of the whole of some sequences of `database` (`databaseRuns`), at most `together` a run, each with the ID of one of its lines (`shown`, the first). */
const runsOf = (database: Database, together: number, oids = Object.keys(database).map(Number), shown: Readonly<Record<number, number>> = {}): readonly DatabaseRun[] =>
  databaseRuns(
    oids.map((oid) => ({ oid, length: database[oid]!.letters.length, id: database[oid]!.lines[shown[oid] ?? 0]![0], intervals: [{ from: 1, to: database[oid]!.letters.length }] })),
    1 << 20,
    together,
  );

/** What `readDatabaseRuns` gives of each run, in their order; of a database with a file of IDs unless `ownIds` is false. */
async function readAll(runs: readonly DatabaseRun[], output: DatabaseOutput, checkOpen = (): void => undefined, listed = false, ownIds = true) {
  const text = (bytes: Uint8Array): string => new TextDecoder('latin1').decode(bytes);
  const given: Array<{ readonly letters: string; readonly titles: Readonly<Record<number, ReturnType<typeof titleText>>> }> = [];
  for await (const { letters, titles } of readDatabaseRuns(runs, output, checkOpen, listed, ownIds)) {
    given.push({ letters: text(letters), titles: Object.fromEntries([...titles].map(([oid, title]) => [oid, titleText(title)])) });
  }
  return given;
}

/** The titles of all the runs together. */
const allTitles = (given: Awaited<ReturnType<typeof readAll>>) => Object.assign({}, ...given.map(({ titles }) => titles)) as Readonly<Record<number, string>>;

describe('the reading of the runs of a database\'s sequences together', () => {
  it('asks for the titles of the sequences of all the runs once, by the IDs that the results show, then for the FASTA of each run', async () => {
    const database = many(5);
    const { asked, output } = standIn(database);
    expect(await readAll(runsOf(database, 2), output)).toEqual([
      { letters: 'MKVAMKVC', titles: { 0: ' title 0', 1: ' title 1' } },
      { letters: 'MKVDMKVE', titles: { 2: ' title 2', 3: ' title 3' } },
      { letters: 'MKVF', titles: { 4: ' title 4' } },
    ]);
    // One run for the titles of the 3 runs of letters, which opens no alias file (domain/database-letters.ts, `titlesByIds`).
    expect(asked).toEqual(['titlesByIds 0 1 2 3 4', 'fasta 0 1', 'fasta 2 3', 'fasta 4']);
    // A sequence asked for in two runs is asked once for its titles.
    const twice = standIn(database);
    await readAll([...runsOf(database, 2, [3, 1]), ...runsOf(database, 2, [1])], twice.output);
    expect(twice.asked).toEqual(['titlesByIds 1 3', 'fasta 1 3', 'fasta 1']);
  });

  it('gives the titles that the runs read apart give: of the line with the ID that the results show, "N/A" by the FASTA', async () => {
    const database: Database = {
      0: plain(0),
      1: { letters: 'M*', lines: [['A1.1', 'one'], ['B1.1', 'two']] },
      2: { letters: 'M-', lines: [['locH', 'human'], ['locM', 'mouse']], definition: 'locH human >lcl|locM mouse' },
      3: plain(3),
      4: { letters: 'MM', lines: [['C1.1', 'x >sp|bad y']], definition: 'C1.1 x\x01BAD y' },
      5: { letters: 'MC', lines: [['D1.1', ''], ['E1.1', 'ten']], definition: 'D1.1 >gb|E1.1| ten' },
      6: { letters: 'MD', lines: [['F1.1', ''], ['G1.1', '']], definition: 'F1.1 N/A\x01G1.1' },
    };
    for (const shown of [{}, { 1: 1, 2: 1, 5: 1, 6: 1 }]) {
      const apart = standIn(database);
      const expected = (await read(whole(database, undefined, shown), apart.output)).titles;
      const { asked, output } = standIn(database);
      expect(allTitles(await readAll(runsOf(database, 4, undefined, shown), output))).toEqual(expected);
      expect(asked).toEqual(['titlesByIds 0 1 2 3 4 5 6', 'fasta 0 1 2 3', 'fasta 4 5 6']);
    }
    expect(allTitles(await readAll(runsOf(database, 4), standIn(database).output))).toMatchObject({ 5: ' ', 6: ' N/A' });
  });

  it('asks for the titles of a sequence read by ranges with its first range only', async () => {
    const database: Database = { 1: plain(1), 7: { letters: 'MKVLAA*-', lines: [['A1.1', 'one'], ['B1.1', 'two']] } };
    const runs = databaseRuns([{ oid: 7, length: 8, id: 'B1.1', intervals: [{ from: 1, to: 8 }] }, { oid: 1, length: 4, id: 'P1.1', intervals: [{ from: 2, to: 3 }] }], 3);
    for (const refuses of [() => undefined, (form: DatabaseForm) => (form === 'fasta' ? 'no' : undefined)]) {
      const { asked, output } = standIn(database, refuses);
      expect(await readAll(runs, output)).toEqual([
        { letters: 'MKV', titles: { 7: ' two' } },
        { letters: 'LAA', titles: {} },
        { letters: '*-', titles: {} },
        { letters: 'KV', titles: { 1: ' title 1' } },
      ]);
      expect(asked.filter((each) => /itles/.test(each))).toEqual(['titlesByIds 1 7']);
    }
  });

  it('reads the letters and the titles of each run in one blastdbcmd where the database has no IDs of its own, also by ranges', async () => {
    const database: Database = Object.fromEntries([0, 1, 2].map((oid) => [oid, { letters: `MKV${oid}`, lines: [[`BL_ORD_ID:${oid}`, oid === 2 ? 'c2' : `c${oid} title ${oid}`]] }]));
    // The results show the first word of the title as the ID; each title is the line as the database keeps it, the ID that
    // the results show taken from it by no one here (`>c2`: blastdbcmd -entry writes `>` and the line).
    const runs = databaseRuns([0, 1, 2].map((oid) => ({ oid, length: 4, id: `c${oid}`, intervals: [{ from: 1, to: 4 }] })), 1 << 20, 2);
    const expected = [
      { letters: 'MKV0MKV1', titles: { 0: { alone: 'c0 title 0' }, 1: { alone: 'c1 title 1' } } },
      { letters: 'MKV2', titles: { 2: { alone: 'c2' } } },
    ];
    // Without a file of IDs (made without -parse_seqids), no run asks for the titles by IDs, which blastdbcmd refuses with a
    // line for each: one run for the letters and titles of each, as many as for the letters alone.
    const { asked, output } = standIn(database);
    expect(await readAll(runs, output, undefined, false, false)).toEqual(expected);
    expect(asked).toEqual(['linesTitles 0 1', 'linesTitles 2']);
    // With one (another database's in the run's directory), after the refused titles.
    const refused = standIn(database);
    expect(await readAll(runs, refused.output)).toEqual(expected);
    expect(refused.asked).toEqual(['titlesByIds 0 1 2', 'linesTitles 0 1', 'linesTitles 2']);
    const long: Database = { 7: { letters: 'MKVLAACD', lines: [['BL_ORD_ID:7', 'c7 long one']] } };
    const ranges = standIn(long);
    expect(await readAll(databaseRuns([{ oid: 7, length: 8, id: 'c7', intervals: [{ from: 2, to: 8 }] }], 3), ranges.output, undefined, false, false)).toEqual([
      { letters: 'KVL', titles: { 7: { alone: 'c7 long one' } } },
      { letters: 'AAC', titles: {} },
      { letters: 'D', titles: {} },
    ]);
    // The whole length is on each line, so no run asks for it.
    expect(ranges.asked).toEqual(['linesTitles 7', 'linesTitles 7', 'linesTitles 7']);
  });

  it('gives the titles of a database with IDs that has no file of them as by its IDs: of the line with the ID that the results show', async () => {
    // A volume whose files of IDs were not chosen (blastdbcmd may still find its accessions in a version 5 LMDB file).
    const database: Database = {
      0: plain(0),
      1: { letters: 'M*', lines: [['A1.1', 'one'], ['B1.1', 'two']] },
      2: { letters: 'MA', lines: [['C1.1', ''], ['D1.1', 'x']], definition: 'C1.1 N/A\x01D1.1 x' },
      3: { letters: 'MC', lines: [['E1.1', '']] },
    };
    for (const shown of [{}, { 1: 1, 2: 1 }]) {
      const byIds = standIn(database);
      const expected = allTitles(await readAll(runsOf(database, 2, undefined, shown), byIds.output));
      const { asked, output } = standIn(database);
      expect(allTitles(await readAll(runsOf(database, 2, undefined, shown), output, undefined, false, false))).toEqual(expected);
      expect(asked.filter((each) => each.startsWith('titlesByIds'))).toEqual([]);
    }
  });

  it('reads them in one blastdbcmd where an ID is not found, with the FASTA of a protein with a stop or a gap and of a title "N/A"', async () => {
    const database: Database = {
      0: plain(0),
      1: { letters: 'M*K-', lines: [['A1.1', 'one']] },
      2: { letters: 'MA', lines: [['B1.1', ''], ['C1.1', 'x']], definition: 'B1.1 N/A\x01C1.1 x' },
      3: { letters: 'MC', lines: [['D1.1', '']] },
    };
    const { asked, output } = standIn(database, (form) => (form === 'titlesByIds' ? 'Error: [blastdbcmd] Skipped P0.1' : undefined));
    expect(await readAll(runsOf(database, 4), output)).toEqual([{ letters: 'MKVAM*K-MAMC', titles: { 0: ' title 0', 1: ' one', 2: ' N/A', 3: ' ' } }]);
    expect(asked).toEqual(['titlesByIds 0 1 2 3', 'linesTitles 0 1 2 3', 'longIds 1', 'fasta 2 3']);
  });

  it('reads them in one blastdbcmd where an ID finds other sequences too', async () => {
    const database: Database = { 1: { letters: 'MK', lines: [['A1.1', 'one']] }, 2: { letters: 'MA', lines: [['A1.1', 'two']] } };
    const { asked, output } = standIn(database);
    expect(await readAll(runsOf(database, 2), output)).toEqual([{ letters: 'MKMA', titles: { 1: ' one', 2: ' two' } }]);
    expect(asked).toEqual(['titlesByIds 1 2', 'linesTitles 1 2']);
  });

  it('reads them apart from where they are refused together, as for a sequence with a definition line without an ID', async () => {
    const database: Database = { ...many(8), 5: { letters: 'MA', lines: [['', 'no ID'], ['B1.1', 'second']], definition: null } };
    for (const listed of [false, true]) {
      const { asked, output } = standIn(database);
      const given = await readAll(runsOf(database, 3, undefined, { 5: 1 }), output, undefined, listed);
      expect(given.map(({ letters }) => letters).join('')).toBe('MKVAMKVCMKVDMKVEMKVFMAMKVHMKVI');
      expect(allTitles(given)).toEqual({ ...Object.fromEntries([0, 1, 2, 3, 4, 6, 7].map((oid) => [oid, ` title ${oid}`])), 5: listed ? ' second' : ' no ID' });
      expect(asked).toEqual([
        'titlesByIds 0 1 2 3 4 5 6 7',
        'linesTitles 0 1 2',
        'linesTitles 3 4 5',
        ...['fasta 3 4 5', 'lines 3 4 5', 'titles 3 4 5', 'titles 3', 'titles 4 5', 'titles 4', 'titles 5', `${listed ? 'shownTitle' : 'bareTitles'} 5`],
        // Apart for the runs after it too.
        'fasta 6 7',
        'titles 6 7',
      ]);
    }
  });

  it('gives the title of the line with the ID, not the FASTA\'s, which joins to it a later line without an ID', async () => {
    const database: Database = { ...many(2), 7: { letters: 'MA', lines: [['A7.1', 't0'], ['', 't1']], definition: 'A7.1 t0 t1' } };
    for (const listed of [false, true]) {
      expect(allTitles(await readAll(runsOf(database, 3), standIn(database).output, undefined, listed))).toEqual({ 0: ' title 0', 1: ' title 1', 7: ' t0' });
    }
  });

  it('reads them apart where the titles or the lines are more than are read at once', async () => {
    const database = many(3);
    for (const [large, steps] of [
      ['titlesByIds', ['titlesByIds 0 1 2', 'fasta 0 1 2', 'titles 0 1 2']],
      ['linesTitles', ['titlesByIds 0 1 2', 'linesTitles 0 1 2', 'fasta 0 1 2', 'titles 0 1 2']],
    ] as const) {
      const { asked, output } = standIn(database, (form) => (form === 'titlesByIds' && large === 'linesTitles' ? 'Skipped' : undefined));
      const larger: DatabaseOutput = async (run, form) => {
        const given = await output(run, form);
        if (form === large) throw new BlastdbcmdTooLarge(`blastdbcmd gave ${given.length} bytes`);
        return given;
      };
      expect(allTitles(await readAll(runsOf(database, 3), larger))).toEqual({ 0: ' title 0', 1: ' title 1', 2: ' title 2' });
      expect(asked).toEqual(steps);
    }
  });

  it('ends where the lines are not of the database, and begins no other blastdbcmd once its turn has ended', async () => {
    const database: Database = Object.fromEntries([0, 1].map((oid) => [oid, { letters: `MKV${oid}`, lines: [[`BL_ORD_ID:${oid}`, `c${oid} t`]] }]));
    const { output } = standIn(database);
    const shorter: DatabaseOutput = async (run, form) => (form === 'linesTitles' ? new TextEncoder().encode('0 4 BL_ORD_ID:0 c0 t MKV\n1 4 BL_ORD_ID:1 c1 t MKV1\n') : output(run, form));
    await expect(readAll(runsOf(database, 2), shorter)).rejects.toThrow('blastdbcmd did not give 4 letters of the sequence of OID 0: the database is not the one that was searched');
    const all = ['titlesByIds 0', 'fasta 0', 'fasta 1'];
    const ids = many(2);
    for (let steps = 0; steps <= all.length; steps++) {
      const { asked, output } = standIn(ids);
      const reading = readAll(runsOf(ids, 1), output, () => {
        if (asked.length === steps) throw new Error('not wanted');
      });
      if (steps < all.length) await expect(reading).rejects.toThrow('not wanted');
      else expect(allTitles(await reading)).toEqual({ 0: ' title 0', 1: ' title 1' });
      expect(asked).toEqual(['titlesByIds 0 1', 'fasta 0', 'fasta 1'].slice(0, steps));
    }
  });
});
