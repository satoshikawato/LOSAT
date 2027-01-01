// NCBI's "Descriptions Table (CSV)" of the Descriptions' "Download" (application/sequence-files.ts `describe`, with the code that
// writes it, application/sequence-writing.ts, and domain/descriptions-csv.ts): the columns and values of the table, RFC 4180's
// quotes and line ends, the descriptions read as the file is written, what is empty and why, Cancel and failures. The rows are
// made here; results.test.ts tests those that `ResultsBrowser.descriptions` gives.
import { describe, expect, it } from 'vitest';
import type { AppState } from '../../src/application/coordinator';
import { SequenceFiles, type DescriptionsSource, type DescriptionTitle, type HitRun } from '../../src/application/sequence-files';
import { Store } from '../../src/application/store';
import { headingLine } from '../../src/domain/outfmt0';
import { memoryDownloader, type SavedFile } from './support/memory-downloader';

const RUN: HitRun = { runId: 'r1', number: 3, program: 'blastp' };
const FILE = 'losat-run3-blastp.descriptions.csv';
const HEADER = 'Description,Max Score,Total Score,Query Cover,E value,Per. Ident,Length,Subject ID\r\n';
const VALUES = { max_score: '1035', total_score: '2070', query_cover: '100%', e_value: '0.0', percent_identity: '99.80%' };

type Row = DescriptionsSource['rows'][number];
const row = (id: string, title: DescriptionTitle | (() => Promise<DescriptionTitle>), more: Partial<Row> = {}): Row => ({
  ...{ id, length: 5140, values: VALUES, title: typeof title === 'function' ? title : () => Promise.resolve(title) },
  ...more,
});

function setup(status = 'completed') {
  const saved: SavedFile[] = [];
  const runs = new Store<AppState>({ runs: [{ snapshot: { runId: 'r1', number: 3 }, status }] } as unknown as AppState);
  const files = new SequenceFiles({
    runs,
    residues: undefined as never,
    downloader: memoryDownloader((file) => saved.push(file)),
    progressMs: 0,
  });
  const write = (rows: readonly Row[]) => files.describe({ source: { run: RUN, rows }, fileName: FILE });
  const text = () => new TextDecoder('utf-8', { fatal: true, ignoreBOM: true }).decode(saved.at(-1)!.bytes);
  return { files, runs, saved, write, text };
}

describe('the CSV file of the Descriptions', () => {
  it("has the table's columns, then a record for each row in the order given, with the cells' texts and the plain length", async () => {
    const { saved, write, text } = setup();
    const result = await write([row('sp|P1|A', { title: 'first protein' }), row('b2', { title: 'second' }, { length: 12, values: { ...VALUES, e_value: '2e-12' } })]);
    expect(text()).toBe(`${HEADER}first protein,1035,2070,100%,0.0,99.80%,5140,sp|P1|A\r\nsecond,1035,2070,100%,2e-12,99.80%,12,b2\r\n`);
    expect(saved.map(({ name, mime }) => [name, mime])).toEqual([[FILE, 'text/csv']]);
    expect(result).toEqual({ ok: true, summary: { fileName: FILE, sequences: 2, bytes: saved[0]!.bytes.length, notWritten: [] } });
  });

  it("writes a score below 10 as its cell shows it, without the space that NCBI's tables pad it with", async () => {
    const { write, text } = setup();
    await write([row('s1', { title: 'one' }, { values: { ...VALUES, max_score: ' 5.8', total_score: ' 9.7' } })]);
    expect(text()).toBe(`${HEADER}one,5.8,9.7,100%,0.0,99.80%,5140,s1\r\n`);
  });

  it('puts a field with a comma, a quote or a line end in quotes, and alters no value', async () => {
    const { write, text } = setup();
    await write([
      row('=HYPERLINK("http://x","y")', { title: 'kinase, putative' }),
      row('+1', { title: 'the "long" form' }),
      row('a', { title: 'one\nline\rend' }),
      row('b', { title: ' spaces  stay ; and\ttabs ' }),
      row('=1+1', { title: 'タンパク質 α-アミラーゼ 🧬' }),
    ]);
    const values = '1035,2070,100%,0.0,99.80%,5140';
    expect(text()).toBe(
      HEADER +
        `"kinase, putative",${values},"=HYPERLINK(""http://x"",""y"")"\r\n` +
        `"the ""long"" form",${values},+1\r\n` +
        `"one\nline\rend",${values},a\r\n` +
        ` spaces  stay ; and\ttabs ,${values},b\r\n` +
        `タンパク質 α-アミラーゼ 🧬,${values},=1+1\r\n`,
    );
  });

  it("is empty where the cells are: a subject without a row in NCBI's table, and a description that is not shown, which is listed with why", async () => {
    const { write, text } = setup();
    const result = await write([
      row('s1', { title: 'one' }, { values: null }),
      row('s2', { missing: 'Not shown.' }, { values: undefined }),
      row('s3', { missing: 'Another reason.' }),
      row('s4', { missing: 'Not shown.' }),
      row('s5', { title: '' }),
    ]);
    expect(text().split('\r\n').slice(1)).toEqual([
      'one,,,,,,5140,s1',
      ',,,,,,5140,s2',
      ',1035,2070,100%,0.0,99.80%,5140,s3',
      ',1035,2070,100%,0.0,99.80%,5140,s4',
      ',1035,2070,100%,0.0,99.80%,5140,s5',
      '',
    ]);
    expect(result).toMatchObject({
      summary: { sequences: 5, notWritten: [{ subjects: ['s2', 's4'], reason: 'Not shown.' }, { subjects: ['s3'], reason: 'Another reason.' }] },
    });
  });

  it('saves nothing where a description cannot be read, and says why; the next file is written', async () => {
    const { files, saved, write } = setup();
    const gone = () => Promise.reject(new Error('the stored output is gone'));
    expect(await write([row('s1', { title: 'one' }), row('s2', gone)])).toEqual({ ok: false, message: 'The descriptions could not be written: the stored output is gone' });
    expect([saved, files.state.get()]).toEqual([[], {}]);
    expect((await write([row('s1', { title: 'one' })])).ok).toBe(true);
  });

  it('is cancelled while a description is read, which may never come: nothing is saved', async () => {
    const { files, saved, write } = setup();
    const written = write([row('s1', { title: 'one' }), row('s2', () => new Promise(() => {}))]);
    const stop = files.state.subscribe(() => {
      if (files.state.get().progress?.read === 1) files.cancel();
    });
    expect(await written).toEqual({ ok: false, cancelled: true, message: 'The descriptions were not written: cancelled.' });
    stop();
    expect([saved, files.state.get()]).toEqual([[], {}]);
  });

  it('refuses no rows, a run that has not completed, and a second file while one is written', async () => {
    const { files, write } = setup();
    expect(await write([])).toEqual({ ok: false, message: 'Select one or more sequences.' });
    const first = write([row('s1', { title: 'one' })]);
    expect(await write([row('s1', { title: 'one' })])).toEqual({ ok: false, message: 'Another file is being written. Wait until it ends.' });
    const busy: unknown[] = [];
    files.state.subscribe(() => busy.push(files.state.get().busy));
    expect((await first).ok).toBe(true);
    expect([busy[0], busy.at(-1)]).toEqual(['descriptions', undefined]);
    expect(await setup('running').write([row('s1', { title: 'one' })])).toMatchObject({ ok: false, message: expect.stringMatching(/^Only the descriptions of completed runs can be written\. /) });
  });

  it('writes 100,000 rows with the tasks of the page between them, and says how far it is', async () => {
    const { files, write, text } = setup();
    const rows = Array.from({ length: 100_000 }, (_, i) => row(`s${i}`, { title: `protein ${i}` }));
    const far: number[] = [];
    files.state.subscribe(() => {
      const { progress } = files.state.get();
      if (progress !== undefined) far.push(progress.read);
    });
    let tasks = 0;
    const count = setInterval(() => tasks++, 0);
    try {
      expect(await write(rows)).toMatchObject({ ok: true, summary: { sequences: 100_000 } });
    } finally {
      clearInterval(count);
    }
    expect(tasks).toBeGreaterThan(1);
    expect(far.at(-1)).toBe(100_000);
    expect(text().split('\r\n')[100_000]).toBe('protein 99999,1035,2070,100%,0.0,99.80%,5140,s99999');
  });
});

describe('headingLine', () => {
  it.each([
    // A line end of NCBI's wrapping follows a white space of the title, also one of two.
    ['> s1 a long title that NCBI \nwrapped here\nLength=500\n\n', 's1 a long title that NCBI wrapped here'],
    ['> s1 two  \nspaces \n and three\nLength=500\n', 's1 two  spaces  and three'],
    ['>s1 ends with a space \n\nLength=500\n', 's1 ends with a space '],
    // The second definition line begins with a space.
    ['> s1 one\n s2 two\nLength=500\n', 's1 one s2 two'],
    ['> s1 one\ns2 two\nLength=500\n', 's1 one s2 two'],
    ['', ''],
  ])('gives the title of %j on one line', (heading, line) => {
    expect(headingLine(heading)).toBe(line);
  });
});
