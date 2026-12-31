// The FASTA files that the Descriptions and the Alignments ask for (ui/fasta-files.ts): NCBI's items of their "Download",
// the lengths of the flanks, where the file was asked and what came of it, one file at a time, what the page says while it
// is written, and what a screen reader is told; and what the page shows of a file written (ui/FastaFileStatus.vue).
import { effectScope, nextTick, shallowRef } from 'vue';
import { afterEach, describe, expect, it } from 'vitest';
import type { AppState, LettersJobView } from '../../src/application/coordinator';
import type { ClippedSequence, DescribeOptions, DescriptionsSummary, ExtractOptions, FileSummary, NotWritten, OutputResult, SequenceFiles, SequenceFilesState, SequencesSummary } from '../../src/application/sequence-files';
import { told } from '../../src/ui/announcer';
import { withoutTags } from '../../src/domain/made-outfmt0';
import { FASTA_FILES, fastaFiles, flankOf, FLANKING_FILE, flanksOf, savedText } from '../../src/ui/fasta-files';
import FastaFileStatus from '../../src/ui/FastaFileStatus.vue';
import { renderHtml } from './support/ssr';

const SEQUENCES: SequencesSummary = { fileName: 'run-3.sequences.fa', hsps: 4, sequences: 3, bytes: 485, notWritten: [], clipped: [] };
const TABLE: DescriptionsSummary = { fileName: 'run-3.descriptions.csv', sequences: 3, bytes: 485, notWritten: [] };
const DESCRIBE = { source: { run: { runId: 'r3' }, rows: [] }, fileName: 'run-3.descriptions.csv' } as unknown as DescribeOptions;
const EXTRACT = { sources: [], fileName: 'run-3.sequences.fa', region: { kind: 'whole' } } as unknown as ExtractOptions;
const LIST = 'run-1/0/0';
const SUBJECT = 'run-1/0/0/subject 2';

let stop = () => {};
afterEach(() => stop());

/** The files of a page whose writing ends when the test says so. */
function files() {
  for (const kind of ['status', 'alert'] as const) told[kind].value = { key: told[kind].value.key, text: '' };
  const state = shallowRef<SequenceFilesState>({});
  const app = shallowRef({ runs: [] } as unknown as AppState);
  const calls: string[] = [];
  let end: (result: OutputResult<FileSummary>) => void = () => {};
  const write = (call: string, busy: 'sequences' | 'descriptions') => () => {
    calls.push(call);
    state.value = { busy };
    return new Promise<OutputResult<FileSummary>>((resolve) => {
      end = (result) => {
        state.value = {};
        resolve(result);
      };
    });
  };
  const sequenceFiles = {
    extract: write('extract', 'sequences'),
    describe: write('describe', 'descriptions'),
    cancel: () => calls.push('cancel'),
  } as unknown as SequenceFiles;
  const scope = effectScope();
  stop = () => scope.stop();
  const asked = scope.run(() => fastaFiles(sequenceFiles, state, app))!;
  return { files: asked, app, calls, end: (result: OutputResult<FileSummary>) => end(result) };
}

/** The texts told, once the watcher, the ended file and the announcer have run. */
async function toldNow(): Promise<{ status: string; alert: string }> {
  await nextTick();
  await nextTick();
  await nextTick();
  return { status: told.status.value.text, alert: told.alert.value.text };
}

describe("NCBI's items of Download", () => {
  it('are the complete records and the aligned parts, in their words and in this order, with the names of their files', () => {
    expect(FASTA_FILES.map(({ label, name, region }) => [label, name, region])).toEqual([
      ['FASTA (complete sequence)', 'sequences', { kind: 'whole' }],
      ['FASTA (aligned sequences)', 'aligned', { kind: 'hit' }],
    ]);
  });

  it('have the file with flanks under them, with a name of its own', () => {
    expect(FLANKING_FILE.label).toBe('FASTA (aligned and flanking sequences)');
    expect(FASTA_FILES.map(({ name }) => name)).not.toContain(FLANKING_FILE.name);
  });
});

describe('the lengths of the flanks', () => {
  const NOT_WHOLE = 'A flank is a whole number, 0 or more.';

  it.each([
    ['', 0],
    ['  ', 0],
    ['0', 0],
    [' 12 ', 12],
    ['007', 7],
    ['1234567890', 1_234_567_890],
    ['1000000000000000', 1e15],
    ['1000000000000001', 'A flank is at most 1,000,000,000,000,000.'],
    ['99999999999999999999999', 'A flank is at most 1,000,000,000,000,000.'],
    ['1e3', NOT_WHOLE],
    ['-1', NOT_WHOLE],
    ['+1', NOT_WHOLE],
    ['1.5', NOT_WHOLE],
    ['1,000', NOT_WHOLE],
    ['1 000', NOT_WHOLE],
    ['0x10', NOT_WHOLE],
    ['ten', NOT_WHOLE],
  ])('takes "%s" as %s', (text, taken) => {
    expect(flankOf(text)).toBe(taken);
  });

  it('are the two boxes together, or what is wrong with them, said once where it is the same', () => {
    expect(flanksOf({ left: ' 10 ', right: '' })).toEqual({ left: 10, right: 0 });
    expect(flanksOf({ left: 'ten', right: '5' })).toBe(NOT_WHOLE);
    expect(flanksOf({ left: '5', right: '-5' })).toBe(NOT_WHOLE);
    expect(flanksOf({ left: '1000000000000001', right: 'ten' })).toBe(
      'A flank is at most 1,000,000,000,000,000. A flank is a whole number, 0 or more.',
    );
    expect(flanksOf({ left: 'x', right: '-1' })).toBe('A flank is a whole number, 0 or more.');
  });
});

describe('savedText', () => {
  it('has the name, the number of sequences and the size', () => {
    expect(savedText(SEQUENCES)).toBe('Saved run-3.sequences.fa: 3\u00a0sequences, 485\u00a0bytes');
    expect(savedText({ ...SEQUENCES, sequences: 1, bytes: 2500 })).toMatch(/^Saved run-3\.sequences\.fa: 1\u00a0sequence, 2\.\d+\u00a0kB$/);
  });
});

describe('fastaFiles', () => {
  it('tells with a saved file how many HSPs it does not have, and how many of its sequences are shorter than asked', async () => {
    const page = files();
    page.files.extract(LIST, EXTRACT);
    const clipped: ClippedSequence = { name: 'chr1', runNumber: 3, round: 0, hsps: ['1.1'], recordLength: 1000, unit: 'nt', requested: { from: -99, to: 160 }, actual: { from: 1, to: 160 } };
    page.end({ ok: true, summary: { ...SEQUENCES, clipped: [clipped], notWritten: [{ runNumber: 3, round: 0, hsps: ['1.4', '1.5'], reason: 'No.' }] } });
    expect((await toldNow()).status).toMatch(/Saved run-3\.sequences\.fa: 3 sequences, 485 bytes\. 2 HSPs not written\. 1 of 3 sequences shorter than asked, as the subject ends there$/);
  });

  it('keeps the place that asked, tells what is done, and then the file saved', async () => {
    const page = files();
    expect(page.files.phase.value).toBeUndefined();
    page.files.extract(LIST, EXTRACT);
    expect(page.files.asked.value).toEqual({ place: LIST });
    expect(page.files.phase.value).toBe('Reading the sequences…');
    expect((await toldNow()).status).toBe('Reading the sequences…');
    const result = { ok: true, summary: SEQUENCES } as const;
    page.end(result);
    expect(await toldNow()).toEqual({ status: 'Saved run-3.sequences.fa: 3 sequences, 485 bytes', alert: '' });
    expect(page.files.asked.value).toEqual({ place: LIST, result });
    expect(page.files.phase.value).toBeUndefined();
    // The next file, of a subject in the Alignments, takes the place of the result.
    page.files.extract(SUBJECT, EXTRACT);
    expect(page.files.asked.value).toEqual({ place: SUBJECT });
    expect(page.files.phase.value).toBe('Reading the sequences…');
    page.end(result);
    await toldNow();
    expect(page.files.asked.value).toEqual({ place: SUBJECT, result });
  });

  it('begins with flanks of 100 letters, and keeps those that were typed while files are written and fail', async () => {
    const page = files();
    expect(flanksOf(page.files.flanks.value)).toEqual({ left: 100, right: 100 });
    page.files.flanks.value = { left: '20', right: 'x' };
    for (const result of [{ ok: true, summary: SEQUENCES }, { ok: false, message: 'The file q.fa cannot be read.' }] as const) {
      page.files.extract(LIST, EXTRACT);
      page.end(result);
      await toldNow();
    }
    expect(page.files.flanks.value).toEqual({ left: '20', right: 'x' });
  });

  it('writes one file at a time: another is not asked, and the first keeps its place', () => {
    const page = files();
    page.files.extract(LIST, EXTRACT);
    page.files.extract(SUBJECT, EXTRACT);
    expect(page.calls).toEqual(['extract']);
    expect(page.files.asked.value).toEqual({ place: LIST });
    page.files.cancel();
    expect(page.calls).toEqual(['extract', 'cancel']);
  });

  it('tells a cancelled file as a status and a failed one as an alert, by its message', async () => {
    const page = files();
    page.files.extract(SUBJECT, EXTRACT);
    page.end({ ok: false, message: 'Cancelled by the user', cancelled: true });
    expect(await toldNow()).toEqual({ status: expect.stringMatching(/Cancelled$/), alert: '' });
    page.files.extract(SUBJECT, EXTRACT);
    page.end({ ok: false, message: 'The file q.fa cannot be read.' });
    expect((await toldNow()).alert).toBe('The file q.fa cannot be read.');
  });

  it('gives the remedy where LOSAT could not be loaded, with what a reload loses of the session now', async () => {
    const page = files();
    const cut = 'The sequences could not be written: LOSAT could not start the part that runs searches';
    page.files.extract(LIST, EXTRACT);
    page.app.value = { runs: [{ status: 'completed' }] } as unknown as AppState;
    page.end({ ok: false, message: cut, unavailable: true });
    const lost = `${cut}. Reload the page; the results of this session are then lost.`;
    expect((await toldNow()).alert).toBe(lost);
    const failed = page.files.asked.value!.result!;
    expect(page.files.problem(failed)).toBe(lost);
    // The runs were removed meanwhile: a reload loses nothing of the session.
    page.app.value = { runs: [] } as unknown as AppState;
    expect(page.files.problem(failed)).toBe(`${cut}. Reload the page.`);
    // Another failure is said as it is, and a cancelled file or a file written says nothing here.
    expect(page.files.problem({ ok: false, message: 'The file q.fa cannot be read.' })).toBe('The file q.fa cannot be read.');
    expect(page.files.problem({ ok: false, message: 'cancelled', cancelled: true })).toBeUndefined();
    expect(page.files.problem({ ok: true, summary: SEQUENCES })).toBeUndefined();
  });

  it('says which run the letters of a database wait for, and that they are read once they have the engine', async () => {
    const page = files();
    const letters = (job: Partial<LettersJobView>) => [{ runId: 'r1', runNumber: 1, ...job }] as unknown as readonly LettersJobView[];
    const running = [{ snapshot: { number: 2 }, status: 'running' }] as unknown as AppState['runs'];
    page.files.extract(LIST, EXTRACT);
    page.app.value = { ...page.app.value, runs: running, letters: letters({}) };
    expect(page.files.phase.value).toBe('Waiting for run 2');
    // Between two jobs nothing has the engine.
    page.app.value = { ...page.app.value, runs: [], letters: letters({}) };
    expect(page.files.phase.value).toBe('Waiting');
    page.app.value = { ...page.app.value, letters: letters({ startedAt: 5 }) };
    expect(page.files.phase.value).toBe('Reading the sequences…');
  });
});

describe('the CSV file of the Descriptions', () => {
  it('has the place, the words and the Cancel of the FASTA files, one file at a time with them', async () => {
    const page = files();
    page.files.describe(LIST, DESCRIBE);
    page.files.extract(SUBJECT, EXTRACT);
    page.files.describe(SUBJECT, DESCRIBE);
    expect([page.calls, page.files.asked.value]).toEqual([['describe'], { place: LIST }]);
    expect(page.files.phase.value).toBe('Reading the descriptions…');
    page.files.cancel();
    expect(page.calls).toEqual(['describe', 'cancel']);
    const result = { ok: true, summary: { ...TABLE, notWritten: [{ subjects: ['s1', 's2'], reason: 'No.' }] } } as const;
    page.end(result);
    expect((await toldNow()).status).toBe('Saved run-3.descriptions.csv: 3 sequences, 485 bytes. 2 descriptions not written');
    expect(page.files.asked.value).toEqual({ place: LIST, result });
  });

  it("says what its descriptions wait for while the engine makes the text of their run, and not another run's", () => {
    const page = files();
    const formats = (job: object) => [{ runId: 'r3', runNumber: 3, value: '0', alignments: true, ...job }] as unknown as NonNullable<AppState['formats']>;
    const running = [{ snapshot: { number: 4 }, status: 'running' }] as unknown as AppState['runs'];
    page.files.describe(LIST, DESCRIBE);
    page.app.value = { ...page.app.value, runs: running, formats: formats({}) };
    expect(page.files.phase.value).toBe('Waiting for run 4');
    page.app.value = { ...page.app.value, runs: [], formats: formats({ startedAt: 5 }) };
    expect(page.files.phase.value).toBe('Waiting for the alignments of run 3');
    page.app.value = { ...page.app.value, formats: formats({ runId: 'r1', startedAt: 5 }) };
    expect(page.files.phase.value).toBe('Reading the descriptions…');
  });

  it('shows whose descriptions it does not have, and why', async () => {
    const page = files();
    page.files.describe(LIST, DESCRIBE);
    const many = Array.from({ length: 23 }, (_, i) => `s${i + 1}`);
    page.end({ ok: true, summary: { ...TABLE, notWritten: [{ subjects: ['x1'], reason: 'Text of this subject is not shown.' }, { subjects: many, reason: 'Text of this subject is not shown.' }] } });
    await toldNow();
    const html = await renderHtml(FastaFileStatus, { files: page.files, place: LIST });
    expect([...html.matchAll(/data-testid="fasta-not-written">([^<]*)</g)].map((match) => match[1])).toEqual([
      'Description of x1: Text of this subject is not shown.',
      `Descriptions of ${many.slice(0, 20).join(', ')} and 3 more: Text of these subjects is not shown.`,
    ]);
    expect(html).not.toContain('fasta-shorter');
  });
});

describe('what the page shows of a file written (FastaFileStatus)', () => {
  /** The HTML of the place that asked, and the text of its elements with a test ID. */
  async function shown(summary: Partial<SequencesSummary>, place = LIST) {
    const page = files();
    page.files.extract(LIST, EXTRACT);
    page.end({ ok: true, summary: { ...SEQUENCES, ...summary } });
    await toldNow();
    const html = await renderHtml(FastaFileStatus, { files: page.files, place });
    const texts = (testid: string) =>
      [...html.matchAll(new RegExp(`<(\\w+)\\b[^>]*data-testid="${testid}"[^>]*>([^]*?)</\\1>`, 'g'))].map((match) => withoutTags(match[2]!).replace(/[ \n]+/g, ' ').trim());
    return { html, texts };
  }
  const clip = (n: number): ClippedSequence => ({
    ...{ name: `chr${n}`, runNumber: 3, round: 0, hsps: [`1.${n}`], recordLength: 1000 + n, unit: 'nt' },
    ...{ requested: { from: -99, to: 160 }, actual: { from: 1, to: 160 } },
  });

  it('says that it is saved, where it was asked alone, and nothing of ends where no end cut a sequence', async () => {
    const { html, texts } = await shown({});
    expect(texts('fasta-saved')).toEqual(['Saved run-3.sequences.fa: 3\u00a0sequences, 485\u00a0bytes']);
    expect(html).not.toContain('fasta-shorter');
    expect(html).not.toContain('Not written');
    expect((await shown({}, SUBJECT)).html).not.toContain('fasta-saved');
  });

  it('counts the sequences that the end of a subject cut in a closed list, which names each with the range written and the one asked', async () => {
    const psi: ClippedSequence = { ...clip(2), round: 2, hsps: ['1.2', '1.4'], unit: 'aa', requested: { from: 950, to: 1100 }, actual: { from: 950, to: 1002 } };
    const { html, texts } = await shown({ clipped: [clip(1), psi] });
    expect(/<details\b[^>]*data-testid="fasta-shorter"[^>]*>/.exec(html)![0]).not.toMatch(/\bopen\b/);
    expect(withoutTags(/<summary[^>]*>([^]*?)<\/summary>/.exec(html)![1]!)).toBe('2 of 3 sequences shorter than asked, as the subject ends there');
    expect(texts('fasta-clipped')).toEqual([
      'chr1 (Run 3, HSP 1.1): 1 to 160 of 1,001\u00a0nt, asked -99 to 160',
      'chr2 (Run 3, round 2, HSPs 1.2, 1.4): 950 to 1002 of 1,002\u00a0aa, asked 950 to 1100',
    ]);
  });

  it('lists the HSPs that the file does not have, with the reason, and counts what is past the first 20 of each list', async () => {
    const reason = 'Its letters cannot be read.';
    const not = (n: number): NotWritten => ({ runNumber: 3, round: n, hsps: Array.from({ length: n === 0 ? 23 : 1 }, (_, i) => `1.${i + 1}`), reason });
    const { html, texts } = await shown({ notWritten: Array.from({ length: 21 }, (_, n) => not(n)), clipped: Array.from({ length: 25 }, (_, n) => clip(n)) });
    const twenty = Array.from({ length: 20 }, (_, i) => `1.${i + 1}`).join(', ');
    expect(texts('fasta-not-written')).toHaveLength(20);
    expect(texts('fasta-not-written').slice(0, 2)).toEqual([`Run 3, HSPs ${twenty} and 3 more: ${reason}`, `Run 3, round 1, HSP 1.1: ${reason}`]);
    expect(texts('fasta-clipped')).toHaveLength(20);
    expect([...html.matchAll(/<li class="muted">([^<]*)</g)].map((match) => match[1])).toEqual(['and 1 more', 'and 5 more']);
  });
});
