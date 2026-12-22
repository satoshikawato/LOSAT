// The FASTA files that the Descriptions and the Alignments ask for (ui/fasta-files.ts): NCBI's items of their "Download",
// where the file was asked and what came of it, one file at a time, what the page says while it is written, and what a
// screen reader is told.
import { effectScope, nextTick, shallowRef } from 'vue';
import { afterEach, describe, expect, it } from 'vitest';
import type { AppState } from '../../src/application/coordinator';
import type { ExtractOptions, OutputResult, SequenceFiles, SequenceFilesState, SequencesSummary } from '../../src/application/sequence-files';
import { told } from '../../src/ui/announcer';
import { FASTA_FILES, fastaFiles, savedText } from '../../src/ui/fasta-files';

const SEQUENCES: SequencesSummary = { output: 'sequences', fileName: 'run-3.sequences.fa', role: 'subject', hsps: 4, sequences: 3, bytes: 485, notWritten: [], clipped: [] };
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
  let end: (result: OutputResult<SequencesSummary>) => void = () => {};
  const sequenceFiles = {
    extract: () => {
      calls.push('extract');
      state.value = { busy: 'sequences' };
      return new Promise<OutputResult<SequencesSummary>>((resolve) => {
        end = (result) => {
          state.value = {};
          resolve(result);
        };
      });
    },
    cancel: () => calls.push('cancel'),
  } as unknown as SequenceFiles;
  const scope = effectScope();
  stop = () => scope.stop();
  const asked = scope.run(() => fastaFiles(sequenceFiles, state, app))!;
  return { files: asked, app, calls, end: (result: OutputResult<SequencesSummary>) => end(result) };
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
});

describe('savedText', () => {
  it('has the name, the number of sequences and the size', () => {
    expect(savedText(SEQUENCES)).toBe('Saved run-3.sequences.fa: 3\u00a0sequences, 485\u00a0bytes');
    expect(savedText({ ...SEQUENCES, sequences: 1, bytes: 2500 })).toMatch(/^Saved run-3\.sequences\.fa: 1\u00a0sequence, 2\.\d+\u00a0kB$/);
  });
});

describe('fastaFiles', () => {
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
});
