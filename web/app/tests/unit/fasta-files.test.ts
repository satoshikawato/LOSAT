// The FASTA files that the Descriptions, the Alignments and the Candidates tab ask for (ui/fasta-files.ts): NCBI's items of
// the "Download" of the Descriptions and the Alignments, where the file was asked and what came of it, one file at a time,
// what the page says while it is written, and what a screen reader is told.
import { effectScope, nextTick, shallowRef } from 'vue';
import { afterEach, describe, expect, it } from 'vitest';
import type { AlignmentsSummary, Candidates, CandidatesState, ExtractOptions, OutputResult, SequencesSummary } from '../../src/application/candidates';
import type { HeldBySession } from '../../src/application/attention';
import type { AppState, LettersJobView } from '../../src/application/coordinator';
import { told } from '../../src/ui/announcer';
import { CANDIDATES_PLACE, FASTA_FILES, fastaFiles, savedText, type FileSummary } from '../../src/ui/fasta-files';

const SEQUENCES: SequencesSummary = {
  output: 'sequences',
  fileName: 'losat-candidates.fa',
  role: 'subject',
  candidates: 3,
  sequences: 3,
  bytes: 485,
  notWritten: [],
  clipped: [],
  notes: [],
};
const ALIGNMENTS: AlignmentsSummary = { output: 'alignments', fileName: 'losat-candidates-aligned.fa', candidates: 1, alignments: 1, bytes: 2500, notWritten: [] };
const NOTHING_CHOSEN: CandidatesState = { candidates: [], selected: new Set(), lost: new Map() };
const EXTRACT = { role: 'subject', region: { kind: 'hit' }, join: 'separate', form: 'candidates' } as unknown as ExtractOptions;

let stop = () => {};
afterEach(() => stop());

/** The files over candidates whose writing ends when the test says so. */
function files() {
  for (const kind of ['status', 'alert'] as const) told[kind].value = { key: told[kind].value.key, text: '' };
  const state = shallowRef(NOTHING_CHOSEN);
  const app = shallowRef({ runs: [] } as unknown as AppState);
  const held = shallowRef<HeldBySession>({ resultsHeld: true, candidatesHeld: false });
  const calls: string[] = [];
  let end: (result: OutputResult<FileSummary>) => void = () => {};
  const write = (busy: 'sequences' | 'alignments') => {
    calls.push(busy);
    state.value = { ...state.value, busy };
    return new Promise<OutputResult<FileSummary>>((resolve) => {
      end = (result) => {
        state.value = NOTHING_CHOSEN;
        resolve(result);
      };
    });
  };
  const candidates = {
    extract: () => write('sequences'),
    exportAlignments: () => write('alignments'),
    cancel: () => calls.push('cancel'),
  } as unknown as Candidates;
  const scope = effectScope();
  stop = () => scope.stop();
  const asked = scope.run(() => fastaFiles(candidates, state, app, held))!;
  return { files: asked, state, app, held, calls, end: (result: OutputResult<FileSummary>) => end(result) };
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
  it('has the name, the number of sequences or alignments, and the size', () => {
    expect(savedText(SEQUENCES)).toBe('Saved losat-candidates.fa: 3\u00a0sequences, 485\u00a0bytes');
    expect(savedText(ALIGNMENTS)).toMatch(/^Saved losat-candidates-aligned\.fa: 1\u00a0alignment, 2\.\d+\u00a0kB$/);
  });
});

describe('fastaFiles', () => {
  it('keeps the place that asked, tells what is done, and then the file saved', async () => {
    const page = files();
    expect(page.files.phase.value).toBeUndefined();
    page.files.extract('run-1/0/0', EXTRACT);
    expect(page.files.asked.value).toEqual({ place: 'run-1/0/0' });
    expect(page.files.phase.value).toBe('Reading the sequences…');
    expect((await toldNow()).status).toBe('Reading the sequences…');
    const result = { ok: true, summary: SEQUENCES } as const;
    page.end(result);
    expect(await toldNow()).toEqual({ status: 'Saved losat-candidates.fa: 3 sequences, 485 bytes', alert: '' });
    expect(page.files.asked.value).toEqual({ place: 'run-1/0/0', result });
    expect(page.files.phase.value).toBeUndefined();
    // The next file takes the place of the result.
    page.files.exportAlignments(CANDIDATES_PLACE);
    expect(page.files.asked.value).toEqual({ place: CANDIDATES_PLACE });
    expect(page.files.phase.value).toBe('Reading the alignments…');
  });

  it('writes one file at a time: another is not asked, and the first keeps its place', async () => {
    const page = files();
    page.files.extract('run-1/0/0', EXTRACT);
    page.files.exportAlignments(CANDIDATES_PLACE);
    page.files.extract(CANDIDATES_PLACE, EXTRACT);
    expect(page.calls).toEqual(['sequences']);
    expect(page.files.asked.value).toEqual({ place: 'run-1/0/0' });
    page.files.cancel();
    expect(page.calls).toEqual(['sequences', 'cancel']);
  });

  it('tells a cancelled file as a status and a failed one as an alert, by its message', async () => {
    const page = files();
    page.files.extract(CANDIDATES_PLACE, EXTRACT);
    page.end({ ok: false, message: 'Cancelled by the user', cancelled: true });
    expect(await toldNow()).toEqual({ status: expect.stringMatching(/Cancelled$/), alert: '' });
    page.files.extract(CANDIDATES_PLACE, EXTRACT);
    page.end({ ok: false, message: 'The file q.fa cannot be read.' });
    expect((await toldNow()).alert).toBe('The file q.fa cannot be read.');
  });

  it('gives the remedy where LOSAT could not be loaded, with what a reload loses of the session now', async () => {
    const page = files();
    const cut = 'The sequences could not be written: LOSAT could not start the part that runs searches';
    page.files.extract(CANDIDATES_PLACE, EXTRACT);
    page.held.value = { resultsHeld: true, candidatesHeld: true };
    page.end({ ok: false, message: cut, unavailable: true });
    const lost = `${cut}. Reload the page; the results, candidates and notes of this session are then lost.`;
    expect((await toldNow()).alert).toBe(lost);
    const failed = page.files.asked.value!.result!;
    expect(page.files.problem(failed)).toBe(lost);
    // The candidates were removed meanwhile: a reload loses the results alone.
    page.held.value = { resultsHeld: true, candidatesHeld: false };
    expect(page.files.problem(failed)).toBe(`${cut}. Reload the page; the results of this session are then lost.`);
    // Another failure is said as it is, and a cancelled file or a file written says nothing here.
    expect(page.files.problem({ ok: false, message: 'The file q.fa cannot be read.' })).toBe('The file q.fa cannot be read.');
    expect(page.files.problem({ ok: false, message: 'cancelled', cancelled: true })).toBeUndefined();
    expect(page.files.problem({ ok: true, summary: SEQUENCES })).toBeUndefined();
  });

  it("says which run the letters of a database wait for, and that they are read once they have the engine", async () => {
    const page = files();
    const letters = (job: Partial<LettersJobView>) => [{ runId: 'r1', runNumber: 1, ...job }] as unknown as readonly LettersJobView[];
    const running = [{ snapshot: { number: 2 }, status: 'running' }] as unknown as AppState['runs'];
    page.files.extract(CANDIDATES_PLACE, EXTRACT);
    page.app.value = { ...page.app.value, runs: running, letters: letters({}) };
    expect(page.files.phase.value).toBe('Waiting for run 2');
    // Between two jobs nothing has the engine.
    page.app.value = { ...page.app.value, runs: [], letters: letters({}) };
    expect(page.files.phase.value).toBe('Waiting');
    page.app.value = { ...page.app.value, letters: letters({ startedAt: 5 }) };
    expect(page.files.phase.value).toBe('Reading the sequences…');
  });
});
