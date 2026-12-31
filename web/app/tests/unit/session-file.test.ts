// "Save session" and "Open session…" (application/session-file.ts, session-file-work.ts) with the FakeEngine, the real Data
// worker's service and the real gzip: what one session saves, another shows, and what is refused or cancelled changes nothing.
import { describe, expect, it, vi } from 'vitest';
import { effectScope, shallowRef } from 'vue';
import { sha256Hex } from 'losat';
import { Coordinator, engineCounts, engineInput, type RunView, type SearchRequest, type ToolRequest } from '../../src/application/coordinator';
import { SessionFile, type SessionFileWork } from '../../src/application/session-file';
import { lackLines, openedMessage, runsText, savedMessage, type Lack } from '../../src/application/session-file-words';
import { sessionFileWork, type SessionFileDeps } from '../../src/application/session-file-work';
import { isTerminal, noSequences, type CountsSnapshot, type RunStatus } from '../../src/domain/run';
import { savedSession } from '../../src/domain/saved-session-runs';
import { writeSession } from '../../src/domain/saved-session';
import { browserCompression } from '../../src/infra/browser/compression';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { SourceFile } from '../../src/infra/data/source-file';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import RunDetails from '../../src/ui/RunDetails.vue';
import SessionFileActions from '../../src/ui/SessionFileActions.vue';
import { announceSessionFile } from '../../src/ui/session-file-announcements';
import { told } from '../../src/ui/announcer';
import { DiskFile } from './support/disk-file';
import { memoryDownloader, type SavedFile } from './support/memory-downloader';
import { NodeInflater } from './support/node-inflater';
import { settingsForm, type SettingsForm } from './support/settings-form';
import { renderHtml } from './support/ssr';

const request: SearchRequest = {
  program: 'blastn',
  query: { text: '>q\nACGT\n' },
  subject: { text: '>s\nACGT\n' },
  parameters: [],
  requestedThreads: 'auto',
};
const toolRequest: ToolRequest = {
  tool: 'windowmasker',
  stage: 'mk_counts',
  argv: ['windowmasker', '-mk_counts', '-in', 'a.fa', '-out', 'wmasker.ascii'],
  directory: [{ name: 'a.fa', file: new Blob(['>a\nACGT\n']), origin: { kind: 'picked' } }],
};

let ids = 0;
/** A session of its own, or that of `form`. */
function session(over: Partial<SessionFileDeps> = {}, form?: SettingsForm) {
  const store = new MemoryBlockStore();
  let token = 0;
  const data = form?.data ?? new DataService({
    session: { store, cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater: new NodeInflater(),
    checker: new FakeInputChecker(),
    letters: new FakeLetterReader(),
    digest: sha256Hex,
    newToken: () => `token-${++token}`,
  });
  const newId = () => `id-${++ids}`;
  const coordinator = form?.coordinator ?? new Coordinator({ engine: new FakeEngine(), data, downloader: { save: () => undefined }, now: () => 1000, newRunId: newId, digest: sha256Hex });
  const saved: SavedFile[] = [];
  const shown: string[] = [];
  const deps: SessionFileDeps = {
    coordinator,
    data,
    compression: browserCompression,
    downloader: memoryDownloader((file) => saved.push(file)),
    app: { version: '0.3.0', build: 'fake-engine' },
    now: () => new Date(2026, 11, 31, 5, 40).getTime(),
    newId,
    show: (runId) => shown.push(runId),
    ...over,
  };
  const file = new SessionFile(() => Promise.resolve(sessionFileWork(deps)));
  const runs = () => coordinator.state.get().runs as readonly RunView[];
  const ended = async (runId: string): Promise<RunStatus> => {
    for (;;) {
      const status = runs().find(({ snapshot }) => snapshot.runId === runId)!.status;
      if (isTerminal(status)) return status;
      await new Promise((resolve) => setTimeout(resolve));
    }
  };
  const search = async (over: Partial<SearchRequest> = {}) => {
    const queued = await coordinator.enqueue({ ...request, ...over });
    if (!queued.ok) throw new Error(queued.message);
    expect(await ended(queued.runId!)).toBe('completed');
    return queued.runId!;
  };
  return { coordinator, data, store, deps, file, saved, shown, runs, ended, search };
}
type Session = ReturnType<typeof session>;

const fileOf = ({ name, bytes }: SavedFile) => new File([bytes as BlobPart], name);
const message = ({ file }: Session) => file.state.get().message;
const numbers = ({ runs }: Session) => runs().map(({ snapshot }) => snapshot.number);
const NAME = 'losat-session-20261231-054000.losat-session.gz';

/** A session of a titled search, a run of WindowMasker and a second search, saved. */
async function savedOne(): Promise<Session & { file1: File }> {
  const one = session();
  await one.search({ title: 'My search', query: { text: '>query one\nACGTACGT\n' } });
  const tool = await one.coordinator.enqueueTool(toolRequest);
  await one.ended(tool.runId!);
  await one.search();
  await one.file.save();
  return { ...one, file1: fileOf(one.saved[0]!) };
}

describe('Save session and Open session', () => {
  it('show in another session what the first one had, and say what the file does not have', async () => {
    const one = await savedOne();
    expect(one.saved.map(({ name }) => name)).toEqual([NAME]);
    expect(message(one)).toEqual({ kind: 'partial', text: expect.stringMatching(/^Saved losat-session-20261231-054000\.losat-session\.gz \(.+\) with Runs 1 and 3\.$/), lists: [{ title: 'Not saved:', items: ['1 run of a tool'] }] });
    const two = session();
    await two.file.open(one.file1);
    expect(message(two)).toEqual({ kind: 'info', text: `Opened Runs 1 and 3 from ${NAME}.`, lists: [] });
    const before = one.runs().filter((run) => run.snapshot.kind !== ('tool' as never));
    expect(two.shown).toEqual([two.runs()[1]!.snapshot.runId]);
    for (const [k, opened] of two.runs().entries()) {
      const { snapshot, record, result } = before[k]!;
      expect(opened.status).toBe('completed');
      expect(opened.opened).toEqual({ name: NAME, savedAt: new Date(2026, 11, 31, 5, 40).getTime() });
      expect(opened.snapshot).toMatchObject({ number: snapshot.number, argv: snapshot.argv, query: { bytes: snapshot.query.bytes, name: snapshot.query.name } });
      expect(opened.snapshot.title).toBe(snapshot.title);
      expect(opened.record).toEqual(record);
      expect({ ...opened.result, runId: '' }).toEqual({ ...result, runId: '' });
      for (const output of [0, 6, 7] as const) expect(await two.coordinator.readOutput(opened.snapshot.runId, output)).toBe(await one.coordinator.readOutput(snapshot.runId, output));
    }
    await two.search();
    expect(numbers(two)).toEqual([1, 3, 4]);
  });

  it('add the runs of a file to those of the page under free numbers, also beside a search that is being queued', async () => {
    const { file1 } = await savedOne();
    const two = session();
    await two.search();
    const queued = two.coordinator.enqueue(request);
    await two.file.open(file1);
    await two.ended((await queued).runId!);
    expect(new Set(numbers(two)).size).toBe(4);
    expect(message(two)?.text).toBe(`Opened Runs 3 and 4 from ${NAME}. Run 1 of the file is Run 4 here.`);
    await two.search();
    expect(numbers(two)).toEqual([1, 2, 4, 3, 5]);
  });

  it('keep the -conffile of a run for the formats made of it', async () => {
    const { coordinator, search, runs } = session();
    const runId = await search();
    // The FakeEngine reads no -conffile.
    (coordinator as unknown as { conffiles: Map<string, Blob> }).conffiles.set(runId, new Blob(['[BLAST]\n']));
    const saved = await coordinator.savedRun(runs()[0] as Required<RunView>);
    expect(new TextDecoder().decode(saved.conffile)).toBe('[BLAST]\n');
    const conffile = { name: 'my.ncbirc', fileName: 'my.ncbirc', size: 8, sha256: '' };
    await coordinator.addOpened(() => [{ ...saved, snapshot: { ...saved.snapshot, runId: 'opened', number: 2, conffile }, result: runs()[0]!.result! }], { name: 'a.gz', savedAt: 0 });
    const reads = coordinator.archiveReadsOf('opened')!;
    expect(reads.conffile).toBe('my.ncbirc');
    expect(await reads.files.find(({ name }) => name === 'my.ncbirc')!.file.text()).toBe('[BLAST]\n');
  });

  it('keep the names of the files that could not be checked for changes, and read no file again for an opened run', async () => {
    const form = settingsForm();
    form.draft.setPaste('query', '>q\nACGTACGT\n');
    const disk = new DiskFile('>s\nACGTACGT\n', 's.fa');
    form.draft.addFiles('subject', [disk]);
    await form.draft.idle();
    await form.search();
    disk.busy = 2;
    await form.search();
    const one = session({}, form);
    const checked = one.runs().map(({ record }) => record);
    expect(checked.map(({ uncheckedFiles }) => uncheckedFiles)).toEqual([undefined, ['s.fa']]);
    await one.file.save();
    const form2 = settingsForm();
    const two = session({}, form2);
    await two.file.open(fileOf(one.saved[0]!));
    expect(two.runs().map(({ record }) => record)).toEqual(checked);
    // Edit Search gives the text of the file back, which the page holds: its searches have no file to read.
    const compared = vi.spyOn(SourceFile.prototype, 'compared');
    await form2.files.edit(two.runs()[1]!.snapshot);
    expect(form2.files.state.get().message).toBeUndefined();
    await form2.draft.idle();
    for (const time of [1, 2]) expect((await form2.search())[0]!.subject.sha256, `search ${time}`).toBe(one.runs()[0]!.snapshot.subject.sha256);
    expect(compared).not.toHaveBeenCalled();
    expect(two.runs().at(-1)!.record.fileWait).toBeUndefined();
    compared.mockRestore();
  });

  it('leave the session as it was where the file is cut', async () => {
    const one = await savedOne();
    const two = session();
    await two.search();
    const stored = two.store.usage();
    await two.file.open(new File([await one.file1.slice(0, -20).arrayBuffer()], 'cut.gz'));
    expect(message(two)).toMatchObject({ kind: 'error', text: expect.stringMatching(/^cut\.gz was not opened\. This is not a LOSAT Web session file, or it is damaged or incomplete/) });
    expect(numbers(two)).toEqual([1]);
    expect(two.shown).toEqual([]);
    expect(two.store.usage()).toBe(stored);
  });

  it('open a run without the sequences that its file does not have, say so, and save it again', async () => {
    const one = await savedOne();
    const run = await one.coordinator.savedRun(one.runs()[0] as Required<RunView>);
    const { manifest, read } = savedSession([run], { app: one.deps.app, savedAt: 0, sequences: false });
    const pieces: BlobPart[] = [];
    const blocks = writeSession(manifest, async (block, start, end) =>
      block.block.kind === 'stream' ? one.data.readSavedStream(run.snapshot.runId, block.block.stream, start, end) : read(block, start, end),
    );
    for await (const piece of browserCompression.gzip(blocks)) pieces.push(piece as BlobPart);
    const lacks = ['the sequences of the query losat-run1', 'the sequences of the subject losat-run1'].map((text) => expect.stringContaining(text));
    let file = new File(pieces, 'names.gz');
    for (let round = 0; round < 2; round++) {
      const two = session();
      await two.file.open(file);
      expect(message(two)).toMatchObject({ kind: 'partial', text: 'Opened Run 1 from names.gz.', lists: [{ title: 'Not in the file:', items: lacks }] });
      await expect(two.coordinator.exportInput(two.runs()[0]!.snapshot.runId, 'query')).rejects.toThrow('run 1 was opened from a session file, which does not have the sequences of its query');
      await two.file.save();
      expect(message(two)?.lists).toEqual([{ title: 'Not in the file:', items: lacks }]);
      file = new File([two.saved[0]!.bytes as BlobPart], 'names.gz');
    }
    expect(noSequences(1, 'query', { size: 1, why: 'x' })).toBe('run 1 was opened from a session file, and this LOSAT Web does not read the sequences of its query as the run did: x');
  });

  it('open a run whose sequences are read otherwise here, without them, and say why', async () => {
    const { file1 } = await savedOne();
    const two = session();
    const index = two.data.indexInput.bind(two.data);
    two.data.indexInput = (reader) => index(reader, new Blob(['>other\nACG\n']));
    await two.file.open(file1);
    // The file has them: another list than what it lacks.
    expect(message(two)?.lists).toEqual([{ title: 'In the file, but this LOSAT Web does not read them as the run did:', items: expect.any(Array) }]);
    expect(message(two)?.lists[0]!.items).toHaveLength(4);
    expect(message(two)?.lists[0]!.items[0]).toMatch(/^the sequences of the query losat-run1\S* of Run 1: ./);
    await expect(two.coordinator.exportInput(two.runs()[0]!.snapshot.runId, 'query')).rejects.toThrow(/does not read the sequences of its query as the run did/);
  });

  /** The steps at which the work waits: the calls of the Data worker and the coordinator, the last of the outputs among them. */
  const steps = async (file1: File) => {
    const counted = session();
    const append = vi.spyOn(counted.data, 'appendSavedRun');
    await counted.file.open(file1);
    return [['savedRun', 1], ['readSavedStream', 1], ['openSavedRuns', 1], ['appendSavedRun', 1], ['appendSavedRun', append.mock.calls.length], ['indexInput', 1], ['takeSavedRuns', 1], ['addOpened', 1]] as const;
  };

  it('end at once with Cancel at a call that does not answer, and leave nothing once it does', async () => {
    const { file1 } = await savedOne();
    for (const [step, at] of await steps(file1)) {
      const two = session();
      await two.search();
      const stored = two.store.usage();
      const owner = (step in two.data ? two.data : two.coordinator) as unknown as Record<string, (...args: unknown[]) => Promise<unknown>>;
      const call = owner[step]!.bind(owner);
      let calls = 0;
      let answer = (): void => undefined;
      owner[step] = async (...args) => {
        if (++calls !== at) return call(...args);
        const wait = new Promise<void>((resolve) => (answer = resolve));
        // The Data worker asks the browser for its room, and has the runs only then.
        if (step === 'openSavedRuns') return wait.then(() => call(...args));
        // It does the work, and its answer waits.
        const done = call(...args);
        await wait;
        return done;
      };
      const saving = step === 'savedRun' || step === 'readSavedStream';
      const ended = saving ? two.file.save() : two.file.open(file1);
      if (step === 'addOpened') {
        // Its turn after a search that is being queued.
        (two.coordinator as unknown as { enqueueTurn: Promise<unknown> }).enqueueTurn = new Promise<void>((resolve) => (answer = resolve));
        owner[step] = (...args) => (calls++, call(...args));
      }
      await vi.waitFor(() => expect(calls, step).toBe(at));
      expect(two.file.state.get().work, step).toBeDefined();
      two.file.cancel();
      await ended;
      expect(two.file.state.get(), step).toEqual({ started: saving ? 'save' : 'open' });
      answer();
      await vi.waitFor(() => expect(two.store.usage(), step).toBe(stored));
      await new Promise((resolve) => setTimeout(resolve, 5));
      expect([two.store.usage(), (two.data as unknown as { runs: Map<string, unknown> }).runs.size, two.saved.length], step).toEqual([stored, 1, 0]);
      expect(numbers(two), step).toEqual([1]);
      expect(two.shown).toEqual([]);
      // The buttons work again.
      owner[step] = call;
      await two.file.open(file1);
      expect(message(two)?.kind, step).toBe('info');
    }
  });

  it('end at once with Cancel while a read of the file does not answer', async () => {
    const two = session();
    let cancelled = false;
    const file = Object.assign(new File([], 'cloud.gz'), { stream: () => new ReadableStream({ cancel: () => void (cancelled = true) }) });
    const opening = two.file.open(file as File);
    await new Promise((resolve) => setTimeout(resolve, 5));
    expect(two.file.state.get().work?.text).toBe('Opening cloud.gz');
    two.file.cancel();
    await opening;
    expect(two.file.state.get()).toEqual({ started: 'open' });
    await vi.waitFor(() => expect(cancelled).toBe(true));
  });

  it('remove the stored runs where the session cannot take them', async () => {
    const { file1 } = await savedOne();
    const two = session();
    two.coordinator.addOpened = () => Promise.reject(new Error('no'));
    await two.file.open(file1);
    expect(message(two)?.text).toBe(`${NAME} was not opened. no`);
    expect(two.store.usage()).toBe(0);
  });

  it.each(['discardSavedRuns', 'deleteRun'] as const)('remove the other stored runs where %s fails once', async (step) => {
    const { file1 } = await savedOne();
    const two = session();
    const stored: number[] = [];
    // The runs are committed, or the last of them is not whole.
    if (step === 'deleteRun') two.coordinator.addOpened = () => (stored.push(two.store.usage()), Promise.reject(new Error('no')));
    else two.data.takeSavedRuns = () => (stored.push(two.store.usage()), Promise.reject(new Error('no')));
    const deleted = vi.spyOn(two.data, 'deleteRun');
    const removal = vi.spyOn(two.data, step).mockRejectedValueOnce(new Error('the browser refused'));
    await two.file.open(file1);
    // Why the file was not opened is what the page says.
    expect(message(two)?.text).toBe(`${NAME} was not opened. no`);
    expect(removal).toHaveBeenCalled();
    expect(deleted).toHaveBeenCalledTimes(2);
    // The run whose own removal failed stays stored; no other does.
    const left = (two.data as unknown as { runs: Map<string, unknown> }).runs.size;
    expect(left).toBe(step === 'deleteRun' ? 1 : 0);
    expect(two.store.usage()).toBeLessThan(stored[0]!);
    if (step === 'discardSavedRuns') expect(two.store.usage()).toBe(0);
  });

  it('count a piece of the file once it is stored, and the reading of the texts, and reach the end with the runs', async () => {
    const { file1 } = await savedOne();
    const two = session();
    const seen: string[] = [];
    const said = (step: string, call: (...args: never[]) => Promise<unknown>) => async (...args: never[]) => {
      seen.push(`${step} ${two.file.state.get().work!.percent}`);
      return call(...args);
    };
    for (const step of ['appendSavedRun', 'indexInput', 'takeSavedRuns'] as const) Object.assign(two.data, { [step]: said(step, two.data[step].bind(two.data) as never) });
    await two.file.open(file1);
    const of = (step: string) => seen.filter((one) => one.startsWith(step)).map((one) => Number(one.split(' ')[1]));
    // The gzip data comes in one piece, and the bar moves with what is stored of it.
    expect(of('appendSavedRun')[0]).toBeLessThan(10);
    expect(new Set(of('appendSavedRun')).size).toBeGreaterThan(5);
    expect(Math.max(...of('appendSavedRun'))).toBeLessThan(of('indexInput')[0]!);
    expect(of('indexInput')[0]!).toBeLessThan(of('indexInput').at(-1)!);
    expect(of('takeSavedRuns')).toEqual([99]);
  });

  it('save the other runs where the outputs of one are gone, and nothing where all are', async () => {
    const one = session();
    const gone = await one.search();
    await one.search();
    const streams = one.data.savedStreams.bind(one.data);
    one.data.savedStreams = (runId) => (runId === gone ? Promise.reject(new Error('the browser removed them')) : streams(runId));
    await one.file.save();
    expect(message(one)).toMatchObject({ text: expect.stringMatching(/with Run 2\.$/), lists: [{ title: 'Could not be saved:', items: ['Run 1: the browser removed them'] }] });
    one.data.savedStreams = () => Promise.reject(new Error('gone'));
    await one.file.save();
    expect(message(one)).toMatchObject({ kind: 'error', text: 'The session was not saved: no run of it can be in a session file.', lists: [{ title: 'Could not be saved:', items: ['Run 1: gone', 'Run 2: gone'] }] });
    expect(one.saved).toHaveLength(1);
  });

  it('say of each run what the file does not have, under the number that it has on the page', async () => {
    const one = session();
    await one.search();
    await one.search();
    const { coordinator } = one;
    const savedRun: SessionFileDeps['coordinator']['savedRun'] = async (view) => {
      const run = await coordinator.savedRun(view);
      return run.snapshot.number === 1 ? { ...run, madeOutputs: 2 } : { ...run, snapshot: { ...run.snapshot, argv: ['blastn'] } };
    };
    const work = sessionFileWork({ ...one.deps, coordinator: { state: coordinator.state, savedRun, addOpened: coordinator.addOpened.bind(coordinator) } });
    const { signal } = new AbortController();
    const said = await work.save(() => undefined, signal);
    expect(said.lists).toEqual([
      { title: 'Could not be saved:', items: [expect.stringMatching(/^Run 2: its argv/)] },
      { title: 'Not in the file:', items: ['2 outputs that blast_formatter made of Run 1'] },
    ]);
    expect((await work.open(fileOf(one.saved[0]!), () => undefined, signal)).lists).toEqual([{ title: 'Not in the file:', items: ['2 outputs that blast_formatter made of Run 3'] }]);
  });

  it('save the other runs where one cannot be written', async () => {
    const one = session();
    await one.search();
    await one.search();
    const savedRun = one.coordinator.savedRun.bind(one.coordinator);
    one.coordinator.savedRun = async (view) => {
      const run = await savedRun(view);
      return run.snapshot.number === 1 ? { ...run, record: { ...run.record, shownIds: { ...run.record.shownIds!, foundIds: { 0: 'x' } } } } : run;
    };
    await one.file.save();
    expect(message(one)?.text).toMatch(/with Run 2\.$/);
    expect(message(one)?.lists).toEqual([{ title: 'Could not be saved:', items: ['Run 1: its subject record 0 was found as a query without its length'] }]);
  });

  it('store nothing where the browser has no room for the runs', async () => {
    const { file1 } = await savedOne();
    const two = session();
    let stored = 0;
    two.data.openSavedRuns = () => Promise.reject(new Error('Not enough temporary storage.'));
    two.data.appendSavedRun = () => (stored++, Promise.resolve());
    await two.file.open(file1);
    expect(message(two)?.text).toBe(`${NAME} was not opened. Not enough temporary storage.`);
    expect(stored).toBe(0);
  });

  it('count the outputs made of a run, without the text that the results screen made, and wait for the runs being queued', async () => {
    const { coordinator, search, runs } = session();
    const runId = await search();
    const made = (coordinator as unknown as { made: Map<string, unknown> }).made;
    const job = { runId, alignments: undefined, settled: { made: {} } };
    for (const [k, one] of [job, { ...job, alignments: 5 }, { ...job, settled: undefined }, { ...job, settled: { error: 1 } }, { ...job, runId: 'other' }].entries()) made.set(`${k}`, one);
    expect((await coordinator.savedRun(runs()[0] as Required<RunView>)).madeOutputs).toBe(1);
    made.clear();
    const queued = coordinator.enqueue(request);
    let taken: ReadonlySet<number> = new Set();
    await coordinator.addOpened((numbers) => ((taken = numbers), []), { name: 'a.gz', savedAt: 0 });
    expect([...taken]).toEqual([1, 2]);
    await queued;
  });

  it('say how far they are, one at a time, and that their part of LOSAT did not load', async () => {
    let end!: () => void;
    const seen: unknown[] = [];
    const work: SessionFileWork = {
      save: async (progress) => {
        progress(45, 200, 100);
        await new Promise<void>((resolve) => (end = resolve));
        progress(300, 200, 100);
        return { kind: 'info', text: 'Saved.', lists: [] };
      },
      open: () => Promise.reject(new Error('not called')),
    };
    const file = new SessionFile(() => Promise.resolve(work));
    file.state.subscribe(({ work: now }) => seen.push(now?.percent));
    const saving = file.save();
    await new Promise((resolve) => setTimeout(resolve));
    const html = (await renderHtml(SessionFileActions, { session: file, runs: [] })).replaceAll('<!--[-->', '').replaceAll('<!--]-->', '');
    expect(html).toContain('Saving the session…');
    expect(html).toContain('22 % of 100\u00a0bytes');
    await file.open(new File([], 'x'));
    end();
    await saving;
    expect(seen).toEqual([0, 22, 100, undefined]);
    expect(file.state.get().message?.text).toBe('Saved.');
    const unloaded = new SessionFile(() => Promise.reject(new TypeError('Failed to fetch')));
    await unloaded.save();
    expect(unloaded.state.get().message?.text).toBe('The session was not saved. The part of LOSAT that does it could not be loaded. Check the connection, then try again.');
  });

  it('name runs and what a file lacks of them', () => {
    expect([[2], [2, 1], [1, 2, 3, 5, 8, 7]].map(runsText)).toEqual(['Run 2', 'Runs 1 and 2', 'Runs 1 to 3, 5, 7 and 8']);
    const lacks = (item: Lack['item'], ...numbers: number[]) => numbers.map((number) => ({ number, item }));
    const db = { what: 'database', name: 'mydb/nr' } as const;
    const files = { what: 'files', files: [{ flag: '-in_pssm', name: 'a.asn' }, { flag: '-gilist', name: 'b' }] } as const;
    expect(lackLines([
      ...lacks(db, 2, 1, 3), ...lacks({ ...db, madeBy: 4 }, 5), ...lacks({ ...db, repeats: true }, 5), ...lacks(files, 1, 3),
      ...lacks({ what: 'made-outputs', count: 1 }, 2),
    ])).toEqual([
      'the database mydb/nr of Runs 1 to 3, which other output formats and the letters of the sequences need',
      'the database mydb/nr of Run 5 (made by Run 4 on this page: download its files to keep it), which other output formats and the letters of the sequences need',
      'the repeats database mydb/nr of Run 5, which searching again needs',
      'the files of Runs 1 and 3 that searching again needs: -in_pssm a.asn, -gilist b',
      '1 output that blast_formatter made of Run 2',
    ]);
    // Many of one kind are counted.
    const many = Array.from({ length: 30 }, (_, k) => k + 1);
    expect(lackLines(many.flatMap((k) => [...lacks({ what: 'sequences', role: 'query', name: `q${k}`, size: 1 }, k), ...lacks({ ...db, name: `db${k}`, madeBy: 40 }, k), ...lacks({ what: 'files', files: [{ flag: '-in_pssm', name: `${k}` }] }, k), ...lacks({ what: 'made-outputs', count: 2 }, k)]))).toEqual([
      'the sequences of 30 inputs of Runs 1 to 30',
      'the 30 databases of Runs 1 to 30 (made on this page: download their files to keep them), which other output formats and the letters of the sequences need',
      'the files of Runs 1 to 30 that searching again needs: those of -in_pssm',
      '60 outputs that blast_formatter made of Runs 1 to 30',
    ]);
    // Their options are named, each once.
    const flags = ['-gilist', '-window_masker_taxid', '-gilist', '-conffile', '-gilist', '-gilist'];
    expect(lackLines(flags.flatMap((flag, k) => lacks({ what: 'files', files: [{ flag, name: `${k}` }] }, k + 1)))).toEqual([
      'the files of Runs 1 to 6 that searching again needs: those of -gilist, -window_masker_taxid and -conffile',
    ]);
  });

  it('name every run that was refused, first, and count the others by kind', () => {
    const refused = Array.from({ length: 25 }, (_, k) => ({ number: 25 - k, problem: 'gone' }));
    const { kind, lists } = savedMessage('Saved.', { refused, without: [...Array<'cancelled'>(22).fill('cancelled'), 'failed', 'tool', 'tool'] }, []);
    expect(kind).toBe('partial');
    expect(lists[0]).toEqual({ title: 'Could not be saved:', items: refused.map((_, k) => `Run ${k + 1}: gone`) });
    expect(lists[1]).toEqual({ title: 'Not saved:', items: ['22 cancelled runs', '1 failed run', '2 runs of tools'] });
  });

  it('say which numbers changed, in the order of both', async () => {
    expect(openedMessage('a.gz', [[1, 1], [2, 2]], []).text).toBe('Opened Runs 1 and 2 from a.gz.');
    expect(openedMessage('a.gz', [[1, 8], [2, 9], [5, 10], [7, 7]], []).text).toBe('Opened Runs 7 to 10 from a.gz. Runs 1, 2 and 5 of the file are Runs 8 to 10 here.');
    // A file whose runs are not by number: the lower number gets the lower one.
    const { file1 } = await savedOne();
    const one = session();
    await one.search();
    await one.file.open(file1);
    await one.file.save();
    expect(numbers(one)).toEqual([1, 4, 3]);
    const two = session();
    for (let k = 0; k < 4; k++) await two.search();
    await two.file.open(fileOf(one.saved[0]!));
    expect(numbers(two)).toEqual([1, 2, 3, 4, 5, 7, 6]);
    expect(message(two)?.text).toBe(`Opened Runs 5 to 7 from ${NAME}. Runs 1, 3 and 4 of the file are Runs 5 to 7 here.`);
  });

  it('are told once, at the start and at the end, and the message goes when it is closed', async () => {
    let end!: () => void;
    const lists = [{ title: 'Not saved:', items: ['1 failed run'] }];
    const file = new SessionFile(() => Promise.resolve({ save: () => new Promise((resolve) => (end = () => resolve({ kind: 'partial', text: 'Saved.', lists }))), open: () => Promise.reject(new Error('damaged')) }));
    const state = shallowRef(file.state.get());
    file.state.subscribe((now) => (state.value = now));
    const scope = effectScope();
    scope.run(() => announceSessionFile(state));
    const before = told.status.value.key;
    const saving = file.save();
    await vi.waitFor(() => expect(told.status.value.text).toBe('Saving the session…'));
    file.dismiss();
    expect(file.state.get().work).toBeDefined();
    end();
    await saving;
    await vi.waitFor(() => expect(told.status.value.text).toBe('Saved. Not saved: 1 failed run.'));
    // The panel comes and goes with its tab, and tells nothing.
    expect(await renderHtml(SessionFileActions, { session: file, runs: [] })).toContain('Close');
    await new Promise((resolve) => setTimeout(resolve));
    expect(told.status.value.key).toBe(before + 2);
    file.dismiss();
    // The page gives the focus to the button of what was started, also after the panel came back.
    expect(file.state.get()).toEqual({ started: 'save' });
    await file.open(new File([], 'x.gz'));
    await vi.waitFor(() => expect(told.alert.value.text).toBe('x.gz was not opened. damaged'));
    scope.stop();
  });
});

describe('an input that an opened run only names', () => {
  it('never reaches an engine, and Run details says its size', async () => {
    const one = session();
    await one.search();
    const [run] = one.runs();
    const query = { ...run!.snapshot.query, bytes: new Uint8Array(), notHeld: { size: 123_456 } };
    expect(() => engineInput(query)).toThrow(/are not in this session/);
    expect(engineInput(run!.snapshot.query).bytes).toBe(run!.snapshot.query.bytes);
    const counts = { name: 'wm.obinary', size: 1, lastModified: 1, ends: 'x' } as CountsSnapshot;
    expect(() => engineCounts(counts)).toThrow('the counts file wm.obinary is not in this session');
    const opened = { ...run!, snapshot: { ...run!.snapshot, query }, opened: { name: 'a.gz', savedAt: 0 } };
    const loaded = { run: opened, description: await new FakeEngine().describe('blastn'), messages: run!.record.messages ?? { stream: 'stderr' }, diagnostics: 'x' };
    const html = await renderHtml(RunDetails, { run: opened, loaded });
    expect(html).toContain('123.5\u00a0kB');
    expect(html).toContain('a.gz</span>, saved ');
    const database = { name: 'mydb', kind: 'nucl' as const, fileCount: 3, totalBytes: 1, files: [], taxdb: false, sqlite: false };
    const ofDatabase = async (notHeld?: true) => renderHtml(RunDetails, { run: { ...opened, snapshot: { ...opened.snapshot, database: { ...database, ...(notHeld && { notHeld }) } } }, loaded });
    expect(await ofDatabase(true)).toContain('not in the session file');
    expect(await ofDatabase()).not.toContain('not in the session file');
    const repeats = await renderHtml(RunDetails, { run: { ...opened, snapshot: { ...opened.snapshot, filteringDb: { ...database, notHeld: true } } }, loaded });
    expect(repeats).toMatch(/Repeats database.*not in the session file/s);
    const origin = { kind: 'made', taxid: 9606, made: { run: 3, argv: [], inputs: [], engineBuild: 'x', madeAt: 0 } };
    const counted = { ...opened, record: { ...opened.record, windowMasker: { name: 'wm', size: 1, sha256: 'x', ends: 'x', retained: false, loadMs: 1, origin } } } as unknown as RunView;
    expect(await renderHtml(RunDetails, { run: counted, loaded })).toContain('made in the browser that ran the search by run 3');
  });
});
