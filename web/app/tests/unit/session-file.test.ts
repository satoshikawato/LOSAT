// "Save session" and "Open session…" (application/session-file.ts, session-file-work.ts) with the FakeEngine, the real Data
// worker's service and the real gzip: what one session saves, another shows, and what is refused or cancelled changes nothing.
import { describe, expect, it } from 'vitest';
import { sha256Hex } from 'losat';
import { Coordinator, engineCounts, engineInput, type RunView, type SearchRequest, type ToolRequest } from '../../src/application/coordinator';
import { SessionFile, type SessionFileWork } from '../../src/application/session-file';
import { notInFileText, runsText, sessionFileWork, type SessionFileDeps } from '../../src/application/session-file-work';
import { isTerminal, type CountsSnapshot, type RunStatus } from '../../src/domain/run';
import { savedSession } from '../../src/domain/saved-session-runs';
import { writeSession } from '../../src/domain/saved-session';
import { browserCompression } from '../../src/infra/browser/compression';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import RunDetails from '../../src/ui/RunDetails.vue';
import SessionFileActions from '../../src/ui/SessionFileActions.vue';
import { memoryDownloader, type SavedFile } from './support/memory-downloader';
import { NodeInflater } from './support/node-inflater';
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
function session(over: Partial<SessionFileDeps> = {}) {
  const store = new MemoryBlockStore();
  let token = 0;
  const data = new DataService({
    session: { store, cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater: new NodeInflater(),
    checker: new FakeInputChecker(),
    letters: new FakeLetterReader(),
    digest: sha256Hex,
    newToken: () => `token-${++token}`,
  });
  const newId = () => `id-${++ids}`;
  const coordinator = new Coordinator({ engine: new FakeEngine(), data, downloader: { save: () => undefined }, now: () => 1000, newRunId: newId, digest: sha256Hex });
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
    expect(message(one)).toEqual({ kind: 'partial', text: expect.stringMatching(/^Saved losat-session-20261231-054000\.losat-session\.gz \(.+\) with Runs 1 and 3\.$/), without: ['Run 2: WindowMasker · Make counts'] });
    const two = session();
    await two.file.open(one.file1);
    expect(message(two)).toEqual({ kind: 'info', text: `Opened Runs 1 and 3 from ${NAME}.`, without: [] });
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
    expect(message(two)?.text).toBe(`Opened Runs 3 and 4 from ${NAME} (Runs 1 and 3 in the file).`);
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

  it('leave the session as it was where the file is cut, or was saved without its sequences', async () => {
    const one = await savedOne();
    const two = session();
    await two.search();
    const stored = two.store.usage();
    await two.file.open(new File([await one.file1.slice(0, -20).arrayBuffer()], 'cut.gz'));
    expect(message(two)).toMatchObject({ kind: 'error', text: expect.stringMatching(/^cut\.gz was not opened\. This is not a LOSAT Web session file, or it is damaged or incomplete/) });
    const run = await one.coordinator.savedRun(one.runs()[0] as Required<RunView>);
    const { manifest, read } = savedSession([run], { app: one.deps.app, savedAt: 0, sequences: false });
    const pieces: BlobPart[] = [];
    const blocks = writeSession(manifest, async (block, start, end) =>
      block.block.kind === 'stream' ? one.data.readSavedStream(run.snapshot.runId, block.block.stream, start, end) : read(block, start, end),
    );
    for await (const piece of browserCompression.gzip(blocks)) pieces.push(piece as BlobPart);
    await two.file.open(new File(pieces, 'names.gz'));
    expect(message(two)?.text).toBe('names.gz was not opened. It was saved without its sequences, and this LOSAT Web opens only a file that has them.');
    expect(numbers(two)).toEqual([1]);
    expect(two.shown).toEqual([]);
    expect(two.store.usage()).toBe(stored);
  });

  it('do nothing after Cancel, whenever it comes', async () => {
    const { file1 } = await savedOne();
    // Every step at which the work asks the Data worker or the file.
    for (const step of ['readSavedStream', 'openSavedRuns', 'appendSavedRun', 'indexInput'] as const) {
      const two = session();
      await two.search();
      const stored = two.store.usage();
      const call = two.data[step].bind(two.data) as (...args: unknown[]) => Promise<unknown>;
      let calls = 0;
      (two.data as unknown as Record<string, unknown>)[step] = (...args: unknown[]) => {
        calls++;
        two.file.cancel();
        return call(...args);
      };
      await (step === 'readSavedStream' ? two.file.save() : two.file.open(file1));
      expect(calls, step).toBe(1);
      expect(two.file.state.get(), step).toEqual({});
      expect(two.saved).toEqual([]);
      expect(numbers(two)).toEqual([1]);
      expect(two.store.usage(), step).toBe(stored);
    }
  });

  it('save the other runs where the outputs of one are gone, and nothing where all are', async () => {
    const one = session();
    const gone = await one.search();
    await one.search();
    const streams = one.data.savedStreams.bind(one.data);
    one.data.savedStreams = (runId) => (runId === gone ? Promise.reject(new Error('the browser removed them')) : streams(runId));
    await one.file.save();
    expect(message(one)).toMatchObject({ text: expect.stringMatching(/with Run 2\.$/), without: ['Run 1 cannot be saved in a session file: the browser removed them'] });
    one.data.savedStreams = () => Promise.reject(new Error('gone'));
    await one.file.save();
    expect(message(one)).toMatchObject({ kind: 'error', text: 'The session was not saved: no run of it can be in a session file.' });
    expect(one.saved).toHaveLength(1);
  });

  it('say how far they are, one at a time, and that their part of LOSAT did not load', async () => {
    let end!: () => void;
    const seen: unknown[] = [];
    const work: SessionFileWork = {
      save: async (progress) => {
        progress(45, 200, 100);
        await new Promise<void>((resolve) => (end = resolve));
        progress(300, 200, 100);
        return { kind: 'info', text: 'Saved.', without: [] };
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
    expect(notInFileText(2, { what: 'database', name: 'mydb/nr' })).toBe('the database mydb/nr of Run 2, which other output formats and the letters of its sequences need');
    expect(notInFileText(2, { what: 'made-outputs', count: 1 })).toBe('1 output that blast_formatter made of Run 2');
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
    expect(html).toContain('a.gz, saved ');
  });
});
