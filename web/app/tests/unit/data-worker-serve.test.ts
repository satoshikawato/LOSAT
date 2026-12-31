// The Data worker reads a source while the browser is still opening the site's storage (line WUX, 2026-12-06). Before,
// it served no call until the session had started (its Web Lock, the OPFS root and tmp/, the check of its directory) and
// examples/ and windowmasker/ had opened: a pasted query, kept as a File in memory, stayed "Reading the records…" for
// 3-21 s in Firefox on a busy disk, and past 30 s the e2e tests' wait for it ran out. The calls that use the storage
// still wait for it, in the order they came, and a start that fails still answers them as before. No call is answered
// before the session's lock is known: the page learns from it that the worker ended (gateway.ts).
import { describe, expect, it } from 'vitest';
import { RunOutputWriter, sha256Hex } from 'losat';
import { recordKeyList, type FastaReader } from 'losat/domain';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import {
  beginDataSession,
  REFUSED_REASON,
  SESSION_LOCK_PREFIX,
  StorageRefusedError,
  type DataSession,
  type DataSessionStart,
  type OpfsAccess,
  type SessionLocks,
} from '../../src/infra/data/session';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import {
  COUNTS_STORE_METHODS,
  DATA_WORKER_METHODS,
  DATA_WORKER_NEEDS,
  EXAMPLE_STORE_METHODS,
  type DataWorkerApi,
  type DataWorkerNeed,
  type RunOutputPost,
} from '../../src/infra/data-worker/methods';
import { rpcClient, type RpcEndpoint } from '../../src/infra/data-worker/rpc';
import { serveDataWorker, type DataWorkerParts } from '../../src/infra/data-worker/serve';
import { NO_COUNTS, NO_EXAMPLES, sessionParts } from '../../src/infra/data-worker/session-parts';
import type { CountsStore } from '../../src/ports/counts';
import { isInputTooLarge } from '../../src/ports/data';
import type { ExampleStore } from '../../src/ports/example';
import { NodeInflater } from './support/node-inflater';

const encoder = new TextEncoder();
const decoder = new TextDecoder();
const THREE = '>a one\nACGT\nAC\n>b\nGG\n>c three\nTTT';
const NUCLEOTIDE: FastaReader = { program: 'blastn', role: 'query', dataLoaders: true, parseDeflines: false };

function deferred<T = void>() {
  let resolve!: (value: T) => void;
  let reject!: (reason: unknown) => void;
  const promise = new Promise<T>((yes, no) => {
    resolve = yes;
    reject = no;
  });
  return { promise, resolve, reject };
}

/** Whether `promise` has settled, read after the calls before it had their turn (`turns`). */
function track(promise: Promise<unknown>): { settled: boolean } {
  const state = { settled: false };
  promise.then(
    () => (state.settled = true),
    () => (state.settled = true),
  );
  return state;
}

/** The error that `call` rejects with; a call that resolves fails the test. */
const rejection = (call: Promise<unknown>): Promise<Error> =>
  call.then(
    () => {
      throw new Error('the call was answered');
    },
    (e: unknown) => e as Error,
  );

/** Lets every message and continuation that is due run: the page's and the worker's ends post with a microtask between. */
const turns = () => new Promise((resolve) => setTimeout(resolve, 20));

/**
 * The page's and the worker's ends of a worker, wired asynchronously with structuredClone and transfer (rpc.test.ts). The
 * post of a result that `refused` picks throws what Chromium threw for the record table of 9 million reads (line
 * WPUB-DB-READ, 2026-12-22). A message that `unreadable` picks arrives without its data, as Chromium gives one that it cannot read.
 */
function pair(
  refused: (value: unknown) => boolean = () => false,
  unreadable: (message: unknown) => boolean = () => false,
): [RpcEndpoint, RpcEndpoint] {
  const left = new EventTarget();
  const right = new EventTarget();
  const make = (self: EventTarget, peer: EventTarget): RpcEndpoint => ({
    postMessage: (message, transfer) => {
      const { value } = message as { value?: unknown };
      if (value !== undefined && refused(value)) {
        throw new DOMException(
          "Failed to execute 'postMessage' on 'DedicatedWorkerGlobalScope': Data cannot be cloned, out of memory.",
          'DataCloneError',
        );
      }
      const cloned = structuredClone(message, { transfer });
      const data = unreadable(message) ? null : cloned;
      queueMicrotask(() => peer.dispatchEvent(new MessageEvent('message', { data })));
    },
    addEventListener: (type, listener) => self.addEventListener(type, listener),
  });
  return [make(left, right), make(right, left)];
}

/** Web Locks that give every lock once `granted` settles (at once by default) and keep it until its callback settles. */
function grantingLocks(granted: Promise<void> = Promise.resolve()): SessionLocks {
  return {
    request: async (_name, options, callback) => {
      await granted;
      return callback(options.ifAvailable ? null : {});
    },
  };
}
const locks = grantingLocks();

/** OPFS whose root opens when `root` settles (a browser that takes its time, or refuses), and the store it opens. */
function slowOpfs(root: Promise<void>) {
  const store = new MemoryBlockStore();
  const created: string[] = [];
  const create = store.create.bind(store);
  store.create = async (path) => {
    created.push(path);
    return create(path);
  };
  const opened: string[] = [];
  const opfs: OpfsAccess = {
    space: async () => {
      await root;
      return { list: async () => [], remove: async () => undefined };
    },
    open: async (token) => {
      opened.push(token);
      return store;
    },
  };
  return { opfs, store, created, opened };
}

/**
 * A Data worker as data-worker.ts composes it (sessionParts), on a session that starts as `start` does, and the page's
 * client of it. `stores` are what examples/ and windowmasker/ open as, once the session has reached the storage (stores
 * that keep nothing by default).
 */
function connect(
  start: DataSessionStart,
  stores: { readonly examples?: ExampleStore; readonly counts?: CountsStore } = {},
  refused?: (value: unknown) => boolean,
  unreadable?: (message: unknown) => boolean,
) {
  let token = 0;
  const [page, worker] = pair(refused, unreadable);
  const described: string[] = [];
  const control = {
    describe: async (program: string) => {
      described.push(program);
      return { program };
    },
    describeTool: async () => ({}),
    start: async () => ({}),
    validate: async () => ({}),
    strategyInputs: async () => ({}),
  } as unknown as DataWorkerParts['control'];
  const parts = sessionParts(
    start,
    {
      scanner: new FakeScanner(),
      inflater: new NodeInflater(),
      checker: new FakeInputChecker(),
      letters: new FakeLetterReader(),
      digest: sha256Hex,
      newToken: () => `token-${++token}`,
    },
    { examples: async () => stores.examples ?? NO_EXAMPLES, counts: async () => stores.counts ?? NO_COUNTS },
  );
  serveDataWorker(worker, { ...parts, whole: { inflateFile: async (file) => file }, control });
  const client = rpcClient<DataWorkerApi>(page, DATA_WORKER_METHODS);
  // The sink of a run, as gateway.ts makes it: its messages go to the worker beside the calls.
  const sink = (runId: string) => ({
    postMessage: (message: unknown, transfer: Transferable[]) => {
      const post = { type: 'run-output', runId, message } as RunOutputPost;
      page.postMessage(post, transfer);
    },
  });
  return { client, sink, described };
}

describe('the Data worker while the storage opens', () => {
  it('reads a source while the storage is still opening, and answers the calls that use the storage once it has opened', async () => {
    const root = deferred();
    const { opfs, opened } = slowOpfs(root.promise);
    const { client, described } = connect(beginDataSession({ token: 'tab', locks, opfs }));
    const status = track(client.storageInfo());
    const life = track(client.lifeLock());
    const saved = track(client.readExample('pdbaa', 'https://example.org/pdbaa.fa'));
    const kept = track(client.listCounts());

    // The paste's reading (application/draft.ts: addSource, previewSource, indexSource) and what follows it before a run.
    const source = await client.addSource(new File([THREE], 'three.fa'));
    expect(decoder.decode(await client.previewSource(source.sourceId, 6))).toBe('>a one');
    const read: number[] = [];
    const revision = await client.indexSource(source.sourceId, NUCLEOTIDE, (bytes) => read.push(bytes));
    expect(recordKeyList(revision.records).map((record) => record.id)).toEqual(['a', 'b', 'c']);
    expect(read.at(-1)).toBe(THREE.length);
    const revised = await client.reviseDataset(revision.revisionId, [1]);
    const input = await client.buildRunInput([revised.revisionId]);
    expect(decoder.decode(input.bytes)).toBe('>a one\nACGT\nAC\n>c three\nTTT');
    expect(await client.checkInput(NUCLEOTIDE, [revised.revisionId])).toMatchObject({ ok: true });
    await client.describe('blastn');
    expect(described).toEqual(['blastn']);
    await client.dropSource(source.sourceId);

    // The storage has not opened: no call has reached it, and those that use it still wait. The session's lock, its
    // first step, is held: the page has its name.
    await turns();
    expect(opened).toEqual([]);
    expect([status.settled, saved.settled, kept.settled]).toEqual([false, false, false]);
    expect(life.settled).toBe(true);

    root.resolve();
    const info = await client.storageInfo();
    expect(info).toMatchObject({ backend: 'memory', sessionBytes: 0 });
    expect(info.fallbackReason).toBeUndefined();
    expect(await client.lifeLock()).toBe(`${SESSION_LOCK_PREFIX}tab`);
    await turns();
    expect([status.settled, life.settled, saved.settled, kept.settled]).toEqual([true, true, true, true]);
    expect(opened).toEqual(['tab']);
  });

  it('runs a call that uses the storage, asked before it opened, once it has opened, and keeps the order of the calls and of a run\'s output', async () => {
    const root = deferred();
    const { opfs, created } = slowOpfs(root.promise);
    const { client, sink } = connect(beginDataSession({ token: 'tab', locks, opfs }));
    const answered: string[] = [];
    const opening = client.openRun('run-1', [6]).then(() => answered.push('run-1'));
    const tool = client.openToolRun('tool-1').then(() => answered.push('tool-1'));
    await turns();
    expect(answered).toEqual([]);
    expect(created).toEqual([]);

    root.resolve();
    await Promise.all([opening, tool]);
    // Both made their blocks in the storage that opened, once it had, and were served in the order they came: the run
    // took the first token.
    expect(created[0]).toBe('runs/token-1/out0');
    expect(created.filter((path) => path.startsWith('tools/'))).toEqual(['tools/token-2/stdout', 'tools/token-2/stderr']);
    // The run's output, posted beside the calls after its openRun answered (gateway.ts), reaches the run in order.
    const writer = new RunOutputWriter(sink('run-1'));
    writer.write(6, encoder.encode('first '));
    writer.write(6, encoder.encode('second'));
    writer.end();
    await client.commitRun('run-1');
    expect(decoder.decode(await client.readOutput('run-1', 6))).toBe('first second');
    expect((await client.storageInfo()).sessionBytes).toBe(12);
  });

  // Item WPUB-DBREAD-MSGERR (2026-12-27): a lost `end` left the commit waiting for good, and a lost `discard` left a failed
  // output unnoticed. A lost message of anything else fails no run whose output came whole.
  it.each([
    ['end', 'the browser could not pass its last message, which can happen when memory runs out'],
    ['discard', 'the engine sent 1 chunks (6 bytes) and discarded 1 times, but 1 chunks (6 bytes) and 0 discards arrived'],
  ])("fails the commit of the run whose output's %s could not be read, and of no other", async (lost, detail) => {
    const isLost = (message: unknown) => (message as Partial<RunOutputPost>).message?.type === lost && (message as RunOutputPost).runId === 'run-2';
    const { client, sink } = connect(beginDataSession({ token: 'tab', locks, opfs: slowOpfs(Promise.resolve()).opfs }), {}, undefined, isLost);
    const writers = [];
    for (const id of ['run-1', 'run-2']) {
      await client.openRun(id, [6]);
      const writer = new RunOutputWriter(sink(id));
      writer.write(6, encoder.encode('a row\n'));
      writers.push(writer);
    }
    writers[1]!.discard(6, 'run');
    writers[1]!.end();
    // run-1 was staged, and had not ended, when the message was lost.
    writers[0]!.end();
    expect((await client.commitRun('run-1')).byteLengths[6]).toBe(6);
    expect((await rejection(client.commitRun('run-2'))).message).toBe(`The output of the run arrived incomplete: ${detail}`);
  });

  it('keeps nothing of a failed run whose `fail` could not be read, and waits for no other', async () => {
    const isLost = (message: unknown) => (message as Partial<RunOutputPost>).message?.type === 'fail';
    const { client, sink } = connect(beginDataSession({ token: 'tab', locks, opfs: slowOpfs(Promise.resolve()).opfs }), {}, undefined, isLost);
    await client.openRun('run-1', [6]);
    const writer = new RunOutputWriter(sink('run-1'));
    writer.write(6, encoder.encode('a row\n'));
    writer.fail();
    expect(await client.keepFailedRun('run-1')).toBeUndefined();
    expect((await client.storageInfo()).sessionBytes).toBe(0);
  });

  // Item WPUB-DBREAD-TABLE (2026-12-26): the page gets the record table as columns, and the worker keeps its own for the runs.
  it('answers indexSource with columns, keeps its own copy of them, and answers reviseDataset without records', async () => {
    const { client } = connect(beginDataSession({ token: 'tab', locks, opfs: slowOpfs(Promise.resolve()).opfs }));
    const source = await client.addSource(new File([THREE], 'three.fa'));
    const revision = await client.indexSource(source.sourceId, NUCLEOTIDE);
    const { count, ...columns } = revision.records;
    expect(count).toBe(3);
    // No object or string per record: every other property is a typed array.
    expect(Object.fromEntries(Object.entries(columns).map(([name, column]) => [name, (column as object).constructor.name]))).toEqual({
      idBytes: 'Uint8Array',
      idEnds: 'Float64Array',
      lengths: 'Float64Array',
      headerOffsets: 'Float64Array',
      sequenceOffsets: 'Float64Array',
      endOffsets: 'Float64Array',
      kinds: 'Uint8Array',
    });
    const all = await client.buildRunInput([revision.revisionId]);
    expect(recordKeyList(all.records)).toEqual([{ id: 'a', length: 6 }, { id: 'b', length: 2 }, { id: 'c', length: 3 }]);
    const revised = await client.reviseDataset(revision.revisionId, [0]);
    expect(revised).toMatchObject({ sourceId: source.sourceId, excluded: [0] });
    expect(revised).not.toHaveProperty('records');
    // The revision's run reads the worker's table, more than once.
    for (let run = 0; run < 2; run++) {
      const input = await client.buildRunInput([revised.revisionId]);
      expect(decoder.decode(input.bytes)).toBe('>b\nGG\n>c three\nTTT');
      expect(recordKeyList(input.records)).toEqual([{ id: 'b', length: 2 }, { id: 'c', length: 3 }]);
    }
  });

  // Line WPUB-DB-READ (2026-12-22): Chromium could not send the record table of 9 million reads to the page, whose card
  // said "This input cannot be read: Failed to execute 'postMessage' on 'DedicatedWorkerGlobalScope': Data cannot be cloned,
  // out of memory." It is the input's want of memory, whose card says so in LOSAT's words and offers to make a database.
  it('fails an input\'s call whose answer the browser has no memory to send with InputMemoryError, and another call in LOSAT\'s words', async () => {
    const { opfs } = slowOpfs(Promise.resolve());
    const refused = (value: unknown) =>
      typeof value === 'object' && value !== null && ('records' in value || (value as { program?: unknown }).program === 'blastn');
    const { client } = connect(beginDataSession({ token: 'tab', locks, opfs }), {}, refused);
    const source = await client.addSource(new File([THREE], 'three.fa'));
    const error = await rejection(client.indexSource(source.sourceId, NUCLEOTIDE));
    expect([error.name, error.message]).toEqual(['InputMemoryError', 'This input needs more memory than the browser can give.']);
    expect(isInputTooLarge(error)).toBe(true);
    const describe = await rejection(client.describe('blastn'));
    expect([describe.name, describe.message]).toEqual(['AnswerMemoryError', 'The browser had no memory to pass this answer to the page.']);
    expect(isInputTooLarge(describe)).toBe(false);
    // The worker goes on: an answer that can be sent is.
    expect(await client.describe('blastp')).toEqual({ program: 'blastp' });
  });

  it('reads a source while a refused storage is tried, then says that results are kept in memory, as before', async () => {
    const root = deferred();
    const refused = new DOMException('Security error when calling GetDirectory', 'SecurityError');
    const { opfs, opened } = slowOpfs(root.promise.then(() => Promise.reject(new StorageRefusedError(refused))));
    const { client } = connect(beginDataSession({ token: 'tab', locks, opfs }));
    const status = client.storageInfo();
    const source = await client.addSource(new File([THREE], 'three.fa'));
    expect((await client.indexSource(source.sourceId, NUCLEOTIDE)).records.count).toBe(3);

    root.resolve();
    expect(await status).toEqual({
      backend: 'memory',
      fallbackReason: REFUSED_REASON,
      fallbackError: 'SecurityError: Security error when calling GetDirectory',
      sessionBytes: 0,
      cleanup: { state: 'done', removedSessions: 0 },
    });
    expect(opened).toEqual([]);
    // The session kept its lock: the page learns from it that the worker ended (gateway.ts).
    expect(await client.lifeLock()).toBe(`${SESSION_LOCK_PREFIX}tab`);
    await client.openRun('run-1', [6]);
  });

  it('reads a source when the session cannot start, and answers every call that needs the session with its error', async () => {
    const root = deferred();
    // Its lock was held (the first step), then the rest of the start failed: not reachable today, as startDataSession
    // catches the failures of the storage and falls back to memory.
    const broken = root.promise.then((): Promise<DataSession> => Promise.reject(new Error('the session did not start')));
    const { client } = connect({
      session: broken,
      lock: Promise.resolve(`${SESSION_LOCK_PREFIX}tab`),
      reached: broken.then(
        () => true,
        () => false,
      ),
    });
    const waiting = [
      client.storageInfo(),
      client.openRun('run-1', [6]),
      client.readExample('pdbaa', 'https://example.org/pdbaa.fa'),
      client.readCounts(9606),
    ].map((call) => call.then(() => 'answered', (error: Error) => error.message));
    expect(await client.lifeLock()).toBe(`${SESSION_LOCK_PREFIX}tab`);
    const source = await client.addSource(new File([THREE], 'three.fa'));
    expect((await client.indexSource(source.sourceId, NUCLEOTIDE)).records.count).toBe(3);

    root.resolve();
    expect(await Promise.all(waiting)).toEqual(Array(4).fill('the session did not start'));
    // A source is still read after it.
    const again = await client.addSource(new File(['>d\nAC'], 'd.fa'));
    expect((await client.indexSource(again.sourceId, NUCLEOTIDE)).records.count).toBe(1);
  });

  it('answers no call before the session holds its lock, and gives the page that lock before any other answer', async () => {
    // The page watches the lock to learn that the worker ended (gateway.ts): an answer before it, then the worker's end,
    // left the page waiting for good (unavailable.spec.ts, "nothing waits for it for good", Firefox 2 of 3, 2026-12-06).
    const granted = deferred();
    const root = deferred();
    const { opfs, opened } = slowOpfs(root.promise);
    const { client } = connect(beginDataSession({ token: 'tab', locks: grantingLocks(granted.promise), opfs }));
    const answered: string[] = [];
    const life = client.lifeLock().then((name) => answered.push(`lifeLock ${name}`));
    const source = client.addSource(new File([THREE], 'three.fa')).then(() => answered.push('addSource'));
    const described = client.describe('blastn').then(() => answered.push('describe'));
    await turns();
    expect(answered).toEqual([]);

    granted.resolve();
    await Promise.all([life, source, described]);
    // The lock's name is the first answer; the others come as their work ends (a source's reading takes longer).
    expect(answered[0]).toBe(`lifeLock ${SESSION_LOCK_PREFIX}tab`);
    expect(answered.slice(1).sort()).toEqual(['addSource', 'describe']);
    // The storage is still opening: the calls that use it wait for it.
    const status = track(client.storageInfo());
    await turns();
    expect(status.settled).toBe(false);
    expect(opened).toEqual([]);
    root.resolve();
    expect(await client.storageInfo()).toMatchObject({ backend: 'memory' });
  });

  it('answers every call that DATA_WORKER_NEEDS gives the lock while the storage is held, and keeps every call that it gives the session waiting', async () => {
    // Driven by the table itself, so an entry that is wrong in either direction fails: a `lock` call set to `session`
    // stays pending, and a `session` call set to `lock` runs on a store that has not opened (its answer, or its error).
    const root = deferred();
    const { opfs, opened } = slowOpfs(root.promise);
    const { client } = connect(beginDataSession({ token: 'tab', locks, opfs }));
    const file = new File([THREE], 'three.fa');
    const command = { id: 1, op: 'commit' } as const;
    // Arguments that need no earlier state: unknown ids make a call fail, which is an answer too.
    const args: Record<(typeof DATA_WORKER_METHODS)[number], unknown[]> = {
      addSource: [file],
      indexSource: ['source-0', NUCLEOTIDE],
      reviseDataset: ['revision-0', []],
      buildRunInput: [[]],
      unchanged: [[]],
      fileAsRead: [file],
      compareFile: [file, { blockBytes: 8, marks: [] }],
      checkInput: [NUCLEOTIDE, []],
      indexInput: [NUCLEOTIDE, file],
      openResidues: [[]],
      nextResidues: ['reading-0'],
      closeResidues: ['reading-0'],
      previewSource: ['source-0', 6],
      previewFile: [file, 6],
      dropSource: ['source-0'],
      openRun: ['run-1', [6]],
      commitRun: ['run-0'],
      discardRun: ['run-0'],
      keepFailedRun: ['run-0'],
      readOutput: ['run-0', 6],
      getOutputFile: ['run-0', 13, 'run.asn', 'application/octet-stream'],
      readOutputRange: ['run-0', 6, 0, 1],
      readHits: ['run-0'],
      readHitTable: ['run-0'],
      readSubjectScores: ['run-0'],
      readSubjectTable: ['run-0'],
      readDiagnostics: ['run-0'],
      deleteRun: ['run-0'],
      savedStreams: ['run-0'],
      readSavedStream: ['run-0', 'hits', 0, 1],
      openSavedRuns: [[]],
      appendSavedRun: ['run-0', 'hits', new Uint8Array(1)],
      takeSavedRuns: [['run-0']],
      discardSavedRuns: [['run-0']],
      storageInfo: [],
      checkStoredResults: [],
      openToolRun: ['tool-0'],
      toolOutput: ['tool-0', command],
      readToolOutputRange: ['tool-0', 'stdout', 0, 1],
      getToolOutputFile: ['tool-0', 'stdout', 'stdout.txt'],
      inflateToSessionFile: [file],
      dropSessionFile: ['token-0'],
      readExample: ['pdbaa', 'https://example.org/pdbaa.fa'],
      saveExample: [{ id: 'pdbaa', url: 'https://example.org/pdbaa.fa' }, new Blob(['>a\nAC'])],
      deleteExample: ['pdbaa'],
      readCounts: [9606],
      listCounts: [],
      beginCounts: [9606, {}],
      appendCounts: ['token-0', new Uint8Array(1)],
      finishCounts: ['token-0'],
      closeCounts: ['token-0'],
      deleteCounts: [9606],
      inflateFile: [file, 1024],
      describe: ['blastn'],
      describeTool: ['makeblastdb'],
      start: [[]],
      validate: [[], {}],
      strategyInputs: [[], { name: 's.asn', file }],
      lifeLock: [],
    };
    const call = (method: (typeof DATA_WORKER_METHODS)[number]) =>
      (client[method] as (...values: unknown[]) => Promise<unknown>)(...args[method]);
    const calls = DATA_WORKER_METHODS.map((method) => {
      const state: { settled: boolean; error?: string } = { settled: false };
      call(method).then(
        () => (state.settled = true),
        (error: Error) => Object.assign(state, { settled: true, error: error.message }),
      );
      return { method, need: DATA_WORKER_NEEDS[method], state };
    });
    await turns();
    const of = (need: DataWorkerNeed) => calls.filter((one) => one.need === need);
    // The need of every method, written out from what it touches (data-service.ts: the calls that use `this.storage`; the
    // saved Example sets and counts; the rest keep nothing in the storage), not read from the table under test.
    const usesStorage = new Set<string>([
      'openRun', 'commitRun', 'discardRun', 'keepFailedRun', 'readOutput', 'getOutputFile', 'readOutputRange', 'readHits', 'readHitTable',
      'readSubjectScores', 'readSubjectTable', 'readDiagnostics', 'deleteRun', 'savedStreams', 'readSavedStream', 'openSavedRuns',
      'appendSavedRun', 'takeSavedRuns', 'discardSavedRuns', 'storageInfo', 'checkStoredResults', 'openToolRun', 'toolOutput',
      'readToolOutputRange', 'getToolOutputFile', 'inflateToSessionFile', 'dropSessionFile',
    ]);
    const expected = (method: (typeof DATA_WORKER_METHODS)[number]): DataWorkerNeed =>
      usesStorage.has(method)
        ? 'session'
        : (EXAMPLE_STORE_METHODS as readonly string[]).includes(method)
          ? 'examples'
          : (COUNTS_STORE_METHODS as readonly string[]).includes(method)
            ? 'counts'
            : 'lock';
    expect(Object.fromEntries(calls.map((one) => [one.method, one.need]))).toEqual(
      Object.fromEntries(DATA_WORKER_METHODS.map((method) => [method, expected(method)])),
    );
    expect(of('lock').length).toBeGreaterThan(0);
    expect(of('session').length).toBeGreaterThan(0);
    // With the storage held: every `lock` call has answered, and none of them reached the storage (that fails with this
    // error); none of the others has answered, and none has reached the storage.
    expect(of('lock').filter((one) => !one.state.settled).map((one) => one.method)).toEqual([]);
    expect(of('lock').filter((one) => one.state.error?.includes('has not opened yet')).map((one) => one.method)).toEqual([]);
    for (const need of ['session', 'examples', 'counts'] as const) {
      expect(of(need).filter((one) => one.state.settled).map((one) => one.method)).toEqual([]);
    }
    expect(opened).toEqual([]);
    // Once it has opened, the calls that waited run, and answer or fail on their unknown ids: none stays waiting.
    root.resolve();
    await turns();
    expect(calls.filter((one) => !one.state.settled).map((one) => one.method)).toEqual([]);
  });

  it('answers a look-up of the saved counts or Example sets that finds nothing before the check of the session\'s directory, and keeps one that finds a copy until it', async () => {
    // In Firefox on a busy machine the counts line waited for the whole start, up to 2.8 s of it for the check of
    // tmp/<token>/ (line WUX, 2026-12-09). The stores open once tmp/ has, and answer what that check cannot change.
    const checked = deferred();
    const store = new MemoryBlockStore();
    const opfs: OpfsAccess = {
      space: async () => ({ list: async () => [], remove: async () => undefined }),
      open: async () => {
        await checked.promise;
        return store;
      },
    };
    const partial = { taxid: 562, url: 'https://ftp.ncbi.nlm.nih.gov/blast/windowmasker_files/562/wmasker.obinary', lastModified: '', size: 9, savedBytes: 4, complete: false, savedAt: 0 };
    const begun: number[] = [];
    const counts: CountsStore = {
      ...NO_COUNTS,
      readCounts: async (taxid) => (taxid === 562 ? { copy: partial, origin: 'downloaded' } : undefined),
      beginCounts: async (taxid) => (begun.push(taxid), `token-${taxid}`),
    };
    const { client } = connect(beginDataSession({ token: 'tab', locks, opfs }), { counts });
    expect(await client.readCounts(9606)).toBeUndefined();
    expect(await client.listCounts()).toEqual([]);
    expect(await client.readExample('pdbaa', 'https://example.org/pdbaa.fa')).toBeUndefined();
    const saved = track(client.readCounts(562));
    const begin = track(client.beginCounts(9606, { url: 'u', lastModified: '', size: 9, from: 0 }));
    const status = track(client.storageInfo());
    await turns();
    expect([saved.settled, begin.settled, status.settled, begun]).toEqual([false, false, false, []]);

    checked.resolve();
    expect((await client.readCounts(562))?.copy).toEqual(partial);
    await turns();
    expect([saved.settled, begin.settled, status.settled, begun]).toEqual([true, true, true, [9606]]);
  });

  it('reads a source at once where the browser has no Web Locks, and tells the page that there is no lock to watch', async () => {
    const root = deferred();
    const { opfs } = slowOpfs(root.promise);
    const { client } = connect(beginDataSession({ token: 'tab', locks: undefined, opfs }));
    expect(await client.lifeLock()).toBeUndefined();
    const source = await client.addSource(new File([THREE], 'three.fa'));
    expect((await client.indexSource(source.sourceId, NUCLEOTIDE)).records.count).toBe(3);
  });
});
