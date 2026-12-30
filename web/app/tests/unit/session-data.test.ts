// The runs of session files in the Data worker (ports/data.ts SavedRunStore, infra/data/data-service.ts; the format:
// docs/web/session_file.md): a run's stored streams are read for a file, and the runs of a file are stored, checked and
// committed all or none.
import { describe, expect, it } from 'vitest';
import { RunOutputWriter, sha256Hex } from 'losat';
import { ARCHIVE_STREAM, CUSTOM_OUTPUT } from 'losat/domain';
import { DIAGNOSTICS_STREAM, HITS_STREAM, SUBJECT_SCORES_STREAM, type OutputStream } from 'losat/ports';
import { hspRecordBounds, type HspRecordBounds } from '../../src/domain/saved-hsp-records';
import { SESSION_STREAMS, writeSession, type SessionBlocks, type SessionManifest, type SessionRun, type SessionStream } from '../../src/domain/saved-session';
import { SessionFileReader } from '../../src/domain/saved-session-reader';
import { browserCompression } from '../../src/infra/browser/compression';
import type { BlockStore, BlockWriter } from '../../src/infra/data/block-store';
import { DataService, MOST_HIT_LINE_BYTES, type DataServiceDeps } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { BLOCKS, bytesOf, hsp, lines, MANIFEST, readBlock, RUN_1, RUN_2 } from './saved-session-cases';
import { NodeInflater } from './support/node-inflater';

const STREAMS: Readonly<Record<SessionStream, OutputStream>> = {
  out0: 0, out6: 6, out7: 7, outcustom: CUSTOM_OUTPUT, arch: ARCHIVE_STREAM, hits: HITS_STREAM, scores: SUBJECT_SCORES_STREAM, diagnostics: DIAGNOSTICS_STREAM,
};
const textOf = (bytes: Uint8Array): string => new TextDecoder().decode(bytes);
const MiB = 1024 * 1024;

function service(store: BlockStore = new MemoryBlockStore(), deps: Partial<DataServiceDeps> = {}): DataService {
  let token = 0;
  return new DataService({
    session: { store, cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater: new NodeInflater(),
    checker: new FakeInputChecker(),
    letters: new FakeLetterReader(),
    digest: sha256Hex,
    newToken: () => `token-${++token}`,
    ...deps,
  });
}

/** `store` with another `create`. */
const withCreate = (store: BlockStore, create: BlockStore['create']): BlockStore => ({
  backend: store.backend,
  create,
  read: (...args) => store.read(...args),
  readFile: (...args) => store.readFile(...args),
  size: (path) => store.size(path),
  removeAll: (prefix) => store.removeAll(prefix),
  usage: () => store.usage(),
});

/** Stores a run as its search does, with these texts of its streams. */
async function search(data: DataService, runId: string, texts: Partial<Record<SessionStream, string>>): Promise<void> {
  const outputs = ([CUSTOM_OUTPUT, ARCHIVE_STREAM] as const).filter((output) => texts[output === CUSTOM_OUTPUT ? 'outcustom' : 'arch'] !== undefined);
  const writer = new RunOutputWriter(await data.openRun(runId, outputs));
  for (const stream of SESSION_STREAMS) if (texts[stream]) writer.write(STREAMS[stream], bytesOf(texts[stream]));
  writer.end();
  await data.commitRun(runId);
}
/** The texts of the streams of run 1 or 2 of the cases. */
const textsOf = (run: SessionRun, position: number): Partial<Record<SessionStream, string>> =>
  Object.fromEntries(SESSION_STREAMS.flatMap((stream) => (run.blocks[stream] === undefined ? [] : [[stream, BLOCKS[`run${position}.${stream}`]!]])));

/** Loads the runs of a session file as the application does: all of them, or none and the reason. */
async function load(data: DataService, file: Blob, prefix = 'loaded'): Promise<readonly string[]> {
  const reader = new SessionFileReader();
  let manifest: SessionManifest | undefined;
  let runIds: readonly string[] = [];
  try {
    for await (const piece of browserCompression.gunzip(file)) {
      for (const event of reader.push(piece)) {
        if (event.type === 'manifest') {
          manifest = event.manifest;
          const ids = manifest.runs.map((_, k) => `${prefix}-${k + 1}`);
          await data.openSavedRuns(manifest.runs.map((run, k) => ({ runId: ids[k]!, blocks: run.blocks })));
          runIds = ids;
        } else if (event.type === 'data' && event.block.block.kind === 'stream') {
          await data.appendSavedRun(runIds[event.block.block.run - 1]!, event.block.block.stream, event.bytes.slice());
        } else if (event.type === 'run-end') {
          const problem = await data.checkSavedRun(runIds[event.run - 1]!, hspRecordBounds(manifest!, manifest!.runs[event.run - 1]!));
          if (problem !== undefined) throw new Error(`run ${event.run}: ${problem}`);
        }
      }
    }
    reader.finish();
    await data.takeSavedRuns(runIds);
    return runIds;
  } catch (error) {
    await data.discardSavedRuns(runIds);
    throw error;
  }
}
async function fileOf(parts: AsyncIterable<Uint8Array>): Promise<Blob> {
  const zipped: Uint8Array[] = [];
  for await (const part of browserCompression.gzip(parts)) zipped.push(part);
  return new Blob(zipped as BlobPart[]);
}

/** A run of `hits` alone (its other streams are empty), and its bounds. */
const hitsOnly = (hits: string): SessionBlocks => ({ out0: 0, out6: 0, out7: 0, hits: bytesOf(hits).length, scores: 0, diagnostics: 0 });
const record = (over: Readonly<Record<string, unknown>> = {}) => hsp({ out6: null, out0: null, ...over });
const bounds = (count: number, over: Partial<HspRecordBounds> = {}): HspRecordBounds => ({ count, queries: 1, subjects: 1, out0: 0, out6: 0, ...over });
const READS = (data: DataService, runId: string): readonly (() => Promise<unknown>)[] => [
  () => data.readOutput(runId, 0),
  () => data.readOutputRange(runId, 0, 0, 0),
  () => data.getOutputFile(runId, 0, 'x', 'text/plain'),
  () => data.readHits(runId),
  () => data.readHitTable(runId),
  () => data.readDiagnostics(runId),
  () => data.savedStreams(runId),
  () => data.readSavedStream(runId, 'out0', 0, 0),
];
async function expectNoRun(data: DataService, runId: string): Promise<void> {
  for (const read of READS(data, runId)) await expect(read()).rejects.toThrow(/no committed result/);
}

describe('the stored streams of a run, for a session file', () => {
  it('gives the length and any range of each stream under the names of the file', async () => {
    const data = service();
    await search(data, 'r', textsOf(RUN_1, 1));
    expect(await data.savedStreams('r')).toEqual(RUN_1.blocks);
    for (const stream of SESSION_STREAMS) {
      expect(textOf(await data.readSavedStream('r', stream, 0, RUN_1.blocks[stream]!)), stream).toBe(BLOCKS[`run1.${stream}`]);
    }
    expect(textOf(await data.readSavedStream('r', 'out0', 2, 5))).toBe('AST');
    await expect(data.readSavedStream('r', 'out0', 0, 100)).rejects.toThrow('bytes [0, 100) are not in block out0 of run r (11 bytes)');
    await expect(data.readSavedStream('r', 'out0', -1, 1)).rejects.toThrow(RangeError);
  });

  it('leaves out the streams that the run did not write', async () => {
    const data = service();
    await search(data, 'r', textsOf(RUN_2, 2));
    expect(await data.savedStreams('r')).toEqual(RUN_2.blocks);
    await expect(data.readSavedStream('r', 'arch', 0, 0)).rejects.toThrow(/does not write/);
    await expectNoRun(data, 'other');
  });
});

describe('loading the runs of a session file', () => {
  it('gives back the runs of a saved file, each stream byte for byte', async () => {
    const saving = service();
    await search(saving, 'one', textsOf(RUN_1, 1));
    await search(saving, 'two', textsOf(RUN_2, 2));
    const ids = ['one', 'two'];
    const file = await fileOf(
      writeSession(MANIFEST, (block, start, end) =>
        block.block.kind === 'stream' ? saving.readSavedStream(ids[block.block.run - 1]!, block.block.stream, start, end) : readBlock(block, start, end),
      ),
    );
    // Reads of 64 bytes, so that the lines of the HSP records lie across them.
    const store = new MemoryBlockStore();
    const data = service(store, { readChunkBytes: 64 });
    await search(data, 'searched', textsOf(RUN_2, 2));
    const [one, two] = await load(data, file);
    for (const [saved, loaded] of [['one', one!], ['two', two!]] as const) {
      const streams = await saving.savedStreams(saved);
      expect(await data.savedStreams(loaded)).toEqual(streams);
      for (const [stream, length] of Object.entries(streams) as [SessionStream, number][]) {
        expect(await data.readSavedStream(loaded, stream, 0, length), stream).toEqual(await saving.readSavedStream(saved, stream, 0, length));
      }
      expect(await data.readHits(loaded)).toEqual(await saving.readHits(saved));
      expect(await data.readHitTable(loaded)).toEqual(await saving.readHitTable(saved));
      expect(await data.readDiagnostics(loaded)).toBe(await saving.readDiagnostics(saved));
    }
    expect((await data.readHits(one!)).map((hit) => [hit.index, hit.q_idx])).toEqual([[0, 0], [1, 0], [2, 1]]);
    // An output of no bytes is one that the run has.
    expect(await data.readOutput(one!, CUSTOM_OUTPUT)).toEqual(new Uint8Array(0));
    expect(await (await data.getOutputFile(one!, ARCHIVE_STREAM, 'a.asn', 'text/plain')).text()).toBe('Blast4-archive');
    // blast_formatter reads the archive of a loaded run as of any other.
    await data.openToolRun('made', one);
    expect(await data.checkStoredResults()).toEqual({ removed: [], unreadable: [] });
    // A loaded run is deleted as any other.
    const before = store.usage();
    await data.deleteRun(one!);
    expect(store.usage()).toBe(before - SESSION_STREAMS.reduce((sum, stream) => sum + (RUN_1.blocks[stream] ?? 0), 0));
    await expectNoRun(data, one!);
  });

  it('keeps a run that is being loaded out of every other method until it is taken', async () => {
    const data = service();
    const hits = lines([record()]);
    await data.openSavedRuns([{ runId: 'r', blocks: hitsOnly(hits) }]);
    await data.appendSavedRun('r', 'hits', bytesOf(hits));
    const out = async () => {
      await expectNoRun(data, 'r');
      await expect(data.commitRun('r')).rejects.toThrow('run r is not staged');
      await expect(data.openToolRun('t', 'r')).rejects.toThrow('run r has no stored results');
      await expect(data.openRun('r', [])).rejects.toThrow('run r already exists');
      data.postRunOutput('r', { type: 'end', chunks: 0, bytes: 0 });
      await data.discardRun('r');
      expect(await data.keepFailedRun('r')).toBeUndefined();
      expect(await data.checkStoredResults()).toEqual({ removed: [], unreadable: [] });
    };
    await out();
    await expect(data.takeSavedRuns(['r'])).rejects.toThrow('run r is not loaded');
    expect(await data.checkSavedRun('r', bounds(1))).toBeUndefined();
    await out();
    await data.takeSavedRuns(['r']);
    expect(await data.readHits('r')).toHaveLength(1);
    // Once taken it is a run like the others: a later clean-up of the load leaves it alone.
    await data.discardSavedRuns(['r', 'unknown']);
    expect(await data.readHits('r')).toHaveLength(1);
    await expect(data.takeSavedRuns(['r'])).rejects.toThrow('run r is not loaded');
    await expect(data.appendSavedRun('r', 'out0', new Uint8Array(1))).rejects.toThrow('run r is not being loaded');
  });

  // Line WPUB, W6 M1 of the side branch: the check read the table, whose columns of 32 bits had made 0 of 2^32.
  it.each([
    ['a subject that 32 bits would wrap to 0', { s_idx: 2 ** 32 }, 'HSP record 2 names subject record 4294967296, but the run has 1 subject records'],
    ['a coordinate that is not a whole number', { q_start: 1.5 }, 'HSP record 2 has q_start 1.5, not a coordinate (a whole number of 1 or more)'],
    ['a rank that 32 bits would wrap to another', { rank: 2 ** 32 }, 'HSP record 2 has rank 4294967296, but the run has 2 HSP records'],
  ])('refuses %s, and keeps nothing of the run', async (_, over, message) => {
    const store = new MemoryBlockStore();
    const data = service(store);
    const hits = lines([record(), record({ index: 1, rank: 1, ...over })]);
    await data.openSavedRuns([{ runId: 'r', blocks: hitsOnly(hits) }]);
    await data.appendSavedRun('r', 'hits', bytesOf(hits));
    expect(await data.checkSavedRun('r', bounds(2))).toBe(message);
    expect(store.usage()).toBe(0);
    await expectNoRun(data, 'r');
    await expect(data.takeSavedRuns(['r'])).rejects.toThrow('run r is not loaded');
  });

  it('names the first line that is not JSON, not UTF-8 or too many, and counts the lines that are missing', async () => {
    const good = JSON.stringify(record());
    const second = JSON.stringify(record({ index: 1, rank: 1 }));
    const problem = async (hits: Uint8Array, count: number) => {
      // Reads of 100 bytes: each line of a record lies across several.
      const data = service(undefined, { readChunkBytes: 100 });
      await data.openSavedRuns([{ runId: 'r', blocks: { ...hitsOnly(''), hits: hits.length } }]);
      await data.appendSavedRun('r', 'hits', hits);
      return data.checkSavedRun('r', bounds(count));
    };
    expect(await problem(bytesOf(`${good}\n\n \t\r\n${second}`), 2)).toBeUndefined();
    expect(await problem(bytesOf(`${good}\nnot JSON\n{`), 3)).toMatch(/^HSP record 2 is not JSON \(.+\)$/);
    expect(await problem(bytesOf(`${good}\n\uFEFF${second}\n`), 2)).toMatch(/^HSP record 2 is not JSON \(.+\)$/);
    expect(await problem(new Uint8Array([...bytesOf(`${good}\n"`), 0xff, 0x22]), 2)).toMatch(/^HSP record 2 is not JSON \(.+\)$/);
    expect(await problem(bytesOf(`${good}\n${second}\n`), 1)).toBe('there are more HSP records than the 1 that the manifest gives');
    expect(await problem(bytesOf(`${good}\n`), 2)).toBe('there are 1 HSP records, but the manifest gives 2');
  });

  it('refuses a line of HSP records that is too long to be read as text, without reading it at once', async () => {
    const length = MOST_HIT_LINE_BYTES + 1;
    const letters = new Uint8Array(8 * MiB).fill(0x78);
    let longest = 0;
    const writer = { append: () => undefined, seal: () => Promise.resolve(0) } as unknown as BlockWriter;
    const store = {
      backend: 'opfs',
      create: () => Promise.resolve(writer),
      read: (_: string, __: number, bytes: number) => ((longest = Math.max(longest, bytes)), Promise.resolve(letters.subarray(0, bytes))),
      removeAll: () => Promise.resolve(),
    } as unknown as BlockStore;
    const data = service(store);
    await data.openSavedRuns([{ runId: 'r', blocks: { ...hitsOnly(''), hits: length } }]);
    for (let sent = 0; sent < length; sent += letters.length) await data.appendSavedRun('r', 'hits', letters.subarray(0, length - sent));
    expect(await data.checkSavedRun('r', bounds(1))).toBe(`HSP record 1 has ${length} bytes, more than the ${MOST_HIT_LINE_BYTES} that LOSAT Web reads`);
    expect(longest).toBe(8 * MiB);
  }, 60_000);

  it('loads none of the runs of a file when the last of three fails', async () => {
    const store = new MemoryBlockStore();
    const data = service(store);
    await search(data, 'searched', textsOf(RUN_2, 2));
    const before = store.usage();
    const three: SessionManifest = { ...MANIFEST, runs: [RUN_1, RUN_2, { ...RUN_2, number: 6 }] };
    const file = (third: string) =>
      fileOf(
        writeSession(three, (block, start, end) => {
          if (!block.name.startsWith('run3')) return readBlock(block, start, end);
          const name = block.name.replace('run3', 'run2');
          return Promise.resolve(bytesOf(name === 'run2.hits' ? third : BLOCKS[name]!).subarray(start, end));
        }),
      );
    // The same length, with an HSP of a query that the run does not have.
    const hits = BLOCKS['run2.hits']!;
    await expect(load(data, await file(hits.replace(/"q_idx":0(?=[^\n]*\n$)/, '"q_idx":1')))).rejects.toThrow('run 3: HSP record 2 names query record 1');
    for (const id of ['loaded-1', 'loaded-2', 'loaded-3']) await expectNoRun(data, id);
    expect(store.usage()).toBe(before);
    // A file that is cut short in its last run leaves none of them either.
    const whole = await file(hits);
    await expect(load(data, whole.slice(0, whole.size - 20))).rejects.toThrow();
    for (const id of ['loaded-1', 'loaded-2', 'loaded-3']) await expectNoRun(data, id);
    expect(store.usage()).toBe(before);
    // The session goes on: the same IDs can be loaded, and the run that was there is untouched.
    expect(await load(data, whole)).toHaveLength(3);
    expect(await data.readHits('searched')).toHaveLength(2);
  });

  it('commits none of the runs when one of them has not passed the check', async () => {
    const data = service();
    const hits = lines([record()]);
    await data.openSavedRuns(['a', 'b'].map((runId) => ({ runId, blocks: hitsOnly(hits) })));
    for (const runId of ['a', 'b']) await data.appendSavedRun(runId, 'hits', bytesOf(hits));
    expect(await data.checkSavedRun('a', bounds(1))).toBeUndefined();
    await expect(data.takeSavedRuns(['a', 'b'])).rejects.toThrow('run b is not loaded');
    await expectNoRun(data, 'a');
    expect(await data.checkSavedRun('b', bounds(1))).toBeUndefined();
    await data.takeSavedRuns(['a', 'b']);
    expect(await data.readHits('a')).toHaveLength(1);
  });

  it.each<[string, readonly (readonly [SessionStream, string])[], string]>([
    ['a block out of order', [['out6', 'ab']], 'bytes of block out6 of run r came where block out0 belongs'],
    ['a block that came before', [['out0', 'abc'], ['out0', 'd']], 'bytes of block out0 of run r came where block out6 belongs'],
    ['a block that the run does not have', [['out0', 'abc'], ['out6', 'ab'], ['arch', 'x']], 'bytes of block arch of run r came after its last block'],
    ['more bytes than the block has', [['out0', 'ab'], ['out0', 'cd']], 'block out0 of run r is longer than its 3 bytes'],
    ['bytes of a block of no bytes', [['out0', 'abc'], ['out6', 'ab'], ['out7', 'x']], 'block out7 of run r is longer than its 0 bytes'],
  ])('refuses %s, and keeps nothing of the run', async (_, sent, message) => {
    const store = new MemoryBlockStore();
    const data = service(store);
    await data.openSavedRuns([{ runId: 'r', blocks: { out0: 3, out6: 2, out7: 0, hits: 0, scores: 0, diagnostics: 0 } }]);
    const calls = sent.map(([stream, text]) => () => data.appendSavedRun('r', stream, bytesOf(text)));
    for (const call of calls.slice(0, -1)) await call();
    await expect(calls.at(-1)!()).rejects.toThrow(message);
    expect(store.usage()).toBe(0);
    await expect(data.appendSavedRun('r', 'out0', bytesOf('a'))).rejects.toThrow('run r is not being loaded');
    await expect(data.checkSavedRun('r', bounds(0))).rejects.toThrow('run r is not being loaded');
  });

  it.each<[string, readonly (readonly [SessionStream, string])[], string]>([
    ['a block that is cut short', [['out0', 'ab']], 'block out0 of run r has 2 of its 3 bytes'],
    ['a block that is missing', [['out0', 'abc']], 'block diagnostics of run r has 0 of its 2 bytes'],
  ])('refuses a run with %s', async (_, sent, message) => {
    const store = new MemoryBlockStore();
    const data = service(store);
    await data.openSavedRuns([{ runId: 'r', blocks: { out0: 3, out6: 0, out7: 0, hits: 0, scores: 0, diagnostics: 2 } }]);
    for (const [stream, text] of sent) await data.appendSavedRun('r', stream, bytesOf(text));
    await expect(data.checkSavedRun('r', bounds(0))).rejects.toThrow(message);
    expect(store.usage()).toBe(0);
    await expectNoRun(data, 'r');
  });

  it('refuses runs that take more than the storage has free before it stores anything', async () => {
    const store = new MemoryBlockStore({ capacityBytes: 100 });
    const data = service(store);
    await search(data, 'searched', { out0: 'x'.repeat(30) });
    const runs = (bytes: number) => [
      { runId: 'a', blocks: { ...hitsOnly(''), out0: bytes } },
      { runId: 'b', blocks: { ...hitsOnly(''), out0: 20 } },
    ];
    await expect(data.openSavedRuns(runs(51))).rejects.toMatchObject({
      name: 'StorageFullError',
      message: expect.stringMatching(/^Not enough temporary storage for the runs of this session file: they take 1.MB, and this browser keeps results in memory, at most 512.MB in a tab\.$/) as string,
    });
    await expect(data.appendSavedRun('a', 'out0', new Uint8Array(1))).rejects.toThrow('run a is not being loaded');
    expect(store.usage()).toBe(30);
    await data.openSavedRuns(runs(50));
    await data.appendSavedRun('a', 'out0', new Uint8Array(50));
    expect(store.usage()).toBe(80);
  });

  it('asks the browser how much it has left, and goes on where it does not say', async () => {
    // The store of OPFS gives no capacity of its own.
    const opfs = () => Object.assign(new MemoryBlockStore(), { capacityBytes: undefined }) as BlockStore;
    const runs = [{ runId: 'r', blocks: { ...hitsOnly(''), out0: 3 * MiB + 1 } }];
    const left = (bytes: number) => service(opfs(), { estimate: () => Promise.resolve({ usage: 5 * MiB, quota: 5 * MiB + bytes }) });
    await expect(left(3 * MiB).openSavedRuns(runs)).rejects.toThrow(
      /^Not enough temporary storage for the runs of this session file: they take 4.MB, and the browser has 3.MB left for this site\.$/,
    );
    await expect(left(-MiB).openSavedRuns(runs)).rejects.toThrow(/the browser has 0.MB left/);
    await left(3 * MiB + 1).openSavedRuns(runs);
    await service(opfs()).openSavedRuns(runs);
    await service(opfs(), { estimate: () => Promise.reject(new Error('no estimate')) }).openSavedRuns(runs);
  });

  it('drops a run whose bytes the storage refuses, and says that the storage is full', async () => {
    const store = new MemoryBlockStore({ capacityBytes: 100 });
    const data = service(store);
    await data.openSavedRuns([{ runId: 'r', blocks: { ...hitsOnly(''), out0: 60 } }]);
    await data.appendSavedRun('r', 'out0', new Uint8Array(30));
    // A search took the rest of the storage while the file was loaded.
    await search(data, 'searched', { out0: 'x'.repeat(60) });
    await expect(data.appendSavedRun('r', 'out0', new Uint8Array(30))).rejects.toMatchObject({
      name: 'StorageFullError',
      message: 'Not enough temporary storage for the runs of this session file.',
    });
    expect(store.usage()).toBe(60);
  });

  it('refuses IDs that are in use or repeated, and then begins none of the runs', async () => {
    const data = service();
    await search(data, 'searched', {});
    await data.openToolRun('tool');
    const run = (runId: string) => ({ runId, blocks: hitsOnly('') });
    for (const runId of ['searched', 'tool', 'new']) {
      await expect(data.openSavedRuns([run('new'), run(runId)])).rejects.toThrow(`run ${runId} already exists`);
      await expect(data.checkSavedRun('new', bounds(0))).rejects.toThrow('run new is not being loaded');
    }
    await data.openSavedRuns([run('new')]);
    await expect(data.openToolRun('new')).rejects.toThrow('run new already exists');
  });

  it('holds one block open at a time, however many runs the file has', async () => {
    const inner = new MemoryBlockStore();
    let open = 0;
    let most = 0;
    const store = withCreate(inner, async (path: string) => {
      const writer = await inner.create(path);
      most = Math.max(most, ++open);
      return { ...writer, seal: () => (open--, writer.seal()) };
    });
    const data = service(store);
    const hits = lines([record()]);
    const runIds = Array.from({ length: 1000 }, (_, k) => `run-${k}`);
    await data.openSavedRuns(runIds.map((runId) => ({ runId, blocks: { ...hitsOnly(hits), out0: 1, diagnostics: 1 } })));
    expect(most).toBe(0);
    for (const runId of runIds) {
      for (const [stream, bytes] of [['out0', bytesOf('x')], ['hits', bytesOf(hits)], ['diagnostics', bytesOf('y')]] as const) {
        await data.appendSavedRun(runId, stream, bytes);
      }
      expect(await data.checkSavedRun(runId, bounds(1))).toBeUndefined();
    }
    await data.takeSavedRuns(runIds);
    expect([open, most]).toEqual([0, 1]);
  });

  it('leaves nothing behind when the load is given up while a block is being made', async () => {
    const inner = new MemoryBlockStore();
    let release = () => {};
    const held = new Promise<void>((resolve) => (release = resolve));
    const store = withCreate(inner, async (path: string) => {
      await held;
      return inner.create(path);
    });
    const data = service(store);
    await data.openSavedRuns([{ runId: 'r', blocks: { ...hitsOnly(''), out0: 4 } }]);
    const first = data.appendSavedRun('r', 'out0', bytesOf('ab'));
    const second = data.appendSavedRun('r', 'out0', bytesOf('cd'));
    const settled = Promise.allSettled([first, second]);
    // The first call is waiting for its block.
    await new Promise((resolve) => setTimeout(resolve, 0));
    const discarded = data.discardSavedRuns(['r']);
    release();
    await discarded;
    expect((await settled).map((one) => one.status)).toEqual(['fulfilled', 'rejected']);
    expect(inner.usage()).toBe(0);
    await expect(inner.read('runs/token-1/out0', 0, 0)).rejects.toThrow();
  });
});
