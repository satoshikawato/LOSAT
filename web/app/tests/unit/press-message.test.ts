// The message of a press of Run LOSAT that is true only for a while (files being read, a fetch, a part of LOSAT that could
// not be loaded) goes when that ends, in every form (application/press-message.ts); before, only the user's next change or
// press removed it, so WindowMasker and Masking said "Wait until the opened files finish reading." of files that were read.
// The tool forms also ask again what such a failure left unanswered: they kept it as the check's refusal, and refused
// every later press without asking.
import { describe, expect, it } from 'vitest';
import { sha256Hex, UnavailableError } from 'losat';
import type { ToolId } from '../../src/domain/tools';
import type { EnqueueAllResult } from '../../src/application/coordinator';
import { withRemedy } from '../../src/application/availability';
import { SearchDraft } from '../../src/application/draft';
import { MakeblastdbDraft } from '../../src/application/makeblastdb-draft';
import { MaskingDraft } from '../../src/application/masking-draft';
import { afterChange, type PressRules, type PressState } from '../../src/application/press-message';
import { ToolDraft } from '../../src/application/tool-draft';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import { FakeAccessionFetcher } from '../../src/infra/fake/fake-fetcher';
import { FakeInputChecker, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { NodeInflater } from './support/node-inflater';
import { settle, until } from './support/wait';

const READING = 'Wait until the opened files finish reading.';
const ENGINE_FILE = 'LOSAT could not download its engine file /engine/losat-web-serial-0123.wasm.gzip (network error)';
const RELOAD = withRemedy(ENGINE_FILE);
const file = (name: string) => new File(['>a\nACGT\n'], name);

function dataService(): DataService {
  let token = 0;
  return new DataService({
    session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater: new NodeInflater(),
    checker: new FakeInputChecker(),
    digest: sha256Hex,
    newToken: () => `t-${++token}`,
  });
}

/**
 * What the tool forms ask: `reads` holds each reading of a file until the test ends it; with `down`, the check of the
 * options and that of the queue fail as while the engine file cannot be downloaded.
 */
function toolDeps() {
  const fake = new FakeEngine();
  const reads: Array<{ readonly name: string; readonly read: () => void; readonly fail: (error: Error) => void }> = [];
  const world = { down: false, busy: false, queued: 0, checks: 0 };
  const deps = {
    engine: {
      describeTool: (tool: ToolId) => fake.describeTool(tool),
      start: (argv: readonly string[]) => fake.start(argv),
      validateTool: async (argv: readonly string[]) => {
        world.checks++;
        if (world.down) throw new UnavailableError(ENGINE_FILE);
        return fake.validateTool(argv);
      },
    },
    data: {
      inflateToSessionFile: (given: File) =>
        new Promise<{ name: string; size: number; file: File }>((resolve, reject) => {
          reads.push({ name: given.name, read: () => resolve({ name: given.name, size: given.size, file: given }), fail: reject });
        }),
      dropSessionFile: async () => undefined,
      getToolOutputFile: () => Promise.reject(new Error('no run here')),
    },
    enqueueToolAll: async (): Promise<EnqueueAllResult> => {
      if (world.down) return { ok: false, reason: 'unavailable', message: RELOAD, problem: ENGINE_FILE };
      world.queued++;
      return { ok: true, runIds: ['run'] };
    },
    isBusy: () => world.busy,
    debounceMs: 0,
  };
  return { deps, reads, world, fake };
}

for (const [tab, make] of [
  ['WindowMasker', (deps: ReturnType<typeof toolDeps>['deps']) => new ToolDraft(deps)],
  ['Masking', (deps: ReturnType<typeof toolDeps>['deps']) => new MaskingDraft(deps)],
] as const) {
  describe(`the message of a press, on the ${tab} tab`, () => {
    it('asks to wait for the opened files until each is read or cannot be read, and the next press runs', async () => {
      const { deps, reads, world } = toolDeps();
      const draft = make(deps);
      draft.addFastaFiles([file('a.fa'), file('b.fa')]);
      expect(await draft.submit()).toEqual({ ok: false, message: READING });
      expect(draft.state.get().message).toEqual({ kind: 'error', text: READING });
      reads[0]!.read();
      await settle();
      // One is still being read.
      expect(draft.state.get().message?.text).toBe(READING);
      reads[1]!.read();
      await settle();
      expect(draft.state.get().message).toBeUndefined();
      expect(await draft.submit()).toEqual({ ok: true, runIds: ['run'] });
      expect(world.queued).toBe(1);

      draft.addFastaFiles([file('c.fa.gz')]);
      await draft.submit();
      expect(draft.state.get().message?.text).toBe(READING);
      reads[2]!.fail(new Error('the gzip data is damaged'));
      await settle();
      expect(draft.state.get().fastaFiles[2]).toMatchObject({ status: 'failed', error: 'the gzip data is damaged' });
      expect(draft.state.get().message).toBeUndefined();
      expect(await draft.submit()).toEqual({ ok: false, message: 'c.fa.gz: the gzip data is damaged' });
      expect(draft.state.get().message?.text).toBe('c.fa.gz: the gzip data is damaged');
    });

    it('says a refused file until the next change, also when the others were added and read', async () => {
      const { deps, reads } = toolDeps();
      const draft = make(deps);
      draft.addFastaFiles([file('a.fa')]);
      draft.addFastaFiles([file('b.fa'), file('a.fa')]);
      expect(draft.state.get().fastaFiles.map((entry) => entry.name)).toEqual(['a.fa', 'b.fa']);
      expect(draft.state.get().message?.text).toBe('A file named "a.fa" is already added.');
      for (const each of reads) each.read();
      await settle();
      expect(draft.state.get().fastaFiles.map((entry) => entry.status)).toEqual(['ready', 'ready']);
      expect(draft.state.get().message?.text).toBe('A file named "a.fa" is already added.');
      draft.setFastaMode('separate');
      expect(draft.state.get().message).toBeUndefined();
    });

    it('runs with a file whose reading ends while the press, made as the engine runs another job, waits for its answer', async () => {
      const { deps, reads, world, fake } = toolDeps();
      let answer = (): void => undefined;
      deps.engine.start = (argv) => new Promise<void>((resolve) => (answer = resolve)).then(() => fake.start(argv));
      const draft = make(deps);
      world.busy = true;
      draft.addFastaFiles([file('a.fa')]);
      const pressed = draft.submit();
      await settle();
      reads[0]!.read();
      await settle();
      answer();
      expect(await pressed).toEqual({ ok: true, runIds: ['run'] });
      expect(draft.state.get().message).toBeUndefined();
    });

    it('reads again a file that could not be read for a part of LOSAT that is unavailable: when asked again, and at a press', async () => {
      const { deps, reads, world } = toolDeps();
      const draft = make(deps);
      draft.addFastaFiles([file('a.fa.gz')]);
      reads[0]!.fail(new UnavailableError(ENGINE_FILE));
      await settle();
      // The page says it once with the remedy (AppView), which is no part of it here.
      expect(draft.unavailable()).toBe(ENGINE_FILE);

      let pressed = draft.submit();
      await until(() => reads.length === 2);
      reads[1]!.fail(new UnavailableError(ENGINE_FILE));
      expect(await pressed).toEqual({ ok: false, message: RELOAD });
      expect(draft.state.get().message?.text).toBe(RELOAD);

      const again = draft.askAgain();
      await until(() => reads.length === 3);
      reads[2]!.read();
      await again;
      expect(draft.unavailable()).toBeUndefined();
      expect(draft.state.get().message).toBeUndefined();

      draft.addFastaFiles([file('b.fa.gz')]);
      reads[3]!.fail(new UnavailableError(ENGINE_FILE));
      await settle();
      pressed = draft.submit();
      await until(() => reads.length === 5);
      reads[4]!.read();
      expect(await pressed).toEqual({ ok: true, runIds: ['run'] });
      expect(world.queued).toBe(1);
    });
  });
}

describe('a tool refused while a part of LOSAT is unavailable', () => {
  /** makeblastdb's form, refused while the engine file cannot be downloaded. */
  async function refused() {
    const { deps, world } = toolDeps();
    const draft = new MakeblastdbDraft(deps);
    world.down = true;
    draft.setFastaPaste('>a\nACGT\n');
    draft.setField('-dbtype', 'nucl');
    draft.setField('-out', 'db');
    await until(() => draft.state.get().validation.state === 'unavailable');
    expect(await draft.submit()).toEqual({ ok: false, message: RELOAD });
    expect(draft.state.get().message?.text).toBe(RELOAD);
    // Not a refusal of the options: the page still says what is unavailable, and the check is asked again.
    expect(draft.state.get().validation).toEqual({ state: 'unavailable', message: ENGINE_FILE });
    expect(draft.unavailable()).toBe(ENGINE_FILE);
    world.down = false;
    return { draft, world };
  }

  it('runs at the next press once LOSAT works, with nothing changed', async () => {
    const { draft, world } = await refused();
    expect(await draft.submit()).toEqual({ ok: true, runIds: ['run'] });
    expect(world.queued).toBe(1);
    expect(draft.unavailable()).toBeUndefined();
    expect(draft.state.get().message).toBeUndefined();
  });

  it('no longer says to reload once LOSAT was asked again and works', async () => {
    const { draft } = await refused();
    await draft.askAgain();
    expect(draft.state.get().validation).toEqual({ state: 'ok' });
    expect(draft.state.get().message).toBeUndefined();
  });
});

describe('the message of a press, on the Search tab', () => {
  function setup(options: { readonly fetcher?: FakeAccessionFetcher; readonly down?: () => boolean } = {}) {
    const refused: EnqueueAllResult = { ok: false, reason: 'unavailable', message: RELOAD, problem: ENGINE_FILE };
    const fake = new FakeEngine();
    const guarded = <T>(answer: () => Promise<T>) => (options.down?.() === true ? Promise.reject(new UnavailableError(ENGINE_FILE)) : answer());
    return new SearchDraft({
      engine: {
        describe: (program) => fake.describe(program),
        start: (argv) => guarded(() => fake.start(argv)),
        validate: (argv) => guarded(() => fake.validate(argv)),
        prepare: () => undefined,
      },
      data: dataService(),
      enqueueAll: async (): Promise<EnqueueAllResult> => (options.down?.() === true ? refused : { ok: true, runIds: ['run'] }),
      fetcher: options.fetcher ?? new FakeAccessionFetcher(),
      now: () => 0,
      debounceMs: 0,
    });
  }

  it('says that accessions are to be fetched until the fetch starts, and that they are being fetched until it ends', async () => {
    const fetcher = new FakeAccessionFetcher();
    const draft = setup({ fetcher });
    draft.setFetchSource('ncbi');
    draft.setPaste('query', 'NR_074540.1');
    draft.setPaste('subject', '>s\nACGT\n');
    expect(await draft.submit()).toEqual({ ok: false, message: 'Fetch the query accession first.' });
    fetcher.hold();
    draft.fetchAccessions('query');
    await settle();
    expect(draft.state.get().message).toBeUndefined();
    expect(await draft.submit()).toEqual({ ok: false, message: 'The query accession is still being fetched.' });
    expect(draft.state.get().message?.text).toBe('The query accession is still being fetched.');
    // The source has no such accession: the box says so.
    fetcher.release();
    await draft.idle();
    expect(draft.state.get().query.fetch?.state).toBe('failed');
    expect(draft.state.get().message).toBeUndefined();
  });

  it('no longer says to reload once LOSAT was asked again and works', async () => {
    let down = true;
    const draft = setup({ down: () => down });
    draft.setPaste('query', '>q\nACGT\n');
    draft.setPaste('subject', '>s\nACGT\n');
    await draft.idle();
    expect(await draft.submit()).toEqual({ ok: false, message: RELOAD });
    expect(draft.state.get().message?.text).toBe(RELOAD);
    down = false;
    await draft.askAgain();
    await draft.idle();
    expect(draft.state.get().validation).toEqual({ state: 'ok' });
    expect(draft.state.get().message).toBeUndefined();
  });
});

describe('afterChange', () => {
  const state = (text: string | undefined, now: readonly string[]) => ({ now, ...(text === undefined ? {} : { message: { kind: 'error' as const, text } }) });
  const rules: PressRules<PressState & { readonly now: readonly string[] }> = { questions: () => [], waits: (each) => each.now };
  it('removes a sentence that was true before the change and is not after it, and no other message', () => {
    expect(afterChange(state('reading', ['reading']), state('reading', []), rules)).toEqual({ now: [] });
    for (const [before, next] of [
      [state('reading', ['reading']), state('reading', ['reading', 'fetching'])],
      [state('refused', ['reading']), state('refused', [])],
      // A press that failed for something that had already ended says why until the next change.
      [state('reading', []), state('reading', [])],
      [state(undefined, ['reading']), state('reading', [])],
      [state('reading', ['reading']), state(undefined, [])],
    ] as const) {
      const after = afterChange(before, next, rules);
      expect(after).toEqual(next);
      // The same object: it is told once (`announceMessages`).
      expect(after.message).toBe(next.message);
    }
  });
});
