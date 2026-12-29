// The message of a press of Run LOSAT that is true only for a while (files being read, a fetch, a part of LOSAT that could
// not be loaded) goes when that ends, in every form (application/press-message.ts); before, only the user's next change or
// press removed it, so WindowMasker and Masking said "Wait until the opened files finish reading." of files that were read.
// The tool forms also ask again what such a failure left unanswered: they kept it as the check's refusal, and refused
// every later press without asking. "Reload the page" stays while LOSAT is asked again, until it answers: a reload loses the
// results of the session, and the reason still holds (review of 2026-12-21).
import { describe, expect, it } from 'vitest';
import { sha256Hex, UnavailableError } from 'losat';
import type { ToolId } from '../../src/domain/tools';
import type { EnqueueAllResult } from '../../src/application/coordinator';
import { Availability, unavailableOf, withRemedy } from '../../src/application/availability';
import { SearchDraft, type DraftState } from '../../src/application/draft';
import { MakeblastdbDraft } from '../../src/application/makeblastdb-draft';
import { MaskingDraft } from '../../src/application/masking-draft';
import { afterChange, type PressRules, type PressState } from '../../src/application/press-message';
import { Store } from '../../src/application/store';
import { ToolDraft } from '../../src/application/tool-draft';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import { FakeAccessionFetcher } from '../../src/infra/fake/fake-fetcher';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { NodeInflater } from './support/node-inflater';
import { newRuns } from './support/runs';
import { settle, until } from './support/wait';
import { servedBlockDigests } from './support/hashing';

const READING = 'Wait until the opened files finish reading.';
const ENGINE_FILE = 'LOSAT could not download its engine file /engine/losat-web-serial-0123.wasm.gzip (network error)';
const RELOAD = withRemedy(ENGINE_FILE);
/** Another reason for which a part of LOSAT is unavailable, in other words. */
const OTHER = 'LOSAT could not download its engine file /engine/losat-web-serial-0123.wasm.gzip (HTTP 503)';
const never = new Promise<Error>(() => undefined);
const file = (name: string) => new File(['>a\nACGT\n'], name);

function dataService(): DataService {
  let token = 0;
  return new DataService({
    session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
    scanner: new FakeScanner(),
    inflater: new NodeInflater(),
    checker: new FakeInputChecker(),
    letters: new FakeLetterReader(),
    digest: sha256Hex,
    blockDigests: servedBlockDigests,
    newToken: () => `t-${++token}`,
  });
}

/**
 * What the tool forms ask: `reads` holds each reading of a file until the test ends it; with `down`, the check of the
 * options and that of the queue fail as while the engine file cannot be downloaded, with `checkDown` or `queueDown` only
 * one of them. `onQueued` runs when the queue takes a press.
 */
function toolDeps() {
  const fake = new FakeEngine();
  const reads: Array<{ readonly name: string; readonly read: () => void; readonly fail: (error: Error) => void }> = [];
  const world = { down: false, checkDown: false, queueDown: false, busy: false, started: false, queued: 0, checks: 0, onQueued: (): void => undefined };
  const deps = {
    engine: {
      describeTool: (tool: ToolId) => fake.describeTool(tool),
      start: (argv: readonly string[]) => fake.start(argv),
      validateTool: async (argv: readonly string[]) => {
        world.checks++;
        if (world.down || world.checkDown) throw new UnavailableError(ENGINE_FILE);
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
      if (world.down || world.queueDown) return { ok: false, reason: 'unavailable', message: RELOAD, problem: ENGINE_FILE };
      world.queued++;
      world.onQueued();
      return { ok: true, runIds: ['run'] };
    },
    isBusy: () => world.busy,
    hasStarted: () => world.started,
    debounceMs: 0,
  };
  return { deps, reads, world, fake };
}

/** What a form says of LOSAT at each change from now on: its message, and what the page says for it. */
function follow(form: { readonly state: { get(): PressState; subscribe(listener: () => void): unknown } }, unavailable: () => string | undefined) {
  const said: Array<{ readonly message: string | undefined; readonly page: string | undefined }> = [];
  form.state.subscribe(() => said.push({ message: form.state.get().message?.text, page: unavailable() }));
  return said;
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

    it('goes on saying to reload while a file is read again, and after that failed too', async () => {
      const { deps, reads } = toolDeps();
      const draft = make(deps);
      draft.addFastaFiles([file('a.fa.gz')]);
      reads[0]!.fail(new UnavailableError(ENGINE_FILE));
      await settle();
      const pressed = draft.submit();
      await until(() => reads.length === 2);
      reads[1]!.fail(new UnavailableError(ENGINE_FILE));
      expect(await pressed).toEqual({ ok: false, message: RELOAD });

      const said = follow(draft, () => draft.unavailable());
      const again = draft.askAgain();
      await until(() => reads.length === 3);
      expect(draft.state.get().fastaFiles[0]!.status).toBe('inflating');
      reads[2]!.fail(new UnavailableError(ENGINE_FILE));
      await again;
      expect(draft.state.get().fastaFiles[0]!.status).toBe('failed');
      expect(said.length).toBeGreaterThanOrEqual(2);
      expect(said.filter(({ message, page }) => message !== RELOAD || page !== ENGINE_FILE)).toEqual([]);
    });

    it('stops saying to reload for an unread file as LOSAT answers that the words print the help, before the check', async () => {
      const { deps, reads, world, fake } = toolDeps();
      let answer: () => void = () => undefined;
      const held = new Promise<void>((resolve) => (answer = resolve));
      const start = async (argv: readonly string[]) => {
        if (argv.includes('-help')) await held;
        return fake.start(argv);
      };
      // No check comes in the time of the test: nothing but the answer changes the form.
      const draft = make({ ...deps, debounceMs: 600_000, engine: { ...deps.engine, start } });
      draft.addFastaFiles([file('a.fa.gz')]);
      reads[0]!.fail(new UnavailableError(ENGINE_FILE));
      await settle();
      draft.setExtra('-help');
      await settle();
      expect(draft.unavailable()).toBe(ENGINE_FILE);
      answer();
      await until(() => draft.unavailable() === undefined);
      expect(world.checks).toBe(0);
      expect(await draft.submit()).toEqual({ ok: true, runIds: ['run'] });
      expect(reads.length).toBe(1);
    });

    it('names every file that was left out, the first of many', () => {
      const { deps } = toolDeps();
      const draft = make(deps);
      const add = (...names: readonly string[]) => {
        draft.addFastaFiles(names.map(file));
        return draft.state.get().message?.text;
      };
      expect(add('a.fa', 'b.fa')).toBeUndefined();
      expect(add('a.fa', 'c.fa', 'b.fa')).toBe('Files named "a.fa" and "b.fa" are already added.');
      expect(add('..', 'd.fa', 'a.fa')).toBe('Invalid file name: "..". A file named "a.fa" is already added.');
      expect(add('..', '../e.fa')).toBe('Invalid file names: ".." and "../e.fa".');
      expect(add('a.fa', 'b.fa', 'c.fa', 'd.fa', 'e.fa')).toBe('Files named "a.fa", "b.fa", "c.fa" and 1 more are already added.');
      expect(draft.state.get().fastaFiles.map((entry) => entry.name)).toEqual(['a.fa', 'b.fa', 'c.fa', 'd.fa', 'e.fa']);
    });
  });
}

/** A form whose run reads no file of its FASTA list: how it comes to that, and how it reads the list again. */
const LIST_NOT_READ = [
  [
    "WindowMasker's Convert",
    (deps: ReturnType<typeof toolDeps>['deps']) => {
      const draft = new ToolDraft(deps);
      draft.setConvertFile(file('c.counts'));
      return { draft, leave: () => draft.setStage('convert'), back: () => draft.setStage('mk_counts') };
    },
  ],
  [
    'a BLAST database as the input (Masking)',
    (deps: ReturnType<typeof toolDeps>['deps']) => {
      const draft = new MaskingDraft(deps);
      draft.setBlastDbIn('db');
      return { draft, leave: () => draft.setField('-infmt', 'blastdb'), back: () => draft.setField('-infmt', '') };
    },
  ],
  [
    'a help word (WindowMasker)',
    (deps: ReturnType<typeof toolDeps>['deps']) => {
      const draft = new ToolDraft(deps);
      return { draft, leave: () => draft.setExtra('-help'), back: () => draft.setExtra('') };
    },
  ],
  [
    'a help word (Masking)',
    (deps: ReturnType<typeof toolDeps>['deps']) => {
      const draft = new MaskingDraft(deps);
      return { draft, leave: () => draft.setExtra('-help'), back: () => draft.setExtra('') };
    },
  ],
] as const;

for (const [what, make] of LIST_NOT_READ) {
  describe(`the opened files, with ${what}`, () => {
    it('are not waited for: a press runs while they are read', async () => {
      const { deps, reads, world } = toolDeps();
      const { draft, leave } = make(deps);
      draft.addFastaFiles([file('a.fa')]);
      leave();
      expect(await draft.submit()).toEqual({ ok: true, runIds: ['run'] });
      expect(world.queued).toBe(1);
      expect(draft.state.get().fastaFiles[0]!.status).toBe('inflating');
      expect(reads.length).toBe(1);
    });

    it('do not make the page say to reload, nor are they read again, until the run reads them', async () => {
      const { deps, reads, world } = toolDeps();
      const { draft, leave, back } = make(deps);
      draft.addFastaFiles([file('a.fa.gz')]);
      reads[0]!.fail(new UnavailableError(ENGINE_FILE));
      await settle();
      expect(draft.unavailable()).toBe(ENGINE_FILE);
      leave();
      await until(() => draft.unavailable() === undefined);
      void draft.submit();
      await until(() => world.queued === 1);
      expect(reads.length).toBe(1);
      expect(draft.state.get().message).toBeUndefined();

      // The run showed that LOSAT works, so the file is read again as soon as the form's run reads it.
      back();
      await until(() => reads.length === 2);
      reads[1]!.read();
      await until(() => draft.state.get().fastaFiles[0]!.status === 'ready');
      expect(draft.unavailable()).toBeUndefined();
    });
  });
}

describe('a press of WindowMasker that reads the saved counts', () => {
  it('leaves no message to wait for files that were read meanwhile', async () => {
    const { deps, reads, world } = toolDeps();
    let give = (): void => undefined;
    const draft = new ToolDraft({ ...deps, readSavedCounts: () => new Promise<File>((resolve) => (give = () => resolve(file('9606.counts')))) });
    draft.setStage('mask');
    draft.setUstatSaved(9606, 3);
    draft.addFastaFiles([file('a.fa')]);
    const pressed = draft.submit();
    await settle();
    reads[0]!.read();
    await settle();
    expect(draft.state.get().fastaFiles[0]!.status).toBe('ready');
    give();
    expect(await pressed).toEqual({ ok: false, message: READING });
    expect(draft.state.get().message).toBeUndefined();

    const again = draft.submit();
    await settle();
    give();
    expect(await again).toEqual({ ok: true, runIds: ['run'] });
    expect(world.queued).toBe(1);
  });
});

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

  it('goes on saying to reload while LOSAT is asked again and still does not answer', async () => {
    const { draft, world } = await refused();
    world.down = true;
    const checks = world.checks;
    const states: string[] = [];
    draft.state.subscribe((state) => states.push(state.validation.state));
    const said = follow(draft, () => draft.unavailable());
    await draft.askAgain();
    expect(world.checks).toBe(checks + 1);
    expect(states).toContain('checking');
    expect(draft.state.get().validation.state).toBe('unavailable');
    expect(said.filter(({ message, page }) => message !== RELOAD || page !== ENGINE_FILE)).toEqual([]);
  });

  it('by the queue alone, says so on the page too, and no longer once LOSAT was asked again and works', async () => {
    const { deps, world } = toolDeps();
    const draft = new MaskingDraft(deps);
    draft.setFastaPaste('>a\nACGT\n');
    await until(() => draft.state.get().validation.state === 'ok');
    world.queueDown = true;
    expect(await draft.submit()).toEqual({ ok: false, message: RELOAD });
    expect(draft.state.get().message?.text).toBe(RELOAD);
    expect(draft.state.get().validation).toEqual({ state: 'unavailable', message: ENGINE_FILE });
    expect(draft.unavailable()).toBe(ENGINE_FILE);
    world.queueDown = false;
    await draft.askAgain();
    expect(draft.state.get().validation).toEqual({ state: 'ok' });
    expect(draft.unavailable()).toBeUndefined();
    expect(draft.state.get().message).toBeUndefined();
  });

  it('for two reasons at once, no longer says the one or the other once LOSAT answered both questions', async () => {
    const { deps, reads, world } = toolDeps();
    const draft = new MaskingDraft(deps);
    world.down = true;
    draft.setFastaPaste('>q\nACGT\n');
    draft.addFastaFiles([file('a.fa.gz')]);
    await until(() => draft.state.get().validation.state === 'unavailable');
    reads[0]!.fail(new UnavailableError(OTHER));
    await settle();
    const pressed = draft.submit();
    await until(() => reads.length === 2);
    reads[1]!.fail(new UnavailableError(OTHER));
    const refusal = await pressed;
    expect([RELOAD, withRemedy(OTHER)]).toContain(refusal.ok ? undefined : refusal.message);
    expect(draft.state.get().message?.text).toBe(refusal.ok ? undefined : refusal.message);

    // The check is answered, the file is not read yet: LOSAT is not known to work.
    world.down = false;
    const again = draft.askAgain();
    await until(() => draft.state.get().validation.state === 'ok');
    expect(draft.unavailable()).toBe(OTHER);
    expect(draft.state.get().message?.text).toBe(refusal.ok ? undefined : refusal.message);
    reads[2]!.read();
    await again;
    expect(draft.unavailable()).toBeUndefined();
    expect(draft.state.get().message).toBeUndefined();
  });

  it('keeps a message that names something else when LOSAT works again', async () => {
    const { deps, reads } = toolDeps();
    const draft = new MaskingDraft(deps);
    draft.addFastaFiles([file('a.fa.gz')]);
    reads[0]!.fail(new UnavailableError(ENGINE_FILE));
    await settle();
    draft.addFastaFiles([file('a.fa.gz')]);
    const again = draft.askAgain();
    await until(() => reads.length === 2);
    reads[1]!.read();
    await again;
    expect(draft.unavailable()).toBeUndefined();
    expect(draft.state.get().message?.text).toBe('A file named "a.fa.gz" is already added.');
  });

  // While the engine runs nothing, such a press ends at the check that failed (engine-asks.test.ts).
  it('asks again once the engine started the run of a press that the form could not check, while the engine runs another job, and waits for no answer to say so', async () => {
    const { deps, world, fake } = toolDeps();
    const draft = new MaskingDraft(deps);
    const runs = newRuns();
    // The search form has no problem of its own.
    const search = { state: new Store({} as DraftState), askAgain: () => Promise.resolve() };
    new Availability({ draft: search, tools: [draft], runs: runs.state, dataWorkerEnded: never });
    world.checkDown = true;
    draft.setFastaPaste('>a\nACGT\n');
    await until(() => draft.state.get().validation.state === 'unavailable');
    // The connection comes back before the queue's own check. The run then holds the Engine worker, which answers the
    // form's check after it.
    let runEnds = (): void => undefined;
    world.onQueued = () => {
      deps.engine.validateTool = (argv) => new Promise<void>((resolve) => (runEnds = resolve)).then(() => fake.validateTool(argv));
      world.busy = world.started = true;
      runs.run();
    };
    world.busy = true;
    expect(await draft.submit()).toEqual({ ok: true, runIds: ['run'] });
    await until(() => draft.state.get().validation.state === 'checking');
    // The run is on its way: "Reload the page", which loses its results, does not stand until it ends.
    expect(draft.unavailable()).toBeUndefined();
    expect(draft.state.get().message).toBeUndefined();
    runEnds();
    await until(() => draft.state.get().validation.state === 'ok');
    expect(draft.unavailable()).toBeUndefined();
  });
});

describe('the message of a press, on the Search tab', () => {
  /** With `down` the check of the options and that of the queue fail as while the engine file cannot be downloaded; with the others only what they name. */
  function setup(fetcher = new FakeAccessionFetcher()) {
    const world = { down: false, checkDown: false, queueDown: false, indexDown: false, onQueued: (): void => undefined };
    const refused: EnqueueAllResult = { ok: false, reason: 'unavailable', message: RELOAD, problem: ENGINE_FILE };
    const fake = new FakeEngine();
    const data = dataService();
    const indexSource = data.indexSource.bind(data);
    data.indexSource = (...args) => (world.indexDown ? Promise.reject(new UnavailableError(OTHER)) : indexSource(...args));
    const guarded = <T>(answer: () => Promise<T>) =>
      world.down || world.checkDown ? Promise.reject(new UnavailableError(ENGINE_FILE)) : answer();
    const draft = new SearchDraft({
      engine: {
        describe: (program) => fake.describe(program),
        start: (argv) => guarded(() => fake.start(argv)),
        validate: (argv) => guarded(() => fake.validate(argv)),
        prepare: () => undefined,
      },
      data,
      enqueueAll: async (): Promise<EnqueueAllResult> => {
        if (world.down || world.queueDown) return refused;
        world.onQueued();
        return { ok: true, runIds: ['run'] };
      },
      runInput: (revisionIds) => data.buildRunInput(revisionIds),
      digest: sha256Hex,
      fetcher,
      now: () => 0,
      debounceMs: 0,
    });
    /** Both inputs pasted, and all that the form asks for them answered or failed. */
    const paste = async () => {
      draft.setPaste('query', '>q\nACGT\n');
      draft.setPaste('subject', '>s\nACGT\n');
      await draft.idle();
    };
    return { draft, world, paste, page: () => unavailableOf(draft.state.get()) };
  }

  it('says that accessions are to be fetched until the fetch starts, and that they are being fetched until it ends', async () => {
    const fetcher = new FakeAccessionFetcher();
    const { draft } = setup(fetcher);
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
    const { draft, world, paste } = setup();
    world.down = true;
    await paste();
    expect(await draft.submit()).toEqual({ ok: false, message: RELOAD });
    expect(draft.state.get().message?.text).toBe(RELOAD);
    world.down = false;
    await draft.askAgain();
    await draft.idle();
    expect(draft.state.get().validation).toEqual({ state: 'ok' });
    expect(draft.state.get().message).toBeUndefined();
  });

  it('goes on saying to reload while LOSAT is asked again and still does not answer', async () => {
    const { draft, world, paste, page } = setup();
    world.down = world.indexDown = true;
    await paste();
    const refusal = await draft.submit();
    const text = refusal.ok ? undefined : refusal.message;
    expect([RELOAD, withRemedy(OTHER)]).toContain(text);
    const states: string[] = [];
    draft.state.subscribe(({ validation, query }) => states.push(validation.state, query.sources[0]!.status));
    const said = follow(draft, page);
    await draft.askAgain();
    await draft.idle();
    expect(states).toEqual(expect.arrayContaining(['checking', 'indexing']));
    // What the page names is one of the reasons, while there is one.
    expect(said.filter((each) => each.message !== text || (each.page !== ENGINE_FILE && each.page !== OTHER))).toEqual([]);

    // The options are checked, the inputs are not read yet: LOSAT is not known to work.
    world.down = false;
    await draft.askAgain();
    await draft.idle();
    expect(page()).toBe(OTHER);
    expect(draft.state.get().message?.text).toBe(text);
    world.indexDown = false;
    await draft.askAgain();
    await draft.idle();
    expect(page()).toBeUndefined();
    expect(draft.state.get().message).toBeUndefined();
  });

  it('refused by the queue alone, says so on the page too, and no longer once LOSAT was asked again and works', async () => {
    const { draft, world, paste, page } = setup();
    await paste();
    expect(draft.state.get().validation).toEqual({ state: 'ok' });
    world.queueDown = true;
    expect(await draft.submit()).toEqual({ ok: false, message: RELOAD });
    expect(draft.state.get().message?.text).toBe(RELOAD);
    expect(page()).toBe(ENGINE_FILE);
    world.queueDown = false;
    await draft.askAgain();
    await draft.idle();
    expect(page()).toBeUndefined();
    expect(draft.state.get().message).toBeUndefined();
  });

  it('asks again once the engine started the run of a press that the form could not check', async () => {
    const { draft, world, paste, page } = setup();
    const runs = newRuns();
    new Availability({ draft, runs: runs.state, dataWorkerEnded: never });
    world.checkDown = true;
    await paste();
    expect(page()).toBe(ENGINE_FILE);
    // The connection comes back before the queue's own check.
    world.onQueued = () => {
      world.checkDown = false;
      runs.run();
    };
    expect(await draft.submit()).toEqual({ ok: true, runIds: ['run'] });
    await draft.idle();
    expect(draft.state.get().validation).toEqual({ state: 'ok' });
    expect(page()).toBeUndefined();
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
